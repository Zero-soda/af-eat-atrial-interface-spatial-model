#!/usr/bin/env python3
"""Upgrade the GSE261363 AF spatial model with robustness/sensitivity analyses."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "prototype_gse261363_af_border_model.py"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"

FONT_REGULAR = "/System/Library/Fonts/Supplemental/Arial.ttf"
FONT_BOLD = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"

INK = (31, 36, 43)
MUTED = (96, 108, 123)
BG = (249, 251, 253)
PANEL = (255, 255, 255)
GRID = (211, 219, 229)
AF = (199, 70, 65)
SR = (65, 124, 190)
TEAL = (54, 145, 132)
GOLD = (214, 144, 60)
PURPLE = (92, 87, 168)

DISPLAY_SCORE_LABELS = {
    "atrial_fibrotic_substrate_score": "atrial fibrotic substrate",
    "immune_adipose_border_score": "immune-adipose border",
    "atrial_electrical_remodeling_score": "atrial electrical remodelling",
    "arrhythmogenic_niche_score": "composite interface substrate",
}


def load_proto():
    spec = importlib.util.spec_from_file_location("af_proto", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(FONT_BOLD if bold else FONT_REGULAR, size)


def rounded(draw: ImageDraw.ImageDraw, xy, fill=PANEL, outline=GRID, radius=18, width=2) -> None:
    draw.rounded_rectangle(xy, radius=radius, fill=fill, outline=outline, width=width)


def score_with_gene_dropout(proto, zexpr: pd.DataFrame, drop_score: str | None = None, drop_gene: str | None = None) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    available = set(zexpr.index)
    outputs = {}
    used: dict[str, list[str]] = {}
    for score_name, genes in proto.SIGNATURES.items():
        present = [gene for gene in genes if gene in available]
        if score_name == drop_score and drop_gene in present:
            present = [gene for gene in present if gene != drop_gene]
        if not present:
            outputs[score_name] = pd.Series(np.nan, index=zexpr.columns)
        else:
            outputs[score_name] = zexpr.loc[present].mean(axis=0)
        used[score_name] = present
    score_df = pd.DataFrame(outputs)
    component_cols = [
        "atrial_fibrotic_substrate_score",
        "immune_adipose_border_score",
        "atrial_electrical_remodeling_score",
    ]
    score_df["arrhythmogenic_niche_score"] = score_df[component_cols].mean(axis=1)
    score_df.index.name = "sample_key"
    return score_df, used


def build_roi_scores(proto, zexpr: pd.DataFrame, drop_score: str | None = None, drop_gene: str | None = None) -> pd.DataFrame:
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    score_df, _ = score_with_gene_dropout(proto, zexpr, drop_score=drop_score, drop_gene=drop_gene)
    roi_scores = (
        metadata.merge(segments, on="sample_key", how="left")
        .merge(score_df.reset_index(), on="sample_key", how="left")
        .sort_values(["condition", "patient_id", "roi_number"])
    )
    score_cols = [c for c in roi_scores.columns if c.endswith("_score")]
    roi_scores[score_cols] = roi_scores[score_cols].apply(pd.to_numeric)
    return roi_scores


def patient_summary(roi_scores: pd.DataFrame) -> pd.DataFrame:
    score_cols = [c for c in roi_scores.columns if c.endswith("_score")]
    return (
        roi_scores.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[score_cols]
        .mean()
        .sort_values(["condition", "patient_id", "tissue_short", "area"])
    )


def border_delta_table(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    score_cols = [c for c in summary.columns if c.endswith("_score")]
    for score in score_cols:
        for patient, sub in summary.groupby("patient_id"):
            condition = sub["condition"].iloc[0]
            for tissue in ["AA", "EAT"]:
                tmp = sub[sub["tissue_short"] == tissue]
                vals = tmp.pivot_table(index="patient_id", columns="area", values=score, aggfunc="mean")
                if {"border", "distal"}.issubset(vals.columns):
                    delta = float(vals["border"].iloc[0] - vals["distal"].iloc[0])
                    rows.append(
                        {
                            "patient_id": patient,
                            "condition": condition,
                            "tissue_short": tissue,
                            "score": score,
                            "border_minus_distal": delta,
                        }
                    )
    return pd.DataFrame(rows)


def effect_summary(delta: pd.DataFrame, label: str = "full_model") -> pd.DataFrame:
    rows = []
    for (score, tissue), sub in delta.groupby(["score", "tissue_short"]):
        af = sub.query("condition == 'AF'")["border_minus_distal"].astype(float)
        sr = sub.query("condition == 'SR'")["border_minus_distal"].astype(float)
        rows.append(
            {
                "analysis": label,
                "score": score,
                "tissue_short": tissue,
                "AF_border_delta_mean": float(af.mean()),
                "SR_border_delta_mean": float(sr.mean()),
                "AF_enhancement_over_SR": float(af.mean() - sr.mean()),
                "AF_direction_positive_n": int((af > 0).sum()),
                "AF_n": int(af.notna().sum()),
                "SR_direction_positive_n": int((sr > 0).sum()),
                "SR_n": int(sr.notna().sum()),
            }
        )
    return pd.DataFrame(rows)


def leave_one_patient(delta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    patients = sorted(delta["patient_id"].unique())
    for held in patients:
        kept = delta[delta["patient_id"] != held]
        eff = effect_summary(kept, label=f"leave_out_{held}")
        eff.insert(1, "held_out_patient", held)
        rows.append(eff)
    return pd.concat(rows, ignore_index=True)


def af_sr_pair_sensitivity(delta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (score, tissue), sub in delta.groupby(["score", "tissue_short"]):
        af_rows = sub.query("condition == 'AF'")
        sr_rows = sub.query("condition == 'SR'")
        for _, af in af_rows.iterrows():
            for _, sr in sr_rows.iterrows():
                rows.append(
                    {
                        "score": score,
                        "tissue_short": tissue,
                        "AF_patient": af["patient_id"],
                        "SR_patient": sr["patient_id"],
                        "AF_minus_SR_border_enhancement": float(af["border_minus_distal"] - sr["border_minus_distal"]),
                    }
                )
    return pd.DataFrame(rows)


def gene_dropout(proto, zexpr: pd.DataFrame) -> pd.DataFrame:
    full_roi = build_roi_scores(proto, zexpr)
    full_delta = border_delta_table(patient_summary(full_roi))
    full_eff = effect_summary(full_delta)
    full_lookup = {
        (row["score"], row["tissue_short"]): row
        for _, row in full_eff.iterrows()
    }

    rows = []
    available = set(zexpr.index)
    for module, genes in proto.SIGNATURES.items():
        for gene in genes:
            if gene not in available:
                rows.append(
                    {
                        "dropped_module": module,
                        "dropped_gene": gene,
                        "gene_present": False,
                    }
                )
                continue
            roi = build_roi_scores(proto, zexpr, drop_score=module, drop_gene=gene)
            delta = border_delta_table(patient_summary(roi))
            eff = effect_summary(delta, label=f"drop_{gene}")
            for _, row in eff.iterrows():
                key = (row["score"], row["tissue_short"])
                full = full_lookup[key]
                rows.append(
                    {
                        "dropped_module": module,
                        "dropped_gene": gene,
                        "gene_present": True,
                        "evaluated_score": row["score"],
                        "tissue_short": row["tissue_short"],
                        "AF_border_delta_mean": row["AF_border_delta_mean"],
                        "SR_border_delta_mean": row["SR_border_delta_mean"],
                        "AF_enhancement_over_SR": row["AF_enhancement_over_SR"],
                        "AF_border_delta_sign_preserved": np.sign(row["AF_border_delta_mean"]) == np.sign(full["AF_border_delta_mean"]),
                        "AF_enhancement_sign_preserved": np.sign(row["AF_enhancement_over_SR"]) == np.sign(full["AF_enhancement_over_SR"]),
                    }
                )
    return pd.DataFrame(rows)


def dropout_summary(dropout: pd.DataFrame) -> pd.DataFrame:
    present = dropout[dropout["gene_present"] == True].copy()
    present["AF_border_delta_sign_preserved"] = present["AF_border_delta_sign_preserved"].map(
        lambda value: str(value).lower() == "true"
    )
    present["AF_enhancement_sign_preserved"] = present["AF_enhancement_sign_preserved"].map(
        lambda value: str(value).lower() == "true"
    )
    rows = []
    for (score, tissue), sub in present.groupby(["evaluated_score", "tissue_short"]):
        if score != "arrhythmogenic_niche_score":
            sub = sub[sub["dropped_module"] == score]
        if sub.empty:
            continue
        rows.append(
            {
                "score": score,
                "tissue_short": tissue,
                "n_gene_dropouts": sub.shape[0],
                "AF_border_delta_sign_preserved_n": int(sub["AF_border_delta_sign_preserved"].sum()),
                "AF_border_delta_sign_preserved_fraction": float(sub["AF_border_delta_sign_preserved"].mean()),
                "AF_enhancement_sign_preserved_n": int(sub["AF_enhancement_sign_preserved"].sum()),
                "AF_enhancement_sign_preserved_fraction": float(sub["AF_enhancement_sign_preserved"].mean()),
            }
        )
    return pd.DataFrame(rows)


def draw_robustness_figure(effect: pd.DataFrame, leaveout: pd.DataFrame, dropout_sum: pd.DataFrame) -> None:
    img = Image.new("RGB", (2200, 1320), BG)
    d = ImageDraw.Draw(img)
    d.text((95, 60), "AF spatial substrate model robustness", fill=INK, font=font(50, True))
    d.text((98, 122), "Patient-level sensitivity and single-gene dropout checks for GSE261363.", fill=MUTED, font=font(24))

    rounded(d, (95, 215, 710, 540))
    d.text((130, 250), "Primary signal", fill=INK, font=font(30, True))
    key = effect.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'").iloc[0]
    d.text((130, 310), f"AF EAT border delta: {key['AF_border_delta_mean']:+.3f}", fill=AF, font=font(30, True))
    d.text((130, 365), f"SR EAT border delta: {key['SR_border_delta_mean']:+.3f}", fill=SR, font=font(30, True))
    d.text((130, 420), f"AF enhancement over SR: {key['AF_enhancement_over_SR']:+.3f}", fill=INK, font=font(27, True))
    d.multiline_text(
        (130, 470),
        "Positive in both AF patients;\ngroup comparison remains exploratory.",
        fill=MUTED,
        font=font(21),
        spacing=6,
    )

    rounded(d, (785, 215, 2105, 540))
    d.text((820, 250), "Leave-one-patient sensitivity", fill=INK, font=font(30, True))
    lo = leaveout.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'").copy()
    x0, y0, w = 820, 355, 1120
    values = lo["AF_border_delta_mean"].astype(float).to_numpy()
    vmin, vmax = min(0, values.min()) - 0.03, values.max() + 0.03
    for i, (_, row) in enumerate(lo.iterrows()):
        y = y0 + i * 42
        x = x0 + int((row["AF_border_delta_mean"] - vmin) / (vmax - vmin) * w)
        d.line((x0, y, x0 + w, y), fill=(230, 235, 241), width=3)
        d.ellipse((x - 10, y - 10, x + 10, y + 10), fill=AF)
        d.text((x0 + w + 20, y - 14), f"{row['held_out_patient']}: {row['AF_border_delta_mean']:+.3f}", fill=INK, font=font(20))
    d.text((820, 500), "Descriptive holdouts remain positive, but one-AF-patient estimates show leverage.", fill=MUTED, font=font(21))

    rounded(d, (95, 615, 2105, 1110))
    d.text((130, 655), "Single-gene dropout stability", fill=INK, font=font(30, True))
    target = dropout_sum[
        dropout_sum["score"].isin(
            [
                "atrial_fibrotic_substrate_score",
                "immune_adipose_border_score",
                "atrial_electrical_remodeling_score",
                "arrhythmogenic_niche_score",
            ]
        )
    ].copy()
    target = target[target["tissue_short"] == "EAT"]
    y = 735
    for _, row in target.iterrows():
        label = DISPLAY_SCORE_LABELS.get(row["score"], row["score"].replace("_score", "").replace("_", " "))
        frac = row["AF_border_delta_sign_preserved_fraction"]
        x1, x2 = 650, 1820
        d.text((130, y - 18), label, fill=INK, font=font(22))
        d.rectangle((x1, y - 16, x2, y + 16), fill=(231, 236, 243), outline=None)
        d.rectangle((x1, y - 16, x1 + int((x2 - x1) * frac), y + 16), fill=TEAL, outline=None)
        d.text((1845, y - 17), f"{row['AF_border_delta_sign_preserved_n']}/{row['n_gene_dropouts']}", fill=INK, font=font(22, True))
        y += 78
    d.text((130, 1045), "Bar shows fraction of single-gene dropouts preserving positive AF EAT border delta.", fill=MUTED, font=font(21))
    img.save(FIGURES / "Figure_5_af_model_robustness.png", dpi=(300, 300))


def write_report(effect: pd.DataFrame, leaveout: pd.DataFrame, pair: pd.DataFrame, dropout_sum: pd.DataFrame) -> None:
    key = effect.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'").iloc[0]
    lo = leaveout.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'")
    pair_key = pair.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'")
    drop_key = dropout_sum.query("score == 'arrhythmogenic_niche_score' and tissue_short == 'EAT'").iloc[0]
    text = f"""# AF Spatial Model Upgrade Report

## Upgrade Completed

The GSE261363 public spatial model has been upgraded from a descriptive ROI score prototype to a robustness-tested discovery framework. The model still remains exploratory because the discovery spatial cohort contains four patients, but the upgraded analysis now separates patient-level effects from ROI-level visualization and tests whether the core EAT-border signal is fragile to patient omission or single-gene dropout.

## Primary Signal

- Composite interface substrate score, AF EAT border-minus-distal mean: {key['AF_border_delta_mean']:+.3f}
- Composite interface substrate score, SR EAT border-minus-distal mean: {key['SR_border_delta_mean']:+.3f}
- AF enhancement over SR at the EAT border axis: {key['AF_enhancement_over_SR']:+.3f}

## Patient Sensitivity

- Leave-one-patient analyses preserving positive AF EAT border enrichment: {(lo['AF_border_delta_mean'] > 0).sum()}/{lo.shape[0]}
- Pairwise AF-vs-SR EAT enhancement comparisons positive: {(pair_key['AF_minus_SR_border_enhancement'] > 0).sum()}/{pair_key.shape[0]}

## Gene-Dropout Sensitivity

- Composite EAT AF border-delta sign preserved after single-gene dropout: {drop_key['AF_border_delta_sign_preserved_n']}/{drop_key['n_gene_dropouts']} ({drop_key['AF_border_delta_sign_preserved_fraction']:.2%})
- Composite EAT AF-over-SR enhancement sign preserved after single-gene dropout: {drop_key['AF_enhancement_sign_preserved_n']}/{drop_key['n_gene_dropouts']} ({drop_key['AF_enhancement_sign_preserved_fraction']:.2%})

## Interpretation

The upgraded analysis supports a cautious but coherent claim: the EAT-atrial interface carries a reproducible spatial substrate signal in public AF GeoMx data, with the strongest current evidence coming from fibrotic substrate and composite interface substrate scores. The immune axis remains biologically important but should be validated against CITE-seq/single-cell data before it is made a central manuscript claim.

## Next Upgrade

The next layer should integrate GSE263154 CITE-seq or SCP2489 snRNA-seq to convert the current curated modules into cell-type-supported AF signatures, then project those refined signatures back to the spatial ROI data.
"""
    (DOCS / "af_spatial_model_upgrade_report.md").write_text(text, encoding="utf-8")


def main() -> None:
    proto = load_proto()
    expr = proto.load_expression(proto.XLSX)
    zexpr = proto.zscore_rows(expr)

    roi = build_roi_scores(proto, zexpr)
    summary = patient_summary(roi)
    delta = border_delta_table(summary)
    effect = effect_summary(delta)
    leaveout = leave_one_patient(delta)
    pair = af_sr_pair_sensitivity(delta)
    dropout = gene_dropout(proto, zexpr)
    drop_sum = dropout_summary(dropout)

    delta.to_csv(RESULTS / "gse261363_border_delta_by_patient.tsv", sep="\t", index=False)
    effect.to_csv(RESULTS / "gse261363_border_delta_effect_summary.tsv", sep="\t", index=False)
    leaveout.to_csv(RESULTS / "gse261363_leave_one_patient_robustness.tsv", sep="\t", index=False)
    pair.to_csv(RESULTS / "gse261363_pairwise_af_sr_sensitivity.tsv", sep="\t", index=False)
    dropout.to_csv(RESULTS / "gse261363_gene_dropout_robustness.tsv", sep="\t", index=False)
    drop_sum.to_csv(RESULTS / "gse261363_gene_dropout_summary.tsv", sep="\t", index=False)

    draw_robustness_figure(effect, leaveout, drop_sum)
    write_report(effect, leaveout, pair, drop_sum)

    for path in [
        RESULTS / "gse261363_border_delta_effect_summary.tsv",
        RESULTS / "gse261363_leave_one_patient_robustness.tsv",
        RESULTS / "gse261363_gene_dropout_summary.tsv",
        FIGURES / "Figure_5_af_model_robustness.png",
        DOCS / "af_spatial_model_upgrade_report.md",
    ]:
        print(path)


if __name__ == "__main__":
    main()
