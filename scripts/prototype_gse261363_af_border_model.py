#!/usr/bin/env python3
"""Prototype an interpretable AF spatial border-zone score model on GSE261363.

The analysis uses public NanoString GeoMx DSP data from atrial appendage (AA)
and epicardial adipose tissue (EAT) regions of interest (ROIs). Scores are
exploratory and are intentionally summarized at patient level to avoid treating
technical ROI triplicates as independent clinical samples.
"""

from __future__ import annotations

import csv
import gzip
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"

XLSX = RAW / "GSE261363_All_Data_WTA_1_7_22.xlsx"
SERIES_MATRIX = RAW / "GSE261363_series_matrix.txt.gz"

FONT_REGULAR = "/System/Library/Fonts/Supplemental/Arial.ttf"
FONT_BOLD = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"

SIGNATURES = {
    "atrial_fibrotic_substrate_score": [
        "COL1A1",
        "COL1A2",
        "COL3A1",
        "POSTN",
        "FN1",
        "THBS2",
        "LUM",
        "DCN",
        "ACTA2",
        "TAGLN",
        "TGFBI",
        "CTGF",
        "CCN2",
        "MMP2",
        "TIMP1",
        "SERPINE1",
        "LOXL2",
    ],
    "immune_adipose_border_score": [
        "CD3D",
        "CD3E",
        "CD8A",
        "CD69",
        "PDCD1",
        "CCL5",
        "CXCL13",
        "CXCL9",
        "CXCL10",
        "IFNG",
        "GZMB",
        "LST1",
        "C1QA",
        "C1QB",
        "CD68",
        "TLR2",
        "TLR4",
        "IL1B",
        "NFKBIA",
    ],
    "atrial_electrical_remodeling_score": [
        "NPPA",
        "NPPB",
        "KCNN2",
        "KCNN3",
        "KCNJ2",
        "KCNJ5",
        "CACNA1C",
        "RYR2",
        "ATP2A2",
        "CAMK2D",
        "GJA1",
        "GJA5",
        "SCN5A",
        "HCN4",
        "PITX2",
        "TBX5",
        "ATRNL1",
        "MYH7",
    ],
}

PALETTE = {
    "ink": (34, 39, 46),
    "muted": (104, 116, 132),
    "grid": (224, 229, 235),
    "bg": (250, 251, 253),
    "panel": (255, 255, 255),
    "af": (199, 70, 65),
    "sr": (65, 124, 190),
    "eat": (214, 144, 60),
    "aa": (73, 145, 118),
    "accent": (92, 87, 168),
}

DISPLAY_SCORE_LABELS = {
    "atrial_fibrotic_substrate_score": "atrial fibrotic\nsubstrate",
    "immune_adipose_border_score": "immune-adipose\nborder",
    "atrial_electrical_remodeling_score": "atrial electrical\nremodelling",
    "arrhythmogenic_niche_score": "composite interface\nsubstrate",
}


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    path = FONT_BOLD if bold else FONT_REGULAR
    return ImageFont.truetype(path, size)


def ensure_dirs() -> None:
    for path in [PROCESSED, RESULTS, FIGURES, DOCS]:
        path.mkdir(parents=True, exist_ok=True)


def normalize_title(value: str) -> str:
    return re.sub(r"\s+", "", str(value).replace("|", "|"))


def parse_series_matrix(path: Path) -> pd.DataFrame:
    """Parse GEO series matrix sample metadata into one row per non-control ROI."""
    sample_rows: list[list[str]] = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("!Sample_"):
                sample_rows.append(next(csv.reader([line.rstrip("\n")], delimiter="\t")))

    meta: dict[int, dict[str, str]] = {}
    for row in sample_rows:
        key = row[0].replace("!Sample_", "")
        values = [v.strip('"') for v in row[1:]]
        if key == "characteristics_ch1":
            for i, value in enumerate(values):
                meta.setdefault(i, {})
                if ":" in value:
                    field, item = value.split(":", 1)
                    meta[i][field.strip().lower().replace(" ", "_")] = item.strip()
        else:
            for i, value in enumerate(values):
                meta.setdefault(i, {})[key] = value

    md = pd.DataFrame.from_dict(meta, orient="index")
    md = md.loc[md["title"] != "control"].copy()
    md["roi_number"] = md["roi_number"].astype(int)
    md["sample_key"] = md["title"].map(normalize_title)
    md["condition"] = md["slide_id"].str.extract(r"-(AF|SR)$")
    md["patient_id"] = md["slide_id"].str.extract(r"^(P\d+)")
    md["tissue_short"] = md["tissue"].map(
        {"Atrial appendage": "AA", "Epicardial AT": "EAT"}
    )
    md["area"] = md["area"].str.lower()
    return md[
        [
            "sample_key",
            "title",
            "geo_accession",
            "patient_id",
            "condition",
            "tissue",
            "tissue_short",
            "roi_number",
            "area",
        ]
    ].reset_index(drop=True)


def load_segment_properties(path: Path) -> pd.DataFrame:
    seg = pd.read_excel(path, sheet_name="SegmentProperties")
    seg["sample_key"] = seg["SegmentDisplayName"].map(normalize_title)
    return seg[
        [
            "sample_key",
            "SlideName",
            "SegmentDisplayName",
            "SegmentLabel",
            "AOISurfaceArea",
            "AOINucleiCount",
            "ROICoordinateX",
            "ROICoordinateY",
            "RawReads",
            "AlignedReads",
            "SequencingSaturation",
            "LOQ.(Human.NGS.Whole.Transcriptome.Atlas.RNA)",
        ]
    ]


def load_expression(path: Path) -> pd.DataFrame:
    expr = pd.read_excel(path, sheet_name="Q3_5percfilter")
    expr["TargetName"] = expr["TargetName"].astype(str).str.upper()
    expr = expr.drop_duplicates("TargetName").set_index("TargetName")
    expr.columns = [normalize_title(c) for c in expr.columns]
    return expr.apply(pd.to_numeric, errors="coerce").fillna(0)


def zscore_rows(expr: pd.DataFrame) -> pd.DataFrame:
    log_expr = np.log1p(expr)
    means = log_expr.mean(axis=1)
    stds = log_expr.std(axis=1, ddof=0).replace(0, np.nan)
    return log_expr.sub(means, axis=0).div(stds, axis=0).fillna(0)


def compute_scores(zexpr: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    scores = {}
    inventory = []
    available = set(zexpr.index)
    for score_name, genes in SIGNATURES.items():
        present = [gene for gene in genes if gene in available]
        missing = [gene for gene in genes if gene not in available]
        if not present:
            raise ValueError(f"No genes available for {score_name}")
        scores[score_name] = zexpr.loc[present].mean(axis=0)
        for gene in genes:
            inventory.append(
                {
                    "score": score_name,
                    "gene": gene,
                    "present_in_q3_5percfilter": gene in available,
                }
            )
        inventory.append(
            {
                "score": score_name,
                "gene": f"PRESENT_TOTAL={len(present)};MISSING_TOTAL={len(missing)}",
                "present_in_q3_5percfilter": True,
            }
        )
    score_df = pd.DataFrame(scores)
    score_df["arrhythmogenic_niche_score"] = score_df[
        [
            "atrial_fibrotic_substrate_score",
            "immune_adipose_border_score",
            "atrial_electrical_remodeling_score",
        ]
    ].mean(axis=1)
    return score_df, pd.DataFrame(inventory)


def cohens_d(group_a: pd.Series, group_b: pd.Series) -> float:
    a = group_a.dropna().astype(float).to_numpy()
    b = group_b.dropna().astype(float).to_numpy()
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    pooled = math.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    if pooled == 0:
        return float("nan")
    return float((a.mean() - b.mean()) / pooled)


def signed_direction(values: pd.Series) -> str:
    vals = values.dropna().to_numpy()
    if len(vals) == 0:
        return "NA"
    if np.all(vals > 0):
        return "all_positive"
    if np.all(vals < 0):
        return "all_negative"
    return "mixed"


def summarize_scores(roi_scores: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    score_cols = [c for c in roi_scores.columns if c.endswith("_score")]
    patient_summary = (
        roi_scores.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[score_cols]
        .mean()
        .sort_values(["condition", "patient_id", "tissue_short", "area"])
    )

    condition_summary = (
        patient_summary.groupby(["condition", "tissue_short", "area"], as_index=False)[score_cols]
        .agg(["mean", "std"])
    )
    condition_summary.columns = [
        "_".join([str(x) for x in col if x]) if isinstance(col, tuple) else col
        for col in condition_summary.columns
    ]

    contrasts = []
    for score in score_cols:
        for tissue in ["AA", "EAT"]:
            wide = patient_summary[patient_summary["tissue_short"] == tissue].pivot_table(
                index=["patient_id", "condition"],
                columns="area",
                values=score,
                aggfunc="mean",
            )
            if {"border", "distal"}.issubset(wide.columns):
                wide["border_minus_distal"] = wide["border"] - wide["distal"]
                for condition in ["AF", "SR"]:
                    vals = wide.reset_index().query("condition == @condition")[
                        "border_minus_distal"
                    ]
                    contrasts.append(
                        {
                            "contrast": "border_minus_distal",
                            "score": score,
                            "tissue_short": tissue,
                            "condition": condition,
                            "n_patients": int(vals.notna().sum()),
                            "mean_delta": float(vals.mean()),
                            "direction": signed_direction(vals),
                        }
                    )

            for area in ["border", "distal"]:
                af_vals = patient_summary.query(
                    "condition == 'AF' and tissue_short == @tissue and area == @area"
                )[score]
                sr_vals = patient_summary.query(
                    "condition == 'SR' and tissue_short == @tissue and area == @area"
                )[score]
                contrasts.append(
                    {
                        "contrast": "AF_minus_SR",
                        "score": score,
                        "tissue_short": tissue,
                        "area": area,
                        "n_AF": int(af_vals.notna().sum()),
                        "n_SR": int(sr_vals.notna().sum()),
                        "mean_delta": float(af_vals.mean() - sr_vals.mean()),
                        "cohens_d": cohens_d(af_vals, sr_vals),
                    }
                )
    return patient_summary, condition_summary, pd.DataFrame(contrasts)


def value_to_color(value: float, vmin: float, vmax: float) -> tuple[int, int, int]:
    if vmax <= vmin:
        frac = 0.5
    else:
        frac = max(0, min(1, (value - vmin) / (vmax - vmin)))
    # blue-white-red, restrained for print.
    if frac < 0.5:
        t = frac / 0.5
        return tuple(int((1 - t) * b + t * w) for b, w in zip((72, 118, 183), (247, 247, 247)))
    t = (frac - 0.5) / 0.5
    return tuple(int((1 - t) * w + t * r) for w, r in zip((247, 247, 247), (190, 64, 58)))


def draw_rounded_rect(draw: ImageDraw.ImageDraw, xy, radius, fill, outline=None, width=1):
    draw.rounded_rectangle(xy, radius=radius, fill=fill, outline=outline, width=width)


def draw_workflow_figure() -> None:
    img = Image.new("RGB", (2200, 1250), PALETTE["bg"])
    d = ImageDraw.Draw(img)
    title_font = font(54, True)
    h_font = font(32, True)
    body_font = font(25)
    small_font = font(21)

    d.text((105, 70), "Public-data spatial modelling framework for AF substrate programs", fill=PALETTE["ink"], font=title_font)
    d.text((108, 135), "Public GeoMx DSP data: atrial appendage and epicardial adipose tissue border regions", fill=PALETTE["muted"], font=body_font)

    boxes = [
        (120, 250, 500, 540, "Public AF spatial data", "GSE261363\n4 patients: 2 AF, 2 SR\n48 tissue ROIs"),
        (615, 250, 995, 540, "Spatial ROI model", "Atrial appendage vs EAT\nBorder vs distal\nPatient-level summaries"),
        (1110, 250, 1490, 540, "Three interpretable axes", "Fibrotic substrate\nImmune-adipose border\nElectrical remodelling"),
        (1605, 250, 1985, 540, "Interface output", "Composite interface\nsubstrate score with\ntransparent gene modules"),
    ]
    for x1, y1, x2, y2, h, body in boxes:
        draw_rounded_rect(d, (x1, y1, x2, y2), 16, PALETTE["panel"], (205, 213, 224), 2)
        d.text((x1 + 34, y1 + 34), h, fill=PALETTE["ink"], font=h_font)
        d.multiline_text((x1 + 34, y1 + 95), body, fill=PALETTE["muted"], font=body_font, spacing=13)
    for x in [535, 1030, 1525]:
        d.line((x, 395, x + 50, 395), fill=PALETTE["accent"], width=6)
        d.polygon([(x + 50, 395), (x + 30, 382), (x + 30, 408)], fill=PALETTE["accent"])

    draw_rounded_rect(d, (120, 665, 1985, 1085), 18, (255, 255, 255), (205, 213, 224), 2)
    d.text((160, 710), "Model outputs and manuscript logic", fill=PALETTE["ink"], font=h_font)
    outputs = [
        ("Atrial fibrotic substrate score", "Collagen, matrix remodelling, myofibroblast activation"),
        ("Immune-adipose border score", "T-cell/macrophage inflammatory activity at EAT-AA interface"),
        ("Atrial electrical remodelling score", "Atrial stress, calcium handling, conduction-related genes"),
        ("Composite interface substrate score", "Mean of the three standardized axes; used as an interpretable spatial field"),
    ]
    y = 775
    for i, (name, desc) in enumerate(outputs):
        color = [PALETTE["aa"], PALETTE["eat"], PALETTE["accent"], PALETTE["af"]][i]
        d.ellipse((170, y + 5, 194, y + 29), fill=color)
        d.text((215, y), name, fill=PALETTE["ink"], font=body_font)
        d.text((720, y), desc, fill=PALETTE["muted"], font=body_font)
        y += 70
    d.text((160, 1030), "Primary quantitative unit: patient-level mean; individual ROIs are not treated as independent patients.", fill=PALETTE["muted"], font=small_font)
    img.save(FIGURES / "Figure_1_af_spatial_model_workflow.png", dpi=(300, 300))


def draw_roi_map(roi_scores: pd.DataFrame) -> None:
    score = "arrhythmogenic_niche_score"
    img = Image.new("RGB", (2200, 1320), PALETTE["bg"])
    d = ImageDraw.Draw(img)
    d.text((95, 60), "GSE261363 spatial ROI maps: interface substrate score", fill=PALETTE["ink"], font=font(50, True))
    d.text((98, 125), "Each point is one GeoMx ROI; shape encodes tissue side and outline encodes AF/SR.", fill=PALETTE["muted"], font=font(24))

    vals = roi_scores[score].astype(float)
    vmin, vmax = float(vals.quantile(0.05)), float(vals.quantile(0.95))
    panels = [("P161_P167", 95, 235), ("P175_P187", 1160, 235)]
    for slide, x0, y0 in panels:
        sub = roi_scores[roi_scores["SlideName"] == slide].copy()
        draw_rounded_rect(d, (x0, y0, x0 + 950, y0 + 900), 18, PALETTE["panel"], (205, 213, 224), 2)
        d.text((x0 + 34, y0 + 28), slide, fill=PALETTE["ink"], font=font(32, True))
        if sub.empty:
            continue
        minx, maxx = sub["ROICoordinateX"].min(), sub["ROICoordinateX"].max()
        miny, maxy = sub["ROICoordinateY"].min(), sub["ROICoordinateY"].max()
        px1, py1, px2, py2 = x0 + 80, y0 + 120, x0 + 870, y0 + 800
        d.rectangle((px1, py1, px2, py2), outline=PALETTE["grid"], width=2)
        for _, row in sub.iterrows():
            px = px1 + (row["ROICoordinateX"] - minx) / max(maxx - minx, 1) * (px2 - px1)
            py = py1 + (row["ROICoordinateY"] - miny) / max(maxy - miny, 1) * (py2 - py1)
            color = value_to_color(float(row[score]), vmin, vmax)
            outline = PALETTE["af"] if row["condition"] == "AF" else PALETTE["sr"]
            r = 22 if row["area"] == "border" else 16
            if row["tissue_short"] == "AA":
                d.ellipse((px - r, py - r, px + r, py + r), fill=color, outline=outline, width=5)
            else:
                d.rectangle((px - r, py - r, px + r, py + r), fill=color, outline=outline, width=5)
            d.text((px + r + 5, py - 10), row["patient_id"], fill=PALETTE["muted"], font=font(15))
        d.text((x0 + 34, y0 + 825), "circle: atrial appendage; square: EAT; larger: border ROI", fill=PALETTE["muted"], font=font(20))

    # Color scale.
    x, y = 720, 1190
    d.text((95, y - 5), "Score scale", fill=PALETTE["ink"], font=font(24, True))
    for i in range(420):
        c = value_to_color(vmin + (vmax - vmin) * i / 419, vmin, vmax)
        d.line((x + i, y, x + i, y + 26), fill=c)
    d.rectangle((x, y, x + 420, y + 26), outline=(180, 188, 198), width=1)
    d.text((x, y + 38), f"{vmin:.2f}", fill=PALETTE["muted"], font=font(18))
    d.text((x + 370, y + 38), f"{vmax:.2f}", fill=PALETTE["muted"], font=font(18))
    d.text((1260, y - 5), "Outline: AF red, SR blue", fill=PALETTE["muted"], font=font(22))
    img.save(FIGURES / "Figure_2_gse261363_roi_niche_map.png", dpi=(300, 300))


def draw_heatmap(patient_summary: pd.DataFrame) -> None:
    score_cols = [
        "atrial_fibrotic_substrate_score",
        "immune_adipose_border_score",
        "atrial_electrical_remodeling_score",
        "arrhythmogenic_niche_score",
    ]
    grouped = patient_summary.groupby(["condition", "tissue_short", "area"])[score_cols].mean().reset_index()
    rows = []
    for condition in ["AF", "SR"]:
        for tissue in ["AA", "EAT"]:
            for area in ["border", "distal"]:
                rows.append((condition, tissue, area))
    mat = []
    labels = []
    for condition, tissue, area in rows:
        rec = grouped.query("condition == @condition and tissue_short == @tissue and area == @area")
        if rec.empty:
            mat.append([np.nan] * len(score_cols))
        else:
            mat.append([float(rec.iloc[0][s]) for s in score_cols])
        labels.append(f"{condition} | {tissue} | {area}")
    arr = np.array(mat, dtype=float)
    vmin, vmax = float(np.nanquantile(arr, 0.05)), float(np.nanquantile(arr, 0.95))

    img = Image.new("RGB", (2200, 1200), PALETTE["bg"])
    d = ImageDraw.Draw(img)
    d.text((100, 70), "Patient-level mean scores by rhythm, tissue side and spatial region", fill=PALETTE["ink"], font=font(48, True))
    d.text((102, 135), "Values are means of patient-level summaries; ROI triplicates are not counted as independent patients.", fill=PALETTE["muted"], font=font(23))
    x0, y0 = 560, 260
    cell_w, cell_h = 330, 82
    for j, score in enumerate(score_cols):
        label = DISPLAY_SCORE_LABELS.get(score, score.replace("_score", "").replace("_", "\n"))
        d.multiline_text((x0 + j * cell_w + 20, y0 - 95), label, fill=PALETTE["ink"], font=font(20, True), spacing=3)
    for i, label in enumerate(labels):
        d.text((120, y0 + i * cell_h + 24), label, fill=PALETTE["ink"], font=font(24))
        for j in range(len(score_cols)):
            val = arr[i, j]
            color = (240, 242, 246) if np.isnan(val) else value_to_color(float(val), vmin, vmax)
            d.rectangle(
                (x0 + j * cell_w, y0 + i * cell_h, x0 + (j + 1) * cell_w - 6, y0 + (i + 1) * cell_h - 6),
                fill=color,
                outline=(255, 255, 255),
                width=3,
            )
            if not np.isnan(val):
                d.text((x0 + j * cell_w + 118, y0 + i * cell_h + 25), f"{val:.2f}", fill=PALETTE["ink"], font=font(23, True))
    img.save(FIGURES / "Figure_3_af_score_heatmap.png", dpi=(300, 300))


def draw_effects(contrasts: pd.DataFrame, patient_summary: pd.DataFrame) -> None:
    target = contrasts[
        (contrasts["contrast"] == "border_minus_distal")
        & (contrasts["score"].isin(["atrial_fibrotic_substrate_score", "immune_adipose_border_score", "arrhythmogenic_niche_score"]))
    ].copy()
    patient_points = []
    for score in target["score"].unique():
        for patient, sub in patient_summary.groupby("patient_id", observed=True):
            for tissue in ["AA", "EAT"]:
                tmp = sub[sub["tissue_short"] == tissue]
                wide = tmp.pivot_table(index=["patient_id", "condition"], columns="area", values=score, aggfunc="mean")
                if {"border", "distal"}.issubset(wide.columns):
                    rec = wide.reset_index().iloc[0]
                    patient_points.append(
                        {
                            "patient_id": patient,
                            "condition": rec["condition"],
                            "tissue_short": tissue,
                            "score": score,
                            "border_minus_distal": float(rec["border"] - rec["distal"]),
                        }
                    )
    point_df = pd.DataFrame(patient_points)
    img = Image.new("RGB", (2200, 1200), PALETTE["bg"])
    d = ImageDraw.Draw(img)
    d.text((95, 70), "Border enrichment effects in AF and SR patients", fill=PALETTE["ink"], font=font(48, True))
    d.text((98, 135), "Delta = border mean minus distal mean; dots show individual patients and bars show patient-level means.", fill=PALETTE["muted"], font=font(23))
    x0, y0, w, h = 210, 260, 1780, 700
    y_positions = np.linspace(y0 + 90, y0 + h - 90, len(target))
    point_vals = point_df["border_minus_distal"] if not point_df.empty else pd.Series(dtype=float)
    minv = min(target["mean_delta"].min(), point_vals.min() if not point_vals.empty else target["mean_delta"].min())
    maxv = max(target["mean_delta"].max(), point_vals.max() if not point_vals.empty else target["mean_delta"].max())
    lim = max(abs(minv), abs(maxv), 0.1) * 1.15

    for idx, (y, (_, row)) in enumerate(zip(y_positions, target.iterrows())):
        val = float(row["mean_delta"])
        x = x0 + w / 2 + (val / lim) * (w / 2)
        color = PALETTE["af"] if row["condition"] == "AF" else PALETTE["sr"]
        d.line((x0 + w / 2, y, x, y), fill=color, width=10)
        d.ellipse((x - 12, y - 12, x + 12, y + 12), fill=color)
        sub_points = point_df[
            (point_df["condition"] == row["condition"])
            & (point_df["tissue_short"] == row["tissue_short"])
            & (point_df["score"] == row["score"])
        ].copy()
        for point_idx, point in enumerate(sub_points.itertuples(index=False)):
            px = x0 + w / 2 + (float(point.border_minus_distal) / lim) * (w / 2)
            py = y + (-18 if point_idx % 2 == 0 else 18)
            d.ellipse((px - 9, py - 9, px + 9, py + 9), fill=PALETTE["panel"], outline=color, width=3)
            d.text((px + 12, py - 11), point.patient_id, fill=PALETTE["muted"], font=font(15))
        label = f"{row['condition']} {row['tissue_short']} | {DISPLAY_SCORE_LABELS.get(row['score'], row['score']).replace(chr(10), ' ')}"
        d.text((x0, y - 36), label, fill=PALETTE["ink"], font=font(22))
        d.text((x + 22 if val >= 0 else x - 115, y - 15), f"{val:+.2f}", fill=PALETTE["ink"], font=font(22, True))
    d.line((x0 + w / 2, y0, x0 + w / 2, y0 + h), fill=(145, 154, 166), width=2)
    d.text((x0 + w / 2 - 9, y0 + h + 24), "0", fill=PALETTE["muted"], font=font(20))
    d.text((x0, 1010), "Left: distal-enriched        Right: border-enriched", fill=PALETTE["muted"], font=font(24))
    img.save(FIGURES / "Figure_4_border_enrichment_effects.png", dpi=(300, 300))


def write_dataset_inventory(metadata: pd.DataFrame, inventory: pd.DataFrame) -> None:
    dataset = pd.DataFrame(
        [
            {
                "dataset": "GSE261363",
                "modality": "NanoString GeoMx DSP spatial transcriptomics",
                "organism": "Homo sapiens",
                "tissue": "Right atrial appendage with surrounding epicardial adipose tissue",
                "patients": metadata["patient_id"].nunique(),
                "AF_patients": metadata.query("condition == 'AF'")["patient_id"].nunique(),
                "SR_patients": metadata.query("condition == 'SR'")["patient_id"].nunique(),
                "ROIs": metadata.shape[0],
                "primary_use": "Spatial modelling of AF EAT-atrial border substrate scores",
                "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261363",
            },
            {
                "dataset": "SCP2489 / Nat Commun 2024",
                "modality": "Human left atrial snRNA-seq",
                "organism": "Homo sapiens",
                "tissue": "Left atrium",
                "patients": 34,
                "AF_patients": 18,
                "SR_patients": 16,
                "ROIs": "",
                "primary_use": "Cell-state refinement layer",
                "source_url": "https://singlecell.broadinstitute.org/single_cell/study/SCP2489/large-scale-single-nuclei-profiling-identifies-role-for-atrnl1-in-atrial-fibrillation",
            },
            {
                "dataset": "GSE238242",
                "modality": "Human LAA single-nucleus multiome",
                "organism": "Homo sapiens",
                "tissue": "Left atrial appendage",
                "patients": 7,
                "AF_patients": 3,
                "SR_patients": 4,
                "ROIs": "",
                "primary_use": "Single-nucleus cell-state refinement layer",
                "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE238242",
            },
        ]
    )
    dataset.to_csv(DOCS / "af_dataset_inventory.tsv", sep="\t", index=False)
    inventory.to_csv(DOCS / "af_signature_gene_inventory.tsv", sep="\t", index=False)


def write_brief_report(contrasts: pd.DataFrame, patient_summary: pd.DataFrame) -> None:
    key = contrasts[
        (contrasts["contrast"] == "border_minus_distal")
        & (contrasts["score"] == "arrhythmogenic_niche_score")
    ].sort_values(["condition", "tissue_short"])
    lines = [
        "# AF Spatial Border Model Prototype",
        "",
        "## Current Model",
        "",
        "This prototype reframes the previous myocardial infarction border-zone idea for atrial fibrillation as an interpretable spatial model of the EAT-atrial appendage interface. The primary public discovery dataset is GSE261363, a GeoMx DSP dataset with atrial appendage and epicardial adipose tissue ROIs sampled at border and distal regions from two AF and two sinus-rhythm patients.",
        "",
        "Primary score outputs:",
        "",
        "- `atrial_fibrotic_substrate_score`",
        "- `immune_adipose_border_score`",
        "- `atrial_electrical_remodeling_score`",
        "- `interface_substrate_score`, the mean of the three standardized axes",
        "",
        "## Immediate Result Readout",
        "",
        "Patient-level border-minus-distal deltas for the composite score:",
        "",
    ]
    for _, row in key.iterrows():
        lines.append(
            f"- {row['condition']} {row['tissue_short']}: mean delta {row['mean_delta']:+.3f}, direction {row['direction']}."
        )
    lines.extend(
        [
            "",
            "## Interpretation Guardrails",
            "",
            "- This is a discovery prototype, not a clinical prediction model yet, because the spatial dataset has four patients.",
            "- ROI-level maps are used for spatial visualization; patient-level means are the main statistical unit.",
            "- The EAT-border inflammatory mechanism is strongly supported by the original Nature Cardiovascular Research study, but several TRM genes are absent after the public Q3/5% filtering, so the immune module should be validated using the paired CITE-seq dataset GSE263154 before final submission.",
            "",
            "## Next Required Step",
            "",
            "Integrate SCP2489 or GSE238242 to refine cell-type-specific AF signatures, then project those signatures back onto GSE261363 spatial ROIs. This will convert the current public-data prototype into a stronger cross-modality AF substrate model.",
            "",
        ]
    )
    (DOCS / "af_spatial_model_prototype_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ensure_dirs()
    metadata = parse_series_matrix(SERIES_MATRIX)
    segments = load_segment_properties(XLSX)
    expr = load_expression(XLSX)
    zexpr = zscore_rows(expr)
    score_df, gene_inventory = compute_scores(zexpr)
    score_df.index.name = "sample_key"

    roi_scores = (
        metadata.merge(segments, on="sample_key", how="left")
        .merge(score_df.reset_index(), on="sample_key", how="left")
        .sort_values(["condition", "patient_id", "roi_number"])
    )
    score_cols = [c for c in roi_scores.columns if c.endswith("_score")]
    roi_scores[score_cols] = roi_scores[score_cols].apply(pd.to_numeric)

    patient_summary, condition_summary, contrasts = summarize_scores(roi_scores)

    roi_scores.to_csv(PROCESSED / "gse261363_roi_scores.tsv", sep="\t", index=False)
    patient_summary.to_csv(RESULTS / "gse261363_patient_level_score_summary.tsv", sep="\t", index=False)
    condition_summary.to_csv(RESULTS / "gse261363_condition_level_score_summary.tsv", sep="\t", index=False)
    contrasts.to_csv(RESULTS / "gse261363_model_contrasts.tsv", sep="\t", index=False)

    write_dataset_inventory(metadata, gene_inventory)
    write_brief_report(contrasts, patient_summary)
    draw_workflow_figure()
    draw_roi_map(roi_scores)
    draw_heatmap(patient_summary)
    draw_effects(contrasts, patient_summary)

    print("Wrote:")
    for path in [
        PROCESSED / "gse261363_roi_scores.tsv",
        RESULTS / "gse261363_patient_level_score_summary.tsv",
        RESULTS / "gse261363_model_contrasts.tsv",
        DOCS / "af_spatial_model_prototype_report.md",
        FIGURES / "Figure_1_af_spatial_model_workflow.png",
        FIGURES / "Figure_2_gse261363_roi_niche_map.png",
        FIGURES / "Figure_3_af_score_heatmap.png",
        FIGURES / "Figure_4_border_enrichment_effects.png",
    ]:
        print(f"- {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
