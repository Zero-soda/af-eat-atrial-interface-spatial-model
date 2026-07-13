#!/usr/bin/env python3
"""Additional transparency and tissue-composition sensitivity analyses.

These analyses were added after tutor review. They do not replace the primary
model; they make patient-level values auditable and test whether the EAT-border
signal is obviously dependent on cross-tissue z-scoring or one composite axis.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "prototype_gse261363_af_border_model.py"
RESULTS = ROOT / "results"
PROCESSED = ROOT / "data" / "processed"
SUPP = ROOT / "supplementary_tables"
DOCS = ROOT / "docs"

ORIGINAL_DISPLAY = {
    "atrial_fibrotic_substrate_score": "atrial_fibrotic_substrate_score",
    "immune_adipose_border_score": "immune_adipose_border_score",
    "atrial_electrical_remodeling_score": "atrial_electrical_remodelling_score",
    "arrhythmogenic_niche_score": "composite_interface_substrate_score",
}


def load_proto():
    spec = importlib.util.spec_from_file_location("af_proto", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def add_composite_variants(scores: pd.DataFrame) -> pd.DataFrame:
    out = scores.copy()
    out["composite_without_electrical_score"] = out[
        ["atrial_fibrotic_substrate_score", "immune_adipose_border_score"]
    ].mean(axis=1)
    out["composite_without_immune_score"] = out[
        ["atrial_fibrotic_substrate_score", "atrial_electrical_remodeling_score"]
    ].mean(axis=1)
    out["fibrotic_only_score"] = out["atrial_fibrotic_substrate_score"]
    out["electrical_only_score"] = out["atrial_electrical_remodeling_score"]
    out["immune_only_score"] = out["immune_adipose_border_score"]
    return out


def merge_roi(metadata: pd.DataFrame, segments: pd.DataFrame, scores: pd.DataFrame) -> pd.DataFrame:
    tmp = scores.copy()
    tmp.index.name = "sample_key"
    roi = (
        metadata.merge(segments, on="sample_key", how="left")
        .merge(tmp.reset_index(), on="sample_key", how="left")
        .sort_values(["condition", "patient_id", "roi_number"])
    )
    score_cols = [c for c in roi.columns if c.endswith("_score")]
    roi[score_cols] = roi[score_cols].apply(pd.to_numeric)
    return roi


def patient_delta(summary: pd.DataFrame, score_cols: list[str], source: str) -> pd.DataFrame:
    rows = []
    for score in score_cols:
        for (patient, condition, tissue), sub in summary.groupby(
            ["patient_id", "condition", "tissue_short"], observed=True
        ):
            wide = sub.pivot_table(index=["patient_id", "condition", "tissue_short"], columns="area", values=score)
            if {"border", "distal"}.issubset(wide.columns):
                rec = wide.reset_index().iloc[0]
                rows.append(
                    {
                        "source": source,
                        "patient_id": patient,
                        "condition": condition,
                        "tissue_short": tissue,
                        "score": ORIGINAL_DISPLAY.get(score, score),
                        "border_mean": float(rec["border"]),
                        "distal_mean": float(rec["distal"]),
                        "border_minus_distal": float(rec["border"] - rec["distal"]),
                    }
                )
    return pd.DataFrame(rows)


def mean_delta(delta: pd.DataFrame, source: str) -> pd.DataFrame:
    return (
        delta.groupby(["source", "condition", "tissue_short", "score"], as_index=False)["border_minus_distal"]
        .agg(["mean", "min", "max", "count"])
        .reset_index()
        .rename(
            columns={
                "mean": "mean_border_minus_distal",
                "min": "min_patient_delta",
                "max": "max_patient_delta",
                "count": "n_patients",
            }
        )
        .assign(source_group=source)
    )


def adipocyte_interface_adjustment(
    roi: pd.DataFrame,
    outcome: str,
    context: str,
) -> pd.DataFrame:
    """Residualize an EAT outcome against adipocyte-interface transcripts.

    Both variables are centred within patient before fitting a single slope.
    The resulting border-minus-distal values are descriptive sensitivity
    diagnostics and are not treated as independent ROI-level inference.
    """
    required = {
        "sample_key",
        "patient_id",
        "condition",
        "tissue_short",
        "area",
        outcome,
        "adipocyte_interface_state",
    }
    missing = required.difference(roi.columns)
    if missing:
        raise ValueError(f"Missing columns for adipocyte-interface adjustment: {sorted(missing)}")

    eat = roi.loc[roi["tissue_short"] == "EAT", list(required)].dropna().copy()
    eat["outcome_centered"] = eat[outcome] - eat.groupby("patient_id")[outcome].transform("mean")
    eat["adipocyte_centered"] = eat["adipocyte_interface_state"] - eat.groupby("patient_id")[
        "adipocyte_interface_state"
    ].transform("mean")
    denominator = float(np.square(eat["adipocyte_centered"]).sum())
    beta = (
        float((eat["outcome_centered"] * eat["adipocyte_centered"]).sum()) / denominator
        if denominator > 0
        else 0.0
    )
    eat["adjusted_score"] = eat["outcome_centered"] - beta * eat["adipocyte_centered"]

    area_means = (
        eat.groupby(["patient_id", "condition", "area"], as_index=False)["adjusted_score"]
        .mean()
        .pivot(index=["patient_id", "condition"], columns="area", values="adjusted_score")
        .reset_index()
    )
    area_means["border_minus_distal_adjusted"] = area_means["border"] - area_means["distal"]
    area_means = area_means.rename(
        columns={"border": "border_mean_adjusted", "distal": "distal_mean_adjusted"}
    )
    area_means.insert(0, "scoring_context", context)
    area_means.insert(1, "outcome", ORIGINAL_DISPLAY.get(outcome, outcome))
    area_means.insert(2, "adjustment_covariate", "adipocyte_interface_state")
    area_means.insert(3, "adjustment_model", "within-patient centered residualization")
    area_means.insert(4, "adjustment_beta", beta)
    return area_means


def main() -> None:
    SUPP.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    proto = load_proto()
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    expr = proto.load_expression(proto.XLSX)

    # Primary all-ROI scoring with additional composite variants.
    zexpr_all = proto.zscore_rows(expr)
    scores_all, _ = proto.compute_scores(zexpr_all)
    scores_all = add_composite_variants(scores_all)
    roi_all = merge_roi(metadata, segments, scores_all)
    score_cols_all = [c for c in roi_all.columns if c.endswith("_score")]
    summary_all = (
        roi_all.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[score_cols_all]
        .mean()
        .sort_values(["condition", "patient_id", "tissue_short", "area"])
    )
    delta_all = patient_delta(summary_all, score_cols_all, "all_roi_zscore")

    # Within-tissue z-scoring: tests whether EAT border signal survives when
    # standardization is performed inside EAT or AA rather than across all ROIs.
    within_rows = []
    roi_within_eat = None
    for tissue in ["EAT", "AA"]:
        keys = metadata.loc[metadata["tissue_short"] == tissue, "sample_key"].tolist()
        zexpr_tissue = proto.zscore_rows(expr[keys])
        scores_tissue, _ = proto.compute_scores(zexpr_tissue)
        scores_tissue = add_composite_variants(scores_tissue)
        roi_tissue = merge_roi(metadata[metadata["tissue_short"] == tissue].copy(), segments, scores_tissue)
        tissue_score_cols = [c for c in roi_tissue.columns if c.endswith("_score")]
        summary_tissue = (
            roi_tissue.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[tissue_score_cols]
            .mean()
            .sort_values(["condition", "patient_id", "tissue_short", "area"])
        )
        within_rows.append(patient_delta(summary_tissue, tissue_score_cols, f"within_{tissue}_zscore"))
        if tissue == "EAT":
            roi_within_eat = roi_tissue.copy()
    delta_within = pd.concat(within_rows, ignore_index=True)

    # Patient-level audit table: original and refined module summaries.
    refined = pd.read_csv(RESULTS / "gse261363_refined_patient_summary.tsv", sep="\t")
    refined_scores = [c for c in refined.columns if c.endswith("_state") or c == "refined_cell_state_substrate_score"]
    refined_delta = patient_delta(refined, refined_scores, "refined_cell_state_projection")
    audit = pd.concat([delta_all, refined_delta], ignore_index=True)
    audit.to_csv(SUPP / "Supplementary_Table_4_patient_level_border_delta_audit.tsv", sep="\t", index=False)

    # Tissue-composition and composite-axis sensitivity summary.
    sensitivity_delta = pd.concat([delta_all, delta_within], ignore_index=True)
    keep_scores = {
        "atrial_fibrotic_substrate_score",
        "immune_adipose_border_score",
        "atrial_electrical_remodelling_score",
        "composite_interface_substrate_score",
        "composite_without_electrical_score",
        "composite_without_immune_score",
        "fibrotic_only_score",
        "electrical_only_score",
        "immune_only_score",
    }
    sensitivity_delta = sensitivity_delta[sensitivity_delta["score"].isin(keep_scores)].copy()
    sensitivity = (
        sensitivity_delta.groupby(["source", "condition", "tissue_short", "score"], as_index=False)[
            "border_minus_distal"
        ]
        .agg(["mean", "min", "max", "count"])
        .reset_index()
        .rename(
            columns={
                "mean": "mean_border_minus_distal",
                "min": "min_patient_delta",
                "max": "max_patient_delta",
                "count": "n_patients",
            }
        )
    )

    # Module correlations clarify whether the three original axes behave as
    # distinct signals or a single shared transcriptional gradient.
    corr_rows = []
    axes = [
        "atrial_fibrotic_substrate_score",
        "immune_adipose_border_score",
        "atrial_electrical_remodeling_score",
    ]
    for context, frame in [
        ("roi_level_all_rois", roi_all),
        ("patient_area_mean", summary_all),
    ]:
        corr = frame[axes].corr(method="pearson")
        for i, a in enumerate(axes):
            for b in axes[i + 1 :]:
                corr_rows.append(
                    {
                        "analysis_type": "module_correlation",
                        "source": context,
                        "condition": "all",
                        "tissue_short": "all",
                        "score": f"{ORIGINAL_DISPLAY.get(a, a)} vs {ORIGINAL_DISPLAY.get(b, b)}",
                        "mean_border_minus_distal": float(corr.loc[a, b]),
                        "min_patient_delta": "",
                        "max_patient_delta": "",
                        "n_patients": frame.shape[0],
                    }
                )
    sensitivity["analysis_type"] = "border_delta_sensitivity"
    sensitivity = sensitivity[
        [
            "analysis_type",
            "source",
            "condition",
            "tissue_short",
            "score",
            "mean_border_minus_distal",
            "min_patient_delta",
            "max_patient_delta",
            "n_patients",
        ]
    ]
    sensitivity = pd.concat([sensitivity, pd.DataFrame(corr_rows)], ignore_index=True)
    sensitivity.to_csv(SUPP / "Supplementary_Table_5_tissue_composition_sensitivity.tsv", sep="\t", index=False)

    # Additional composition diagnostic: residualize EAT scores against the
    # independently defined adipocyte-interface transcript module after
    # centring both variables within patient. This is not a cell-proportion
    # estimate and is reported only as a descriptive sensitivity analysis.
    refined_roi = pd.read_csv(PROCESSED / "gse261363_refined_roi_scores.tsv", sep="\t")
    adipocyte_covariate = refined_roi[["sample_key", "adipocyte_interface_state"]].drop_duplicates("sample_key")
    adjustment_frames = []
    for frame, outcome, context in [
        (roi_all, "arrhythmogenic_niche_score", "all_roi_zscore"),
        (roi_within_eat, "arrhythmogenic_niche_score", "within_EAT_zscore"),
        (refined_roi, "refined_cell_state_substrate_score", "refined_cell_state_projection"),
    ]:
        if frame is None:
            continue
        adjusted_frame = frame.copy()
        if "adipocyte_interface_state" not in adjusted_frame.columns:
            adjusted_frame = adjusted_frame.merge(adipocyte_covariate, on="sample_key", how="left")
        adjustment_frames.append(adipocyte_interface_adjustment(adjusted_frame, outcome, context))
    adipocyte_adjusted = pd.concat(adjustment_frames, ignore_index=True)
    adipocyte_adjusted.to_csv(
        RESULTS / "gse261363_adipocyte_interface_adjusted_sensitivity.tsv", sep="\t", index=False
    )
    adipocyte_adjusted.to_csv(
        SUPP / "Supplementary_Table_6_adipocyte_interface_adjusted_sensitivity.tsv",
        sep="\t",
        index=False,
    )

    # Short machine-readable summary for manuscript editing.
    key = sensitivity.query(
        "analysis_type == 'border_delta_sensitivity' and tissue_short == 'EAT' and condition == 'AF'"
    )
    lines = ["# Tutor Revision Sensitivity Summary", ""]
    for source in ["all_roi_zscore", "within_EAT_zscore"]:
        sub = key[key["source"] == source]
        for score in [
            "composite_interface_substrate_score",
            "composite_without_electrical_score",
            "composite_without_immune_score",
        ]:
            hit = sub[sub["score"] == score]
            if not hit.empty:
                lines.append(
                    f"- {source}, {score}: AF EAT border-minus-distal mean {float(hit.iloc[0]['mean_border_minus_distal']):+.3f}."
                )
    corr = sensitivity[sensitivity["analysis_type"] == "module_correlation"]
    for _, row in corr.iterrows():
        lines.append(f"- {row['source']}, {row['score']}: Pearson r {float(row['mean_border_minus_distal']):+.3f}.")
    adjusted_summary = (
        adipocyte_adjusted.groupby(["scoring_context", "outcome", "condition"], as_index=False)[
            "border_minus_distal_adjusted"
        ]
        .mean()
    )
    for _, row in adjusted_summary.iterrows():
        lines.append(
            "- adipocyte-interface transcript adjustment, "
            f"{row['scoring_context']}, {row['outcome']}, {row['condition']}: "
            f"EAT border-minus-distal mean {float(row['border_minus_distal_adjusted']):+.3f}."
        )
    (DOCS / "tutor_revision_sensitivity_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(SUPP / "Supplementary_Table_4_patient_level_border_delta_audit.tsv")
    print(SUPP / "Supplementary_Table_5_tissue_composition_sensitivity.tsv")
    print(SUPP / "Supplementary_Table_6_adipocyte_interface_adjusted_sensitivity.tsv")
    print(DOCS / "tutor_revision_sensitivity_summary.md")


if __name__ == "__main__":
    main()
