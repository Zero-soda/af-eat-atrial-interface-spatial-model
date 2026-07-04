#!/usr/bin/env python3
"""Project GSE238242-refined AF cell-state modules back to GSE261363 ROIs.

This script closes the refinement loop: single-nucleus-derived cell-state
modules from GSE238242 are scored in the original GSE261363 GeoMx spatial ROI
matrix, then summarized at patient level for border-minus-distal effects.
"""

from __future__ import annotations

import importlib.util
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_PACKAGES = ROOT / ".python_packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


SCRIPTS = ROOT / "scripts"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"

FIGURE_STEM = FIGURES / "Figure_8_refined_cell_state_projection_to_spatial_rois"

SUBSTRATE_MODULES = [
    "fibroblast_matrix_state",
    "myofibroblast_activation_state",
    "cardiomyocyte_electrical_stress_state",
    "macrophage_complement_state",
    "lymphoid_trm_activation_state",
    "endothelial_inflammatory_state",
]

DISPLAY_MODULES = SUBSTRATE_MODULES + [
    "adipocyte_interface_state",
    "refined_cell_state_substrate_score",
]

MODULE_LABELS = {
    "fibroblast_matrix_state": "Fibroblast\nmatrix",
    "myofibroblast_activation_state": "Myofibroblast\nactivation",
    "cardiomyocyte_electrical_stress_state": "CM electrical\nstress",
    "macrophage_complement_state": "Macrophage\ncomplement",
    "lymphoid_trm_activation_state": "TRM/T-cell\nactivation",
    "endothelial_inflammatory_state": "Endothelial\ninflammation",
    "adipocyte_interface_state": "Adipocyte\ninterface",
    "refined_cell_state_substrate_score": "Refined\nsubstrate",
}

EFFECT_LABELS = {
    "fibroblast_matrix_state": "FB matrix",
    "myofibroblast_activation_state": "Myofibroblast",
    "cardiomyocyte_electrical_stress_state": "CM electrical",
    "macrophage_complement_state": "Mac complement",
    "lymphoid_trm_activation_state": "TRM/T-cell",
    "endothelial_inflammatory_state": "Endothelial",
    "adipocyte_interface_state": "Adipocyte",
    "refined_cell_state_substrate_score": "Refined substrate",
}

ORDERED_ROWS = [
    ("AF", "AA", "border"),
    ("AF", "AA", "distal"),
    ("AF", "EAT", "border"),
    ("AF", "EAT", "distal"),
    ("SR", "AA", "border"),
    ("SR", "AA", "distal"),
    ("SR", "EAT", "border"),
    ("SR", "EAT", "distal"),
]

PALETTE = {
    "ink": "#2B2F33",
    "muted": "#6F7D8C",
    "grid": "#DDE3EA",
    "bg": "#F7F9FB",
    "af": "#B84D4B",
    "sr": "#3278B8",
    "aa": "#2F8E7E",
    "eat": "#C7903E",
    "purple": "#6D5BA6",
}


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def ensure_dirs() -> None:
    for path in [PROCESSED, RESULTS, FIGURES, DOCS]:
        path.mkdir(parents=True, exist_ok=True)


def apply_publication_style() -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    mpl.rcParams.update(
        {
            "font.size": 7,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.7,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "legend.frameon": False,
        }
    )


def score_modules(zexpr: pd.DataFrame, modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    available = set(zexpr.index)
    scores = {}
    inventory = []
    for module, genes in modules.items():
        present = [gene.upper() for gene in genes if gene.upper() in available]
        missing = [gene.upper() for gene in genes if gene.upper() not in available]
        if present:
            scores[module] = zexpr.loc[present].mean(axis=0)
        else:
            scores[module] = pd.Series(np.nan, index=zexpr.columns)
        inventory.append(
            {
                "module": module,
                "n_signature_genes": len(genes),
                "n_present_genes": len(present),
                "present_genes": ";".join(present),
                "missing_genes": ";".join(missing),
            }
        )
    score_df = pd.DataFrame(scores)
    score_df["refined_cell_state_substrate_score"] = score_df[SUBSTRATE_MODULES].mean(axis=1)
    score_df.index.name = "sample_key"
    return score_df, pd.DataFrame(inventory)


def build_roi_table(proto, refined_modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    expr = proto.load_expression(proto.XLSX)
    zexpr = proto.zscore_rows(expr)
    scores, inventory = score_modules(zexpr, refined_modules)
    roi = (
        metadata.merge(segments, on="sample_key", how="left")
        .merge(scores.reset_index(), on="sample_key", how="left")
        .sort_values(["condition", "patient_id", "roi_number"])
        .reset_index(drop=True)
    )
    return roi, inventory


def patient_summary(roi: pd.DataFrame) -> pd.DataFrame:
    return (
        roi.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[DISPLAY_MODULES]
        .mean()
        .sort_values(["condition", "patient_id", "tissue_short", "area"])
    )


def border_delta_table(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for score in DISPLAY_MODULES:
        for patient, sub in summary.groupby("patient_id", observed=True):
            condition = sub["condition"].iloc[0]
            for tissue in ["AA", "EAT"]:
                tmp = sub[sub["tissue_short"] == tissue]
                wide = tmp.pivot_table(index="patient_id", columns="area", values=score, aggfunc="mean")
                if {"border", "distal"}.issubset(wide.columns):
                    rows.append(
                        {
                            "patient_id": patient,
                            "condition": condition,
                            "tissue_short": tissue,
                            "score": score,
                            "border_minus_distal": float(wide["border"].iloc[0] - wide["distal"].iloc[0]),
                        }
                    )
    return pd.DataFrame(rows)


def effect_summary(delta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (score, tissue), sub in delta.groupby(["score", "tissue_short"], observed=True):
        af = sub.loc[sub["condition"] == "AF", "border_minus_distal"].astype(float)
        sr = sub.loc[sub["condition"] == "SR", "border_minus_distal"].astype(float)
        rows.append(
            {
                "score": score,
                "tissue_short": tissue,
                "AF_border_delta_mean": float(af.mean()),
                "SR_border_delta_mean": float(sr.mean()),
                "AF_enhancement_over_SR": float(af.mean() - sr.mean()),
                "AF_positive_n": int((af > 0).sum()),
                "AF_n": int(af.notna().sum()),
                "SR_positive_n": int((sr > 0).sum()),
                "SR_n": int(sr.notna().sum()),
            }
        )
    return pd.DataFrame(rows).sort_values(["tissue_short", "score"]).reset_index(drop=True)


def group_mean_matrix(summary: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    grouped = summary.groupby(["condition", "tissue_short", "area"], as_index=False)[DISPLAY_MODULES].mean()
    rows = []
    labels = []
    for condition, tissue, area in ORDERED_ROWS:
        hit = grouped.query("condition == @condition and tissue_short == @tissue and area == @area")
        if hit.empty:
            rows.append([np.nan] * len(DISPLAY_MODULES))
        else:
            rows.append([float(hit.iloc[0][module]) for module in DISPLAY_MODULES])
        labels.append(f"{condition} {tissue} {area}")
    return pd.DataFrame(rows, index=labels, columns=DISPLAY_MODULES), labels


def draw_dataset_panel(ax: plt.Axes) -> None:
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.00, 0.98, "a", fontsize=12, fontweight="bold", va="top")
    ax.text(0.09, 0.98, "Refinement loop", fontsize=9, fontweight="bold", va="top", color=PALETTE["ink"])
    steps = [
        ("1", "GSE238242", "Define atrial cell-state modules"),
        ("2", "Module scoring", "Apply signatures to GeoMx ROI matrix"),
        ("3", "GSE261363", "Quantify spatial border enrichment"),
    ]
    y = 0.78
    for idx, title, body in steps:
        ax.scatter(0.11, y, s=360, color=PALETTE["purple"], alpha=0.14)
        ax.text(0.11, y, idx, ha="center", va="center", fontsize=9, fontweight="bold", color=PALETTE["purple"])
        ax.text(0.22, y + 0.035, title, fontsize=8, fontweight="bold", color=PALETTE["ink"], va="center")
        ax.text(0.22, y - 0.025, body, fontsize=7, color=PALETTE["muted"], va="center")
        if idx != "3":
            ax.annotate("", xy=(0.11, y - 0.12), xytext=(0.11, y - 0.06), arrowprops=dict(arrowstyle="->", color=PALETTE["muted"], lw=0.8))
        y -= 0.24
    ax.text(
        0.09,
        0.05,
        "Primary unit remains patient-level border-minus-distal contrast.",
        fontsize=6.8,
        color=PALETTE["muted"],
        va="bottom",
    )


def draw_heatmap(ax: plt.Axes, matrix: pd.DataFrame) -> None:
    cmap = LinearSegmentedColormap.from_list("projection_div", ["#2166AC", "#F7F7F7", "#B2182B"])
    values = matrix.values.astype(float)
    lim = max(abs(np.nanquantile(values, 0.05)), abs(np.nanquantile(values, 0.95)), 1.0)
    image = ax.imshow(values, aspect="auto", cmap=cmap, vmin=-lim, vmax=lim)
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels([MODULE_LABELS.get(column, column) for column in matrix.columns], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index.tolist())
    ax.set_title("b  Spatial projection of refined modules", loc="left", fontsize=9, fontweight="bold")
    ax.tick_params(length=0)
    for i in range(matrix.shape[0] + 1):
        ax.axhline(i - 0.5, color="white", lw=0.7)
    for j in range(matrix.shape[1] + 1):
        ax.axvline(j - 0.5, color="white", lw=0.7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = plt.colorbar(image, ax=ax, fraction=0.035, pad=0.018)
    cbar.ax.set_ylabel("Patient-level mean z-score", fontsize=7)
    cbar.outline.set_linewidth(0.5)


def draw_eat_effects(ax: plt.Axes, effect: pd.DataFrame) -> None:
    eat = effect[effect["tissue_short"] == "EAT"].set_index("score").loc[DISPLAY_MODULES].reset_index()
    y = np.arange(eat.shape[0])
    height = 0.34
    ax.axvline(0, color=PALETTE["ink"], lw=0.7)
    ax.barh(y - height / 2, eat["AF_border_delta_mean"], height=height, color=PALETTE["af"], alpha=0.82, label="AF")
    ax.barh(y + height / 2, eat["SR_border_delta_mean"], height=height, color=PALETTE["sr"], alpha=0.82, label="SR")
    ax.set_yticks(y)
    ax.set_yticklabels([EFFECT_LABELS.get(score, score) for score in eat["score"]], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("EAT border - distal score")
    ax.set_title("c  EAT border enrichment after refinement", loc="left", fontsize=9, fontweight="bold")
    ax.grid(axis="x", color=PALETTE["grid"], lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", ncols=2, fontsize=7)


def score_to_color(value: float, vmin: float, vmax: float) -> tuple[float, float, float, float]:
    cmap = LinearSegmentedColormap.from_list("roi_div", ["#2166AC", "#F7F7F7", "#B2182B"])
    frac = 0.5 if vmax <= vmin else np.clip((value - vmin) / (vmax - vmin), 0, 1)
    return cmap(frac)


def draw_roi_projection(ax: plt.Axes, roi: pd.DataFrame) -> None:
    ax.set_title("d  Refined substrate score in spatial ROIs", loc="left", fontsize=9, fontweight="bold")
    ax.set_aspect("equal")
    ax.axis("off")
    score = "refined_cell_state_substrate_score"
    values = roi[score].astype(float)
    vmin, vmax = float(values.quantile(0.05)), float(values.quantile(0.95))
    slides = roi["SlideName"].dropna().unique().tolist()
    for panel_idx, slide in enumerate(slides):
        sub = roi[roi["SlideName"] == slide].copy()
        minx, maxx = sub["ROICoordinateX"].min(), sub["ROICoordinateX"].max()
        miny, maxy = sub["ROICoordinateY"].min(), sub["ROICoordinateY"].max()
        x_offset = panel_idx * 1.05
        ax.text(x_offset, 1.02, slide, fontsize=7.2, fontweight="bold", color=PALETTE["ink"])
        ax.add_patch(plt.Rectangle((x_offset, 0), 0.92, 0.92, fill=False, edgecolor=PALETTE["grid"], lw=0.7))
        for row in sub.itertuples(index=False):
            x = x_offset + (getattr(row, "ROICoordinateX") - minx) / max(maxx - minx, 1) * 0.92
            y = (getattr(row, "ROICoordinateY") - miny) / max(maxy - miny, 1) * 0.92
            color = score_to_color(float(getattr(row, score)), vmin, vmax)
            edge = PALETTE["af"] if getattr(row, "condition") == "AF" else PALETTE["sr"]
            marker = "o" if getattr(row, "tissue_short") == "AA" else "s"
            size = 52 if getattr(row, "area") == "border" else 30
            ax.scatter(x, y, s=size, marker=marker, color=color, edgecolor=edge, linewidth=0.7)
    ax.set_xlim(-0.04, 2.0)
    ax.set_ylim(-0.05, 1.12)
    ax.text(0.0, -0.04, "Circle: atrial appendage; square: EAT; red/blue outline: AF/SR.", fontsize=6.5, color=PALETTE["muted"])


def create_figure(roi: pd.DataFrame, summary: pd.DataFrame, effect: pd.DataFrame) -> None:
    apply_publication_style()
    matrix, _ = group_mean_matrix(summary)
    fig = plt.figure(figsize=(14.2, 8.2), facecolor=PALETTE["bg"])
    gs = fig.add_gridspec(
        nrows=2,
        ncols=6,
        left=0.105,
        right=0.965,
        bottom=0.10,
        top=0.92,
        wspace=1.1,
        hspace=0.88,
    )
    fig.suptitle(
        "Refined AF cell-state modules project back to the spatial EAT-atrial interface",
        x=0.105,
        y=0.985,
        ha="left",
        fontsize=12,
        fontweight="bold",
        color=PALETTE["ink"],
    )

    ax_a = fig.add_subplot(gs[0, 0:2])
    draw_dataset_panel(ax_a)
    ax_b = fig.add_subplot(gs[0, 2:6])
    draw_heatmap(ax_b, matrix)
    ax_c = fig.add_subplot(gs[1, 0:3])
    draw_eat_effects(ax_c, effect)
    ax_d = fig.add_subplot(gs[1, 3:6])
    draw_roi_projection(ax_d, roi)

    for ext, kwargs in [
        ("png", {"dpi": 450}),
        ("pdf", {}),
        ("svg", {}),
        ("tiff", {"dpi": 300, "pil_kwargs": {"compression": "tiff_lzw"}}),
    ]:
        fig.savefig(FIGURE_STEM.with_suffix(f".{ext}"), **kwargs)
    plt.close(fig)


def markdown_table(frame: pd.DataFrame, float_cols: set[str] | None = None) -> str:
    float_cols = float_cols or set()
    text = frame.copy()
    for column in text.columns:
        if column in float_cols:
            text[column] = text[column].map(lambda value: f"{float(value):+.3f}" if pd.notna(value) else "NA")
        else:
            text[column] = text[column].map(lambda value: f"{value:,}" if isinstance(value, (int, np.integer)) else str(value))
    headers = [str(column) for column in text.columns]
    rows = text.astype(str).values.tolist()
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def write_report(inventory: pd.DataFrame, effect: pd.DataFrame) -> None:
    eat = effect[effect["tissue_short"] == "EAT"][
        [
            "score",
            "AF_border_delta_mean",
            "SR_border_delta_mean",
            "AF_enhancement_over_SR",
            "AF_positive_n",
            "AF_n",
            "SR_positive_n",
            "SR_n",
        ]
    ].copy()
    eat["score"] = eat["score"].map(lambda x: MODULE_LABELS.get(x, x).replace("\n", " "))
    report = f"""# Refined Cell-State Projection Report

## Purpose

GSE238242-derived refined cell-state modules were projected back to the
GSE261363 GeoMx spatial ROI matrix. This closes the loop between orthogonal
single-nucleus refinement and the original EAT-atrial spatial border model.

## Spatial Gene Coverage

{markdown_table(inventory)}

## EAT Border Enrichment

{markdown_table(eat, {"AF_border_delta_mean", "SR_border_delta_mean", "AF_enhancement_over_SR"})}

## Interpretation

The refined projection supports the manuscript's biological framing: cell-state
modules learned from public AF single-nucleus data can be scored in the original
spatial ROI matrix and summarized as patient-level EAT border-minus-distal
effects. These results should be used as interpretability and robustness support,
not as independent clinical validation.

## Output Files

- `data/processed/gse261363_refined_roi_scores.tsv`
- `results/gse261363_refined_patient_summary.tsv`
- `results/gse261363_refined_border_deltas.tsv`
- `results/gse261363_refined_border_effect_summary.tsv`
- `results/gse261363_refined_module_gene_inventory.tsv`
- `figures/Figure_8_refined_cell_state_projection_to_spatial_rois.*`
"""
    (DOCS / "af_spatial_model_refined_projection_report.md").write_text(report, encoding="utf-8")


def write_outputs(roi: pd.DataFrame, inventory: pd.DataFrame, summary: pd.DataFrame, delta: pd.DataFrame, effect: pd.DataFrame) -> None:
    roi.to_csv(PROCESSED / "gse261363_refined_roi_scores.tsv", sep="\t", index=False)
    summary.to_csv(RESULTS / "gse261363_refined_patient_summary.tsv", sep="\t", index=False)
    delta.to_csv(RESULTS / "gse261363_refined_border_deltas.tsv", sep="\t", index=False)
    effect.to_csv(RESULTS / "gse261363_refined_border_effect_summary.tsv", sep="\t", index=False)
    inventory.to_csv(RESULTS / "gse261363_refined_module_gene_inventory.tsv", sep="\t", index=False)


def main() -> None:
    ensure_dirs()
    proto = load_module(SCRIPTS / "prototype_gse261363_af_border_model.py", "af_proto")
    refined = load_module(SCRIPTS / "refine_gse238242_cell_state_modules.py", "af_refined")
    refined_modules = refined.REFINED_MODULES
    roi, inventory = build_roi_table(proto, refined_modules)
    summary = patient_summary(roi)
    delta = border_delta_table(summary)
    effect = effect_summary(delta)
    write_outputs(roi, inventory, summary, delta, effect)
    create_figure(roi, summary, effect)
    write_report(inventory, effect)
    print(f"Wrote {FIGURE_STEM.with_suffix('.png')}")


if __name__ == "__main__":
    main()
