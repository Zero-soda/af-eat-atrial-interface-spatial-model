#!/usr/bin/env python3
"""Validate the AF spatial immune axis using public GSE263154 CITE-seq data.

GSE263154 contains paired human epicardial adipose tissue (EAT) and right
atrial appendage (RAA) CD45+ immune-cell CITE-seq profiles from two donors.
This script does not use the dataset as an AF-vs-SR validation cohort. Instead,
it tests whether the immune-adipose border module used in the spatial GeoMx
model is detectable in an orthogonal single-cell/protein assay and whether its
RNA/ADT signal differs between paired EAT and RAA immune compartments.
"""

from __future__ import annotations

import csv
import gzip
import re
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_PACKAGES = ROOT / ".python_packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))

import h5py
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


EXTERNAL = ROOT / "data" / "external" / "gse263154"
GEX_DIR = EXTERNAL / "gex"
VDJ_DIR = EXTERNAL / "vdj"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"

FIGURE_STEM = FIGURES / "Figure_6_gse263154_citeseq_immune_validation"

RNA_MODULES: OrderedDict[str, list[str]] = OrderedDict(
    {
        "rna_immune_adipose_border_score": [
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
        "rna_trm_t_cell_score": [
            "CD3D",
            "CD3E",
            "CD4",
            "CD8A",
            "CD69",
            "PDCD1",
            "CCR7",
            "CCL5",
            "GZMB",
            "IFNG",
            "CXCL13",
        ],
        "rna_macrophage_myeloid_score": [
            "LST1",
            "C1QA",
            "C1QB",
            "CD68",
            "CD163",
            "TLR2",
            "TLR4",
            "IL1B",
            "NFKBIA",
            "CXCL9",
            "CXCL10",
        ],
    }
)

ADT_MODULES: OrderedDict[str, list[str]] = OrderedDict(
    {
        "adt_trm_t_cell_score": [
            "aCD3",
            "aCD5",
            "aCD8a",
            "aCD45RO",
            "aCCR7",
            "aCD69",
            "aPD-1",
        ],
        "adt_myeloid_macrophage_score": [
            "aCD163",
            "aC5aR",
            "aCD1c",
        ],
    }
)

SCORE_LABELS = {
    "rna_immune_adipose_border_score": "RNA immune-adipose border",
    "rna_trm_t_cell_score": "RNA TRM/T-cell",
    "rna_macrophage_myeloid_score": "RNA macrophage/myeloid",
    "adt_trm_t_cell_score": "ADT TRM/T-cell",
    "adt_myeloid_macrophage_score": "ADT myeloid/macrophage",
}

TISSUE_LABELS = {
    "EAT": "Epicardial adipose tissue",
    "RAA": "Right atrial appendage",
}

PALETTE = {
    "ink": "#272727",
    "muted": "#767676",
    "grid": "#D8D8D8",
    "eat": "#D98A3A",
    "raa": "#2F7F8F",
    "rna": "#B64342",
    "adt": "#0F4D92",
    "vdj": "#7A5CA8",
    "neutral": "#F2F2F2",
}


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


def decode(values: np.ndarray) -> list[str]:
    return [item.decode("utf-8") if isinstance(item, bytes) else str(item) for item in values]


def sample_info_from_path(path: Path) -> dict[str, str]:
    match = re.search(r"(GSM\d+)_filtered_feature_bc_matrix_(EAT|RAA)(\d)\.h5$", path.name)
    if not match:
        raise ValueError(f"Cannot parse sample identity from {path.name}")
    accession, tissue, donor = match.groups()
    return {
        "sample_accession": accession,
        "sample_id": f"{tissue}{donor}",
        "tissue": tissue,
        "tissue_full": TISSUE_LABELS[tissue],
        "donor_id": f"donor_{donor}",
    }


def vdj_info_from_path(path: Path) -> dict[str, str]:
    match = re.search(r"(GSM\d+)_filtered_contig_annotations_(EAT|RAA)(\d)\.csv\.gz$", path.name)
    if not match:
        raise ValueError(f"Cannot parse VDJ sample identity from {path.name}")
    accession, tissue, donor = match.groups()
    return {
        "sample_accession": accession,
        "sample_id": f"{tissue}{donor}",
        "tissue": tissue,
        "tissue_full": TISSUE_LABELS[tissue],
        "donor_id": f"donor_{donor}",
    }


def collect_targets() -> tuple[list[str], list[str]]:
    rna = sorted({gene for genes in RNA_MODULES.values() for gene in genes})
    adt = sorted({marker for markers in ADT_MODULES.values() for marker in markers})
    return rna, adt


def extract_h5_sample(path: Path) -> tuple[dict[str, object], pd.DataFrame, pd.DataFrame]:
    info = sample_info_from_path(path)
    rna_targets, adt_targets = collect_targets()
    with h5py.File(path, "r") as handle:
        matrix = handle["matrix"]
        shape = matrix["shape"][:]
        n_features, n_cells = int(shape[0]), int(shape[1])
        data = matrix["data"][:]
        indices = matrix["indices"][:]
        indptr = matrix["indptr"][:]
        feature_names = np.array(decode(matrix["features"]["name"][:]))
        feature_types = np.array(decode(matrix["features"]["feature_type"][:]))

    gex_mask = feature_types == "Gene Expression"
    adt_mask = feature_types == "Antibody Capture"

    target_names: list[str] = []
    target_indices: list[int] = []
    target_assay: list[str] = []
    seen: set[tuple[str, str]] = set()
    for idx, (name, feature_type) in enumerate(zip(feature_names, feature_types)):
        assay = "RNA" if feature_type == "Gene Expression" else "ADT" if feature_type == "Antibody Capture" else "OTHER"
        if assay == "RNA" and name.upper() in rna_targets and (assay, name.upper()) not in seen:
            target_names.append(name.upper())
            target_indices.append(idx)
            target_assay.append(assay)
            seen.add((assay, name.upper()))
        elif assay == "ADT" and name in adt_targets and (assay, name) not in seen:
            target_names.append(name)
            target_indices.append(idx)
            target_assay.append(assay)
            seen.add((assay, name))

    target_position = np.full(n_features, -1, dtype=np.int32)
    target_position[np.array(target_indices, dtype=np.int64)] = np.arange(len(target_indices), dtype=np.int32)

    target_counts = np.zeros((len(target_indices), n_cells), dtype=np.float32)
    gex_library = np.zeros(n_cells, dtype=np.float64)
    adt_library = np.zeros(n_cells, dtype=np.float64)

    for cell in range(n_cells):
        start, stop = int(indptr[cell]), int(indptr[cell + 1])
        cell_indices = indices[start:stop]
        cell_values = data[start:stop].astype(np.float64, copy=False)
        if cell_indices.size == 0:
            continue
        gex_library[cell] = cell_values[gex_mask[cell_indices]].sum()
        adt_library[cell] = cell_values[adt_mask[cell_indices]].sum()
        hits = target_position[cell_indices] >= 0
        if hits.any():
            target_counts[target_position[cell_indices[hits]], cell] = cell_values[hits]

    rows_by_assay: dict[str, list[dict[str, object]]] = {"RNA": [], "ADT": []}
    for row_idx, (feature, assay) in enumerate(zip(target_names, target_assay)):
        library = gex_library if assay == "RNA" else adt_library
        scale = 10000.0 if assay == "RNA" else 1000.0
        safe_library = np.where(library > 0, library, np.nan)
        log_norm = np.log1p((target_counts[row_idx, :] / safe_library) * scale)
        rows_by_assay[assay].append(
            {
                **info,
                "feature": feature,
                "assay": assay,
                "n_cells": n_cells,
                "mean_raw_count": float(np.mean(target_counts[row_idx, :])),
                "fraction_cells_detected": float(np.mean(target_counts[row_idx, :] > 0)),
                "mean_log1p_cp10k": float(np.nanmean(log_norm)),
            }
        )

    sample_summary = {
        **info,
        "n_cells": n_cells,
        "n_features": n_features,
        "n_gene_expression_features": int(gex_mask.sum()),
        "n_antibody_capture_features": int(adt_mask.sum()),
        "mean_gex_umi_per_cell": float(np.mean(gex_library)),
        "median_gex_umi_per_cell": float(np.median(gex_library)),
        "mean_adt_umi_per_cell": float(np.mean(adt_library)),
        "median_adt_umi_per_cell": float(np.median(adt_library)),
        "rna_targets_detected": len(rows_by_assay["RNA"]),
        "adt_targets_detected": len(rows_by_assay["ADT"]),
    }
    return sample_summary, pd.DataFrame(rows_by_assay["RNA"]), pd.DataFrame(rows_by_assay["ADT"])


def zscore(values: pd.Series) -> pd.Series:
    values = values.astype(float)
    std = values.std(ddof=0)
    if not np.isfinite(std) or std == 0:
        return pd.Series(0.0, index=values.index)
    return (values - values.mean()) / std


def score_modules(feature_df: pd.DataFrame, modules: OrderedDict[str, list[str]], assay: str) -> pd.DataFrame:
    if feature_df.empty:
        return pd.DataFrame()
    feature_df = feature_df.copy()
    if assay == "RNA":
        feature_df["feature_key"] = feature_df["feature"].str.upper()
    else:
        feature_df["feature_key"] = feature_df["feature"]
    feature_df["feature_z"] = feature_df.groupby("feature_key")["mean_log1p_cp10k"].transform(zscore)

    rows = []
    sample_cols = ["sample_accession", "sample_id", "donor_id", "tissue", "tissue_full", "n_cells"]
    for sample_key, sample_df in feature_df.groupby(sample_cols, dropna=False):
        sample_meta = dict(zip(sample_cols, sample_key))
        for score_name, features in modules.items():
            features_key = [feature.upper() for feature in features] if assay == "RNA" else features
            sub = sample_df[sample_df["feature_key"].isin(features_key)]
            rows.append(
                {
                    **sample_meta,
                    "assay": assay,
                    "score_name": score_name,
                    "score_label": SCORE_LABELS[score_name],
                    "module_features_requested": len(features),
                    "module_features_detected": int(sub["feature_key"].nunique()),
                    "module_features_with_mean_expression": int((sub["mean_raw_count"] > 0).sum()),
                    "module_score": float(sub["feature_z"].mean()) if not sub.empty else np.nan,
                    "mean_detection_fraction": float(sub["fraction_cells_detected"].mean()) if not sub.empty else np.nan,
                    "mean_log1p_cp10k": float(sub["mean_log1p_cp10k"].mean()) if not sub.empty else np.nan,
                }
            )
    return pd.DataFrame(rows)


def paired_deltas(score_df: pd.DataFrame) -> pd.DataFrame:
    if score_df.empty:
        return pd.DataFrame()
    rows = []
    for (donor, score_name), sub in score_df.groupby(["donor_id", "score_name"]):
        pivot = sub.pivot_table(index="donor_id", columns="tissue", values="module_score", aggfunc="mean")
        if {"EAT", "RAA"}.issubset(set(pivot.columns)):
            rows.append(
                {
                    "donor_id": donor,
                    "score_name": score_name,
                    "score_label": SCORE_LABELS[score_name],
                    "EAT_score": float(pivot["EAT"].iloc[0]),
                    "RAA_score": float(pivot["RAA"].iloc[0]),
                    "EAT_minus_RAA": float(pivot["EAT"].iloc[0] - pivot["RAA"].iloc[0]),
                }
            )
    return pd.DataFrame(rows)


def summarize_deltas(delta: pd.DataFrame) -> pd.DataFrame:
    if delta.empty:
        return pd.DataFrame()
    rows = []
    for score_name, sub in delta.groupby("score_name"):
        values = sub["EAT_minus_RAA"].astype(float)
        rows.append(
            {
                "score_name": score_name,
                "score_label": SCORE_LABELS[score_name],
                "n_paired_donors": int(values.notna().sum()),
                "mean_EAT_minus_RAA": float(values.mean()),
                "median_EAT_minus_RAA": float(values.median()),
                "EAT_higher_n": int((values > 0).sum()),
                "RAA_higher_n": int((values < 0).sum()),
            }
        )
    return pd.DataFrame(rows)


def markdown_table(df: pd.DataFrame, floatfmt: str = ".3f") -> str:
    """Render a small DataFrame as a dependency-free Markdown table."""
    if df.empty:
        return ""
    render = df.copy()
    for col in render.columns:
        if pd.api.types.is_float_dtype(render[col]):
            render[col] = render[col].map(lambda value: "" if pd.isna(value) else format(float(value), floatfmt))
        else:
            render[col] = render[col].map(lambda value: "" if pd.isna(value) else str(value))
    header = "| " + " | ".join(render.columns) + " |"
    sep = "| " + " | ".join(["---"] * len(render.columns)) + " |"
    rows = ["| " + " | ".join(row) + " |" for row in render.astype(str).to_numpy()]
    return "\n".join([header, sep] + rows)


def parse_vdj_file(path: Path) -> dict[str, object]:
    info = vdj_info_from_path(path)
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    if not rows:
        return {
            **info,
            "n_contigs": 0,
            "n_productive_tcr_contigs": 0,
            "n_productive_tcr_cells": 0,
            "n_unique_raw_clonotypes": 0,
            "top_clonotype_fraction": np.nan,
        }
    table = pd.DataFrame(rows)
    for col in ["productive", "is_cell", "high_confidence"]:
        if col in table.columns:
            table[col] = table[col].astype(str).str.lower().isin(["true", "1", "yes"])
    chain = table["chain"].astype(str) if "chain" in table.columns else pd.Series("", index=table.index)
    productive = table["productive"] if "productive" in table.columns else pd.Series(False, index=table.index)
    is_cell = table["is_cell"] if "is_cell" in table.columns else pd.Series(True, index=table.index)
    tcr = table[productive & is_cell & chain.isin(["TRA", "TRB"])].copy()
    clonotype_col = "raw_clonotype_id" if "raw_clonotype_id" in tcr.columns else None
    if clonotype_col and not tcr.empty:
        clonotypes = tcr[clonotype_col].replace({"None": np.nan, "nan": np.nan}).dropna()
        cell_clonotype = tcr.dropna(subset=[clonotype_col]).drop_duplicates(["barcode", clonotype_col])
        top_fraction = (
            float(cell_clonotype[clonotype_col].value_counts().iloc[0] / cell_clonotype["barcode"].nunique())
            if not cell_clonotype.empty and cell_clonotype["barcode"].nunique() > 0
            else np.nan
        )
        n_clonotypes = int(clonotypes.nunique())
    else:
        top_fraction = np.nan
        n_clonotypes = 0
    return {
        **info,
        "n_contigs": int(table.shape[0]),
        "n_productive_tcr_contigs": int(tcr.shape[0]),
        "n_productive_tcr_cells": int(tcr["barcode"].nunique()) if "barcode" in tcr.columns else 0,
        "n_unique_raw_clonotypes": n_clonotypes,
        "top_clonotype_fraction": top_fraction,
    }


def read_all_vdj() -> pd.DataFrame:
    files = sorted(VDJ_DIR.glob("*_filtered_contig_annotations_*.csv.gz"))
    if not files:
        return pd.DataFrame()
    rows = []
    for path in files:
        try:
            rows.append(parse_vdj_file(path))
        except Exception as exc:
            rows.append({"sample_file": path.name, "parse_error": repr(exc)})
    return pd.DataFrame(rows)


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.14, 1.16, label, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")


def draw_design_panel(ax: plt.Axes, sample_summary: pd.DataFrame) -> None:
    ax.axis("off")
    add_panel_label(ax, "a")
    ax.text(0.0, 0.98, "External CITE-seq validation", fontsize=9, fontweight="bold", va="top")
    ax.text(
        0.0,
        0.84,
        "Paired CD45+ immune cells\nfrom human EAT and RAA",
        color=PALETTE["muted"],
        va="top",
        linespacing=1.25,
    )
    if sample_summary.empty:
        donor_count = 0
    else:
        donor_count = int(
            sample_summary.groupby("donor_id")["tissue"].apply(lambda values: {"EAT", "RAA"}.issubset(set(values))).sum()
        )
    cell_count = int(sample_summary["n_cells"].sum()) if not sample_summary.empty else 0
    ax.text(0.0, 0.58, f"{donor_count} paired donors", fontsize=8, fontweight="bold")
    ax.text(0.0, 0.48, f"{cell_count:,} profiled immune cells", fontsize=8, fontweight="bold")
    if not sample_summary.empty:
        min_rna = int(sample_summary["rna_targets_detected"].min())
        min_adt = int(sample_summary["adt_targets_detected"].min())
        ax.text(0.0, 0.39, f"Target coverage: RNA >= {min_rna}; ADT >= {min_adt}", color=PALETTE["muted"], fontsize=6.5)

    y = 0.22
    for x, tissue, color in [(0.02, "EAT", PALETTE["eat"]), (0.52, "RAA", PALETTE["raa"])]:
        ax.add_patch(plt.Rectangle((x, y), 0.32, 0.16, facecolor=color, alpha=0.16, edgecolor=color, lw=1.2))
        ax.text(x + 0.16, y + 0.08, tissue, ha="center", va="center", color=color, fontweight="bold")
    ax.annotate("", xy=(0.50, y + 0.08), xytext=(0.36, y + 0.08), arrowprops=dict(arrowstyle="->", lw=1, color=PALETTE["ink"]))
    ax.text(0.25, 0.05, "paired EAT-minus-RAA module contrasts", color=PALETTE["muted"], ha="center", fontsize=6.5)


def draw_delta_panel(ax: plt.Axes, delta: pd.DataFrame, score_names: list[str], title: str, color: str, label: str) -> None:
    add_panel_label(ax, label)
    sub = delta[delta["score_name"].isin(score_names)].copy()
    labels = [
        SCORE_LABELS[name]
        .replace("RNA ", "")
        .replace("ADT ", "")
        .replace("immune-adipose border", "immune\nborder")
        .replace("macrophage/myeloid", "mac/myeloid")
        .replace("TRM/T-cell", "TRM/T cell")
        for name in score_names
    ]
    y = np.arange(len(score_names))
    ax.axvline(0, color=PALETTE["grid"], lw=0.8)
    for i, score_name in enumerate(score_names):
        vals = sub[sub["score_name"] == score_name].sort_values("donor_id")
        jitter = np.linspace(-0.06, 0.06, max(len(vals), 1))
        for j, (_, row) in enumerate(vals.iterrows()):
            ax.scatter(row["EAT_minus_RAA"], i + jitter[j], s=24, color=color, edgecolor="white", linewidth=0.5, zorder=3)
        if not vals.empty:
            mean_value = vals["EAT_minus_RAA"].mean()
            ax.plot([mean_value, mean_value], [i - 0.20, i + 0.20], color=PALETTE["ink"], lw=1.2)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("EAT - RAA score")
    ax.set_title(title, fontsize=8, fontweight="bold", pad=8)
    ax.grid(axis="x", color=PALETTE["grid"], lw=0.5, alpha=0.7)


def draw_heatmap_panel(ax: plt.Axes, scores: pd.DataFrame) -> None:
    add_panel_label(ax, "d")
    if scores.empty:
        ax.axis("off")
        ax.text(0.5, 0.5, "No complete CITE-seq samples available", ha="center", va="center")
        return
    order_scores = list(RNA_MODULES.keys()) + list(ADT_MODULES.keys())
    order_samples = sorted(scores["sample_id"].unique(), key=lambda value: (value[-1], value[:3]))
    mat = (
        scores.pivot_table(index="score_name", columns="sample_id", values="module_score", aggfunc="mean")
        .reindex(index=order_scores, columns=order_samples)
    )
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-1.6, vmax=1.6)
    ax.set_yticks(np.arange(len(mat.index)))
    ax.set_yticklabels([SCORE_LABELS[item].replace(" score", "") for item in mat.index])
    ax.set_xticks(np.arange(len(mat.columns)))
    ax.set_xticklabels(mat.columns)
    ax.set_title("Sample-level module architecture", fontsize=8, fontweight="bold", pad=8)
    for y in range(mat.shape[0]):
        for x in range(mat.shape[1]):
            value = mat.iloc[y, x]
            if np.isfinite(value):
                ax.text(x, y, f"{value:.1f}", ha="center", va="center", fontsize=6, color="white" if abs(value) > 0.9 else PALETTE["ink"])
    cb = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("")
    cb.ax.tick_params(labelsize=6)


def draw_vdj_panel(ax: plt.Axes, vdj: pd.DataFrame) -> None:
    add_panel_label(ax, "e")
    ax.set_title("TCR repertoire context", fontsize=8, fontweight="bold", pad=8)
    if vdj.empty or "n_productive_tcr_cells" not in vdj.columns:
        ax.axis("off")
        ax.text(0.5, 0.5, "VDJ files not available\nin this local run", ha="center", va="center", color=PALETTE["muted"])
        return
    x_positions = {"EAT": 0, "RAA": 1}
    for donor, sub in vdj.groupby("donor_id"):
        if {"EAT", "RAA"}.issubset(set(sub["tissue"])):
            pair = sub.set_index("tissue")
            y = pair.loc[["EAT", "RAA"], "n_unique_raw_clonotypes"].astype(float)
            ax.plot([0, 1], y.values, color=PALETTE["grid"], lw=1)
        for _, row in sub.iterrows():
            ax.scatter(
                x_positions[row["tissue"]],
                row["n_unique_raw_clonotypes"],
                s=28,
                color=PALETTE["vdj"],
                edgecolor="white",
                linewidth=0.5,
                zorder=3,
            )
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["EAT", "RAA"])
    ax.set_ylabel("TCR clonotypes")
    ax.grid(axis="y", color=PALETTE["grid"], lw=0.5, alpha=0.7)


def draw_coverage_panel(ax: plt.Axes, sample_summary: pd.DataFrame) -> None:
    add_panel_label(ax, "f")
    ax.set_title("Target-marker coverage", fontsize=8, fontweight="bold", pad=8)
    if sample_summary.empty:
        ax.axis("off")
        return
    samples = sorted(sample_summary["sample_id"], key=lambda value: (value[-1], value[:3]))
    y = np.arange(len(samples))
    data = sample_summary.set_index("sample_id").reindex(samples)
    ax.barh(y - 0.16, data["rna_targets_detected"], height=0.32, color=PALETTE["rna"], label="RNA")
    ax.barh(y + 0.16, data["adt_targets_detected"], height=0.32, color=PALETTE["adt"], label="ADT")
    ax.set_yticks(y)
    ax.set_yticklabels(samples)
    ax.set_xlabel("Targets")
    ax.legend(loc="lower right", fontsize=6)
    ax.grid(axis="x", color=PALETTE["grid"], lw=0.5, alpha=0.7)


def draw_figure(sample_summary: pd.DataFrame, scores: pd.DataFrame, delta: pd.DataFrame, vdj: pd.DataFrame) -> None:
    apply_publication_style()
    fig = plt.figure(figsize=(7.2, 5.75))
    ax_a = fig.add_axes([0.06, 0.61, 0.28, 0.29])
    ax_b = fig.add_axes([0.43, 0.61, 0.25, 0.29])
    ax_c = fig.add_axes([0.78, 0.61, 0.18, 0.29])
    ax_d = fig.add_axes([0.23, 0.10, 0.48, 0.36])
    ax_e = fig.add_axes([0.83, 0.10, 0.13, 0.36])

    draw_design_panel(ax_a, sample_summary)
    draw_delta_panel(ax_b, delta, list(RNA_MODULES.keys()), "RNA module paired deltas", PALETTE["rna"], "b")
    draw_delta_panel(ax_c, delta, list(ADT_MODULES.keys()), "ADT protein paired deltas", PALETTE["adt"], "c")
    draw_heatmap_panel(ax_d, scores)
    draw_vdj_panel(ax_e, vdj)

    fig.suptitle("GSE263154 CITE-seq supports an immune component of the EAT-atrial interface", x=0.03, y=0.985, ha="left", fontsize=9, fontweight="bold")
    for suffix, kwargs in {
        ".svg": {},
        ".pdf": {},
        ".tiff": {"dpi": 600},
        ".png": {"dpi": 300},
    }.items():
        fig.savefig(FIGURE_STEM.with_suffix(suffix), bbox_inches="tight", **kwargs)
    plt.close(fig)


def write_report(
    sample_summary: pd.DataFrame,
    delta_summary: pd.DataFrame,
    vdj: pd.DataFrame,
    skipped: list[str],
) -> None:
    lines = [
        "# GSE263154 CITE-seq immune-axis validation",
        "",
        "## Purpose",
        "",
        "This analysis adds an orthogonal CITE-seq validation layer to the AF spatial model. GSE263154 is used to test whether the immune-adipose border genes and matching protein markers are detectable in paired human EAT and right atrial appendage CD45+ immune cells. It is not treated as an AF-vs-SR validation cohort.",
        "",
        "## Processed samples",
        "",
    ]
    if sample_summary.empty:
        lines.append("No complete h5 samples were available.")
    else:
        keep = [
            "sample_id",
            "sample_accession",
            "donor_id",
            "tissue",
            "n_cells",
            "rna_targets_detected",
            "adt_targets_detected",
            "median_gex_umi_per_cell",
            "median_adt_umi_per_cell",
        ]
        lines.append(markdown_table(sample_summary[keep]))

    if skipped:
        lines.extend(["", "## Skipped/incomplete files", ""])
        lines.extend([f"- {item}" for item in skipped])

    lines.extend(["", "## Paired EAT-minus-RAA module summary", ""])
    if delta_summary.empty:
        lines.append("No paired EAT/RAA contrasts could be calculated.")
    else:
        lines.append(markdown_table(delta_summary, floatfmt=".3f"))

    lines.extend(["", "## VDJ/TCR context", ""])
    if vdj.empty:
        lines.append("No local VDJ contig annotation files were available at run time.")
    else:
        keep = [
            "sample_id",
            "donor_id",
            "tissue",
            "n_productive_tcr_cells",
            "n_unique_raw_clonotypes",
            "top_clonotype_fraction",
        ]
        available = [col for col in keep if col in vdj.columns]
        lines.append(markdown_table(vdj[available], floatfmt=".3f"))

    lines.extend(
        [
            "",
            "## Manuscript interpretation",
            "",
            "- Use this as orthogonal support for an immune component of the EAT-atrial interface.",
            "- Do not present it as independent AF-vs-SR clinical validation, because the public GSE263154 design is paired EAT/RAA immune profiling rather than an AF/SR spatial cohort.",
            "- The strongest defensible claim is assay transferability: the same immune-border module can be measured at RNA and ADT levels in human atrial/EAT immune cells.",
            "",
            "## Generated files",
            "",
            "- `data/processed/gse263154_sample_summary.tsv`",
            "- `data/processed/gse263154_rna_target_expression.tsv`",
            "- `data/processed/gse263154_adt_target_expression.tsv`",
            "- `data/processed/gse263154_module_scores.tsv`",
            "- `results/gse263154_eat_raa_paired_deltas.tsv`",
            "- `results/gse263154_citeseq_validation_summary.tsv`",
            "- `results/gse263154_vdj_summary.tsv`",
            "- `figures/Figure_6_gse263154_citeseq_immune_validation.svg/pdf/tiff/png`",
        ]
    )
    (DOCS / "af_spatial_model_citeseq_validation_report.md").write_text("\n".join(lines) + "\n")


def update_blueprint(delta_summary: pd.DataFrame) -> None:
    path = DOCS / "af_spatial_model_manuscript_blueprint.md"
    if not path.exists():
        return
    text = path.read_text()
    marker = "## CITE-seq immune-axis validation upgrade"
    if marker in text:
        text = text.split(marker)[0].rstrip() + "\n\n"
    lines = [
        marker,
        "",
        "GSE263154 is added as an orthogonal public CITE-seq validation layer for the immune component of the EAT-atrial interface. The dataset should be framed as paired human EAT/RAA CD45+ immune-cell RNA plus ADT support for assay transferability, not as an AF-vs-SR clinical validation cohort.",
        "",
    ]
    if not delta_summary.empty:
        compact = delta_summary[["score_label", "n_paired_donors", "mean_EAT_minus_RAA", "EAT_higher_n", "RAA_higher_n"]]
        lines.append(markdown_table(compact, floatfmt=".3f"))
        lines.append("")
    lines.extend(
        [
            "Recommended manuscript use: place this as an Extended Data or late main-result validation figure after the GSE261363 spatial robustness analysis. The wording should emphasize conserved measurable immune-border architecture and avoid overclaiming AF-specific immune causality.",
            "",
        ]
    )
    path.write_text(text.rstrip() + "\n\n" + "\n".join(lines))


def main() -> None:
    ensure_dirs()
    sample_rows = []
    rna_tables = []
    adt_tables = []
    skipped = []
    for path in sorted(GEX_DIR.glob("*_filtered_feature_bc_matrix_*.h5")):
        try:
            sample, rna, adt = extract_h5_sample(path)
        except Exception as exc:
            skipped.append(f"{path.name}: {exc!r}")
            continue
        sample_rows.append(sample)
        rna_tables.append(rna)
        adt_tables.append(adt)

    sample_summary = pd.DataFrame(sample_rows).sort_values(["donor_id", "tissue"]) if sample_rows else pd.DataFrame()
    rna_df = pd.concat(rna_tables, ignore_index=True) if rna_tables else pd.DataFrame()
    adt_df = pd.concat(adt_tables, ignore_index=True) if adt_tables else pd.DataFrame()
    rna_scores = score_modules(rna_df, RNA_MODULES, "RNA")
    adt_scores = score_modules(adt_df, ADT_MODULES, "ADT")
    scores = pd.concat([rna_scores, adt_scores], ignore_index=True) if not rna_scores.empty or not adt_scores.empty else pd.DataFrame()
    delta = paired_deltas(scores)
    delta_summary = summarize_deltas(delta)
    vdj = read_all_vdj()

    sample_summary.to_csv(PROCESSED / "gse263154_sample_summary.tsv", sep="\t", index=False)
    rna_df.to_csv(PROCESSED / "gse263154_rna_target_expression.tsv", sep="\t", index=False)
    adt_df.to_csv(PROCESSED / "gse263154_adt_target_expression.tsv", sep="\t", index=False)
    scores.to_csv(PROCESSED / "gse263154_module_scores.tsv", sep="\t", index=False)
    delta.to_csv(RESULTS / "gse263154_eat_raa_paired_deltas.tsv", sep="\t", index=False)
    delta_summary.to_csv(RESULTS / "gse263154_citeseq_validation_summary.tsv", sep="\t", index=False)
    vdj.to_csv(RESULTS / "gse263154_vdj_summary.tsv", sep="\t", index=False)

    draw_figure(sample_summary, scores, delta, vdj)
    write_report(sample_summary, delta_summary, vdj, skipped)
    update_blueprint(delta_summary)

    print("Processed samples:", sample_summary.shape[0])
    if skipped:
        print("Skipped files:")
        for item in skipped:
            print(" -", item)
    print(delta_summary.to_string(index=False) if not delta_summary.empty else "No paired deltas.")
    print(f"Wrote {FIGURE_STEM.with_suffix('.svg')}")


if __name__ == "__main__":
    main()
