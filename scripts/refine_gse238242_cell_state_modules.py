#!/usr/bin/env python3
"""Refine AF spatial model modules using GSE238242 single-nucleus RNA data.

GSE238242 provides left atrial appendage single-nucleus RNA profiles from
sinus rhythm and atrial fibrillation donors. This script uses the dataset as
an orthogonal cell-state refinement layer for the spatial AF model: it tests
whether the model's fibrotic, immune-border and electrical-remodelling axes map
onto biologically plausible atrial cell compartments.

The analysis is intentionally summarized at the sample and cell-type level.
Cell-level scores are retained for visualization and audit, but AF-versus-SR
contrasts are reported as sample-level estimates to avoid pseudoreplication.
"""

from __future__ import annotations

import gzip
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
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


EXTERNAL = ROOT / "data" / "external" / "gse238242"
COUNTS_DIR = EXTERNAL / "counts"
METADATA = EXTERNAL / "GSE238242_snAF.metadata.tsv.gz"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"

FIGURE_STEM = FIGURES / "Figure_7_gse238242_cell_state_refinement"

SAMPLE_FILES = OrderedDict(
    {
        "CF69": ("GSM7660990", "SR"),
        "CF77": ("GSM7660991", "SR"),
        "CF89": ("GSM7660992", "SR"),
        "CF91": ("GSM7660993", "SR"),
        "CF93": ("GSM7660994", "AF"),
        "CF97": ("GSM7660995", "AF"),
        "CF102": ("GSM7660996", "AF"),
    }
)

MODEL_MODULES: OrderedDict[str, list[str]] = OrderedDict(
    {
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
)

REFINED_MODULES: OrderedDict[str, list[str]] = OrderedDict(
    {
        "fibroblast_matrix_state": [
            "COL1A1",
            "COL1A2",
            "COL3A1",
            "COL6A1",
            "COL6A2",
            "DCN",
            "LUM",
            "FN1",
            "POSTN",
            "THBS2",
            "TGFBI",
            "MMP2",
            "TIMP1",
            "LOXL2",
        ],
        "myofibroblast_activation_state": [
            "ACTA2",
            "TAGLN",
            "MYH11",
            "CNN1",
            "TPM2",
            "POSTN",
            "TGFBI",
            "CTGF",
            "CCN2",
            "SERPINE1",
        ],
        "cardiomyocyte_electrical_stress_state": [
            "NPPA",
            "NPPB",
            "RYR2",
            "ATP2A2",
            "CACNA1C",
            "CAMK2D",
            "GJA1",
            "GJA5",
            "SCN5A",
            "KCNN2",
            "KCNN3",
            "KCNJ2",
            "KCNJ5",
            "HCN4",
            "PITX2",
            "TBX5",
            "ATRNL1",
            "MYH7",
        ],
        "macrophage_complement_state": [
            "LST1",
            "C1QA",
            "C1QB",
            "C1QC",
            "CD68",
            "CD163",
            "FCGR3A",
            "AIF1",
            "TYROBP",
            "TLR2",
            "TLR4",
            "IL1B",
            "NFKBIA",
            "CXCL9",
            "CXCL10",
        ],
        "lymphoid_trm_activation_state": [
            "CD3D",
            "CD3E",
            "CD8A",
            "CD4",
            "CD69",
            "PDCD1",
            "CCR7",
            "CCL5",
            "GZMB",
            "IFNG",
            "CXCL13",
            "NKG7",
        ],
        "endothelial_inflammatory_state": [
            "PECAM1",
            "VWF",
            "KDR",
            "ACKR1",
            "ICAM1",
            "VCAM1",
            "SELE",
            "SELP",
            "CLDN5",
            "EMCN",
        ],
        "adipocyte_interface_state": [
            "ADIPOQ",
            "PLIN1",
            "LIPE",
            "FABP4",
            "LPL",
            "CFD",
        ],
    }
)

ALL_MODULES: OrderedDict[str, list[str]] = OrderedDict()
ALL_MODULES.update(MODEL_MODULES)
ALL_MODULES.update(REFINED_MODULES)

MODULE_LABELS = {
    "atrial_fibrotic_substrate_score": "Fibrotic\nsubstrate",
    "immune_adipose_border_score": "Immune-adipose\nborder",
    "atrial_electrical_remodeling_score": "Electrical\nremodelling",
    "fibroblast_matrix_state": "Fibroblast\nmatrix",
    "myofibroblast_activation_state": "Myofibroblast\nactivation",
    "cardiomyocyte_electrical_stress_state": "CM electrical\nstress",
    "macrophage_complement_state": "Macrophage\ncomplement",
    "lymphoid_trm_activation_state": "TRM/T-cell\nactivation",
    "endothelial_inflammatory_state": "Endothelial\ninflammation",
    "adipocyte_interface_state": "Adipocyte\ninterface",
}

CELL_TYPE_ORDER = [
    "CM",
    "FB",
    "EC",
    "Endocardial",
    "Myeloid",
    "Lymphoid",
    "Mesothelial",
    "PC",
    "SMC",
    "Neuron",
    "Adipo",
    "Mast",
]

KEY_CONTRASTS = [
    ("FB", "fibroblast_matrix_state"),
    ("FB", "myofibroblast_activation_state"),
    ("CM", "cardiomyocyte_electrical_stress_state"),
    ("Myeloid", "macrophage_complement_state"),
    ("Lymphoid", "lymphoid_trm_activation_state"),
    ("EC", "endothelial_inflammatory_state"),
]

CONTRAST_LABELS = {
    ("FB", "fibroblast_matrix_state"): "FB matrix",
    ("FB", "myofibroblast_activation_state"): "FB myofibroblast",
    ("CM", "cardiomyocyte_electrical_stress_state"): "CM electrical",
    ("Myeloid", "macrophage_complement_state"): "Myeloid complement",
    ("Lymphoid", "lymphoid_trm_activation_state"): "Lymphoid TRM",
    ("EC", "endothelial_inflammatory_state"): "EC inflammation",
}

PALETTE = {
    "ink": "#2B2F33",
    "muted": "#6F7D8C",
    "grid": "#DDE3EA",
    "panel": "#FFFFFF",
    "bg": "#F7F9FB",
    "af": "#B84D4B",
    "sr": "#3278B8",
    "accent": "#2F8E7E",
    "gold": "#C7903E",
    "purple": "#6D5BA6",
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


def strip_quotes(value: str) -> str:
    return value.strip().strip('"')


def validate_input_files() -> None:
    if not METADATA.exists():
        raise FileNotFoundError(f"Missing metadata file: {METADATA}")
    missing = []
    for sample, (accession, _) in SAMPLE_FILES.items():
        path = COUNTS_DIR / f"{accession}_{sample}RNA.counts.tsv.gz"
        if not path.exists():
            missing.append(str(path))
            continue
        try:
            with gzip.open(path, "rt") as handle:
                handle.readline()
        except OSError as exc:
            raise OSError(f"Counts file is not a valid gzip archive: {path}") from exc
    if missing:
        raise FileNotFoundError("Missing count files:\n" + "\n".join(missing))


def load_metadata() -> pd.DataFrame:
    metadata = pd.read_csv(METADATA, sep="\t", compression="gzip")
    metadata = metadata.rename(columns={metadata.columns[0]: "barcode"})
    metadata["barcode"] = metadata["barcode"].astype(str)
    metadata["cell_type"] = metadata["cell_type"].astype(str)
    metadata["sample"] = metadata["sample"].astype(str)
    metadata["Rhythm"] = metadata["Rhythm"].astype(str)
    metadata["sex"] = metadata["sex"].astype(str)
    metadata = metadata.set_index("barcode", drop=False)
    return metadata


def target_genes() -> list[str]:
    return sorted({gene.upper() for genes in ALL_MODULES.values() for gene in genes})


def count_file_path(sample: str) -> Path:
    accession, _ = SAMPLE_FILES[sample]
    return COUNTS_DIR / f"{accession}_{sample}RNA.counts.tsv.gz"


def read_count_header(handle: gzip.GzipFile) -> list[str]:
    header = handle.readline().rstrip("\n")
    tokens = [strip_quotes(item) for item in header.split("\t")]
    if tokens and tokens[0] == "":
        tokens = tokens[1:]
    return tokens


def extract_sample_targets(
    path: Path,
    sample: str,
    metadata: pd.DataFrame,
    genes: list[str],
) -> tuple[pd.DataFrame, list[dict[str, object]]]:
    gene_set = set(genes)
    target_counts = {gene: None for gene in genes}
    detected_raw = {gene: 0.0 for gene in genes}
    detected_cells = {gene: 0 for gene in genes}
    genes_seen: set[str] = set()

    with gzip.open(path, "rt") as handle:
        barcodes = read_count_header(handle)
        if not barcodes:
            raise ValueError(f"No cell barcodes found in {path}")
        sample_barcode_set = set(metadata.loc[metadata["sample"] == sample].index)
        if barcodes[0] not in sample_barcode_set and len(barcodes) > 1 and barcodes[1] in sample_barcode_set:
            barcodes = barcodes[1:]
        library = np.zeros(len(barcodes), dtype=np.float64)

        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            first_tab = line.find("\t")
            if first_tab <= 0:
                continue
            gene = strip_quotes(line[:first_tab]).upper()
            values = np.fromstring(line[first_tab + 1 :], sep="\t", dtype=np.float32)
            if values.size != len(barcodes):
                raise ValueError(
                    f"Gene {gene} in {path.name} has {values.size} values, "
                    f"expected {len(barcodes)}"
                )
            library += values
            if gene in gene_set and target_counts[gene] is None:
                values64 = values.astype(np.float64, copy=True)
                target_counts[gene] = values64
                detected_raw[gene] = float(values64.sum())
                detected_cells[gene] = int((values64 > 0).sum())
                genes_seen.add(gene)

    sample_meta = metadata.loc[metadata["sample"] == sample].copy()
    missing_barcodes = sorted(set(barcodes) - set(sample_meta.index))
    if missing_barcodes:
        preview = ", ".join(missing_barcodes[:5])
        raise ValueError(f"{sample} has count barcodes absent from metadata: {preview}")

    sample_meta = sample_meta.loc[barcodes].reset_index(drop=True)
    sample_meta["n_counts"] = library
    safe_library = np.where(library > 0, library, np.nan)
    expression = {}
    for gene in genes:
        counts = target_counts[gene]
        if counts is None:
            log_norm = np.zeros(len(barcodes), dtype=np.float64)
        else:
            log_norm = np.log1p((counts / safe_library) * 10000.0)
            log_norm = np.nan_to_num(log_norm, nan=0.0, posinf=0.0, neginf=0.0)
        expression[gene] = log_norm

    sample_expression = pd.DataFrame(expression)
    cell_table = pd.concat(
        [
            sample_meta[["barcode", "cell_type", "sample", "sex", "Rhythm", "n_counts"]],
            sample_expression,
        ],
        axis=1,
    )

    inventory_rows = []
    for gene in genes:
        inventory_rows.append(
            {
                "sample": sample,
                "rhythm": SAMPLE_FILES[sample][1],
                "gene": gene,
                "present_in_counts": gene in genes_seen,
                "raw_count_sum": detected_raw[gene],
                "detected_cells": detected_cells[gene],
                "n_cells": len(barcodes),
                "detected_cell_fraction": detected_cells[gene] / len(barcodes),
            }
        )
    return cell_table, inventory_rows


def zscore_columns(frame: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    values = frame[columns].astype(float)
    means = values.mean(axis=0)
    stds = values.std(axis=0, ddof=0).replace(0, np.nan)
    zvalues = values.sub(means, axis=1).div(stds, axis=1).fillna(0.0)
    zvalues.columns = [f"{column}_z" for column in columns]
    return zvalues


def add_module_scores(cells: pd.DataFrame, inventory: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    zcolumns = zscore_columns(cells, genes)
    scored = pd.concat([cells[["barcode", "cell_type", "sample", "sex", "Rhythm", "n_counts"]], zcolumns], axis=1)
    present_genes = set(inventory.loc[inventory["present_in_counts"], "gene"])
    for module_name, module_genes in ALL_MODULES.items():
        present = [f"{gene.upper()}_z" for gene in module_genes if gene.upper() in present_genes]
        if not present:
            scored[module_name] = np.nan
        else:
            scored[module_name] = scored[present].mean(axis=1)
    return scored


def build_summary_tables(scored: pd.DataFrame, inventory: pd.DataFrame) -> dict[str, pd.DataFrame]:
    module_columns = list(ALL_MODULES.keys())
    sample_cell_type = (
        scored.groupby(["sample", "Rhythm", "sex", "cell_type"], observed=True)[module_columns]
        .mean()
        .reset_index()
    )
    counts = (
        scored.groupby(["sample", "Rhythm", "sex", "cell_type"], observed=True)
        .size()
        .reset_index(name="n_cells")
    )
    sample_cell_type = sample_cell_type.merge(counts, on=["sample", "Rhythm", "sex", "cell_type"], how="left")

    cell_type_means = (
        scored.groupby("cell_type", observed=True)[module_columns]
        .mean()
        .reindex([ct for ct in CELL_TYPE_ORDER if ct in scored["cell_type"].unique()])
        .reset_index()
    )
    cell_type_counts = scored["cell_type"].value_counts().rename_axis("cell_type").reset_index(name="n_cells")
    cell_type_means = cell_type_means.merge(cell_type_counts, on="cell_type", how="left")

    contrasts = []
    for cell_type, sub in sample_cell_type.groupby("cell_type", observed=True):
        for module in module_columns:
            af = sub.loc[sub["Rhythm"] == "AF", module].dropna()
            sr = sub.loc[sub["Rhythm"] == "SR", module].dropna()
            if af.empty or sr.empty:
                continue
            contrasts.append(
                {
                    "cell_type": cell_type,
                    "module": module,
                    "af_mean": float(af.mean()),
                    "sr_mean": float(sr.mean()),
                    "af_minus_sr": float(af.mean() - sr.mean()),
                    "af_n_samples": int(af.shape[0]),
                    "sr_n_samples": int(sr.shape[0]),
                    "direction": "AF higher" if af.mean() > sr.mean() else "SR higher",
                }
            )
    contrast_table = pd.DataFrame(contrasts).sort_values(["cell_type", "module"]).reset_index(drop=True)

    module_enrichment = []
    for module in module_columns:
        ranked = cell_type_means[["cell_type", "n_cells", module]].dropna().sort_values(module, ascending=False)
        for rank, row in enumerate(ranked.head(5).itertuples(index=False), start=1):
            module_enrichment.append(
                {
                    "module": module,
                    "rank": rank,
                    "cell_type": row.cell_type,
                    "mean_score": float(getattr(row, module)),
                    "n_cells": int(row.n_cells),
                }
            )
    enrichment = pd.DataFrame(module_enrichment)

    module_gene_inventory = []
    global_gene_presence = inventory.groupby("gene", observed=True)["present_in_counts"].any()
    for module, genes in ALL_MODULES.items():
        present = [gene.upper() for gene in genes if bool(global_gene_presence.get(gene.upper(), False))]
        missing = [gene.upper() for gene in genes if not bool(global_gene_presence.get(gene.upper(), False))]
        module_gene_inventory.append(
            {
                "module": module,
                "n_signature_genes": len(genes),
                "n_present_genes": len(present),
                "present_genes": ";".join(present),
                "missing_genes": ";".join(missing),
            }
        )
    module_gene_inventory = pd.DataFrame(module_gene_inventory)

    return {
        "sample_cell_type": sample_cell_type,
        "cell_type_means": cell_type_means,
        "contrasts": contrast_table,
        "enrichment": enrichment,
        "module_gene_inventory": module_gene_inventory,
    }


def short_module_name(module: str) -> str:
    return MODULE_LABELS.get(module, module.replace("_", " "))


def draw_heatmap(ax: plt.Axes, data: pd.DataFrame, columns: list[str], title: str, vlim: float = 1.4) -> None:
    matrix = data.set_index("cell_type")[columns]
    cmap = LinearSegmentedColormap.from_list("af_div", ["#2166AC", "#F7F7F7", "#B2182B"])
    image = ax.imshow(matrix.values, aspect="auto", cmap=cmap, vmin=-vlim, vmax=vlim)
    ax.set_xticks(np.arange(len(columns)))
    ax.set_xticklabels([short_module_name(column) for column in columns], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index.tolist())
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9)
    ax.tick_params(length=0)
    for i in range(matrix.shape[0] + 1):
        ax.axhline(i - 0.5, color="white", lw=0.7)
    for j in range(matrix.shape[1] + 1):
        ax.axvline(j - 0.5, color="white", lw=0.7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = plt.colorbar(image, ax=ax, fraction=0.036, pad=0.025)
    cbar.ax.set_ylabel("Mean z-score", rotation=90, labelpad=6, fontsize=7)
    cbar.outline.set_linewidth(0.5)


def draw_dataset_panel(ax: plt.Axes, scored: pd.DataFrame) -> None:
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.0, 0.98, "a", fontweight="bold", fontsize=12, va="top")
    ax.text(0.08, 0.98, "GSE238242 single-nucleus layer", fontsize=9, fontweight="bold", va="top", color=PALETTE["ink"])
    ax.text(0.08, 0.90, "Left atrial appendage RNA profiles", fontsize=7.5, color=PALETTE["muted"], va="top")

    n_cells = scored.shape[0]
    samples = scored[["sample", "Rhythm"]].drop_duplicates()
    af_n = int((samples["Rhythm"] == "AF").sum())
    sr_n = int((samples["Rhythm"] == "SR").sum())
    stats = [
        ("Nuclei", f"{n_cells:,}", PALETTE["accent"]),
        ("Samples", f"{samples.shape[0]}", PALETTE["purple"]),
        ("AF / SR", f"{af_n} / {sr_n}", PALETTE["af"]),
    ]
    x0 = 0.08
    for idx, (label, value, color) in enumerate(stats):
        y = 0.77 - idx * 0.13
        ax.add_patch(Rectangle((x0, y - 0.055), 0.23, 0.075, color=color, alpha=0.12, lw=0))
        ax.text(x0 + 0.015, y, value, fontsize=12, fontweight="bold", color=color, va="center")
        ax.text(x0 + 0.31, y, label, fontsize=7.5, color=PALETTE["ink"], va="center")

    cell_counts = scored["cell_type"].value_counts().reindex([ct for ct in CELL_TYPE_ORDER if ct in scored["cell_type"].unique()])
    total = cell_counts.sum()
    y = 0.37
    ax.text(0.08, y + 0.07, "Cell-state composition", fontsize=8, fontweight="bold", color=PALETTE["ink"])
    colors = ["#4775B8", "#C46A63", "#5AA482", "#8B6FB3", "#D8A24D", "#6D8798", "#A85C91", "#7AA6B8", "#B68B6A", "#808080", "#C7A864", "#9B9B9B"]
    left = 0.08
    for i, (cell_type, count) in enumerate(cell_counts.items()):
        width = 0.78 * count / total
        ax.add_patch(Rectangle((left, y), width, 0.036, color=colors[i % len(colors)], lw=0))
        left += width
    ax.add_patch(Rectangle((0.08, y), 0.78, 0.036, fill=False, edgecolor="#FFFFFF", lw=0.8))
    legend_y = y - 0.06
    for i, (cell_type, count) in enumerate(cell_counts.head(8).items()):
        col = i % 2
        row = i // 2
        ax.scatter(0.09 + col * 0.39, legend_y - row * 0.055, s=20, color=colors[i % len(colors)])
        ax.text(
            0.12 + col * 0.39,
            legend_y - row * 0.055,
            f"{cell_type} ({count:,})",
            fontsize=6.6,
            va="center",
            color=PALETTE["ink"],
        )
    ax.text(
        0.08,
        0.03,
        "Purpose: cell-state refinement of spatial-score interpretation;\nnot a wet-lab or hospital-cohort validation.",
        fontsize=6.8,
        color=PALETTE["muted"],
        va="bottom",
    )


def draw_contrast_panel(ax: plt.Axes, sample_cell_type: pd.DataFrame, contrasts: pd.DataFrame) -> None:
    rows = []
    for cell_type, module in KEY_CONTRASTS:
        hit = contrasts[(contrasts["cell_type"] == cell_type) & (contrasts["module"] == module)]
        if hit.empty:
            continue
        rows.append((cell_type, module, float(hit.iloc[0]["af_minus_sr"])))
    labels = [CONTRAST_LABELS.get((cell_type, module), f"{cell_type}: {short_module_name(module).replace(chr(10), ' ')}") for cell_type, module, _ in rows]
    values = [value for _, _, value in rows]
    y_positions = np.arange(len(rows))
    colors = [PALETTE["af"] if value > 0 else PALETTE["sr"] for value in values]
    ax.axvline(0, color=PALETTE["ink"], lw=0.7)
    ax.barh(y_positions, values, color=colors, alpha=0.82, height=0.58)
    x_pad = max(0.08, (max(values) - min(values)) * 0.18)
    ax.set_xlim(min(values) - x_pad, max(values) + x_pad)
    for y, (_, _, value) in zip(y_positions, rows):
        ha = "left" if value >= 0 else "right"
        offset = 0.018 if value >= 0 else -0.018
        ax.text(value + offset, y, f"{value:+.2f}", va="center", ha=ha, fontsize=6.8, color=PALETTE["ink"])

    ax.set_yticks(y_positions)
    ax.set_yticklabels(labels, fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel("AF - SR sample-level mean score")
    ax.set_title("d  AF/SR cell-state shifts", loc="left", fontsize=9, fontweight="bold")
    ax.grid(axis="x", color=PALETTE["grid"], lw=0.6)
    ax.set_axisbelow(True)


def draw_mapping_panel(ax: plt.Axes, enrichment: pd.DataFrame) -> None:
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.0, 0.98, "e  Refined interpretation", fontsize=9, fontweight="bold", va="top", color=PALETTE["ink"])
    rows = [
        ("Spatial fibrotic substrate", "FB / myofibroblast matrix", "Atrial collagen-scar substrate"),
        ("Immune-adipose border", "Myeloid + TRM/T-cell modules", "Inflammatory epicardial interface"),
        ("Electrical remodelling", "Cardiomyocyte stress state", "Conduction and Ca2+ handling axis"),
    ]
    y_positions = [0.76, 0.52, 0.28]
    colors = [PALETTE["af"], PALETTE["gold"], PALETTE["sr"]]
    for y, (left, middle, right), color in zip(y_positions, rows, colors):
        ax.add_patch(Rectangle((0.02, y - 0.075), 0.28, 0.105, color=color, alpha=0.12, lw=0))
        ax.add_patch(Rectangle((0.38, y - 0.075), 0.28, 0.105, color=color, alpha=0.08, lw=0))
        ax.add_patch(Rectangle((0.72, y - 0.075), 0.25, 0.105, color=color, alpha=0.12, lw=0))
        ax.annotate("", xy=(0.37, y - 0.022), xytext=(0.31, y - 0.022), arrowprops=dict(arrowstyle="->", lw=0.8, color=PALETTE["muted"]))
        ax.annotate("", xy=(0.71, y - 0.022), xytext=(0.67, y - 0.022), arrowprops=dict(arrowstyle="->", lw=0.8, color=PALETTE["muted"]))
        ax.text(0.035, y, left, fontsize=6.8, color=PALETTE["ink"], va="center", wrap=True)
        ax.text(0.395, y, middle, fontsize=6.8, color=PALETTE["ink"], va="center", wrap=True)
        ax.text(0.735, y, right, fontsize=6.8, color=PALETTE["ink"], va="center", wrap=True)

    ax.text(
        0.02,
        0.04,
        "Use: strengthens biological interpretability of the public spatial model while preserving cautious AF/SR wording.",
        fontsize=6.8,
        color=PALETTE["muted"],
        va="bottom",
    )


def create_figure(scored: pd.DataFrame, tables: dict[str, pd.DataFrame]) -> None:
    apply_publication_style()
    cell_type_means = tables["cell_type_means"]
    displayed_cell_types = [ct for ct in CELL_TYPE_ORDER if ct in cell_type_means["cell_type"].tolist()]
    cell_type_means = cell_type_means.set_index("cell_type").loc[displayed_cell_types].reset_index()

    fig = plt.figure(figsize=(13.8, 8.2), facecolor=PALETTE["bg"])
    gs = fig.add_gridspec(
        nrows=3,
        ncols=6,
        left=0.075,
        right=0.965,
        bottom=0.085,
        top=0.93,
        wspace=0.95,
        hspace=1.05,
    )
    fig.suptitle(
        "AF single-nucleus refinement anchors spatial scores to atrial cell states",
        x=0.055,
        y=0.985,
        ha="left",
        fontsize=12,
        fontweight="bold",
        color=PALETTE["ink"],
    )

    ax_a = fig.add_subplot(gs[0:2, 0:2])
    draw_dataset_panel(ax_a, scored)

    ax_b = fig.add_subplot(gs[0:2, 2:4])
    draw_heatmap(ax_b, cell_type_means, list(MODEL_MODULES.keys()), "b  Original spatial model axes", vlim=1.3)

    ax_c = fig.add_subplot(gs[0:2, 4:6])
    draw_heatmap(ax_c, cell_type_means, list(REFINED_MODULES.keys()), "c  Refined cell-state modules", vlim=1.5)

    ax_d = fig.add_subplot(gs[2, 0:3])
    draw_contrast_panel(ax_d, tables["sample_cell_type"], tables["contrasts"])

    ax_e = fig.add_subplot(gs[2, 3:6])
    draw_mapping_panel(ax_e, tables["enrichment"])

    for ext, kwargs in [
        ("png", {"dpi": 450}),
        ("pdf", {}),
        ("svg", {}),
        ("tiff", {"dpi": 300, "pil_kwargs": {"compression": "tiff_lzw"}}),
    ]:
        fig.savefig(FIGURE_STEM.with_suffix(f".{ext}"), **kwargs)
    plt.close(fig)


def write_report(tables: dict[str, pd.DataFrame], scored: pd.DataFrame) -> None:
    enrichment = tables["enrichment"]
    contrasts = tables["contrasts"]
    top_by_module = enrichment[enrichment["rank"] == 1].copy()
    key_lines = []
    for module in ALL_MODULES:
        hit = top_by_module[top_by_module["module"] == module]
        if hit.empty:
            continue
        row = hit.iloc[0]
        key_lines.append(
            f"- `{module}` was most enriched in `{row['cell_type']}` "
            f"(mean score {row['mean_score']:.2f}, n={int(row['n_cells']):,} nuclei)."
        )

    contrast_lines = []
    for cell_type, module in KEY_CONTRASTS:
        hit = contrasts[(contrasts["cell_type"] == cell_type) & (contrasts["module"] == module)]
        if hit.empty:
            continue
        row = hit.iloc[0]
        contrast_lines.append(
            f"- `{cell_type}` / `{module}`: AF-SR = {row['af_minus_sr']:.2f} "
            f"({row['direction']}; AF n={int(row['af_n_samples'])}, SR n={int(row['sr_n_samples'])})."
        )

    sample_table = markdown_table(
        scored[["sample", "Rhythm", "sex"]]
        .drop_duplicates()
        .sort_values(["Rhythm", "sample"])
        .reset_index(drop=True)
    )
    cell_counts = markdown_table(
        scored["cell_type"]
        .value_counts()
        .rename_axis("cell_type")
        .reset_index(name="n_nuclei")
    )

    report = f"""# GSE238242 AF Cell-State Refinement Report

## Dataset

Source: public GSE238242 left atrial appendage single-nucleus RNA data.

This analysis used {scored.shape[0]:,} nuclei from seven samples. The dataset is
used as an orthogonal cell-state refinement layer for the AF spatial model, not
as a replacement for spatial or wet-lab validation.

{sample_table}

## Cell-Type Composition

{cell_counts}

## Module-to-Cell-State Mapping

{chr(10).join(key_lines)}

## Exploratory AF-vs-SR Sample-Level Contrasts

{chr(10).join(contrast_lines)}

## Interpretation

The refinement layer supports a three-axis interpretation of the AF spatial
model: fibrotic substrate scores are anchored primarily to fibroblast and
myofibroblast matrix states; immune-adipose border scores resolve into myeloid
and tissue-resident T-cell activation modules; and electrical-remodelling scores
map most directly to cardiomyocyte stress programs. Because the dataset contains
three AF and four SR donors, AF-vs-SR shifts should be described as exploratory
sample-level contrasts rather than definitive differential-expression results.

## Output Files

- `data/processed/gse238242_cell_module_scores.tsv`
- `data/processed/gse238242_target_gene_detection.tsv`
- `results/gse238242_sample_cell_type_module_summary.tsv`
- `results/gse238242_cell_type_module_means.tsv`
- `results/gse238242_cell_type_af_sr_contrasts.tsv`
- `results/gse238242_refined_module_enrichment.tsv`
- `results/gse238242_module_gene_inventory.tsv`
- `figures/Figure_7_gse238242_cell_state_refinement.*`
"""
    (DOCS / "af_spatial_model_gse238242_cell_state_refinement_report.md").write_text(report, encoding="utf-8")


def markdown_table(frame: pd.DataFrame) -> str:
    """Render a small dataframe as Markdown without optional dependencies."""
    text = frame.copy()
    for column in text.columns:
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


def write_outputs(scored: pd.DataFrame, inventory: pd.DataFrame, tables: dict[str, pd.DataFrame]) -> None:
    scored.to_csv(PROCESSED / "gse238242_cell_module_scores.tsv", sep="\t", index=False)
    inventory.to_csv(PROCESSED / "gse238242_target_gene_detection.tsv", sep="\t", index=False)
    tables["sample_cell_type"].to_csv(RESULTS / "gse238242_sample_cell_type_module_summary.tsv", sep="\t", index=False)
    tables["cell_type_means"].to_csv(RESULTS / "gse238242_cell_type_module_means.tsv", sep="\t", index=False)
    tables["contrasts"].to_csv(RESULTS / "gse238242_cell_type_af_sr_contrasts.tsv", sep="\t", index=False)
    tables["enrichment"].to_csv(RESULTS / "gse238242_refined_module_enrichment.tsv", sep="\t", index=False)
    tables["module_gene_inventory"].to_csv(RESULTS / "gse238242_module_gene_inventory.tsv", sep="\t", index=False)


def main() -> None:
    ensure_dirs()
    validate_input_files()
    metadata = load_metadata()
    genes = target_genes()

    cell_tables = []
    inventory_rows = []
    for sample in SAMPLE_FILES:
        path = count_file_path(sample)
        print(f"Processing {sample}: {path.name}", flush=True)
        sample_cells, sample_inventory = extract_sample_targets(path, sample, metadata, genes)
        cell_tables.append(sample_cells)
        inventory_rows.extend(sample_inventory)

    cells = pd.concat(cell_tables, ignore_index=True)
    inventory = pd.DataFrame(inventory_rows)
    scored = add_module_scores(cells, inventory, genes)
    tables = build_summary_tables(scored, inventory)
    write_outputs(scored, inventory, tables)
    create_figure(scored, tables)
    write_report(tables, scored)
    print(f"Wrote {FIGURE_STEM.with_suffix('.png')}")


if __name__ == "__main__":
    main()
