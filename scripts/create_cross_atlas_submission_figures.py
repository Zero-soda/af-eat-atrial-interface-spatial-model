#!/usr/bin/env python3
"""Create the Python-only cross-atlas submission figure set."""

from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_PACKAGES = ROOT / ".python_packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw


FIG = ROOT / "figures"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"

AXES = ["fibrotic_matrix_axis", "immune_interface_axis", "electrical_myocyte_axis"]
AXIS_LABEL = {
    "fibrotic_matrix_axis": "Fibroblast / matrix",
    "immune_interface_axis": "Immune cell",
    "electrical_myocyte_axis": "Cardiomyocyte / electrical",
}
AXIS_SHORT = {
    "fibrotic_matrix_axis": "Fibroblast/matrix",
    "immune_interface_axis": "Immune cell",
    "electrical_myocyte_axis": "CM/electrical",
}
AXIS_COLOR = {
    "fibrotic_matrix_axis": "#B85A4B",
    "immune_interface_axis": "#3F8782",
    "electrical_myocyte_axis": "#596FA8",
}
AF = "#B4473D"
SR = "#3977A8"
INK = "#20262D"
MUTED = "#68737F"
GRID = "#D8DEE5"
PALE = "#F4F6F8"
EAT = "#C48B32"
AA = "#438879"
CMAP = LinearSegmentedColormap.from_list("spatial_score", ["#31588E", "#F7F7F3", "#B84C45"])


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.5,
            "axes.titlesize": 7,
            "axes.labelsize": 6.5,
            "xtick.labelsize": 5.8,
            "ytick.labelsize": 5.8,
            "legend.fontsize": 5.8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.5,
            "ytick.major.width": 0.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.facecolor": "white",
        }
    )


def panel_label(ax: plt.Axes, label: str, x: float = -0.12, y: float = 1.08) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top", color=INK)


def quiet_axes(ax: plt.Axes) -> None:
    ax.spines["left"].set_color("#9AA5B1")
    ax.spines["bottom"].set_color("#9AA5B1")
    ax.tick_params(color="#9AA5B1", length=2.5)
    ax.grid(axis="x", color=GRID, linewidth=0.45, zorder=0)
    ax.set_axisbelow(True)


def benjamini_hochberg(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    adjusted = np.empty_like(values)
    running = 1.0
    for rank, index in reversed(list(enumerate(order, start=1))):
        running = min(running, values[index] * len(values) / rank)
        adjusted[index] = running
    return np.clip(adjusted, 0, 1)


def save_all(fig: plt.Figure, stem: str, width_mm: float = 183) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    base = FIG / stem
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    tiff_path = base.with_suffix(".tiff")
    fig.savefig(tiff_path, dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    with Image.open(tiff_path) as rendered:
        rgb = Image.new("RGB", rendered.size, "white")
        if rendered.mode == "RGBA":
            rgb.paste(rendered, mask=rendered.getchannel("A"))
        else:
            rgb.paste(rendered.convert("RGB"))
        rgb.save(tiff_path, compression="tiff_lzw", dpi=(600, 600))
    plt.close(fig)


def spatial_scatter(ax: plt.Axes, table: pd.DataFrame, score: str, title: str = "", size: float = 3.0) -> None:
    values = table[score].astype(float)
    limit = max(float(np.nanquantile(np.abs(values), 0.95)), 0.4)
    ax.scatter(table["x"], table["y"], c=values, cmap=CMAP, vmin=-limit, vmax=limit, s=size, linewidths=0)
    ax.invert_yaxis()
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    if title:
        ax.set_title(title, fontsize=6.2, color=AXIS_COLOR.get(score, INK), pad=2)


def strip_by_module(ax: plt.Axes, table: pd.DataFrame, value: str, ylabel: str, zero: bool = False) -> None:
    rng = np.random.default_rng(12)
    for index, module in enumerate(AXES):
        values = table.loc[table["module"] == module, value].dropna().to_numpy()
        jitter = rng.uniform(-0.12, 0.12, len(values))
        ax.scatter(np.full(len(values), index) + jitter, values, s=14, color=AXIS_COLOR[module], alpha=0.82, edgecolor="white", linewidth=0.3, zorder=3)
        if len(values):
            ax.plot([index - 0.18, index + 0.18], [np.median(values)] * 2, color=INK, lw=1.1, zorder=4)
    if zero:
        ax.axhline(0, color="#7F8A96", lw=0.6, ls="--")
    ax.set_xticks(range(3), [AXIS_SHORT[module] for module in AXES], rotation=25, ha="right")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color=GRID, linewidth=0.45)
    ax.set_axisbelow(True)
    ax.spines["left"].set_color("#9AA5B1")
    ax.spines["bottom"].set_color("#9AA5B1")


def figure1() -> None:
    fig, ax = plt.subplots(figsize=(183 / 25.4, 4.45))
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_label(ax, "a", x=0.0, y=1.0)
    ax.text(0.04, 0.95, "Leakage-resistant cross-atlas transfer", fontsize=10, fontweight="bold", color=INK, va="top")
    ax.text(0.04, 0.89, "Modules are frozen before the AF spatial cohort is examined", fontsize=7, color=MUTED, va="top")

    steps = [
        (0.035, 0.34, 0.205, 0.42, "1  Derive", "GSE238242\nSingle-nucleus RNA-seq\n7 donors | 11,986 nuclei", "Freeze genes and\nequal weights", "#E8EEF7", "#536DA8"),
        (0.285, 0.34, 0.25, 0.42, "2  Validate anatomy", "E-MTAB-12975\n4 LA sections | 5,822 spots\n\nGSE218539\n12 LAA/PV sections | 12,236 spots", "Compartment concordance\nand Moran's I", "#E5F1EF", "#3F837B"),
        (0.58, 0.34, 0.18, 0.42, "3  Apply to AF", "GSE261363 GeoMx\n4 patients | 48 ROIs", "Patient-level\nborder - distal", "#F6ECE7", "#B85A4B"),
        (0.805, 0.34, 0.16, 0.42, "4  Test transfer", "CTSN + GSE69890\n242 atrial samples\n\nGSE135445\n12 EAT samples", "Disease association\nmay fail", "#F5F0E4", "#9A752D"),
    ]
    for x, y, w, h, title, dataset, task, fill, color in steps:
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012", facecolor=fill, edgecolor=color, linewidth=0.9)
        ax.add_patch(box)
        ax.text(x + 0.018, y + h - 0.04, title, fontsize=7.2, fontweight="bold", color=color, va="top")
        ax.text(x + 0.018, y + h - 0.12, dataset, fontsize=5.8, color=INK, va="top", linespacing=1.35)
        ax.plot([x + 0.018, x + w - 0.018], [y + 0.105, y + 0.105], color=color, alpha=0.35, lw=0.6)
        ax.text(x + 0.018, y + 0.075, task, fontsize=5.9, color=MUTED, va="top")
    for x1, x2 in [(0.24, 0.285), (0.535, 0.58), (0.76, 0.805)]:
        ax.annotate("", xy=(x2 - 0.008, 0.55), xytext=(x1 + 0.008, 0.55), arrowprops=dict(arrowstyle="-|>", color="#7B8794", lw=0.9))

    ax.text(0.04, 0.23, "Frozen outputs", fontsize=6.5, fontweight="bold", color=INK, va="center")
    for i, module in enumerate(AXES):
        x = 0.17 + i * 0.19
        ax.scatter(x, 0.23, s=34, color=AXIS_COLOR[module], zorder=3)
        ax.text(x + 0.018, 0.23, AXIS_LABEL[module], va="center", fontsize=6.1, color=INK)

    boundary_x, boundary_y, boundary_w, boundary_h = 0.715, 0.13, 0.25, 0.15
    ax.add_patch(
        Rectangle(
            (boundary_x, boundary_y),
            boundary_w,
            boundary_h,
            facecolor="white",
            edgecolor="#8D98A4",
            lw=0.7,
        )
    )
    ax.text(boundary_x + 0.014, boundary_y + 0.112, "Inference boundary", fontsize=6.0, fontweight="bold", color=INK)
    ax.text(boundary_x + 0.014, boundary_y + 0.070, "Anatomical portability ≠ AF association", fontsize=5.0, color=MUTED)
    ax.text(boundary_x + 0.014, boundary_y + 0.033, "No clinical prediction or causal claim", fontsize=5.0, color=MUTED)
    save_all(fig, "Figure_1_cross_atlas_architecture")


def figure2() -> None:
    spots = pd.read_csv(PROCESSED / "cross_atlas_hca_left_atrium_spot_scores.tsv.gz", sep="\t")
    specificity = pd.read_csv(PROCESSED / "cross_atlas_hca_reference_specificity.tsv", sep="\t")
    moran = pd.read_csv(PROCESSED / "cross_atlas_hca_morans_i.tsv", sep="\t")
    representative = spots[spots["section"] == spots["section"].drop_duplicates().iloc[0]]
    fig = plt.figure(figsize=(183 / 25.4, 5.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.28, 0.9], hspace=0.40, wspace=0.36)
    for col, module in enumerate(AXES):
        ax = fig.add_subplot(gs[0, col])
        spatial_scatter(ax, representative, module, AXIS_LABEL[module], size=4.0)
        if col == 0:
            panel_label(ax, "a", x=-0.18)
    ax = fig.add_subplot(gs[1, 0])
    strip_by_module(ax, specificity, "target_spearman_r", "Target reference Spearman r", zero=True)
    panel_label(ax, "b")
    ax.set_title("Target-compartment concordance", loc="left", fontweight="bold", color=INK)
    ax = fig.add_subplot(gs[1, 1])
    strip_by_module(ax, specificity, "target_minus_max_off_target", "Target - max off-target r", zero=True)
    panel_label(ax, "c")
    ax.set_title("Reference specificity", loc="left", fontweight="bold", color=INK)
    ax = fig.add_subplot(gs[1, 2])
    strip_by_module(ax, moran, "morans_i", "Moran's I", zero=True)
    panel_label(ax, "d")
    ax.set_title("Spatial autocorrelation", loc="left", fontweight="bold", color=INK)
    fig.suptitle("Frozen module scores retain expected organization in Human Cell Atlas left atrium", x=0.06, ha="left", fontsize=9, fontweight="bold", color=INK)
    fig.text(0.06, 0.935, "4 sections from 3 non-diseased donors; 5,822 spots. Dots in b-d are sections; bars denote medians.", fontsize=6.2, color=MUTED)
    save_all(fig, "Figure_2_hca_spatial_validation")


def figure3() -> None:
    spots = pd.read_csv(PROCESSED / "cross_atlas_gse218539_spot_scores.tsv.gz", sep="\t")
    spec = pd.read_csv(PROCESSED / "cross_atlas_gse218539_anchor_specificity.tsv", sep="\t")
    moran = pd.read_csv(PROCESSED / "cross_atlas_gse218539_morans_i.tsv", sep="\t")
    la_name = spots.loc[spots["anatomy"] == "LAA", "section"].drop_duplicates().iloc[0]
    pv_name = spots.loc[spots["anatomy"] == "PV", "section"].drop_duplicates().iloc[0]
    fig = plt.figure(figsize=(183 / 25.4, 6.2))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.82], hspace=0.35, wspace=0.32)
    for row, section in enumerate([la_name, pv_name]):
        sub = spots[spots["section"] == section]
        for col, module in enumerate(AXES):
            ax = fig.add_subplot(gs[row, col])
            spatial_scatter(ax, sub, module, AXIS_LABEL[module] if row == 0 else "", size=3.2)
            if col == 0:
                ax.text(-0.02, 0.96, f"{'LAA' if row == 0 else 'PV'}  {section}", transform=ax.transAxes, fontsize=6.2, fontweight="bold", color=INK, va="top")
                panel_label(ax, "a" if row == 0 else "b", x=-0.18)
    bottom = [
        ("target_spearman_r", "Target-anchor Spearman r", "c", "Cross-laboratory concordance", spec),
        ("target_minus_max_off_target", "Target - max off-target r", "d", "Anchor specificity", spec),
        ("morans_i", "Moran's I", "e", "Spatial autocorrelation", moran),
    ]
    for col, (value, ylabel, label, title, table) in enumerate(bottom):
        ax = fig.add_subplot(gs[2, col])
        strip_by_module(ax, table, value, ylabel, zero=True)
        panel_label(ax, label)
        ax.set_title(title, loc="left", fontweight="bold", color=INK)
    fig.suptitle("Cross-laboratory transfer to left-atrial appendage and pulmonary-vein tissue", x=0.06, ha="left", fontsize=9, fontweight="bold", color=INK)
    fig.text(0.06, 0.95, "12 sections from 8 unused transplant donors; 12,236 spots. All 36 target correlations and Moran's I values are positive.", fontsize=6.2, color=MUTED)
    save_all(fig, "Figure_3_gse218539_spatial_validation")


def figure4() -> None:
    roi = pd.read_csv(PROCESSED / "frozen_gse261363_roi_scores.tsv", sep="\t")
    delta = pd.read_csv(RESULTS / "frozen_gse261363_patient_border_deltas.tsv", sep="\t")
    effects = pd.read_csv(RESULTS / "frozen_gse261363_effect_summary.tsv", sep="\t")
    patient_order = roi[["patient_id", "condition"]].drop_duplicates().sort_values(["condition", "patient_id"])
    grouped = roi.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[AXES].mean()
    row_keys = []
    for row in patient_order.itertuples():
        for tissue in ["AA", "EAT"]:
            for area in ["border", "distal"]:
                row_keys.append((row.patient_id, row.condition, tissue, area))
    matrix = []
    labels = []
    for patient, condition, tissue, area in row_keys:
        hit = grouped.query("patient_id == @patient and tissue_short == @tissue and area == @area")
        matrix.append(hit[AXES].iloc[0].to_numpy())
        labels.append(f"{patient} {condition}  {tissue} {area}")
    matrix = np.asarray(matrix, float)

    fig = plt.figure(figsize=(183 / 25.4, 6.0))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.16, 1.0, 1.0], height_ratios=[1.0, 1.0], hspace=0.42, wspace=0.45)
    ax = fig.add_subplot(gs[:, 0])
    limit = max(np.quantile(np.abs(matrix), 0.96), 0.6)
    im = ax.imshow(matrix, aspect="auto", cmap=CMAP, vmin=-limit, vmax=limit)
    ax.set_xticks(range(3), [AXIS_SHORT[x] for x in AXES], rotation=30, ha="right")
    ax.set_yticks(range(len(labels)), labels)
    for i, (_, condition, _, _) in enumerate(row_keys):
        ax.get_yticklabels()[i].set_color(AF if condition == "AF" else SR)
    for i in range(4, len(labels), 4):
        ax.axhline(i - 0.5, color="white", lw=1.4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    panel_label(ax, "a", x=-0.42, y=1.02)
    ax.set_title("Patient-stratum mean scores", loc="left", fontweight="bold", color=INK)
    cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.04)
    cbar.set_label("Mean z-score")
    cbar.outline.set_linewidth(0.5)

    rng = np.random.default_rng(4)
    for col, tissue in enumerate(["AA", "EAT"]):
        ax = fig.add_subplot(gs[0, col + 1])
        for i, module in enumerate(AXES):
            sub = delta[(delta["tissue_short"] == tissue) & (delta["axis"] == module)]
            for condition, color, offset in [("AF", AF, -0.12), ("SR", SR, 0.12)]:
                values = sub.loc[sub["condition"] == condition, "border_minus_distal"].to_numpy()
                ax.scatter(np.full(len(values), i + offset) + rng.uniform(-0.025, 0.025, len(values)), values, s=24, color=color, edgecolor="white", linewidth=0.4, zorder=3)
                ax.plot([i + offset - 0.07, i + offset + 0.07], [np.mean(values)] * 2, color=color, lw=1.2)
        ax.axhline(0, color="#7F8A96", ls="--", lw=0.6)
        ax.set_xticks(range(3), [AXIS_SHORT[x] for x in AXES], rotation=25, ha="right")
        ax.set_ylabel("Border - distal score")
        ax.set_title(f"{tissue} patient-level effects", loc="left", fontweight="bold", color=AA if tissue == "AA" else EAT)
        ax.grid(axis="y", color=GRID, lw=0.45)
        ax.set_axisbelow(True)
        panel_label(ax, "b" if tissue == "AA" else "c")
        if tissue == "AA":
            ax.scatter([], [], color=AF, label="AF")
            ax.scatter([], [], color=SR, label="SR")
            ax.legend(ncols=2, loc="upper right")

    ax = fig.add_subplot(gs[1, 1:])
    y = np.arange(6)
    rows = []
    for tissue in ["AA", "EAT"]:
        for module in AXES:
            rows.append(effects[(effects["tissue_short"] == tissue) & (effects["axis"] == module)].iloc[0])
    values = np.array([row["AF_enhancement_over_SR"] for row in rows])
    colors = [AXIS_COLOR[row["axis"]] for row in rows]
    ax.axvline(0, color="#7F8A96", lw=0.7)
    ax.hlines(y, 0, values, color=colors, lw=2)
    ax.scatter(values, y, color=colors, s=30, zorder=3)
    ax.set_yticks(y, [f"{row['tissue_short']}  {AXIS_SHORT[row['axis']]}" for row in rows])
    ax.invert_yaxis()
    ax.set_xlabel("Observed AF-SR border contrast")
    ax.set_title("Descriptive four-patient contrast", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "d", x=-0.03)
    quiet_axes(ax)
    fig.suptitle("Frozen module scores provide a descriptive four-patient spatial application", x=0.055, ha="left", fontsize=9, fontweight="bold", color=INK)
    fig.text(
        0.055,
        0.95,
        "GSE261363: 2 AF and 2 SR patients, 48 GeoMx regions. Regions are visualized; patients define quantitative effects.",
        fontsize=6.2,
        color=MUTED,
    )
    save_all(fig, "Figure_4_frozen_gse261363_application")


def figure5() -> None:
    loo = pd.read_csv(RESULTS / "frozen_gse261363_leave_one_gene_out.tsv", sep="\t")
    random = pd.read_csv(RESULTS / "frozen_gse261363_random_gene_controls.tsv", sep="\t")
    coverage = pd.read_csv(RESULTS / "frozen_gse261363_gene_coverage.tsv", sep="\t")
    effects = pd.read_csv(RESULTS / "frozen_gse261363_effect_summary.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 3.4), gridspec_kw={"width_ratios": [1.18, 1.15, 0.72], "wspace": 0.45})
    fig.subplots_adjust(top=0.76, bottom=0.18)

    ax = axes[0]
    positions = []
    labels = []
    pos = 0
    for tissue in ["AA", "EAT"]:
        for module in AXES:
            sub = loo[(loo["tissue_short"] == tissue) & (loo["axis"] == module)]
            vals = sub["AF_enhancement_over_SR"].to_numpy()
            observed = effects[(effects["tissue_short"] == tissue) & (effects["axis"] == module)]["AF_enhancement_over_SR"].iloc[0]
            ax.plot([np.min(vals), np.max(vals)], [pos, pos], color=AXIS_COLOR[module], lw=2.4, alpha=0.75)
            ax.scatter([np.median(vals)], [pos], color="white", edgecolor=AXIS_COLOR[module], s=28, linewidth=1.0, zorder=3)
            ax.scatter([observed], [pos], color=AXIS_COLOR[module], s=16, zorder=4)
            positions.append(pos)
            labels.append(f"{tissue}  {AXIS_SHORT[module]}")
            pos += 1
        pos += 0.45
    ax.axvline(0, color="#7F8A96", lw=0.6, ls="--")
    ax.set_yticks(positions, labels)
    ax.invert_yaxis()
    ax.set_xlabel("Observed AF-SR contrast")
    ax.set_title("Single-gene omission", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "a", x=-0.28)
    quiet_axes(ax)

    ax = axes[1]
    rows = []
    for tissue in ["AA", "EAT"]:
        for module in AXES:
            rows.append(random[(random["tissue_short"] == tissue) & (random["axis"] == module)].iloc[0])
    y = np.arange(len(rows))
    null_median = np.array([row["random_median"] for row in rows])
    null_low = np.array([row["random_2_5pct"] for row in rows])
    null_high = np.array([row["random_97_5pct"] for row in rows])
    obs = np.array([row["observed_AF_enhancement_over_SR"] for row in rows])
    ax.axvline(0, color="#7F8A96", lw=0.6)
    ax.errorbar(
        null_median,
        y,
        xerr=np.vstack([null_median - null_low, null_high - null_median]),
        fmt="o",
        color="#9AA5B1",
        ecolor="#BCC4CC",
        ms=3,
        lw=1,
        capsize=2,
        label="Matched null 2.5th-97.5th percentiles",
    )
    for i, row in enumerate(rows):
        ax.scatter(obs[i], y[i], s=25, color=AXIS_COLOR[row["axis"]], zorder=3)
        ax.text(max(obs[i], null_high[i]) + 0.03, y[i], f"P={row['empirical_two_sided_p']:.2f}", va="center", fontsize=5.2, color=MUTED)
    ax.set_yticks(y, [f"{row['tissue_short']}  {AXIS_SHORT[row['axis']]}" for row in rows])
    ax.invert_yaxis()
    ax.set_xlabel("Observed AF-SR contrast")
    ax.set_title("Expression-matched controls", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "b", x=-0.23)
    quiet_axes(ax)

    ax = axes[2]
    coverage = coverage.set_index("axis").loc[AXES].reset_index()
    frac = coverage["coverage_fraction"].to_numpy()
    ax.barh(np.arange(3), frac, color=[AXIS_COLOR[m] for m in AXES], height=0.55)
    for i, row in coverage.iterrows():
        ax.text(min(row["coverage_fraction"] + 0.03, 1.04), i, f"{int(row['n_present_genes'])}/{int(row['n_frozen_genes'])}", va="center", fontsize=5.8)
    ax.set_yticks(np.arange(3), [AXIS_SHORT[m] for m in AXES])
    ax.invert_yaxis()
    ax.set_xlim(0, 1.08)
    ax.set_xlabel("GeoMx gene coverage")
    ax.set_title("Platform coverage", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "c", x=-0.35)
    quiet_axes(ax)
    fig.suptitle("Sensitivity analyses do not establish four-patient disease specificity", x=0.055, y=0.98, ha="left", fontsize=9, fontweight="bold", color=INK)
    fig.text(0.055, 0.89, "Ranges summarize all gene omissions; controls show empirical 2.5th-97.5th percentiles from 1,000 expression-matched gene sets.", fontsize=6.2, color=MUTED)
    save_all(fig, "Figure_5_frozen_robustness")


def figure6() -> None:
    effects = pd.read_csv(PROCESSED / "frozen_external_validation_effects.tsv", sep="\t")
    meta = pd.read_csv(PROCESSED / "frozen_external_validation_meta_analysis.tsv", sep="\t")
    controls = pd.read_csv(PROCESSED / "frozen_external_validation_random_controls.tsv", sep="\t")
    fig = plt.figure(figsize=(183 / 25.4, 6.15))
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=[1.36, 1.0],
        height_ratios=[1.0, 0.82],
        left=0.10,
        right=0.97,
        bottom=0.12,
        top=0.84,
        hspace=0.62,
        wspace=0.48,
    )

    ax = fig.add_subplot(gs[:, 0])
    rows = []
    y = 0
    tick_positions = []
    tick_labels = []
    for module in AXES:
        rows.append((y, module, None, None))
        tick_positions.append(y)
        tick_labels.append(AXIS_LABEL[module])
        y += 0.65
        for dataset in ["CTSN", "GSE69890", "GSE135445_EAT"]:
            row = effects[(effects["module"] == module) & (effects["dataset"] == dataset)].iloc[0]
            rows.append((y, module, dataset, row))
            tick_positions.append(y)
            label = {"CTSN": "CTSN", "GSE69890": "GSE69890", "GSE135445_EAT": "GSE135445 EAT"}[dataset]
            tick_labels.append("   " + label)
            y += 0.72
        row = meta[meta["module"] == module].iloc[0]
        rows.append((y, module, "Pooled atrial", row))
        tick_positions.append(y)
        tick_labels.append("   Exploratory pooled LA (2 cohorts)")
        y += 1.0
    ax.axvline(0, color="#68737F", lw=0.7, ls="--")
    for ypos, module, dataset, row in rows:
        if row is None:
            continue
        marker = "D" if dataset == "Pooled atrial" else "o"
        size = 32 if marker == "D" else 22
        ax.plot([row["hedges_lower"], row["hedges_upper"]], [ypos, ypos], color=AXIS_COLOR[module], lw=1.2 if marker == "D" else 0.9)
        ax.scatter(row["hedges_g"], ypos, marker=marker, s=size, color=AXIS_COLOR[module], edgecolor="white", linewidth=0.4, zorder=3)
    ax.set_yticks(tick_positions, tick_labels)
    for text in ax.get_yticklabels():
        if not text.get_text().startswith("   "):
            text.set_fontweight("bold")
            for module in AXES:
                if text.get_text() == AXIS_LABEL[module]:
                    text.set_color(AXIS_COLOR[module])
    ax.invert_yaxis()
    ax.set_xlabel("Hedges' g for AF versus SR (95% CI)")
    ax.set_title("Cohort effects; exploratory LA synthesis", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "a", x=-0.27, y=1.03)
    quiet_axes(ax)

    ax = fig.add_subplot(gs[0, 1])
    meta_order = meta.set_index("module").loc[AXES].reset_index()
    y = np.arange(3)
    ax.axvline(0, color="#68737F", lw=0.7, ls="--")
    for i, row in meta_order.iterrows():
        module = row["module"]
        ax.plot([row["hedges_lower"], row["hedges_upper"]], [i, i], color=AXIS_COLOR[module], lw=1.5)
        ax.scatter(row["hedges_g"], i, marker="D", s=34, color=AXIS_COLOR[module], zorder=3)
        ax.text(
            0.985,
            i,
            f"I²={row['I2']:.0f}%",
            transform=ax.get_yaxis_transform(),
            ha="right",
            va="center",
            fontsize=5.6,
            color=MUTED,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8},
        )
    ax.set_yticks(y, [AXIS_SHORT[m] for m in AXES])
    ax.invert_yaxis()
    ax.set_xlabel("Random-effects Hedges' g")
    ax.set_title("Exploratory synthesis of two\nleft-atrial cohorts", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "b", x=-0.20)
    quiet_axes(ax)

    ax = fig.add_subplot(gs[1, 1])
    controls = controls.copy()
    controls["bh_q"] = benjamini_hochberg(controls["empirical_two_sided_p"].to_numpy())
    pivot = controls.pivot(index="dataset", columns="module", values="empirical_two_sided_p").reindex(index=["CTSN", "GSE69890", "GSE135445_EAT"], columns=AXES)
    q_pivot = controls.pivot(index="dataset", columns="module", values="bh_q").reindex(index=["CTSN", "GSE69890", "GSE135445_EAT"], columns=AXES)
    image = ax.imshow(pivot.to_numpy(), vmin=0, vmax=1, cmap="Blues_r", aspect="auto")
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            color = "white" if pivot.iloc[i, j] < 0.28 else INK
            ax.text(
                j,
                i,
                f"P={pivot.iloc[i, j]:.3f}\nq={q_pivot.iloc[i, j]:.3f}",
                ha="center",
                va="center",
                fontsize=5.0,
                color=color,
            )
    ax.set_xticks(range(3), [AXIS_SHORT[m] for m in AXES], rotation=25, ha="right")
    ax.set_yticks(range(3), ["CTSN", "GSE69890", "GSE135445 EAT"])
    ax.set_title("Empirical random-module P values", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "c", x=-0.20)
    for spine in ax.spines.values():
        spine.set_visible(False)
    colorbar = fig.colorbar(image, ax=ax, fraction=0.048, pad=0.035)
    colorbar.set_label("Two-sided empirical P", fontsize=5.5)
    colorbar.ax.tick_params(labelsize=5.0, width=0.4, length=2)
    fig.suptitle(
        "Anatomically portable modules show heterogeneous associations with AF across cohorts",
        x=0.055,
        y=0.975,
        ha="left",
        fontsize=9,
        fontweight="bold",
        color=INK,
    )
    fig.text(
        0.055,
        0.925,
        "Frozen gene identities, directions and equal weights were unchanged; all pooled 95% CIs included the null.",
        fontsize=5.9,
        color=MUTED,
    )
    fig.text(
        0.055,
        0.895,
        "CTSN: 31 AF/31 SR; GSE69890: 130 AF/50 SR; GSE135445 EAT: 6 AF/6 SR. Positive g denotes a higher module score in AF.",
        fontsize=5.7,
        color=MUTED,
    )
    save_all(fig, "Figure_6_frozen_external_validation")


def supplementary1() -> None:
    hca = pd.read_csv(PROCESSED / "cross_atlas_hca_left_atrium_spot_scores.tsv.gz", sep="\t")
    gse = pd.read_csv(PROCESSED / "cross_atlas_gse218539_spot_scores.tsv.gz", sep="\t")
    datasets = [("HCA", name, hca[hca["section"] == name]) for name in hca["section"].drop_duplicates()]
    datasets += [("GSE218539", name, gse[gse["section"] == name]) for name in gse["section"].drop_duplicates()]
    fig, axes = plt.subplots(4, 12, figsize=(12.0, 8.2))
    fig.subplots_adjust(left=0.008, right=0.995, bottom=0.015, top=0.925, wspace=0.08, hspace=0.34)
    for index, (atlas, section, table) in enumerate(datasets):
        row = index // 4
        group = index % 4
        for axis_index, module in enumerate(AXES):
            col = group * 3 + axis_index
            ax = axes[row, col]
            spatial_scatter(ax, table, module, size=1.5)
            if axis_index == 0:
                ax.text(0.0, 1.01, f"{atlas} | {section}", transform=ax.transAxes, fontsize=5.1, fontweight="bold", color=INK)
            if row == 0:
                ax.set_title(AXIS_SHORT[module], fontsize=5.2, color=AXIS_COLOR[module], y=1.10, pad=0)
    fig.text(
        0.02,
        0.995,
        "All spatial sections scored with frozen modules",
        ha="left",
        va="top",
        fontsize=9,
        fontweight="bold",
        color=INK,
    )
    save_all(fig, "Supplementary_Figure_1_all_sections", width_mm=305)


def supplementary2() -> None:
    stats = pd.read_csv(PROCESSED / "cross_atlas_frozen_module_gene_statistics.tsv", sep="\t")
    modules = pd.read_csv(PROCESSED / "cross_atlas_frozen_modules.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 3.5), gridspec_kw={"wspace": 0.45})
    fig.subplots_adjust(top=0.78, bottom=0.16)
    for i, module in enumerate(AXES):
        ax = axes[i]
        sub = stats[stats["axis"] == module]
        ax.scatter(sub["specificity"], sub["detected_samples"], s=14, color="#B8C0C8", alpha=0.75)
        selected = sub[sub["selected"]]
        ax.scatter(selected["specificity"], selected["detected_samples"], s=22, color=AXIS_COLOR[module], edgecolor="white", linewidth=0.4)
        top = modules[modules["axis"] == module].sort_values("rank").head(4)
        for label_index, row in enumerate(top.itertuples()):
            hit = selected[selected["gene"] == row.gene]
            if not hit.empty:
                ax.annotate(
                    row.gene,
                    (hit["specificity"].iloc[0], hit["detected_samples"].iloc[0]),
                    xytext=(4, 4 + label_index * 6),
                    textcoords="offset points",
                    fontsize=5.0,
                    color=INK,
                )
        ax.axvline(0, color="#7F8A96", lw=0.6, ls="--")
        ax.axhline(4, color="#7F8A96", lw=0.6, ls=":")
        ax.set_xlabel("Target - off-target expression")
        ax.set_ylabel("Donors with detection")
        ax.set_ylim(0.5, 7.85)
        ax.set_title(f"{AXIS_LABEL[module]}\n{len(selected)} frozen genes", loc="left", fontweight="bold", color=AXIS_COLOR[module])
        panel_label(ax, chr(ord("a") + i), x=-0.18)
        ax.grid(color=GRID, lw=0.4)
    fig.suptitle("Frozen-module derivation uses donor coverage and target-compartment specificity", x=0.055, y=0.98, ha="left", fontsize=9, fontweight="bold", color=INK)
    save_all(fig, "Supplementary_Figure_2_module_derivation_coverage")


def supplementary3() -> None:
    paired = pd.read_csv(RESULTS / "gse263154_eat_raa_paired_deltas.tsv", sep="\t")
    labels = paired["score_label"].drop_duplicates().tolist()
    fig, axes = plt.subplots(1, len(labels), figsize=(183 / 25.4, 3.2), sharey=False, gridspec_kw={"wspace": 0.45})
    fig.subplots_adjust(top=0.72, bottom=0.16)
    for index, label in enumerate(labels):
        ax = axes[index]
        sub = paired[paired["score_label"] == label]
        for row in sub.itertuples():
            ax.plot([0, 1], [row.RAA_score, row.EAT_score], color="#9AA5B1", lw=0.9)
            ax.scatter([0], [row.RAA_score], color=AA, s=20, zorder=3)
            ax.scatter([1], [row.EAT_score], color=EAT, s=20, zorder=3)
        ax.axhline(0, color=GRID, lw=0.5)
        ax.set_xticks([0, 1], ["RAA", "EAT"])
        ax.set_title(label.replace(" ", "\n", 1), fontsize=6.1, color=INK)
        ax.spines["left"].set_color("#9AA5B1")
        ax.spines["bottom"].set_color("#9AA5B1")
        panel_label(ax, chr(ord("a") + index), x=-0.25, y=1.08)
        if index == 0:
            ax.set_ylabel("Donor-level mean z-score")
    fig.suptitle("Paired CITE-seq supports EAT immune identity but not AF confirmation", x=0.055, y=0.98, ha="left", fontsize=9, fontweight="bold", color=INK)
    fig.text(0.055, 0.88, "Two paired donors; lines connect right-atrial-appendage and EAT summaries.", fontsize=6.2, color=MUTED)
    save_all(fig, "Supplementary_Figure_3_citeseq_immune_context")


def supplementary4() -> None:
    loo = pd.read_csv(PROCESSED / "frozen_external_validation_leave_one_gene_out.tsv", sep="\t")
    spatial = pd.read_csv(RESULTS / "frozen_gse261363_leave_one_gene_out.tsv", sep="\t")
    fig, axes = plt.subplots(2, 3, figsize=(183 / 25.4, 6.0), gridspec_kw={"hspace": 0.55, "wspace": 0.38})
    for col, module in enumerate(AXES):
        ax = axes[0, col]
        sub = spatial[(spatial["axis"] == module) & (spatial["tissue_short"] == "AA")].sort_values("AF_enhancement_over_SR")
        ax.scatter(sub["AF_enhancement_over_SR"], np.arange(len(sub)), color=AXIS_COLOR[module], s=16)
        ax.axvline(0, color="#7F8A96", lw=0.6, ls="--")
        ax.set_yticks(np.arange(len(sub)), sub["omitted_gene"], fontsize=4.8)
        ax.set_xlabel("AA observed AF-SR contrast")
        ax.set_title(AXIS_LABEL[module], loc="left", fontweight="bold", color=AXIS_COLOR[module])
        quiet_axes(ax)
        panel_label(ax, chr(ord("a") + col), x=-0.20)
    for col, module in enumerate(AXES):
        ax = axes[1, col]
        sub = loo[loo["module"] == module]
        datasets = [x for x in ["CTSN", "GSE69890", "GSE135445_EAT"] if x in sub["dataset"].unique()]
        for i, dataset in enumerate(datasets):
            vals = sub.loc[sub["dataset"] == dataset, "adjusted_beta"].dropna().to_numpy()
            ax.scatter(np.full(len(vals), i) + np.linspace(-0.12, 0.12, len(vals)), vals, s=10, color=AXIS_COLOR[module], alpha=0.72)
            ax.plot([i - 0.15, i + 0.15], [np.median(vals)] * 2, color=INK, lw=1)
        ax.axhline(0, color="#7F8A96", lw=0.6, ls="--")
        ax.set_xticks(range(len(datasets)), [x.replace("_EAT", "\nEAT") for x in datasets], rotation=20, ha="right")
        ax.set_ylabel("Leave-one-gene-out adjusted beta")
        ax.set_title(AXIS_LABEL[module], loc="left", fontweight="bold", color=AXIS_COLOR[module])
        ax.grid(axis="y", color=GRID, lw=0.4)
        panel_label(ax, chr(ord("d") + col), x=-0.20)
    fig.suptitle("Complete spatial and external leave-one-gene-out sensitivity", x=0.055, ha="left", fontsize=9, fontweight="bold", color=INK)
    save_all(fig, "Supplementary_Figure_4_frozen_sensitivity")


def supplementary5() -> None:
    permutation = pd.read_csv(PROCESSED / "spatial_moran_permutation.tsv", sep="\t")
    donor = pd.read_csv(PROCESSED / "spatial_donor_level_summary.tsv", sep="\t")
    common = pd.read_csv(PROCESSED / "spatial_common_gene_sensitivity.tsv", sep="\t")
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(183 / 25.4, 3.8),
        gridspec_kw={"width_ratios": [1.0, 1.15, 1.0], "wspace": 0.48},
    )
    fig.subplots_adjust(top=0.74, bottom=0.21)

    ax = axes[0]
    rng = np.random.default_rng(20260726)
    positions = {
        ("E-MTAB-12975", module): index
        for index, module in enumerate(AXES)
    }
    positions.update(
        {
            ("GSE218539", module): index + 4
            for index, module in enumerate(AXES)
        }
    )
    for (atlas, module), sub in permutation.groupby(["atlas", "module"], observed=True):
        y = positions[(atlas, module)]
        jitter = rng.uniform(-0.12, 0.12, len(sub))
        ax.scatter(
            sub["standardized_z"],
            np.full(len(sub), y) + jitter,
            color=AXIS_COLOR[module],
            s=14,
            alpha=0.8,
            edgecolor="white",
            linewidth=0.3,
        )
    labels = [
        f"HCA  {AXIS_SHORT[module]}" for module in AXES
    ] + [""] + [
        f"GSE218539  {AXIS_SHORT[module]}" for module in AXES
    ]
    ax.set_yticks(range(7), labels)
    ax.axvline(1.96, color="#7F8A96", lw=0.6, ls="--")
    ax.set_xlabel("Permutation-standardized Moran's I (z)")
    ax.set_title("Spatial null distributions", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "a", x=-0.28)
    quiet_axes(ax)

    ax = axes[1]
    groups = [("E-MTAB-12975", "LA"), ("GSE218539", "LAA"), ("GSE218539", "PV")]
    x_base = np.arange(len(groups))
    offsets = [-0.20, 0.0, 0.20]
    for module, offset in zip(AXES, offsets):
        for index, (atlas, anatomy) in enumerate(groups):
            sub = donor[
                (donor["atlas"] == atlas)
                & (donor["anatomy"] == anatomy)
                & (donor["module"] == module)
            ]
            x = np.full(len(sub), x_base[index] + offset)
            ax.scatter(
                x,
                sub["target_spearman_r"],
                color=AXIS_COLOR[module],
                s=18,
                alpha=0.82,
                edgecolor="white",
                linewidth=0.3,
            )
            if len(sub):
                ax.plot(
                    [x_base[index] + offset - 0.07, x_base[index] + offset + 0.07],
                    [sub["target_spearman_r"].median()] * 2,
                    color=INK,
                    lw=1.0,
                )
    ax.axhline(0, color="#7F8A96", lw=0.6, ls="--")
    ax.set_xticks(x_base, ["HCA\nLA", "GSE218539\nLAA", "GSE218539\nPV"])
    ax.set_ylabel("Donor-level target Spearman r")
    ax.set_title("Donor and anatomy summaries", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "b", x=-0.22)
    ax.grid(axis="y", color=GRID, lw=0.45)
    ax.set_axisbelow(True)
    ax.spines["left"].set_color("#9AA5B1")
    ax.spines["bottom"].set_color("#9AA5B1")
    for module in AXES:
        ax.scatter([], [], color=AXIS_COLOR[module], label=AXIS_SHORT[module])
    legend_handles, legend_labels = ax.get_legend_handles_labels()

    ax = axes[2]
    rows = []
    for atlas in ["E-MTAB-12975", "GSE218539"]:
        for module in AXES:
            rows.append((atlas, module))
    for y, (atlas, module) in enumerate(rows):
        sub = common[(common["atlas"] == atlas) & (common["module"] == module)]
        values = sub["target_spearman_r_delta_common_minus_full"]
        jitter = rng.uniform(-0.10, 0.10, len(values))
        ax.scatter(
            values,
            np.full(len(values), y) + jitter,
            color=AXIS_COLOR[module],
            s=14,
            alpha=0.8,
            edgecolor="white",
            linewidth=0.3,
        )
        ax.plot(
            [values.median(), values.median()],
            [y - 0.16, y + 0.16],
            color=INK,
            lw=1.0,
        )
    ax.axvline(0, color="#7F8A96", lw=0.6, ls="--")
    ax.set_yticks(
        range(len(rows)),
        [
            f"{'HCA' if atlas == 'E-MTAB-12975' else 'GSE218539'}  {AXIS_SHORT[module]}"
            for atlas, module in rows
        ],
    )
    ax.invert_yaxis()
    ax.set_xlabel("Delta target r (common - full)")
    ax.set_title("Common-gene sensitivity", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "c", x=-0.25)
    quiet_axes(ax)

    fig.suptitle(
        "Formal spatial nulls and donor-level sensitivity support anatomical localization",
        x=0.055,
        y=0.98,
        ha="left",
        fontsize=9,
        fontweight="bold",
        color=INK,
    )
    fig.text(
        0.055,
        0.88,
        "999 within-section permutations; donor summaries average sections within donor and anatomy; common-gene scores use GeoMx-detectable genes.",
        fontsize=6.0,
        color=MUTED,
    )
    fig.legend(
        legend_handles,
        legend_labels,
        loc="upper center",
        bbox_to_anchor=(0.58, 0.82),
        ncols=3,
        fontsize=5.0,
        columnspacing=1.1,
        handletextpad=0.35,
        frameon=False,
    )
    save_all(fig, "Supplementary_Figure_5_spatial_robustness")


def supplementary6() -> None:
    ucell = pd.read_csv(PROCESSED / "spatial_ucell_sensitivity.tsv", sep="\t")
    donor_loo = pd.read_csv(PROCESSED / "derivation_donor_leave_one_out.tsv", sep="\t")
    random = pd.read_csv(RESULTS / "gse261363_multifeature_random_controls.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(183 / 25.4, 6.1))
    fig.subplots_adjust(top=0.79, bottom=0.12, hspace=0.52, wspace=0.38)

    for panel, ax, equal_column, rank_column, title, axis_label in [
        (
            "a",
            axes[0, 0],
            "equal_weight_target_spearman_r",
            "ucell_target_spearman_r",
            "Target-compartment concordance",
            "Target Spearman r",
        ),
        (
            "b",
            axes[0, 1],
            "equal_weight_morans_i",
            "ucell_morans_i",
            "Spatial autocorrelation",
            "Moran's I",
        ),
    ]:
        for module in AXES:
            sub = ucell[ucell["module"] == module]
            ax.scatter(
                sub[equal_column],
                sub[rank_column],
                color=AXIS_COLOR[module],
                s=18,
                alpha=0.78,
                edgecolor="white",
                linewidth=0.35,
            )
        low = min(ucell[equal_column].min(), ucell[rank_column].min())
        high = max(ucell[equal_column].max(), ucell[rank_column].max())
        margin = (high - low) * 0.08
        ax.plot([low - margin, high + margin], [low - margin, high + margin], "--", color="#87929E", lw=0.7)
        ax.set_xlim(low - margin, high + margin)
        ax.set_ylim(low - margin, high + margin)
        ax.set_xlabel(f"Equal-weight {axis_label}")
        ax.set_ylabel(f"UCell-style {axis_label}")
        ax.set_title(title, loc="left", fontweight="bold", color=INK)
        panel_label(ax, panel)
        ax.grid(color=GRID, lw=0.45)
        ax.set_axisbelow(True)
        ax.spines["left"].set_color("#9AA5B1")
        ax.spines["bottom"].set_color("#9AA5B1")

    ax = axes[1, 0]
    donors = list(donor_loo["omitted_donor"].drop_duplicates())
    offsets = [-0.18, 0.0, 0.18]
    for module, offset in zip(AXES, offsets):
        values = (
            donor_loo[donor_loo["module"] == module]
            .set_index("omitted_donor")
            .loc[donors, "original_gene_retention_fraction"]
        )
        ax.scatter(
            values,
            np.arange(len(donors)) + offset,
            color=AXIS_COLOR[module],
            s=22,
            alpha=0.85,
            edgecolor="white",
            linewidth=0.35,
        )
    ax.set_yticks(range(len(donors)), donors)
    ax.set_xlim(0.84, 1.015)
    ax.set_xticks([0.85, 0.90, 0.95, 1.00])
    ax.set_xlabel("Original frozen genes retained")
    ax.set_title("Derivation-donor leave-one-out", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "c")
    quiet_axes(ax)

    ax = axes[1, 1]
    display_rows = []
    for module in AXES:
        for tissue in ["AA", "EAT"]:
            display_rows.append((module, tissue))
    y_positions = np.arange(len(display_rows))[::-1]
    for y, (module, tissue) in zip(y_positions, display_rows):
        row = random[(random["module"] == module) & (random["tissue_short"] == tissue)].iloc[0]
        ax.plot(
            [row["random_2_5pct"], row["random_97_5pct"]],
            [y, y],
            color="#A9B2BC",
            lw=2.2,
            solid_capstyle="round",
        )
        ax.scatter(
            row["observed_AF_enhancement_over_SR"],
            y,
            color=AXIS_COLOR[module],
            s=28,
            edgecolor="white",
            linewidth=0.4,
            zorder=3,
        )
        ax.text(
            0.73,
            y,
            f"q={row['bh_fdr_q']:.2f}",
            va="center",
            ha="right",
            fontsize=5.2,
            color=MUTED,
        )
    ax.axvline(0, color="#87929E", lw=0.7, ls="--")
    ax.set_yticks(
        y_positions,
        [f"{AXIS_SHORT[module]}  {tissue}" for module, tissue in display_rows],
    )
    ax.set_xlim(-0.72, 0.76)
    ax.set_xlabel("AF-minus-SR border enhancement")
    ax.set_title("Multifeature random-module controls", loc="left", fontweight="bold", color=INK)
    panel_label(ax, "d")
    quiet_axes(ax)

    fig.suptitle(
        "Alternative scoring and derivation sensitivity preserve anatomical transfer",
        x=0.055,
        y=0.98,
        ha="left",
        fontsize=9,
        fontweight="bold",
        color=INK,
    )
    fig.text(
        0.055,
        0.91,
        "Rank-based scoring uses maxRank=1,500; modules are reselected after omitting each of seven derivation donors.",
        fontsize=6.0,
        color=MUTED,
    )
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", color=AXIS_COLOR[module], label=AXIS_SHORT[module])
        for module in AXES
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.58, 0.86),
        ncols=3,
        fontsize=5.2,
        frameon=False,
    )
    save_all(fig, "Supplementary_Figure_6_advanced_robustness")


def make_qa_contact_sheet() -> None:
    stems = [
        "Figure_1_cross_atlas_architecture",
        "Figure_2_hca_spatial_validation",
        "Figure_3_gse218539_spatial_validation",
        "Figure_4_frozen_gse261363_application",
        "Figure_5_frozen_robustness",
        "Figure_6_frozen_external_validation",
        "Supplementary_Figure_1_all_sections",
        "Supplementary_Figure_2_module_derivation_coverage",
        "Supplementary_Figure_3_citeseq_immune_context",
        "Supplementary_Figure_4_frozen_sensitivity",
        "Supplementary_Figure_5_spatial_robustness",
        "Supplementary_Figure_6_advanced_robustness",
    ]
    images = [Image.open(FIG / f"{stem}.png").convert("RGB") for stem in stems]
    cell_w, cell_h = 900, 620
    rows = math.ceil(len(stems) / 2)
    sheet = Image.new("RGB", (cell_w * 2, cell_h * rows), "white")
    draw = ImageDraw.Draw(sheet)
    for index, (stem, image) in enumerate(zip(stems, images)):
        image.thumbnail((cell_w - 30, cell_h - 55), Image.Resampling.LANCZOS)
        x = (index % 2) * cell_w + (cell_w - image.width) // 2
        y = (index // 2) * cell_h + 35
        sheet.paste(image, (x, y))
        draw.text(((index % 2) * cell_w + 15, (index // 2) * cell_h + 10), stem, fill=INK)
    sheet.save(FIG / "qa_cross_atlas_contact_sheet.png", dpi=(150, 150))


def main() -> None:
    configure()
    figure1()
    figure2()
    figure3()
    figure4()
    figure5()
    figure6()
    supplementary1()
    supplementary2()
    supplementary3()
    supplementary4()
    supplementary5()
    supplementary6()
    make_qa_contact_sheet()
    print("Created 6 main figures, 6 supplementary figures and Python QA contact sheet")


if __name__ == "__main__":
    main()
