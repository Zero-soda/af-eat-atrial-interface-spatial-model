#!/usr/bin/env python3
"""Communications Biology-oriented controls for the AF spatial model.

This script tests whether the GSE261363 EAT-border signal is specific to the
curated spatial modules and border/distal annotation. It adds:

1. Size-matched random gene-set controls.
2. Housekeeping-gene negative control.
3. Within-patient border/distal label permutations.
4. Supplementary source tables for submission transparency.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PROTO = ROOT / "scripts" / "prototype_gse261363_af_border_model.py"
SCRIPT_REFINE = ROOT / "scripts" / "refine_gse238242_cell_state_modules.py"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"
SUPP = ROOT / "supplementary_tables"

N_ITER = 1000
SEED = 20260624

HOUSEKEEPING_GENES = [
    "ACTB",
    "GAPDH",
    "RPLP0",
    "HPRT1",
    "PPIA",
    "TBP",
    "RPL13A",
    "RPS18",
    "GUSB",
    "YWHAZ",
    "SDHA",
]

MODULE_RATIONALE = {
    "atrial_fibrotic_substrate_score": (
        "Original curated spatial axis",
        "Collagen, matrix remodelling and fibroblast/myofibroblast activation",
    ),
    "immune_adipose_border_score": (
        "Original curated spatial axis",
        "T-cell, macrophage, cytokine and innate inflammatory activity at the EAT-atrial interface",
    ),
    "atrial_electrical_remodeling_score": (
        "Original curated spatial axis",
        "Atrial stress, conduction, ion-channel and calcium-handling remodelling",
    ),
    "fibroblast_matrix_state": (
        "GSE238242-refined cell-state module",
        "Fibroblast extracellular-matrix state",
    ),
    "myofibroblast_activation_state": (
        "GSE238242-refined cell-state module",
        "Contractile fibroblast/myofibroblast activation state",
    ),
    "cardiomyocyte_electrical_stress_state": (
        "GSE238242-refined cell-state module",
        "Cardiomyocyte stress, conduction and calcium-handling state",
    ),
    "macrophage_complement_state": (
        "GSE238242-refined cell-state module",
        "Myeloid/macrophage complement and innate immune state",
    ),
    "lymphoid_trm_activation_state": (
        "GSE238242-refined cell-state module",
        "T-cell and tissue-resident memory-like activation state",
    ),
    "endothelial_inflammatory_state": (
        "GSE238242-refined cell-state module",
        "Endothelial inflammatory and vascular-interface state",
    ),
    "adipocyte_interface_state": (
        "GSE238242-refined cell-state module",
        "Adipocyte identity and lipid-interface state",
    ),
}


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def ensure_dirs() -> None:
    for path in [RESULTS, FIGURES, DOCS, SUPP]:
        path.mkdir(parents=True, exist_ok=True)


def metric_weights(metadata: pd.DataFrame, sample_keys: list[str], condition: str, tissue: str) -> pd.Series:
    """Linear weights for mean patient-level border-minus-distal effect."""
    weights = pd.Series(0.0, index=sample_keys)
    subset = metadata[(metadata["condition"] == condition) & (metadata["tissue_short"] == tissue)]
    patients = sorted(subset["patient_id"].unique())
    for patient in patients:
        patient_rows = subset[subset["patient_id"] == patient]
        for area, sign in [("border", 1.0), ("distal", -1.0)]:
            keys = patient_rows.loc[patient_rows["area"] == area, "sample_key"].tolist()
            if not keys:
                continue
            for key in keys:
                weights.loc[key] += sign / (len(patients) * len(keys))
    return weights


def compute_metric(score: pd.Series, weights_af: pd.Series, weights_sr: pd.Series) -> dict[str, float]:
    score = score.reindex(weights_af.index).astype(float)
    af_delta = float(np.dot(weights_af.to_numpy(), score.to_numpy()))
    sr_delta = float(np.dot(weights_sr.to_numpy(), score.to_numpy()))
    return {
        "AF_EAT_border_delta": af_delta,
        "SR_EAT_border_delta": sr_delta,
        "AF_over_SR_EAT_enhancement": af_delta - sr_delta,
    }


def module_score(zexpr: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [gene for gene in genes if gene in zexpr.index]
    if not present:
        return pd.Series(np.nan, index=zexpr.columns)
    return zexpr.loc[present].mean(axis=0)


def observed_composite(proto, zexpr: pd.DataFrame) -> pd.Series:
    component_scores = []
    for genes in proto.SIGNATURES.values():
        component_scores.append(module_score(zexpr, genes))
    return pd.concat(component_scores, axis=1).mean(axis=1)


def run_random_gene_controls(proto, zexpr: pd.DataFrame, weights_af: pd.Series, weights_sr: pd.Series) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    available = np.array(sorted(zexpr.index))
    signature_genes = {gene for genes in proto.SIGNATURES.values() for gene in genes if gene in zexpr.index}
    pool = np.array([gene for gene in available if gene not in signature_genes])
    module_sizes = {
        name: len([gene for gene in genes if gene in zexpr.index])
        for name, genes in proto.SIGNATURES.items()
    }
    rows = []
    for iteration in range(1, N_ITER + 1):
        components = []
        selected_modules = {}
        for module_name, size in module_sizes.items():
            genes = rng.choice(pool, size=size, replace=False).tolist()
            selected_modules[module_name] = ";".join(genes)
            components.append(module_score(zexpr, genes))
        composite = pd.concat(components, axis=1).mean(axis=1)
        metric = compute_metric(composite, weights_af, weights_sr)
        rows.append(
            {
                "iteration": iteration,
                "control_type": "size_matched_random_composite",
                **metric,
                **{f"{module}_genes": genes for module, genes in selected_modules.items()},
            }
        )
    return pd.DataFrame(rows)


def shuffled_metadata(metadata: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    shuffled = metadata.copy()
    for _, idx in shuffled.groupby(["patient_id", "tissue_short"], observed=True).groups.items():
        idx = list(idx)
        shuffled.loc[idx, "area"] = rng.permutation(shuffled.loc[idx, "area"].to_numpy())
    return shuffled


def run_label_permutations(metadata: pd.DataFrame, sample_keys: list[str], composite: pd.Series) -> pd.DataFrame:
    rng = np.random.default_rng(SEED + 1)
    rows = []
    for iteration in range(1, N_ITER + 1):
        permuted = shuffled_metadata(metadata, rng)
        weights_af = metric_weights(permuted, sample_keys, "AF", "EAT")
        weights_sr = metric_weights(permuted, sample_keys, "SR", "EAT")
        metric = compute_metric(composite, weights_af, weights_sr)
        rows.append({"iteration": iteration, "control_type": "within_patient_border_distal_permutation", **metric})
    return pd.DataFrame(rows)


def empirical_summary(observed: dict[str, float], random_df: pd.DataFrame, perm_df: pd.DataFrame, housekeeping: dict[str, float]) -> pd.DataFrame:
    rows = []
    for metric in ["AF_EAT_border_delta", "SR_EAT_border_delta", "AF_over_SR_EAT_enhancement"]:
        obs = observed[metric]
        rand = random_df[metric].astype(float)
        perm = perm_df[metric].astype(float)
        rows.append(
            {
                "metric": metric,
                "observed": obs,
                "housekeeping_control": housekeeping[metric],
                "random_control_mean": float(rand.mean()),
                "random_control_sd": float(rand.std(ddof=1)),
                "random_control_95pct_low": float(rand.quantile(0.025)),
                "random_control_95pct_high": float(rand.quantile(0.975)),
                "random_empirical_exceedance_ge_observed": float(((rand >= obs).sum() + 1) / (len(rand) + 1)),
                "permutation_control_mean": float(perm.mean()),
                "permutation_control_sd": float(perm.std(ddof=1)),
                "permutation_control_95pct_low": float(perm.quantile(0.025)),
                "permutation_control_95pct_high": float(perm.quantile(0.975)),
                "permutation_empirical_exceedance_ge_observed": float(((perm >= obs).sum() + 1) / (len(perm) + 1)),
            }
        )
    return pd.DataFrame(rows)


def module_gene_category(module: str, gene: str) -> str:
    if module == "atrial_fibrotic_substrate_score":
        if gene.startswith("COL") or gene in {"FN1", "LUM", "DCN"}:
            return "extracellular matrix"
        if gene in {"ACTA2", "TAGLN", "POSTN", "TGFBI", "CTGF", "CCN2", "SERPINE1", "LOXL2"}:
            return "fibroblast activation"
        return "matrix turnover"
    if module == "immune_adipose_border_score":
        if gene in {"CD3D", "CD3E", "CD8A", "CD69", "PDCD1", "GZMB", "IFNG"}:
            return "T-cell activation"
        if gene in {"CCL5", "CXCL13", "CXCL9", "CXCL10"}:
            return "chemokine signalling"
        return "myeloid/innate inflammation"
    if module == "atrial_electrical_remodeling_score":
        if gene in {"KCNN2", "KCNN3", "KCNJ2", "KCNJ5", "CACNA1C", "RYR2", "ATP2A2", "CAMK2D", "SCN5A", "HCN4"}:
            return "ion-channel/calcium handling"
        if gene in {"GJA1", "GJA5"}:
            return "gap-junction conduction"
        return "atrial stress/genetic remodelling"
    return MODULE_RATIONALE.get(module, ("", ""))[1]


def write_supplementary_tables(proto, refine, zexpr: pd.DataFrame, summary: pd.DataFrame) -> None:
    dataset = pd.read_csv(DOCS / "af_dataset_inventory.tsv", sep="\t")
    dataset.to_csv(SUPP / "Supplementary_Table_1_dataset_inventory.tsv", sep="\t", index=False)

    gse238242_inventory = pd.read_csv(RESULTS / "gse238242_module_gene_inventory.tsv", sep="\t")
    gse238242_present = {}
    for _, row in gse238242_inventory.iterrows():
        present = set(str(row["present_genes"]).split(";")) if pd.notna(row["present_genes"]) else set()
        gse238242_present[row["module"]] = present

    gse261363_refined = pd.read_csv(RESULTS / "gse261363_refined_module_gene_inventory.tsv", sep="\t")
    gse261363_refined_present = {}
    for _, row in gse261363_refined.iterrows():
        present = set(str(row["present_genes"]).split(";")) if pd.notna(row["present_genes"]) else set()
        gse261363_refined_present[row["module"]] = present

    all_modules = {}
    all_modules.update(proto.SIGNATURES)
    all_modules.update(refine.REFINED_MODULES)

    rows = []
    for module, genes in all_modules.items():
        module_source, rationale = MODULE_RATIONALE[module]
        for gene in genes:
            rows.append(
                {
                    "module": module,
                    "module_source": module_source,
                    "gene": gene,
                    "gene_category_or_role": module_gene_category(module, gene),
                    "module_rationale": rationale,
                    "present_in_GSE261363_GeoMx": gene in zexpr.index
                    if module in proto.SIGNATURES
                    else gene in gse261363_refined_present.get(module, set()),
                    "present_in_GSE238242_snRNA": gene in gse238242_present.get(module, set()),
                }
            )
    pd.DataFrame(rows).to_csv(SUPP / "Supplementary_Table_2_signature_gene_inventory.tsv", sep="\t", index=False)
    summary.to_csv(SUPP / "Supplementary_Table_3_control_analysis_summary.tsv", sep="\t", index=False)


def draw_control_figure(observed: dict[str, float], housekeeping: dict[str, float], random_df: pd.DataFrame, perm_df: pd.DataFrame, summary: pd.DataFrame) -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 7,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.7,
            "legend.frameon": False,
        }
    )

    fig = plt.figure(figsize=(7.2, 5.3), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], height_ratios=[0.95, 1.05])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    colors = {
        "observed": "#c74641",
        "housekeeping": "#3b8d83",
        "random": "#9aa8b6",
        "permutation": "#6b65b7",
        "text": "#20252b",
    }

    ax_a.axis("off")
    ax_a.set_xlim(0, 1)
    ax_a.set_ylim(0, 1)
    ax_a.text(0.00, 0.98, "a  Control strategy", transform=ax_a.transAxes, fontsize=8, fontweight="bold", va="top")
    boxes = [
        ("Observed model", "Three curated axes\nmean composite score", colors["observed"]),
        ("Random modules", "1,000 size-matched\nnon-signature gene sets", colors["random"]),
        ("Spatial permutation", "1,000 within-patient\nborder/distal shuffles", colors["permutation"]),
        ("Negative module", "Housekeeping genes\nsame scoring pipeline", colors["housekeeping"]),
    ]
    y = 0.82
    for title, body, color in boxes:
        rect = plt.Rectangle(
            (0.02, y - 0.13),
            0.92,
            0.13,
            transform=ax_a.transAxes,
            facecolor="#f6f8fb",
            edgecolor="#d7dee8",
            lw=0.8,
            clip_on=False,
        )
        ax_a.add_patch(rect)
        ax_a.plot([0.055], [y - 0.065], marker="o", color=color, ms=5, transform=ax_a.transAxes, clip_on=False)
        ax_a.text(0.10, y - 0.045, title, transform=ax_a.transAxes, fontsize=7.0, fontweight="bold", color=colors["text"], va="top")
        ax_a.text(0.48, y - 0.042, body, transform=ax_a.transAxes, fontsize=6.2, color="#596575", va="top")
        y -= 0.17
    ax_a.text(0.02, 0.03, "Metric: patient-level EAT border-minus-distal effect.", transform=ax_a.transAxes, fontsize=6.4, color="#596575")

    metric = "AF_EAT_border_delta"
    ax_b.hist(random_df[metric], bins=34, color="#d9dee7", edgecolor="white")
    ax_b.axvline(observed[metric], color=colors["observed"], lw=1.8, label="Observed")
    ax_b.axvline(housekeeping[metric], color=colors["housekeeping"], lw=1.4, ls="--", label="Housekeeping")
    ax_b.set_title("b  Size-matched random signatures", loc="left", fontsize=8, fontweight="bold")
    ax_b.set_xlabel("AF EAT border - distal score")
    ax_b.set_ylabel("Random gene sets")
    ax_b.legend(loc="upper right", fontsize=6.2)

    ax_c.hist(perm_df[metric], bins=34, color="#dddaf0", edgecolor="white")
    ax_c.axvline(observed[metric], color=colors["observed"], lw=1.8, label="Observed")
    ax_c.axvline(housekeeping[metric], color=colors["housekeeping"], lw=1.4, ls="--", label="Housekeeping")
    ax_c.set_title("c  Border/distal label permutations", loc="left", fontsize=8, fontweight="bold")
    ax_c.set_xlabel("AF EAT border - distal score")
    ax_c.set_ylabel("Permutations")
    ax_c.legend(loc="upper right", fontsize=6.2)

    metrics = ["AF_EAT_border_delta", "AF_over_SR_EAT_enhancement"]
    labels = ["AF border\ndelta", "AF-over-SR\nenhancement"]
    positions = np.arange(len(metrics))
    random_vals = [random_df[m].to_numpy(dtype=float) for m in metrics]
    perm_vals = [perm_df[m].to_numpy(dtype=float) for m in metrics]
    bp1 = ax_d.boxplot(random_vals, positions=positions - 0.16, widths=0.25, patch_artist=True, showfliers=False)
    bp2 = ax_d.boxplot(perm_vals, positions=positions + 0.16, widths=0.25, patch_artist=True, showfliers=False)
    for patch in bp1["boxes"]:
        patch.set(facecolor="#d9dee7", edgecolor="#8c98a8")
    for patch in bp2["boxes"]:
        patch.set(facecolor="#dddaf0", edgecolor="#6b65b7")
    for i, m in enumerate(metrics):
        ax_d.scatter(i - 0.16, observed[m], s=26, color=colors["observed"], zorder=5)
        ax_d.scatter(i + 0.16, observed[m], s=26, color=colors["observed"], zorder=5)
        ax_d.scatter(i, housekeeping[m], s=24, color=colors["housekeeping"], marker="D", zorder=5)
    ax_d.axhline(0, color="#9aa8b6", lw=0.8)
    ax_d.set_xticks(positions)
    ax_d.set_xticklabels(labels)
    ax_d.set_ylabel("Score delta")
    ax_d.set_title("d  Control distributions for key effects", loc="left", fontsize=8, fontweight="bold")
    ax_d.plot([], [], color="#8c98a8", lw=4, label="Random")
    ax_d.plot([], [], color="#6b65b7", lw=4, label="Permutation")
    ax_d.scatter([], [], s=24, color=colors["observed"], label="Observed")
    ax_d.scatter([], [], s=24, color=colors["housekeeping"], marker="D", label="Housekeeping")
    ax_d.legend(fontsize=6.0, loc="upper right")

    fig.suptitle("Randomized and negative controls support specificity of AF EAT-border enrichment", fontsize=9.2, fontweight="bold")
    out = FIGURES / "Supplementary_Figure_1_commsbio_control_analysis"
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out.with_suffix(".png"), dpi=450, bbox_inches="tight")
    fig.savefig(out.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
    plt.close(fig)


def write_report(observed: dict[str, float], housekeeping: dict[str, float], summary: pd.DataFrame) -> None:
    af = summary[summary["metric"] == "AF_EAT_border_delta"].iloc[0]
    enh = summary[summary["metric"] == "AF_over_SR_EAT_enhancement"].iloc[0]
    text = f"""# Communications Biology Control Upgrade

## Analysis Added

This upgrade adds three specificity controls to the public-data AF spatial model:

1. 1,000 size-matched random composite signatures drawn from detected non-signature genes.
2. A housekeeping-gene negative-control module scored with the same z-score pipeline.
3. 1,000 within-patient EAT border/distal label permutations.

## Key Results

- Observed AF EAT composite border-minus-distal delta: {observed['AF_EAT_border_delta']:+.3f}
- Housekeeping AF EAT border-minus-distal delta: {housekeeping['AF_EAT_border_delta']:+.3f}
- Random-control empirical exceedance for AF EAT border delta: {af['random_empirical_exceedance_ge_observed']:.3f}
- Border-label permutation empirical exceedance for AF EAT border delta: {af['permutation_empirical_exceedance_ge_observed']:.3f}
- Observed AF-over-SR EAT enhancement: {observed['AF_over_SR_EAT_enhancement']:+.3f}
- Random-control empirical exceedance for enhancement: {enh['random_empirical_exceedance_ge_observed']:.3f}
- Border-label permutation empirical exceedance for enhancement: {enh['permutation_empirical_exceedance_ge_observed']:.3f}

## Communications Biology Positioning

These controls provide supportive, non-confirmatory evidence that the AF EAT border-enrichment signal is not readily reproduced by arbitrary gene sets or random spatial relabelling. By contrast, the AF-over-SR enhancement estimate remains exploratory because it does not exceed the random-control background. Because the cohort remains small, all empirical exceedance values should be framed as robustness diagnostics rather than definitive inferential p values.

## New Files

- `results/gse261363_random_signature_control.tsv`
- `results/gse261363_spatial_label_permutation_control.tsv`
- `results/gse261363_negative_control_summary.tsv`
- `results/gse261363_control_analysis_summary.tsv`
- `figures/Supplementary_Figure_1_commsbio_control_analysis.*`
- `supplementary_tables/Supplementary_Table_1_dataset_inventory.tsv`
- `supplementary_tables/Supplementary_Table_2_signature_gene_inventory.tsv`
- `supplementary_tables/Supplementary_Table_3_control_analysis_summary.tsv`
"""
    (DOCS / "commsbio_control_upgrade_report.md").write_text(text, encoding="utf-8")


def main() -> None:
    ensure_dirs()
    proto = load_module(SCRIPT_PROTO, "af_proto")
    refine = load_module(SCRIPT_REFINE, "af_refine")

    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    expr = proto.load_expression(proto.XLSX)
    zexpr = proto.zscore_rows(expr)
    sample_keys = list(zexpr.columns)

    weights_af = metric_weights(metadata, sample_keys, "AF", "EAT")
    weights_sr = metric_weights(metadata, sample_keys, "SR", "EAT")

    composite = observed_composite(proto, zexpr)
    observed = compute_metric(composite, weights_af, weights_sr)

    housekeeping_present = [gene for gene in HOUSEKEEPING_GENES if gene in zexpr.index]
    housekeeping_score = module_score(zexpr, housekeeping_present)
    housekeeping = compute_metric(housekeeping_score, weights_af, weights_sr)

    random_df = run_random_gene_controls(proto, zexpr, weights_af, weights_sr)
    perm_df = run_label_permutations(metadata, sample_keys, composite)
    summary = empirical_summary(observed, random_df, perm_df, housekeeping)

    negative = pd.DataFrame(
        [
            {
                "control_type": "housekeeping_gene_module",
                "n_requested_genes": len(HOUSEKEEPING_GENES),
                "n_present_genes": len(housekeeping_present),
                "present_genes": ";".join(housekeeping_present),
                **housekeeping,
            }
        ]
    )

    random_df.to_csv(RESULTS / "gse261363_random_signature_control.tsv", sep="\t", index=False)
    perm_df.to_csv(RESULTS / "gse261363_spatial_label_permutation_control.tsv", sep="\t", index=False)
    negative.to_csv(RESULTS / "gse261363_negative_control_summary.tsv", sep="\t", index=False)
    summary.to_csv(RESULTS / "gse261363_control_analysis_summary.tsv", sep="\t", index=False)

    write_supplementary_tables(proto, refine, zexpr, summary)
    draw_control_figure(observed, housekeeping, random_df, perm_df, summary)
    write_report(observed, housekeeping, summary)

    for path in [
        RESULTS / "gse261363_control_analysis_summary.tsv",
        RESULTS / "gse261363_negative_control_summary.tsv",
        FIGURES / "Supplementary_Figure_1_commsbio_control_analysis.png",
        DOCS / "commsbio_control_upgrade_report.md",
        SUPP / "Supplementary_Table_2_signature_gene_inventory.tsv",
    ]:
        print(path)


if __name__ == "__main__":
    main()
