#!/usr/bin/env python3
"""Derive frozen AF substrate modules without using the discovery spatial data."""

from __future__ import annotations

import importlib.util
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_PACKAGES = ROOT / ".python_packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))
sys.path.insert(0, str(ROOT))

import pandas as pd

from scripts.spatial_atlas_core import select_frozen_modules


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


REFINE = load_module(ROOT / "scripts" / "refine_gse238242_cell_state_modules.py", "gse238242_refine")
PROCESSED = ROOT / "data" / "processed"
DOCS = ROOT / "docs"

AXIS_SPECS = OrderedDict(
    {
        "fibrotic_matrix_axis": {
            "candidate_modules": ["fibroblast_matrix_state", "myofibroblast_activation_state"],
            "target_cell_types": ["FB"],
            "maximum_genes": 12,
        },
        "immune_interface_axis": {
            "candidate_modules": ["macrophage_complement_state", "lymphoid_trm_activation_state"],
            "target_cell_types": ["Myeloid", "Lymphoid"],
            "maximum_genes": 14,
        },
        "electrical_myocyte_axis": {
            "candidate_modules": ["cardiomyocyte_electrical_stress_state"],
            "target_cell_types": ["CM"],
            "maximum_genes": 12,
        },
    }
)


def unique_genes(module_names: list[str]) -> list[str]:
    genes: list[str] = []
    for module_name in module_names:
        for gene in REFINE.REFINED_MODULES[module_name]:
            gene = gene.upper()
            if gene not in genes:
                genes.append(gene)
    return genes


def build_gene_statistics(cells: pd.DataFrame, inventory: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for axis, spec in AXIS_SPECS.items():
        targets = set(spec["target_cell_types"])
        for gene in unique_genes(spec["candidate_modules"]):
            sample_cell_type = (
                cells.groupby(["sample", "cell_type"], observed=True)[gene]
                .mean()
                .reset_index()
            )
            target_values = sample_cell_type.loc[sample_cell_type["cell_type"].isin(targets), gene]
            off_target_values = sample_cell_type.loc[~sample_cell_type["cell_type"].isin(targets), gene]
            gene_inventory = inventory.loc[inventory["gene"] == gene]
            rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "candidate_source_modules": ";".join(spec["candidate_modules"]),
                    "target_cell_types": ";".join(spec["target_cell_types"]),
                    "target_mean_log1p_cp10k": float(target_values.mean()),
                    "off_target_mean_log1p_cp10k": float(off_target_values.mean()),
                    "specificity": float(target_values.mean() - off_target_values.mean()),
                    "detected_samples": int((gene_inventory["raw_count_sum"] > 0).sum()),
                    "median_detected_cell_fraction": float(gene_inventory["detected_cell_fraction"].median()),
                }
            )
    return pd.DataFrame(rows)


def derive_modules(statistics: pd.DataFrame) -> dict[str, list[str]]:
    selected: dict[str, list[str]] = {}
    for axis, spec in AXIS_SPECS.items():
        axis_stats = statistics.loc[statistics["axis"] == axis]
        axis_selected = select_frozen_modules(
            axis_stats,
            minimum_detected_samples=4,
            minimum_specificity=0.15,
            maximum_genes_per_axis=int(spec["maximum_genes"]),
        )[axis]
        if len(axis_selected) < 6:
            fallback = (
                axis_stats.loc[axis_stats["detected_samples"] >= 4]
                .sort_values(["specificity", "gene"], ascending=[False, True])["gene"]
                .head(int(spec["maximum_genes"]))
                .tolist()
            )
            axis_selected = fallback
        selected[axis] = axis_selected
    return selected


def write_report(statistics: pd.DataFrame, selected: dict[str, list[str]]) -> None:
    lines = [
        "# Cross-atlas frozen module derivation",
        "",
        "The candidate pools were specified from canonical atrial cell-state modules before any cross-atlas spatial scoring. Gene retention used only GSE238242 single-nucleus data: presence in at least four of seven donors, positive target-compartment specificity, and ranking by the difference between target and off-target sample-cell-type mean log1p counts per 10,000. GSE261363, GSE218539 and E-MTAB-12975 were not used for gene selection or weighting.",
        "",
    ]
    for axis, genes in selected.items():
        axis_stats = statistics.set_index(["axis", "gene"]).loc[axis]
        lines.extend(
            [
                f"## {axis}",
                "",
                f"Frozen genes ({len(genes)}): " + ", ".join(genes),
                "",
                "| Gene | Specificity | Detected donors |",
                "|---|---:|---:|",
            ]
        )
        for gene in genes:
            row = axis_stats.loc[gene]
            lines.append(f"| {gene} | {row['specificity']:.3f} | {int(row['detected_samples'])}/7 |")
        lines.append("")
    (DOCS / "cross_atlas_frozen_module_derivation.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    REFINE.validate_input_files()
    metadata = REFINE.load_metadata()
    genes = sorted({gene for spec in AXIS_SPECS.values() for gene in unique_genes(spec["candidate_modules"])})

    cell_frames = []
    inventory_rows = []
    for sample in REFINE.SAMPLE_FILES:
        sample_cells, sample_inventory = REFINE.extract_sample_targets(
            REFINE.count_file_path(sample), sample, metadata, genes
        )
        cell_frames.append(sample_cells)
        inventory_rows.extend(sample_inventory)
    cells = pd.concat(cell_frames, ignore_index=True)
    inventory = pd.DataFrame(inventory_rows)

    statistics = build_gene_statistics(cells, inventory)
    selected = derive_modules(statistics)
    statistics["selected"] = statistics.apply(
        lambda row: row["gene"] in selected[row["axis"]], axis=1
    )
    module_rows = [
        {"axis": axis, "gene": gene, "weight": 1.0 / len(genes), "rank": rank}
        for axis, genes in selected.items()
        for rank, gene in enumerate(genes, start=1)
    ]

    statistics.to_csv(PROCESSED / "cross_atlas_frozen_module_gene_statistics.tsv", sep="\t", index=False)
    pd.DataFrame(module_rows).to_csv(
        PROCESSED / "cross_atlas_frozen_modules.tsv", sep="\t", index=False
    )
    write_report(statistics, selected)
    for axis, genes in selected.items():
        print(f"{axis}\t{len(genes)}\t{','.join(genes)}")


if __name__ == "__main__":
    main()
