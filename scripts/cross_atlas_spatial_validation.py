#!/usr/bin/env python3
"""Validate frozen atrial substrate modules in independent spatial atlases."""

from __future__ import annotations

import sys
import re
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_PACKAGES = ROOT / ".python_packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))
sys.path.insert(0, str(ROOT))

import h5py
import numpy as np
import pandas as pd

from scripts.spatial_atlas_core import score_equal_weight_modules


HCA_H5AD = ROOT / "data" / "raw" / "e_mtab_12975" / "E-MTAB-12975_LA_processed.h5ad"
GSE218539_DIR = ROOT / "data" / "raw" / "gse218539" / "visium"
MODULE_FILE = ROOT / "data" / "processed" / "cross_atlas_frozen_modules.tsv"
PROCESSED = ROOT / "data" / "processed"
DOCS = ROOT / "docs"

ANCHOR_MODULES = OrderedDict(
    {
        "fibroblast_anchor": ["PDGFRA", "COL14A1", "COL15A1", "C7", "FBLN1"],
        "immune_anchor": ["PTPRC", "HLA-DRA", "LST1", "AIF1", "CD68"],
        "cardiomyocyte_anchor": ["TNNT2", "MYH6", "ACTC1", "PLN", "TTN"],
        "adipocyte_anchor": ["ADIPOQ", "PLIN1", "FABP4", "LPL", "CFD"],
    }
)

REFERENCE_COLUMNS = OrderedDict(
    {
        "fibroblast_reference": ["FB1", "FB2", "FB3", "FB4_activated", "FB5", "FB6"],
        "immune_reference": [
            "B",
            "B_plasma",
            "CD14+Mo",
            "CD16+Mo",
            "CD4+T_Tfh",
            "CD4+T_Th1",
            "CD4+T_Th2",
            "CD4+T_act",
            "CD4+T_naive",
            "CD4+T_reg",
            "CD8+T_cytox",
            "CD8+T_em",
            "CD8+T_te",
            "CD8+T_trans",
            "DC",
            "LYVE1+IGF1+MP",
            "LYVE1+MP_cycling",
            "LYVE1+TIMD4+MP",
            "MoMP",
        ],
        "cardiomyocyte_reference": ["aCM1", "aCM2", "aCM3", "aCM4", "aCM5"],
        "adipocyte_reference": ["Adip1", "Adip2", "Adip3", "Adip4"],
    }
)

EXPECTED_REFERENCE = {
    "fibrotic_matrix_axis": "fibroblast_reference",
    "immune_interface_axis": "immune_reference",
    "electrical_myocyte_axis": "cardiomyocyte_reference",
}

EXPECTED_ANCHOR = {
    "fibrotic_matrix_axis": "fibroblast_anchor",
    "immune_interface_axis": "immune_anchor",
    "electrical_myocyte_axis": "cardiomyocyte_anchor",
}


def decode_strings(values: np.ndarray) -> np.ndarray:
    return np.array(
        [value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value) for value in values]
    )


def read_h5ad_array(node) -> np.ndarray:
    if isinstance(node, h5py.Dataset):
        values = node[:]
        return decode_strings(values) if values.dtype.kind in {"S", "O", "U"} else values
    if node.attrs.get("encoding-type") == "categorical":
        categories = decode_strings(node["categories"][:])
        codes = node["codes"][:]
        output = np.full(codes.shape, "", dtype=object)
        valid = codes >= 0
        output[valid] = categories[codes[valid]]
        return output
    raise TypeError(f"Unsupported H5AD node: {node.name}")


def load_frozen_modules() -> OrderedDict[str, list[str]]:
    table = pd.read_csv(MODULE_FILE, sep="\t").sort_values(["axis", "rank"])
    modules: OrderedDict[str, list[str]] = OrderedDict()
    for axis in table["axis"].drop_duplicates():
        modules[axis] = table.loc[table["axis"] == axis, "gene"].astype(str).str.upper().tolist()
    return modules


def selected_raw_expression(handle: h5py.File, genes: list[str]) -> tuple[pd.DataFrame, list[str]]:
    feature_names = decode_strings(read_h5ad_array(handle["raw/var/feature_name"]))
    feature_lookup = {gene.upper(): index for index, gene in enumerate(feature_names)}
    present = [gene for gene in genes if gene in feature_lookup]
    index_to_column = {feature_lookup[gene]: column for column, gene in enumerate(present)}
    matrix = handle["raw/X"]
    n_rows = int(matrix.attrs["shape"][0])
    dense = np.zeros((n_rows, len(present)), dtype=np.float32)
    indptr = matrix["indptr"][:]
    indices = matrix["indices"][:]
    data = matrix["data"][:]
    for row in range(n_rows):
        for position in range(indptr[row], indptr[row + 1]):
            column = index_to_column.get(int(indices[position]))
            if column is not None:
                dense[row, column] = data[position]
    total_counts = handle["obs/total_counts"][:].astype(float)
    log_normalized = np.log1p((dense / np.where(total_counts > 0, total_counts, np.nan)[:, None]) * 10000.0)
    log_normalized = np.nan_to_num(log_normalized, nan=0.0, posinf=0.0, neginf=0.0)
    return pd.DataFrame(log_normalized, columns=present), present


def read_10x_visium(section_dir: Path, genes: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read selected genes and tissue coordinates from a Space Ranger H5 matrix."""
    h5_path = section_dir / "raw_feature_bc_matrix.h5"
    positions_path = section_dir / "spatial" / "tissue_positions_list.csv"
    with h5py.File(h5_path, "r") as handle:
        matrix = handle["matrix"]
        barcodes = decode_strings(matrix["barcodes"][:])
        features = matrix["features"]
        gene_names = decode_strings(features["name"][:])
        lookup = {gene.upper(): index for index, gene in enumerate(gene_names)}
        present = [gene for gene in genes if gene in lookup]
        selected_lookup = {lookup[gene]: column for column, gene in enumerate(present)}
        indptr = matrix["indptr"][:]
        indices = matrix["indices"][:]
        data = matrix["data"][:]
        dense = np.zeros((len(barcodes), len(present)), dtype=np.float32)
        total_counts = np.zeros(len(barcodes), dtype=np.float64)
        for column in range(len(barcodes)):
            start, end = int(indptr[column]), int(indptr[column + 1])
            total_counts[column] = float(np.sum(data[start:end]))
            for position in range(start, end):
                selected_column = selected_lookup.get(int(indices[position]))
                if selected_column is not None:
                    dense[column, selected_column] = data[position]

    positions = pd.read_csv(positions_path, header=None)
    positions.columns = ["spot_id", "in_tissue", "array_row", "array_col", "y", "x"]
    positions = positions[positions["in_tissue"] == 1].copy()
    barcode_index = {barcode: index for index, barcode in enumerate(barcodes)}
    positions["matrix_index"] = positions["spot_id"].map(barcode_index)
    positions = positions.dropna(subset=["matrix_index"]).copy()
    positions["matrix_index"] = positions["matrix_index"].astype(int)
    selected_rows = positions["matrix_index"].to_numpy()
    denominator = np.where(total_counts[selected_rows] > 0, total_counts[selected_rows], np.nan)
    normalized = np.log1p(dense[selected_rows] / denominator[:, None] * 10000.0)
    normalized = np.nan_to_num(normalized, nan=0.0, posinf=0.0, neginf=0.0)
    expression = pd.DataFrame(normalized, columns=present, index=positions.index)
    return expression, positions.drop(columns=["matrix_index"])


def load_gse218539(modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    requested = sorted(
        {gene for genes in modules.values() for gene in genes}
        | {gene for genes in ANCHOR_MODULES.values() for gene in genes}
    )
    spot_tables = []
    coverage_tables = []
    for section_dir in sorted(path for path in GSE218539_DIR.iterdir() if path.is_dir()):
        h5_path = section_dir / "raw_feature_bc_matrix.h5"
        positions_path = section_dir / "spatial" / "tissue_positions_list.csv"
        if not h5_path.exists() or not positions_path.exists():
            continue
        try:
            expression, positions = read_10x_visium(section_dir, requested)
        except (OSError, RuntimeError, ValueError, KeyError):
            continue
        section = section_dir.name
        donor_match = re.match(r"(DN-\d+|DL-\d+|DL\d+)", section)
        donor = donor_match.group(1) if donor_match else section
        anatomy = "LAA" if section.endswith("-LA") else "PV"
        section_labels = pd.Series(section, index=expression.index)
        module_scores, module_coverage = score_equal_weight_modules(expression, section_labels, modules)
        anchor_scores, anchor_coverage = score_equal_weight_modules(expression, section_labels, ANCHOR_MODULES)
        metadata = positions.assign(section=section, donor=donor, anatomy=anatomy)
        spot_tables.append(pd.concat([metadata, module_scores, anchor_scores], axis=1))
        coverage = pd.concat(
            [module_coverage.assign(score_type="frozen_module"), anchor_coverage.assign(score_type="anchor")],
            ignore_index=True,
        )
        coverage["atlas"] = "GSE218539"
        coverage["section"] = section
        coverage_tables.append(coverage)
    if not spot_tables:
        return pd.DataFrame(), pd.DataFrame()
    return pd.concat(spot_tables, ignore_index=True), pd.concat(coverage_tables, ignore_index=True)


def summarize_gse218539(spot_table: pd.DataFrame, modules: OrderedDict[str, list[str]]) -> dict[str, pd.DataFrame]:
    correlation_rows = []
    moran_rows = []
    for section, section_table in spot_table.groupby("section", observed=True):
        for module in modules:
            for anchor in ANCHOR_MODULES:
                correlation_rows.append(
                    {
                        "atlas": "GSE218539",
                        "section": section,
                        "donor": section_table["donor"].iloc[0],
                        "anatomy": section_table["anatomy"].iloc[0],
                        "module": module,
                        "anchor": anchor,
                        "spearman_r": spearman(section_table[module], section_table[anchor]),
                        "expected_match": anchor == EXPECTED_ANCHOR[module],
                    }
                )
            moran_rows.append(
                {
                    "atlas": "GSE218539",
                    "section": section,
                    "donor": section_table["donor"].iloc[0],
                    "anatomy": section_table["anatomy"].iloc[0],
                    "module": module,
                    "n_spots": len(section_table),
                    "morans_i": morans_i(section_table[module].to_numpy(), section_table[["x", "y"]].to_numpy()),
                }
            )
    correlations = pd.DataFrame(correlation_rows)
    specificity_rows = []
    for (section, module), sub in correlations.groupby(["section", "module"], observed=True):
        target = sub.loc[sub["expected_match"], "spearman_r"].iloc[0]
        off_target = sub.loc[~sub["expected_match"], "spearman_r"].max()
        specificity_rows.append(
            {
                "atlas": "GSE218539",
                "section": section,
                "donor": sub["donor"].iloc[0],
                "anatomy": sub["anatomy"].iloc[0],
                "module": module,
                "target_spearman_r": target,
                "maximum_off_target_r": off_target,
                "target_minus_max_off_target": target - off_target,
            }
        )
    return {
        "correlations": correlations,
        "specificity": pd.DataFrame(specificity_rows),
        "morans": pd.DataFrame(moran_rows),
    }


def spearman(x: pd.Series, y: pd.Series) -> float:
    frame = pd.DataFrame({"x": x, "y": y}).replace([np.inf, -np.inf], np.nan).dropna()
    if len(frame) < 3 or frame["x"].nunique() < 2 or frame["y"].nunique() < 2:
        return float("nan")
    return float(frame["x"].rank(method="average").corr(frame["y"].rank(method="average")))


def morans_i(values: np.ndarray, coordinates: np.ndarray, k: int = 6) -> float:
    values = np.asarray(values, dtype=float)
    coordinates = np.asarray(coordinates, dtype=float)
    valid = np.isfinite(values) & np.isfinite(coordinates).all(axis=1)
    values = values[valid]
    coordinates = coordinates[valid]
    n = len(values)
    if n <= k or np.nanstd(values) == 0:
        return float("nan")
    centered = values - values.mean()
    numerator = 0.0
    for index in range(n):
        distances = np.sum((coordinates - coordinates[index]) ** 2, axis=1)
        neighbors = np.argpartition(distances, k + 1)[: k + 1]
        neighbors = neighbors[neighbors != index][:k]
        numerator += float(np.sum(centered[index] * centered[neighbors]))
    denominator = float(np.sum(centered**2))
    return float((n / (n * k)) * (numerator / denominator))


def load_hca_left_atrium(modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    requested = sorted(
        {gene for genes in modules.values() for gene in genes}
        | {gene for genes in ANCHOR_MODULES.values() for gene in genes}
    )
    with h5py.File(HCA_H5AD, "r") as handle:
        expression, present = selected_raw_expression(handle, requested)
        metadata = pd.DataFrame(
            {
                "section": read_h5ad_array(handle["obs/sangerID"]),
                "donor": read_h5ad_array(handle["obs/donor_id"]),
                "annotation": read_h5ad_array(handle["obs/annotation_final"]),
                "spot_id": read_h5ad_array(handle["obs/spot_id"]),
                "x": handle["obsm/spatial"][:, 0],
                "y": handle["obsm/spatial"][:, 1],
            }
        )
        for reference, columns in REFERENCE_COLUMNS.items():
            available = [column for column in columns if column in handle["obs"]]
            metadata[reference] = np.sum([handle[f"obs/{column}"][:] for column in available], axis=0)

    expression.index = metadata.index
    module_scores, module_coverage = score_equal_weight_modules(expression, metadata["section"], modules)
    anchor_scores, anchor_coverage = score_equal_weight_modules(expression, metadata["section"], ANCHOR_MODULES)
    spot_table = pd.concat([metadata, module_scores, anchor_scores], axis=1)
    coverage = pd.concat(
        [module_coverage.assign(score_type="frozen_module"), anchor_coverage.assign(score_type="anchor")],
        ignore_index=True,
    )
    coverage["atlas"] = "E-MTAB-12975_LA"
    return spot_table, coverage


def summarize_hca(spot_table: pd.DataFrame, modules: OrderedDict[str, list[str]]) -> dict[str, pd.DataFrame]:
    correlation_rows = []
    moran_rows = []
    for section, section_table in spot_table.groupby("section", observed=True):
        donor = section_table["donor"].iloc[0]
        for module in modules:
            for reference in REFERENCE_COLUMNS:
                correlation_rows.append(
                    {
                        "atlas": "E-MTAB-12975_LA",
                        "section": section,
                        "donor": donor,
                        "module": module,
                        "reference": reference,
                        "spearman_r": spearman(section_table[module], section_table[reference]),
                        "expected_match": reference == EXPECTED_REFERENCE[module],
                    }
                )
            moran_rows.append(
                {
                    "atlas": "E-MTAB-12975_LA",
                    "section": section,
                    "donor": donor,
                    "module": module,
                    "n_spots": len(section_table),
                    "morans_i": morans_i(
                        section_table[module].to_numpy(), section_table[["x", "y"]].to_numpy()
                    ),
                }
            )

    correlations = pd.DataFrame(correlation_rows)
    specificity_rows = []
    for (section, module), sub in correlations.groupby(["section", "module"], observed=True):
        expected = sub.loc[sub["expected_match"], "spearman_r"].iloc[0]
        off_target = sub.loc[~sub["expected_match"], "spearman_r"].max()
        specificity_rows.append(
            {
                "atlas": "E-MTAB-12975_LA",
                "section": section,
                "donor": sub["donor"].iloc[0],
                "module": module,
                "target_spearman_r": expected,
                "maximum_off_target_r": off_target,
                "target_minus_max_off_target": expected - off_target,
            }
        )
    specificity = pd.DataFrame(specificity_rows)

    module_columns = list(modules)
    compartment = (
        spot_table.groupby(["section", "donor", "annotation"], observed=True)[module_columns]
        .agg(["mean", "count"])
        .reset_index()
    )
    compartment.columns = [
        "_".join(part for part in column if part).rstrip("_") if isinstance(column, tuple) else column
        for column in compartment.columns
    ]
    return {
        "correlations": correlations,
        "specificity": specificity,
        "morans": pd.DataFrame(moran_rows),
        "compartments": compartment,
    }


def write_report(tables: dict[str, pd.DataFrame], coverage: pd.DataFrame, spot_table: pd.DataFrame) -> None:
    specificity = tables["specificity"]
    morans = tables["morans"]
    lines = [
        "# Independent spatial atlas validation",
        "",
        "Frozen modules were defined from GSE238242 before interrogation of either independent Visium atlas or GSE261363. E-MTAB-12975 contributed four left-atrial sections from three normal donors with source-study compartment annotations and cell2location abundance estimates.",
        "",
        f"Analysed spots: {len(spot_table):,} across {spot_table['section'].nunique()} sections and {spot_table['donor'].nunique()} donors.",
        "",
        "## Target-compartment concordance",
        "",
        "| Module | Median target r | Positive sections | Median target-minus-off-target |",
        "|---|---:|---:|---:|",
    ]
    correlations = tables["correlations"]
    for module in specificity["module"].drop_duplicates():
        target = correlations.loc[(correlations["module"] == module) & correlations["expected_match"], "spearman_r"]
        sub = specificity.loc[specificity["module"] == module]
        lines.append(
            f"| {module} | {target.median():.3f} | {int((target > 0).sum())}/{len(target)} | {sub['target_minus_max_off_target'].median():.3f} |"
        )
    lines.extend(
        [
            "",
            "## Spatial autocorrelation",
            "",
            "| Module | Median Moran's I | Positive sections |",
            "|---|---:|---:|",
        ]
    )
    for module, sub in morans.groupby("module", observed=True):
        lines.append(
            f"| {module} | {sub['morans_i'].median():.3f} | {int((sub['morans_i'] > 0).sum())}/{len(sub)} |"
        )
    lines.extend(
        [
            "",
            "The normal-donor atlas tests anatomical and cross-platform portability, not AF-versus-sinus-rhythm disease association.",
            "",
            "## Gene coverage",
            "",
            "| Score | Present/requested | Missing genes |",
            "|---|---:|---|",
        ]
    )
    for _, row in coverage.iterrows():
        lines.append(
            f"| {row['module']} | {int(row['n_present'])}/{int(row['n_requested'])} | {row['missing_genes'] or 'None'} |"
        )
    (DOCS / "cross_atlas_spatial_validation_report.md").write_text("\n".join(lines), encoding="utf-8")


def write_gse218539_report(tables: dict[str, pd.DataFrame], coverage: pd.DataFrame, spot_table: pd.DataFrame) -> None:
    specificity = tables["specificity"]
    morans = tables["morans"]
    lines = [
        "# GSE218539 cross-platform spatial validation",
        "",
        "GSE218539 is an independent Visium atlas of non-diseased human left atrial appendage and pulmonary-vein sleeve tissue. It tests whether frozen axes retain anatomical coherence across laboratories and tissue regions; it does not provide an AF-versus-SR comparison.",
        "",
        f"Analysed spots: {len(spot_table):,} across {spot_table['section'].nunique()} sections ({(spot_table['anatomy'] == 'LAA').groupby(spot_table['section']).first().sum()} LAA and {(spot_table['anatomy'] == 'PV').groupby(spot_table['section']).first().sum()} PV).",
        "",
        "| Module | Median target-anchor r | Positive sections | Median specificity | Median Moran's I |",
        "|---|---:|---:|---:|---:|",
    ]
    for module, sub in specificity.groupby("module", observed=True):
        spatial = morans[morans["module"] == module]
        lines.append(
            f"| {module} | {sub['target_spearman_r'].median():.3f} | {int((sub['target_spearman_r'] > 0).sum())}/{len(sub)} | {sub['target_minus_max_off_target'].median():.3f} | {spatial['morans_i'].median():.3f} |"
        )
    lines.extend(["", "## Per-section gene coverage", ""])
    for (score_type, module), sub in coverage.groupby(["score_type", "module"], observed=True):
        lines.append(
            f"- {score_type}, {module}: median {sub['n_present'].median():.0f}/{sub['n_requested'].median():.0f} genes present."
        )
    (DOCS / "cross_atlas_gse218539_validation_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    modules = load_frozen_modules()
    spot_table, coverage = load_hca_left_atrium(modules)
    tables = summarize_hca(spot_table, modules)

    spot_table.to_csv(PROCESSED / "cross_atlas_hca_left_atrium_spot_scores.tsv.gz", sep="\t", index=False)
    coverage.to_csv(PROCESSED / "cross_atlas_gene_coverage.tsv", sep="\t", index=False)
    tables["correlations"].to_csv(PROCESSED / "cross_atlas_hca_reference_correlations.tsv", sep="\t", index=False)
    tables["specificity"].to_csv(PROCESSED / "cross_atlas_hca_reference_specificity.tsv", sep="\t", index=False)
    tables["morans"].to_csv(PROCESSED / "cross_atlas_hca_morans_i.tsv", sep="\t", index=False)
    tables["compartments"].to_csv(PROCESSED / "cross_atlas_hca_compartment_summary.tsv", sep="\t", index=False)
    write_report(tables, coverage, spot_table)

    gse_spots, gse_coverage = load_gse218539(modules)
    if not gse_spots.empty:
        gse_tables = summarize_gse218539(gse_spots, modules)
        gse_spots.to_csv(PROCESSED / "cross_atlas_gse218539_spot_scores.tsv.gz", sep="\t", index=False)
        gse_coverage.to_csv(PROCESSED / "cross_atlas_gse218539_gene_coverage.tsv", sep="\t", index=False)
        gse_tables["correlations"].to_csv(
            PROCESSED / "cross_atlas_gse218539_anchor_correlations.tsv", sep="\t", index=False
        )
        gse_tables["specificity"].to_csv(
            PROCESSED / "cross_atlas_gse218539_anchor_specificity.tsv", sep="\t", index=False
        )
        gse_tables["morans"].to_csv(PROCESSED / "cross_atlas_gse218539_morans_i.tsv", sep="\t", index=False)
        write_gse218539_report(gse_tables, gse_coverage, gse_spots)
        print(
            f"GSE218539 spots={len(gse_spots)} sections={gse_spots['section'].nunique()}"
        )
        for module, sub in gse_tables["specificity"].groupby("module", observed=True):
            print(
                f"GSE218539 {module}\tmedian_target_r={sub['target_spearman_r'].median():.3f}"
                f"\tmedian_specificity={sub['target_minus_max_off_target'].median():.3f}"
            )

    print(f"spots={len(spot_table)} sections={spot_table['section'].nunique()} donors={spot_table['donor'].nunique()}")
    for module, sub in tables["specificity"].groupby("module", observed=True):
        print(
            f"{module}\tmedian_target_r={sub['target_spearman_r'].median():.3f}"
            f"\tmedian_specificity={sub['target_minus_max_off_target'].median():.3f}"
        )


if __name__ == "__main__":
    main()
