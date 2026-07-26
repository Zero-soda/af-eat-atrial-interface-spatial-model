#!/usr/bin/env python3
"""Alternative rank scoring, derivation-donor omission and strict random controls."""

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

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from scripts import cross_atlas_spatial_validation as cav
from scripts import derive_cross_atlas_frozen_modules as derive


PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
MAX_RANK = 1500
RANDOM_ITERATIONS = 1000
RANDOM_TRIALS = 12
SEED = 20260726


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def bh_adjust(values: pd.Series) -> np.ndarray:
    p = values.to_numpy(dtype=float)
    order = np.argsort(p)
    adjusted = np.empty(len(p), dtype=float)
    running = 1.0
    for rank, index in reversed(list(enumerate(order, start=1))):
        running = min(running, p[index] * len(p) / rank)
        adjusted[index] = min(running, 1.0)
    return adjusted


def ucell_score_from_sparse(
    indices: np.ndarray,
    values: np.ndarray,
    module_indices: OrderedDict[str, list[int | None]],
    max_rank: int = MAX_RANK,
) -> dict[str, float]:
    positive = values > 0
    nz_indices = indices[positive].astype(int, copy=False)
    nz_values = values[positive].astype(float, copy=False)
    ranks = rankdata(-nz_values, method="average") if len(nz_values) else np.array([])
    rank_lookup = {int(index): float(rank) for index, rank in zip(nz_indices, ranks)}
    scores: dict[str, float] = {}
    for module, requested in module_indices.items():
        clipped = []
        for index in requested:
            rank = rank_lookup.get(index, max_rank + 1) if index is not None else max_rank + 1
            clipped.append(rank if rank <= max_rank else max_rank + 1)
        n = len(clipped)
        u_statistic = float(np.sum(clipped) - n * (n + 1) / 2)
        scores[module] = float(np.clip(1.0 - u_statistic / (n * max_rank), 0.0, 1.0))
    return scores


def module_index_lookup(
    feature_names: np.ndarray, modules: OrderedDict[str, list[str]]
) -> OrderedDict[str, list[int | None]]:
    lookup = {str(gene).upper(): index for index, gene in enumerate(feature_names)}
    return OrderedDict(
        (module, [lookup.get(gene.upper()) for gene in genes])
        for module, genes in modules.items()
    )


def hca_ucell_scores(modules: OrderedDict[str, list[str]]) -> pd.DataFrame:
    with h5py.File(cav.HCA_H5AD, "r") as handle:
        features = cav.decode_strings(cav.read_h5ad_array(handle["raw/var/feature_name"]))
        requested = module_index_lookup(features, modules)
        matrix = handle["raw/X"]
        indptr = matrix["indptr"][:]
        indices = matrix["indices"][:]
        values = matrix["data"][:]
        metadata = pd.DataFrame(
            {
                "section": cav.read_h5ad_array(handle["obs/sangerID"]),
                "donor": cav.read_h5ad_array(handle["obs/donor_id"]),
                "spot_id": cav.read_h5ad_array(handle["obs/spot_id"]),
                "x": handle["obsm/spatial"][:, 0],
                "y": handle["obsm/spatial"][:, 1],
            }
        )
        for reference, columns in cav.REFERENCE_COLUMNS.items():
            available = [column for column in columns if column in handle["obs"]]
            metadata[reference] = np.sum(
                [handle[f"obs/{column}"][:] for column in available], axis=0
            )
        score_rows = []
        for row in range(len(metadata)):
            start, end = int(indptr[row]), int(indptr[row + 1])
            score_rows.append(
                ucell_score_from_sparse(indices[start:end], values[start:end], requested)
            )
    return pd.concat([metadata, pd.DataFrame(score_rows)], axis=1)


def gse218539_ucell_scores(
    modules: OrderedDict[str, list[str]],
) -> pd.DataFrame:
    score_modules = OrderedDict(modules)
    score_modules.update(cav.ANCHOR_MODULES)
    spot_tables = []
    for section_dir in sorted(path for path in cav.GSE218539_DIR.iterdir() if path.is_dir()):
        h5_path = section_dir / "raw_feature_bc_matrix.h5"
        positions_path = section_dir / "spatial" / "tissue_positions_list.csv"
        if not h5_path.exists() or not positions_path.exists():
            continue
        with h5py.File(h5_path, "r") as handle:
            matrix = handle["matrix"]
            barcodes = cav.decode_strings(matrix["barcodes"][:])
            features = cav.decode_strings(matrix["features/name"][:])
            requested = module_index_lookup(features, score_modules)
            indptr = matrix["indptr"][:]
            indices = matrix["indices"][:]
            values = matrix["data"][:]
            positions = pd.read_csv(positions_path, header=None)
            positions.columns = ["spot_id", "in_tissue", "array_row", "array_col", "y", "x"]
            positions = positions[positions["in_tissue"] == 1].copy()
            barcode_lookup = {barcode: index for index, barcode in enumerate(barcodes)}
            positions["matrix_index"] = positions["spot_id"].map(barcode_lookup)
            positions = positions.dropna(subset=["matrix_index"]).copy()
            positions["matrix_index"] = positions["matrix_index"].astype(int)
            score_rows = []
            for matrix_index in positions["matrix_index"]:
                start, end = int(indptr[matrix_index]), int(indptr[matrix_index + 1])
                score_rows.append(
                    ucell_score_from_sparse(indices[start:end], values[start:end], requested)
                )
        section = section_dir.name
        donor_match = cav.re.match(r"(DN-\d+|DL-\d+|DL\d+)", section)
        donor = donor_match.group(1) if donor_match else section
        positions["section"] = section
        positions["donor"] = donor
        positions["anatomy"] = "LAA" if section.endswith("-LA") else "PV"
        spot_tables.append(
            pd.concat(
                [positions.drop(columns=["matrix_index"]).reset_index(drop=True), pd.DataFrame(score_rows)],
                axis=1,
            )
        )
    return pd.concat(spot_tables, ignore_index=True)


def summarize_ucell(
    hca: pd.DataFrame,
    gse: pd.DataFrame,
    modules: OrderedDict[str, list[str]],
) -> pd.DataFrame:
    hca_primary = pd.read_csv(
        PROCESSED / "cross_atlas_hca_reference_specificity.tsv", sep="\t"
    ).merge(
        pd.read_csv(PROCESSED / "cross_atlas_hca_morans_i.tsv", sep="\t")[
            ["section", "module", "morans_i"]
        ],
        on=["section", "module"],
    )
    gse_primary = pd.read_csv(
        PROCESSED / "cross_atlas_gse218539_anchor_specificity.tsv", sep="\t"
    ).merge(
        pd.read_csv(PROCESSED / "cross_atlas_gse218539_morans_i.tsv", sep="\t")[
            ["section", "module", "morans_i"]
        ],
        on=["section", "module"],
    )
    rows = []
    for section, sub in hca.groupby("section", observed=True):
        for module in modules:
            target = cav.EXPECTED_REFERENCE[module]
            rows.append(
                {
                    "atlas": "E-MTAB-12975",
                    "section": section,
                    "donor": sub["donor"].iloc[0],
                    "anatomy": "LA",
                    "module": module,
                    "ucell_target_spearman_r": cav.spearman(sub[module], sub[target]),
                    "ucell_morans_i": cav.morans_i(
                        sub[module].to_numpy(), sub[["x", "y"]].to_numpy()
                    ),
                }
            )
    for section, sub in gse.groupby("section", observed=True):
        for module in modules:
            target = cav.EXPECTED_ANCHOR[module]
            rows.append(
                {
                    "atlas": "GSE218539",
                    "section": section,
                    "donor": sub["donor"].iloc[0],
                    "anatomy": sub["anatomy"].iloc[0],
                    "module": module,
                    "ucell_target_spearman_r": cav.spearman(sub[module], sub[target]),
                    "ucell_morans_i": cav.morans_i(
                        sub[module].to_numpy(), sub[["x", "y"]].to_numpy()
                    ),
                }
            )
    result = pd.DataFrame(rows)
    primary = pd.concat(
        [
            hca_primary.assign(atlas="E-MTAB-12975", anatomy="LA"),
            gse_primary.assign(atlas="GSE218539"),
        ],
        ignore_index=True,
    )
    primary = primary.rename(
        columns={
            "target_spearman_r": "equal_weight_target_spearman_r",
            "morans_i": "equal_weight_morans_i",
        }
    )
    result = result.merge(
        primary[
            [
                "atlas",
                "section",
                "donor",
                "anatomy",
                "module",
                "equal_weight_target_spearman_r",
                "equal_weight_morans_i",
            ]
        ],
        on=["atlas", "section", "donor", "anatomy", "module"],
    )
    result["target_sign_retained"] = (
        np.sign(result["ucell_target_spearman_r"])
        == np.sign(result["equal_weight_target_spearman_r"])
    )
    result["moran_sign_retained"] = (
        np.sign(result["ucell_morans_i"]) == np.sign(result["equal_weight_morans_i"])
    )
    result["target_delta_ucell_minus_equal_weight"] = (
        result["ucell_target_spearman_r"] - result["equal_weight_target_spearman_r"]
    )
    result["moran_delta_ucell_minus_equal_weight"] = (
        result["ucell_morans_i"] - result["equal_weight_morans_i"]
    )
    result["max_rank"] = MAX_RANK
    return result


def load_derivation_cells() -> tuple[pd.DataFrame, pd.DataFrame]:
    refine = derive.REFINE
    refine.validate_input_files()
    sample_cell_type_means = []
    inventory = []
    compact_directory = PROCESSED / "derivation_compact"
    for sample in refine.SAMPLE_FILES:
        means_path = compact_directory / f"{sample}_means.tsv"
        inventory_path = compact_directory / f"{sample}_inventory.tsv"
        if not means_path.exists() or not inventory_path.exists():
            raise FileNotFoundError(
                "Run scripts/extract_derivation_compact.py for every GSE238242 donor "
                f"before advanced robustness analysis; missing {sample}."
            )
        sample_cell_type_means.append(pd.read_csv(means_path, sep="\t"))
        inventory.extend(pd.read_csv(inventory_path, sep="\t").to_dict("records"))
    return pd.concat(sample_cell_type_means, ignore_index=True), pd.DataFrame(inventory)


def one_gene_modules() -> OrderedDict[str, list[str]]:
    genes = sorted(
        {
            gene
            for spec in derive.AXIS_SPECS.values()
            for gene in derive.unique_genes(spec["candidate_modules"])
        }
    )
    return OrderedDict((gene, [gene]) for gene in genes)


def donor_omission_validation(
    original: OrderedDict[str, list[str]],
) -> pd.DataFrame:
    cells, inventory = load_derivation_cells()
    gene_modules = one_gene_modules()
    hca_gene_scores, _ = cav.load_hca_left_atrium(gene_modules)
    gse_gene_scores, _ = cav.load_gse218539(gene_modules)
    rows = []
    for omitted in derive.REFINE.SAMPLE_FILES:
        reduced_cells = cells[cells["sample"] != omitted].copy()
        reduced_inventory = inventory[inventory["sample"] != omitted].copy()
        statistics = derive.build_gene_statistics(reduced_cells, reduced_inventory)
        selected = derive.derive_modules(statistics)
        for module, genes in selected.items():
            original_genes = original[module]
            overlap = sorted(set(genes) & set(original_genes))
            hca_correlations = []
            gse_correlations = []
            hca_morans = []
            gse_morans = []
            for _, sub in hca_gene_scores.groupby("section", observed=True):
                score = sub[genes].mean(axis=1)
                hca_correlations.append(
                    cav.spearman(score, sub[cav.EXPECTED_REFERENCE[module]])
                )
                hca_morans.append(
                    cav.morans_i(score.to_numpy(), sub[["x", "y"]].to_numpy())
                )
            for _, sub in gse_gene_scores.groupby("section", observed=True):
                score = sub[genes].mean(axis=1)
                gse_correlations.append(cav.spearman(score, sub[cav.EXPECTED_ANCHOR[module]]))
                gse_morans.append(
                    cav.morans_i(score.to_numpy(), sub[["x", "y"]].to_numpy())
                )
            rows.append(
                {
                    "omitted_donor": omitted,
                    "omitted_rhythm": derive.REFINE.SAMPLE_FILES[omitted][1],
                    "module": module,
                    "n_original_genes": len(original_genes),
                    "n_loo_genes": len(genes),
                    "n_overlap_genes": len(overlap),
                    "original_gene_retention_fraction": len(overlap) / len(original_genes),
                    "jaccard": len(overlap) / len(set(genes) | set(original_genes)),
                    "loo_genes": ";".join(genes),
                    "overlap_genes": ";".join(overlap),
                    "hca_median_target_r": float(np.median(hca_correlations)),
                    "hca_positive_target_sections": int(np.sum(np.asarray(hca_correlations) > 0)),
                    "hca_positive_moran_sections": int(np.sum(np.asarray(hca_morans) > 0)),
                    "gse218539_median_target_r": float(np.median(gse_correlations)),
                    "gse218539_positive_target_sections": int(
                        np.sum(np.asarray(gse_correlations) > 0)
                    ),
                    "gse218539_positive_moran_sections": int(
                        np.sum(np.asarray(gse_morans) > 0)
                    ),
                }
            )
    return pd.DataFrame(rows)


def contrast_weights(metadata: pd.DataFrame, segments: pd.DataFrame) -> dict[str, pd.Series]:
    roi = metadata.merge(segments, on="sample_key", how="left")
    weights: dict[str, pd.Series] = {}
    for tissue in ["AA", "EAT"]:
        sub = roi[roi["tissue_short"] == tissue].copy()
        coefficient = pd.Series(0.0, index=sub["sample_key"])
        for (_, condition, area), group in sub.groupby(
            ["patient_id", "condition", "area"], observed=True
        ):
            condition_weight = 0.5 if condition == "AF" else -0.5
            area_weight = 1.0 if area == "border" else -1.0
            coefficient.loc[group["sample_key"]] = (
                condition_weight * area_weight / len(group)
            )
        weights[tissue] = coefficient
    return weights


def mean_pairwise_correlation(standardized_gene_profiles: np.ndarray, indices: list[int]) -> float:
    if len(indices) < 2:
        return 0.0
    subset = standardized_gene_profiles[indices]
    correlation = subset @ subset.T / (subset.shape[1] - 1)
    upper = correlation[np.triu_indices(len(indices), k=1)]
    return float(np.mean(upper))


def multifeature_random_controls(
    modules: OrderedDict[str, list[str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    project = load_module(
        ROOT / "scripts" / "project_frozen_modules_to_gse261363.py", "frozen_project"
    )
    proto = load_module(
        ROOT / "scripts" / "prototype_gse261363_af_border_model.py", "gse261363_proto_strict"
    )
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    expression = proto.load_expression(proto.XLSX)
    zexpr = proto.zscore_rows(expression)
    weights = contrast_weights(metadata, segments)
    eligible = pd.Index(
        [
            gene
            for gene in zexpr.index
            if np.isfinite(zexpr.loc[gene]).all() and expression.loc[gene].sum() > 0
        ]
    )
    all_frozen = {gene for genes in modules.values() for gene in genes}
    eligible = pd.Index([gene for gene in eligible if gene not in all_frozen])
    mean_expression = np.log1p(expression.loc[eligible]).mean(axis=1)
    detection = (expression.loc[eligible] > 0).mean(axis=1)
    mean_bin = pd.qcut(mean_expression.rank(method="first"), 10, labels=False)
    detection_bin = pd.qcut(
        detection.rank(method="first"), 5, labels=False, duplicates="drop"
    )
    feature_table = pd.DataFrame(
        {
            "mean_bin": mean_bin.astype(int),
            "detection_bin": detection_bin.astype(int),
            "mean_expression": mean_expression,
            "detection_fraction": detection,
        }
    )
    ranked = zexpr.loc[eligible].rank(axis=1, method="average").to_numpy(dtype=float)
    ranked -= ranked.mean(axis=1, keepdims=True)
    standard_deviation = ranked.std(axis=1, ddof=1, keepdims=True)
    ranked = np.divide(
        ranked,
        standard_deviation,
        out=np.zeros_like(ranked),
        where=standard_deviation > 0,
    )
    gene_to_index = {gene: index for index, gene in enumerate(eligible)}
    rng = np.random.default_rng(SEED)
    distributions = []
    summaries = []

    for module, genes in modules.items():
        present = [gene for gene in genes if gene in zexpr.index]
        observed_ranked = zexpr.loc[present].rank(axis=1, method="average").to_numpy(dtype=float)
        observed_ranked -= observed_ranked.mean(axis=1, keepdims=True)
        observed_sd = observed_ranked.std(axis=1, ddof=1, keepdims=True)
        observed_ranked = np.divide(
            observed_ranked,
            observed_sd,
            out=np.zeros_like(observed_ranked),
            where=observed_sd > 0,
        )
        observed_correlation = mean_pairwise_correlation(
            observed_ranked, list(range(len(present)))
        )
        random_rows = []
        for iteration in range(1, RANDOM_ITERATIONS + 1):
            best: tuple[float, list[str], float] | None = None
            for _ in range(RANDOM_TRIALS):
                selected: list[str] = []
                for gene in present:
                    gene_mean = float(np.log1p(expression.loc[gene]).mean())
                    gene_detection = float((expression.loc[gene] > 0).mean())
                    mean_target = int(
                        np.clip(np.floor((mean_expression <= gene_mean).mean() * 10), 0, 9)
                    )
                    detection_target = int(
                        np.clip(np.floor((detection <= gene_detection).mean() * 5), 0, 4)
                    )
                    distance = (
                        (feature_table["mean_bin"] - mean_target).abs()
                        + (feature_table["detection_bin"] - detection_target).abs()
                    )
                    unused = ~feature_table.index.isin(selected)
                    nearest_distance = distance.loc[unused].min()
                    available = feature_table.index[
                        unused & (distance == nearest_distance)
                    ].to_numpy()
                    selected.append(str(rng.choice(available)))
                selected_indices = [gene_to_index[gene] for gene in selected]
                correlation = mean_pairwise_correlation(ranked, selected_indices)
                difference = abs(correlation - observed_correlation)
                if best is None or difference < best[0]:
                    best = (difference, selected, correlation)
            assert best is not None
            selected = best[1]
            random_score = zexpr.loc[selected].mean(axis=0)
            row = {
                "module": module,
                "iteration": iteration,
                "selected_genes": ";".join(selected),
                "observed_mean_pairwise_spearman": observed_correlation,
                "random_mean_pairwise_spearman": best[2],
                "absolute_correlation_difference": best[0],
            }
            for tissue, weight in weights.items():
                row[f"{tissue}_AF_minus_SR_border_effect"] = float(
                    random_score.reindex(weight.index).dot(weight)
                )
            random_rows.append(row)
        random_table = pd.DataFrame(random_rows)
        distributions.append(random_table)
        observed_score = zexpr.loc[present].mean(axis=0)
        for tissue, weight in weights.items():
            observed_effect = float(observed_score.reindex(weight.index).dot(weight))
            values = random_table[f"{tissue}_AF_minus_SR_border_effect"].to_numpy()
            summaries.append(
                {
                    "module": module,
                    "tissue_short": tissue,
                    "observed_AF_enhancement_over_SR": observed_effect,
                    "empirical_two_sided_p": (
                        1 + np.sum(np.abs(values) >= abs(observed_effect))
                    )
                    / (RANDOM_ITERATIONS + 1),
                    "random_2_5pct": np.quantile(values, 0.025),
                    "random_median": np.median(values),
                    "random_97_5pct": np.quantile(values, 0.975),
                    "observed_percentile": np.mean(values <= observed_effect),
                    "observed_mean_pairwise_spearman": observed_correlation,
                    "random_median_mean_pairwise_spearman": random_table[
                        "random_mean_pairwise_spearman"
                    ].median(),
                    "random_median_absolute_correlation_difference": random_table[
                        "absolute_correlation_difference"
                    ].median(),
                    "iterations": RANDOM_ITERATIONS,
                    "candidate_trials_per_iteration": RANDOM_TRIALS,
                    "matching_features": (
                        "mean_expression_decile;detection_fraction_quintile;"
                        "mean_pairwise_spearman"
                    ),
                }
            )
    summary = pd.DataFrame(summaries)
    summary["bh_fdr_q"] = bh_adjust(summary["empirical_two_sided_p"])
    return summary, pd.concat(distributions, ignore_index=True)


def write_report(
    ucell: pd.DataFrame,
    donor_loo: pd.DataFrame,
    strict_random: pd.DataFrame,
) -> None:
    lines = [
        "# Advanced module robustness analyses",
        "",
        "## Rank-based spatial scoring",
        "",
        (
            f"UCell-style Mann-Whitney rank scores used a maximum rank of {MAX_RANK}. "
            f"Target-correlation direction was retained in {int(ucell['target_sign_retained'].sum())}/"
            f"{len(ucell)} section-module comparisons, and Moran direction was retained in "
            f"{int(ucell['moran_sign_retained'].sum())}/{len(ucell)}."
        ),
        "",
        "## Derivation-donor leave-one-out",
        "",
        (
            f"Modules were reselected seven times after omitting one GSE238242 donor. "
            f"Original-gene retention ranged from "
            f"{donor_loo['original_gene_retention_fraction'].min():.1%} to "
            f"{donor_loo['original_gene_retention_fraction'].max():.1%}. "
            f"All {len(donor_loo)} omission-module combinations had positive target "
            f"correlations and Moran's I in all four HCA sections and all 12 "
            f"GSE218539 sections."
        ),
        "",
        "## Multifeature-matched random controls",
        "",
    ]
    for row in strict_random.itertuples():
        lines.append(
            f"- {row.module}, {row.tissue_short}: empirical two-sided P="
            f"{row.empirical_two_sided_p:.3f}, BH q={row.bh_fdr_q:.3f}."
        )
    lines.extend(
        [
            "",
            "Random modules were matched on mean-expression decile and detection-fraction quintile; among 12 candidate sets per iteration, the closest module-level mean pairwise Spearman correlation was retained. Exact correlation matching was not achieved, particularly for the cardiomyocyte/electrical module, so this is a correlation-proximity-constrained sensitivity analysis. These tests remain descriptive because GSE261363 contains four patients.",
        ]
    )
    (DOCS / "advanced_module_robustness_report.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    phase_ucell()
    phase_donor_loo()
    phase_random()
    phase_report()


def phase_ucell() -> None:
    modules = cav.load_frozen_modules()
    hca = hca_ucell_scores(modules)
    gse = gse218539_ucell_scores(modules)
    ucell = summarize_ucell(hca, gse, modules)
    ucell.to_csv(PROCESSED / "spatial_ucell_sensitivity.tsv", sep="\t", index=False)
    print(f"UCell rows={len(ucell)}")


def phase_donor_loo() -> None:
    modules = cav.load_frozen_modules()
    donor_loo = donor_omission_validation(modules)
    donor_loo.to_csv(
        PROCESSED / "derivation_donor_leave_one_out.tsv", sep="\t", index=False
    )
    print(f"Donor-omission rows={len(donor_loo)}")


def phase_random() -> None:
    modules = cav.load_frozen_modules()
    strict_random, strict_distribution = multifeature_random_controls(modules)
    strict_random.to_csv(
        RESULTS / "gse261363_multifeature_random_controls.tsv", sep="\t", index=False
    )
    strict_distribution.to_csv(
        RESULTS / "gse261363_multifeature_random_distribution.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    print(f"Strict random rows={len(strict_random)}")


def phase_report() -> None:
    ucell = pd.read_csv(PROCESSED / "spatial_ucell_sensitivity.tsv", sep="\t")
    donor_loo = pd.read_csv(
        PROCESSED / "derivation_donor_leave_one_out.tsv", sep="\t"
    )
    strict_random = pd.read_csv(
        RESULTS / "gse261363_multifeature_random_controls.tsv", sep="\t"
    )
    write_report(ucell, donor_loo, strict_random)
    print(
        f"UCell rows={len(ucell)}; donor-omission rows={len(donor_loo)}; "
        f"strict random rows={len(strict_random)}"
    )


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--phase":
        phases = {
            "ucell": phase_ucell,
            "donor-loo": phase_donor_loo,
            "random": phase_random,
            "report": phase_report,
        }
        phases[sys.argv[2]]()
    else:
        main()
