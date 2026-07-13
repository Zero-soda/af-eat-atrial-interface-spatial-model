"""Core scoring helpers for cross-atlas spatial validation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd


def score_equal_weight_modules(
    expression: pd.DataFrame,
    sections: pd.Series,
    modules: Mapping[str, Sequence[str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score equal-weight modules after gene-wise z-scoring within each section."""
    if not expression.index.equals(sections.index):
        sections = sections.reindex(expression.index)
    if sections.isna().any():
        raise ValueError("Every expression row must have a section label")

    normalized_columns = {str(column).upper(): column for column in expression.columns}
    z_expression = pd.DataFrame(index=expression.index)
    for normalized, original in normalized_columns.items():
        values = pd.to_numeric(expression[original], errors="coerce").fillna(0.0)
        grouped = values.groupby(sections, observed=True)
        means = grouped.transform("mean")
        standard_deviations = grouped.transform(lambda x: x.std(ddof=0)).replace(0, np.nan)
        z_expression[normalized] = ((values - means) / standard_deviations).fillna(0.0)

    scores: dict[str, pd.Series] = {}
    coverage_rows: list[dict[str, object]] = []
    for module, requested_genes in modules.items():
        requested = [str(gene).upper() for gene in requested_genes]
        present = [gene for gene in requested if gene in z_expression.columns]
        missing = [gene for gene in requested if gene not in z_expression.columns]
        scores[module] = z_expression[present].mean(axis=1) if present else np.nan
        coverage_rows.append(
            {
                "module": module,
                "n_requested": len(requested),
                "n_present": len(present),
                "present_genes": ";".join(present),
                "missing_genes": ";".join(missing),
            }
        )

    return pd.DataFrame(scores, index=expression.index), pd.DataFrame(coverage_rows)


def select_frozen_modules(
    gene_statistics: pd.DataFrame,
    *,
    minimum_detected_samples: int,
    minimum_specificity: float,
    maximum_genes_per_axis: int,
) -> dict[str, list[str]]:
    """Freeze top cell-compartment-specific genes without using spatial data."""
    required = {"axis", "gene", "specificity", "detected_samples"}
    missing = required.difference(gene_statistics.columns)
    if missing:
        raise ValueError(f"Missing gene-statistic columns: {sorted(missing)}")

    selected: dict[str, list[str]] = {}
    for axis in gene_statistics["axis"].drop_duplicates():
        eligible = gene_statistics.loc[
            (gene_statistics["axis"] == axis)
            & (gene_statistics["detected_samples"] >= minimum_detected_samples)
            & (gene_statistics["specificity"] > minimum_specificity)
        ].copy()
        eligible["gene"] = eligible["gene"].astype(str).str.upper()
        eligible = eligible.sort_values(["specificity", "gene"], ascending=[False, True])
        selected[str(axis)] = eligible["gene"].head(maximum_genes_per_axis).tolist()
    return selected
