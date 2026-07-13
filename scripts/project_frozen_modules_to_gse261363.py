#!/usr/bin/env python3
"""Apply independently frozen modules to the GSE261363 AF spatial cohort.

The modules are selected in GSE238242 and validated anatomically in independent
Visium atlases before this script interrogates the AF GeoMx cohort. GSE261363
therefore serves only as the disease-context application layer.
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

import numpy as np
import pandas as pd


SCRIPTS = ROOT / "scripts"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
MODULE_FILE = PROCESSED / "cross_atlas_frozen_modules.tsv"


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def load_frozen_modules() -> OrderedDict[str, list[str]]:
    table = pd.read_csv(MODULE_FILE, sep="\t").sort_values(["axis", "rank"])
    modules: OrderedDict[str, list[str]] = OrderedDict()
    for axis in table["axis"].drop_duplicates():
        modules[axis] = table.loc[table["axis"] == axis, "gene"].astype(str).str.upper().tolist()
    return modules


def score_modules(zexpr: pd.DataFrame, modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    scores: dict[str, pd.Series] = {}
    inventory = []
    for axis, genes in modules.items():
        present = [gene for gene in genes if gene in zexpr.index]
        scores[axis] = zexpr.loc[present].mean(axis=0) if present else pd.Series(np.nan, index=zexpr.columns)
        inventory.append(
            {
                "axis": axis,
                "n_frozen_genes": len(genes),
                "n_present_genes": len(present),
                "coverage_fraction": len(present) / len(genes),
                "present_genes": ";".join(present),
                "missing_genes": ";".join(gene for gene in genes if gene not in present),
            }
        )
    frame = pd.DataFrame(scores)
    frame.index.name = "sample_key"
    return frame, pd.DataFrame(inventory)


def build_roi_table(proto, modules: OrderedDict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.Series]:
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    expression = proto.load_expression(proto.XLSX)
    zexpr = proto.zscore_rows(expression)
    scores, inventory = score_modules(zexpr, modules)
    roi = (
        metadata.merge(segments, on="sample_key", how="left")
        .merge(scores.reset_index(), on="sample_key", how="left")
        .sort_values(["condition", "patient_id", "roi_number"])
        .reset_index(drop=True)
    )
    mean_log_expression = np.log1p(expression).mean(axis=1)
    return roi, inventory, zexpr, mean_log_expression


def patient_border_deltas(roi: pd.DataFrame, axes: list[str]) -> pd.DataFrame:
    summary = (
        roi.groupby(["patient_id", "condition", "tissue_short", "area"], as_index=False)[axes]
        .mean()
    )
    rows = []
    for (patient, condition, tissue), sub in summary.groupby(
        ["patient_id", "condition", "tissue_short"], observed=True
    ):
        for axis in axes:
            values = sub.set_index("area")[axis]
            if {"border", "distal"}.issubset(values.index):
                rows.append(
                    {
                        "patient_id": patient,
                        "condition": condition,
                        "tissue_short": tissue,
                        "axis": axis,
                        "border_minus_distal": float(values["border"] - values["distal"]),
                    }
                )
    return pd.DataFrame(rows)


def summarize_effects(deltas: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (axis, tissue), sub in deltas.groupby(["axis", "tissue_short"], observed=True):
        af = sub.loc[sub["condition"] == "AF", "border_minus_distal"]
        sr = sub.loc[sub["condition"] == "SR", "border_minus_distal"]
        rows.append(
            {
                "axis": axis,
                "tissue_short": tissue,
                "AF_mean_border_delta": af.mean(),
                "SR_mean_border_delta": sr.mean(),
                "AF_enhancement_over_SR": af.mean() - sr.mean(),
                "AF_positive_n": int((af > 0).sum()),
                "AF_n": int(af.notna().sum()),
                "SR_positive_n": int((sr > 0).sum()),
                "SR_n": int(sr.notna().sum()),
            }
        )
    return pd.DataFrame(rows)


def leave_one_gene_out(
    proto, metadata: pd.DataFrame, segments: pd.DataFrame, zexpr: pd.DataFrame, modules: OrderedDict[str, list[str]]
) -> pd.DataFrame:
    rows = []
    for axis, genes in modules.items():
        present = [gene for gene in genes if gene in zexpr.index]
        for omitted in present:
            retained = [gene for gene in present if gene != omitted]
            score = zexpr.loc[retained].mean(axis=0).rename(axis).to_frame()
            score.index.name = "sample_key"
            roi = metadata.merge(segments, on="sample_key", how="left").merge(
                score.reset_index(), on="sample_key", how="left"
            )
            delta = patient_border_deltas(roi, [axis])
            for tissue in ["AA", "EAT"]:
                sub = delta[delta["tissue_short"] == tissue]
                af = sub.loc[sub["condition"] == "AF", "border_minus_distal"]
                sr = sub.loc[sub["condition"] == "SR", "border_minus_distal"]
                rows.append(
                    {
                        "axis": axis,
                        "omitted_gene": omitted,
                        "tissue_short": tissue,
                        "AF_mean_border_delta": af.mean(),
                        "AF_enhancement_over_SR": af.mean() - sr.mean(),
                        "AF_positive_n": int((af > 0).sum()),
                        "AF_n": int(af.notna().sum()),
                    }
                )
    return pd.DataFrame(rows)


def random_gene_controls(
    proto, metadata: pd.DataFrame, segments: pd.DataFrame, zexpr: pd.DataFrame,
    mean_log_expression: pd.Series, modules: OrderedDict[str, list[str]], observed: pd.DataFrame,
    iterations: int = 1000
) -> pd.DataFrame:
    rng = np.random.default_rng(261363)
    eligible = pd.Index([gene for gene in zexpr.index if np.isfinite(zexpr.loc[gene]).all()])
    expression_bins = pd.qcut(mean_log_expression.loc[eligible].rank(method="first"), 10, labels=False)
    bin_lookup = expression_bins.to_dict()
    pools = {value: expression_bins.index[expression_bins == value].to_numpy() for value in range(10)}
    all_frozen = {gene for genes in modules.values() for gene in genes}
    observed_lookup = observed.set_index(["axis", "tissue_short"])["AF_enhancement_over_SR"]
    rows = []
    for axis, genes in modules.items():
        present = [gene for gene in genes if gene in zexpr.index]
        for tissue in ["AA", "EAT"]:
            random_effects = []
            for _ in range(iterations):
                selected = []
                for gene in present:
                    pool = np.array([candidate for candidate in pools[bin_lookup[gene]] if candidate not in all_frozen])
                    available = np.array([candidate for candidate in pool if candidate not in selected])
                    selected.append(rng.choice(available if len(available) else pool))
                score = zexpr.loc[selected].mean(axis=0).rename("random_score").to_frame()
                score.index.name = "sample_key"
                roi = metadata.merge(segments, on="sample_key", how="left").merge(
                    score.reset_index(), on="sample_key", how="left"
                )
                delta = patient_border_deltas(roi, ["random_score"])
                sub = delta[delta["tissue_short"] == tissue]
                af = sub.loc[sub["condition"] == "AF", "border_minus_distal"]
                sr = sub.loc[sub["condition"] == "SR", "border_minus_distal"]
                random_effects.append(float(af.mean() - sr.mean()))
            value = float(observed_lookup.loc[(axis, tissue)])
            random_effects = np.asarray(random_effects)
            rows.append(
                {
                    "axis": axis,
                    "tissue_short": tissue,
                    "observed_AF_enhancement_over_SR": value,
                    "empirical_two_sided_p": (np.sum(np.abs(random_effects) >= abs(value)) + 1) / (iterations + 1),
                    "random_mean": random_effects.mean(),
                    "random_sd": random_effects.std(ddof=1),
                    "iterations": iterations,
                }
            )
    return pd.DataFrame(rows)


def write_report(inventory: pd.DataFrame, effects: pd.DataFrame, loo: pd.DataFrame, random: pd.DataFrame) -> None:
    lines = [
        "# Frozen-module application to GSE261363",
        "",
        "The three axes were selected using GSE238242 single-nucleus data and frozen before any GSE261363 scoring. The GeoMx cohort is therefore treated as an AF-context application rather than the source of module discovery.",
        "",
        "## Gene coverage",
        "",
    ]
    for row in inventory.itertuples():
        lines.append(f"- {row.axis}: {row.n_present_genes}/{row.n_frozen_genes} genes ({row.coverage_fraction:.1%}).")
    lines.extend(["", "## Patient-level border effects", ""])
    for row in effects.itertuples():
        lines.append(
            f"- {row.axis}, {row.tissue_short}: AF border-minus-distal {row.AF_mean_border_delta:.3f}; SR {row.SR_mean_border_delta:.3f}; AF-minus-SR enhancement {row.AF_enhancement_over_SR:.3f}."
        )
    lines.extend(["", "## Stability", ""])
    for (axis, tissue), sub in loo.groupby(["axis", "tissue_short"], observed=True):
        lines.append(
            f"- {axis}, {tissue}: AF-minus-SR enhancement retained its observed sign in {(np.sign(sub['AF_enhancement_over_SR']) == np.sign(effects.set_index(['axis','tissue_short']).loc[(axis,tissue),'AF_enhancement_over_SR'])).mean():.1%} of single-gene omissions."
        )
    lines.extend(["", "## Random-gene controls", ""])
    for row in random.itertuples():
        lines.append(f"- {row.axis}, {row.tissue_short}: empirical two-sided P={row.empirical_two_sided_p:.3f}.")
    lines.extend(
        [
            "",
            "Because only four patients are available, these contrasts are descriptive and cannot establish population-level AF prediction. Their purpose is to test whether independently defined axes map coherently onto the reported border/distal design.",
        ]
    )
    (DOCS / "frozen_gse261363_application_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    proto = load_module(SCRIPTS / "prototype_gse261363_af_border_model.py", "gse261363_proto")
    modules = load_frozen_modules()
    roi, inventory, zexpr, mean_log_expression = build_roi_table(proto, modules)
    axes = list(modules)
    deltas = patient_border_deltas(roi, axes)
    effects = summarize_effects(deltas)
    metadata = proto.parse_series_matrix(proto.SERIES_MATRIX)
    segments = proto.load_segment_properties(proto.XLSX)
    loo = leave_one_gene_out(proto, metadata, segments, zexpr, modules)
    random = random_gene_controls(
        proto, metadata, segments, zexpr, mean_log_expression, modules, effects
    )

    roi.to_csv(PROCESSED / "frozen_gse261363_roi_scores.tsv", sep="\t", index=False)
    inventory.to_csv(RESULTS / "frozen_gse261363_gene_coverage.tsv", sep="\t", index=False)
    deltas.to_csv(RESULTS / "frozen_gse261363_patient_border_deltas.tsv", sep="\t", index=False)
    effects.to_csv(RESULTS / "frozen_gse261363_effect_summary.tsv", sep="\t", index=False)
    loo.to_csv(RESULTS / "frozen_gse261363_leave_one_gene_out.tsv", sep="\t", index=False)
    random.to_csv(RESULTS / "frozen_gse261363_random_gene_controls.tsv", sep="\t", index=False)
    write_report(inventory, effects, loo, random)
    print(effects.to_string(index=False))


if __name__ == "__main__":
    main()
