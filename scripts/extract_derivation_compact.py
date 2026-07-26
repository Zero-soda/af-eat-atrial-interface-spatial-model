#!/usr/bin/env python3
"""Extract compact per-donor cell-type means for derivation sensitivity."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import pandas as pd

from scripts import derive_cross_atlas_frozen_modules as derive


def main(sample: str) -> None:
    refine = derive.REFINE
    if sample not in refine.SAMPLE_FILES:
        raise ValueError(f"Unknown donor: {sample}")
    metadata = refine.load_metadata()
    genes = sorted(
        {
            gene
            for spec in derive.AXIS_SPECS.values()
            for gene in derive.unique_genes(spec["candidate_modules"])
        }
    )
    cells, inventory = refine.extract_sample_targets(
        refine.count_file_path(sample), sample, metadata, genes
    )
    compact = (
        cells.groupby(["sample", "cell_type"], observed=True)[genes]
        .mean()
        .reset_index()
    )
    output = ROOT / "data" / "processed" / "derivation_compact"
    output.mkdir(parents=True, exist_ok=True)
    compact.to_csv(output / f"{sample}_means.tsv", sep="\t", index=False)
    pd.DataFrame(inventory).to_csv(
        output / f"{sample}_inventory.tsv", sep="\t", index=False
    )
    print(f"{sample}: {len(cells)} nuclei -> {len(compact)} donor-cell-type rows")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: extract_derivation_compact.py <donor>")
    main(sys.argv[1])
