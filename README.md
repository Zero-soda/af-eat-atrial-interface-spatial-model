# Cross-atlas spatial transfer in atrial fibrillation

This repository supports the manuscript **"Cross-atlas transfer identifies reproducible atrial compartment-associated transcriptomic modules but heterogeneous associations with atrial fibrillation."** It provides frozen-module definitions, processed evidence tables, source-data workbooks, Python-generated figures and manuscript assets for a public-data secondary analysis.

## Version 0.3.0

This release adds the robustness analyses requested during external methodological review:

- UCell-style rank-based rescoring of all 48 spatial section-module combinations;
- leave-one-derivation-donor-out module reselection across seven GSE238242 donors;
- expression- and detection-matched, correlation-proximity-constrained random-module controls;
- formal spatial permutation, neighbourhood, donor-cluster bootstrap and common-gene sensitivity outputs;
- six supplementary figures and expanded source-data workbooks;
- the Journal of Arrhythmia manuscript and submission metadata.

## Study design

The workflow separates module definition, anatomical validation and disease-context application:

1. **Freeze:** derive three interpretable compartment-associated modules from GSE238242 single-nucleus data without using the AF spatial cohort.
2. **Validate anatomy:** transfer the frozen modules to E-MTAB-12975 and GSE218539, two independent human atrial Visium atlases.
3. **Apply without refitting:** score GSE261363, a four-patient GeoMx AF/SR cohort, as a limited disease-association test.
4. **Bound the claim:** use GSE263154 and independent bulk cohorts as orthogonal support or explicit nonconfirmation.

The principal conclusion is deliberately narrower than the source GSE261363 study: the modules show reproducible anatomical portability, whereas AF association remains cohort-limited and is not presented as a universal causal signature.

## Repository contents

- `scripts/`: Python and R analysis, robustness, figure and document-generation workflows.
- `data/processed/`: derived module definitions, spot/ROI scores and external-validation summaries.
- `results/`: sample-level contrasts, sensitivity analyses and validation outputs.
- `figures/`: six main and six supplementary figures in submission-grade TIFF, PNG, PDF and editable SVG formats.
- `source_data/Source_Data.xlsx`: panel-mapped numerical source data.
- `supplementary_tables/Supplementary_Data_1.xlsx`: machine-readable supplementary tables.
- `manuscript/`: Markdown and Word manuscript, figure legends and Supplementary Information.
- `docs/`: analysis reports, evidence contract and Vyas-independence audit.
- `tests/`: focused tests for the spatial-atlas scoring core.

## Environment

Python 3.12 and R 4.4 were used for the archived analysis. Install Python dependencies with:

```bash
python -m pip install -r requirements.txt
```

The external-validation R workflow uses `data.table`, `dplyr`, `tidyr`, `readxl`, `sandwich` and `lmtest`.

## Reproduction order

Third-party source files are not redistributed. Download them from GEO/BioStudies according to the Data Availability statement, place them under `data/raw/` or `data/external/` using the paths declared at the top of each script, then run:

```bash
python scripts/derive_cross_atlas_frozen_modules.py
python scripts/cross_atlas_spatial_validation.py
python scripts/project_frozen_modules_to_gse261363.py
Rscript scripts/frozen_module_external_validation.R
python scripts/advanced_module_robustness.py --phase ucell
python scripts/advanced_module_robustness.py --phase donor-loo
python scripts/advanced_module_robustness.py --phase random
python scripts/advanced_module_robustness.py --phase report
python scripts/create_cross_atlas_submission_figures.py
python scripts/verify_cross_atlas_submission.py
```

The donor-omission phase uses the compact per-donor tables under `data/processed/derivation_compact/`. To regenerate those tables from third-party source files, run `scripts/extract_derivation_compact.py` once for each donor or use `scripts/run_advanced_module_robustness.sh`. The repository already contains the processed outputs required to inspect every reported figure and table without redistributing third-party raw files.

## Data and code availability

Source datasets are identified by accession in the manuscript. The stable project archive is [Zenodo DOI 10.5281/zenodo.21185969](https://doi.org/10.5281/zenodo.21185969), which resolves to the latest versioned release. The exact release represented here is `v0.3.0`.

## Scope and ethics

This is a secondary analysis of public, de-identified datasets. No new participants, specimens, hospital records or identifiable clinical information were collected. Users must follow the terms of the original repositories and source studies.

## Citation

Please cite the Zenodo release until the associated manuscript is published. Citation metadata are provided in `.zenodo.json`.
