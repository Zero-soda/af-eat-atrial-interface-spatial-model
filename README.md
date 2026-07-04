# AF EAT-Atrial Interface Spatial Model: Reproducibility Notes

## Manuscript

Working title:

Interpretable spatial modelling identifies a fibrotic-electrical cell-state field at the epicardial adipose-atrial interface in atrial fibrillation

This project contains a public-data secondary analysis of human atrial fibrillation datasets. No new hospital data, human recruitment, specimen collection or wet-lab experiment was performed.

## Public Data

- GSE261363: NanoString GeoMx DSP spatial transcriptomics of atrial appendage and epicardial adipose tissue ROIs from AF and sinus-rhythm patients.
- GSE263154: Paired human EAT and right atrial appendage CD45+ immune-cell CITE-seq and TCR VDJ data.
- GSE238242: Human left atrial appendage single-nucleus multiome RNA count matrices and metadata.

Dataset-level metadata are summarized in `supplementary_tables/Supplementary_Table_1_dataset_inventory.tsv`.

## Analysis Scripts

Run scripts from the project root:

```bash
python analysis/atrial_fibrillation_spatial_model/scripts/prototype_gse261363_af_border_model.py
python analysis/atrial_fibrillation_spatial_model/scripts/upgrade_gse261363_af_model_robustness.py
python analysis/atrial_fibrillation_spatial_model/scripts/validate_gse263154_citeseq_immune_axis.py
python analysis/atrial_fibrillation_spatial_model/scripts/refine_gse238242_cell_state_modules.py
python analysis/atrial_fibrillation_spatial_model/scripts/project_refined_gse238242_modules_to_gse261363_spatial.py
python analysis/atrial_fibrillation_spatial_model/scripts/commsbio_control_analysis.py
```

The final script adds the Communications Biology-specific control analyses: size-matched random gene-set controls, housekeeping-gene negative control and within-patient border/distal label permutations.

## Key Output Files

- `data/processed/gse261363_roi_scores.tsv`: original spatial ROI scores.
- `results/gse261363_border_delta_effect_summary.tsv`: primary border-minus-distal summaries.
- `results/gse261363_gene_dropout_summary.tsv`: single-gene dropout robustness.
- `results/gse261363_control_analysis_summary.tsv`: random/permutation/negative-control summary.
- `results/gse263154_citeseq_validation_summary.tsv`: paired CITE-seq immune support summary.
- `results/gse238242_refined_module_enrichment.tsv`: single-nucleus cell-state module enrichment.
- `results/gse261363_refined_border_effect_summary.tsv`: refined module back-projection summaries.
- `supplementary_tables/Supplementary_Table_2_signature_gene_inventory.tsv`: full gene-module inventory with detection status.

## Figure Source Data

Figure source data are stored in `data/processed`, `results` and `supplementary_tables`. Figures are generated into `figures` as PNG/PDF/SVG/TIFF where available.

## Repository Deposit Plan

Before submission, deposit the code, processed result tables, supplementary tables, figure source data and this README in a public GitHub repository and archive a release on Zenodo. Use the Zenodo DOI in the final Code Availability statement. Do not deposit third-party raw data files unless the repository licence permits redistribution; instead, provide download instructions and accession numbers for GEO datasets.

## Reuse Boundary

The model is intended for interpretable public-data hypothesis generation. It is not a clinically validated prediction model and should not be used for diagnosis, treatment selection or patient-level risk prediction.
