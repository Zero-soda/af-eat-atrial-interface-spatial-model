# GSE263154 CITE-seq immune-axis validation

## Purpose

This analysis adds an orthogonal CITE-seq validation layer to the AF spatial model. GSE263154 is used to test whether the immune-adipose border genes and matching protein markers are detectable in paired human EAT and right atrial appendage CD45+ immune cells. It is not treated as an AF-vs-SR validation cohort.

## Processed samples

| sample_id | sample_accession | donor_id | tissue | n_cells | rna_targets_detected | adt_targets_detected | median_gex_umi_per_cell | median_adt_umi_per_cell |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| EAT1 | GSM8186779 | donor_1 | EAT | 4765 | 22 | 10 | 3116.000 | 705.000 |
| RAA1 | GSM8186782 | donor_1 | RAA | 1092 | 22 | 10 | 2745.500 | 2754.500 |
| EAT2 | GSM8186785 | donor_2 | EAT | 19142 | 22 | 10 | 3496.000 | 800.000 |
| RAA2 | GSM8186788 | donor_2 | RAA | 9278 | 22 | 10 | 2774.000 | 1198.000 |

## Paired EAT-minus-RAA module summary

| score_name | score_label | n_paired_donors | mean_EAT_minus_RAA | median_EAT_minus_RAA | EAT_higher_n | RAA_higher_n |
| --- | --- | --- | --- | --- | --- | --- |
| adt_myeloid_macrophage_score | ADT myeloid/macrophage | 2 | 1.475 | 1.475 | 2 | 0 |
| adt_trm_t_cell_score | ADT TRM/T-cell | 2 | 0.419 | 0.419 | 2 | 0 |
| rna_immune_adipose_border_score | RNA immune-adipose border | 2 | -0.614 | -0.614 | 1 | 1 |
| rna_macrophage_myeloid_score | RNA macrophage/myeloid | 2 | 0.071 | 0.071 | 1 | 1 |
| rna_trm_t_cell_score | RNA TRM/T-cell | 2 | -1.022 | -1.022 | 0 | 2 |

## VDJ/TCR context

| sample_id | donor_id | tissue | n_productive_tcr_cells | n_unique_raw_clonotypes | top_clonotype_fraction |
| --- | --- | --- | --- | --- | --- |
| EAT1 | donor_1 | EAT | 1422 | 1188 | 0.025 |
| RAA1 | donor_1 | RAA | 628 | 583 | 0.010 |
| EAT2 | donor_2 | EAT | 9541 | 7632 | 0.014 |
| RAA2 | donor_2 | RAA | 6388 | 2996 | 0.095 |

## Manuscript interpretation

- Use this as orthogonal support for an immune component of the EAT-atrial interface.
- Do not present it as independent AF-vs-SR clinical validation, because the public GSE263154 design is paired EAT/RAA immune profiling rather than an AF/SR spatial cohort.
- The strongest defensible claim is assay transferability: the same immune-border module can be measured at RNA and ADT levels in human atrial/EAT immune cells.

## Generated files

- `data/processed/gse263154_sample_summary.tsv`
- `data/processed/gse263154_rna_target_expression.tsv`
- `data/processed/gse263154_adt_target_expression.tsv`
- `data/processed/gse263154_module_scores.tsv`
- `results/gse263154_eat_raa_paired_deltas.tsv`
- `results/gse263154_citeseq_validation_summary.tsv`
- `results/gse263154_vdj_summary.tsv`
- `figures/Figure_6_gse263154_citeseq_immune_validation.svg/pdf/tiff/png`
