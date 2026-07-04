# Refined Cell-State Projection Report

## Purpose

GSE238242-derived refined cell-state modules were projected back to the
GSE261363 GeoMx spatial ROI matrix. This closes the loop between orthogonal
single-nucleus refinement and the original EAT-atrial spatial border model.

## Spatial Gene Coverage

| module | n_signature_genes | n_present_genes | present_genes | missing_genes |
| --- | --- | --- | --- | --- |
| fibroblast_matrix_state | 14 | 13 | COL1A1;COL1A2;COL3A1;COL6A1;COL6A2;DCN;LUM;FN1;POSTN;THBS2;TGFBI;MMP2;TIMP1 | LOXL2 |
| myofibroblast_activation_state | 10 | 9 | ACTA2;TAGLN;MYH11;CNN1;TPM2;POSTN;TGFBI;CCN2;SERPINE1 | CTGF |
| cardiomyocyte_electrical_stress_state | 18 | 14 | NPPA;NPPB;RYR2;ATP2A2;CACNA1C;CAMK2D;GJA1;GJA5;SCN5A;KCNN2;KCNN3;HCN4;TBX5;MYH7 | KCNJ2;KCNJ5;PITX2;ATRNL1 |
| macrophage_complement_state | 15 | 13 | LST1;C1QA;C1QB;C1QC;CD68;CD163;FCGR3A;AIF1;TYROBP;TLR2;TLR4;NFKBIA;CXCL9 | IL1B;CXCL10 |
| lymphoid_trm_activation_state | 12 | 4 | CD8A;CD4;PDCD1;CCR7 | CD3D;CD3E;CD69;CCL5;GZMB;IFNG;CXCL13;NKG7 |
| endothelial_inflammatory_state | 10 | 6 | PECAM1;VWF;ICAM1;SELP;CLDN5;EMCN | KDR;ACKR1;VCAM1;SELE |
| adipocyte_interface_state | 6 | 6 | ADIPOQ;PLIN1;LIPE;FABP4;LPL;CFD |  |

## EAT Border Enrichment

| score | AF_border_delta_mean | SR_border_delta_mean | AF_enhancement_over_SR | AF_positive_n | AF_n | SR_positive_n | SR_n |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Adipocyte interface | -0.664 | -0.574 | -0.089 | 0 | 2 | 0 | 2 |
| CM electrical stress | +0.259 | +0.017 | +0.242 | 2 | 2 | 1 | 2 |
| Endothelial inflammation | -0.208 | -0.154 | -0.053 | 1 | 2 | 1 | 2 |
| Fibroblast matrix | +0.356 | +0.216 | +0.140 | 1 | 2 | 1 | 2 |
| TRM/T-cell activation | +0.429 | +0.035 | +0.394 | 2 | 2 | 1 | 2 |
| Macrophage complement | +0.145 | +0.265 | -0.120 | 1 | 2 | 1 | 2 |
| Myofibroblast activation | +0.667 | +0.400 | +0.266 | 2 | 2 | 2 | 2 |
| Refined substrate | +0.275 | +0.130 | +0.145 | 1 | 2 | 2 | 2 |

## Interpretation

The refined projection supports the manuscript's biological framing: cell-state
modules learned from public AF single-nucleus data can be scored in the original
spatial ROI matrix and summarized as patient-level EAT border-minus-distal
effects. These results should be used as interpretability and robustness support,
not as independent clinical validation.

## Output Files

- `data/processed/gse261363_refined_roi_scores.tsv`
- `results/gse261363_refined_patient_summary.tsv`
- `results/gse261363_refined_border_deltas.tsv`
- `results/gse261363_refined_border_effect_summary.tsv`
- `results/gse261363_refined_module_gene_inventory.tsv`
- `figures/Figure_8_refined_cell_state_projection_to_spatial_rois.*`
