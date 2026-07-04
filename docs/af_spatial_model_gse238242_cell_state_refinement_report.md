# GSE238242 AF Cell-State Refinement Report

## Dataset

Source: public GSE238242 left atrial appendage single-nucleus RNA data.

This analysis used 11,986 nuclei from seven samples. The dataset is
used as an orthogonal cell-state refinement layer for the AF spatial model, not
as a replacement for spatial or wet-lab validation.

| sample | Rhythm | sex |
| --- | --- | --- |
| CF102 | AF | M |
| CF93 | AF | M |
| CF97 | AF | M |
| CF69 | SR | F |
| CF77 | SR | M |
| CF89 | SR | F |
| CF91 | SR | M |

## Cell-Type Composition

| cell_type | n_nuclei |
| --- | --- |
| CM | 3,049 |
| FB | 2,786 |
| EC | 1,361 |
| Myeloid | 1,315 |
| Mesothelial | 1,156 |
| Endocardial | 908 |
| PC | 699 |
| SMC | 229 |
| Lymphoid | 202 |
| Neuron | 133 |
| Adipo | 121 |
| Mast | 27 |

## Module-to-Cell-State Mapping

- `atrial_fibrotic_substrate_score` was most enriched in `FB` (mean score 0.56, n=2,786 nuclei).
- `immune_adipose_border_score` was most enriched in `Lymphoid` (mean score 1.06, n=202 nuclei).
- `atrial_electrical_remodeling_score` was most enriched in `CM` (mean score 0.65, n=3,049 nuclei).
- `fibroblast_matrix_state` was most enriched in `FB` (mean score 0.78, n=2,786 nuclei).
- `myofibroblast_activation_state` was most enriched in `SMC` (mean score 1.02, n=229 nuclei).
- `cardiomyocyte_electrical_stress_state` was most enriched in `CM` (mean score 0.65, n=3,049 nuclei).
- `macrophage_complement_state` was most enriched in `Myeloid` (mean score 0.97, n=1,315 nuclei).
- `lymphoid_trm_activation_state` was most enriched in `Lymphoid` (mean score 2.24, n=202 nuclei).
- `endothelial_inflammatory_state` was most enriched in `Endocardial` (mean score 0.87, n=908 nuclei).
- `adipocyte_interface_state` was most enriched in `Adipo` (mean score 4.39, n=121 nuclei).

## Exploratory AF-vs-SR Sample-Level Contrasts

- `FB` / `fibroblast_matrix_state`: AF-SR = 0.06 (AF higher; AF n=3, SR n=4).
- `FB` / `myofibroblast_activation_state`: AF-SR = 0.17 (AF higher; AF n=3, SR n=4).
- `CM` / `cardiomyocyte_electrical_stress_state`: AF-SR = 0.00 (AF higher; AF n=3, SR n=4).
- `Myeloid` / `macrophage_complement_state`: AF-SR = -0.10 (SR higher; AF n=3, SR n=4).
- `Lymphoid` / `lymphoid_trm_activation_state`: AF-SR = -0.57 (SR higher; AF n=3, SR n=4).
- `EC` / `endothelial_inflammatory_state`: AF-SR = 0.06 (AF higher; AF n=3, SR n=4).

## Interpretation

The refinement layer supports a three-axis interpretation of the AF spatial
model: fibrotic substrate scores are anchored primarily to fibroblast and
myofibroblast matrix states; immune-adipose border scores resolve into myeloid
and tissue-resident T-cell activation modules; and electrical-remodelling scores
map most directly to cardiomyocyte stress programs. Because the dataset contains
three AF and four SR donors, AF-vs-SR shifts should be described as exploratory
sample-level contrasts rather than definitive differential-expression results.

## Output Files

- `data/processed/gse238242_cell_module_scores.tsv`
- `data/processed/gse238242_target_gene_detection.tsv`
- `results/gse238242_sample_cell_type_module_summary.tsv`
- `results/gse238242_cell_type_module_means.tsv`
- `results/gse238242_cell_type_af_sr_contrasts.tsv`
- `results/gse238242_refined_module_enrichment.tsv`
- `results/gse238242_module_gene_inventory.tsv`
- `figures/Figure_7_gse238242_cell_state_refinement.*`
