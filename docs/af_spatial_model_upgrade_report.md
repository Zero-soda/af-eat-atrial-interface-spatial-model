# AF Spatial Model Upgrade Report

## Upgrade Completed

The GSE261363 public spatial model has been upgraded from a descriptive ROI score prototype to a robustness-tested discovery framework. The model still remains exploratory because the discovery spatial cohort contains four patients, but the upgraded analysis now separates patient-level effects from ROI-level visualization and tests whether the core EAT-border signal is fragile to patient omission or single-gene dropout.

The second upgrade layer adds cross-modality and cell-state support. GSE263154 is used as paired EAT-versus-RAA CITE-seq support for the immune interface, and GSE238242 is now used as AF-specific left atrial appendage single-nucleus refinement for the fibrotic, immune, electrical and endothelial/adipocyte modules.

The third upgrade layer projects the GSE238242-refined modules back into the GSE261363 spatial ROI matrix, creating a closed refinement loop from spatial discovery to single-nucleus cell-state support and back to spatial border quantification.

## Primary Signal

- Composite `arrhythmogenic_niche_score`, AF EAT border-minus-distal mean: +0.273
- Composite `arrhythmogenic_niche_score`, SR EAT border-minus-distal mean: +0.168
- AF enhancement over SR at the EAT border axis: +0.105

## Patient Sensitivity

- Leave-one-patient analyses preserving positive AF EAT border enrichment: 4/4
- Pairwise AF-vs-SR EAT enhancement comparisons positive: 2/4

## Gene-Dropout Sensitivity

- Composite EAT AF border-delta sign preserved after single-gene dropout: 39/39 (100.00%)
- Composite EAT AF-over-SR enhancement sign preserved after single-gene dropout: 39/39 (100.00%)

## Interpretation

The upgraded analysis supports a cautious but coherent claim: the EAT-atrial interface carries a reproducible spatial substrate signal in public AF GeoMx data, with the strongest current evidence coming from fibrotic substrate and composite arrhythmogenic niche scores. The GSE263154 CITE-seq upgrade adds orthogonal support for an EAT-skewed immune phenotype at ADT protein level, but RNA module directions are mixed, so the immune axis should remain supportive rather than the central causal claim.

## GSE238242 Cell-State Refinement

The GSE238242 refinement layer processed 11,986 left atrial appendage nuclei from seven donors, including three AF and four sinus-rhythm samples. All curated genes in the original and refined modules were detected in the count matrices.

Top module-to-cell-state anchors:

- `atrial_fibrotic_substrate_score`: FB, mean score +0.56
- `immune_adipose_border_score`: Lymphoid, mean score +1.06; Myeloid ranked second
- `atrial_electrical_remodeling_score`: CM, mean score +0.65
- `fibroblast_matrix_state`: FB, mean score +0.78
- `myofibroblast_activation_state`: SMC, mean score +1.02, with FB showing exploratory AF-higher shift
- `macrophage_complement_state`: Myeloid, mean score +0.97
- `lymphoid_trm_activation_state`: Lymphoid, mean score +2.24
- `endothelial_inflammatory_state`: Endocardial and EC, mean scores +0.87 and +0.78
- `adipocyte_interface_state`: Adipo, mean score +4.39

Selected AF-minus-SR sample-level contrasts:

- FB matrix: +0.06
- FB myofibroblast activation: +0.17
- CM electrical stress: +0.00
- Myeloid complement: -0.10
- Lymphoid TRM/T-cell activation: -0.57
- EC inflammatory state: +0.06

Interpretation: GSE238242 strengthens cell-state interpretation of the spatial axes but should not be framed as definitive AF-versus-SR validation. The dataset is best used to show that the spatial model maps to plausible atrial fibroblast, cardiomyocyte, immune, endothelial and adipocyte states.

## Refined Spatial Back-Projection

The refined GSE238242 cell-state modules were scored in the original GSE261363 GeoMx ROI matrix and summarized as patient-level EAT border-minus-distal effects.

EAT border-minus-distal effects:

- Refined cell-state substrate score: AF +0.275, SR +0.130, AF-over-SR +0.145
- Fibroblast matrix: AF +0.356, SR +0.216, AF-over-SR +0.140
- Myofibroblast activation: AF +0.667, SR +0.400, AF-over-SR +0.266
- Cardiomyocyte electrical stress: AF +0.259, SR +0.017, AF-over-SR +0.242
- Lymphoid TRM/T-cell activation: AF +0.429, SR +0.035, AF-over-SR +0.394
- Macrophage complement: AF +0.145, SR +0.265, AF-over-SR -0.120
- Adipocyte interface: AF -0.664, SR -0.574, AF-over-SR -0.089

Gene coverage in the filtered GSE261363 matrix was strongest for fibroblast matrix (13/14), myofibroblast activation (9/10), cardiomyocyte electrical stress (14/18), macrophage complement (13/15) and adipocyte interface (6/6). Coverage was weaker for lymphoid TRM/T-cell activation (4/12) and endothelial inflammatory state (6/10), so those modules should be interpreted cautiously in the spatial projection.

Interpretation: the back-projection strengthens the manuscript's core idea that AF border biology can be represented as interpretable spatial cell-state fields. The refined substrate score remains EAT-border enriched and shows a larger AF mean delta than SR, but this remains a small public cohort and should not be framed as a validated clinical predictor.

## Next Upgrade

The next layer should convert the upgraded analysis into manuscript text: Methods for public-data scoring/back-projection, Results for Figures 1-8, and a concise limitations section covering small cohorts, public-data-only design, missing hospital validation and lack of wet-lab perturbation.
