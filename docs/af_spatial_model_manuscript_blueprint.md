# Interpretable spatial modelling of the epicardial adipose-atrial interface in atrial fibrillation

## Working Title

**Interpretable spatial modelling identifies an arrhythmogenic epicardial adipose-atrial interface in atrial fibrillation**

## One-Sentence Claim

Atrial fibrillation can be modelled as a spatial substrate disorder in which the epicardial adipose tissue (EAT)-atrial appendage interface carries a reproducible fibrotic, immune-adipose and electrical-remodelling signal that can be quantified by transparent gene-module scores.

## Current Data Foundation

Primary discovery dataset:

- **GSE261363**
- Modality: NanoString GeoMx DSP spatial transcriptomics
- Tissue: right atrial appendage plus surrounding epicardial adipose tissue
- Design: AF vs sinus rhythm, atrial appendage vs EAT, border vs distal ROI sampling
- Current analysed material: 4 patients, 48 tissue ROIs

Planned validation/refinement datasets:

- **GSE263154**: CITE-seq / single-cell immune validation from paired EAT and atrial tissue
- **SCP2489 / Nat Commun 2024**: large-scale human left atrial snRNA-seq for AF cell-state validation
- **GSE238242**: completed human left atrial appendage single-nucleus refinement layer, including 11,986 nuclei from 3 AF and 4 sinus-rhythm donors

## Model Outputs

1. `atrial_fibrotic_substrate_score`
   - Captures collagen, extracellular matrix and fibroblast activation signals.

2. `immune_adipose_border_score`
   - Captures macrophage/T-cell inflammatory activity related to the EAT-atrial interface.

3. `atrial_electrical_remodeling_score`
   - Captures atrial stress, conduction, ion-handling and calcium-handling programs.

4. `arrhythmogenic_niche_score`
   - Composite score summarising the three axes as an interpretable spatial substrate field.

## Upgraded Results So Far

### Result 1: The EAT-atrial border can be scored as an interpretable spatial substrate.

The initial model converts each GeoMx ROI into three biological axes and one composite arrhythmogenic niche score. This moves the analysis beyond differential gene lists and makes the spatial interface itself the modelling unit.

### Result 2: The AF EAT-border region shows the strongest composite border enrichment.

Patient-level composite score deltas:

- AF EAT border-minus-distal: **+0.273**
- SR EAT border-minus-distal: **+0.168**
- AF enhancement over SR: **+0.105**

Interpretation: the EAT border is enriched for arrhythmogenic substrate signal in AF, but AF-over-SR enhancement should be worded cautiously because pairwise sensitivity is not uniformly positive.

### Result 3: Fibrotic and electrical axes are stronger than the current immune axis.

EAT border-minus-distal deltas:

- Fibrotic substrate: AF **+0.467**, SR **+0.321**
- Electrical remodelling: AF **+0.259**, SR **+0.017**
- Immune-adipose border: AF **+0.093**, SR **+0.166**

Interpretation: the current public spatial matrix most strongly supports a fibrotic/electrical border substrate. The immune axis remains biologically plausible but requires CITE-seq/single-cell validation before becoming the central claim.

### Result 4: The core AF EAT-border signal is stable to patient omission and single-gene dropout.

Robustness:

- Leave-one-patient analyses preserving positive AF EAT composite border enrichment: **4/4**
- Single-gene dropout preserving positive AF EAT composite border enrichment: **39/39**
- Single-gene dropout preserving positive AF-over-SR composite enhancement: **39/39**
- Pairwise AF-vs-SR EAT enhancement positive: **2/4**

Interpretation: the within-AF EAT-border signal is robust; the between-rhythm enhancement remains exploratory because of the four-patient discovery cohort.

### Result 5: Orthogonal CITE-seq supports an EAT-skewed immune phenotype at protein level.

GSE263154 adds paired EAT-versus-RAA immune-cell support:

- ADT myeloid/macrophage EAT-minus-RAA: **+1.475**, EAT higher in **2/2** paired donors
- ADT TRM/T-cell EAT-minus-RAA: **+0.419**, EAT higher in **2/2** paired donors
- RNA immune-adipose border module: **-0.614**, mixed donor direction

Interpretation: the immune component is measurable across assay types, but current RNA-level directions are mixed. This should support the interface biology without becoming the main causal claim.

### Result 6: GSE238242 anchors spatial model axes to AF-relevant atrial cell states.

The GSE238242 single-nucleus refinement layer used **11,986 nuclei** from seven left atrial appendage samples. All curated genes for the original and refined modules were detected in the count matrices.

Top cell-type enrichments:

- `atrial_fibrotic_substrate_score`: highest in **FB**, mean score **0.56**.
- `immune_adipose_border_score`: highest in **Lymphoid**, mean score **1.06**, followed by Myeloid.
- `atrial_electrical_remodeling_score`: highest in **CM**, mean score **0.65**.
- `fibroblast_matrix_state`: highest in **FB**, mean score **0.78**.
- `macrophage_complement_state`: highest in **Myeloid**, mean score **0.97**.
- `lymphoid_trm_activation_state`: highest in **Lymphoid**, mean score **2.24**.
- `endothelial_inflammatory_state`: highest in **Endocardial/EC**, mean scores **0.87/0.78**.
- `adipocyte_interface_state`: highest in **Adipo**, mean score **4.39**.

Exploratory AF-minus-SR sample-level contrasts:

- FB fibroblast matrix: **+0.06**
- FB myofibroblast activation: **+0.17**
- CM electrical stress: **+0.00**
- Myeloid macrophage complement: **-0.10**
- Lymphoid TRM/T-cell activation: **-0.57**
- EC endothelial inflammation: **+0.06**

Interpretation: GSE238242 strengthens biological interpretability of the spatial scores by linking them to fibroblast matrix, cardiomyocyte electrical stress, myeloid complement, lymphoid TRM/T-cell and endothelial inflammatory states. The AF-vs-SR single-nucleus contrasts should remain exploratory because the dataset contains three AF and four sinus-rhythm donors.

### Result 7: Refined cell-state modules project back to the spatial EAT-atrial interface.

The GSE238242-refined modules were scored in the original GSE261363 GeoMx ROI matrix and summarized as patient-level border-minus-distal effects.

EAT border-minus-distal refined effects:

- Refined cell-state substrate score: AF **+0.275**, SR **+0.130**, AF-over-SR **+0.145**.
- Fibroblast matrix: AF **+0.356**, SR **+0.216**, AF-over-SR **+0.140**.
- Myofibroblast activation: AF **+0.667**, SR **+0.400**, AF-over-SR **+0.266**.
- Cardiomyocyte electrical stress: AF **+0.259**, SR **+0.017**, AF-over-SR **+0.242**.
- Lymphoid TRM/T-cell activation: AF **+0.429**, SR **+0.035**, AF-over-SR **+0.394**.
- Macrophage complement: AF **+0.145**, SR **+0.265**, AF-over-SR **-0.120**.
- Adipocyte interface: AF **-0.664**, SR **-0.574**, AF-over-SR **-0.089**.

Spatial gene coverage in the GeoMx filtered matrix was strong for fibroblast, myofibroblast, cardiomyocyte, macrophage and adipocyte modules, but more limited for lymphoid TRM/T-cell (4/12 genes) and endothelial inflammatory modules (6/10 genes). This coverage limitation should be explicitly stated if the refined projection is used in the manuscript.

Interpretation: the refined projection closes the loop between single-nucleus cell-state support and the original spatial ROI data. It strengthens the claim that the AF EAT-atrial border signal is not only a curated-gene artefact, but it should still be framed as public-data spatial modelling rather than clinical prediction.

## Recommended Figure Structure

### Figure 1. AF spatial modelling framework.

Workflow showing public spatial data, ROI classification, three interpretable scores and the EAT-atrial border hypothesis.

Current file:

- `figures/Figure_1_af_spatial_model_workflow.png`

### Figure 2. Spatial ROI maps of arrhythmogenic niche score.

Displays GSE261363 ROI coordinates, tissue side, AF/SR outline and composite score.

Current file:

- `figures/Figure_2_gse261363_roi_niche_map.png`

### Figure 3. Patient-level score heatmap.

Shows rhythm, tissue side and region-level mean scores.

Current file:

- `figures/Figure_3_af_score_heatmap.png`

### Figure 4. Border enrichment effects.

Quantifies border-minus-distal deltas for fibrotic, immune-adipose and composite scores.

Current file:

- `figures/Figure_4_border_enrichment_effects.png`

### Figure 5. Robustness and sensitivity.

Shows primary AF EAT signal, leave-one-patient sensitivity and single-gene dropout stability.

Current file:

- `figures/Figure_5_af_model_robustness.png`

### Figure 6. CITE-seq immune-axis validation.

Shows paired EAT-versus-RAA RNA/ADT immune-module support from GSE263154.

Current file:

- `figures/Figure_6_gse263154_citeseq_immune_validation.png`

### Figure 7. AF single-nucleus cell-state refinement.

Shows GSE238242 single-nucleus mapping of the original spatial axes and refined cell-state modules.

Current file:

- `figures/Figure_7_gse238242_cell_state_refinement.png`

### Figure 8. Refined cell-state projection back to spatial ROIs.

Shows the GSE238242-derived refined modules scored in GSE261363 spatial ROIs, including refined EAT border-minus-distal effects and spatial ROI maps.

Current file:

- `figures/Figure_8_refined_cell_state_projection_to_spatial_rois.png`

## Claim Boundaries

Can say now:

- The EAT-atrial interface can be modelled as a spatial arrhythmogenic substrate.
- Public GeoMx data show positive AF EAT border enrichment for the composite arrhythmogenic niche score.
- Fibrotic and electrical-remodelling axes currently provide the clearest support.
- The within-AF EAT-border signal is robust to leave-one-patient and single-gene dropout sensitivity checks.

Should not overclaim yet:

- Do not call the model clinically predictive.
- Do not claim independent clinical validation.
- Do not make immune/TRM RNA biology the central causal result. GSE263154 now supports an EAT-skewed immune phenotype at ADT protein level, but RNA module directions are mixed and should be treated as cross-modality support rather than definitive mechanism.
- Do not claim AF is definitively higher than SR at the EAT border without noting the small discovery cohort and pairwise sensitivity.
- Do not use the GSE238242 AF/SR single-nucleus contrasts as definitive disease differential-expression evidence; use them as sample-level exploratory support for cell-state interpretation.
- Do not overstate the TRM/T-cell projection in GSE261363 without noting that only 4/12 refined TRM genes were present in the filtered GeoMx matrix.

## Most Realistic Article Positioning

Best current framing:

**Public-data discovery study / computational spatial biology model**

Best after single-cell validation:

**Cross-modality interpretable model of AF arrhythmogenic substrate**

Most realistic target journals after validation:

- `iScience`
- `Communications Biology`
- `Frontiers in Cardiovascular Medicine`
- `Journal of Translational Medicine`
- `Briefings in Bioinformatics`, if the model benchmark and reusable code are strengthened

## Immediate Next Task

Convert the upgraded analysis into a manuscript-ready package:

1. Decide whether Figure 7 and Figure 8 both remain main figures or whether Figure 8 becomes Extended Data depending on target journal length.
2. Add a Methods subsection for public-data single-nucleus refinement and spatial back-projection.
3. Write the Results section around: discovery spatial model, robustness, CITE-seq immune support, single-nucleus cell-state refinement, refined spatial back-projection.
4. Draft the AF manuscript as a public-data spatial modelling paper with cross-modality support, not as a clinical prediction paper.

## CITE-seq immune-axis validation upgrade

GSE263154 is added as an orthogonal public CITE-seq validation layer for the immune component of the EAT-atrial interface. The dataset should be framed as paired human EAT/RAA CD45+ immune-cell RNA plus ADT support for assay transferability, not as an AF-vs-SR clinical validation cohort.

| score_label | n_paired_donors | mean_EAT_minus_RAA | EAT_higher_n | RAA_higher_n |
| --- | --- | --- | --- | --- |
| ADT myeloid/macrophage | 2 | 1.475 | 2 | 0 |
| ADT TRM/T-cell | 2 | 0.419 | 2 | 0 |
| RNA immune-adipose border | 2 | -0.614 | 1 | 1 |
| RNA macrophage/myeloid | 2 | 0.071 | 1 | 1 |
| RNA TRM/T-cell | 2 | -1.022 | 0 | 2 |

Recommended manuscript use: place this as an Extended Data or late main-result validation figure after the GSE261363 spatial robustness analysis. The wording should emphasize conserved measurable immune-border architecture and avoid overclaiming AF-specific immune causality.
