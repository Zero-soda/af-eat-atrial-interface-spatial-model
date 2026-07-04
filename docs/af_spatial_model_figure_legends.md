# Figure Legends: AF Spatial Substrate Model

## Figure 1. Interpretable spatial model for atrial fibrillation substrate.

Schematic workflow showing the public-data modelling strategy. GeoMx DSP spatial transcriptomic data from GSE261363 were analysed at the level of atrial appendage and epicardial adipose tissue regions of interest. ROIs were classified by rhythm status, tissue side and spatial region relative to the EAT-atrial interface. Curated gene modules were converted into three interpretable spatial scores: atrial fibrotic substrate score, immune-adipose border score and atrial electrical remodelling score. The mean of these three standardized axes was used as a composite arrhythmogenic niche score.

## Figure 2. Spatial ROI maps of arrhythmogenic niche score in GSE261363.

Spatial ROI maps showing the composite arrhythmogenic niche score across the two GeoMx slides. Each point represents one tissue ROI. Shape encodes tissue side, with circles representing atrial appendage and squares representing epicardial adipose tissue. Larger symbols indicate border ROIs and smaller symbols indicate distal ROIs. Outline colour encodes rhythm group, with red for atrial fibrillation and blue for sinus rhythm. Fill colour represents the composite arrhythmogenic niche score.

## Figure 3. Patient-level mean scores by rhythm, tissue side and spatial region.

Heatmap of patient-level mean model scores across rhythm group, tissue side and spatial region. Values are calculated after averaging ROI triplicates within each patient-region-tissue stratum, so individual ROIs are not treated as independent clinical samples. Rows represent AF or sinus-rhythm samples stratified by atrial appendage versus epicardial adipose tissue and border versus distal spatial region. Columns represent the three biological axes and the composite arrhythmogenic niche score.

## Figure 4. Border enrichment effects in atrial fibrillation and sinus-rhythm patients.

Patient-level border enrichment analysis. Delta values represent border-minus-distal score differences within the same tissue side and rhythm group. Positive values indicate border enrichment; negative values indicate distal enrichment. The figure summarizes fibrotic substrate, immune-adipose border and composite arrhythmogenic niche score effects in atrial appendage and epicardial adipose tissue compartments. The analysis uses patient-level means as the quantitative unit.

## Figure 5. Robustness of the AF spatial substrate model.

Robustness and sensitivity analysis of the AF EAT-border signal. The primary signal panel reports the AF and sinus-rhythm EAT border-minus-distal composite score deltas and the AF-over-SR enhancement estimate. The leave-one-patient panel shows AF EAT border enrichment after holding out each patient. The single-gene dropout panel shows the fraction of gene-dropout tests preserving positive AF EAT border enrichment for each model axis and the composite arrhythmogenic niche score.

## Figure 6. Orthogonal CITE-seq validation of the EAT-atrial immune interface.

External validation using paired human epicardial adipose tissue and right atrial appendage CD45+ immune-cell CITE-seq data from GSE263154. The analysis includes two paired donors and 34,277 profiled immune cells. Panel a summarizes the paired EAT-versus-RAA validation design and target-marker coverage. Panels b and c show donor-level EAT-minus-RAA module-score deltas for RNA and ADT protein modules, respectively; points represent individual donors and black bars indicate the donor mean. Panel d shows sample-level z-scored RNA and ADT module architecture. Panel e summarizes productive TCR clonotype counts from matched VDJ annotations. This dataset is used as orthogonal assay support for the immune component of the EAT-atrial interface, not as an independent AF-versus-sinus-rhythm validation cohort.

## Figure 7. AF single-nucleus cell-state refinement of spatial model axes.

Orthogonal cell-state refinement using public left atrial appendage single-nucleus RNA profiles from GSE238242. The analysis includes 11,986 nuclei from seven donors, including three atrial fibrillation and four sinus-rhythm samples. Panel a summarizes the dataset, rhythm distribution and cell-type composition. Panel b shows cell-type mean z-scored values for the original spatial model axes, demonstrating enrichment of the fibrotic substrate score in fibroblasts, immune-adipose border score in lymphoid and myeloid compartments, and electrical-remodelling score in cardiomyocytes. Panel c shows refined cell-state modules, including fibroblast matrix, myofibroblast activation, cardiomyocyte electrical stress, macrophage complement, tissue-resident T-cell activation, endothelial inflammation and adipocyte interface states. Panel d reports exploratory AF-minus-SR sample-level cell-type contrasts for selected modules. Panel e summarizes the refined biological interpretation linking the spatial scores to atrial collagen-scar substrate, inflammatory epicardial interface and cardiomyocyte conduction/calcium-handling axes. This dataset is used to strengthen cell-state interpretability rather than to claim definitive clinical validation.

## Figure 8. Projection of refined cell-state modules back to GSE261363 spatial ROIs.

Spatial back-projection of the GSE238242-refined modules into the original GSE261363 GeoMx ROI matrix. Panel a summarizes the refinement loop from single-nucleus cell-state module definition to spatial ROI scoring and patient-level border contrast. Panel b shows patient-level mean scores by rhythm, tissue side and spatial region for fibroblast matrix, myofibroblast activation, cardiomyocyte electrical stress, macrophage complement, TRM/T-cell activation, endothelial inflammation, adipocyte interface and the refined cell-state substrate composite. Panel c quantifies EAT border-minus-distal effects for AF and sinus-rhythm samples. Refined substrate score was enriched at the EAT border in both groups, with a larger AF mean delta (+0.275) than sinus rhythm (+0.130). Panel d maps the refined substrate score across spatial ROIs on the two GeoMx slides. The refined projection is used as an interpretability bridge between the single-nucleus validation layer and the original spatial border model.
