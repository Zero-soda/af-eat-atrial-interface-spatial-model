# Cross-atlas spatial transfer separates anatomical substrate from atrial fibrillation association

**Article type:** Article  
**Short title:** Cross-atlas spatial transfer in atrial fibrillation  
**Authors:** Lizhe Zhong1†, Jingwen Shi1,2†, Hongtao Liao1, Hai Deng1, Yuanhong Liang1, Jun Huang3, Yingjie Huang1, Yumei Xue1, Zili Liao1, Fangzhou Liu1, Weidong Lin1, Huiqiang Wei1, Shulin Wu1, Xianhong Fang1*, Wei Wei1*  
**Affiliations:** 1 Department of Cardiology, Guangdong Cardiovascular Institute, Guangdong Provincial People's Hospital (Guangdong Academy of Medical Sciences), Southern Medical University, Guangzhou 510080, China. 2 The Second School of Clinical Medicine, Southern Medical University, Guangzhou 510515, China. 3 Department of Geriatrics, Institute of Geriatrics, Guangdong Provincial People's Hospital (Guangdong Academy of Medical Sciences), Southern Medical University, Guangzhou 510080, China.  
**Equal contribution:** Lizhe Zhong and Jingwen Shi contributed equally as co-first authors.  
**Corresponding authors:** Xianhong Fang, PhD, and Wei Wei, PhD, Department of Cardiology, Guangdong Cardiovascular Institute, Guangdong Provincial People's Hospital, Guangdong Academy of Medical Sciences, 106 Zhongshan 2nd Road, Yuexiu District, Guangzhou 510080, China. Emails: drfangxh@163.com; vvsquare@163.com.  
**Telephone:** +86-13724893386.

## Abstract

Spatial studies of atrial fibrillation (AF) remain too small for conventional model training and can conflate anatomy with disease. We developed a leakage-resistant framework in which three equal-weight axes were frozen from independent left-atrial single-nucleus data before spatial analysis. In two non-diseased human cardiac Visium atlases, fibrotic-matrix, immune-interface and electrical-myocyte axes aligned with independent compartment references and showed positive spatial autocorrelation. We then applied the unchanged axes to 48 epicardial-adipose and atrial regions from four patients. AF atrial-border enrichment was directionally positive for all axes, whereas the adipose-side immune effect was not reproduced. Transfer to 242 atrial bulk samples and 12 epicardial-adipose samples showed cohort-dependent rather than universal AF associations. These findings separate anatomical portability from disease association and reposition the four-patient dataset as an AF application rather than a discovery source. This framework extracts bounded spatial hypotheses from scarce public cardiac tissue data without claiming clinical prediction or causality.

## Keywords

Atrial fibrillation; spatial transcriptomics; cross-atlas transfer; epicardial adipose tissue; pulmonary vein; single-nucleus RNA sequencing; interpretable module score; reproducibility

## Introduction

Atrial fibrillation (AF) is sustained by interactions among structural fibrosis, altered cardiomyocyte electrophysiology, inflammation, metabolism and autonomic signalling [1-4]. These processes are spatially organized: a transcriptional programme may be biologically relevant because it lies within atrial myocardium, a pulmonary-vein sleeve or an epicardial adipose tissue (EAT)-atrial transition rather than because it is globally increased in a tissue homogenate. Human spatial studies can reveal this organization, but current AF datasets are small and heterogeneous. Treating regions of interest as independent patients inflates certainty, while defining and testing signatures in the same small spatial cohort risks circularity.

The EAT-atrial interface is an important example. EAT is contiguous with the atrial surface, is associated with AF burden and recurrence, and can provide inflammatory and profibrotic signals to adjacent myocardium [5-11]. Vyas and colleagues combined spatial profiling with immune phenotyping to resolve tissue-resident memory T-cell states in human EAT and their modulation in AF [12]. More recently, Crepin and colleagues mapped epicardial macrophage compartments and established mechanistic roles for macrophage subsets in experimental atrial cardiomyopathy [13]. These studies make another descriptive report of an EAT immune hotspot insufficiently distinct. A useful secondary analysis must instead ask a different question: can interpretable substrate axes be defined without using the target spatial cohort, transferred across cardiac atlases, and then used to distinguish reproducible anatomy from tentative disease association?

Cross-atlas transfer provides a way to address this question. A module can first be frozen from an orthogonal dataset, evaluated against independent cell-compartment references in non-diseased spatial atlases, and only then applied to an AF cohort. This order prevents the disease spatial data from selecting its own features or weights. It also separates two hypotheses that are often merged: anatomical portability, meaning that a module tracks its expected cardiac compartment across sections and platforms, and disease portability, meaning that the same module differs between AF and sinus rhythm (SR). The former can be tested in normal-donor atlases; the latter requires independent disease cohorts.

Here, we implement this design using only public human data. Three axes were frozen from GSE238242 single-nucleus left-atrial profiles [14]: a fibrotic-matrix axis, an immune-interface axis and an electrical-myocyte axis. We evaluated them in left-atrial sections from the Human Cell Atlas heart study (E-MTAB-12975) [15] and in an independent left-atrial appendage and pulmonary-vein Visium atlas (GSE218539) [16]. Only after these tests did we apply the unchanged axes to the four-patient GeoMx EAT-atrial dataset GSE261363 [12]. Bulk atrial and EAT cohorts, paired CITE-seq and randomized controls were used to define what did and did not generalize. The central claim is therefore methodological and biological but deliberately bounded: independently frozen substrate axes retain cardiac spatial organization, whereas their AF associations are context dependent. We do not claim independent AF spatial replication, individual-level prediction or causality.

## Results

### A leakage-resistant cross-atlas evidence architecture

We designed the analysis so that GSE261363 could not determine the identity, direction or weight of the primary axes (Fig. 1). Candidate genes representing extracellular matrix, immune interface and cardiomyocyte electrical biology were evaluated only in GSE238242, which contains 11,986 left-atrial nuclei from seven donors (three AF and four SR) with public cell-type annotations [14]. Gene retention required detection in at least four donors and positive specificity for the prespecified target compartment. Genes were ranked by the difference between target and off-target sample-cell-type mean log1p counts per 10,000. The retained genes were then frozen with equal weights; rhythm labels were not used for selection.

This produced a 12-gene fibrotic-matrix axis (including DCN, COL1A2, FN1, LUM, COL3A1 and COL1A1), a 14-gene immune-interface axis (including CD163, CCL5, NKG7, TYROBP and complement genes) and an 11-gene electrical-myocyte axis (including RYR2, CACNA1C, TBX5, ATP2A2, SCN5A and GJA1). The complete ranked inventory and selection statistics are provided in Supplementary Data 1. No GSE261363, GSE218539 or E-MTAB-12975 expression value was used for feature selection, coefficient fitting or score reorientation.

The evidence architecture assigned distinct roles to each dataset. The two normal-donor Visium resources tested anatomical and cross-platform portability. GSE261363 tested whether the frozen axes mapped coherently onto a reported AF-versus-SR border/distal design. CTSN, GSE69890 and GSE135445 tested global disease association outside a spatial design. GSE263154 provided paired EAT-atrial immune assay context. Patients or donors, not spots, regions or cells, were the quantitative units for disease comparisons.

### Independent human cardiac atlases validate anatomical portability

We first scored the frozen axes in E-MTAB-12975, using four left-atrial Visium sections from three normal donors and 5,822 tissue spots [15] (Fig. 2). Scores were calculated as equal-weight means of gene-wise z-scores within each section. To avoid self-correlation, we compared each frozen axis with a non-overlapping anchor gene set and with cell2location abundances released by the source study.

The frozen axes aligned with their expected compartments in every section. The median section-level Spearman correlation was 0.761 between the fibrotic-matrix axis and fibroblast abundance, 0.589 between the immune-interface axis and immune-cell abundance, and 0.571 between the electrical-myocyte axis and atrial-cardiomyocyte abundance. All 12 target correlations were positive. Target-minus-maximum-off-target correlation, a conservative specificity measure, had median values of 0.220, 0.204 and 0.676 for the fibrotic, immune and electrical axes, respectively. Spatial autocorrelation was also consistently positive: median Moran's I was 0.370 for the fibrotic axis, 0.176 for the immune axis and 0.421 for the electrical axis, with positive values in all four sections.

We next transferred the unchanged axes to GSE218539, an independently generated Visium atlas of transplant-donor left-atrial appendage and pulmonary-vein sleeve tissue [16] (Fig. 3). The analysis included all 12 sections (2 left-atrial appendage and 10 pulmonary-vein sections) and 12,236 in-tissue spots. Median correlations with non-overlapping fibroblast, immune and cardiomyocyte anchors were 0.670, 0.435 and 0.489, respectively, and every target correlation was positive. Median target-minus-off-target specificity was 0.330 for the fibrotic axis, 0.060 for the immune axis and 0.558 for the electrical axis. Median Moran's I values were 0.559, 0.305 and 0.571, with positive spatial autocorrelation in all 12 sections for every axis. Thus, the strongest and most specific portability was observed for matrix and cardiomyocyte programmes, while immune localization was positive but less compartment specific. Because neither atlas was designed as an AF-versus-SR study, these results establish anatomical portability only.

### Frozen axes map to the AF atrial border without reproducing a universal adipose immune hotspot

We then applied the frozen axes to GSE261363, which contains 48 non-control GeoMx regions from four patients (two AF and two SR), sampled in triplicate from atrial appendage and EAT border and distal areas [12] (Fig. 4). All fibrotic and electrical genes were detected in the filtered GeoMx matrix; 9 of 14 immune genes were available. Expression was log-transformed and standardized gene-wise across regions. Region scores were visualized spatially, but border effects were calculated after aggregation within patient, tissue and area.

In atrial appendage, the AF mean border-minus-distal effect was positive for the electrical-myocyte (+0.330), fibrotic-matrix (+0.375) and immune-interface (+0.027) axes. Corresponding SR effects were +0.030, +0.132 and -0.092, yielding descriptive AF-minus-SR enhancements of +0.300, +0.242 and +0.119. Both AF patients showed positive atrial-border effects for the electrical and fibrotic axes.

The EAT side was less coherent. AF border-minus-distal effects were +0.273 for the electrical axis, +0.279 for the fibrotic axis and +0.060 for the immune axis. SR effects were +0.110, +0.206 and +0.206, respectively. Consequently, the immune EAT AF-minus-SR enhancement was negative (-0.146), and the fibrotic enhancement was small (+0.073). This finding is important for positioning the study relative to Vyas et al. [12]: the independently frozen model does not simply recreate their immune-centred interpretation. Instead, it identifies a more reproducible atrial-side matrix/electrical transition and treats the EAT immune direction as cohort dependent.

### Gene-omission and randomized controls bound the four-patient result

The signs of the atrial AF-minus-SR enhancements were retained in every single-gene omission for all three frozen axes (Fig. 5). Electrical effects also retained their signs in every EAT omission. Fibrotic EAT enhancement retained its positive sign in 83.3% of omissions, whereas the immune EAT effect remained negative in every omission. These checks show that the observed directions were not determined by one high-expression gene.

However, none of the six tissue-axis AF-minus-SR enhancements exceeded 1,000 expression-matched random gene-set controls at a conventional empirical threshold. Two-sided empirical values ranged from 0.355 to 0.811. Given only two patients per rhythm group, this is not evidence of absence; it is evidence that the disease contrasts cannot be declared specific. We therefore use GSE261363 to demonstrate coherent application of independently defined axes, not to estimate population AF effects or prediction performance.

### External disease cohorts show selective and heterogeneous transfer

We transferred the frozen axes without refitting to two independent left-atrial bulk RNA-seq cohorts: CTSN (31 AF and 31 SR) and GSE69890 (130 AF and 50 SR), totalling 242 samples (Fig. 6) [14,17]. In CTSN, AF was associated with higher fibrotic-matrix (Hedges' g=0.623, 95% confidence interval (CI) 0.113 to 1.133) and immune-interface scores (g=0.566, 95% CI 0.058 to 1.074). The electrical effect was negative and imprecise (g=-0.309, 95% CI -0.810 to 0.191). In GSE69890, all three effects were close to zero: g=-0.032 for fibrotic, +0.040 for immune and +0.046 for electrical.

Random-effects synthesis therefore did not identify a stable cross-cohort disease association. The pooled fibrotic estimate was g=0.265 (95% CI -0.375 to 0.905; I2=77.8%), the immune estimate was g=0.265 (95% CI -0.245 to 0.776; I2=65.8%), and the electrical estimate was g=-0.079 (95% CI -0.411 to 0.254; I2=26.4%). Expression-matched random controls supported specificity only for the CTSN fibrotic effect (empirical two-sided P=0.012).

Transfer to GSE135445, an EAT cohort with six persistent AF and six SR samples [18], was also non-confirmatory. Fibrotic and immune effects were negative and imprecise (g=-0.917 and -0.891), while the electrical effect was small and positive (g=0.193). These results reinforce the distinction between anatomical portability and disease portability. A module can reliably identify its expected cardiac compartment without being uniformly increased in AF across surgical cohorts, tissues and sampling conditions.

### Orthogonal immune profiling supports EAT identity but not a central causal claim

GSE263154 contains paired EAT and right-atrial-appendage CD45-positive immune-cell CITE-seq profiles from two donors [12,19]. Across 34,277 cells, antibody-derived myeloid/macrophage and tissue-resident T-cell scores were higher in EAT than paired atrial tissue, with mean EAT-minus-atrial differences of +1.475 and +0.419 and the same direction in both donors. RNA-level directions were mixed. We interpret this as support for an EAT-skewed immune compartment, not as independent AF confirmation or evidence that the frozen immune axis causes the border pattern.

Together, the analyses define a hierarchy of evidence. Matrix, immune and electrical axes are anatomically portable across independent spatial atlases. The four-patient AF application shows coherent atrial-border direction, strongest for matrix and electrical programmes. Global AF association varies across cohorts and tissues. The framework therefore preserves biologically useful spatial information while making the limits of disease inference explicit.

## Discussion

This study changes the analytical role of GSE261363. Rather than treating 48 regions from four patients as a discovery cohort, we define the primary axes in an independent single-nucleus resource, validate their anatomy in two independent Visium atlases, and only then apply them to the AF spatial design. This ordering addresses the main novelty risk posed by close dependence on Vyas et al. [12]. The source paper discovered and characterized EAT tissue-resident memory T-cell populations. Our study tests a different proposition: whether independently frozen, equal-weight substrate axes retain spatial meaning across atlases and whether anatomical transfer should be separated from AF association.

The strongest result is cross-atlas anatomical portability. In E-MTAB-12975, each axis correlated with source-study cell2location abundance for its intended compartment, exceeded off-target correlations and showed positive Moran's I in every left-atrial section. In GSE218539, the same axes correlated with non-overlapping anchor modules across left-atrial and pulmonary-vein tissue generated by another laboratory. These results are not an AF validation, but they establish that the scores are not arbitrary summaries that work only in one GeoMx matrix. They also provide a reusable baseline for future AF spatial cohorts.

The disease results are intentionally more restrained. Independently frozen matrix and electrical axes showed positive atrial-border enrichment in both AF patients, but random gene-set controls did not support population-level specificity. The EAT immune axis did not show greater border enrichment in AF than SR. In external bulk cohorts, matrix and immune effects were detectable in CTSN but absent in GSE69890, producing substantial heterogeneity; the small EAT cohort showed opposite, imprecise directions. These differences may reflect tissue source, rhythm at sampling, surgical indication, ancestry, medication, disease duration and cell composition. They also demonstrate why global bulk association cannot substitute for spatial replication.

Recent work further narrows what can credibly be claimed. Crepin et al. combined human spatial data with mouse perturbation to establish macrophage functions in obesity-associated atrial cardiomyopathy [13]. We neither reproduce nor compete with that mechanistic evidence. Our contribution is an auditable computational design that can compare matrix, immune and electrical spatial states without retraining and can report failed transfer as part of the result. The non-replication of a universal immune EAT effect is therefore informative rather than inconvenient.

The framework has practical advantages for scarce-tissue research. Equal-weight modules remain interpretable, frozen feature selection prevents target-cohort leakage, non-overlapping anchors reduce tautological validation, within-section standardization limits batch dominance, and sample-level summaries avoid spot-level pseudoreplication. Normal atlases can test anatomy even when disease labels are unavailable. This does not solve the absence of a second public AF spatial cohort, but it uses available evidence for the questions it can answer.

Several limitations remain. First, this is a secondary analysis without new tissue, histology, electrophysiology or perturbation. Second, the AF spatial cohort contains four patients, so rhythm-group estimates are descriptive. Third, normal-donor atlases validate compartment localization rather than AF biology. Fourth, the frozen genes are selected from one single-nucleus cohort and are not a universal ontology of atrial substrate. Fifth, module scores combine cell abundance and cell state and cannot replace deconvolution with matched histology. Sixth, the bulk cohorts differ clinically and technically, and their heterogeneity prevents a general AF biomarker claim. Finally, the framework has not been evaluated for prospective patient-level prediction.

In conclusion, independently frozen cardiac substrate axes retain anatomical organization across human spatial atlases but show context-dependent AF associations. By repositioning the Vyas dataset as an application layer and exposing both positive and failed transfer, this study offers a more defensible computational contribution than a reanalysis centred on the original EAT immune finding. Future AF spatial cohorts with matched imaging, electrophysiology and clinical follow-up can test whether these axes predict local conduction abnormalities or ablation outcomes.

## Methods

### Study design

This was a secondary analysis of public, de-identified human transcriptomic datasets. The prespecified order was: module derivation in single-nucleus data; anatomical validation in two independent normal-donor spatial atlases; application to an AF/SR border-distal spatial cohort; and disease-association testing in independent bulk cohorts. No new participant recruitment, specimen collection or intervention was performed.

### Frozen module derivation

GSE238242 contains left-atrial-appendage single-nucleus multiome data from three AF and four SR donors [14]. RNA count matrices and public cell annotations were used. Counts were normalized as log1p counts per 10,000. Candidate pools represented fibroblast matrix, lymphoid-myeloid interface and cardiomyocyte electrical/calcium-handling biology. A gene was retained if detected in at least four donors and if its target-cell-type sample mean exceeded the mean across off-target cell types. Genes were ranked by this difference. The top retained genes were frozen as the fibrotic-matrix, immune-interface and electrical-myocyte axes. Scores were equal-weight means; AF/SR labels were not used for selection or weighting.

### E-MTAB-12975 spatial validation

Processed E-MTAB-12975 Human Cell Atlas heart data were obtained through the CELLxGENE release associated with the source study [15]. Four left-atrial sections from three normal donors were analysed, comprising 5,822 spots. Raw counts were normalized to log1p counts per 10,000. Each gene was z-scored within section and each frozen score was the equal-weight mean of available genes. Reference abundances were sums of source-study cell2location estimates for fibroblast, immune, atrial-cardiomyocyte or adipocyte populations. Non-overlapping anchor modules were also calculated. Section-level Spearman correlations, target-minus-maximum-off-target correlation and Moran's I using six nearest spatial neighbours were reported.

### GSE218539 spatial validation

GSE218539 comprises 12 Visium sections from eight unused transplant donors, including 2 left-atrial-appendage and 10 pulmonary-vein-sleeve sections [16]. Raw 10x HDF5 matrices and tissue-position files were downloaded from GEO. In-tissue spots were retained, normalized to log1p counts per 10,000 and standardized within section. Frozen axes and non-overlapping fibroblast, immune, cardiomyocyte and adipocyte anchor modules were calculated with equal weights. Section-level target-anchor correlations, specificity and six-neighbour Moran's I were summarized. These donors were not used for AF-versus-SR inference.

### GSE261363 AF spatial application

GSE261363 is a NanoString GeoMx Digital Spatial Profiling dataset of atrial appendage and adjacent EAT from two AF and two SR patients [12,20]. After exclusion of the technical control, 48 tissue regions remained. Metadata, coordinates and expression were read from the GEO series matrix and supplementary workbook. Expression from the filtered whole-transcriptome worksheet was log1p transformed and standardized gene-wise across regions. Frozen scores were calculated without feature replacement or reorientation. Regions were averaged within patient, tissue and border/distal area. Border enrichment was defined as the patient-level border-minus-distal score. No spot-level or region-level test was presented as a patient-level inference.

### Sensitivity and randomized controls

Single-gene omission repeated the complete score and border-effect calculation after removing each available gene. For random controls, 1,000 equal-size gene sets were sampled from detected genes after matching each frozen gene by mean-expression decile and processed through the same patient-level calculation. Two-sided empirical values used a plus-one correction. These values were interpreted as specificity diagnostics, not confirmatory P values.

### External bulk transfer

The CTSN and GSE69890 left-atrial cohorts contained 31 AF plus 31 SR samples and 130 AF plus 50 SR samples, respectively [14,17]. GSE135445 contained six persistent AF and six SR EAT samples [18]. Count matrices were normalized to log2 counts per million plus one; processed FPKM values were log2 transformed after adding one. Genes were standardized across samples within dataset and frozen scores were equal-weight means. AF-SR differences were summarized with Hedges' g and 95% CIs. CTSN regression included sex; GSE69890 regression included sex and ancestry; GSE135445 was unadjusted. Left-atrial cohort effects were combined with a DerSimonian-Laird random-effects model. Expression-matched random controls used 1,000 gene sets sampled within mean-expression deciles.

### Paired CITE-seq analysis

GSE263154 contains paired EAT and right-atrial-appendage CD45-positive immune cells from two donors [12,19]. RNA counts were normalized to log1p counts per 10,000 and antibody-derived tags to log1p counts per 1,000. Available markers were standardized across cells and averaged. Tissue differences were first summarized within donor; cells were not treated as independent participants.

### Statistics and reproducibility

Patients or donors were the primary units for disease and tissue contrasts. Spots, regions and cells retained spatial or cellular resolution but were not counted as independent clinical samples. Spearman correlation quantified cross-atlas compartment concordance. Moran's I quantified within-section spatial autocorrelation. Hedges' g, robust regression and random-effects synthesis were used for bulk cohorts. No sample-size calculation, randomization or blinding applied to this complete public-data analysis. All analyses, frozen definitions and processed source tables are versioned in the accompanying repository.

### Software

Analyses used Python 3.12 and R 4.4. Python packages included pandas, NumPy, h5py, openpyxl and SciPy-compatible rank calculations; external validation used data.table, dplyr, sandwich and lmtest. Figures were generated from source tables with a fixed publication-style workflow. Exact environments and executable scripts are archived with the code release.

## Data availability

GSE261363, GSE263154, GSE238242, GSE218539, GSE69890 and GSE135445 are available from the Gene Expression Omnibus. E-MTAB-12975 is available from BioStudies and CELLxGENE. The CTSN resource is available through the source study [14]. Processed scores, sample-level effects, sensitivity tables and panel-mapped Source Data generated here are available at https://github.com/Zero-soda/af-eat-atrial-interface-spatial-model and are archived under the project-level Zenodo DOI https://doi.org/10.5281/zenodo.21185969, which resolves to the latest versioned record. Third-party source files should be obtained from their original repositories.

## Code availability

All scripts for frozen-module derivation, spatial atlas transfer, GSE261363 application, bulk validation, controls and figure generation are available at https://github.com/Zero-soda/af-eat-atrial-interface-spatial-model and are archived under the project-level Zenodo DOI https://doi.org/10.5281/zenodo.21185969.

## Ethics statement

This study is a secondary computational analysis of public, de-identified datasets. Original studies obtained approvals and consent as reported in their publications and repositories. No new human participants, identifiable data, specimens or animal experiments were generated; additional institutional approval was therefore not required for this analysis.

## AI assistance disclosure

AI-assisted software supported manuscript drafting, code organization and figure-layout refinement under author supervision. The authors reviewed and verified the code, source data, outputs, citations and interpretation and take responsibility for the work.

## Funding

This work was supported by the General Program of the Natural Science Foundation of Guangdong Province (No. 2026A1515012788) awarded to W.W. The funder had no role in study design, analysis, interpretation, manuscript preparation or the decision to submit.

## Author contributions

L.Z., J.S., X.F. and W.W. conceived and designed the study. L.Z. and J.S. curated datasets, performed analyses, generated figures and drafted the manuscript. H.L., H.D., Y.L., J.H., Y.H., Y.X., Z.L., F.L., W.L., H.W. and S.W. contributed to interpretation and revision. X.F. and W.W. supervised the project. All authors reviewed and approved the manuscript.

## Competing interests

The authors declare no competing interests.

## Acknowledgements

The authors thank the investigators who generated and publicly deposited the datasets reused in this study.

## References

1. Brundel, B. J. J. M. et al. Atrial fibrillation. *Nature Reviews Disease Primers* **8**, 21 (2022). https://doi.org/10.1038/s41572-022-00347-9
2. Nattel, S. & Harada, M. Atrial remodeling and atrial fibrillation: recent advances and translational perspectives. *Journal of the American College of Cardiology* **63**, 2335-2345 (2014). https://doi.org/10.1016/j.jacc.2014.02.555
3. Wijffels, M. C. E. F., Kirchhof, C. J. H. J., Dorland, R. & Allessie, M. A. Atrial fibrillation begets atrial fibrillation. *Circulation* **92**, 1954-1968 (1995). https://doi.org/10.1161/01.CIR.92.7.1954
4. Nattel, S., Maguy, A., Le Bouter, S. & Yeh, Y.-H. Arrhythmogenic ion-channel remodeling in the heart. *Physiological Reviews* **87**, 425-456 (2007). https://doi.org/10.1152/physrev.00014.2006
5. Conte, M. et al. Epicardial adipose tissue and cardiac arrhythmias: focus on atrial fibrillation. *Frontiers in Cardiovascular Medicine* **9**, 932262 (2022). https://doi.org/10.3389/fcvm.2022.932262
6. Willar, B., Tran, N. Q. & Fitzgibbons, T. P. Epicardial adipocytes in the pathogenesis of atrial fibrillation. *Frontiers in Endocrinology* **14**, 1154824 (2023). https://doi.org/10.3389/fendo.2023.1154824
7. Anagnostopoulos, G. et al. Epicardial adipose tissue and atrial fibrillation recurrence following catheter ablation: a systematic review and meta-analysis. *Journal of Clinical Medicine* **12**, 6369 (2023). https://doi.org/10.3390/jcm12196369
8. Venteclef, N. et al. Human epicardial adipose tissue induces fibrosis of the atrial myocardium through the secretion of adipo-fibrokines. *European Heart Journal* **36**, 795-805a (2015). https://doi.org/10.1093/eurheartj/eht099
9. Haemers, P. et al. Atrial fibrillation is associated with fibrotic remodelling of adipose tissue in the subepicardium of human and sheep atria. *European Heart Journal* **38**, 53-61 (2017). https://doi.org/10.1093/eurheartj/ehv625
10. Mazurek, T. et al. Human epicardial adipose tissue is a source of inflammatory mediators. *Circulation* **108**, 2460-2466 (2003). https://doi.org/10.1161/01.CIR.0000099542.57313.C5
11. Ishii, Y. et al. Detection of fibrotic remodeling of epicardial adipose tissue in patients with atrial fibrillation. *Heart Rhythm O2* **2**, 311-323 (2021). https://doi.org/10.1016/j.hroo.2021.05.006
12. Vyas, V. et al. Tissue-resident memory T cells in epicardial adipose tissue comprise transcriptionally distinct subsets that are modulated in atrial fibrillation. *Nature Cardiovascular Research* **3**, 1067-1082 (2024). https://doi.org/10.1038/s44161-024-00532-x
13. Crepin, L. et al. Epicardial fat drives macrophage response in atrial cardiomyopathy. *Circulation Research* (2026). https://doi.org/10.1161/CIRCRESAHA.125.328051
14. Leblanc, F. J. A. et al. Single-nucleus multi-omics implicates androgen receptor signaling in cardiomyocytes and NR4A1 regulation in fibroblasts during atrial fibrillation. *Nature Cardiovascular Research* **4**, 433-444 (2025). https://doi.org/10.1038/s44161-025-00626-0
15. Kanemaru, K. et al. Spatially resolved multiomics of human cardiac niches. *Nature* **619**, 801-810 (2023). https://doi.org/10.1038/s41586-023-06311-1
16. Sun, H. et al. Spatial transcriptomics in the human left atrial appendage and pulmonary vein sleeve. *Cardiovascular Pathology* **81**, 107802 (2026). https://doi.org/10.1016/j.carpath.2025.107802
17. Hsu, J. et al. Genetic control of left atrial gene expression yields insights into the genetic susceptibility for atrial fibrillation. *Circulation: Genomic and Precision Medicine* **11**, e002107 (2018). https://doi.org/10.1161/CIRCGEN.118.002107
18. Zhao, L. et al. Analysis of long non-coding RNA and mRNA profiles in epicardial adipose tissue of patients with atrial fibrillation. *Biomedicine & Pharmacotherapy* **121**, 109634 (2020). https://doi.org/10.1016/j.biopha.2019.109634
19. Stoeckius, M. et al. Simultaneous epitope and transcriptome measurement in single cells. *Nature Methods* **14**, 865-868 (2017). https://doi.org/10.1038/nmeth.4380
20. Merritt, C. R. et al. Multiplex digital spatial profiling of proteins and RNA in fixed tissue. *Nature Biotechnology* **38**, 586-599 (2020). https://doi.org/10.1038/s41587-020-0472-9

## Figure legends

**Figure 1. Leakage-resistant cross-atlas study architecture.** Frozen axes are derived in GSE238242 without using spatial target data, validated anatomically in E-MTAB-12975 and GSE218539, applied to GSE261363, and tested for global AF association in independent bulk cohorts. Dataset roles and independent quantitative units are shown.

**Figure 2. Frozen axes align with source-study cell compartments in the Human Cell Atlas left atrium.** Panel a shows representative section-level maps for the three frozen axes. Panels b-d show target-reference Spearman correlation, target-minus-maximum-off-target correlation and six-neighbour Moran's I for four E-MTAB-12975 left-atrial sections from three donors. Dots represent sections and horizontal bars denote medians. Spots are spatial visualization units; no spot-level disease inference is performed.

**Figure 3. Cross-laboratory transfer to left-atrial appendage and pulmonary-vein Visium sections.** Panels a and b show representative left-atrial-appendage and pulmonary-vein sections scored with the unchanged axes. Panels c-e show target-anchor Spearman correlation, target-minus-maximum-off-target correlation and six-neighbour Moran's I across all 12 sections from eight donors. Dots represent sections and horizontal bars denote medians. The atlas tests anatomical portability and does not provide AF-versus-SR inference.

**Figure 4. Application of frozen axes to the GSE261363 AF border-distal design.** Panel a shows patient-stratum mean scores by tissue and area. Panels b and c show individual patient border-minus-distal effects and rhythm-group means for atrial appendage and EAT, respectively. Panel d shows descriptive AF-minus-SR border-enhancement estimates. The analysis contains two AF and two SR patients; GeoMx regions are averaged within patient before quantitative comparison.

**Figure 5. Robustness and specificity controls for the four-patient application.** Panel a shows the range and median of AF-minus-SR border-enhancement estimates after each available gene is omitted; filled points show the complete-module estimate. Panel b compares observed estimates with means and 1.96 standard deviations from 1,000 expression-matched random gene sets and reports plus-one two-sided empirical values. Panel c shows frozen-gene coverage in the GeoMx matrix. Empirical values are specificity diagnostics rather than confirmatory inference.

**Figure 6. External disease-association transfer of frozen axes.** Panel a shows cohort-specific Hedges' g values and 95% confidence intervals for CTSN, GSE69890 and GSE135445 EAT, together with random-effects synthesis of the two left-atrial cohorts. Panel b isolates the left-atrial pooled estimates and I2 heterogeneity. Panel c reports two-sided empirical values from 1,000 expression-matched random modules. Module genes, equal weights and score direction were unchanged across cohorts.

## Supplementary figure legends

**Supplementary Figure 1. Per-section cross-atlas spatial maps.** Individual frozen-axis maps for every analysed E-MTAB-12975 and GSE218539 section.

**Supplementary Figure 2. Frozen-module derivation.** Candidate-gene donor coverage and target-minus-off-target cell-compartment expression in GSE238242. Coloured points denote retained frozen genes; grey points denote non-retained candidates.

**Supplementary Figure 3. Paired CITE-seq immune context.** Donor-level EAT-minus-right-atrial-appendage RNA and antibody-derived immune scores in GSE263154.

**Supplementary Figure 4. Complete leave-one-gene-out sensitivity.** Panels a-c show atrial-appendage AF-minus-SR border enhancement after omission of each frozen gene in GSE261363. Panels d-f show covariate-adjusted external cohort effects after omission of each available gene.
