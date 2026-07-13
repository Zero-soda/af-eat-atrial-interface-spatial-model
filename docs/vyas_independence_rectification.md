# Rectification of dependence on the Vyas study

## Problem addressed

The previous manuscript used GSE261363 both to motivate the interface model and to generate its principal spatial result. Because GSE261363 was produced for the Vyas et al. study, that structure made the manuscript appear to be a quantitative restatement of the source paper.

## Revised evidence architecture

1. Module definition is independent of GSE261363. Candidate genes are retained and ranked only in the seven-donor GSE238242 single-nucleus dataset. AF/SR labels are not used for feature selection.
2. Weights are frozen before spatial transfer. Every retained gene receives equal weight; there is no target-cohort fitting or score reorientation.
3. Anatomical validity is tested before disease application. E-MTAB-12975 and GSE218539 independently test target-compartment concordance, off-target specificity and spatial autocorrelation.
4. GSE261363 is an application layer. It asks whether frozen axes map coherently onto the published border/distal design, with patients rather than regions as the quantitative units.
5. Disease portability is tested separately. CTSN, GSE69890 and GSE135445 test global AF association and are allowed to be non-confirmatory.

## Empirical consequences

- In E-MTAB-12975, median target correlations are 0.761 for fibrotic matrix, 0.589 for immune interface and 0.571 for electrical myocyte axes; all are positive in all four left-atrial sections.
- Across all 12 GSE218539 sections, median target-anchor correlations are 0.670 for fibrotic matrix, 0.435 for immune interface and 0.489 for electrical myocyte axes; all 36 target correlations are positive.
- In GSE261363, the strongest independently frozen effects occur on the atrial side for matrix and electrical axes. The EAT immune AF-minus-SR direction is negative, so the revised analysis does not simply recreate the immune-centred source-paper narrative.
- External bulk associations are heterogeneous. This prevents a universal AF biomarker claim but supports the paper's distinction between anatomical and disease portability.

## Defensible innovation statement

The innovation is not discovery of immune cells or fibrosis at the EAT-atrial interface. It is a leakage-resistant cross-atlas transfer design that freezes interpretable cardiac substrate axes outside the target spatial dataset, validates their anatomy in independent human spatial atlases and reports disease-transfer failure without re-optimizing the model.

## Remaining limitation

No second public AF-versus-SR spatial cohort with a comparable interface design was identified. The manuscript must therefore continue to state that independent AF spatial replication and clinical prediction have not been achieved.
