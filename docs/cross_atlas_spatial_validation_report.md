# Independent spatial atlas validation

Frozen modules were defined from GSE238242 before interrogation of either independent Visium atlas or GSE261363. E-MTAB-12975 contributed four left-atrial sections from three normal donors with source-study compartment annotations and cell2location abundance estimates.

Analysed spots: 5,822 across 4 sections and 3 donors.

## Target-compartment concordance

| Module | Median target r | Positive sections | Median target-minus-off-target |
|---|---:|---:|---:|
| electrical_myocyte_axis | 0.571 | 4/4 | 0.676 |
| fibrotic_matrix_axis | 0.761 | 4/4 | 0.220 |
| immune_interface_axis | 0.589 | 4/4 | 0.204 |

## Spatial autocorrelation

| Module | Median Moran's I | Positive sections |
|---|---:|---:|
| electrical_myocyte_axis | 0.421 | 4/4 |
| fibrotic_matrix_axis | 0.370 | 4/4 |
| immune_interface_axis | 0.176 | 4/4 |

The normal-donor atlas tests anatomical and cross-platform portability, not AF-versus-sinus-rhythm disease association.

## Gene coverage

| Score | Present/requested | Missing genes |
|---|---:|---|
| electrical_myocyte_axis | 11/11 | None |
| fibrotic_matrix_axis | 12/12 | None |
| immune_interface_axis | 14/14 | None |
| fibroblast_anchor | 5/5 | None |
| immune_anchor | 5/5 | None |
| cardiomyocyte_anchor | 5/5 | None |
| adipocyte_anchor | 5/5 | None |