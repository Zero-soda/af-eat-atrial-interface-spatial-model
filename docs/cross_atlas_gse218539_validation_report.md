# GSE218539 cross-platform spatial validation

GSE218539 is an independent Visium atlas of non-diseased human left atrial appendage and pulmonary-vein sleeve tissue. It tests whether frozen axes retain anatomical coherence across laboratories and tissue regions; it does not provide an AF-versus-SR comparison.

Analysed spots: 12,236 across 12 sections (2 LAA and 10 PV).

| Module | Median target-anchor r | Positive sections | Median specificity | Median Moran's I |
|---|---:|---:|---:|---:|
| electrical_myocyte_axis | 0.489 | 12/12 | 0.558 | 0.571 |
| fibrotic_matrix_axis | 0.670 | 12/12 | 0.330 | 0.559 |
| immune_interface_axis | 0.435 | 12/12 | 0.060 | 0.305 |

## Per-section gene coverage

- anchor, adipocyte_anchor: median 5/5 genes present.
- anchor, cardiomyocyte_anchor: median 5/5 genes present.
- anchor, fibroblast_anchor: median 5/5 genes present.
- anchor, immune_anchor: median 5/5 genes present.
- frozen_module, electrical_myocyte_axis: median 11/11 genes present.
- frozen_module, fibrotic_matrix_axis: median 12/12 genes present.
- frozen_module, immune_interface_axis: median 14/14 genes present.