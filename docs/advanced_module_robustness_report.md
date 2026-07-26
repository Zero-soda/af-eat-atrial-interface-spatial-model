# Advanced module robustness analyses

## Rank-based spatial scoring

UCell-style Mann-Whitney rank scores used a maximum rank of 1500. Target-correlation direction was retained in 48/48 section-module comparisons, and Moran direction was retained in 48/48.

## Derivation-donor leave-one-out

Modules were reselected seven times after omitting one GSE238242 donor. Original-gene retention ranged from 92.9% to 100.0%. All 21 omission-module combinations had positive target correlations and Moran's I in all four HCA sections and all 12 GSE218539 sections.

## Multifeature-matched random controls

- electrical_myocyte_axis, AA: empirical two-sided P=0.313, BH q=0.793.
- electrical_myocyte_axis, EAT: empirical two-sided P=0.492, BH q=0.793.
- fibrotic_matrix_axis, AA: empirical two-sided P=0.451, BH q=0.793.
- fibrotic_matrix_axis, EAT: empirical two-sided P=0.793, BH q=0.793.
- immune_interface_axis, AA: empirical two-sided P=0.780, BH q=0.793.
- immune_interface_axis, EAT: empirical two-sided P=0.650, BH q=0.793.

Random modules were matched on mean-expression decile and detection-fraction quintile; among 12 candidate sets per iteration, the closest module-level mean pairwise Spearman correlation was retained. Exact correlation matching was not achieved, particularly for the cardiomyocyte/electrical module, so this is a correlation-proximity-constrained sensitivity analysis. These tests remain descriptive because GSE261363 contains four patients.