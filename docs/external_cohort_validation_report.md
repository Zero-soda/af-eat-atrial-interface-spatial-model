# External cohort validation report

## Design

The four-patient GeoMx cohort remains the only spatial discovery dataset. To reduce dependence on that small cohort without overstating replication, the three prespecified modules were transferred without refitting to two independent left-atrial bulk RNA-seq cohorts (CTSN and GSE69890; 161 AF and 81 SR samples in total) and an independent EAT RNA-seq cohort (GSE135445; 6 persistent AF and 6 SR samples). Gene-wise z scores were averaged within each module. Primary external contrasts used sample-level Hedges' g and HC3-robust regression adjusted for sex, and for sex plus ancestry group in GSE69890.

## Results

- CTSN, Electrical remodelling: n=31 AF/31 SR, Hedges' g -0.29 (95% CI -0.79 to 0.21), adjusted beta -0.10, HC3 P=0.3713.
- CTSN, Fibrotic substrate: n=31 AF/31 SR, Hedges' g 0.52 (95% CI 0.01 to 1.02), adjusted beta 0.36, HC3 P=0.06945.
- CTSN, Immune-adipose border: n=31 AF/31 SR, Hedges' g 0.54 (95% CI 0.03 to 1.05), adjusted beta 0.40, HC3 P=0.04877.
- GSE69890, Electrical remodelling: n=130 AF/50 SR, Hedges' g -0.10 (95% CI -0.43 to 0.22), adjusted beta -0.02, HC3 P=0.8077.
- GSE69890, Fibrotic substrate: n=130 AF/50 SR, Hedges' g -0.12 (95% CI -0.45 to 0.21), adjusted beta -0.03, HC3 P=0.7854.
- GSE69890, Immune-adipose border: n=130 AF/50 SR, Hedges' g 0.21 (95% CI -0.12 to 0.53), adjusted beta 0.18, HC3 P=0.08697.
- GSE135445_EAT, Electrical remodelling: n=6 AF/6 SR, Hedges' g 0.31 (95% CI -0.83 to 1.44), adjusted beta 0.10, HC3 P=0.6124.
- GSE135445_EAT, Fibrotic substrate: n=6 AF/6 SR, Hedges' g -0.96 (95% CI -2.16 to 0.25), adjusted beta -0.42, HC3 P=0.1327.
- GSE135445_EAT, Immune-adipose border: n=6 AF/6 SR, Hedges' g -0.61 (95% CI -1.77 to 0.56), adjusted beta -0.37, HC3 P=0.3238.

## Two-cohort left-atrial meta-analysis

- Electrical remodelling: random-effects g -0.16 (95% CI -0.43 to 0.12), I2 0.0%, Q-test P=0.5466.
- Fibrotic substrate: random-effects g 0.17 (95% CI -0.46 to 0.79), I2 76.9%, Q-test P=0.03764.
- Immune-adipose border: random-effects g 0.31 (95% CI 0.01 to 0.62), I2 13.6%, Q-test P=0.282.

## Robustness

- Leave-one-gene-out direction fractions: CTSN/Electrical remodelling 0% positive and 100% negative; CTSN/Fibrotic substrate 100% positive and 0% negative; CTSN/Immune-adipose border 100% positive and 0% negative; GSE135445_EAT/Electrical remodelling 90% positive and 10% negative; GSE135445_EAT/Fibrotic substrate 0% positive and 100% negative; GSE135445_EAT/Immune-adipose border 0% positive and 100% negative; GSE69890/Electrical remodelling 24% positive and 76% negative; GSE69890/Fibrotic substrate 6% positive and 94% negative; GSE69890/Immune-adipose border 100% positive and 0% negative.
- Expression-matched random-module controls used 1,000 iterations per dataset and module; empirical values are in external_validation_random_controls.tsv.

## Interpretation boundary

These cohorts test cross-platform and cross-compartment generalization of the molecular modules, not replication of border-versus-distal spatial topology. The topology claim therefore remains discovery-level, whereas module-level AF association is evaluated in substantially larger independent cohorts. GSE255612 additionally provides cell-type-specific support for ATRNL1 within the electrical-remodelling module in 18 AF and 16 control donors.

