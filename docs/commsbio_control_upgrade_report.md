# Communications Biology Control Upgrade

## Analysis Added

This upgrade adds three specificity controls to the public-data AF spatial model:

1. 1,000 size-matched random composite signatures drawn from detected non-signature genes.
2. A housekeeping-gene negative-control module scored with the same z-score pipeline.
3. 1,000 within-patient EAT border/distal label permutations.

## Key Results

- Observed AF EAT composite border-minus-distal delta: +0.273
- Housekeeping AF EAT border-minus-distal delta: -0.553
- Random-control empirical exceedance for AF EAT border delta: 0.051
- Border-label permutation empirical exceedance for AF EAT border delta: 0.095
- Observed AF-over-SR EAT enhancement: +0.105
- Random-control empirical exceedance for enhancement: 0.576
- Border-label permutation empirical exceedance for enhancement: 0.344

## Communications Biology Positioning

These controls strengthen the claim that the AF EAT border-enrichment signal is not reproduced by arbitrary gene sets or random spatial relabelling. By contrast, the AF-over-SR enhancement estimate remains exploratory because it does not exceed the random-control background. Because the cohort remains small, all empirical exceedance values should be framed as control analyses rather than definitive inferential p values.

## New Files

- `results/gse261363_random_signature_control.tsv`
- `results/gse261363_spatial_label_permutation_control.tsv`
- `results/gse261363_negative_control_summary.tsv`
- `results/gse261363_control_analysis_summary.tsv`
- `figures/Supplementary_Figure_1_commsbio_control_analysis.*`
- `supplementary_tables/Supplementary_Table_1_dataset_inventory.tsv`
- `supplementary_tables/Supplementary_Table_2_signature_gene_inventory.tsv`
- `supplementary_tables/Supplementary_Table_3_control_analysis_summary.tsv`
