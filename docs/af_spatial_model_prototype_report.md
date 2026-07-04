# AF Spatial Border Model Prototype

## Current Model

This prototype reframes the previous myocardial infarction border-zone idea for atrial fibrillation as an interpretable spatial model of the EAT-atrial appendage interface. The primary public discovery dataset is GSE261363, a GeoMx DSP dataset with atrial appendage and epicardial adipose tissue ROIs sampled at border and distal regions from two AF and two sinus-rhythm patients.

Primary score outputs:

- `atrial_fibrotic_substrate_score`
- `immune_adipose_border_score`
- `atrial_electrical_remodeling_score`
- `arrhythmogenic_niche_score`, the mean of the three standardized axes

## Immediate Result Readout

Patient-level border-minus-distal deltas for the composite score:

- AF AA: mean delta +0.166, direction all_positive.
- AF EAT: mean delta +0.273, direction all_positive.
- SR AA: mean delta +0.125, direction all_positive.
- SR EAT: mean delta +0.168, direction all_positive.

## Interpretation Guardrails

- This is a discovery prototype, not a clinical prediction model yet, because the spatial dataset has four patients.
- ROI-level maps are used for spatial visualization; patient-level means are the main statistical unit.
- The EAT-border inflammatory mechanism is biologically plausible and is now supported at ADT protein level by the paired GSE263154 CITE-seq upgrade, but RNA module directions remain mixed; the immune axis should therefore be used as supportive cross-modality evidence rather than the central causal claim.

## Next Required Step

Integrate SCP2489 or GSE238242 to refine cell-type-specific AF signatures, then project those signatures back onto GSE261363 spatial ROIs. This will convert the current public-data prototype into a stronger cross-modality AF substrate model.
