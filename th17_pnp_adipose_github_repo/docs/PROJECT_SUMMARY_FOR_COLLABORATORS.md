# Project summary for collaborators

We use a trained scANVI model to project query scRNA-seq datasets into pathogenic-like (`P_only`) and non-pathogenic-like (`NP_only`) Th17 states. Public adipose datasets are used as contextual comparators for collaborator blood/tonsil and adipose analyses.

## Current public adipose interpretation

- GSE155960 CD45+ adipose has a measurable P-like minority in both lean and obese donors.
- Donor-level P fraction trends higher in lean than obese in GSE155960, but the dataset has only three donors per group.
- GSE198809 CD4 adipose is strongly NP-skewed in the CD4-only processed object.
- GSE198809 CD4-only output should not be treated as the full 91-person cohort because the HIV-negative diabetic group likely resides in a separate integrated/HIV-negative RDS object.

## Recommended endpoint

For the collaborator obese non-diabetic vs obese T2D study, use donor-level comparisons and pseudobulk DE/pathway analysis within P-like and NP-like compartments, with a focus on metabolic pathways such as fatty acid beta oxidation and carnitine/acyl-carnitine transport.
