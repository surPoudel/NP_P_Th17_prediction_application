# Th17 P/NP scRNA-seq project

This project predicts pathogenic-like and non-pathogenic-like Th17 states in public and collaborator single-cell RNA-seq datasets using a trained scANVI model.

## Main workflows

1. **Public adipose lean vs obese:** GSE155960 CD45+ adipose cells.
2. **Public adipose CD4/metabolic cohort:** GSE198809 CD4 adipose cells.
3. **Public CSF MS:** GSE138266 CSF transcriptomics.
4. **Collaborator data:** blood and tonsil projections plus downstream DE/GSEA notebooks.

## Selected results

### GSE155960 lean vs obese P-like fraction

![GSE155960 sample-level P fraction](../results/gse155960_obesity_pnp_figures/figures/sample_level_P_fraction_called_by_obesity.png)

### P/NP probability structure by obesity group

![GSE155960 probability scatter](../results/gse155960_obesity_pnp_figures/figures/scatter_P_vs_NP_probability_by_obesity.png)

### CD101 and TIMD4 expression

![CD101 TIMD4 expression](../figures/CD101_TIMD4_jitter_violin.png)

### Consistently up genes

![Consistently up heatmap](../figures/consistently_up_in_pathogenic_heatmap_6genes.png)

## Notes

- Interpret cell-state proportions at the donor/sample level, not only pooled cells.
- Cross-dataset comparisons are exploratory because tissue source, enrichment strategy, and cohort design differ.
- Large data and model artifacts are intentionally excluded from git.
