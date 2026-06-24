# GSE155960 lean-vs-obese P/NP post-prediction figures

This is a post-prediction workflow. It does not rerun scANVI. It reads the existing GSE155960 output:

```text
scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_calls.tsv
scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_query_scored.h5ad
```

and maps the CD45+ samples to obesity groups:

```text
lean:  GSM4717158, GSM4717159, GSM4717160
obese: GSM4717161, GSM4717162, GSM4717163
```

The default analysis uses a single jointly adapted scANVI prediction and stratifies the calls afterward. This is preferred over rerunning the model separately for lean and obese, because separate query adaptation can shift the latent space and probability calibration.

## Files

```text
analyze_gse155960_obesity_pnp.py       # main post-prediction analysis script
run_gse155960_obesity_figures.sh       # wrapper with default project paths
GSE155960_obesity_PNP_figures.ipynb    # notebook version for inspection/figures
```

## Recommended run

From inside `csf_ms_gse138266_pipeline`:

```bash
cd /research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code/csf_ms_gse138266_pipeline

conda activate scvi-env
source ./fix_hpc_libstdcxx_env.sh 2>/dev/null || true

bash run_gse155960_obesity_figures.sh ..
```

From the parent analysis folder:

```bash
cd /research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code

conda activate scvi-env
bash csf_ms_gse138266_pipeline/run_gse155960_obesity_figures.sh .
```

## Outputs

Default output directory:

```text
gse155960_obesity_pnp_figures/
```

Key tables:

```text
calls_with_obesity_group.tsv.gz
counts_by_obesity_call.tsv
fractions_by_obesity_call.tsv
counts_fractions_by_sample_obesity.tsv
lean_vs_obese_sample_level_tests.tsv
gene_expression_by_sample_obesity_call.tsv
gene_expression_group_summary.tsv
analysis_settings.json
```

Figures:

```text
figures/stacked_counts_by_obesity.png/pdf
figures/stacked_fractions_by_obesity.png/pdf
figures/stacked_fractions_by_sample.png/pdf
figures/sample_level_P_fraction_all_by_obesity.png/pdf
figures/sample_level_P_fraction_called_by_obesity.png/pdf
figures/scatter_P_vs_NP_probability_by_obesity.png/pdf
figures/umap_by_obesity.png/pdf
figures/umap_by_pnp_call.png/pdf
figures/target_gene_expression_heatmap_by_obesity_call.png/pdf
```

## Optional split h5ad files

To write separate lean and obese scored h5ad files:

```bash
WRITE_SPLIT_H5AD=1 bash run_gse155960_obesity_figures.sh ..
```

This writes:

```text
gse155960_obesity_pnp_figures/gse155960_lean_scored_pnp.h5ad
gse155960_obesity_pnp_figures/gse155960_obese_scored_pnp.h5ad
```

## Main interpretation metric

Use sample-level fractions rather than pooled cell counts:

```text
P_fraction_called = P_only / (P_only + NP_only)
```

Each donor/sample contributes one point. Pooled cell counts are useful for overview but can be dominated by samples with more captured cells.
