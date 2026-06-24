# GSE155960 CD45-positive adipose P/NP prediction pipeline

This adds a GSE155960-specific front end to the same trained scANVI P-vs-NP model pipeline used for GSE198809.

## Why this dataset is useful

GSE155960 is a human adipose single-cell dataset with lean and obese donors. Each donor has CD45-negative and CD45-positive sorted libraries. For Th17 P/NP prediction, start with the CD45-positive libraries because they are immune-cell enriched.

CD45-positive samples from the GEO record:

```text
GSM4717158  CD45 positive lean donor 1
GSM4717159  CD45 positive lean donor 2
GSM4717160  CD45 positive lean donor 3
GSM4717161  CD45 positive obese donor 1
GSM4717162  CD45 positive obese donor 2
GSM4717163  CD45 positive obese donor 3
```

## Important interpretation note

Use this as a lean/obese adipose comparator. Do not call the obese group diabetic unless diabetes metadata confirms it. The GEO title/summary says lean and obese donors, not diabetic donors.

For a diabetic comparison, GSE198809 has diabetes/glucose-intolerance information, but it also has HIV/PWH context. A direct GSE155960-obese vs GSE198809-diabetic comparison is confounded by study, processing, sorting, and cohort differences. Use sample-level summaries/pseudobulk and interpret direct DE cautiously.

## Files needed in the pipeline folder

```text
00_download_gse138266.py
01_prepare_csf_query_from_geo.py
05_predict_csf_ms_geo_scvi_batch_correct.py
run_gse155960_cd45pos_pipeline.sh
```

The downloader is generic despite the old filename. It takes `--accession GSE155960` and downloads/extracts the GEO supplementary files.

## Recommended run

From inside your pipeline folder:

```bash
cd /research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code/csf_ms_gse138266_pipeline
conda activate scvi-env
source ./fix_hpc_libstdcxx_env.sh 2>/dev/null || true
bash run_gse155960_cd45pos_pipeline.sh ..
```

From the parent analysis folder:

```bash
cd /research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code
conda activate scvi-env
bash csf_ms_gse138266_pipeline/run_gse155960_cd45pos_pipeline.sh .
```

## What the wrapper does

1. Downloads and extracts GSE155960:

```text
public_datasets/GSE155960/suppl/GSE155960_RAW.tar
public_datasets/GSE155960/extracted/...
```

2. Prepares only CD45-positive libraries by default using this include regex:

```text
GSM4717158|GSM4717159|GSM4717160|GSM4717161|GSM4717162|GSM4717163|CD45[._ -]*(positive|pos)
```

3. Builds:

```text
public_datasets/GSE155960/prepared_query_cd45pos/query_prepared.h5ad
```

4. Runs the patched predictor with adipose-safe settings:

```bash
--no-csf-only
--standard-thresholds
--probability-mode pnp_conditional
--cd161-mode flag
--cd4-mode flag
```

`CD4` and `KLRB1/CD161` are marker flags by default, not hard filters. This avoids dropping cells because of single-cell transcript dropout.

## Main outputs

```text
scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_calls.tsv
scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_query_scored.h5ad
scanvi_apply_gse155960_cd45pos_query_batch/counts_by_sample.tsv
scanvi_apply_gse155960_cd45pos_query_batch/probability_quantiles.tsv
scanvi_apply_gse155960_cd45pos_query_batch/marker_by_call.tsv
scanvi_apply_gse155960_cd45pos_query_batch/umap_source_call.png
```

The output filenames still contain `csf_ms` because they are inherited from the original predictor script. The content will be GSE155960 CD45-positive adipose cells.

## Useful reruns

Rerun only prediction after query preparation exists:

```bash
SKIP_DOWNLOAD=1 SKIP_PREPARE=1 bash run_gse155960_cd45pos_pipeline.sh ..
```

Use all GSE155960 libraries, including CD45-negative cells:

```bash
PREP_PATH_INCLUDE_REGEX='GSM471715[2-9]|GSM471716[0-3]' bash run_gse155960_cd45pos_pipeline.sh ..
```

Use CD4 transcript positivity as a hard filter only for a sensitivity analysis:

```bash
SKIP_DOWNLOAD=1 SKIP_PREPARE=1 CD4_MODE=filter bash run_gse155960_cd45pos_pipeline.sh ..
```

## Recommended comparison strategy

1. Run P/NP prediction separately for GSE155960 CD45+ and GSE198809 CD4.
2. Summarize P-like fraction per sample/donor, not per cell.
3. Compare obese GSE155960 samples with diabetic GSE198809 samples only as a cross-study exploratory result.
4. For DE/pathway work, use pseudobulk per sample and include study as a blocking/covariate whenever both datasets are combined.
5. Prioritize within-study comparisons when possible.
