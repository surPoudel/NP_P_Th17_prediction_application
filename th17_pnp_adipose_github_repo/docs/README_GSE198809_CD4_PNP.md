# GSE198809 CD4 adipose-tissue P/NP prediction pipeline

This adds a GSE198809-specific front end to your existing scANVI P-vs-NP model pipeline.

## Why this is different from GSE138266

GSE198809 provides useful processed objects as Seurat `.rds.gz` files. Your existing Python prepare script can read 10x MTX directories, 10x H5, H5AD, loom, and text matrices, but not Seurat RDS directly. Therefore this pipeline first converts `GSE198809_CD4.rds.gz` to a 10x-style RNA matrix, then builds `query_prepared.h5ad`, then runs the patched predictor.

Use the CD4 object first:

```text
GSE198809_CD4.rds.gz
```

Do not start with the 9-15 GB integrated objects unless you specifically need all cells.

## Files to copy into your pipeline folder

```text
02_seurat_rds_to_10x.R
03_build_query_h5ad_from_10x_metadata.py
run_gse198809_cd4_pipeline.sh
```

Keep your patched predictor in the same folder:

```text
05_predict_csf_ms_geo_scvi_batch_correct.py
```

## Recommended run

From inside your pipeline folder:

```bash
cd /research/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code/csf_ms_gse138266_pipeline
conda activate scvi-env
source ./fix_hpc_libstdcxx_env.sh 2>/dev/null || true
bash run_gse198809_cd4_pipeline.sh ..
```

From the parent analysis folder:

```bash
cd /research/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code
conda activate scvi-env
bash csf_ms_gse138266_pipeline/run_gse198809_cd4_pipeline.sh .
```

## What the wrapper does

1. Downloads only:

```text
GSE198809_CD4.rds.gz
GSE198809_metadata.csv.gz
```

2. Converts the CD4 Seurat object to:

```text
public_datasets/GSE198809/converted/CD4_10x/matrix.mtx.gz
public_datasets/GSE198809/converted/CD4_10x/barcodes.tsv.gz
public_datasets/GSE198809/converted/CD4_10x/features.tsv.gz
public_datasets/GSE198809/converted/CD4_10x/cell_metadata.tsv.gz
```

3. Builds:

```text
public_datasets/GSE198809/prepared_query_cd4/query_prepared.h5ad
```

4. Runs your patched predictor with:

```bash
--no-csf-only
--standard-thresholds
--probability-mode pnp_conditional
--cd161-mode flag
--cd4-mode off
```

This is important because GSE198809 is adipose tissue, not CSF. The CSF-only metadata filter and CSF-sensitive thresholds should not be used here.

## Main outputs

```text
scanvi_apply_gse198809_cd4_query_batch/csf_ms_calls.tsv
scanvi_apply_gse198809_cd4_query_batch/csf_ms_query_scored.h5ad
scanvi_apply_gse198809_cd4_query_batch/counts_by_sample.tsv
scanvi_apply_gse198809_cd4_query_batch/probability_quantiles.tsv
scanvi_apply_gse198809_cd4_query_batch/marker_by_call.tsv
scanvi_apply_gse198809_cd4_query_batch/umap_source_call.png
```

The output filenames still contain `csf_ms` because the predictor script name/output names are inherited from the earlier CSF pipeline. The content will be GSE198809 CD4 adipose cells when you use this wrapper.

## Useful reruns

Rerun only prediction after query preparation exists:

```bash
SKIP_DOWNLOAD=1 SKIP_CONVERT=1 SKIP_BUILD_H5AD=1 bash run_gse198809_cd4_pipeline.sh ..
```

Use a specific Seurat metadata column as the batch/sample label:

```bash
SAMPLE_COL=orig.ident bash run_gse198809_cd4_pipeline.sh ..
```

Use a shorter query adaptation for testing:

```bash
QUERY_MAX_EPOCHS=5 bash run_gse198809_cd4_pipeline.sh ..
```

Make CD4 transcript positivity a hard filter only if you really want it:

```bash
CD4_MODE=filter bash run_gse198809_cd4_pipeline.sh ..
```

Usually leave `CD4_MODE=off` because `GSE198809_CD4.rds.gz` should already be a CD4 object.


## Recommended two-environment run on the cluster

Do not activate the R/Seurat environment for the whole pipeline. Keep Python/scVI active, and point the wrapper to the separate Rscript:

```bash
cd /research/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code/csf_ms_gse138266_pipeline

conda activate scvi-env
export PYTHON=/home/spoudel1/.conda/envs/scvi-env/bin/python
export RSCRIPT=/home/spoudel1/.conda/envs/seurat-r/bin/Rscript

SKIP_DOWNLOAD=1 bash run_gse198809_cd4_pipeline.sh ..
```

The wrapper runs Python with the scVI/anndata environment, but runs the Seurat RDS conversion with `LD_PRELOAD` cleared and `LD_LIBRARY_PATH` pointed at the Seurat-R environment. This avoids errors where R accidentally loads `scvi-env/lib/libstdc++.so.6`, for example:

```text
version `CXXABI_1.3.15' not found
```

If conversion succeeds once, rerun downstream steps with:

```bash
SKIP_DOWNLOAD=1 SKIP_CONVERT=1 bash run_gse198809_cd4_pipeline.sh ..
```

## Troubleshooting

If R cannot load the RDS because Seurat is missing:

```r
install.packages("SeuratObject")
```

or load the module/environment on the cluster that has Seurat/SeuratObject installed.

If Python fails with `GLIBCXX_3.4.30 not found`, run:

```bash
source ./fix_hpc_libstdcxx_env.sh
```

then rerun the wrapper.

## Troubleshooting: `readRDS(con): unknown input format`

This error usually means the downloaded `GSE198809_CD4.rds.gz` is not a valid RDS stream. The most common causes are a partial download, a resumed/corrupted download, or an HTML/error page saved with the `.rds.gz` filename.

Check the file from the pipeline folder:

```bash
bash check_gse198809_rds_file.sh ../public_datasets/GSE198809/suppl/GSE198809_CD4.rds.gz
```

The CD4 object should be a large gzip file, about 268 MB on the GEO page. If the file is tiny, HTML, or `gzip -t` fails, remove it and redownload:

```bash
rm -f ../public_datasets/GSE198809/suppl/GSE198809_CD4.rds.gz
OVERWRITE_DOWNLOAD=1 SKIP_DOWNLOAD=0 bash run_gse198809_cd4_pipeline.sh ..
```

Use the RDSFIX converter if the file is valid gzip but `readRDS()` still fails:

```bash
cp 02_seurat_rds_to_10x_RDSFIX.R 02_seurat_rds_to_10x.R
SKIP_DOWNLOAD=1 bash run_gse198809_cd4_pipeline.sh ..
```
