# Data and artifact policy

The repository contains code, documentation, selected static figures, and small summary tables only.

## Not included

Large or sensitive artifacts are not included:

- Raw 10x or GEO downloads.
- Seurat `.rds.gz` files.
- AnnData `.h5ad` files.
- Trained scVI/scANVI model directories.
- Full cell-level outputs unless they are small summary tables.

## Expected local analysis-root layout

Most wrappers expect to be run from `pipeline/` with the parent folder as the analysis root:

```text
Finalized_manuscript_code/
  scanvi_deploy_artifacts/scanvi_model_full/
  scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad
  scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json
  public_datasets/
  scanvi_apply_*/
  th17_pnp_adipose_project/
    pipeline/
```

Example:

```bash
cd Finalized_manuscript_code/th17_pnp_adipose_project/pipeline
bash run_gse155960_cd45pos_pipeline.sh ..
```

## Required annotation for GSE155960

GSE155960 uses Ensembl IDs, so provide a human GTF for gene-symbol repair:

```bash
mkdir -p ../gene_annotation
wget -O ../gene_annotation/gencode.v44.annotation.gtf.gz \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz
```

Then run:

```bash
GENE_MAP_GTF=../gene_annotation/gencode.v44.annotation.gtf.gz \
  bash run_gse155960_cd45pos_pipeline.sh ..
```
