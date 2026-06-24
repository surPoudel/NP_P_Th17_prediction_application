# Model Application

Apply the trained scANVI model to classify Th17 cells as **pathogenic (P)** or **non-pathogenic (NP)** in any scRNA-seq dataset.

## Quick Start: Apply to Your Own Data

### 1. Prerequisites

Place these files in your analysis root (outside git):

```
scanvi_deploy_artifacts/scanvi_model_full/     # Trained scANVI model
scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad   # Reference
scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json        # P/NP thresholds
```

### 2. Prepare Your Query Data

Your data must be an AnnData (`.h5ad`) with:
- Raw counts in `.X`
- Gene symbols as `var` names
- A `Sample` column in `.obs` for batch correction

```python
import scanpy as sc
adata = sc.read_h5ad("your_query.h5ad")
# Ensure gene names are symbols (e.g., "CD4", NOT Ensembl IDs)
```

### 3. Run Prediction

```bash
conda activate scvi-env
source ./pipeline/fix_hpc_libstdcxx_env.sh  # only on HPC

python pipeline/05_predict_csf_ms_geo_scvi_batch_correct.py \
    --model-dir ../scanvi_deploy_artifacts/scanvi_model_full \
    --ad-ref ../scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad \
    --thr-json ../scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json \
    --query-h5ad ./your_query.h5ad \
    --outdir ./your_results \
    --standard-thresholds  # for adipose/blood; use --csf-sensitive for CSF
```

### 4. Interpret Results

Output in `./your_results/`:
- `query_scored.h5ad` — AnnData with P/NP probabilities
- `calls.tsv` — Cell-level P/NP/ambiguous calls
- `counts_by_source.tsv` — Summary by sample

**Key metric**: Sample-level P fraction = `P_only / (P_only + NP_only)`

## Pre-built Pipelines

| Dataset | Tissue | Command |
|---------|--------|---------|
| GSE155960 | Adipose CD45+ | `bash pipeline/run_gse155960_cd45pos_pipeline.sh ..` |
| GSE198809 | Adipose CD4+ | `bash pipeline/run_gse198809_cd4_pipeline.sh ..` |
| GSE138266 | CSF MS | `bash pipeline/run_csf_ms_pipeline.sh ..` |

### GSE155960 Lean vs Obese

```bash
GENE_MAP_GTF=../gene_annotation/gencode.v44.annotation.gtf.gz \
  bash pipeline/run_gse155960_cd45pos_pipeline.sh ..

bash pipeline/run_gse155960_obesity_figures.sh ..
```

## Pipeline Scripts

| Script | Purpose |
|--------|---------|
| `05_predict_csf_ms_geo_scvi_batch_correct.py` | Core P/NP predictor |
| `repair_ensembl_varnames_to_symbols.py` | Convert Ensembl IDs to symbols |
| `01_prepare_csf_query_from_geo.py` | Build query from GEO |
| `02_seurat_rds_to_10x.R` | Convert Seurat RDS to 10x format |
| `03_build_query_h5ad_from_10x_metadata.py` | Build h5ad from 10x files |
| `run_gse155960_cd45pos_pipeline.sh` | GSE155960 wrapper |
| `run_gse198809_cd4_pipeline.sh` | GSE198809 wrapper |
| `run_csf_ms_pipeline.sh` | GSE138266 wrapper |

## Important Notes

- **GSE155960**: Uses Ensembl IDs → pipeline repairs to symbols (~5,941/8,001 genes overlap)
- **GSE198809**: Double-gzipped RDS → converter handles automatically
- **Cross-study comparisons**: Treat as exploratory (tissue/cell enrichment differs)
- **Interpretation**: Use donor/sample-level P fraction, not pooled cell counts