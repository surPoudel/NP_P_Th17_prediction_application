# Th17 Pathogenic vs Non-Pathogenic Prediction Pipeline

A two-part pipeline for:
1. **Building** a scANVI model to classify Th17 cells as pathogenic (P) or non-pathogenic (NP)
2. **Applying** the trained model to new datasets

## What is P vs NP?

- **P (Pathogenic)**: Pro-inflammatory Th17 cells expressing *IL17A*, *IFNG*, *CXCR3*, *CCR6*
- **NP (Non-Pathogenic)**: Regulatory Th17 cells expressing *IL10*, *CCR4*, *CCR10*

## Repository Structure

```
th17_pnp_adipose/
├── model_training/          # Part 1: Build the model
│   ├── notebooks/          # 01-10 notebooks for model training
│   └── README.md
│
├── model_application/      # Part 2: Apply the model
│   ├── pipeline/           # Scripts to apply model to new data
│   ├── config/             # Threshold configuration
│   ├── environment.yml     # Conda environment
│   ├── requirements.txt   # pip requirements
│   └── README.md
│
├── docs/                   # Usage documentation
├── figures/               # Manuscript figures
├── results/               # GSE155960 lean/obese summaries
└── tests/                 # Smoke tests
```

## Part 1: Model Training

See `model_training/README.md`

Run notebooks 01-04 to train the model:
- `01_preprocessing.ipynb` → QC and normalization
- `02_annotation_preintegration.ipynb` → Cell type annotation
- `03_scvi_pretrain.ipynb` → scVI pretraining
- `04_scanvi_cd161_oof_reproducible.ipynb` → scANVI training

Output: `scanvi_deploy_artifacts/scanvi_model_full/`

## Part 2: Model Application

See `model_application/README.md`

Apply to your own data:

```bash
conda activate scvi-env

python model_application/pipeline/05_predict_csf_ms_geo_scvi_batch_correct.py \
    --model-dir ./scanvi_deploy_artifacts/scanvi_model_full \
    --ad-ref ./scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad \
    --thr-json ./scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json \
    --query-h5ad ./your_data.h5ad \
    --outdir ./your_results \
    --standard-thresholds
```

Pre-built pipelines for public datasets:
- GSE155960 (adipose CD45+ lean/obese)
- GSE198809 (adipose CD4+)
- GSE138266 (CSF MS)

## Required External Artifacts

Place in your analysis root (not in git):

```
scanvi_deploy_artifacts/scanvi_model_full/     # From model_training
scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad
scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json
```

## Important Scientific Notes

- **Gene overlap**: GSE155960 requires Ensembl→symbol repair (~5,941/8,001 genes)
- **GSE198809**: Double-gzipped RDS — converter handles automatically
- **Interpretation**: Use donor/sample-level P fraction, not pooled cell counts:
  ```
  P_fraction = P_only / (P_only + NP_only)
  ```
- **Cross-study comparisons**: Exploratory only — tissue and cell enrichment differ

## Validation

All notebooks and scripts validated:
- ✅ Python syntax: `py_compile`
- ✅ Bash syntax: `bash -n`
- ✅ Notebook JSON parsing

## License

MIT License — see `LICENSE` file.

## Citation

If you use this pipeline, please cite the original manuscript.