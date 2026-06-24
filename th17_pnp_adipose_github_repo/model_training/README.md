# Model Training

This directory contains the Jupyter notebooks for building and training the scANVI model that classifies Th17 cells as pathogenic (P) or non-pathogenic (NP).

## Notebook Workflow

| Notebook | Purpose |
|----------|---------|
| `01_preprocessing.ipynb` | Raw scRNA-seq data QC, filtering, and normalization |
| `02_annotation_preintegration.ipynb` | Cell type annotation before integration |
| `03_scvi_pretrain.ipynb` | scVI unsupervised pretraining |
| `04_scanvi_cd161_oof_reproducible.ipynb` | scANVI supervised training with CD161 OOF validation |
| `05_predict_collaborator_data_scvi_batch_correct.ipynb.ipynb` | Initial prediction on collaborator data |
| `05_predict_csf_ms_geo_scvi_batch_correct.ipynb` | CSF-specific prediction refinements |
| `05_predict_csf_public_data_scvi_batch_correct.ipynb` | Public CSF data prediction |
| `06_DE_Pathogenicity_Workflow_stringent.ipynb` | Differential expression for P vs NP |
| `07_data_sharing.ipynb` | Data preparation for sharing |
| `08_postGSEA_plots_uniform_robust.ipynb` | GSEA and post-GSEA visualization |
| `09_interferon_IL17AF_plots.ipynb` | IFN-γ/IL-17A/IL-17F expression plots |
| `10_CD101_TIM4_plot.ipynb` | CD101/TIM4 detailed plots |

## Output: Trained Model

After running notebooks 01-04, you will have:

```
scanvi_deploy_artifacts/scanvi_model_full/    # Trained scANVI model
scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad   # Reference
scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json        # P/NP thresholds
```

## Requirements

- Python 3.9+
- scanpy, scvi-tools, torch
- See `environment.yml` in the parent `model_application/` directory

## Running Notebooks

```bash
cd ..
conda activate scvi-env
jupyter notebook model_training/notebooks/
```

Run notebooks in order (01 → 04) to build the model. The remaining notebooks (05-10) are for analysis and visualization.

## Scientific Context

- **Training data**: Th17 cells from adipose tissue, blood, and tonsils
- **P (Pathogenic)**: *IL17A*, *IFNG*, *CXCR3*, *CCR6* expressing
- **NP (Non-Pathogenic)**: *IL10*, *CCR4*, *CCR10* expressing
- **Classification**: Sample-level P fraction = P_only / (P_only + NP_only)