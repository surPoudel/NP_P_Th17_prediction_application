# Code review and keep/remove decision list

This file flags which files are needed for the working GitHub repository and which files are optional or legacy. I did not change the analysis notebooks; I selected the latest working scripts as canonical in `pipeline/`.

## Production/canonical files to keep

These are required for the public-dataset and collaborator P/NP workflows.

| File | Keep? | Reason |
|---|---:|---|
| `pipeline/00_download_gse138266.py` | yes | Generic GEO downloader used by GSE138266 and GSE155960 wrappers. |
| `pipeline/01_prepare_csf_query_from_geo.py` | yes | Format-agnostic GEO-to-AnnData builder; required for GSE155960 CD45+ and CSF workflows. |
| `pipeline/02_seurat_rds_to_10x.R` | yes | Double-gzip-aware Seurat RDS converter required for GSE198809 CD4 object. |
| `pipeline/03_build_query_h5ad_from_10x_metadata.py` | yes | Builds `.h5ad` from converted GSE198809 10x-style matrix and metadata. |
| `pipeline/05_predict_csf_ms_geo_scvi_batch_correct.py` | yes | Canonical strict predictor with gene-alias alignment, low-overlap safety stop, CSF-safe marker modes, and adipose-safe options. |
| `pipeline/repair_ensembl_varnames_to_symbols.py` | yes | Required for GSE155960 because its query features are Ensembl IDs but the model expects symbols. |
| `pipeline/run_gse155960_cd45pos_pipeline.sh` | yes | Canonical GSE155960 wrapper with gene-symbol repair and CD45+ lean/obese sample selection. |
| `pipeline/run_gse155960_obesity_figures.sh` | yes | Produces lean-vs-obese P/NP summaries and figures from scored GSE155960 `.h5ad`. |
| `pipeline/analyze_gse155960_obesity_pnp.py` | yes | Main plotting/statistics engine for GSE155960 obesity analysis. |
| `pipeline/run_gse198809_cd4_pipeline.sh` | yes | Canonical GSE198809 CD4 wrapper using clean R subprocess and double-gzip-aware converter. |
| `pipeline/run_csf_ms_pipeline.sh` | yes | CSF GSE138266 wrapper. |
| `pipeline/fix_hpc_libstdcxx_env.sh` | yes | Required on your HPC to avoid `GLIBCXX`/`llvmlite`/`libstdc++` import failures. |
| `config/chosen_thresholds.json` | yes | Small threshold config; use the trained-analysis copy in production if it differs. |

## Useful utilities to keep

These are not required for every run but are useful for debugging or handoff.

| File | Keep? | Reason |
|---|---:|---|
| `pipeline/diagnose_query_gene_overlap.py` | optional keep | Debugs query/reference gene overlap before prediction. |
| `pipeline/check_gse198809_rds_file.sh` | optional keep | Checks whether downloaded GSE198809 RDS is valid/double-gzipped. |
| `pipeline/compare_public_adipose_pnp.py` | optional keep | Compares public adipose P/NP call tables. |
| `pipeline/fix_csf_pnp_calls.py` | optional keep | Post-hoc P/NP recaller used during debugging; not needed if using the patched predictor. |
| `notebooks/inspect_h5ad_metadata.ipynb` | optional keep | Useful metadata inspection notebook. |

## Manuscript notebooks to keep but not required for public wrappers

These are important for provenance and manuscript reproduction, but the public GEO wrappers do not call them directly.

```text
notebooks/01_preprocessing.ipynb
notebooks/02_annotation_preintegration.ipynb
notebooks/03_scvi_pretrain.ipynb
notebooks/04_scanvi_cd161_oof_reproducible.ipynb
notebooks/05_predict_collaborator_data_scvi_batch_correct.ipynb.ipynb
notebooks/06_DE_Pathogenicity_Workflow_stringent.ipynb
notebooks/07_data_sharing.ipynb
notebooks/08_postGSEA_plots_uniform_robust.ipynb
notebooks/09_interferon_IL17AF_plots.ipynb
notebooks/10_CD101_TIM4_plot.ipynb
```

Decision for you: keep these in GitHub for transparency, or move them to a private archive if they contain absolute paths or collaborator-sensitive metadata.

## Legacy/debug files kept out of the production path

These are in `legacy_optional/` only. They are not required for the current working pipelines.

| File | Recommendation | Reason |
|---|---|---|
| `02_seurat_rds_to_10x_original_single_gzip.R` | remove after confirming canonical converter works | Older converter failed on GSE198809 double-gzip RDS. |
| `02_seurat_rds_to_10x_RDSFIX.R` | remove or keep as historical | Superseded by canonical double-gzip converter. |
| `05_predict_csf_ms_geo_scvi_batch_correct_non_strict.py` | remove or archive | Does not enforce low gene-overlap safety stop. |
| `05_predict_csf_ms_geo_scvi_batch_correct_GENE_ALIAS_non_strict.py` | remove or archive | Superseded by strict gene-alias predictor. |
| `run_gse198809_cd4_pipeline_original.sh` | remove | Old wrapper could leak Python/scVI libraries into R subprocess. |
| `run_gse198809_cd4_pipeline_CLEAN_R.sh` | remove or archive | Superseded by double-gzip canonical wrapper. |
| `run_gse155960_cd45pos_pipeline_no_gene_repair.sh` | remove | Old wrapper produced only 7 overlapping genes for GSE155960. |
| `*.patch` | optional remove | Useful for history only; not required for reproducibility. |

## Files deliberately excluded from git

Do not commit these unless you use Git LFS and have permission to share them:

```text
*.h5ad
*.rds.gz
*.tar
*.zip
scanvi_deploy_artifacts/
scanvi_kfold_and_deploy*/
public_datasets/
scanvi_apply_*/
raw_adata*/
```

The `.gitignore` is configured to exclude these large artifacts.
