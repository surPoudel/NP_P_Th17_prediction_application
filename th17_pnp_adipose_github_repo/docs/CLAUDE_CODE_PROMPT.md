# Claude Code prompt for repository review and GitHub upload

Copy/paste this into Claude Code from the repository root.

```text
You are working in the repository for a Th17 pathogenic vs non-pathogenic scRNA-seq project. The user wants the GitHub repository to be clean, runnable, and ready to upload without changing core analysis logic.

Tasks:

1. Inspect the full repository tree.
2. Do not rewrite scientific code unless there is a clear bug that prevents execution. If you propose a code change, first explain why and keep the original file backed up or unchanged.
3. Verify that the production path is:
   - pipeline/00_download_gse138266.py
   - pipeline/01_prepare_csf_query_from_geo.py
   - pipeline/02_seurat_rds_to_10x.R
   - pipeline/03_build_query_h5ad_from_10x_metadata.py
   - pipeline/05_predict_csf_ms_geo_scvi_batch_correct.py
   - pipeline/repair_ensembl_varnames_to_symbols.py
   - pipeline/run_gse155960_cd45pos_pipeline.sh
   - pipeline/run_gse155960_obesity_figures.sh
   - pipeline/run_gse198809_cd4_pipeline.sh
   - pipeline/run_csf_ms_pipeline.sh
4. Confirm that wrappers work from the `pipeline/` folder with the parent folder as the analysis root, for example:
   bash run_gse155960_cd45pos_pipeline.sh ..
5. Confirm that large files are excluded by `.gitignore`: `.h5ad`, `.rds.gz`, `.tar`, `.zip`, trained model dirs, `public_datasets/`, and `scanvi_apply_*/`.
6. Review `docs/CODE_REVIEW_AND_KEEP_OR_REMOVE.md` and decide whether any files in `legacy_optional/` should be deleted before the first public GitHub upload.
7. Validate syntax without running expensive model training:
   - python -m py_compile pipeline/*.py
   - bash -n pipeline/*.sh
   - parse all notebooks as JSON
   - if R is installed, run Rscript -e 'parse("pipeline/02_seurat_rds_to_10x.R")'
8. Update documentation only if paths or file names are wrong. Keep the scientific interpretation conservative.
9. Prepare a final checklist for GitHub upload:
   - git status
   - git add .
   - git commit -m "Initial Th17 PNP scRNA-seq pipeline release"
   - git remote add origin <repo-url>
   - git push -u origin main
10. Do not commit any private/collaborator data or large h5ad/model artifacts.

Important scientific notes:

- GSE155960 originally had only 7 model-gene overlaps because query genes were Ensembl IDs. The current production wrapper repairs Ensembl IDs to gene symbols before prediction; the expected overlap after repair is around 5,941 / 8,001 model genes.
- GSE198809 CD4 RDS is double-gzipped; the production converter handles that. The current CD4-only pipeline does not include the full 91-person cohort or the HIV-negative diabetic cohort unless extended to the integrated/HIV-negative RDS objects.
- Do not interpret pooled cell counts alone. Prioritize donor/sample-level P fraction: P_only / (P_only + NP_only).
- Cross-study comparisons are exploratory because tissue source and cell enrichment differ.
```
