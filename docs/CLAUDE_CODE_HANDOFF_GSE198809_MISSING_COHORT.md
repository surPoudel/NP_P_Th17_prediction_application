# Claude Code handoff: adipose Th17 P/NP pipeline and missing GSE198809 cohort

You are working in this project folder on the cluster:

```bash
/research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code/csf_ms_gse138266_pipeline
```

The parent analysis root is:

```bash
/research_jude/rgs01_jude/groups/greengrp/home/spoudel1/GreenLab_Projects/Doug/Collaboration/Analysis/Finalized_manuscript_code
```

## Goal

Use the existing scANVI P-vs-NP Th17 model pipeline to analyze adipose transcriptomics and answer why the current GSE198809 `.h5ad` appears to be missing the HIV-negative diabetic cohort.

The expected GSE198809 individual-level breakdown is:

```text
HIV+ non-diabetic:      20 individuals
HIV+ prediabetic:       19 individuals
HIV+ diabetic:          20 individuals
HIV-negative diabetic:  32 individuals
Total:                  91 individuals
```

The current generated GSE198809 h5ad appears to contain only the cells present in `GSE198809_CD4.rds.gz`, and likely not the full 91-person cohort. Determine this definitively from metadata and fix the pipeline if needed.

## Existing files to inspect

Core prediction/pipeline code:

```text
05_predict_csf_ms_geo_scvi_batch_correct.py
run_gse198809_cd4_pipeline.sh
02_seurat_rds_to_10x.R
03_build_query_h5ad_from_10x_metadata.py
run_gse155960_cd45pos_pipeline.sh
repair_ensembl_varnames_to_symbols.py
compare_public_adipose_pnp.py
inspect_h5ad_metadata.ipynb
fix_hpc_libstdcxx_env.sh
```

Public dataset docs:

```text
README_GSE198809_CD4_PNP.md
README_GSE155960_CD45pos_PNP.md
```

Current output locations:

```text
../public_datasets/GSE198809/prepared_query_cd4/query_prepared.h5ad
../scanvi_apply_gse198809_cd4_query_batch/csf_ms_calls.tsv
../scanvi_apply_gse198809_cd4_query_batch/csf_ms_query_scored.h5ad

../public_datasets/GSE155960/prepared_query_cd45pos/query_prepared_gene_symbols.h5ad
../scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_calls.tsv
../scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_query_scored.h5ad
```

## Environment setup

Use Python from `scvi-env` and Rscript from `seurat-r`. Do not activate `seurat-r` for the entire pipeline.

```bash
conda activate scvi-env
export PYTHON=/home/spoudel1/.conda/envs/scvi-env/bin/python
export RSCRIPT=/home/spoudel1/.conda/envs/seurat-r/bin/Rscript
source ./fix_hpc_libstdcxx_env.sh 2>/dev/null || true
```

For R/Seurat subprocesses, clear Python/scVI library variables so R does not load the wrong `libstdc++`:

```bash
env -u LD_PRELOAD \
  CONDA_PREFIX=/home/spoudel1/.conda/envs/seurat-r \
  LD_LIBRARY_PATH=/home/spoudel1/.conda/envs/seurat-r/lib \
  PATH=/home/spoudel1/.conda/envs/seurat-r/bin:$PATH \
  /home/spoudel1/.conda/envs/seurat-r/bin/Rscript <script.R>
```

## Known issues already fixed

1. Do not hard-filter on CD161/KLRB1 for adipose prediction. Use `--cd161-mode flag`.
2. Do not use CSF-only filtering for adipose datasets. Use `--no-csf-only` and `--standard-thresholds`.
3. GSE198809 RDS was double-gzipped / unusual gzip-wrapped RDS. The converter now tries multiple RDS reading strategies and has worked.
4. GSE155960 originally had Ensembl gene IDs and only 7 model genes overlapped. It was repaired by converting Ensembl IDs to gene symbols. After repair, model overlap became 5,941 / 8,001, which is valid.
5. Do not trust any P/NP predictions with very low model-gene overlap. Use at least 1,000 overlap minimum, ideally several thousand.

## Current confirmed results

### GSE198809 current CD4 object

The current pipeline used only:

```text
GSE198809_CD4.rds.gz
```

It converted to:

```text
25,677 genes x 6,776 cells
```

Prepared h5ad:

```text
6,776 cells x 15,904 genes
```

Prediction overlap:

```text
5,178 / 8,001 model genes
```

P/NP calls:

```text
P_only          9
NP_only      6762
ambiguous       5
```

This is technically valid for that CD4 object, but probably not the full 91-person cohort.

### GSE155960 CD45+ object

After gene-symbol repair:

```text
49,436 cells
22,137 / 22,341 Ensembl-like genes mapped to symbols
5,941 / 8,001 model genes overlapped
```

P/NP calls:

```text
P_only        2868
NP_only      45595
ambiguous      973
```

## Questions to answer

1. Which individuals/cohorts are actually present in the current GSE198809 `query_prepared.h5ad` and `csf_ms_calls.tsv`?
2. Is the current h5ad missing the HIV-negative diabetic 32 individuals? If yes, prove this using metadata tables.
3. Which GSE198809 processed object contains the missing HIV-negative diabetic cells?
   - Check `GSE198809_Integrated_HIVneg.rds.gz` first.
   - Also check `GSE198809_Integrated.rds.gz`, `GSE198809_Lymphoid.rds.gz`, and `GSE198809_CD4.rds.gz` metadata if needed.
4. Build a corrected GSE198809 full-cohort or matched CD4/T-cell query h5ad that includes the relevant HIV-negative diabetic individuals.
5. Run P/NP prediction only after subsetting to appropriate CD4/T-cell/Th17-like cells. Do not project all stromal/myeloid/vascular/adipocyte cells into the P/NP model.
6. Summarize P/NP calls by donor and cohort:

```text
HIV+ non-diabetic
HIV+ prediabetic
HIV+ diabetic
HIV-negative diabetic
```

7. Compare public adipose datasets cautiously:

```text
GSE198809 = metabolic/diabetes/HIV adipose CD4 context
GSE155960 = lean/obese CD45+ adipose context
```

Do not claim a clean diabetic-vs-non-diabetic cross-study result unless metadata supports it. Prefer within-dataset donor-level comparisons.

## First commands to run

### Inspect GSE198809 h5ad metadata

```bash
$PYTHON - <<'PY'
import anndata as ad
from pathlib import Path

paths = [
    '../public_datasets/GSE198809/prepared_query_cd4/query_prepared.h5ad',
    '../scanvi_apply_gse198809_cd4_query_batch/csf_ms_query_scored.h5ad',
]

for p in paths:
    p = Path(p)
    print('\n===', p, '===')
    a = ad.read_h5ad(p, backed='r')
    obs = a.obs.copy()
    print('shape:', a.shape)
    print('obs columns:', list(obs.columns))
    for col in obs.columns:
        name = col.lower()
        if any(k in name for k in ['sample','orig','donor','patient','subject','hiv','diab','glucose','condition','group','status','diagnosis','celltype','cell_type','cluster']):
            print('\n--', col, '--')
            print(obs[col].astype(str).value_counts(dropna=False).head(50))
PY
```

### Inspect calls columns

```bash
head -1 ../scanvi_apply_gse198809_cd4_query_batch/csf_ms_calls.tsv | tr '\t' '\n' | nl
head -20 ../scanvi_apply_gse198809_cd4_query_batch/csf_ms_calls.tsv
cat ../scanvi_apply_gse198809_cd4_query_batch/counts_by_sample.tsv
```

### Inspect GSE198809 full metadata CSV

```bash
zcat ../public_datasets/GSE198809/suppl/GSE198809_metadata.csv.gz | head -5
$PYTHON - <<'PY'
import pandas as pd
p = '../public_datasets/GSE198809/suppl/GSE198809_metadata.csv.gz'
meta = pd.read_csv(p, compression='infer', low_memory=False)
print(meta.shape)
print(meta.columns.tolist())
for col in meta.columns:
    name = col.lower()
    if any(k in name for k in ['sample','orig','donor','patient','subject','hiv','diab','glucose','condition','group','status','diagnosis','celltype','cell_type','cluster']):
        print('\n--', col, '--')
        print(meta[col].astype(str).value_counts(dropna=False).head(50))
PY
```

## Add a Seurat metadata inspection script

Create `04_inspect_gse198809_seurat_metadata.R` if it does not exist. It should:

1. Load a Seurat RDS using the robust RDS reader logic from `02_seurat_rds_to_10x.R`.
2. Print object classes and assays.
3. Print number of cells/features.
4. Write `@meta.data` to TSV.gz.
5. For metadata columns containing these terms, print value counts:

```text
sample, orig, donor, patient, subject, HIV, hiv, diabetes, diabetic,
glucose, condition, group, status, diagnosis, celltype, cell_type, cluster,
annotation, seurat
```

Run it on:

```bash
../public_datasets/GSE198809/suppl/GSE198809_CD4.rds.gz
../public_datasets/GSE198809/suppl/GSE198809_Integrated_HIVneg.rds.gz
../public_datasets/GSE198809/suppl/GSE198809_Integrated.rds.gz
../public_datasets/GSE198809/suppl/GSE198809_Lymphoid.rds.gz
```

Download missing files only as needed. Do not immediately process the 15 GB object through scANVI; inspect metadata first.

## Likely fix strategy

If the HIV-negative diabetic individuals are in `GSE198809_Integrated_HIVneg.rds.gz`, then:

1. Add a new wrapper, e.g. `run_gse198809_full_or_hivneg_cd4_pipeline.sh`.
2. Download `GSE198809_Integrated_HIVneg.rds.gz` only if absent.
3. Convert only relevant CD4/T-cell cells from the Seurat object to 10x/h5ad.
   - Use metadata cell-type columns if available.
   - Prefer filtering to CD4/T cells before export, not after huge h5ad creation.
4. Preserve cohort/donor columns in `cell_metadata.tsv.gz`.
5. Build `query_prepared.h5ad`.
6. Apply scANVI with adipose-safe settings:

```bash
--no-csf-only \
--standard-thresholds \
--probability-mode pnp_conditional \
--cd161-mode flag \
--cd4-mode flag
```

7. Make summaries by cohort and donor.

## Required final output from Claude Code

Please produce:

1. A brief diagnosis: why the HIV-negative diabetic cohort is absent from the current h5ad.
2. A table showing which GSE198809 object contains which cohorts/donors.
3. The exact metadata columns that define HIV status and diabetes/glucose status.
4. A corrected script/wrapper to include the missing cohort, ideally after CD4/T-cell subsetting.
5. A donor-level P/NP summary table with columns:

```text
dataset
cohort
hiv_status
diabetes_status
donor_or_subject
n_cells
P_only
NP_only
ambiguous
P_fraction_all
P_fraction_called
```

6. A careful interpretation suitable for a collaborator meeting:
   - Do not claim pooled cells are independent.
   - Use donor-level fractions.
   - Clearly separate GSE198809 and GSE155960 because they differ in enrichment strategy and cohort context.

## Guardrails

- Do not use `--require-cd161` as a hard gate unless explicitly running a sensitivity analysis.
- Do not use CSF-sensitive settings for adipose datasets.
- Do not trust predictions with low gene overlap.
- Do not compare pooled cell counts across datasets as the primary biological result.
- Treat GSE155960 as lean/obese adipose public comparator, not confirmed diabetic/non-diabetic unless metadata shows diabetes status.
