#!/usr/bin/env bash
set -euo pipefail

# GSE155960 adipose CD45-positive query pipeline for the trained P/NP scANVI model.
# It downloads/extracts GSE155960_RAW.tar, prepares only CD45+ samples by default,
# and runs the patched P-vs-NP predictor with CSF-specific behavior disabled.
#
# Usage from inside csf_ms_gse138266_pipeline:
#   bash run_gse155960_cd45pos_pipeline.sh ..
#
# Usage from the parent analysis folder:
#   bash csf_ms_gse138266_pipeline/run_gse155960_cd45pos_pipeline.sh .

is_true() {
  case "${1:-}" in
    1|true|TRUE|True|yes|YES|Yes|y|Y|on|ON|On) return 0 ;;
    *) return 1 ;;
  esac
}

run() {
  printf '+ '
  printf '%q ' "$@"
  printf '\n'
  "$@"
}

need_file() {
  if [[ ! -f "$1" ]]; then
    echo "[error] missing file: $1" >&2
    exit 1
  fi
}

need_dir() {
  if [[ ! -d "$1" ]]; then
    echo "[error] missing directory: $1" >&2
    exit 1
  fi
}

resolve_dir() {
  local d="$1"
  cd "$d" >/dev/null 2>&1 && pwd -P
}

looks_like_pipeline_dir() {
  local d="$1"
  [[ -f "$d/05_predict_csf_ms_geo_scvi_batch_correct.py" ]] && return 0
  [[ "$(basename "$d")" == "csf_ms_gse138266_pipeline" ]] && return 0
  return 1
}

looks_like_analysis_root() {
  local d="$1"
  [[ -d "$d/scanvi_deploy_artifacts" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy_reproducible" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy_with_artifacts" ]] && return 0
  [[ -f "$d/chosen_thresholds.json" ]] && return 0
  [[ -f "$d/adata_hvg_scanvi_scored.h5ad" ]] && return 0
  return 1
}

choose_analysis_root() {
  local requested="${1:-}"
  local script_dir="$2"
  local chosen parent cwd
  cwd="$(pwd -P)"

  if [[ -n "$requested" ]]; then
    chosen="$(resolve_dir "$requested")"
  elif [[ -n "${ANALYSIS_ROOT:-}" ]]; then
    chosen="$(resolve_dir "$ANALYSIS_ROOT")"
  else
    chosen="$cwd"
  fi

  if looks_like_pipeline_dir "$chosen"; then
    parent="$(resolve_dir "$chosen/..")"
    if looks_like_analysis_root "$parent" && ! is_true "${ALLOW_ANALYSIS_ROOT_INSIDE_PIPELINE:-0}"; then
      echo "[path] ANALYSIS_ROOT pointed at the pipeline/script folder: $chosen" >&2
      echo "[path] Using parent analysis folder instead: $parent" >&2
      printf '%s\n' "$parent"
      return 0
    fi
  fi

  if looks_like_analysis_root "$chosen"; then
    printf '%s\n' "$chosen"
    return 0
  fi

  for parent in "$chosen/.." "$script_dir/.." "$cwd/.."; do
    if [[ -d "$parent" ]]; then
      parent="$(resolve_dir "$parent")"
      if looks_like_analysis_root "$parent"; then
        printf '%s\n' "$parent"
        return 0
      fi
    fi
  done

  printf '%s\n' "$chosen"
}

first_existing_dir() {
  local c
  for c in "$@"; do
    if [[ -n "$c" && -d "$c" ]]; then
      printf '%s\n' "$c"
      return 0
    fi
  done
  return 1
}

first_existing_file() {
  local c
  for c in "$@"; do
    if [[ -n "$c" && -f "$c" ]]; then
      printf '%s\n' "$c"
      return 0
    fi
  done
  return 1
}

configure_python_runtime_libs() {
  if is_true "${DISABLE_CONDA_LIB_FIX:-0}"; then
    echo "[env] conda runtime library fix disabled"
    return 0
  fi

  local prefix stdcpp
  prefix="$($PYTHON -c 'import sys; print(sys.prefix)' 2>/dev/null || true)"
  if [[ -n "$prefix" && -d "$prefix/lib" ]]; then
    export CONDA_PREFIX="${CONDA_PREFIX:-$prefix}"
    case ":${LD_LIBRARY_PATH:-}:" in
      *":$prefix/lib:"*) ;;
      *) export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
    esac
    stdcpp="$prefix/lib/libstdc++.so.6"
    if [[ -f "$stdcpp" ]] && is_true "${PRELOAD_CONDA_LIBSTDCXX:-1}"; then
      case " ${LD_PRELOAD:-} " in
        *" $stdcpp "*) ;;
        *) export LD_PRELOAD="$stdcpp${LD_PRELOAD:+ $LD_PRELOAD}" ;;
      esac
    fi
    export PYTHONNOUSERSITE="${PYTHONNOUSERSITE:-1}"
    echo "[env] python=$PYTHON"
    echo "[env] python_prefix=$prefix"
    echo "[env] LD_LIBRARY_PATH first entry=${LD_LIBRARY_PATH%%:*}"
    echo "[env] LD_PRELOAD=${LD_PRELOAD:-}"
  fi
}

check_python_imports() {
  if ! is_true "${CHECK_PYTHON_IMPORTS:-1}"; then
    return 0
  fi
  echo "[env] Checking Python imports used by download/prepare/predict"
  "$PYTHON" - <<'PY_IMPORT_CHECK'
import os
import sys
print("[env-check] executable=", sys.executable)
print("[env-check] prefix=", sys.prefix)
print("[env-check] LD_LIBRARY_PATH first=", os.environ.get("LD_LIBRARY_PATH", "").split(":")[0])
print("[env-check] LD_PRELOAD=", os.environ.get("LD_PRELOAD", ""))
import anndata
import scanpy
import scvi
print("[env-check] anndata=", anndata.__version__)
print("[env-check] scanpy=", scanpy.__version__)
print("[env-check] scvi=", scvi.__version__)
PY_IMPORT_CHECK
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
ANALYSIS_ROOT="$(choose_analysis_root "${1:-}" "$SCRIPT_DIR")"

PYTHON="${PYTHON:-python}"
configure_python_runtime_libs

ACCESSION="${ACCESSION:-GSE155960}"
SOURCE_NAME="${SOURCE_NAME:-gse155960_adipose_cd45pos}"
GEO_DIR="${GEO_DIR:-${ANALYSIS_ROOT}/public_datasets/${ACCESSION}}"
PREP_DIR="${PREP_DIR:-${GEO_DIR}/prepared_query_cd45pos}"
QUERY_H5AD="${QUERY_H5AD:-${PREP_DIR}/query_prepared.h5ad}"
OUTDIR="${OUTDIR:-${ANALYSIS_ROOT}/scanvi_apply_gse155960_cd45pos_query_batch}"

DEFAULT_MODEL_DIR="${ANALYSIS_ROOT}/scanvi_deploy_artifacts/scanvi_model_full"
FALLBACK_MODEL_DIR="${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/scanvi_model_full"
MODEL_DIR="${MODEL_DIR:-}"
if [[ -z "$MODEL_DIR" ]]; then
  MODEL_DIR="$(first_existing_dir "$DEFAULT_MODEL_DIR" "$FALLBACK_MODEL_DIR" || true)"
  if [[ -z "$MODEL_DIR" ]]; then
    MODEL_DIR="$DEFAULT_MODEL_DIR"
  fi
fi

AD_REF="${AD_REF:-}"
if [[ -z "$AD_REF" ]]; then
  AD_REF="$(first_existing_file \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy/adata_hvg_scanvi_scored.h5ad" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_with_artifacts/adata_hvg_scanvi_scored.h5ad" \
    "${ANALYSIS_ROOT}/adata_hvg_scanvi_scored.h5ad" \
    || true)"
fi

THR_JSON="${THR_JSON:-}"
if [[ -z "$THR_JSON" ]]; then
  THR_JSON="$(first_existing_file \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json" \
    "${ANALYSIS_ROOT}/chosen_thresholds.json" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy/chosen_thresholds.json" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_with_artifacts/chosen_thresholds.json" \
    || true)"
fi

DOWNLOAD_SCRIPT="${DOWNLOAD_SCRIPT:-${SCRIPT_DIR}/00_download_gse138266.py}"
PREPARE_SCRIPT="${PREPARE_SCRIPT:-${SCRIPT_DIR}/01_prepare_csf_query_from_geo.py}"
PREDICT_SCRIPT="${PREDICT_SCRIPT:-${SCRIPT_DIR}/05_predict_csf_ms_geo_scvi_batch_correct.py}"
REPAIR_SCRIPT="${REPAIR_SCRIPT:-${SCRIPT_DIR}/repair_ensembl_varnames_to_symbols.py}"

# CD45-positive samples from the GEO page:
# GSM4717158-7160 = CD45 positive lean donors 1-3
# GSM4717161-7163 = CD45 positive obese donors 1-3
# This keeps immune cells and excludes CD45-negative stromal/adipocyte-rich libraries.
PREP_PATH_INCLUDE_REGEX="${PREP_PATH_INCLUDE_REGEX:-GSM4717158|GSM4717159|GSM4717160|GSM4717161|GSM4717162|GSM4717163|CD45[._ -]*(positive|pos)}"

MIN_GENES="${MIN_GENES:-200}"
MIN_CELLS_PER_GENE="${MIN_CELLS_PER_GENE:-3}"
MAX_PCT_MT="${MAX_PCT_MT:-25}"
QUERY_MAX_EPOCHS="${QUERY_MAX_EPOCHS:-20}"
N_NEIGH="${N_NEIGH:-15}"
BATCH_KEY="${BATCH_KEY:-Sample}"
DEFAULT_MARGIN="${DEFAULT_MARGIN:-0.10}"
PROBABILITY_MODE="${PROBABILITY_MODE:-pnp_conditional}"
CD161_MODE="${CD161_MODE:-flag}"
CD4_MODE="${CD4_MODE:-flag}"
P_THRESHOLD="${P_THRESHOLD:-}"
NP_THRESHOLD="${NP_THRESHOLD:-}"
MARGIN_DELTA="${MARGIN_DELTA:-}"
METADATA_GROUP_COLS="${METADATA_GROUP_COLS:-Sample,gsm_accession,title,source_name,source_name_ch1,characteristics_ch1,characteristics_ch1_2,condition,group,status,donor,donor_id,subject,subject_id,celltype,cell_type}"
REPAIR_GENE_SYMBOLS="${REPAIR_GENE_SYMBOLS:-1}"
GENE_MAP_GTF="${GENE_MAP_GTF:-}"
GENE_MAP_TSV="${GENE_MAP_TSV:-}"
REPAIRED_QUERY_H5AD="${REPAIRED_QUERY_H5AD:-${PREP_DIR}/query_prepared_gene_symbols.h5ad}"
GENE_REPAIR_OUTDIR="${GENE_REPAIR_OUTDIR:-${PREP_DIR}/gene_symbol_repair}"
MIN_MODEL_GENE_OVERLAP="${MIN_MODEL_GENE_OVERLAP:-1000}"
MIN_MODEL_GENE_OVERLAP_FRAC="${MIN_MODEL_GENE_OVERLAP_FRAC:-0.05}"

mkdir -p "$GEO_DIR" "$PREP_DIR" "$OUTDIR"
need_file "$DOWNLOAD_SCRIPT"
need_file "$PREPARE_SCRIPT"
need_file "$PREDICT_SCRIPT"
check_python_imports

cat <<EOF_CONFIG
[config] script_dir=${SCRIPT_DIR}
[config] analysis_root=${ANALYSIS_ROOT}
[config] accession=${ACCESSION}
[config] geo_dir=${GEO_DIR}
[config] prep_dir=${PREP_DIR}
[config] query_h5ad=${QUERY_H5AD}
[config] outdir=${OUTDIR}
[config] model_dir=${MODEL_DIR}
[config] ad_ref=${AD_REF}
[config] thr_json=${THR_JSON}
[config] prep_path_include_regex=${PREP_PATH_INCLUDE_REGEX}
[config] cd4_mode=${CD4_MODE}
[config] cd161_mode=${CD161_MODE}
[config] repair_gene_symbols=${REPAIR_GENE_SYMBOLS}
[config] gene_map_gtf=${GENE_MAP_GTF}
[config] gene_map_tsv=${GENE_MAP_TSV}
[config] repaired_query_h5ad=${REPAIRED_QUERY_H5AD}
EOF_CONFIG

if ! is_true "${SKIP_DOWNLOAD:-0}"; then
  echo "[download] Download and extract GSE155960 supplementary files"
  download_args=(
    "$PYTHON" "$DOWNLOAD_SCRIPT"
    --accession "$ACCESSION"
    --outdir "$GEO_DIR"
    --extract-archives
  )
  if is_true "${OVERWRITE_DOWNLOAD:-0}"; then
    download_args+=(--overwrite)
  fi
  run "${download_args[@]}"
else
  echo "[download] skipped"
fi

if ! is_true "${SKIP_PREPARE:-0}"; then
  echo "[prepare] Build query AnnData from CD45-positive adipose inputs"
  prep_args=(
    "$PYTHON" "$PREPARE_SCRIPT"
    --geo-dir "$GEO_DIR"
    --outdir "$PREP_DIR"
    --source-name "$SOURCE_NAME"
    --path-include-regex "$PREP_PATH_INCLUDE_REGEX"
    --min-genes "$MIN_GENES"
    --min-cells-per-gene "$MIN_CELLS_PER_GENE"
    --max-pct-mt "$MAX_PCT_MT"
  )
  if is_true "${SKIP_QC:-0}"; then
    prep_args+=(--skip-qc)
  fi
  run "${prep_args[@]}"
else
  echo "[prepare] skipped"
fi

# The repair step needs these before prediction as well.
need_file "$QUERY_H5AD"
need_file "$AD_REF"

if is_true "${REPAIR_GENE_SYMBOLS:-1}"; then
  echo "[repair] Convert Ensembl var_names to gene symbols before prediction"
  need_file "$REPAIR_SCRIPT"
  repair_args=(
    "$PYTHON" "$REPAIR_SCRIPT"
    --input-h5ad "$QUERY_H5AD"
    --output-h5ad "$REPAIRED_QUERY_H5AD"
    --ad-ref "$AD_REF"
    --outdir "$GENE_REPAIR_OUTDIR"
    --min-model-overlap "$MIN_MODEL_GENE_OVERLAP"
  )
  if [[ -n "$GENE_MAP_GTF" ]]; then
    repair_args+=(--gtf "$GENE_MAP_GTF")
  fi
  if [[ -n "$GENE_MAP_TSV" ]]; then
    repair_args+=(--map-tsv "$GENE_MAP_TSV")
  fi
  if [[ -z "$GENE_MAP_GTF" && -z "$GENE_MAP_TSV" ]]; then
    echo "[repair] no GENE_MAP_GTF/GENE_MAP_TSV provided; will only use Ensembl aliases in AD_REF if present"
  fi
  run "${repair_args[@]}"
  QUERY_H5AD="$REPAIRED_QUERY_H5AD"
else
  echo "[repair] skipped"
fi

if is_true "${SKIP_PREDICT:-0}"; then
  echo "[predict] skipped"
  echo "[done] Prepared query is at ${QUERY_H5AD}"
  exit 0
fi

need_file "$QUERY_H5AD"
need_file "$AD_REF"
need_file "$THR_JSON"
need_dir "$MODEL_DIR"

echo "[predict] Apply scANVI P/NP model to GSE155960 CD45+ adipose query"
predict_args=(
  "$PYTHON" "$PREDICT_SCRIPT"
  --model-dir "$MODEL_DIR"
  --ad-ref "$AD_REF"
  --thr-json "$THR_JSON"
  --query-h5ad "$QUERY_H5AD"
  --outdir "$OUTDIR"
  --query-max-epochs "$QUERY_MAX_EPOCHS"
  --n-neigh "$N_NEIGH"
  --batch-key "$BATCH_KEY"
  --default-margin "$DEFAULT_MARGIN"
  --metadata-group-cols "$METADATA_GROUP_COLS"
)

if grep -q -- "--no-csf-only" "$PREDICT_SCRIPT" && grep -q -- "--cd161-mode" "$PREDICT_SCRIPT"; then
  predict_args+=(
    --no-csf-only
    --standard-thresholds
    --probability-mode "$PROBABILITY_MODE"
    --cd161-mode "$CD161_MODE"
    --cd4-mode "$CD4_MODE"
  )
  if [[ -n "$P_THRESHOLD" ]]; then
    predict_args+=(--p-threshold "$P_THRESHOLD")
  fi
  if [[ -n "$NP_THRESHOLD" ]]; then
    predict_args+=(--np-threshold "$NP_THRESHOLD")
  fi
  if [[ -n "$MARGIN_DELTA" ]]; then
    predict_args+=(--margin-delta "$MARGIN_DELTA")
  fi
  if grep -q -- "--min-model-gene-overlap" "$PREDICT_SCRIPT"; then
    predict_args+=(--min-model-gene-overlap "$MIN_MODEL_GENE_OVERLAP")
    predict_args+=(--min-model-gene-overlap-frac "$MIN_MODEL_GENE_OVERLAP_FRAC")
  fi
else
  echo "[warn] Predictor looks like the older CSF script. Running without --require-cd161."
fi

run "${predict_args[@]}"

echo "[done] Outputs are in ${OUTDIR}"
echo "[done] Calls table: ${OUTDIR}/csf_ms_calls.tsv"
echo "[done] Scored AnnData: ${OUTDIR}/csf_ms_query_scored.h5ad"
