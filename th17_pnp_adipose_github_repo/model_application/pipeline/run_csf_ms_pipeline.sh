#!/usr/bin/env bash
set -euo pipefail

# GSE138266 CSF MS scANVI query pipeline.
#
# This wrapper is path-safe for the common layout:
#   Finalized_manuscript_code/
#     scanvi_deploy_artifacts/
#     scanvi_kfold_and_deploy_reproducible/
#     public_datasets/
#     csf_ms_gse138266_pipeline/   <-- scripts live here
#
# Usage from the parent analysis folder:
#   bash csf_ms_gse138266_pipeline/run_csf_ms_pipeline.sh .
#
# Usage from inside csf_ms_gse138266_pipeline:
#   bash run_csf_ms_pipeline.sh ..
#
# With this patched version, even `bash run_csf_ms_pipeline.sh .` from inside
# the pipeline folder is auto-corrected to the parent analysis folder if the
# parent contains the model/reference artifacts.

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
  [[ -f "$d/00_download_gse138266.py" && -f "$d/01_prepare_csf_query_from_geo.py" && -f "$d/05_predict_csf_ms_geo_scvi_batch_correct.py" ]] && return 0
  [[ "$(basename "$d")" == "csf_ms_gse138266_pipeline" ]] && return 0
  return 1
}

looks_like_analysis_root() {
  local d="$1"
  # Do not treat public_datasets alone as proof of the analysis root. A failed
  # earlier run may have created public_datasets inside the pipeline folder.
  [[ -d "$d/scanvi_deploy_artifacts" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy_reproducible" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy_with_artifacts" ]] && return 0
  [[ -f "$d/chosen_thresholds.json" ]] && return 0
  [[ -f "$d/adata_hvg_scanvi_scored.h5ad" ]] && return 0
  return 1
}

promote_if_pipeline_dir() {
  local chosen="$1"
  local parent
  if looks_like_pipeline_dir "$chosen"; then
    parent="$(resolve_dir "$chosen/..")"
    if looks_like_analysis_root "$parent" && ! is_true "${ALLOW_ANALYSIS_ROOT_INSIDE_PIPELINE:-0}"; then
      echo "[path] ANALYSIS_ROOT pointed at the pipeline/script folder: $chosen" >&2
      echo "[path] Using parent analysis folder instead: $parent" >&2
      printf '%s\n' "$parent"
      return 0
    fi
  fi
  return 1
}

choose_analysis_root() {
  local requested="${1:-}"
  local script_dir="$2"
  local cwd
  cwd="$(pwd -P)"

  local chosen=""
  if [[ -n "$requested" ]]; then
    chosen="$(resolve_dir "$requested")"
    promote_if_pipeline_dir "$chosen" && return 0
    printf '%s\n' "$chosen"
    return 0
  fi

  if [[ -n "${ANALYSIS_ROOT:-}" ]]; then
    chosen="$(resolve_dir "$ANALYSIS_ROOT")"
    promote_if_pipeline_dir "$chosen" && return 0
    printf '%s\n' "$chosen"
    return 0
  fi

  local c parent
  for c in "$cwd" "$cwd/.." "$script_dir/.."; do
    if [[ ! -d "$c" ]]; then
      continue
    fi
    c="$(resolve_dir "$c")"
    if promote_if_pipeline_dir "$c" >/tmp/csf_ms_analysis_root.promoted.$$ 2>/tmp/csf_ms_analysis_root.promoted.err.$$; then
      cat /tmp/csf_ms_analysis_root.promoted.err.$$ >&2 || true
      cat /tmp/csf_ms_analysis_root.promoted.$$
      rm -f /tmp/csf_ms_analysis_root.promoted.$$ /tmp/csf_ms_analysis_root.promoted.err.$$
      return 0
    fi
    rm -f /tmp/csf_ms_analysis_root.promoted.$$ /tmp/csf_ms_analysis_root.promoted.err.$$ || true
    if looks_like_analysis_root "$c"; then
      printf '%s\n' "$c"
      return 0
    fi
  done

  # Last-resort fallback: scripts are usually in a child folder of the analysis
  # root. Use the parent if it exists; otherwise use the current directory.
  parent="$(resolve_dir "$script_dir/..")"
  if [[ -d "$parent" ]]; then
    printf '%s\n' "$parent"
  else
    resolve_dir "$cwd"
  fi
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

# HPC/conda runtime fix:
# Some clusters prepend the base/module lib directory ahead of the active
# conda environment. That can make llvmlite/numba load an old libstdc++.so.6
# and fail with: GLIBCXX_3.4.30 not found. Prepending sys.prefix/lib forces
# child Python processes to use the C++ runtime shipped with scvi-env.
configure_python_runtime_libs() {
  if is_true "${DISABLE_CONDA_LIB_FIX:-0}"; then
    echo "[env] conda runtime library fix disabled by DISABLE_CONDA_LIB_FIX=1"
    return 0
  fi

  local prefix
  prefix="$($PYTHON -c 'import sys; print(sys.prefix)' 2>/dev/null || true)"
  if [[ -n "$prefix" && -d "$prefix/lib" ]]; then
    export CONDA_PREFIX="${CONDA_PREFIX:-$prefix}"
    case ":${LD_LIBRARY_PATH:-}:" in
      *":$prefix/lib:"*) ;;
      *) export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
    esac

    # Force the active environment's C++ runtime ahead of the site-wide module
    # copy. This addresses llvmlite/libLLVM errors such as:
    #   GLIBCXX_3.4.30 not found
    local stdcpp="$prefix/lib/libstdc++.so.6"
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
    if [[ -n "${LD_PRELOAD:-}" ]]; then
      echo "[env] LD_PRELOAD=${LD_PRELOAD}"
    fi
  else
    echo "[warn] Could not determine Python prefix for: $PYTHON" >&2
  fi
}

check_python_imports() {
  if ! is_true "${CHECK_PYTHON_IMPORTS:-1}"; then
    return 0
  fi
  echo "[env] Checking Python imports used by prepare/predict"
  "$PYTHON" - <<'PY_IMPORT_CHECK'
import os
import sys
print("[env-check] executable=", sys.executable)
print("[env-check] prefix=", sys.prefix)
print("[env-check] LD_LIBRARY_PATH first=", os.environ.get("LD_LIBRARY_PATH", "").split(":")[0])
import anndata
import scanpy
print("[env-check] anndata=", anndata.__version__)
print("[env-check] scanpy=", scanpy.__version__)
PY_IMPORT_CHECK
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_ROOT="$(choose_analysis_root "${1:-}" "$SCRIPT_DIR")"

PYTHON="${PYTHON:-python}"
configure_python_runtime_libs

ACCESSION="${ACCESSION:-GSE138266}"
SOURCE_NAME="${SOURCE_NAME:-csf_ms}"

GEO_DIR="${GEO_DIR:-${ANALYSIS_ROOT}/public_datasets/${ACCESSION}}"
PREP_DIR="${PREP_DIR:-${GEO_DIR}/prepared_query}"
USER_QUERY_H5AD="${QUERY_H5AD:-}"
if [[ -n "$USER_QUERY_H5AD" ]]; then
  QUERY_H5AD="$USER_QUERY_H5AD"
else
  QUERY_H5AD="${PREP_DIR}/query_prepared.h5ad"
fi
LEGACY_PIPELINE_QUERY_H5AD="${SCRIPT_DIR}/public_datasets/${ACCESSION}/prepared_query/query_prepared.h5ad"
OUTDIR="${OUTDIR:-${ANALYSIS_ROOT}/scanvi_apply_csf_ms_query_batch}"

DEFAULT_MODEL_DIR="${ANALYSIS_ROOT}/scanvi_deploy_artifacts/scanvi_model_full"
FALLBACK_MODEL_DIR="${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/scanvi_model_full"
MODEL_DIR="${MODEL_DIR:-}"
if [[ -z "$MODEL_DIR" ]]; then
  MODEL_DIR="$(first_existing_dir "$DEFAULT_MODEL_DIR" "$FALLBACK_MODEL_DIR" || true)"
  if [[ -z "$MODEL_DIR" ]]; then
    MODEL_DIR="$DEFAULT_MODEL_DIR"
  fi
fi

DEFAULT_AD_REF="${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad"
AD_REF="${AD_REF:-}"
if [[ -z "$AD_REF" ]]; then
  AD_REF="$(first_existing_file \
    "$DEFAULT_AD_REF" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy/adata_hvg_scanvi_scored.h5ad" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_with_artifacts/adata_hvg_scanvi_scored.h5ad" \
    "${ANALYSIS_ROOT}/adata_hvg_scanvi_scored.h5ad" \
    || true)"
  if [[ -z "$AD_REF" ]]; then
    AD_REF="$DEFAULT_AD_REF"
  fi
fi

DEFAULT_THR_JSON="${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json"
THR_JSON="${THR_JSON:-}"
if [[ -z "$THR_JSON" ]]; then
  THR_JSON="$(first_existing_file \
    "$DEFAULT_THR_JSON" \
    "${ANALYSIS_ROOT}/chosen_thresholds.json" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy/chosen_thresholds.json" \
    "${ANALYSIS_ROOT}/scanvi_kfold_and_deploy_with_artifacts/chosen_thresholds.json" \
    || true)"
  if [[ -z "$THR_JSON" ]]; then
    THR_JSON="$DEFAULT_THR_JSON"
  fi
fi

DOWNLOAD_SCRIPT="${DOWNLOAD_SCRIPT:-${SCRIPT_DIR}/00_download_gse138266.py}"
PREP_SCRIPT="${PREP_SCRIPT:-${SCRIPT_DIR}/01_prepare_csf_query_from_geo.py}"
PREDICT_SCRIPT="${PREDICT_SCRIPT:-${SCRIPT_DIR}/05_predict_csf_ms_geo_scvi_batch_correct.py}"

MIN_GENES="${MIN_GENES:-200}"
MIN_CELLS_PER_GENE="${MIN_CELLS_PER_GENE:-3}"
MAX_PCT_MT="${MAX_PCT_MT:-25.0}"
SAMPLE_ID_REGEX="${SAMPLE_ID_REGEX:-(GSM[0-9]+)}"
PREP_PATH_INCLUDE_REGEX="${PREP_PATH_INCLUDE_REGEX:-}"

QUERY_MAX_EPOCHS="${QUERY_MAX_EPOCHS:-20}"
N_NEIGH="${N_NEIGH:-15}"
BATCH_KEY="${BATCH_KEY:-Sample}"
DEFAULT_MARGIN="${DEFAULT_MARGIN:-0.10}"
METADATA_GROUP_COLS="${METADATA_GROUP_COLS:-disease,title,source_name,source_name_ch1,characteristics_ch1,characteristics_ch1_2,gsm_accession}"

CSF_ONLY="${CSF_ONLY:-1}"
CSF_SENSITIVE="${CSF_SENSITIVE:-1}"
PROBABILITY_MODE="${PROBABILITY_MODE:-pnp_conditional}"
CD161_MODE="${CD161_MODE:-flag}"
CD161_SYMBOL="${CD161_SYMBOL:-KLRB1}"
CD161_MIN_COUNTS="${CD161_MIN_COUNTS:-0}"
CD4_MODE="${CD4_MODE:-off}"
CD4_SYMBOL="${CD4_SYMBOL:-CD4}"
CD4_MIN_COUNTS="${CD4_MIN_COUNTS:-1}"
P_THRESHOLD="${P_THRESHOLD:-}"
NP_THRESHOLD="${NP_THRESHOLD:-}"
MARGIN_DELTA="${MARGIN_DELTA:-}"
CSF_INCLUDE_REGEX="${CSF_INCLUDE_REGEX:-}"
CSF_EXCLUDE_REGEX="${CSF_EXCLUDE_REGEX:-}"
CSF_SEARCH_COLS="${CSF_SEARCH_COLS:-}"

if [[ -z "$USER_QUERY_H5AD" ]] && is_true "${SKIP_PREPARE:-0}" && [[ ! -f "$QUERY_H5AD" && -f "$LEGACY_PIPELINE_QUERY_H5AD" ]]; then
  echo "[path] Expected prepared query is missing under the analysis root:" >&2
  echo "[path]   $QUERY_H5AD" >&2
  echo "[path] Found a prepared query from an earlier root-mismatch run:" >&2
  echo "[path]   $LEGACY_PIPELINE_QUERY_H5AD" >&2
  echo "[path] Reusing that existing query for prediction because SKIP_PREPARE=1." >&2
  QUERY_H5AD="$LEGACY_PIPELINE_QUERY_H5AD"
fi

mkdir -p "$GEO_DIR" "$PREP_DIR" "$OUTDIR"

need_file "$DOWNLOAD_SCRIPT"
need_file "$PREP_SCRIPT"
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
EOF_CONFIG

if ! is_true "${SKIP_DOWNLOAD:-0}"; then
  echo "[download] GEO files"
  download_args=(
    "$PYTHON" "$DOWNLOAD_SCRIPT"
    --accession "$ACCESSION"
    --outdir "$GEO_DIR"
  )
  if is_true "${EXTRACT_ARCHIVES:-1}"; then
    download_args+=(--extract-archives)
  fi
  if is_true "${OVERWRITE_DOWNLOAD:-0}"; then
    download_args+=(--overwrite)
  fi
  run "${download_args[@]}"
else
  echo "[download] skipped"
fi

if ! is_true "${SKIP_PREPARE:-0}"; then
  echo "[prepare] Build query AnnData"
  prep_args=(
    "$PYTHON" "$PREP_SCRIPT"
    --geo-dir "$GEO_DIR"
    --outdir "$PREP_DIR"
    --source-name "$SOURCE_NAME"
    --min-genes "$MIN_GENES"
    --min-cells-per-gene "$MIN_CELLS_PER_GENE"
    --max-pct-mt "$MAX_PCT_MT"
    --sample-id-regex "$SAMPLE_ID_REGEX"
  )
  if is_true "${SKIP_QC:-0}"; then
    prep_args+=(--skip-qc)
  fi
  if [[ -n "$PREP_PATH_INCLUDE_REGEX" ]]; then
    prep_args+=(--path-include-regex "$PREP_PATH_INCLUDE_REGEX")
  fi
  run "${prep_args[@]}"
else
  echo "[prepare] skipped"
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

echo "[predict] Apply scANVI model"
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

if grep -q -- "--cd161-mode" "$PREDICT_SCRIPT"; then
  echo "[predict] Detected patched CSF-safe predictor"

  if is_true "$CSF_ONLY"; then
    predict_args+=(--csf-only)
  else
    predict_args+=(--no-csf-only)
  fi

  if is_true "$CSF_SENSITIVE"; then
    predict_args+=(--csf-sensitive)
  else
    predict_args+=(--standard-thresholds)
  fi

  predict_args+=(
    --probability-mode "$PROBABILITY_MODE"
    --cd161-mode "$CD161_MODE"
    --cd161-symbol "$CD161_SYMBOL"
    --cd161-min-counts "$CD161_MIN_COUNTS"
    --cd4-mode "$CD4_MODE"
    --cd4-symbol "$CD4_SYMBOL"
    --cd4-min-counts "$CD4_MIN_COUNTS"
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
  if [[ -n "$CSF_INCLUDE_REGEX" ]]; then
    predict_args+=(--csf-include-regex "$CSF_INCLUDE_REGEX")
  fi
  if [[ -n "$CSF_EXCLUDE_REGEX" ]]; then
    predict_args+=(--csf-exclude-regex "$CSF_EXCLUDE_REGEX")
  fi
  if [[ -n "$CSF_SEARCH_COLS" ]]; then
    predict_args+=(--csf-search-cols "$CSF_SEARCH_COLS")
  fi
else
  echo "[warn] Predictor does not expose --cd161-mode/--csf-sensitive."
  echo "[warn] Running legacy predictor without --require-cd161 to avoid hard KLRB1 filtering."
  if [[ "$CD4_MODE" == "filter" || "${GATE_CD4_ONLY:-0}" == "1" ]]; then
    predict_args+=(--gate-cd4-only --cd4-symbol "$CD4_SYMBOL" --cd4-min-counts "$CD4_MIN_COUNTS")
  fi
  predict_args+=(--cd161-symbol "$CD161_SYMBOL")
  if is_true "${LEGACY_REQUIRE_CD161:-0}"; then
    echo "[warn] LEGACY_REQUIRE_CD161=1: applying hard KLRB1/CD161 gate. This is not recommended for sparse CSF data."
    predict_args+=(--require-cd161)
  fi
fi

run "${predict_args[@]}"

echo "[done] Outputs are in ${OUTDIR}"
echo "[done] Main calls table: ${OUTDIR}/csf_ms_calls.tsv"
echo "[done] Scored AnnData: ${OUTDIR}/csf_ms_query_scored.h5ad"
