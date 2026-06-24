#!/usr/bin/env bash
set -euo pipefail

# GSE198809 CD4 adipose-tissue query pipeline for your trained P/NP scANVI model.
# It downloads only the relevant CD4 Seurat RDS, converts RNA counts to a
# 10x-style matrix, builds AnnData, and runs the patched P-vs-NP predictor with
# CSF filtering disabled.
#
# Usage from the parent analysis folder:
#   bash csf_ms_gse138266_pipeline/run_gse198809_cd4_pipeline.sh .
#
# Usage from inside csf_ms_gse138266_pipeline:
#   bash run_gse198809_cd4_pipeline.sh ..
#
# Recommended with separate Python and R conda envs:
#   conda activate scvi-env
#   PYTHON=/home/spoudel1/.conda/envs/scvi-env/bin/python \
#   RSCRIPT=/home/spoudel1/.conda/envs/seurat-r/bin/Rscript \
#   SKIP_DOWNLOAD=1 bash run_gse198809_cd4_pipeline.sh ..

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

resolve_executable() {
  local exe="$1"
  local found
  if [[ "$exe" == */* ]]; then
    if [[ -e "$exe" ]]; then
      (cd "$(dirname "$exe")" >/dev/null 2>&1 && printf '%s/%s\n' "$(pwd -P)" "$(basename "$exe")")
      return 0
    fi
    printf '%s\n' "$exe"
    return 0
  fi
  found="$(command -v "$exe" 2>/dev/null || true)"
  if [[ -n "$found" ]]; then
    printf '%s\n' "$found"
    return 0
  fi
  return 1
}

prefix_from_executable() {
  local exe="$1"
  local bindir
  bindir="$(cd "$(dirname "$exe")" >/dev/null 2>&1 && pwd -P)"
  if [[ "$(basename "$bindir")" == "bin" ]]; then
    cd "$bindir/.." >/dev/null 2>&1 && pwd -P
    return 0
  fi
  return 1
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
    export CONDA_PREFIX="$prefix"
    case ":${LD_LIBRARY_PATH:-}:" in
      *":$prefix/lib:"*) ;;
      *) export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
    esac
    stdcpp="$prefix/lib/libstdc++.so.6"
    if [[ -f "$stdcpp" ]] && is_true "${PRELOAD_CONDA_LIBSTDCXX:-1}"; then
      if is_true "${PRESERVE_EXISTING_LD_PRELOAD:-0}"; then
        case " ${LD_PRELOAD:-} " in
          *" $stdcpp "*) ;;
          *) export LD_PRELOAD="$stdcpp${LD_PRELOAD:+ $LD_PRELOAD}" ;;
        esac
      else
        export LD_PRELOAD="$stdcpp"
      fi
    fi
    export PYTHONNOUSERSITE="${PYTHONNOUSERSITE:-1}"
    echo "[env] python=$PYTHON"
    echo "[env] python_prefix=$prefix"
    echo "[env] LD_LIBRARY_PATH first entry=${LD_LIBRARY_PATH%%:*}"
    echo "[env] LD_PRELOAD=${LD_PRELOAD:-<empty>}"
  fi
}

run_r_clean() {
  # Run Seurat conversion in the R/Seurat env, not with Python/scvi LD_PRELOAD.
  # This avoids errors where R's libicui18n accidentally loads scvi-env's
  # libstdc++.so.6.
  local rscript="$1"
  shift
  local resolved r_prefix r_ld_path r_path

  resolved="$(resolve_executable "$rscript" || true)"
  if [[ -z "$resolved" || ! -x "$resolved" ]]; then
    echo "[error] Rscript not found or not executable: $rscript" >&2
    echo "[error] Set RSCRIPT=/home/spoudel1/.conda/envs/seurat-r/bin/Rscript" >&2
    exit 1
  fi

  r_prefix="$(prefix_from_executable "$resolved" 2>/dev/null || true)"
  r_ld_path="${R_LD_LIBRARY_PATH:-}"
  if [[ -z "$r_ld_path" && -n "$r_prefix" && -d "$r_prefix/lib" ]]; then
    r_ld_path="$r_prefix/lib"
  elif [[ -n "$r_prefix" && -d "$r_prefix/lib" ]]; then
    case ":$r_ld_path:" in
      *":$r_prefix/lib:"*) ;;
      *) r_ld_path="$r_prefix/lib:$r_ld_path" ;;
    esac
  fi
  if [[ -n "${R_EXTRA_LD_LIBRARY_PATH:-}" ]]; then
    r_ld_path="$r_ld_path${r_ld_path:+:}$R_EXTRA_LD_LIBRARY_PATH"
  fi
  r_path="${r_prefix:+$r_prefix/bin:}$PATH"

  echo "[env:R] rscript=$resolved"
  echo "[env:R] r_prefix=${r_prefix:-unknown}"
  echo "[env:R] LD_PRELOAD cleared for R subprocess"
  echo "[env:R] LD_LIBRARY_PATH=${r_ld_path:-<empty>}"

  run env -u LD_PRELOAD \
    "CONDA_PREFIX=${r_prefix:-${CONDA_PREFIX:-}}" \
    "LD_LIBRARY_PATH=$r_ld_path" \
    "PATH=$r_path" \
    "$resolved" "$@"
}

check_python_imports() {
  if ! is_true "${CHECK_PYTHON_IMPORTS:-1}"; then
    return 0
  fi
  echo "[env] Checking Python imports used by build/predict"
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

check_r_imports() {
  if ! is_true "${CHECK_R_IMPORTS:-1}"; then
    return 0
  fi
  if is_true "${SKIP_CONVERT:-0}"; then
    return 0
  fi
  echo "[env] Checking R imports used by Seurat conversion"
  run_r_clean "$RSCRIPT" -e 'cat("[env-check:R] R.home=", R.home(), "\n", sep=""); cat("[env-check:R] SeuratObject=", requireNamespace("SeuratObject", quietly=TRUE), "\n", sep=""); cat("[env-check:R] Seurat=", requireNamespace("Seurat", quietly=TRUE), "\n", sep=""); cat("[env-check:R] Matrix=", requireNamespace("Matrix", quietly=TRUE), "\n", sep=""); if (!requireNamespace("SeuratObject", quietly=TRUE) && !requireNamespace("Seurat", quietly=TRUE)) quit(status=2); if (!requireNamespace("Matrix", quietly=TRUE)) quit(status=3)'
}

download_one() {
  local url="$1"
  local dest="$2"
  if [[ -f "$dest" ]] && ! is_true "${OVERWRITE_DOWNLOAD:-0}"; then
    echo "[download] skip existing: $dest"
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  if [[ -f "$dest" ]] && is_true "${OVERWRITE_DOWNLOAD:-0}"; then
    echo "[download] removing existing file before overwrite: $dest"
    rm -f "$dest"
  fi
  echo "[download] $url"
  echo "[download] -> $dest"
  if command -v curl >/dev/null 2>&1; then
    run curl -L --retry 3 --fail -o "$dest" "$url"
  elif command -v wget >/dev/null 2>&1; then
    run wget -O "$dest" "$url"
  else
    echo "[error] need curl or wget to download files" >&2
    exit 1
  fi
}

validate_rds_file() {
  local path="$1"
  if ! is_true "${VALIDATE_RDS_FILE:-1}"; then
    return 0
  fi
  local size min_size
  size="$(wc -c < "$path" | tr -d ' ')"
  min_size="${MIN_RDS_BYTES:-10000000}"
  echo "[validate] rds_file=$path"
  echo "[validate] rds_size_bytes=$size"
  if [[ "$size" -lt "$min_size" ]]; then
    echo "[error] RDS file is unexpectedly small (< ${min_size} bytes)." >&2
    echo "[error] Delete it and redownload with OVERWRITE_DOWNLOAD=1 SKIP_DOWNLOAD=0." >&2
    exit 1
  fi
  if command -v gzip >/dev/null 2>&1; then
    if ! gzip -t "$path"; then
      echo "[error] gzip validation failed for $path" >&2
      echo "[error] Delete it and redownload with OVERWRITE_DOWNLOAD=1 SKIP_DOWNLOAD=0." >&2
      exit 1
    fi
    echo "[validate] gzip stream OK"
  fi
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
ANALYSIS_ROOT="$(choose_analysis_root "${1:-}" "$SCRIPT_DIR")"

PYTHON="${PYTHON:-python}"
RSCRIPT="${RSCRIPT:-Rscript}"
configure_python_runtime_libs

ACCESSION="${ACCESSION:-GSE198809}"
SOURCE_NAME="${SOURCE_NAME:-gse198809_adipose_cd4}"
GEO_DIR="${GEO_DIR:-${ANALYSIS_ROOT}/public_datasets/${ACCESSION}}"
SUPPL_DIR="${SUPPL_DIR:-${GEO_DIR}/suppl}"
TENX_DIR="${TENX_DIR:-${GEO_DIR}/converted/CD4_10x}"
PREP_DIR="${PREP_DIR:-${GEO_DIR}/prepared_query_cd4}"
QUERY_H5AD="${QUERY_H5AD:-${PREP_DIR}/query_prepared.h5ad}"
OUTDIR="${OUTDIR:-${ANALYSIS_ROOT}/scanvi_apply_gse198809_cd4_query_batch}"

RDS_FILE="${RDS_FILE:-${SUPPL_DIR}/GSE198809_CD4.rds.gz}"
GSE_METADATA_FILE="${GSE_METADATA_FILE:-${SUPPL_DIR}/GSE198809_metadata.csv.gz}"
SEURAT_ASSAY="${SEURAT_ASSAY:-RNA}"
SEURAT_LAYER="${SEURAT_LAYER:-counts}"
SAMPLE_COL="${SAMPLE_COL:-auto}"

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

PREDICT_SCRIPT="${PREDICT_SCRIPT:-${SCRIPT_DIR}/05_predict_csf_ms_geo_scvi_batch_correct.py}"
CONVERT_R_SCRIPT="${CONVERT_R_SCRIPT:-${SCRIPT_DIR}/02_seurat_rds_to_10x.R}"
BUILD_H5AD_SCRIPT="${BUILD_H5AD_SCRIPT:-${SCRIPT_DIR}/03_build_query_h5ad_from_10x_metadata.py}"

MIN_GENES="${MIN_GENES:-200}"
MIN_CELLS_PER_GENE="${MIN_CELLS_PER_GENE:-3}"
MAX_PCT_MT="${MAX_PCT_MT:-25}"
QUERY_MAX_EPOCHS="${QUERY_MAX_EPOCHS:-20}"
N_NEIGH="${N_NEIGH:-15}"
BATCH_KEY="${BATCH_KEY:-Sample}"
DEFAULT_MARGIN="${DEFAULT_MARGIN:-0.10}"
PROBABILITY_MODE="${PROBABILITY_MODE:-pnp_conditional}"
CD161_MODE="${CD161_MODE:-flag}"
CD4_MODE="${CD4_MODE:-off}"
P_THRESHOLD="${P_THRESHOLD:-}"
NP_THRESHOLD="${NP_THRESHOLD:-}"
MARGIN_DELTA="${MARGIN_DELTA:-}"
METADATA_GROUP_COLS="${METADATA_GROUP_COLS:-Sample,orig.ident,orig_ident,donor,donor_id,participant,participant_id,patient,patient_id,subject,subject_id,condition,group,status,diabetes,glucose,HIV,hiv,celltype,cell_type,seurat_clusters}"

mkdir -p "$SUPPL_DIR" "$TENX_DIR" "$PREP_DIR" "$OUTDIR"
need_file "$PREDICT_SCRIPT"
need_file "$CONVERT_R_SCRIPT"
need_file "$BUILD_H5AD_SCRIPT"
check_python_imports
check_r_imports

cat <<EOF_CONFIG
[config] script_dir=${SCRIPT_DIR}
[config] analysis_root=${ANALYSIS_ROOT}
[config] accession=${ACCESSION}
[config] geo_dir=${GEO_DIR}
[config] rds_file=${RDS_FILE}
[config] tenx_dir=${TENX_DIR}
[config] prep_dir=${PREP_DIR}
[config] query_h5ad=${QUERY_H5AD}
[config] outdir=${OUTDIR}
[config] model_dir=${MODEL_DIR}
[config] ad_ref=${AD_REF}
[config] thr_json=${THR_JSON}
[config] python=${PYTHON}
[config] rscript=${RSCRIPT}
EOF_CONFIG

if ! is_true "${SKIP_DOWNLOAD:-0}"; then
  BASE_URL="${GEO_SUPPL_BASE_URL:-https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198809/suppl}"
  download_one "${BASE_URL}/GSE198809_CD4.rds.gz" "$RDS_FILE"
  if is_true "${DOWNLOAD_GSE_METADATA:-1}"; then
    download_one "${BASE_URL}/GSE198809_metadata.csv.gz" "$GSE_METADATA_FILE" || true
  fi
else
  echo "[download] skipped"
fi

need_file "$RDS_FILE"
validate_rds_file "$RDS_FILE"

if ! is_true "${SKIP_CONVERT:-0}"; then
  echo "[convert] Seurat RDS -> 10x-style RNA matrix"
  run_r_clean "$RSCRIPT" "$CONVERT_R_SCRIPT" \
    --rds "$RDS_FILE" \
    --outdir "$TENX_DIR" \
    --assay "$SEURAT_ASSAY" \
    --layer "$SEURAT_LAYER" \
    --source_name "$SOURCE_NAME" \
    --sample_col "$SAMPLE_COL"
else
  echo "[convert] skipped"
fi

need_file "$TENX_DIR/matrix.mtx.gz"
need_file "$TENX_DIR/barcodes.tsv.gz"
need_file "$TENX_DIR/features.tsv.gz"

if ! is_true "${SKIP_BUILD_H5AD:-0}"; then
  echo "[prepare] Build query AnnData from converted CD4 object"
  build_args=(
    "$PYTHON" "$BUILD_H5AD_SCRIPT"
    --tenx-dir "$TENX_DIR"
    --metadata-tsv "$TENX_DIR/cell_metadata.tsv.gz"
    --outdir "$PREP_DIR"
    --source-name "$SOURCE_NAME"
    --sample-col "$SAMPLE_COL"
    --min-genes "$MIN_GENES"
    --min-cells-per-gene "$MIN_CELLS_PER_GENE"
    --max-pct-mt "$MAX_PCT_MT"
  )
  if is_true "${SKIP_QC:-0}"; then
    build_args+=(--skip-qc)
  fi
  run "${build_args[@]}"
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

echo "[predict] Apply scANVI P/NP model to GSE198809 CD4 query"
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
else
  echo "[warn] Predictor looks like the older CSF script. Running without --require-cd161."
fi

run "${predict_args[@]}"

echo "[done] Outputs are in ${OUTDIR}"
echo "[done] Calls table: ${OUTDIR}/csf_ms_calls.tsv"
echo "[done] Scored AnnData: ${OUTDIR}/csf_ms_query_scored.h5ad"
