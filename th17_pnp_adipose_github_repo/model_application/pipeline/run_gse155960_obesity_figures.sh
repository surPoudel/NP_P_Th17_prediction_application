#!/usr/bin/env bash
set -euo pipefail

# Post-prediction GSE155960 lean-vs-obese P/NP figure workflow.
# This does not rerun scANVI. It reads the existing calls TSV and scored h5ad,
# maps GSM4717158-7160 to lean and GSM4717161-7163 to obese, and writes tables/figures.
#
# Usage from inside csf_ms_gse138266_pipeline:
#   bash run_gse155960_obesity_figures.sh ..
#
# Usage from the parent analysis folder:
#   bash csf_ms_gse138266_pipeline/run_gse155960_obesity_figures.sh .

is_true() {
  case "${1:-}" in
    1|true|TRUE|True|yes|YES|Yes|y|Y|on|ON|On) return 0 ;;
    *) return 1 ;;
  esac
}

resolve_dir() {
  local d="$1"
  cd "$d" >/dev/null 2>&1 && pwd -P
}

looks_like_pipeline_dir() {
  local d="$1"
  [[ -f "$d/analyze_gse155960_obesity_pnp.py" ]] && return 0
  [[ -f "$d/05_predict_csf_ms_geo_scvi_batch_correct.py" ]] && return 0
  [[ "$(basename "$d")" == "csf_ms_gse138266_pipeline" ]] && return 0
  return 1
}

looks_like_analysis_root() {
  local d="$1"
  [[ -d "$d/scanvi_apply_gse155960_cd45pos_query_batch" ]] && return 0
  [[ -d "$d/public_datasets/GSE155960" ]] && return 0
  [[ -d "$d/scanvi_deploy_artifacts" ]] && return 0
  [[ -d "$d/scanvi_kfold_and_deploy_reproducible" ]] && return 0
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

need_file() {
  if [[ ! -f "$1" ]]; then
    echo "[error] missing file: $1" >&2
    exit 1
  fi
}

run() {
  printf '+ '
  printf '%q ' "$@"
  printf '\n'
  "$@"
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
ANALYSIS_ROOT="$(choose_analysis_root "${1:-}" "$SCRIPT_DIR")"
PYTHON="${PYTHON:-python}"

# Optional Python/HPC runtime fix, reused from your scvi setup if present.
if [[ -f "$SCRIPT_DIR/fix_hpc_libstdcxx_env.sh" ]] && ! is_true "${DISABLE_CONDA_LIB_FIX:-0}"; then
  # shellcheck source=/dev/null
  source "$SCRIPT_DIR/fix_hpc_libstdcxx_env.sh" 2>/dev/null || true
fi

SCRIPT="${SCRIPT:-${SCRIPT_DIR}/analyze_gse155960_obesity_pnp.py}"
CALLS_TSV="${CALLS_TSV:-${ANALYSIS_ROOT}/scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_calls.tsv}"
H5AD="${H5AD:-${ANALYSIS_ROOT}/scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_query_scored.h5ad}"
PREPARED_H5AD="${PREPARED_H5AD:-${ANALYSIS_ROOT}/public_datasets/GSE155960/prepared_query_cd45pos/query_prepared_gene_symbols.h5ad}"
OUTDIR="${OUTDIR:-${ANALYSIS_ROOT}/gse155960_obesity_pnp_figures}"

LEAN_SAMPLES="${LEAN_SAMPLES:-GSM4717158,GSM4717159,GSM4717160}"
OBESE_SAMPLES="${OBESE_SAMPLES:-GSM4717161,GSM4717162,GSM4717163}"
CALL_COL="${CALL_COL:-auto}"
SAMPLE_COL="${SAMPLE_COL:-auto}"
GROUP_COL="${GROUP_COL:-auto}"

need_file "$SCRIPT"
need_file "$CALLS_TSV"

args=(
  "$PYTHON" "$SCRIPT"
  --calls-tsv "$CALLS_TSV"
  --h5ad "$H5AD"
  --prepared-h5ad "$PREPARED_H5AD"
  --outdir "$OUTDIR"
  --call-col "$CALL_COL"
  --sample-col "$SAMPLE_COL"
  --group-col "$GROUP_COL"
  --lean-samples "$LEAN_SAMPLES"
  --obese-samples "$OBESE_SAMPLES"
)

if is_true "${WRITE_SPLIT_H5AD:-0}"; then
  args+=(--write-split-h5ad)
fi
if is_true "${NO_FIGURES:-0}"; then
  args+=(--no-figures)
fi
if [[ -n "${GENES:-}" ]]; then
  args+=(--genes "$GENES")
fi
if [[ -n "${UMAP_MAX_POINTS:-}" ]]; then
  args+=(--umap-max-points "$UMAP_MAX_POINTS")
fi

cat <<EOF
[config] analysis_root=${ANALYSIS_ROOT}
[config] script=${SCRIPT}
[config] calls_tsv=${CALLS_TSV}
[config] h5ad=${H5AD}
[config] prepared_h5ad=${PREPARED_H5AD}
[config] outdir=${OUTDIR}
[config] lean_samples=${LEAN_SAMPLES}
[config] obese_samples=${OBESE_SAMPLES}
EOF

run "${args[@]}"

echo "[done] GSE155960 obesity P/NP figures are in ${OUTDIR}"
