#!/usr/bin/env bash
# Source this before launching the CSF MS notebook or pipeline on HPC systems
# where the site-wide conda module provides an older libstdc++.so.6.
#
# Usage:
#   conda activate scvi-env
#   source ./fix_hpc_libstdcxx_env.sh

if [[ -z "${CONDA_PREFIX:-}" ]]; then
  if [[ -d "/home/spoudel1/.conda/envs/scvi-env" ]]; then
    export CONDA_PREFIX="/home/spoudel1/.conda/envs/scvi-env"
  elif command -v python >/dev/null 2>&1; then
    detected_prefix="$(python -c 'import sys; print(sys.prefix)' 2>/dev/null || true)"
    if [[ -n "$detected_prefix" && -d "$detected_prefix/lib" ]]; then
      export CONDA_PREFIX="$detected_prefix"
    fi
  fi
fi

if [[ -z "${CONDA_PREFIX:-}" || ! -d "$CONDA_PREFIX/lib" ]]; then
  echo "[error] Could not find active conda environment lib directory." >&2
  echo "[error] Activate scvi-env first, then source this file." >&2
  return 1 2>/dev/null || exit 1
fi

case ":${LD_LIBRARY_PATH:-}:" in
  *":$CONDA_PREFIX/lib:"*) ;;
  *) export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
esac

if [[ -f "$CONDA_PREFIX/lib/libstdc++.so.6" ]]; then
  case " ${LD_PRELOAD:-} " in
    *" $CONDA_PREFIX/lib/libstdc++.so.6 "*) ;;
    *) export LD_PRELOAD="$CONDA_PREFIX/lib/libstdc++.so.6${LD_PRELOAD:+ $LD_PRELOAD}" ;;
  esac
fi

export PYTHONNOUSERSITE="${PYTHONNOUSERSITE:-1}"

echo "[env] CONDA_PREFIX=$CONDA_PREFIX"
echo "[env] LD_LIBRARY_PATH first=${LD_LIBRARY_PATH%%:*}"
echo "[env] LD_PRELOAD=${LD_PRELOAD:-}"

if [[ -f "$CONDA_PREFIX/lib/libstdc++.so.6" ]] && command -v strings >/dev/null 2>&1; then
  if strings "$CONDA_PREFIX/lib/libstdc++.so.6" | grep -q 'GLIBCXX_3.4.30'; then
    echo "[env] conda libstdc++ exposes GLIBCXX_3.4.30"
  else
    echo "[warn] $CONDA_PREFIX/lib/libstdc++.so.6 does not expose GLIBCXX_3.4.30" >&2
    echo "[warn] Install/update runtime: conda install -n scvi-env -c conda-forge 'libstdcxx-ng>=12' 'libgcc-ng>=12'" >&2
  fi
fi

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
  echo "[note] This script was executed, not sourced. To affect your current shell, run:" >&2
  echo "[note] source ${BASH_SOURCE[0]}" >&2
fi
