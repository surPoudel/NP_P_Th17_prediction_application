#!/usr/bin/env bash
set -euo pipefail
RDS_FILE="${1:-../public_datasets/GSE198809/suppl/GSE198809_CD4.rds.gz}"
echo "[check] file=${RDS_FILE}"
if [[ ! -f "$RDS_FILE" ]]; then
  echo "[error] missing file: $RDS_FILE" >&2
  exit 1
fi
ls -lh "$RDS_FILE"
command -v file >/dev/null 2>&1 && file "$RDS_FILE" || true
echo "[check] first 32 bytes of outer file"
head -c 32 "$RDS_FILE" | od -An -tx1 || true
if command -v gzip >/dev/null 2>&1; then
  echo "[check] gzip -t"
  if gzip -t "$RDS_FILE"; then
    echo "[check] gzip stream OK"
  else
    echo "[warn] gzip stream failed validation"
  fi
  echo "[check] first 32 bytes after one gunzip"
  gzip -dc "$RDS_FILE" 2>/dev/null | head -c 32 | od -An -tx1 || true
  echo "[check] printable preview after one gunzip"
  gzip -dc "$RDS_FILE" 2>/dev/null | head -c 200 | tr '\000-\010\013\014\016-\037' '.' || true
  echo
fi
