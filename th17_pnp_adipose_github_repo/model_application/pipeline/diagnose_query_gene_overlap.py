#!/usr/bin/env python3
"""Diagnose gene-name overlap between a query AnnData and the scANVI reference.

This is intended for cases like GSE155960 where prediction fails with
"No overlap with model genes."  It checks direct var_names overlap and common
alias columns such as gene_ids/gene_symbol/ensembl_id.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Iterable

import anndata as ad
import pandas as pd

GENE_ALIAS_COLUMNS = [
    "gene_symbol", "gene_symbols", "symbol", "symbols", "gene_name", "gene_names",
    "name", "feature_name", "feature_names", "gene", "genes", "gene_id", "gene_ids",
    "ensembl", "ensembl_id", "ensembl_ids", "feature_id", "feature_ids", "id", "ids",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--query-h5ad", required=True)
    p.add_argument("--ad-ref", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--n-head", type=int, default=50)
    return p.parse_args()


def norm(x: object) -> str | None:
    if x is None:
        return None
    try:
        if pd.isna(x):
            return None
    except Exception:
        pass
    s = str(x).strip().strip('"').strip("'")
    if not s or s.lower() in {"nan", "none", "na", "null"}:
        return None
    if "|" in s:
        s = s.split("|", 1)[0].strip()
    m = re.match(r"^(ENS[A-Z]*G\d+)(?:\.\d+)?$", s, flags=re.I)
    if m:
        return m.group(1).upper()
    return s.upper()


def values(x: object) -> list[str]:
    if x is None:
        return []
    try:
        if pd.isna(x):
            return []
    except Exception:
        pass
    s = str(x).strip()
    if not s or s.lower() in {"nan", "none", "na", "null"}:
        return []
    return [v.strip() for v in re.split(r"[|;,]", s) if v.strip()]


def alias_set(a: ad.AnnData) -> set[str]:
    out: set[str] = set()
    for i, name in enumerate(a.var_names):
        k = norm(name)
        if k:
            out.add(k)
        for col in GENE_ALIAS_COLUMNS:
            if col in a.var.columns:
                for v in values(a.var.iloc[i][col]):
                    k = norm(v)
                    if k:
                        out.add(k)
    return out


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    q = ad.read_h5ad(args.query_h5ad, backed="r")
    r = ad.read_h5ad(args.ad_ref, backed="r")

    q_names = pd.Index(map(str, q.var_names))
    r_names = pd.Index(map(str, r.var_names))
    direct = q_names.intersection(r_names)
    direct_upper = pd.Index([x.upper() for x in q_names]).intersection(pd.Index([x.upper() for x in r_names]))

    q_alias = alias_set(q)
    r_alias = alias_set(r)
    alias_overlap = sorted(q_alias.intersection(r_alias))

    summary = pd.DataFrame([
        {
            "query_h5ad": str(Path(args.query_h5ad).resolve()),
            "ad_ref": str(Path(args.ad_ref).resolve()),
            "query_n_obs": q.n_obs,
            "query_n_vars": q.n_vars,
            "ref_n_obs": r.n_obs,
            "ref_n_vars": r.n_vars,
            "direct_varname_overlap": len(direct),
            "case_insensitive_varname_overlap": len(direct_upper),
            "alias_overlap": len(alias_overlap),
            "query_var_columns": ",".join(map(str, q.var.columns)),
            "ref_var_columns": ",".join(map(str, r.var.columns)),
            "first_query_var_names": ",".join(map(str, q.var_names[:20])),
            "first_ref_var_names": ",".join(map(str, r.var_names[:20])),
        }
    ])
    summary.to_csv(outdir / "gene_overlap_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"direct_overlap": list(map(str, direct[:1000]))}).to_csv(outdir / "direct_overlap_head.tsv", sep="\t", index=False)
    pd.DataFrame({"alias_overlap": alias_overlap[:5000]}).to_csv(outdir / "alias_overlap_head.tsv", sep="\t", index=False)
    q.var.head(args.n_head).to_csv(outdir / "query_var_head.tsv", sep="\t")
    r.var.head(args.n_head).to_csv(outdir / "reference_var_head.tsv", sep="\t")

    print(summary.T.to_string(header=False))
    print(f"[done] wrote diagnostics to {outdir}")


if __name__ == "__main__":
    main()
