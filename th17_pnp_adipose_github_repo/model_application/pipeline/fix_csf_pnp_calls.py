#!/usr/bin/env python3
"""
CSF-safe P/NP calling fix for the scANVI query pipeline.

Why this exists
---------------
For sparse CSF scRNA-seq, a hard CD161/KLRB1 gate and a binary "else NP"
rule can turn borderline or marker-dropout cells into NP. This script recalculates
P/NP calls from already-exported probabilities while:
  1. finding P and NP probability columns by label name, not column order;
  2. treating CD161/KLRB1 as a QC flag by default, not a hard P suppressor;
  3. using symmetric P / NP calls and assigning borderline cells to Uncertain,
     instead of defaulting all non-P cells to NP.

Typical use after running 05_predict_csf_ms_geo_scvi_batch_correct.py:

python fix_csf_pnp_calls.py \
  --h5ad scanvi_apply_csf_ms_query_batch/csf_ms_query_scored.h5ad \
  --calls-tsv scanvi_apply_csf_ms_query_batch/csf_ms_calls.tsv \
  --thr-json scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json \
  --outdir scanvi_apply_csf_ms_query_batch/csf_safe_calls

For exploratory CSF-sensitive calling, use --p-threshold 0.50 --np-threshold 0.50 --margin 0.02.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Any, Iterable, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    import anndata as ad
except Exception:  # pragma: no cover - allows TSV-only use without anndata
    ad = None


P_CANDIDATES = (
    "P", "p", "prob_P", "proba_P", "probability_P", "score_P", "P_score",
    "pred_P", "p_P", "p_p", "scanvi_P", "scanvi_prob_P", "P_prob",
    "Th17_P", "pathogenic", "prob_pathogenic", "score_pathogenic",
)
NP_CANDIDATES = (
    "NP", "np", "prob_NP", "proba_NP", "probability_NP", "score_NP", "NP_score",
    "pred_NP", "p_NP", "p_np", "scanvi_NP", "scanvi_prob_NP", "NP_prob",
    "Th17_NP", "nonpathogenic", "non_pathogenic", "prob_nonpathogenic",
    "score_nonpathogenic",
)


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


def _find_col(columns: Iterable[str], candidates: Sequence[str], label: str) -> str:
    cols = list(map(str, columns))
    exact = {c: c for c in cols}
    for cand in candidates:
        if cand in exact:
            return exact[cand]

    norm_to_col = {_norm(c): c for c in cols}
    for cand in candidates:
        n = _norm(cand)
        if n in norm_to_col:
            return norm_to_col[n]

    # Conservative regex fallback. Avoid matching p-values or adjusted p-values.
    bad_tokens = ("pval", "pvalue", "padj", "qval", "fdr")
    label_norms = {_norm(c) for c in candidates}
    scored = []
    for c in cols:
        n = _norm(c)
        if any(b in n for b in bad_tokens):
            continue
        score = 0
        if n in label_norms:
            score += 100
        if label.upper() == "P":
            if re.search(r"(^|[_\. -])P($|[_\. -])", c):
                score += 50
            if "pathogenic" in n and "non" not in n:
                score += 40
            if n.endswith("p") and "np" not in n:
                score += 10
        else:
            if re.search(r"(^|[_\. -])NP($|[_\. -])", c):
                score += 50
            if "nonpathogenic" in n or "nonpath" in n:
                score += 40
            if n.endswith("np"):
                score += 10
        if any(tok in n for tok in ("prob", "proba", "score", "posterior", "pred")):
            score += 10
        if score > 0:
            scored.append((score, c))

    if scored:
        scored.sort(reverse=True)
        return scored[0][1]

    raise ValueError(
        f"Could not find a {label} probability column. Available columns are:\n"
        + "\n".join(cols)
    )


def _flatten_json(obj: Any, prefix: str = "") -> list[tuple[str, Any]]:
    out: list[tuple[str, Any]] = []
    if isinstance(obj, Mapping):
        for k, v in obj.items():
            key = f"{prefix}.{k}" if prefix else str(k)
            out.extend(_flatten_json(v, key))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            key = f"{prefix}.{i}" if prefix else str(i)
            out.extend(_flatten_json(v, key))
    else:
        out.append((prefix, obj))
    return out


def _number_or_none(x: Any) -> Optional[float]:
    try:
        val = float(x)
    except Exception:
        return None
    if math.isfinite(val):
        return val
    return None


def _load_thresholds(thr_json: Optional[Path]) -> tuple[Optional[float], Optional[float], Optional[float]]:
    """Return p_threshold, np_threshold, margin if discoverable."""
    if thr_json is None:
        return None, None, None
    if not thr_json.exists():
        raise FileNotFoundError(thr_json)

    with thr_json.open() as fh:
        obj = json.load(fh)

    p_thr = None
    np_thr = None
    margin = None
    flat = _flatten_json(obj)

    for key, value in flat:
        val = _number_or_none(value)
        if val is None:
            continue
        nk = _norm(key)
        if "margin" in nk or "delta" in nk:
            margin = val if margin is None else margin
            continue
        if "thr" not in nk and "cutoff" not in nk and "threshold" not in nk:
            continue
        # NP must be checked before P because "np" contains "p".
        if ("np" in nk or "nonpath" in nk or "nonpathogenic" in nk) and np_thr is None:
            np_thr = val
        elif ("p" in nk or "pathogenic" in nk) and "np" not in nk and "nonpath" not in nk and p_thr is None:
            p_thr = val
        elif p_thr is None:
            # Many chosen_thresholds.json files have a single scalar threshold.
            p_thr = val

    return p_thr, np_thr, margin


def _safe_numeric(s: pd.Series) -> pd.Series:
    out = pd.to_numeric(s, errors="coerce")
    if out.isna().any():
        bad = s[out.isna()].head(10).tolist()
        raise ValueError(f"Non-numeric probability values found, examples: {bad}")
    return out.astype(float)


def _get_gene_detected_from_h5ad(adata, gene: str = "KLRB1") -> Optional[np.ndarray]:
    if adata is None:
        return None
    var_names = pd.Index(map(str, adata.var_names))
    gene_matches = np.where(var_names.str.upper() == gene.upper())[0]
    if len(gene_matches) == 0:
        # Try gene_symbols column if present.
        for col in ("gene_symbols", "gene_symbol", "feature_name", "symbol"):
            if col in adata.var.columns:
                vals = pd.Index(map(str, adata.var[col]))
                gene_matches = np.where(vals.str.upper() == gene.upper())[0]
                if len(gene_matches):
                    break
    if len(gene_matches) == 0:
        return None

    x = adata.X[:, gene_matches[0]]
    if hasattr(x, "toarray"):
        x = x.toarray().ravel()
    else:
        x = np.asarray(x).ravel()
    return x > 0


def recalculate_calls(
    df: pd.DataFrame,
    p_col: Optional[str] = None,
    np_col: Optional[str] = None,
    p_threshold: float = 0.50,
    np_threshold: float = 0.50,
    margin: float = 0.02,
    cd161_detected: Optional[np.ndarray] = None,
    cd161_mode: str = "flag",
    output_col: str = "PNP_call_csf_fixed",
) -> pd.DataFrame:
    """Recalculate P/NP calls with symmetric decision rules."""
    out = df.copy()
    p_col = p_col or _find_col(out.columns, P_CANDIDATES, "P")
    np_col = np_col or _find_col(out.columns, NP_CANDIDATES, "NP")
    p_prob = _safe_numeric(out[p_col]).to_numpy()
    np_prob = _safe_numeric(out[np_col]).to_numpy()
    delta = p_prob - np_prob

    call = np.full(out.shape[0], "Uncertain", dtype=object)
    call[(p_prob >= p_threshold) & (delta >= margin)] = "P"
    call[(np_prob >= np_threshold) & ((-delta) >= margin)] = "NP"

    if cd161_detected is not None:
        if len(cd161_detected) != len(out):
            raise ValueError("Length of cd161_detected does not match the table length.")
        out["KLRB1_detected"] = np.asarray(cd161_detected, dtype=bool)
        if cd161_mode == "hard":
            # Historical behavior, retained only for comparison. Do not use by default for CSF.
            call[(call == "P") & (~out["KLRB1_detected"].to_numpy())] = "Uncertain_CD161dropout"
        elif cd161_mode != "flag":
            raise ValueError("cd161_mode must be 'flag' or 'hard'.")

    out["prob_P_used"] = p_prob
    out["prob_NP_used"] = np_prob
    out["delta_P_minus_NP"] = delta
    out[output_col] = call
    out["call_rule"] = (
        f"P if {p_col}>={p_threshold:.3f} and {p_col}-{np_col}>={margin:.3f}; "
        f"NP if {np_col}>={np_threshold:.3f} and {np_col}-{p_col}>={margin:.3f}; "
        "else Uncertain; CD161/KLRB1 is flag-only unless --cd161-mode hard"
    )
    return out


def _write_counts(df: pd.DataFrame, call_col: str, outdir: Path) -> None:
    counts = df[call_col].value_counts(dropna=False).rename_axis(call_col).reset_index(name="n")
    counts.to_csv(outdir / "counts_fixed_overall.tsv", sep="\t", index=False)
    for col in ("Sample", "sample", "source", "Source", "condition", "Condition", "donor", "Donor"):
        if col in df.columns:
            tab = pd.crosstab(df[col], df[call_col], dropna=False)
            tab.to_csv(outdir / f"counts_fixed_by_{col}.tsv", sep="\t")


def main() -> None:
    p = argparse.ArgumentParser(description="Recalculate CSF-safe P/NP calls from scANVI outputs.")
    p.add_argument("--h5ad", type=Path, default=None, help="Optional csf_ms_query_scored.h5ad")
    p.add_argument("--calls-tsv", type=Path, default=None, help="Optional csf_ms_calls.tsv")
    p.add_argument("--thr-json", type=Path, default=None, help="Optional chosen_thresholds.json")
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--p-col", default=None, help="P probability column if auto-detection fails")
    p.add_argument("--np-col", default=None, help="NP probability column if auto-detection fails")
    p.add_argument("--p-threshold", type=float, default=None, help="Override P threshold")
    p.add_argument("--np-threshold", type=float, default=None, help="Override NP threshold")
    p.add_argument("--margin", type=float, default=None, help="Override P-vs-NP probability margin")
    p.add_argument("--cd161-mode", choices=("flag", "hard"), default="flag",
                   help="Default flag keeps KLRB1 as QC only; hard suppresses P if KLRB1 undetected.")
    p.add_argument("--output-col", default="PNP_call_csf_fixed")
    args = p.parse_args()

    if args.h5ad is None and args.calls_tsv is None:
        raise SystemExit("Provide --h5ad and/or --calls-tsv.")
    if args.h5ad is not None and ad is None:
        raise SystemExit("anndata is not installed; use --calls-tsv only or install anndata.")

    args.outdir.mkdir(parents=True, exist_ok=True)
    json_p_thr, json_np_thr, json_margin = _load_thresholds(args.thr_json)
    p_thr = args.p_threshold if args.p_threshold is not None else (json_p_thr if json_p_thr is not None else 0.50)
    np_thr = args.np_threshold if args.np_threshold is not None else (json_np_thr if json_np_thr is not None else p_thr)
    margin = args.margin if args.margin is not None else (json_margin if json_margin is not None else 0.02)

    adata = None
    if args.h5ad is not None:
        adata = ad.read_h5ad(args.h5ad)
        base_df = adata.obs.copy()
    else:
        base_df = pd.read_csv(args.calls_tsv, sep="\t")

    if args.calls_tsv is not None:
        calls_df = pd.read_csv(args.calls_tsv, sep="\t")
        # Prefer exported calls TSV columns if they contain probabilities.
        try:
            _find_col(calls_df.columns, P_CANDIDATES, "P")
            _find_col(calls_df.columns, NP_CANDIDATES, "NP")
            base_df = calls_df
        except ValueError:
            if adata is None:
                raise
            # Keep adata.obs if TSV lacks probability columns.
            pass

    cd161_detected = _get_gene_detected_from_h5ad(adata, "KLRB1") if adata is not None else None
    fixed = recalculate_calls(
        base_df,
        p_col=args.p_col,
        np_col=args.np_col,
        p_threshold=p_thr,
        np_threshold=np_thr,
        margin=margin,
        cd161_detected=cd161_detected,
        cd161_mode=args.cd161_mode,
        output_col=args.output_col,
    )

    fixed.to_csv(args.outdir / "csf_ms_calls_csf_fixed.tsv", sep="\t", index=True)
    _write_counts(fixed, args.output_col, args.outdir)

    if adata is not None:
        # Align by index when possible, otherwise by row order.
        if fixed.index.equals(adata.obs.index):
            for col in fixed.columns:
                adata.obs[col] = fixed[col].values
        elif len(fixed) == adata.n_obs:
            for col in fixed.columns:
                adata.obs[col] = fixed[col].values
        else:
            raise ValueError("Fixed table length/index cannot be aligned to AnnData obs.")
        adata.write_h5ad(args.outdir / "csf_ms_query_scored_csf_fixed.h5ad")

    summary = fixed[args.output_col].value_counts(dropna=False).to_dict()
    print("Wrote CSF-safe calls to", args.outdir)
    print("Thresholds used:", {"p_threshold": p_thr, "np_threshold": np_thr, "margin": margin})
    print("Counts:", summary)


if __name__ == "__main__":
    main()
