#!/usr/bin/env python3
"""Apply the trained scANVI deployment model to public CSF data.

Patched CSF-safe version.

Key changes from the first draft:
- KLRB1/CD161 is recorded as a marker flag by default, not used as a hard
  filter. Sparse CSF scRNA-seq often drops KLRB1, so hard-filtering can remove
  true Th17-like cells before prediction.
- P and NP calls use separate thresholds. CSF-sensitive mode keeps P detection
  permissive while making NP calls more conservative, so borderline cells become
  ambiguous instead of being dumped into NP.
- P/NP probabilities are conditioned on the P and NP heads by default, regardless
  of the exact name of any reference unlabeled head.
- Optional CSF-only filtering uses real sample metadata/input paths, not the
  artificial source='csf_ms' tag.
- Additional diagnostics are written to make thresholding and marker-dropout
  behavior auditable.
"""
from __future__ import annotations

import argparse
import json
import re
import warnings
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
from anndata import AnnData
from scvi.model import SCANVI

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


CALL_CATEGORIES = ["P_only", "NP_only", "ambiguous"]
PALETTE = {
    "P_only": "#e83e8c",
    "NP_only": "#28a745",
    "ambiguous": "lightgray",
}

DEFAULT_CSF_INCLUDE_REGEX = r"\bCSF\b|cerebrospinal"
DEFAULT_CSF_EXCLUDE_REGEX = r"\bPBMC\b|\bblood\b|peripheral|serum|plasma"
DEFAULT_CSF_SEARCH_COLS = ",".join(
    [
        "Sample",
        "gsm_accession",
        "title",
        "source_name",
        "source_name_ch1",
        "characteristics_ch1",
        "characteristics_ch1_1",
        "characteristics_ch1_2",
        "characteristics_ch1_3",
        "characteristics_ch1_4",
        "characteristics_ch1_5",
        "characteristics_ch1_6",
        "input_path",
    ]
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model-dir", default="./scanvi_deploy_artifacts/scanvi_model_full")
    p.add_argument(
        "--ad-ref",
        default="./scanvi_kfold_and_deploy_reproducible/adata_hvg_scanvi_scored.h5ad",
    )
    p.add_argument(
        "--thr-json",
        default="./scanvi_kfold_and_deploy_reproducible/chosen_thresholds.json",
    )
    p.add_argument(
        "--query-h5ad",
        default="./public_datasets/GSE138266/prepared_query/query_prepared.h5ad",
    )
    p.add_argument("--outdir", default="./scanvi_apply_csf_ms_query_batch")
    p.add_argument("--query-max-epochs", type=int, default=20)
    p.add_argument("--n-neigh", type=int, default=15)
    p.add_argument("--batch-key", default="Sample")
    p.add_argument("--default-margin", type=float, default=0.10)

    # CSF sample selection. This is on by default because this script is for the
    # GSE138266 CSF query. If no CSF keywords are found, all cells are retained
    # and the filter report explains what happened.
    p.add_argument("--csf-only", dest="csf_only", action="store_true", default=True)
    p.add_argument("--no-csf-only", dest="csf_only", action="store_false")
    p.add_argument("--csf-include-regex", default=DEFAULT_CSF_INCLUDE_REGEX)
    p.add_argument("--csf-exclude-regex", default=DEFAULT_CSF_EXCLUDE_REGEX)
    p.add_argument(
        "--csf-search-cols",
        default=DEFAULT_CSF_SEARCH_COLS,
        help=(
            "Comma-separated obs columns searched for CSF/blood keywords. "
            "Use 'all' to search all metadata columns except source/label/call."
        ),
    )

    # Marker handling. The old --require-cd161 flag is intentionally kept as a
    # deprecated no-hard-filter alias because that was the likely source of CSF
    # dropout bias in the notebook command.
    p.add_argument("--gate-cd4-only", action="store_true", help="Deprecated alias for --cd4-mode filter")
    p.add_argument("--cd4-mode", choices=["off", "flag", "filter"], default="off")
    p.add_argument("--cd4-symbol", default="CD4")
    p.add_argument("--cd4-min-counts", type=float, default=1.0)
    p.add_argument(
        "--require-cd161",
        action="store_true",
        help=(
            "Deprecated. In this patched CSF workflow it records/uses the KLRB1 "
            "flag but does not hard-filter. Use --cd161-mode filter for a hard gate."
        ),
    )
    p.add_argument("--cd161-mode", choices=["off", "flag", "filter"], default="flag")
    p.add_argument("--cd161-symbol", default="KLRB1")
    p.add_argument("--cd161-min-counts", type=float, default=0.0)

    # Probability and threshold handling.
    p.add_argument(
        "--probability-mode",
        choices=["pnp_conditional", "raw", "auto"],
        default="pnp_conditional",
        help=(
            "pnp_conditional uses P/(P+NP) and NP/(P+NP); raw uses model head "
            "probabilities; auto conditions when non-P/NP heads exist."
        ),
    )
    p.add_argument("--p-threshold", type=float, default=None)
    p.add_argument("--np-threshold", type=float, default=None)
    p.add_argument("--margin-delta", type=float, default=None)
    p.add_argument(
        "--csf-sensitive",
        dest="csf_sensitive",
        action="store_true",
        default=True,
        help=(
            "Use CSF-sensitive defaults: P threshold no higher than 0.50, NP "
            "threshold at least 0.65 when not explicitly supplied, and margin no "
            "higher than 0.02. This prevents borderline CSF cells being overcalled NP."
        ),
    )
    p.add_argument(
        "--standard-thresholds",
        dest="csf_sensitive",
        action="store_false",
        help="Reproduce the original global threshold/margin behavior.",
    )

    p.add_argument(
        "--min-model-gene-overlap",
        type=int,
        default=1000,
        help="Fail before scArches training if fewer than this many model genes have real query counts.",
    )
    p.add_argument(
        "--min-model-gene-overlap-frac",
        type=float,
        default=0.05,
        help="Also fail if real model-gene overlap is below this fraction of model genes.",
    )

    p.add_argument(
        "--metadata-group-cols",
        default=(
            "disease,title,source_name,source_name_ch1,characteristics_ch1,"
            "characteristics_ch1_2,gsm_accession"
        ),
        help="Comma-separated obs columns to summarize if present",
    )
    return p.parse_args()


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def safe_filename(value: str, max_len: int = 120) -> str:
    out = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in str(value))
    return out[:max_len] if out else "value"


def find_symbol(var_index: pd.Index, symbol: str) -> str | None:
    if symbol in var_index:
        return symbol
    up = symbol.upper()
    m = {str(g).upper(): str(g) for g in var_index}
    return m.get(up, None)


GENE_ALIAS_COLUMNS = [
    "gene_symbol",
    "gene_symbols",
    "symbol",
    "symbols",
    "gene_name",
    "gene_names",
    "name",
    "feature_name",
    "feature_names",
    "gene",
    "genes",
    "gene_id",
    "gene_ids",
    "ensembl",
    "ensembl_id",
    "ensembl_ids",
    "feature_id",
    "feature_ids",
    "id",
    "ids",
]

HARDCODED_GENE_ALIASES = {
    # Useful when an external query stores Ensembl IDs but not symbols.
    "CD4": ["ENSG00000010610"],
    "KLRB1": ["ENSG00000111796"],
    "CCR6": ["ENSG00000112486"],
    "RORC": ["ENSG00000143365"],
    "IL23R": ["ENSG00000162594"],
    "IL17A": ["ENSG00000112115"],
    "IL17F": ["ENSG00000112116"],
    "IL22": ["ENSG00000127318"],
}


def normalize_gene_key(value: object) -> str | None:
    """Normalize gene identifiers for cross-dataset matching.

    This intentionally keeps the rule simple: human symbols are compared
    case-insensitively, and Ensembl gene versions are stripped.
    """
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass
    text = str(value).strip().strip('"').strip("'")
    if not text or text.lower() in {"nan", "none", "na", "null"}:
        return None
    text = text.split("|")[0].strip() if "|" in text else text
    m = re.match(r"^(ENS[A-Z]*G\d+)(?:\.\d+)?$", text, flags=re.I)
    if m:
        return m.group(1).upper()
    return text.upper()


def _alias_values(value: object) -> list[str]:
    if value is None:
        return []
    try:
        if pd.isna(value):
            return []
    except Exception:
        pass
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "na", "null"}:
        return []
    # Split only on common annotation separators; never split symbols such as HLA-DRA.
    parts = re.split(r"[|;,]", text)
    return [x.strip() for x in parts if x.strip()]


def aliases_for_var_position(ad_like: AnnData, pos: int) -> list[str]:
    aliases: list[str] = [str(ad_like.var_names[pos])]
    var = ad_like.var
    for col in GENE_ALIAS_COLUMNS:
        if col in var.columns:
            aliases.extend(_alias_values(var.iloc[pos][col]))
    # Keep order while removing duplicates/empty values.
    out: list[str] = []
    seen: set[str] = set()
    for alias in aliases:
        key = normalize_gene_key(alias)
        if key is None or key in seen:
            continue
        out.append(str(alias))
        seen.add(key)
    return out


def build_query_alias_map(ad_like: AnnData) -> dict[str, int]:
    alias_to_pos: dict[str, int] = {}
    for pos in range(ad_like.n_vars):
        for alias in aliases_for_var_position(ad_like, pos):
            key = normalize_gene_key(alias)
            if key is not None and key not in alias_to_pos:
                alias_to_pos[key] = pos
    return alias_to_pos


def reference_aliases_for_symbol(symbol: str, ad_ref: AnnData | None) -> list[str]:
    aliases: list[str] = [symbol]
    aliases.extend(HARDCODED_GENE_ALIASES.get(str(symbol).upper(), []))
    if ad_ref is not None and ad_ref.n_vars > 0:
        ref_symbol = find_symbol(ad_ref.var_names, str(symbol))
        if ref_symbol is not None:
            try:
                pos = int(ad_ref.var_names.get_loc(ref_symbol))
                aliases.extend(aliases_for_var_position(ad_ref, pos))
            except Exception:
                pass
    out: list[str] = []
    seen: set[str] = set()
    for alias in aliases:
        key = normalize_gene_key(alias)
        if key is not None and key not in seen:
            out.append(str(alias))
            seen.add(key)
    return out


def find_symbol_in_query(ad: AnnData, symbol: str, ad_ref: AnnData | None = None) -> str | None:
    direct = find_symbol(ad.var_names, symbol)
    if direct is not None:
        return direct
    alias_to_pos = build_query_alias_map(ad)
    for alias in reference_aliases_for_symbol(symbol, ad_ref):
        key = normalize_gene_key(alias)
        if key is not None and key in alias_to_pos:
            return str(ad.var_names[alias_to_pos[key]])
    return None


def get_counts_matrix(adata_like: AnnData):
    X = adata_like.layers["counts"] if "counts" in adata_like.layers.keys() else adata_like.X
    return X if sp.issparse(X) else sp.csr_matrix(X)


def marker_values(ad: AnnData, symbol: str, ad_ref: AnnData | None = None) -> tuple[np.ndarray | None, str | None]:
    sym = find_symbol_in_query(ad, symbol, ad_ref=ad_ref)
    if sym is None:
        return None, None
    X = get_counts_matrix(ad)
    gi = ad.var_names.get_loc(sym)
    if sp.issparse(X):
        vals = X[:, gi].toarray().ravel()
    else:
        vals = np.asarray(X[:, gi]).ravel()
    return vals, sym


def add_marker_flag(
    ad: AnnData,
    symbol: str,
    prefix: str,
    min_counts: float = 0.0,
    ad_ref: AnnData | None = None,
) -> tuple[np.ndarray | None, str | None]:
    vals, sym = marker_values(ad, symbol, ad_ref=ad_ref)
    count_col = f"{prefix}_counts"
    flag_col = f"{prefix}_positive"
    if vals is None:
        ad.obs[count_col] = np.nan
        ad.obs[flag_col] = pd.Categorical(["missing_gene"] * ad.n_obs)
        print(f"[marker] '{symbol}' not found; wrote {flag_col}=missing_gene")
        return None, None
    ad.obs[count_col] = vals
    ad.obs[flag_col] = pd.Categorical(np.where(vals > min_counts, "positive", "negative"))
    n_pos = int((vals > min_counts).sum())
    print(f"[marker] {prefix} ({sym}) positive: {n_pos:,} / {ad.n_obs:,}")
    return vals, sym


def apply_marker_modes(
    ad: AnnData,
    cd4_mode: str = "off",
    cd4_symbol: str = "CD4",
    cd4_min_counts: float = 1.0,
    cd161_mode: str = "flag",
    cd161_symbol: str = "KLRB1",
    cd161_min_counts: float = 0.0,
    ad_ref: AnnData | None = None,
) -> AnnData:
    ad = ad.copy()
    mask = np.ones(ad.n_obs, dtype=bool)

    if cd4_mode != "off":
        vals, _ = add_marker_flag(ad, cd4_symbol, "CD4", min_counts=cd4_min_counts, ad_ref=ad_ref)
        if cd4_mode == "filter" and vals is not None:
            mask &= vals > cd4_min_counts
    if cd161_mode != "off":
        vals, _ = add_marker_flag(ad, cd161_symbol, "KLRB1", min_counts=cd161_min_counts, ad_ref=ad_ref)
        if cd161_mode == "filter" and vals is not None:
            mask &= vals > cd161_min_counts

    if cd4_mode == "filter" or cd161_mode == "filter":
        print(f"[gate] hard marker filter kept {int(mask.sum()):,} / {ad.n_obs:,} cells")
        ad = ad[mask].copy()
    else:
        print(f"[gate] no hard marker filter applied; retained {ad.n_obs:,} cells")
    return ad


def _columns_to_search(obs: pd.DataFrame, cols_arg: str) -> list[str]:
    if cols_arg.strip().lower() == "all":
        skip = {"source", "label", "call"}
        return [c for c in obs.columns if c not in skip]
    return [c.strip() for c in cols_arg.split(",") if c.strip() in obs.columns]


def _combined_obs_text(obs: pd.DataFrame, cols: Iterable[str]) -> pd.Series:
    cols = list(cols)
    if not cols:
        return pd.Series([""] * obs.shape[0], index=obs.index, dtype="object")
    tmp = obs[cols].copy()
    for c in tmp.columns:
        tmp[c] = tmp[c].astype(str).replace({"nan": "", "None": ""})
    return tmp.apply(lambda row: " | ".join(row.values.astype(str)), axis=1)


def filter_to_csf_if_possible(
    ad: AnnData,
    include_regex: str,
    exclude_regex: str,
    search_cols_arg: str,
    outdir: Path,
) -> AnnData:
    ad = ad.copy()
    cols = _columns_to_search(ad.obs, search_cols_arg)
    text = _combined_obs_text(ad.obs, cols)

    include = text.str.contains(include_regex, case=False, regex=True, na=False) if include_regex else pd.Series(False, index=ad.obs_names)
    exclude = text.str.contains(exclude_regex, case=False, regex=True, na=False) if exclude_regex else pd.Series(False, index=ad.obs_names)
    keep = include & ~exclude

    ad.obs["csf_include_match"] = include.values
    ad.obs["csf_exclude_match"] = exclude.values
    ad.obs["csf_filter_keep"] = keep.values

    report = pd.DataFrame(
        [
            {
                "n_cells_before": ad.n_obs,
                "searched_columns": ",".join(cols),
                "include_regex": include_regex,
                "exclude_regex": exclude_regex,
                "include_matches": int(include.sum()),
                "exclude_matches": int(exclude.sum()),
                "kept_by_csf_filter": int(keep.sum()),
                "filter_applied": bool(keep.sum() > 0),
            }
        ]
    )
    report.to_csv(outdir / "csf_filter_report.tsv", sep="\t", index=False)

    if keep.sum() > 0:
        print(f"[csf] kept CSF-metadata cells {int(keep.sum()):,} / {ad.n_obs:,}")
        return ad[keep.values].copy()

    print("[csf] no CSF keyword matches found in selected metadata; retaining all cells")
    ad.obs["csf_filter_keep"] = True
    return ad


def write_gene_alignment_diagnostics(
    outdir: Path,
    ad_like: AnnData,
    ad_ref: AnnData | None,
    report: pd.DataFrame,
) -> None:
    ensure_dir(outdir)
    report.to_csv(outdir / "gene_alignment_report.tsv", sep="\t", index=False)
    summary = pd.DataFrame(
        [
            {
                "query_n_vars": ad_like.n_vars,
                "reference_n_vars": ad_ref.n_vars if ad_ref is not None else np.nan,
                "matched_model_genes": int(report["matched"].sum()),
                "missing_model_genes": int((~report["matched"]).sum()),
                "query_var_columns": ",".join(map(str, ad_like.var.columns)),
                "reference_var_columns": ",".join(map(str, ad_ref.var.columns)) if ad_ref is not None else "",
                "first_query_var_names": ",".join(map(str, ad_like.var_names[:20])),
                "first_reference_var_names": ",".join(map(str, ad_ref.var_names[:20])) if ad_ref is not None else "",
            }
        ]
    )
    summary.to_csv(outdir / "gene_alignment_summary.tsv", sep="\t", index=False)
    ad_like.var.head(100).to_csv(outdir / "query_var_head.tsv", sep="\t")
    if ad_ref is not None:
        ad_ref.var.head(100).to_csv(outdir / "reference_var_head.tsv", sep="\t")


def align_to_model_genes(
    ad_like: AnnData,
    model_genes: list[str],
    ad_ref: AnnData | None = None,
    outdir: Path | None = None,
) -> tuple[AnnData, list[str], list[str]]:
    """Return query counts ordered exactly as the deployed model genes.

    Public GEO objects often store Ensembl IDs while the trained model uses gene
    symbols.  This aligner therefore matches by direct var_names first, then by
    aliases stored in query/ref var columns such as gene_ids, gene_symbol, or
    ensembl_id.  If no overlap remains, diagnostics are written before raising.
    """
    if ad_ref is not None and len(model_genes) != ad_ref.n_vars:
        print(
            f"[warn] reference var count ({ad_ref.n_vars}) differs from model_genes "
            f"({len(model_genes)}); alias matching will use available positions."
        )

    query_alias_to_pos = build_query_alias_map(ad_like)
    ref_pos_by_gene = {str(g): i for i, g in enumerate(ad_ref.var_names)} if ad_ref is not None else {}

    matched_positions: list[int] = []
    query_positions: list[int] = []
    present: list[str] = []
    missing: list[str] = []
    rows: list[dict[str, object]] = []

    for model_pos, gene in enumerate(model_genes):
        aliases: list[str] = [str(gene)]
        aliases.extend(HARDCODED_GENE_ALIASES.get(str(gene).upper(), []))
        if ad_ref is not None:
            ref_pos = model_pos if model_pos < ad_ref.n_vars and str(ad_ref.var_names[model_pos]) == str(gene) else ref_pos_by_gene.get(str(gene))
            if ref_pos is not None:
                aliases.extend(aliases_for_var_position(ad_ref, int(ref_pos)))

        qpos: int | None = None
        matched_by: str | None = None
        for alias in aliases:
            key = normalize_gene_key(alias)
            if key is not None and key in query_alias_to_pos:
                qpos = query_alias_to_pos[key]
                matched_by = str(alias)
                break

        if qpos is None:
            missing.append(str(gene))
            rows.append(
                {
                    "model_gene": str(gene),
                    "matched": False,
                    "query_var_name": "",
                    "query_var_index": "",
                    "matched_by_alias": "",
                }
            )
        else:
            matched_positions.append(model_pos)
            query_positions.append(qpos)
            present.append(str(gene))
            rows.append(
                {
                    "model_gene": str(gene),
                    "matched": True,
                    "query_var_name": str(ad_like.var_names[qpos]),
                    "query_var_index": int(qpos),
                    "matched_by_alias": matched_by or str(gene),
                }
            )

    report = pd.DataFrame(rows)
    if outdir is not None:
        write_gene_alignment_diagnostics(Path(outdir), ad_like, ad_ref, report)

    if len(present) == 0:
        msg = (
            "No overlap with model genes after direct and alias-based matching. "
            f"Query first var names: {list(map(str, ad_like.var_names[:10]))}. "
            f"Query var columns: {list(map(str, ad_like.var.columns))}. "
            "Inspect gene_alignment_summary.tsv and query_var_head.tsv in the output directory."
        )
        raise ValueError(msg)

    X = get_counts_matrix(ad_like)
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr()

    X_sub = X[:, query_positions].tocoo()
    out_cols = np.asarray(matched_positions, dtype=np.int64)[X_sub.col]
    X_model = sp.coo_matrix(
        (X_sub.data, (X_sub.row, out_cols)),
        shape=(ad_like.n_obs, len(model_genes)),
        dtype=X.dtype,
    ).tocsr()

    var = pd.DataFrame(index=pd.Index(model_genes, name="gene"))
    var["query_gene_matched"] = False
    var["query_var_name"] = ""
    var["query_var_index"] = -1
    for row in rows:
        if row["matched"]:
            gene = str(row["model_gene"])
            var.loc[gene, "query_gene_matched"] = True
            var.loc[gene, "query_var_name"] = str(row["query_var_name"])
            var.loc[gene, "query_var_index"] = int(row["query_var_index"])

    ad_out = AnnData(X=X_model, obs=ad_like.obs.copy(), var=var)
    return ad_out, present, missing


def _json_float(thr_info: dict, keys: Iterable[str], default: float) -> float:
    for key in keys:
        if key in thr_info and thr_info[key] is not None:
            return float(thr_info[key])
    return float(default)


def resolve_thresholds(args: argparse.Namespace, thr_info: dict) -> tuple[dict, dict]:
    base_p = _json_float(thr_info, ["thr_P", "threshold_P", "p_threshold", "threshold"], 0.5)
    base_np = _json_float(thr_info, ["thr_NP", "threshold_NP", "np_threshold", "threshold"], base_p)
    base_margin = _json_float(thr_info, ["margin_delta", "margin", "delta"], args.default_margin)
    if base_margin < 0:
        print(f"[threshold] negative margin in JSON ({base_margin:.3f}); using 0")
        base_margin = 0.0

    chosen_p = float(args.p_threshold) if args.p_threshold is not None else base_p
    chosen_np = float(args.np_threshold) if args.np_threshold is not None else base_np
    chosen_margin = float(args.margin_delta) if args.margin_delta is not None else base_margin

    if args.csf_sensitive:
        if args.p_threshold is None:
            chosen_p = min(chosen_p, 0.50)
        if args.np_threshold is None:
            chosen_np = max(chosen_np, 0.65)
        if args.margin_delta is None:
            chosen_margin = min(chosen_margin, 0.02)

    chosen = {
        "p_threshold": float(chosen_p),
        "np_threshold": float(chosen_np),
        "margin_delta": float(chosen_margin),
        "csf_sensitive": bool(args.csf_sensitive),
    }
    standard = {
        "p_threshold": float(base_p),
        "np_threshold": float(base_np),
        "margin_delta": float(base_margin),
        "csf_sensitive": False,
    }
    return chosen, standard


def assign_calls_to_obs(
    ad_like: AnnData,
    p_threshold: float,
    np_threshold: float,
    margin_delta: float = 0.0,
    out_col: str = "call",
) -> None:
    Pp = ad_like.obs["P_prob"].astype(float).to_numpy()
    NPp = ad_like.obs["NP_prob"].astype(float).to_numpy()
    delta = Pp - NPp
    calls = np.full(ad_like.n_obs, "ambiguous", dtype=object)

    mP = (Pp >= p_threshold) & (delta >= margin_delta)
    mNP = (NPp >= np_threshold) & ((-delta) >= margin_delta)

    both = mP & mNP
    if np.any(both):
        # This should not happen when margin_delta >= 0 and probabilities are
        # P/NP-conditioned, but keep deterministic behavior for raw/negative-margin use.
        mP[both] = Pp[both] >= NPp[both]
        mNP[both] = ~mP[both]

    calls[mP] = "P_only"
    calls[mNP] = "NP_only"
    ad_like.obs[out_col] = pd.Categorical(calls, categories=CALL_CATEGORIES)

    if out_col == "call":
        ad_like.obs["PNP_delta"] = delta
        ad_like.obs["PNP_abs_delta"] = np.abs(delta)
        ad_like.obs["called_P_threshold"] = p_threshold
        ad_like.obs["called_NP_threshold"] = np_threshold
        ad_like.obs["called_margin_delta"] = margin_delta


def infer_reference_unlabeled(ad_ref: AnnData) -> str:
    ref_label_cats = ad_ref.obs["label"].cat.categories if "label" in ad_ref.obs else None
    if ref_label_cats is None:
        raise ValueError("ad_ref.obs['label'] is missing; reference must carry label categories.")
    for c in ref_label_cats:
        if str(c) not in {"P", "NP"}:
            return str(c)
    raise ValueError("Could not infer the unlabeled category from the reference labels.")


def _safe_prob_col(name: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_]+", "_", str(name)).strip("_")
    return safe or "unnamed"


def attach_probs_P_NP(model, ad_like: AnnData, probability_mode: str = "pnp_conditional") -> pd.DataFrame:
    probs = model.predict(ad_like, soft=True)
    if not isinstance(probs, pd.DataFrame):
        raise TypeError(
            "model.predict(..., soft=True) did not return a DataFrame with label columns; "
            "cannot identify P and NP heads safely."
        )
    probs = probs.copy()
    probs.columns = [str(c) for c in probs.columns]
    cols = list(probs.columns)
    if not {"P", "NP"}.issubset(cols):
        raise ValueError(f"Expected 'P' and 'NP' in prediction columns, got {cols}")

    for col in cols:
        ad_like.obs[f"prob_raw_{_safe_prob_col(col)}"] = probs[col].to_numpy(dtype=float)

    P_raw = probs["P"].to_numpy(dtype=float)
    NP_raw = probs["NP"].to_numpy(dtype=float)
    non_pnp_cols = [c for c in cols if c not in {"P", "NP"}]
    if non_pnp_cols:
        non_pnp = probs[non_pnp_cols].sum(axis=1).to_numpy(dtype=float)
    else:
        non_pnp = np.zeros(ad_like.n_obs, dtype=float)

    denom = P_raw + NP_raw
    if probability_mode == "auto":
        use_conditioned = bool(non_pnp_cols)
    elif probability_mode == "pnp_conditional":
        use_conditioned = True
    else:
        use_conditioned = False

    if use_conditioned:
        safe = denom > 0
        P = np.full_like(P_raw, 0.5, dtype=float)
        NP = np.full_like(NP_raw, 0.5, dtype=float)
        P[safe] = P_raw[safe] / denom[safe]
        NP[safe] = NP_raw[safe] / denom[safe]
        mode_used = "pnp_conditional"
    else:
        P, NP = P_raw, NP_raw
        mode_used = "raw"

    ad_like.obs["P_prob_raw"] = P_raw
    ad_like.obs["NP_prob_raw"] = NP_raw
    ad_like.obs["PNP_joint_prob_raw"] = denom
    ad_like.obs["non_PNP_prob_raw"] = non_pnp
    ad_like.obs["P_prob"] = P
    ad_like.obs["NP_prob"] = NP
    ad_like.obs["probability_mode_used"] = mode_used
    if cols:
        ad_like.obs["predicted_head_raw"] = probs.idxmax(axis=1).astype(str).values
    return probs


def choose_accelerator() -> tuple[str, int]:
    if torch.cuda.is_available():
        return "gpu", 1
    return "cpu", 1


def plot_global_umaps(ad_query: AnnData, outdir: Path) -> None:
    if "X_umap" not in ad_query.obsm:
        return
    sc.pl.umap(ad_query, color=["source", "call"], size=20, wspace=0.4, show=False)
    plt.savefig(outdir / "umap_source_call.png", dpi=240, bbox_inches="tight")
    plt.savefig(outdir / "umap_source_call.pdf", bbox_inches="tight")
    plt.close("all")

    for color in ["P_prob", "NP_prob", "PNP_delta", "KLRB1_positive", "CD4_positive"]:
        if color not in ad_query.obs:
            continue
        try:
            sc.pl.umap(ad_query, color=color, size=20, show=False)
            plt.savefig(outdir / f"umap_{color}.png", dpi=240, bbox_inches="tight")
            plt.savefig(outdir / f"umap_{color}.pdf", bbox_inches="tight")
            plt.close("all")
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] UMAP plot failed for {color}: {exc}")


def plot_probability_scatter(ad_query: AnnData, outdir: Path) -> None:
    plt.figure(figsize=(5, 5))
    plt.scatter(ad_query.obs["P_prob"], ad_query.obs["NP_prob"], s=6, alpha=0.5)
    p_thr = float(ad_query.uns["thresholds_used"]["p_threshold"])
    np_thr = float(ad_query.uns["thresholds_used"]["np_threshold"])
    margin_used = float(ad_query.uns["thresholds_used"]["margin_delta"])
    plt.axvline(p_thr, ls="--", c="k")
    plt.axhline(np_thr, ls="--", c="k")
    plt.xlabel("P_prob")
    plt.ylabel("NP_prob")
    plt.title(f"CSF: P vs NP (P_thr={p_thr:.2f}, NP_thr={np_thr:.2f}, margin={margin_used:.2f})")
    plt.tight_layout()
    plt.savefig(outdir / "scatter_P_vs_NP_all.png", dpi=240)
    plt.savefig(outdir / "scatter_P_vs_NP_all.pdf")
    plt.close("all")

    plt.figure(figsize=(5, 4))
    plt.hist(ad_query.obs["PNP_delta"].astype(float), bins=60)
    plt.axvline(margin_used, ls="--", c="k")
    plt.axvline(-margin_used, ls="--", c="k")
    plt.xlabel("P_prob - NP_prob")
    plt.ylabel("cells")
    plt.title("CSF P/NP margin distribution")
    plt.tight_layout()
    plt.savefig(outdir / "hist_PNP_delta.png", dpi=240)
    plt.savefig(outdir / "hist_PNP_delta.pdf")
    plt.close("all")


def plot_umap_per_group(
    ad_query: AnnData,
    group_col: str,
    outdir: Path,
    use_rep: str = "X_scanvi",
    n_neighbors: int = 15,
    max_groups: int = 24,
) -> None:
    if group_col not in ad_query.obs:
        return
    group_dir = outdir / f"per_{group_col}"
    ensure_dir(group_dir)
    values = [str(x) for x in pd.unique(ad_query.obs[group_col].astype(str)) if str(x) != "nan"]
    for value in values[:max_groups]:
        A = ad_query[ad_query.obs[group_col].astype(str) == value].copy()
        if A.n_obs < 20:
            continue
        sc.pp.neighbors(A, use_rep=use_rep, n_neighbors=min(n_neighbors, max(2, A.n_obs - 1)))
        sc.tl.umap(A)
        sc.pl.umap(
            A,
            color="call",
            palette=PALETTE,
            na_color="lightgray",
            size=10,
            title=f"{group_col}: {value}",
            show=False,
        )
        out_name = safe_filename(value)
        plt.savefig(group_dir / f"umap_{out_name}.png", dpi=300, bbox_inches="tight")
        plt.savefig(group_dir / f"umap_{out_name}.pdf", bbox_inches="tight")
        plt.close("all")


def _counts_by(obs: pd.DataFrame, cols: list[str], call_col: str = "call") -> pd.DataFrame:
    return (
        obs.groupby(cols + [call_col], observed=True)
        .size()
        .unstack(fill_value=0)
        .reindex(columns=CALL_CATEGORIES, fill_value=0)
    )


def save_summaries(ad_query: AnnData, outdir: Path, metadata_group_cols: list[str]) -> None:
    _counts_by(ad_query.obs, ["Sample"]).to_csv(outdir / "counts_by_sample.tsv", sep="\t")

    if "source" in ad_query.obs:
        _counts_by(ad_query.obs, ["source"]).to_csv(outdir / "counts_by_source.tsv", sep="\t")

    for col in metadata_group_cols:
        if col not in ad_query.obs:
            continue
        try:
            _counts_by(ad_query.obs, [col]).to_csv(outdir / f"counts_by_{safe_filename(col)}.tsv", sep="\t")
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] summary failed for {col}: {exc}")

    if "call_standard" in ad_query.obs:
        standard = (
            ad_query.obs.groupby(["Sample", "call_standard"], observed=True)
            .size()
            .unstack(fill_value=0)
            .reindex(columns=CALL_CATEGORIES, fill_value=0)
        )
        standard.to_csv(outdir / "counts_by_sample_standard_thresholds.tsv", sep="\t")


def save_probability_diagnostics(ad_query: AnnData, outdir: Path) -> None:
    score_cols = [
        c
        for c in [
            "P_prob",
            "NP_prob",
            "PNP_delta",
            "P_prob_raw",
            "NP_prob_raw",
            "PNP_joint_prob_raw",
            "non_PNP_prob_raw",
        ]
        if c in ad_query.obs
    ]
    if score_cols:
        q = ad_query.obs[score_cols].astype(float).quantile([0, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 1.0]).T
        q.to_csv(outdir / "probability_quantiles.tsv", sep="\t")
        by_call = ad_query.obs.groupby("call", observed=True)[score_cols].agg(["count", "mean", "median", "min", "max"])
        by_call.to_csv(outdir / "probability_by_call.tsv", sep="\t")

    marker_cols = [c for c in ["CD4_positive", "KLRB1_positive"] if c in ad_query.obs]
    rows = []
    for marker in marker_cols:
        tab = pd.crosstab(ad_query.obs["call"], ad_query.obs[marker], dropna=False)
        tab.insert(0, "marker", marker)
        rows.append(tab.reset_index())
    if rows:
        pd.concat(rows, ignore_index=True).to_csv(outdir / "marker_by_call.tsv", sep="\t", index=False)

    pd.DataFrame([ad_query.uns.get("thresholds_used", {})]).to_csv(outdir / "thresholds_used.tsv", sep="\t", index=False)
    pd.DataFrame([ad_query.uns.get("standard_thresholds", {})]).to_csv(outdir / "thresholds_standard.tsv", sep="\t", index=False)


def save_calls_table(ad_query: AnnData, outdir: Path) -> None:
    preferred = [
        "source",
        "Sample",
        "gsm_accession",
        "title",
        "source_name",
        "source_name_ch1",
        "disease",
        "characteristics_ch1",
        "characteristics_ch1_2",
        "csf_include_match",
        "csf_exclude_match",
        "CD4_counts",
        "CD4_positive",
        "KLRB1_counts",
        "KLRB1_positive",
        "P_prob",
        "NP_prob",
        "PNP_delta",
        "P_prob_raw",
        "NP_prob_raw",
        "PNP_joint_prob_raw",
        "non_PNP_prob_raw",
        "predicted_head_raw",
        "probability_mode_used",
        "call",
        "call_standard",
        "called_P_threshold",
        "called_NP_threshold",
        "called_margin_delta",
    ]
    keep_cols = [c for c in preferred if c in ad_query.obs.columns]
    # Include any extra raw probability columns not already in preferred.
    for c in ad_query.obs.columns:
        if c.startswith("prob_raw_") and c not in keep_cols:
            keep_cols.append(c)
    ad_query.obs[keep_cols].to_csv(outdir / "csf_ms_calls.tsv", sep="\t")


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)
    sc.set_figure_params(dpi=100, dpi_save=300)

    if args.gate_cd4_only:
        print("[gate] --gate-cd4-only is deprecated; using --cd4-mode filter")
        args.cd4_mode = "filter"
    if args.require_cd161 and args.cd161_mode == "off":
        args.cd161_mode = "flag"
    if args.require_cd161:
        print(
            "[gate] --require-cd161 is deprecated in this CSF-safe script; "
            "KLRB1/CD161 will be recorded but not hard-filtered unless --cd161-mode filter is set."
        )

    model_dir = Path(args.model_dir)
    if not model_dir.exists():
        alt = Path("./scanvi_kfold_and_deploy_reproducible/scanvi_model_full")
        if alt.exists():
            print(f"[model] provided model dir not found, falling back to: {alt}")
            model_dir = alt

    print(f"[load] reference AnnData: {args.ad_ref}")
    ad_ref = sc.read_h5ad(args.ad_ref)
    model_genes = ad_ref.var_names.tolist()
    print(f"[ref] genes={len(model_genes)}")

    print(f"[model] loading deploy model: {model_dir}")
    scanvi_ref = SCANVI.load(str(model_dir), adata=ad_ref)
    print("[model] SCANVI loaded successfully.")

    with open(args.thr_json) as f:
        thr_info = json.load(f)
    thresholds_used, standard_thresholds = resolve_thresholds(args, thr_info)
    print(
        "[threshold] used "
        f"P={thresholds_used['p_threshold']:.3f} | "
        f"NP={thresholds_used['np_threshold']:.3f} | "
        f"margin={thresholds_used['margin_delta']:.3f} | "
        f"csf_sensitive={thresholds_used['csf_sensitive']}"
    )
    print(
        "[threshold] standard/reference "
        f"P={standard_thresholds['p_threshold']:.3f} | "
        f"NP={standard_thresholds['np_threshold']:.3f} | "
        f"margin={standard_thresholds['margin_delta']:.3f}"
    )

    print(f"[load] query AnnData: {args.query_h5ad}")
    ad_query_raw = sc.read_h5ad(args.query_h5ad)
    if args.batch_key not in ad_query_raw.obs:
        ad_query_raw.obs[args.batch_key] = ad_query_raw.obs.get("source", "csf_ms")
    ad_query_raw.obs[args.batch_key] = ad_query_raw.obs[args.batch_key].astype(str)

    if args.csf_only:
        ad_query_raw = filter_to_csf_if_possible(
            ad_query_raw,
            include_regex=args.csf_include_regex,
            exclude_regex=args.csf_exclude_regex,
            search_cols_arg=args.csf_search_cols,
            outdir=outdir,
        )
    else:
        print("[csf] CSF-only metadata filter disabled")

    ad_query_raw = apply_marker_modes(
        ad_query_raw,
        cd4_mode=args.cd4_mode,
        cd4_symbol=args.cd4_symbol,
        cd4_min_counts=args.cd4_min_counts,
        cd161_mode=args.cd161_mode,
        cd161_symbol=args.cd161_symbol,
        cd161_min_counts=args.cd161_min_counts,
        ad_ref=ad_ref,
    )

    ref_unlabeled = infer_reference_unlabeled(ad_ref)
    print(f"[labels] Reference unlabeled category = '{ref_unlabeled}'")

    ref_label_cats = ad_ref.obs["label"].cat.categories
    ad_query_raw.obs["label"] = pd.Categorical([ref_unlabeled] * ad_query_raw.n_obs, categories=ref_label_cats)

    ad_query, present, missing = align_to_model_genes(ad_query_raw, model_genes, ad_ref=ad_ref, outdir=outdir)
    ad_query.layers["counts"] = ad_query.X.copy()
    ad_query.obs[args.batch_key] = ad_query.obs[args.batch_key].astype("category")
    ad_query.obs["label"] = pd.Categorical(ad_query.obs["label"], categories=ref_label_cats)
    print(f"[genes] overlap={len(present):,} | missing={len(missing):,}")
    overlap_frac = len(present) / max(1, len(model_genes))
    min_overlap = int(args.min_model_gene_overlap)
    min_frac = float(args.min_model_gene_overlap_frac)
    if len(present) < min_overlap or overlap_frac < min_frac:
        raise ValueError(
            "Too few real query genes overlap the trained model: "
            f"{len(present):,}/{len(model_genes):,} ({overlap_frac:.3%}). "
            "This usually means the query uses Ensembl IDs while the reference/model uses gene symbols, "
            "or the count matrix was parsed with the wrong feature axis. "
            "Do not trust predictions from a query with mostly zero-filled model genes. "
            "Repair gene identifiers first; see gene_alignment_summary.tsv and query_var_head.tsv in the output directory."
        )

    accelerator, devices = choose_accelerator()
    if hasattr(SCANVI, "prepare_query_anndata") and hasattr(SCANVI, "load_query_data"):
        SCANVI.prepare_query_anndata(ad_query, scanvi_ref)
        qmodel = SCANVI.load_query_data(ad_query, scanvi_ref)
        qmodel.train(max_epochs=args.query_max_epochs, accelerator=accelerator, devices=devices)
        probs_df = attach_probs_P_NP(qmodel, ad_query, probability_mode=args.probability_mode)
        ad_query.obsm["X_scanvi"] = qmodel.get_latent_representation(ad_query)
        query_model_dir = outdir / "scanvi_query_model"
        qmodel.save(str(query_model_dir), overwrite=True)
        print(f"[query] adapted with scArches -> {query_model_dir}")
    else:
        probs_df = attach_probs_P_NP(scanvi_ref, ad_query, probability_mode=args.probability_mode)
        ad_query.obsm["X_scanvi"] = scanvi_ref.get_latent_representation(ad_query)
        print("[query] projected with reference model (no adaptation)")

    print(f"[predict] columns: {list(probs_df.columns)}")
    assign_calls_to_obs(
        ad_query,
        p_threshold=thresholds_used["p_threshold"],
        np_threshold=thresholds_used["np_threshold"],
        margin_delta=thresholds_used["margin_delta"],
        out_col="call",
    )
    assign_calls_to_obs(
        ad_query,
        p_threshold=standard_thresholds["p_threshold"],
        np_threshold=standard_thresholds["np_threshold"],
        margin_delta=standard_thresholds["margin_delta"],
        out_col="call_standard",
    )

    ad_query.uns["thresholds_used"] = thresholds_used
    ad_query.uns["standard_thresholds"] = standard_thresholds
    ad_query.uns["model_gene_overlap"] = {
        "present": len(present),
        "missing": len(missing),
    }
    ad_query.uns["probability_mode_requested"] = args.probability_mode

    print("[calls] CSF-safe counts")
    print(ad_query.obs["call"].value_counts().reindex(CALL_CATEGORIES, fill_value=0).to_string())
    print("[calls] standard-threshold counts")
    print(ad_query.obs["call_standard"].value_counts().reindex(CALL_CATEGORIES, fill_value=0).to_string())

    if ad_query.n_obs >= 3:
        n_neighbors = min(args.n_neigh, max(2, ad_query.n_obs - 1))
        sc.pp.neighbors(ad_query, use_rep="X_scanvi", n_neighbors=n_neighbors)
        sc.tl.umap(ad_query)
        plot_global_umaps(ad_query, outdir)
        plot_umap_per_group(ad_query, "source", outdir, n_neighbors=args.n_neigh)
        plot_umap_per_group(ad_query, "Sample", outdir, n_neighbors=args.n_neigh)
        for col in [c.strip() for c in args.metadata_group_cols.split(",") if c.strip()]:
            plot_umap_per_group(ad_query, col, outdir, n_neighbors=args.n_neigh)
    else:
        print("[umap] fewer than 3 cells; skipping neighbors/UMAP")

    plot_probability_scatter(ad_query, outdir)

    meta_cols = [c.strip() for c in args.metadata_group_cols.split(",") if c.strip()]
    save_summaries(ad_query, outdir, meta_cols)
    save_probability_diagnostics(ad_query, outdir)
    save_calls_table(ad_query, outdir)

    ad_query.write_h5ad(outdir / "csf_ms_query_scored.h5ad")
    print(f"[done] outputs written to {outdir}")


if __name__ == "__main__":
    main()
