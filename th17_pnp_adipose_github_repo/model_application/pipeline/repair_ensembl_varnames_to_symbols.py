#!/usr/bin/env python3
"""Repair an AnnData object whose var_names are Ensembl IDs by renaming to gene symbols.

This is useful for public GEO matrices such as GSE155960 where the query object
may contain Ensembl IDs (ENSG...) while a trained scANVI model/reference uses
human gene symbols.  The script can build the Ensembl->symbol map from a GTF,
from a two-column TSV/CSV, and/or from alias columns in a reference h5ad.

It writes a new h5ad, a per-gene renaming table, and a summary table.
"""
from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path
from typing import Iterable

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ALIAS_COLUMNS = [
    "gene_id", "gene_ids", "ensembl", "ensembl_id", "ensembl_ids",
    "feature_id", "feature_ids", "id", "ids",
]
SYMBOL_COLUMNS = [
    "gene_symbol", "gene_symbols", "symbol", "symbols", "gene_name",
    "gene_names", "name", "feature_name", "feature_names", "gene", "genes",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input-h5ad", required=True, help="Input query_prepared.h5ad")
    p.add_argument("--output-h5ad", required=True, help="Output h5ad with gene-symbol var_names")
    p.add_argument("--ad-ref", default=None, help="Optional reference h5ad; used for overlap report and possible Ensembl aliases")
    p.add_argument("--gtf", default=None, help="Optional GTF/GTF.GZ with gene_id and gene_name attributes")
    p.add_argument("--map-tsv", default=None, help="Optional TSV/CSV with Ensembl IDs and gene symbols")
    p.add_argument("--ensembl-col", default="auto", help="Column in --map-tsv containing Ensembl IDs")
    p.add_argument("--symbol-col", default="auto", help="Column in --map-tsv containing gene symbols")
    p.add_argument("--outdir", default=None, help="Diagnostics directory; default: output_h5ad parent")
    p.add_argument("--min-model-overlap", type=int, default=1000, help="Fail if reference overlap after repair is below this count")
    p.add_argument("--keep-unmapped", action="store_true", default=True, help="Keep unmapped genes with original IDs/names")
    p.add_argument("--drop-unmapped", dest="keep_unmapped", action="store_false", help="Drop genes that could not be mapped to symbols")
    p.add_argument("--max-original-names", type=int, default=50, help="Max original feature names stored per collapsed gene")
    return p.parse_args()


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def strip_ensembl_version(x: object) -> str | None:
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
    # Common formats: ENSG000...; ENSG000....5; ENSG000...|SYMBOL
    if "|" in s:
        s = s.split("|", 1)[0].strip()
    m = re.match(r"^(ENS[A-Z]*G\d+)(?:\.\d+)?(?:-\d+)?$", s, flags=re.I)
    if not m:
        return None
    return m.group(1).upper()


def is_ensembl_like(x: object) -> bool:
    return strip_ensembl_version(x) is not None


def clean_symbol(x: object) -> str | None:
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
    # If a combined field has ENSG|SYMBOL, keep the right side as symbol.
    if "|" in s:
        parts = [p.strip() for p in s.split("|") if p.strip()]
        non_ens = [p for p in parts if not is_ensembl_like(p)]
        if non_ens:
            s = non_ens[-1]
    return s


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def parse_gtf_attributes(attr: str) -> dict[str, str]:
    out: dict[str, str] = {}
    # GTF style: key "value";
    for key, val in re.findall(r'(\S+)\s+"([^"]*)"\s*;', attr):
        out[key] = val
    # GFF-ish fallback: key=value;
    if not out and "=" in attr:
        for item in attr.split(";"):
            if "=" in item:
                key, val = item.split("=", 1)
                out[key.strip()] = val.strip()
    return out


def load_gtf_map(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    if path is None or not path.exists():
        return mapping
    print(f"[map] parsing GTF: {path}")
    with open_text(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            feature = fields[2]
            # Prefer gene features, but accept transcript/exon lines if gene lines are absent.
            if feature not in {"gene", "transcript", "exon"}:
                continue
            attrs = parse_gtf_attributes(fields[8])
            ens = strip_ensembl_version(attrs.get("gene_id") or attrs.get("ID") or attrs.get("gene"))
            sym = clean_symbol(attrs.get("gene_name") or attrs.get("Name") or attrs.get("gene_symbol"))
            if ens and sym and ens not in mapping:
                mapping[ens] = sym
    print(f"[map] GTF mappings: {len(mapping):,}")
    return mapping


def choose_column(df: pd.DataFrame, requested: str, candidates: list[str], role: str) -> str:
    if requested and requested != "auto":
        if requested not in df.columns:
            raise KeyError(f"Requested {role} column {requested!r} not found; columns={list(df.columns)}")
        return requested
    lowered = {str(c).lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lowered:
            return lowered[cand.lower()]
    # Last resort: inspect first columns for Ensembl-like / symbol-like content.
    if role == "Ensembl":
        best_col, best_score = None, -1.0
        for col in df.columns:
            vals = df[col].astype(str).head(200)
            score = float(np.mean([is_ensembl_like(v) for v in vals])) if len(vals) else 0.0
            if score > best_score:
                best_col, best_score = col, score
        if best_col is not None and best_score > 0:
            return best_col
    raise KeyError(f"Could not auto-detect {role} column; columns={list(df.columns)}")


def load_tsv_map(path: Path, ensembl_col: str = "auto", symbol_col: str = "auto") -> dict[str, str]:
    mapping: dict[str, str] = {}
    if path is None or not path.exists():
        return mapping
    print(f"[map] loading table: {path}")
    sep = "," if path.name.lower().endswith((".csv", ".csv.gz")) else "\t"
    df = pd.read_csv(path, sep=sep, compression="infer", low_memory=False)
    ens_col = choose_column(df, ensembl_col, ALIAS_COLUMNS + ["ensembl_gene_id", "gene_stable_id"], "Ensembl")
    sym_col = choose_column(df, symbol_col, SYMBOL_COLUMNS + ["external_gene_name", "hgnc_symbol"], "symbol")
    for ens, sym in zip(df[ens_col], df[sym_col]):
        e = strip_ensembl_version(ens)
        s = clean_symbol(sym)
        if e and s and e not in mapping:
            mapping[e] = s
    print(f"[map] table mappings: {len(mapping):,} using {ens_col!r}->{sym_col!r}")
    return mapping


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


def load_ref_alias_map(ref_path: Path | None) -> tuple[dict[str, str], ad.AnnData | None]:
    if ref_path is None or not ref_path.exists():
        return {}, None
    print(f"[ref] loading for overlap/aliases: {ref_path}")
    ref = ad.read_h5ad(ref_path, backed="r")
    mapping: dict[str, str] = {}
    for i, sym in enumerate(ref.var_names):
        symbol = clean_symbol(sym)
        if symbol is None:
            continue
        for col in ALIAS_COLUMNS + SYMBOL_COLUMNS:
            if col not in ref.var.columns:
                continue
            for v in values(ref.var.iloc[i][col]):
                ens = strip_ensembl_version(v)
                if ens and ens not in mapping:
                    mapping[ens] = symbol
    print(f"[ref] Ensembl aliases from reference var columns: {len(mapping):,}")
    return mapping, ref


def combine_maps(*maps: dict[str, str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for m in maps:
        for k, v in m.items():
            if k not in out and v:
                out[k] = v
    return out


def aggregate_matrix_by_names(X, names: np.ndarray) -> tuple[sp.csr_matrix, pd.Index, np.ndarray]:
    """Aggregate columns of X with identical target names by summing."""
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()
    cats = pd.Categorical(names, categories=pd.unique(names), ordered=False)
    codes = np.asarray(cats.codes, dtype=np.int64)
    n_groups = len(cats.categories)
    n_vars = len(names)
    G = sp.coo_matrix(
        (np.ones(n_vars, dtype=X.dtype), (np.arange(n_vars, dtype=np.int64), codes)),
        shape=(n_vars, n_groups),
    ).tocsr()
    X_new = (X @ G).tocsr()
    return X_new, pd.Index(cats.categories.astype(str), name="gene"), codes


def summarize_originals(original: pd.Series, codes: np.ndarray, groups: pd.Index, max_names: int) -> pd.DataFrame:
    rows = []
    for code, name in enumerate(groups):
        vals = original.iloc[np.where(codes == code)[0]].astype(str).tolist()
        rows.append({
            "gene_symbol": str(name),
            "n_original_features": len(vals),
            "original_var_names": ";".join(vals[:max_names]),
            "original_var_names_truncated": len(vals) > max_names,
        })
    return pd.DataFrame(rows).set_index("gene_symbol")


def main() -> None:
    args = parse_args()
    input_h5ad = Path(args.input_h5ad).resolve()
    output_h5ad = Path(args.output_h5ad).resolve()
    outdir = Path(args.outdir).resolve() if args.outdir else output_h5ad.parent
    ensure_dir(outdir)
    ensure_dir(output_h5ad.parent)

    ref_map, ref = load_ref_alias_map(Path(args.ad_ref).resolve() if args.ad_ref else None)
    tsv_map = load_tsv_map(Path(args.map_tsv).resolve(), args.ensembl_col, args.symbol_col) if args.map_tsv else {}
    gtf_map = load_gtf_map(Path(args.gtf).resolve()) if args.gtf else {}
    # Priority: explicit table > GTF > reference aliases.
    ens_to_symbol = combine_maps(tsv_map, gtf_map, ref_map)
    if not ens_to_symbol:
        raise SystemExit("No Ensembl->symbol mappings loaded. Provide --gtf or --map-tsv, or ensure --ad-ref has Ensembl alias columns.")

    print(f"[load] query: {input_h5ad}")
    q = ad.read_h5ad(input_h5ad)
    old_names = pd.Series(q.var_names.astype(str), index=q.var_names.astype(str), name="original_var_name")
    stripped = old_names.map(strip_ensembl_version)
    ens_like = stripped.notna()
    mapped_symbols = stripped.map(lambda x: ens_to_symbol.get(x) if x else None)

    new_names = []
    keep = []
    for old, ens, sym in zip(old_names.values, stripped.values, mapped_symbols.values):
        if sym:
            new_names.append(sym)
            keep.append(True)
        elif not ens_like.loc[old] and clean_symbol(old):
            # Already symbol-like; keep as-is.
            new_names.append(clean_symbol(old))
            keep.append(True)
        elif args.keep_unmapped:
            new_names.append(str(old))
            keep.append(True)
        else:
            new_names.append(str(old))
            keep.append(False)

    keep_arr = np.asarray(keep, dtype=bool)
    new_names_arr = np.asarray(new_names, dtype=object)

    report = pd.DataFrame({
        "original_var_name": old_names.values,
        "ensembl_id_stripped": stripped.values,
        "mapped_symbol": mapped_symbols.values,
        "new_var_name": new_names_arr,
        "ensembl_like": ens_like.values,
        "mapped": pd.notna(mapped_symbols.values),
        "kept": keep_arr,
    })
    report.to_csv(outdir / "gene_symbol_repair_report.tsv", sep="\t", index=False)

    if not keep_arr.all():
        q = q[:, keep_arr].copy()
        new_names_arr = new_names_arr[keep_arr]
        old_names_kept = report.loc[keep_arr, "original_var_name"].reset_index(drop=True)
    else:
        old_names_kept = report["original_var_name"].reset_index(drop=True)

    X_new, groups, codes = aggregate_matrix_by_names(q.X, new_names_arr)
    var_new = summarize_originals(old_names_kept, codes, groups, args.max_original_names)
    var_new.index = groups
    var_new["gene_symbol_repaired"] = True

    q_new = ad.AnnData(X=X_new, obs=q.obs.copy(), var=var_new)
    q_new.uns = q.uns.copy()
    q_new.obsm = q.obsm.copy()
    q_new.obsp = q.obsp.copy()

    # Aggregate count-like layers that share the original cell x gene shape.
    for layer_name in q.layers.keys():
        layer = q.layers[layer_name]
        try:
            layer_sub = layer[:, keep_arr] if len(keep_arr) == layer.shape[1] else layer
            if layer_sub.shape == q.shape:
                layer_new, _, _ = aggregate_matrix_by_names(layer_sub, new_names_arr)
                q_new.layers[layer_name] = layer_new
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] skipped layer {layer_name!r}: {exc}")
    if "counts" not in q_new.layers.keys():
        q_new.layers["counts"] = q_new.X.copy()

    q_new.var_names_make_unique()

    ref_overlap = np.nan
    if ref is not None:
        ref_names = pd.Index(map(str, ref.var_names))
        ref_overlap = len(pd.Index(map(str, q_new.var_names)).intersection(ref_names))

    summary = pd.DataFrame([{
        "input_h5ad": str(input_h5ad),
        "output_h5ad": str(output_h5ad),
        "n_obs": q.n_obs,
        "n_vars_before": int(len(old_names)),
        "n_vars_after": int(q_new.n_vars),
        "ensembl_like_before": int(ens_like.sum()),
        "ensembl_mapped_to_symbol": int(pd.notna(mapped_symbols).sum()),
        "unmapped_ensembl_kept": int(((ens_like) & pd.isna(mapped_symbols)).sum()) if args.keep_unmapped else 0,
        "duplicates_collapsed": int(len(old_names_kept) - q_new.n_vars),
        "reference_direct_overlap_after": ref_overlap,
        "min_model_overlap_required": args.min_model_overlap if ref is not None else np.nan,
    }])
    summary.to_csv(outdir / "gene_symbol_repair_summary.tsv", sep="\t", index=False)
    print(summary.T.to_string(header=False))

    if ref is not None and ref_overlap < args.min_model_overlap:
        raise SystemExit(
            f"Reference overlap after repair is still too low ({ref_overlap} < {args.min_model_overlap}). "
            f"Inspect {outdir / 'gene_symbol_repair_summary.tsv'} and {outdir / 'gene_symbol_repair_report.tsv'}."
        )

    q_new.write_h5ad(output_h5ad)
    print(f"[save] repaired query -> {output_h5ad}")


if __name__ == "__main__":
    main()
