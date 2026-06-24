#!/usr/bin/env python3
"""Prepare a public CSF query AnnData from downloaded GEO files.

This script tries to be format-agnostic so it can cope with common GEO layouts:
- 10x mtx directories (matrix.mtx[.gz] + barcodes + features)
- 10x HDF5 files (.h5)
- h5ad / loom
- tabular matrices (.csv/.tsv/.txt[.gz])

Outputs:
- combined_raw.h5ad        : concatenated object before QC
- query_prepared.h5ad      : object used for scANVI query adaptation
- sample_inventory.tsv     : all detected inputs and per-input cell/gene counts
- sample_metadata.tsv      : parsed GEO series matrix metadata when available
- qc_summary.tsv           : pre/post QC counts by sample
"""
from __future__ import annotations

import argparse
import gzip
import re
from collections import Counter
from pathlib import Path
from typing import Iterable

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread

TEXT_SUFFIXES = (
    ".csv",
    ".csv.gz",
    ".tsv",
    ".tsv.gz",
    ".txt",
    ".txt.gz",
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--geo-dir", default="./public_datasets/GSE138266", help="Downloaded GEO root")
    p.add_argument("--outdir", default="./public_datasets/GSE138266/prepared_query", help="Output dir")
    p.add_argument("--source-name", default="csf_ms", help="source tag written to adata.obs['source']")
    p.add_argument("--min-genes", type=int, default=200, help="Minimum detected genes per cell")
    p.add_argument("--min-cells-per-gene", type=int, default=3, help="Minimum cells per gene")
    p.add_argument("--max-pct-mt", type=float, default=25.0, help="Maximum mitochondrial fraction")
    p.add_argument(
        "--skip-qc",
        action="store_true",
        help="Do not filter by min_genes/pct_mt/min_cells_per_gene",
    )
    p.add_argument(
        "--sample-id-regex",
        default=r"(GSM\d+)",
        help="Regex used to recover sample IDs from paths or barcodes",
    )
    p.add_argument(
        "--path-include-regex",
        default=None,
        help="Optional regex; only load candidate inputs whose full path matches this pattern (for example '_CSF_')",
    )
    return p.parse_args()


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def extract_gsm(text: str, pattern: str = r"(GSM\d+)") -> str | None:
    m = re.search(pattern, text)
    return m.group(1) if m else None


def parse_series_matrix(path: Path) -> pd.DataFrame:
    keys_seen: Counter[str] = Counter()
    fields: dict[str, list[str]] = {}
    with open_text(path) as fh:
        for raw in fh:
            if not raw.startswith("!Sample_"):
                continue
            parts = raw.rstrip("\n").split("\t")
            key = parts[0].replace("!Sample_", "")
            vals = [x.strip().strip('"') for x in parts[1:]]
            keys_seen[key] += 1
            out_key = key if keys_seen[key] == 1 else f"{key}_{keys_seen[key]}"
            fields[out_key] = vals
    if not fields:
        return pd.DataFrame()
    n = max(len(v) for v in fields.values())
    fixed = {}
    for k, vals in fields.items():
        if len(vals) < n:
            vals = vals + [""] * (n - len(vals))
        fixed[k] = vals
    meta = pd.DataFrame(fixed)
    if "geo_accession" in meta.columns:
        meta["gsm_accession"] = meta["geo_accession"]
    return meta


GENE_PATTERNS = [
    re.compile(r"^ENSG\d+(\.\d+)?$", re.I),
    re.compile(r"^ENSMUSG\d+(\.\d+)?$", re.I),
    re.compile(r"^MT[-.]?[A-Z0-9]+$", re.I),
    re.compile(r"^[A-Z0-9][A-Z0-9_.-]{1,19}$"),
]
CELL_PATTERNS = [
    re.compile(r"^[ACGTN]{8,}[-_:]?[0-9A-Za-z]*$"),
    re.compile(r"^cell[_:-]?\d+$", re.I),
    re.compile(r"^AAAC[ACGTN-]+$", re.I),
    re.compile(r"^GSM\d+[_:-]"),
]


def fraction_matching(names: Iterable[str], patterns: list[re.Pattern[str]], limit: int = 200) -> float:
    vals = [str(x) for _, x in zip(range(limit), names)]
    if not vals:
        return 0.0
    hit = 0
    for v in vals:
        if any(p.match(v) for p in patterns):
            hit += 1
    return hit / len(vals)


def looks_like_gene_axis(names: Iterable[str]) -> float:
    return fraction_matching(names, GENE_PATTERNS)


def looks_like_cell_axis(names: Iterable[str]) -> float:
    return fraction_matching(names, CELL_PATTERNS)


def discover_10x_dirs(root: Path) -> list[Path]:
    out: set[Path] = set()
    for mtx in root.rglob("matrix.mtx"):
        parent = mtx.parent
        if any((parent / fn).exists() for fn in ["barcodes.tsv", "barcodes.tsv.gz"]) and any(
            (parent / fn).exists() for fn in ["features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"]
        ):
            out.add(parent)
    for mtx in root.rglob("matrix.mtx.gz"):
        parent = mtx.parent
        if any((parent / fn).exists() for fn in ["barcodes.tsv", "barcodes.tsv.gz"]) and any(
            (parent / fn).exists() for fn in ["features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"]
        ):
            out.add(parent)
    return sorted(out)


MATRIX_RX = re.compile(r"(?P<prefix>.*)matrix\.mtx(?:\.gz)?$", re.I)


def discover_geo_10x_triplets(root: Path) -> list[Path]:
    """Detect GEO-style flat 10x triplets like GSM..._matrix.mtx.gz.

    Returns the matrix file paths; load_any will use scanpy.read_10x_mtx
    with the recovered prefix.
    """
    out: set[Path] = set()
    for mtx in root.rglob("*matrix.mtx"):
        m = MATRIX_RX.match(mtx.name)
        if not m:
            continue
        prefix = m.group("prefix")
        parent = mtx.parent
        has_barcodes = any((parent / f"{prefix}{fn}").exists() for fn in ["barcodes.tsv", "barcodes.tsv.gz"])
        has_features = any(
            (parent / f"{prefix}{fn}").exists() for fn in ["features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"]
        )
        if has_barcodes and has_features:
            out.add(mtx)
    for mtx in root.rglob("*matrix.mtx.gz"):
        m = MATRIX_RX.match(mtx.name)
        if not m:
            continue
        prefix = m.group("prefix")
        parent = mtx.parent
        has_barcodes = any((parent / f"{prefix}{fn}").exists() for fn in ["barcodes.tsv", "barcodes.tsv.gz"])
        has_features = any(
            (parent / f"{prefix}{fn}").exists() for fn in ["features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"]
        )
        if has_barcodes and has_features:
            out.add(mtx)
    return sorted(out)


EXCLUDE_PATTERNS = (
    "series_matrix",
    "barcodes.tsv",
    "features.tsv",
    "genes.tsv",
    "matrix.mtx",
    ".mtx.gz",
    "readme",
    "metadata",
    "annotation",
)


KEYWORD_HINTS = ("count", "expr", "expression", "matrix", "umi", "gene")


def is_candidate_table(path: Path) -> bool:
    name = path.name.lower()
    if not name.endswith(TEXT_SUFFIXES):
        return False
    if any(x in name for x in EXCLUDE_PATTERNS):
        return False
    return any(k in name for k in KEYWORD_HINTS) or path.stat().st_size > 1_000_000


def discover_candidate_files(root: Path) -> dict[str, list[Path]]:
    tenx_dirs = discover_10x_dirs(root)
    tenx_prefixed = discover_geo_10x_triplets(root)
    tenx_dir_prefixes = {str(p.resolve()) for p in tenx_dirs}
    tenx_prefixed_paths = {str(p.resolve()) for p in tenx_prefixed}

    h5ad_files = sorted(p for p in root.rglob("*.h5ad") if "combined_raw" not in p.name and "query_prepared" not in p.name)
    loom_files = sorted(root.rglob("*.loom"))
    h5_files = sorted(p for p in root.rglob("*.h5") if not p.name.endswith(".h5ad"))
    text_files = sorted(p for p in root.rglob("*") if p.is_file() and is_candidate_table(p))

    # Avoid double-loading objects already contained inside known 10x dirs
    # or GEO flat prefixed 10x triplets.
    def outside_known_10x(path: Path) -> bool:
        rp = str(path.resolve())
        if rp in tenx_prefixed_paths:
            return False
        return not any(rp.startswith(prefix + os_sep) or rp == prefix for prefix in tenx_dir_prefixes)

    import os
    os_sep = os.sep
    h5ad_files = [p for p in h5ad_files if outside_known_10x(p)]
    loom_files = [p for p in loom_files if outside_known_10x(p)]
    h5_files = [p for p in h5_files if outside_known_10x(p)]
    text_files = [p for p in text_files if outside_known_10x(p)]

    return {
        "tenx_dir": tenx_dirs,
        "tenx_prefixed": tenx_prefixed,
        "h5ad": h5ad_files,
        "loom": loom_files,
        "h5": h5_files,
        "text": text_files,
    }


def choose_delimiter(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".csv") or name.endswith(".csv.gz"):
        return ","
    return "\t"


def detect_gene_column(df: pd.DataFrame) -> str | None:
    candidates = ["gene", "gene_symbol", "genes", "symbol", "genename", "feature", "feature_name"]
    lowered = {c.lower(): c for c in df.columns}
    for key in candidates:
        if key in lowered:
            return lowered[key]
    return None


def make_sparse_adata_from_df(df: pd.DataFrame, sample_name: str) -> ad.AnnData:
    gene_col = detect_gene_column(df)
    if gene_col is not None:
        df = df.set_index(gene_col)

    idx_score_gene = looks_like_gene_axis(df.index)
    col_score_gene = looks_like_gene_axis(df.columns)
    idx_score_cell = looks_like_cell_axis(df.index)
    col_score_cell = looks_like_cell_axis(df.columns)

    # Heuristic: if rows are gene-like or columns are cell-like, transpose.
    genes_on_rows = (idx_score_gene >= col_score_gene) or (col_score_cell > idx_score_cell)
    if genes_on_rows:
        expr = df.T
    else:
        expr = df

    expr = expr.apply(pd.to_numeric, errors="coerce").fillna(0)
    X = sp.csr_matrix(expr.values)
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=pd.Index(expr.index.astype(str), name="cell_id")),
        var=pd.DataFrame(index=pd.Index(expr.columns.astype(str), name="gene")),
    )
    adata.obs["Sample"] = sample_name
    return adata


def load_text_matrix(path: Path, sample_name: str) -> ad.AnnData:
    sep = choose_delimiter(path)
    print(f"[load:text] {path}")
    df = pd.read_csv(path, sep=sep, compression="infer", index_col=0)
    return make_sparse_adata_from_df(df, sample_name=sample_name)


def _first_existing(paths: list[Path]) -> Path | None:
    for p in paths:
        if p.exists():
            return p
    return None


def _first_existing(paths: list[Path]) -> Path | None:
    for p in paths:
        if p.exists():
            return p
    return None


def _make_unique_index(values: Iterable[str], name: str = "gene") -> pd.Index:
    seen = {}
    out = []
    for x in values:
        v = str(x).strip() if pd.notna(x) else ""
        if v == "":
            v = "NA"
        n = seen.get(v, 0)
        out.append(v if n == 0 else f"{v}-{n}")
        seen[v] = n + 1
    return pd.Index(out, name=name)


def load_prefixed_10x_triplet(matrix_path: Path, prefix: str, sample_name: str) -> ad.AnnData:
    parent = matrix_path.parent

    barcode_path = _first_existing([
        parent / f"{prefix}barcodes.tsv.gz",
        parent / f"{prefix}barcodes.tsv",
    ])
    feature_path = _first_existing([
        parent / f"{prefix}features.tsv.gz",
        parent / f"{prefix}features.tsv",
        parent / f"{prefix}genes.tsv.gz",
        parent / f"{prefix}genes.tsv",
    ])

    if barcode_path is None or feature_path is None:
        raise FileNotFoundError(
            f"Missing companions for {matrix_path}. "
            f"barcode_path={barcode_path}, feature_path={feature_path}"
        )

    X = mmread(str(matrix_path))
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()

    barcodes = pd.read_csv(
        barcode_path,
        sep="\t",
        header=None,
        compression="infer",
    ).iloc[:, 0].astype(str)

    features = pd.read_csv(
        feature_path,
        sep="\t",
        header=None,
        compression="infer",
    )

    if features.shape[1] >= 2:
        gene_ids = features.iloc[:, 0].astype(str)
        gene_symbols = features.iloc[:, 1].astype(str)
    else:
        gene_ids = features.iloc[:, 0].astype(str)
        gene_symbols = features.iloc[:, 0].astype(str)

    if features.shape[1] >= 3:
        feature_type = features.iloc[:, 2].astype(str)
    else:
        feature_type = pd.Series(["Gene Expression"] * len(gene_ids), index=features.index)

    # 10x mtx is usually genes x cells; AnnData expects cells x genes.
    if X.shape[0] == len(gene_symbols) and X.shape[1] == len(barcodes):
        X = X.T.tocsr()
    elif X.shape[0] == len(barcodes) and X.shape[1] == len(gene_symbols):
        X = X.tocsr()
    else:
        raise ValueError(
            f"Shape mismatch for {matrix_path}: "
            f"matrix={X.shape}, n_barcodes={len(barcodes)}, n_features={len(gene_symbols)}"
        )

    # Make var names unique before AnnData construction to avoid warnings.
    unique_var_names = _make_unique_index(gene_symbols, name="gene")

    # Prefix cell ids with sample to keep obs names unique across samples.
    obs_names = pd.Index([f"{sample_name}:{bc}" for bc in barcodes], name="cell_id")

    obs = pd.DataFrame(index=obs_names)
    obs["barcode"] = barcodes.values
    obs["Sample"] = sample_name

    var = pd.DataFrame(index=unique_var_names)
    var["gene_symbol"] = gene_symbols.values
    var["gene_ids"] = gene_ids.values
    var["feature_type"] = feature_type.values

    adata = ad.AnnData(X=X, obs=obs, var=var)
    return adata


def load_any(path: Path, sample_hint_regex: str) -> ad.AnnData:
    p = Path(path)
    gsm = extract_gsm(str(p), sample_hint_regex)
    sample_name = gsm or p.stem.replace(".txt", "")

    if p.is_dir():
        print(f"[load:10x_dir] {p}")
        adata = sc.read_10x_mtx(p, var_names="gene_symbols", cache=False).copy()
        adata.obs["Sample"] = sample_name
        return adata

    name = p.name.lower()
    m = MATRIX_RX.match(p.name)
    if m is not None:
        prefix = m.group("prefix")
        print(f"[load:10x_prefixed] {p} (prefix={prefix!r})")
        adata = load_prefixed_10x_triplet(p, prefix=prefix, sample_name=sample_name)
        adata.obs["Sample"] = sample_name
        return adata
    if name.endswith(".h5ad"):
        print(f"[load:h5ad] {p}")
        adata = sc.read_h5ad(p)
        if "Sample" not in adata.obs:
            adata.obs["Sample"] = sample_name
        return adata
    if name.endswith(".loom"):
        print(f"[load:loom] {p}")
        adata = sc.read_loom(p)
        if "Sample" not in adata.obs:
            adata.obs["Sample"] = sample_name
        return adata
    if name.endswith(".h5"):
        print(f"[load:10x_h5] {p}")
        adata = sc.read_10x_h5(p).copy()
        adata.obs["Sample"] = sample_name
        return adata
    if name.endswith(TEXT_SUFFIXES):
        return load_text_matrix(p, sample_name=sample_name)
    raise ValueError(f"Unsupported input type: {p}")


def standardize_adata(
    adata: ad.AnnData,
    source_name: str,
    input_type: str,
    input_path: str,
    sample_hint_regex: str,
) -> ad.AnnData:
    adata = adata.copy()
    adata.var_names = pd.Index([str(x).split(".")[0] if str(x).startswith("ENS") else str(x) for x in adata.var_names])
    adata.var_names_make_unique()
    adata.obs_names = pd.Index([str(x) for x in adata.obs_names])
    adata.obs_names_make_unique()

    if "counts" not in adata.layers.keys():
        adata.layers["counts"] = adata.X.copy()

    if "Sample" not in adata.obs:
        inferred = extract_gsm(input_path, sample_hint_regex) or Path(input_path).stem
        adata.obs["Sample"] = inferred

    if adata.obs["Sample"].nunique() == 1:
        lone = str(adata.obs["Sample"].iloc[0])
        obs_gsm = pd.Series([extract_gsm(x, sample_hint_regex) for x in adata.obs_names], index=adata.obs_names)
        if obs_gsm.notna().sum() > max(10, int(0.05 * adata.n_obs)):
            adata.obs["gsm_accession"] = obs_gsm
            adata.obs["Sample"] = obs_gsm.fillna(lone)
        else:
            adata.obs["gsm_accession"] = extract_gsm(input_path, sample_hint_regex)
    else:
        adata.obs["gsm_accession"] = adata.obs["Sample"].astype(str).str.extract(sample_hint_regex, expand=False)

    adata.obs["source"] = source_name
    adata.obs["input_type"] = input_type
    adata.obs["input_path"] = input_path
    adata.obs["Sample"] = adata.obs["Sample"].astype(str)
    adata.obs["source"] = adata.obs["source"].astype(str)
    return adata


def attach_sample_metadata(adata: ad.AnnData, meta: pd.DataFrame) -> ad.AnnData:
    if meta.empty:
        return adata
    meta = meta.copy()
    if "gsm_accession" not in meta.columns:
        if "geo_accession" in meta.columns:
            meta["gsm_accession"] = meta["geo_accession"]
        else:
            return adata
    meta = meta.drop_duplicates(subset=["gsm_accession"]).set_index("gsm_accession")
    if "gsm_accession" not in adata.obs:
        return adata
    joined = adata.obs.join(meta, on="gsm_accession", rsuffix="_geo")
    adata.obs = joined
    return adata


def qc_filter(
    adata: ad.AnnData,
    min_genes: int,
    min_cells_per_gene: int,
    max_pct_mt: float,
) -> tuple[ad.AnnData, pd.DataFrame]:
    adata = adata.copy()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

    before = adata.obs.groupby("Sample", observed=True).size().rename("cells_before").to_frame()
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells_per_gene)
    adata = adata[adata.obs["pct_counts_mt"] <= max_pct_mt].copy()
    after = adata.obs.groupby("Sample", observed=True).size().rename("cells_after").to_frame()
    summary = before.join(after, how="left").fillna(0)
    summary["cells_after"] = summary["cells_after"].astype(int)
    summary["cells_removed"] = summary["cells_before"] - summary["cells_after"]
    return adata, summary.reset_index()


def integer_like_fraction(X: sp.spmatrix | np.ndarray, n: int = 10000) -> float:
    if sp.issparse(X):
        vals = X.data[:n]
    else:
        vals = np.asarray(X).ravel()[:n]
    if vals.size == 0:
        return 1.0
    return float(np.mean(np.isclose(vals, np.round(vals))))


def main() -> None:
    args = parse_args()
    geo_dir = Path(args.geo_dir).resolve()
    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)

    discovered = discover_candidate_files(geo_dir)
    rows = []
    parts: list[ad.AnnData] = []

    meta_files = sorted(geo_dir.rglob("*series_matrix*.txt.gz")) + sorted(geo_dir.rglob("*series_matrix*.txt"))
    metadata = pd.concat([parse_series_matrix(p) for p in meta_files], ignore_index=True) if meta_files else pd.DataFrame()
    if not metadata.empty:
        metadata.to_csv(outdir / "sample_metadata.tsv", sep="\t", index=False)
        print(f"[meta] parsed GEO sample metadata: {metadata.shape[0]} rows")

    total_candidates = sum(len(v) for v in discovered.values())
    if total_candidates == 0:
        raise SystemExit(f"No candidate inputs found under {geo_dir}")

    for kind, paths in discovered.items():
        for path in paths:
            if args.path_include_regex and re.search(args.path_include_regex, str(path)) is None:
                continue
            try:
                adata = load_any(path, args.sample_id_regex)
                adata = standardize_adata(
                    adata,
                    source_name=args.source_name,
                    input_type=kind,
                    input_path=str(path),
                    sample_hint_regex=args.sample_id_regex,
                )
                adata = attach_sample_metadata(adata, metadata)
                rows.append(
                    {
                        "input_type": kind,
                        "path": str(path),
                        "n_obs": adata.n_obs,
                        "n_vars": adata.n_vars,
                        "sample_values": ";".join(sorted(map(str, pd.unique(adata.obs["Sample"])))[:10]),
                        "integer_like_fraction": integer_like_fraction(adata.layers["counts"] if "counts" in adata.layers.keys() else adata.X),
                    }
                )
                parts.append(adata)
            except Exception as exc:  # noqa: BLE001
                rows.append(
                    {
                        "input_type": kind,
                        "path": str(path),
                        "n_obs": -1,
                        "n_vars": -1,
                        "sample_values": "",
                        "integer_like_fraction": np.nan,
                        "error": str(exc),
                    }
                )
                print(f"[warn] failed to load {path}: {exc}")

    inventory = pd.DataFrame(rows)
    inventory.to_csv(outdir / "sample_inventory.tsv", sep="\t", index=False)

    if not parts:
        raise SystemExit(
            "No inputs were successfully loaded. Inspect sample_inventory.tsv and adjust the loader for the exact GEO file layout."
        )

    combined = ad.concat(parts, join="outer", merge="same", label="dataset", index_unique="-")
    combined.obs_names_make_unique()
    combined.var_names_make_unique()
    combined.layers["counts"] = (combined.layers["counts"] if "counts" in combined.layers.keys() else combined.X).copy()
    combined.obs["Sample"] = combined.obs["Sample"].astype(str)
    combined.obs["source"] = combined.obs["source"].astype(str)

    raw_out = outdir / "combined_raw.h5ad"
    combined.write(raw_out)
    print(f"[save] raw combined object -> {raw_out}")

    if args.skip_qc:
        prepared = combined.copy()
        qc_summary = (
            prepared.obs.groupby("Sample", observed=True).size().rename("cells_after").reset_index()
        )
    else:
        prepared, qc_summary = qc_filter(
            combined,
            min_genes=args.min_genes,
            min_cells_per_gene=args.min_cells_per_gene,
            max_pct_mt=args.max_pct_mt,
        )

    prepared.layers["counts"] = (prepared.layers["counts"] if "counts" in prepared.layers.keys() else prepared.X).copy()
    prepared.obs["Sample"] = prepared.obs["Sample"].astype("category")
    prepared.obs["source"] = prepared.obs["source"].astype("category")

    qc_summary.to_csv(outdir / "qc_summary.tsv", sep="\t", index=False)
    prepared_out = outdir / "query_prepared.h5ad"
    prepared.write(prepared_out)
    print(f"[save] prepared query -> {prepared_out}")
    print(f"[done] cells={prepared.n_obs:,} genes={prepared.n_vars:,}")


if __name__ == "__main__":
    main()
