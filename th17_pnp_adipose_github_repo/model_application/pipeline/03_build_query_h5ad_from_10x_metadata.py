#!/usr/bin/env python3
"""Build a scANVI query AnnData from a 10x directory plus per-cell metadata.

Designed for GSE198809 after converting the CD4 Seurat RDS object to 10x-style
files with 02_seurat_rds_to_10x.R.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tenx-dir", required=True, help="Directory with matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz")
    p.add_argument("--metadata-tsv", default=None, help="Optional cell_metadata.tsv.gz from the R conversion step")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--source-name", default="gse198809_cd4", help="Value for adata.obs['source']")
    p.add_argument("--sample-col", default="auto", help="Metadata column used as Sample; use 'auto' to guess")
    p.add_argument("--min-genes", type=int, default=200)
    p.add_argument("--min-cells-per-gene", type=int, default=3)
    p.add_argument("--max-pct-mt", type=float, default=25.0)
    p.add_argument("--skip-qc", action="store_true")
    return p.parse_args()


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def first_existing(paths: Iterable[Path]) -> Path | None:
    for path in paths:
        if path.exists():
            return path
    return None


def choose_sample_col(obs: pd.DataFrame, requested: str) -> str | None:
    if requested and requested != "auto":
        if requested not in obs.columns:
            raise KeyError(
                f"Requested --sample-col {requested!r} not present. "
                f"Available columns include: {list(obs.columns[:40])}"
            )
        return requested
    candidates = [
        "Sample", "sample", "orig.ident", "orig_ident", "donor", "donor_id",
        "participant", "participant_id", "patient", "patient_id", "subject",
        "subject_id", "individual", "individual_id", "biosample", "library",
        "library_id", "GSM", "gsm", "geo_accession",
    ]
    for col in candidates:
        if col in obs.columns:
            return col
    return None


def integer_like_fraction(X: sp.spmatrix | np.ndarray, n: int = 10000) -> float:
    if sp.issparse(X):
        vals = X.data[:n]
    else:
        vals = np.asarray(X).ravel()[:n]
    if vals.size == 0:
        return 1.0
    return float(np.mean(np.isclose(vals, np.round(vals))))


def read_10x(tenx_dir: Path) -> ad.AnnData:
    print(f"[load] 10x directory: {tenx_dir}")
    adata = sc.read_10x_mtx(tenx_dir, var_names="gene_symbols", make_unique=True, cache=False).copy()
    if not sp.issparse(adata.X):
        adata.X = sp.csr_matrix(adata.X)
    return adata


def attach_metadata(adata: ad.AnnData, metadata_tsv: Path | None) -> ad.AnnData:
    adata = adata.copy()
    if metadata_tsv is None or not metadata_tsv.exists():
        print("[meta] no metadata TSV provided/found; continuing with barcodes only")
        return adata
    print(f"[meta] loading: {metadata_tsv}")
    meta = pd.read_csv(metadata_tsv, sep="\t", compression="infer", index_col=0, low_memory=False)
    meta.index = meta.index.astype(str)
    adata.obs_names = adata.obs_names.astype(str)

    common = adata.obs_names.intersection(meta.index)
    print(f"[meta] matched cells: {len(common):,} / {adata.n_obs:,}")
    if len(common) == 0:
        print("[warn] no metadata row names matched AnnData barcodes; writing matrix without metadata")
        return adata

    joined = adata.obs.join(meta, how="left")
    adata.obs = joined
    return adata


def qc_filter(
    adata: ad.AnnData,
    min_genes: int,
    min_cells_per_gene: int,
    max_pct_mt: float,
) -> tuple[ad.AnnData, pd.DataFrame]:
    adata = adata.copy()
    adata.var["mt"] = adata.var_names.astype(str).str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)

    before = adata.obs.groupby("Sample", observed=True).size().rename("cells_before").to_frame()
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells_per_gene)
    adata = adata[adata.obs["pct_counts_mt"] <= max_pct_mt].copy()
    after = adata.obs.groupby("Sample", observed=True).size().rename("cells_after").to_frame()
    summary = before.join(after, how="left").fillna(0)
    summary["cells_after"] = summary["cells_after"].astype(int)
    summary["cells_removed"] = summary["cells_before"] - summary["cells_after"]
    return adata, summary.reset_index()


def main() -> None:
    args = parse_args()
    tenx_dir = Path(args.tenx_dir).resolve()
    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)

    if args.metadata_tsv:
        metadata_tsv = Path(args.metadata_tsv).resolve()
    else:
        metadata_tsv = first_existing([
            tenx_dir / "cell_metadata.tsv.gz",
            tenx_dir / "cell_metadata.tsv",
            tenx_dir / "metadata.tsv.gz",
            tenx_dir / "metadata.tsv",
        ])

    adata = read_10x(tenx_dir)
    adata = attach_metadata(adata, metadata_tsv)
    adata.var_names = pd.Index([str(x).split(".")[0] if str(x).startswith("ENS") else str(x) for x in adata.var_names])
    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    sample_col = choose_sample_col(adata.obs, args.sample_col)
    if sample_col is None:
        adata.obs["Sample"] = args.source_name
        print(f"[meta] no sample-like column found; using Sample={args.source_name}")
    else:
        adata.obs["Sample"] = adata.obs[sample_col].astype(str).replace({"nan": args.source_name, "None": args.source_name})
        print(f"[meta] Sample column: {sample_col}")

    adata.obs["source"] = args.source_name
    adata.obs["input_type"] = "seurat_rds_converted_10x"
    adata.obs["input_path"] = str(tenx_dir)
    adata.layers["counts"] = adata.X.copy()

    inventory = pd.DataFrame([
        {
            "input_type": "seurat_rds_converted_10x",
            "path": str(tenx_dir),
            "metadata_tsv": str(metadata_tsv) if metadata_tsv is not None else "",
            "n_obs": adata.n_obs,
            "n_vars": adata.n_vars,
            "sample_values": ";".join(sorted(map(str, pd.unique(adata.obs["Sample"])))[:20]),
            "integer_like_fraction": integer_like_fraction(adata.layers["counts"]),
        }
    ])
    inventory.to_csv(outdir / "sample_inventory.tsv", sep="\t", index=False)

    raw_out = outdir / "combined_raw.h5ad"
    adata.write(raw_out)
    print(f"[save] raw combined object -> {raw_out}")

    if args.skip_qc:
        prepared = adata.copy()
        qc_summary = prepared.obs.groupby("Sample", observed=True).size().rename("cells_after").reset_index()
    else:
        prepared, qc_summary = qc_filter(
            adata,
            min_genes=args.min_genes,
            min_cells_per_gene=args.min_cells_per_gene,
            max_pct_mt=args.max_pct_mt,
        )

    prepared.layers["counts"] = (prepared.layers["counts"] if "counts" in prepared.layers.keys() else prepared.X).copy()
    prepared.obs["Sample"] = prepared.obs["Sample"].astype("category")
    prepared.obs["source"] = prepared.obs["source"].astype("category")
    qc_summary.to_csv(outdir / "qc_summary.tsv", sep="\t", index=False)

    # Save metadata columns after QC for easy inspection.
    prepared.obs.to_csv(outdir / "cell_metadata_after_qc.tsv", sep="\t")

    prepared_out = outdir / "query_prepared.h5ad"
    prepared.write(prepared_out)
    print(f"[save] prepared query -> {prepared_out}")
    print(f"[done] cells={prepared.n_obs:,} genes={prepared.n_vars:,}")


if __name__ == "__main__":
    main()
