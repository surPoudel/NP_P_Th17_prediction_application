#!/usr/bin/env python3
"""Analyze GSE155960 P/NP calls by obesity group.

This is a post-prediction analysis script. It does NOT rerun scANVI.
It reads the existing calls TSV and, optionally, the scored AnnData h5ad,
then generates donor/sample-level P/NP summaries and figures comparing
lean versus obese CD45+ adipose samples.

Default GSE155960 CD45+ mapping:
  lean:  GSM4717158, GSM4717159, GSM4717160
  obese: GSM4717161, GSM4717162, GSM4717163
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import anndata as ad
except Exception:  # pragma: no cover
    ad = None

try:
    import scipy.sparse as sp
except Exception:  # pragma: no cover
    sp = None

try:
    from scipy import stats
except Exception:  # pragma: no cover
    stats = None

CALL_ORDER = ["P_only", "NP_only", "ambiguous"]
DEFAULT_LEAN = ["GSM4717158", "GSM4717159", "GSM4717160"]
DEFAULT_OBESE = ["GSM4717161", "GSM4717162", "GSM4717163"]
DEFAULT_GENES = [
    # Th17 / inflammatory context
    "CD4", "KLRB1", "CCR6", "RORC", "IL23R", "IL17A", "IL17F", "IL22", "IFNG", "CSF2", "TBX21",
    # FAO / carnitine / acyl-carnitine pathway genes
    "CPT1A", "SLC25A20", "CPT2", "SLC22A5", "CRAT", "CROT", "ACADVL", "ACADM", "ACADS",
    "HADHA", "HADHB", "ECHS1", "ECI1", "ECI2", "ACAA2", "ACAT1", "PPARA", "PPARD", "PPARG", "PPARGC1A",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument(
        "--calls-tsv",
        default="../scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_calls.tsv",
        help="Calls table written by the predictor.",
    )
    p.add_argument(
        "--h5ad",
        default="../scanvi_apply_gse155960_cd45pos_query_batch/csf_ms_query_scored.h5ad",
        help="Optional scored AnnData. Used for UMAPs, expression summaries, and split h5ads.",
    )
    p.add_argument(
        "--prepared-h5ad",
        default="../public_datasets/GSE155960/prepared_query_cd45pos/query_prepared_gene_symbols.h5ad",
        help="Optional prepared AnnData used only if scored h5ad is absent.",
    )
    p.add_argument("--outdir", default="../gse155960_obesity_pnp_figures", help="Output directory.")
    p.add_argument("--call-col", default="auto", help="Call column: auto, call, call_standard, etc.")
    p.add_argument("--sample-col", default="auto", help="Sample column to use. auto tries Sample/gsm_accession/title/etc.")
    p.add_argument("--group-col", default="auto", help="Existing obesity/condition column to use, or auto to infer.")
    p.add_argument("--lean-samples", default=",".join(DEFAULT_LEAN), help="Comma-separated GSM/sample IDs to label lean.")
    p.add_argument("--obese-samples", default=",".join(DEFAULT_OBESE), help="Comma-separated GSM/sample IDs to label obese.")
    p.add_argument("--genes", default=",".join(DEFAULT_GENES), help="Comma-separated genes for expression summaries if h5ad is available.")
    p.add_argument("--write-split-h5ad", action="store_true", help="Write separate lean and obese scored h5ad files.")
    p.add_argument("--no-figures", action="store_true", help="Write tables only.")
    p.add_argument("--umap-max-points", type=int, default=60000, help="Max cells for UMAP/scatter plotting; downsample if larger.")
    p.add_argument("--dotplot-min-samples", type=int, default=1, help="Minimum samples per group/call for gene summary plots.")
    return p.parse_args()


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def split_csv(x: str | None) -> list[str]:
    if not x:
        return []
    return [v.strip() for v in str(x).split(",") if v.strip()]


def safe_name(x: str) -> str:
    x = str(x)
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", x)[:150]


def read_calls(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing calls table: {path}")
    df = pd.read_csv(path, sep="\t", low_memory=False)
    # Predictor writes obs.to_csv, so the first column is usually the cell index.
    first = df.columns[0]
    if first.startswith("Unnamed") or first.lower() in {"", "cell", "cell_id", "barcode", "index"}:
        df = df.rename(columns={first: "cell_id"}).set_index("cell_id", drop=True)
    elif first not in {"source", "Sample", "P_prob", "NP_prob", "call", "call_standard"}:
        # Heuristic: first column has unique cell ids.
        if df[first].astype(str).is_unique:
            df = df.set_index(first, drop=True)
            df.index.name = "cell_id"
    df.index = df.index.astype(str)
    return df


def choose_call_col(df: pd.DataFrame, requested: str = "auto") -> str:
    if requested != "auto":
        if requested not in df.columns:
            raise KeyError(f"Requested call column {requested!r} not found. Available: {list(df.columns)}")
        return requested
    for col in ["call", "call_standard", "predicted_call", "pnp_call", "PNP_call"]:
        if col in df.columns:
            return col
    candidates = [c for c in df.columns if "call" in c.lower()]
    if candidates:
        return candidates[0]
    raise KeyError("Could not find a P/NP call column in calls TSV.")


def extract_gsm_from_value(value: object) -> str | None:
    if pd.isna(value):
        return None
    m = re.search(r"GSM\d+", str(value))
    return m.group(0) if m else None


def extract_gsm_from_row(row: pd.Series, index_value: str) -> str | None:
    for value in [index_value] + [row.get(c) for c in row.index]:
        gsm = extract_gsm_from_value(value)
        if gsm:
            return gsm
    return None


def choose_sample_col(df: pd.DataFrame, requested: str = "auto") -> str:
    if requested != "auto":
        if requested not in df.columns:
            raise KeyError(f"Requested sample column {requested!r} not found. Available: {list(df.columns)}")
        return requested
    for col in [
        "Sample", "sample", "gsm_accession", "geo_accession", "orig.ident", "orig_ident",
        "donor", "donor_id", "subject", "subject_id", "patient", "patient_id", "title",
    ]:
        if col in df.columns:
            return col
    return "_inferred_sample"


def infer_sample_and_gsm(df: pd.DataFrame, sample_col: str) -> pd.DataFrame:
    out = df.copy()
    inferred_gsm = []
    for idx, row in out.iterrows():
        inferred_gsm.append(extract_gsm_from_row(row, str(idx)))
    out["gsm_inferred"] = pd.Series(inferred_gsm, index=out.index, dtype="object")

    if sample_col == "_inferred_sample":
        out["Sample_for_analysis"] = out["gsm_inferred"].fillna("unknown_sample")
    else:
        sample = out[sample_col].astype(str)
        # If sample values are all non-informative but GSM is recoverable, use GSM.
        noninformative = sample.str.lower().isin(["nan", "none", "", "unknown", "na"]).mean() > 0.5
        if noninformative and out["gsm_inferred"].notna().any():
            out["Sample_for_analysis"] = out["gsm_inferred"].fillna(sample)
        else:
            out["Sample_for_analysis"] = sample.replace({"nan": np.nan, "None": np.nan}).fillna(out["gsm_inferred"]).fillna("unknown_sample")
    return out


def normalize_group_value(x: object) -> str | None:
    if pd.isna(x):
        return None
    s = str(x).strip().lower()
    if not s or s in {"nan", "none", "na", "unknown"}:
        return None
    if re.search(r"\bobese\b|obesity|bmi.?high|overweight", s):
        return "obese"
    if re.search(r"\blean\b|normal.?weight|control", s):
        return "lean"
    return None


def infer_obesity_group(
    df: pd.DataFrame,
    group_col: str,
    lean_samples: Sequence[str],
    obese_samples: Sequence[str],
) -> pd.DataFrame:
    out = df.copy()
    lean_set = {x.strip() for x in lean_samples if x.strip()}
    obese_set = {x.strip() for x in obese_samples if x.strip()}

    group = pd.Series([None] * out.shape[0], index=out.index, dtype="object")

    # 1) Explicit group column, if requested/found.
    if group_col != "auto":
        if group_col not in out.columns:
            raise KeyError(f"Requested group column {group_col!r} not found. Available: {list(out.columns)}")
        group = out[group_col].map(normalize_group_value)
    else:
        for col in [
            "obesity_group", "obesity", "condition", "group", "status", "disease", "title",
            "source_name_ch1", "characteristics_ch1", "characteristics_ch1_2", "Sample", "gsm_accession",
        ]:
            if col in out.columns:
                maybe = out[col].map(normalize_group_value)
                group = group.where(group.notna(), maybe)

    # 2) GSM mapping.
    gsm = out["gsm_inferred"].astype("object") if "gsm_inferred" in out.columns else pd.Series([None] * len(out), index=out.index)
    group = group.where(~gsm.isin(lean_set), "lean")
    group = group.where(~gsm.isin(obese_set), "obese")

    # 3) Sample string mapping / explicit sample IDs.
    sample = out["Sample_for_analysis"].astype(str)
    group = group.where(~sample.isin(lean_set), "lean")
    group = group.where(~sample.isin(obese_set), "obese")
    group = group.where(~sample.str.contains("lean", case=False, na=False), "lean")
    group = group.where(~sample.str.contains("obese", case=False, na=False), "obese")

    out["obesity_group"] = group.fillna("unknown")
    out["obesity_group"] = pd.Categorical(out["obesity_group"], categories=["lean", "obese", "unknown"], ordered=True)
    return out


def clean_calls(df: pd.DataFrame, call_col: str) -> pd.DataFrame:
    out = df.copy()
    calls = out[call_col].astype(str)
    # Normalize common variants.
    calls = calls.replace({
        "P": "P_only", "NP": "NP_only", "Pathogenic": "P_only", "Nonpathogenic": "NP_only",
        "nonpathogenic": "NP_only", "pathogenic": "P_only", "nan": "ambiguous", "None": "ambiguous",
    })
    out["call_for_analysis"] = pd.Categorical(calls, categories=CALL_ORDER, ordered=True)
    return out


def count_and_fraction_tables(df: pd.DataFrame, outdir: Path) -> dict[str, pd.DataFrame]:
    # Pooled counts by obesity group.
    counts_group = (
        df.groupby(["obesity_group", "call_for_analysis"], observed=True)
        .size()
        .unstack(fill_value=0)
        .reindex(index=["lean", "obese", "unknown"], columns=CALL_ORDER, fill_value=0)
    )
    counts_group["total"] = counts_group.sum(axis=1)
    fractions_group = counts_group[CALL_ORDER].div(counts_group["total"].replace(0, np.nan), axis=0)
    fractions_group["total"] = counts_group["total"]

    counts_sample = (
        df.groupby(["obesity_group", "Sample_for_analysis", "call_for_analysis"], observed=True)
        .size()
        .unstack(fill_value=0)
        .reindex(columns=CALL_ORDER, fill_value=0)
        .reset_index()
    )
    counts_sample["total"] = counts_sample[CALL_ORDER].sum(axis=1)
    counts_sample["P_fraction_all"] = counts_sample["P_only"] / counts_sample["total"].replace(0, np.nan)
    denom_called = (counts_sample["P_only"] + counts_sample["NP_only"]).replace(0, np.nan)
    counts_sample["P_fraction_called"] = counts_sample["P_only"] / denom_called
    counts_sample["NP_fraction_called"] = counts_sample["NP_only"] / denom_called
    counts_sample["ambiguous_fraction"] = counts_sample["ambiguous"] / counts_sample["total"].replace(0, np.nan)

    # Preserve representative metadata for each sample.
    meta_cols = [c for c in ["gsm_inferred", "title", "source_name_ch1", "characteristics_ch1", "characteristics_ch1_2"] if c in df.columns]
    if meta_cols:
        sample_meta = df.groupby("Sample_for_analysis", observed=True)[meta_cols].agg(lambda x: first_nonnull(x)).reset_index()
        counts_sample = counts_sample.merge(sample_meta, on="Sample_for_analysis", how="left")

    counts_group.to_csv(outdir / "counts_by_obesity_call.tsv", sep="\t")
    fractions_group.to_csv(outdir / "fractions_by_obesity_call.tsv", sep="\t")
    counts_sample.to_csv(outdir / "counts_fractions_by_sample_obesity.tsv", sep="\t", index=False)
    return {
        "counts_group": counts_group,
        "fractions_group": fractions_group,
        "counts_sample": counts_sample,
    }


def first_nonnull(x: pd.Series) -> str:
    vals = [str(v) for v in x.dropna().unique() if str(v).lower() not in {"nan", "none", ""}]
    return vals[0] if vals else ""


def run_basic_tests(sample_table: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    rows = []
    metrics = ["P_fraction_all", "P_fraction_called", "ambiguous_fraction", "total", "P_only", "NP_only"]
    sub = sample_table[sample_table["obesity_group"].isin(["lean", "obese"])].copy()
    for metric in metrics:
        lean = pd.to_numeric(sub.loc[sub["obesity_group"] == "lean", metric], errors="coerce").dropna().values
        obese = pd.to_numeric(sub.loc[sub["obesity_group"] == "obese", metric], errors="coerce").dropna().values
        row = {
            "metric": metric,
            "n_lean": len(lean),
            "n_obese": len(obese),
            "mean_lean": float(np.mean(lean)) if len(lean) else np.nan,
            "mean_obese": float(np.mean(obese)) if len(obese) else np.nan,
            "median_lean": float(np.median(lean)) if len(lean) else np.nan,
            "median_obese": float(np.median(obese)) if len(obese) else np.nan,
        }
        if stats is not None and len(lean) >= 2 and len(obese) >= 2:
            row["mannwhitney_p"] = float(stats.mannwhitneyu(lean, obese, alternative="two-sided").pvalue)
            row["welch_ttest_p"] = float(stats.ttest_ind(lean, obese, equal_var=False, nan_policy="omit").pvalue)
        else:
            row["mannwhitney_p"] = np.nan
            row["welch_ttest_p"] = np.nan
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(outdir / "lean_vs_obese_sample_level_tests.tsv", sep="\t", index=False)
    return out


def save_json(obj: dict, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True))


def plot_stacked_counts(counts_group: pd.DataFrame, outdir: Path) -> None:
    dat = counts_group.loc[[g for g in ["lean", "obese"] if g in counts_group.index], CALL_ORDER]
    fig, ax = plt.subplots(figsize=(6, 4))
    bottom = np.zeros(dat.shape[0])
    x = np.arange(dat.shape[0])
    for call in CALL_ORDER:
        vals = dat[call].values
        ax.bar(x, vals, bottom=bottom, label=call)
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels(dat.index)
    ax.set_ylabel("Number of cells")
    ax.set_title("GSE155960 CD45+ adipose P/NP calls by obesity group")
    ax.legend(frameon=False, bbox_to_anchor=(1.04, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / "stacked_counts_by_obesity.png", dpi=300)
    fig.savefig(outdir / "stacked_counts_by_obesity.pdf")
    plt.close(fig)


def plot_stacked_fractions(counts_group: pd.DataFrame, outdir: Path) -> None:
    dat = counts_group.loc[[g for g in ["lean", "obese"] if g in counts_group.index], CALL_ORDER].copy()
    frac = dat.div(dat.sum(axis=1).replace(0, np.nan), axis=0)
    fig, ax = plt.subplots(figsize=(6, 4))
    bottom = np.zeros(frac.shape[0])
    x = np.arange(frac.shape[0])
    for call in CALL_ORDER:
        vals = frac[call].values
        ax.bar(x, vals, bottom=bottom, label=call)
        bottom += np.nan_to_num(vals)
    ax.set_xticks(x)
    ax.set_xticklabels(frac.index)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Fraction of cells")
    ax.set_title("P/NP call fractions by obesity group")
    ax.legend(frameon=False, bbox_to_anchor=(1.04, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / "stacked_fractions_by_obesity.png", dpi=300)
    fig.savefig(outdir / "stacked_fractions_by_obesity.pdf")
    plt.close(fig)


def plot_sample_fractions(sample_table: pd.DataFrame, outdir: Path) -> None:
    dat = sample_table[sample_table["obesity_group"].isin(["lean", "obese"])].copy()
    dat["group_order"] = dat["obesity_group"].map({"lean": 0, "obese": 1}).astype(int)
    dat = dat.sort_values(["group_order", "Sample_for_analysis"])
    if dat.empty:
        return
    frac = dat[CALL_ORDER].div(dat[CALL_ORDER].sum(axis=1).replace(0, np.nan), axis=0)
    fig_w = max(7, 0.45 * dat.shape[0])
    fig, ax = plt.subplots(figsize=(fig_w, 4.5))
    bottom = np.zeros(dat.shape[0])
    x = np.arange(dat.shape[0])
    for call in CALL_ORDER:
        vals = frac[call].values
        ax.bar(x, vals, bottom=bottom, label=call)
        bottom += np.nan_to_num(vals)
    labels = [f"{s}\n({g})" for s, g in zip(dat["Sample_for_analysis"], dat["obesity_group"])]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Fraction of cells")
    ax.set_title("P/NP call fractions per sample")
    ax.legend(frameon=False, bbox_to_anchor=(1.04, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / "stacked_fractions_by_sample.png", dpi=300)
    fig.savefig(outdir / "stacked_fractions_by_sample.pdf")
    plt.close(fig)


def plot_p_fraction_points(sample_table: pd.DataFrame, outdir: Path, metric: str = "P_fraction_called") -> None:
    dat = sample_table[sample_table["obesity_group"].isin(["lean", "obese"])].copy()
    if dat.empty:
        return
    fig, ax = plt.subplots(figsize=(5, 4))
    groups = ["lean", "obese"]
    for i, group in enumerate(groups):
        y = pd.to_numeric(dat.loc[dat["obesity_group"] == group, metric], errors="coerce").dropna().values
        if y.size == 0:
            continue
        jitter = np.linspace(-0.08, 0.08, y.size) if y.size > 1 else np.array([0.0])
        ax.scatter(np.full(y.size, i) + jitter, y, s=45, label=group)
        ax.plot([i - 0.18, i + 0.18], [np.median(y), np.median(y)], lw=2)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups)
    ax.set_ylabel(metric.replace("_", " "))
    ax.set_title("Sample-level P-like fraction by obesity group")
    ax.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(outdir / f"sample_level_{metric}_by_obesity.png", dpi=300)
    fig.savefig(outdir / f"sample_level_{metric}_by_obesity.pdf")
    plt.close(fig)


def maybe_read_h5ad(path: Path):
    if ad is None or not path.exists():
        return None
    print(f"[h5ad] loading: {path}")
    return ad.read_h5ad(path)


def align_obs_to_calls(adata, calls: pd.DataFrame) -> pd.DataFrame:
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    # Prefer calls index. If not matching, try barcode suffixes.
    common = obs.index.intersection(calls.index)
    if len(common) >= max(10, 0.5 * min(obs.shape[0], calls.shape[0])):
        merged = obs.join(calls[["call_for_analysis", "obesity_group", "Sample_for_analysis", "gsm_inferred", "P_prob", "NP_prob"]].drop(columns=[c for c in ["P_prob", "NP_prob"] if c not in calls.columns], errors="ignore"), how="left")
        return merged

    # Fallback: use obs columns already present.
    for col in ["call", "call_standard"]:
        if col in obs.columns and "call_for_analysis" not in obs.columns:
            obs["call_for_analysis"] = obs[col].astype(str).replace({"P": "P_only", "NP": "NP_only"})
    if "Sample_for_analysis" not in obs.columns:
        obs["Sample_for_analysis"] = obs.get("Sample", pd.Series("unknown_sample", index=obs.index)).astype(str)
    if "obesity_group" not in obs.columns:
        tmp = infer_sample_and_gsm(obs, choose_sample_col(obs, "auto"))
        tmp = infer_obesity_group(tmp, "auto", DEFAULT_LEAN, DEFAULT_OBESE)
        obs["obesity_group"] = tmp["obesity_group"].astype(str)
    return obs


def add_calls_to_adata_obs(adata, calls: pd.DataFrame) -> None:
    ann = align_obs_to_calls(adata, calls)
    for col in ["call_for_analysis", "obesity_group", "Sample_for_analysis", "gsm_inferred"]:
        if col in ann.columns:
            adata.obs[col] = ann[col].reindex(adata.obs_names).values if ann.index.equals(adata.obs_names) else ann[col].values
    for col in ["P_prob", "NP_prob"]:
        if col in calls.columns and col not in adata.obs:
            vals = calls[col].reindex(adata.obs_names)
            if vals.notna().sum() > 0:
                adata.obs[col] = vals.values


def plot_umap(adata, outdir: Path, max_points: int) -> None:
    if "X_umap" not in adata.obsm:
        print("[warn] X_umap not found in h5ad; skipping UMAP plots")
        return
    n = adata.n_obs
    rng = np.random.default_rng(2026)
    idx = np.arange(n)
    if n > max_points:
        idx = np.sort(rng.choice(idx, size=max_points, replace=False))
    coords = adata.obsm["X_umap"][idx]
    obs = adata.obs.iloc[idx].copy()

    for col, fname, title in [
        ("obesity_group", "umap_by_obesity", "UMAP by obesity group"),
        ("call_for_analysis", "umap_by_pnp_call", "UMAP by P/NP call"),
    ]:
        if col not in obs.columns:
            continue
        fig, ax = plt.subplots(figsize=(6, 5))
        vals = obs[col].astype(str)
        for val in sorted(vals.unique()):
            m = vals == val
            ax.scatter(coords[m, 0], coords[m, 1], s=3, alpha=0.65, label=val)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_title(title)
        ax.legend(markerscale=4, frameon=False, bbox_to_anchor=(1.04, 1), loc="upper left")
        fig.tight_layout()
        fig.savefig(outdir / f"{fname}.png", dpi=300)
        fig.savefig(outdir / f"{fname}.pdf")
        plt.close(fig)


def plot_probability_scatter(calls: pd.DataFrame, outdir: Path, max_points: int) -> None:
    if "P_prob" not in calls.columns or "NP_prob" not in calls.columns:
        return
    dat = calls[calls["obesity_group"].isin(["lean", "obese"])].copy()
    if dat.empty:
        return
    if dat.shape[0] > max_points:
        dat = dat.sample(n=max_points, random_state=2026)
    fig, ax = plt.subplots(figsize=(5, 5))
    for group in ["lean", "obese"]:
        sub = dat[dat["obesity_group"] == group]
        ax.scatter(pd.to_numeric(sub["P_prob"], errors="coerce"), pd.to_numeric(sub["NP_prob"], errors="coerce"), s=5, alpha=0.4, label=group)
    ax.set_xlabel("P probability")
    ax.set_ylabel("NP probability")
    ax.set_title("P vs NP probabilities by obesity group")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(outdir / "scatter_P_vs_NP_probability_by_obesity.png", dpi=300)
    fig.savefig(outdir / "scatter_P_vs_NP_probability_by_obesity.pdf")
    plt.close(fig)


def get_matrix_for_expression(adata):
    if "counts" in adata.layers:
        X = adata.layers["counts"]
    else:
        X = adata.X
    return X


def mean_expr_vector(adata, gene: str, mask: np.ndarray) -> tuple[float, float]:
    if gene not in adata.var_names:
        return np.nan, np.nan
    gi = int(np.where(adata.var_names == gene)[0][0])
    X = get_matrix_for_expression(adata)
    if sp is not None and sp.issparse(X):
        vals = X[mask, gi].toarray().ravel()
    else:
        vals = np.asarray(X[mask, gi]).ravel()
    if vals.size == 0:
        return np.nan, np.nan
    return float(np.mean(np.log1p(vals))), float(np.mean(vals > 0))


def gene_expression_summaries(adata, genes: Sequence[str], outdir: Path, min_samples: int = 1) -> pd.DataFrame:
    if adata is None:
        return pd.DataFrame()
    obs = adata.obs.copy()
    required = ["Sample_for_analysis", "obesity_group", "call_for_analysis"]
    if not all(c in obs.columns for c in required):
        print("[warn] h5ad obs lacks annotations needed for expression summaries; skipping genes")
        return pd.DataFrame()
    present_genes = [g for g in genes if g in adata.var_names]
    if not present_genes:
        print("[warn] none of the requested genes are in h5ad var_names")
        return pd.DataFrame()

    rows = []
    for sample, sample_obs in obs.groupby("Sample_for_analysis", observed=True):
        for group in ["lean", "obese", "unknown"]:
            for call in CALL_ORDER:
                mask = (obs["Sample_for_analysis"].astype(str).values == str(sample)) & \
                       (obs["obesity_group"].astype(str).values == group) & \
                       (obs["call_for_analysis"].astype(str).values == call)
                n = int(mask.sum())
                if n == 0:
                    continue
                for gene in present_genes:
                    mean_log1p, pct_expr = mean_expr_vector(adata, gene, mask)
                    rows.append({
                        "Sample_for_analysis": sample,
                        "obesity_group": group,
                        "call": call,
                        "gene": gene,
                        "n_cells": n,
                        "mean_log1p_counts": mean_log1p,
                        "pct_expr": pct_expr,
                    })
    expr = pd.DataFrame(rows)
    expr.to_csv(outdir / "gene_expression_by_sample_obesity_call.tsv", sep="\t", index=False)

    if not expr.empty:
        # Group-level summary.
        grp = (
            expr.groupby(["obesity_group", "call", "gene"], observed=True)
            .agg(
                n_samples=("Sample_for_analysis", "nunique"),
                mean_log1p_counts=("mean_log1p_counts", "mean"),
                median_log1p_counts=("mean_log1p_counts", "median"),
                mean_pct_expr=("pct_expr", "mean"),
            )
            .reset_index()
        )
        grp.to_csv(outdir / "gene_expression_group_summary.tsv", sep="\t", index=False)
        plot_gene_heatmap(grp, outdir, min_samples=min_samples)
    return expr


def plot_gene_heatmap(group_expr: pd.DataFrame, outdir: Path, min_samples: int = 1) -> None:
    if group_expr.empty:
        return
    # Make a simple heatmap-like matrix for mean log1p expression by group/call.
    sub = group_expr[(group_expr["obesity_group"].isin(["lean", "obese"])) & (group_expr["n_samples"] >= min_samples)].copy()
    if sub.empty:
        return
    sub["group_call"] = sub["obesity_group"].astype(str) + "_" + sub["call"].astype(str)
    mat = sub.pivot_table(index="gene", columns="group_call", values="mean_log1p_counts", aggfunc="mean")
    # Keep genes in input-ish order with present columns.
    mat = mat.dropna(how="all")
    if mat.empty:
        return
    fig_h = max(5, 0.28 * mat.shape[0])
    fig_w = max(6, 0.65 * mat.shape[1])
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(mat.values, aspect="auto")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels(mat.columns, rotation=45, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index)
    ax.set_title("Target gene mean log1p counts by obesity group and P/NP call")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("mean log1p counts")
    fig.tight_layout()
    fig.savefig(outdir / "target_gene_expression_heatmap_by_obesity_call.png", dpi=300)
    fig.savefig(outdir / "target_gene_expression_heatmap_by_obesity_call.pdf")
    plt.close(fig)


def write_split_h5ads(adata, outdir: Path) -> None:
    if adata is None:
        return
    if "obesity_group" not in adata.obs:
        return
    for group in ["lean", "obese"]:
        mask = adata.obs["obesity_group"].astype(str).values == group
        if int(mask.sum()) == 0:
            continue
        out = outdir / f"gse155960_{group}_scored_pnp.h5ad"
        adata[mask].copy().write_h5ad(out)
        print(f"[save] {group} h5ad -> {out}")


def main() -> None:
    args = parse_args()
    calls_path = Path(args.calls_tsv).resolve()
    h5ad_path = Path(args.h5ad).resolve() if args.h5ad else Path("__missing__")
    prepared_path = Path(args.prepared_h5ad).resolve() if args.prepared_h5ad else Path("__missing__")
    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)

    calls = read_calls(calls_path)
    call_col = choose_call_col(calls, args.call_col)
    calls = clean_calls(calls, call_col)
    sample_col = choose_sample_col(calls, args.sample_col)
    calls = infer_sample_and_gsm(calls, sample_col)
    calls = infer_obesity_group(calls, args.group_col, split_csv(args.lean_samples), split_csv(args.obese_samples))

    calls.to_csv(outdir / "calls_with_obesity_group.tsv.gz", sep="\t", compression="gzip")

    tables = count_and_fraction_tables(calls, outdir)
    tests = run_basic_tests(tables["counts_sample"], outdir)

    # Load h5ad only after tables are done so a missing h5ad does not block core analysis.
    adata = maybe_read_h5ad(h5ad_path)
    if adata is None and prepared_path.exists():
        adata = maybe_read_h5ad(prepared_path)
    if adata is not None:
        add_calls_to_adata_obs(adata, calls)
        # Save obs with new group/call annotations.
        adata.obs.to_csv(outdir / "scored_h5ad_obs_with_obesity_group.tsv.gz", sep="\t", compression="gzip")
        if args.write_split_h5ad:
            write_split_h5ads(adata, outdir)

    if not args.no_figures:
        figdir = outdir / "figures"
        ensure_dir(figdir)
        plot_stacked_counts(tables["counts_group"], figdir)
        plot_stacked_fractions(tables["counts_group"], figdir)
        plot_sample_fractions(tables["counts_sample"], figdir)
        plot_p_fraction_points(tables["counts_sample"], figdir, metric="P_fraction_all")
        plot_p_fraction_points(tables["counts_sample"], figdir, metric="P_fraction_called")
        plot_probability_scatter(calls, figdir, max_points=args.umap_max_points)
        if adata is not None:
            plot_umap(adata, figdir, max_points=args.umap_max_points)
            gene_expression_summaries(adata, split_csv(args.genes), outdir, min_samples=args.dotplot_min_samples)

    settings = {
        "calls_tsv": str(calls_path),
        "h5ad": str(h5ad_path),
        "prepared_h5ad": str(prepared_path),
        "outdir": str(outdir),
        "call_col": call_col,
        "sample_col": sample_col,
        "group_col": args.group_col,
        "lean_samples": split_csv(args.lean_samples),
        "obese_samples": split_csv(args.obese_samples),
        "n_cells": int(calls.shape[0]),
        "n_samples": int(calls["Sample_for_analysis"].nunique()),
        "obesity_counts": calls["obesity_group"].astype(str).value_counts(dropna=False).to_dict(),
    }
    save_json(settings, outdir / "analysis_settings.json")

    print("[done] obesity P/NP analysis")
    print(f"[done] outdir: {outdir}")
    print("[done] key tables:")
    print(f"  {outdir / 'counts_by_obesity_call.tsv'}")
    print(f"  {outdir / 'counts_fractions_by_sample_obesity.tsv'}")
    print(f"  {outdir / 'lean_vs_obese_sample_level_tests.tsv'}")


if __name__ == "__main__":
    main()
