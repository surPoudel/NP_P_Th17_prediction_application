#!/usr/bin/env python3
"""Compare P/NP call summaries between public adipose datasets.

This is intentionally a lightweight post-prediction summary script. It reads the
`csf_ms_calls.tsv` files produced by the predictor for GSE155960 and GSE198809,
adds simple dataset/group labels, and writes per-sample P/NP fractions.

It does not perform DE. Use its output to decide which samples/groups are usable
before doing pseudobulk DE/pathway analysis.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

GSE155960_SAMPLE_GROUP = {
    "GSM4717158": "lean",
    "GSM4717159": "lean",
    "GSM4717160": "lean",
    "GSM4717161": "obese",
    "GSM4717162": "obese",
    "GSM4717163": "obese",
}

CALL_CATEGORIES = ["P_only", "NP_only", "ambiguous"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gse155960-calls", required=True, help="Path to GSE155960 csf_ms_calls.tsv")
    p.add_argument("--gse198809-calls", required=True, help="Path to GSE198809 csf_ms_calls.tsv")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument(
        "--gse198809-group-col",
        default="auto",
        help=(
            "Column in GSE198809 calls used for diabetes/group labels. Use auto to guess "
            "from diabetes/glucose/status/condition-like columns."
        ),
    )
    p.add_argument("--sample-col", default="Sample")
    return p.parse_args()


def read_calls(path: str | Path, dataset: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    if "call" not in df.columns:
        raise ValueError(f"{path} does not contain a 'call' column")
    df = df.copy()
    df["dataset"] = dataset
    return df


def first_present(cols: Iterable[str], candidates: Iterable[str]) -> str | None:
    cols_set = set(cols)
    for c in candidates:
        if c in cols_set:
            return c
    return None


def infer_gse155960_group(df: pd.DataFrame, sample_col: str) -> pd.Series:
    vals = pd.Series("unknown", index=df.index, dtype="object")
    text_cols = [c for c in [sample_col, "gsm_accession", "title", "source_name", "characteristics_ch1", "characteristics_ch1_2"] if c in df.columns]
    text = df[text_cols].astype(str).agg(" | ".join, axis=1) if text_cols else pd.Series("", index=df.index)

    for gsm, group in GSE155960_SAMPLE_GROUP.items():
        vals[text.str.contains(gsm, case=False, regex=False, na=False)] = group

    vals[text.str.contains("obese", case=False, regex=False, na=False)] = "obese"
    vals[text.str.contains("lean", case=False, regex=False, na=False)] = "lean"
    vals[text.str.contains("CD45 negative", case=False, regex=False, na=False)] = vals + "_cd45neg"
    vals[text.str.contains("CD45 positive", case=False, regex=False, na=False)] = vals.str.replace("unknown", "cd45pos", regex=False)
    return vals


def choose_gse198809_group_col(df: pd.DataFrame, requested: str) -> str | None:
    if requested and requested != "auto":
        if requested not in df.columns:
            raise KeyError(f"Requested GSE198809 group column {requested!r} not found. Available: {list(df.columns)}")
        return requested
    exact_candidates = [
        "diabetes", "diabetes_status", "glucose_status", "glycemic_status", "status",
        "condition", "group", "disease", "Diagnosis", "diagnosis", "HIV", "hiv",
    ]
    col = first_present(df.columns, exact_candidates)
    if col is not None:
        return col
    lowered = {c.lower(): c for c in df.columns}
    for key in ["diabetes", "glucose", "glycemic", "condition", "status", "diagnosis", "hiv"]:
        for low, original in lowered.items():
            if key in low:
                return original
    return None


def clean_group_values(s: pd.Series) -> pd.Series:
    out = s.astype(str).replace({"nan": "unknown", "None": "unknown", "": "unknown"})
    return out


def summarize(df: pd.DataFrame, sample_col: str) -> pd.DataFrame:
    if sample_col not in df.columns:
        df = df.copy()
        df[sample_col] = "all_cells"
    group_cols = ["dataset", "group", sample_col]
    counts = (
        df.groupby(group_cols + ["call"], observed=True)
        .size()
        .unstack(fill_value=0)
        .reindex(columns=CALL_CATEGORIES, fill_value=0)
        .reset_index()
    )
    counts["n_called_pnp"] = counts["P_only"] + counts["NP_only"]
    counts["n_total"] = counts["n_called_pnp"] + counts["ambiguous"]
    counts["p_fraction_of_pnp"] = np.where(counts["n_called_pnp"] > 0, counts["P_only"] / counts["n_called_pnp"], np.nan)
    counts["p_fraction_of_total"] = np.where(counts["n_total"] > 0, counts["P_only"] / counts["n_total"], np.nan)
    counts["ambiguous_fraction"] = np.where(counts["n_total"] > 0, counts["ambiguous"] / counts["n_total"], np.nan)
    return counts


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    g155 = read_calls(args.gse155960_calls, "GSE155960")
    g198 = read_calls(args.gse198809_calls, "GSE198809")

    g155["group"] = infer_gse155960_group(g155, args.sample_col)
    group_col = choose_gse198809_group_col(g198, args.gse198809_group_col)
    if group_col is None:
        g198["group"] = "unknown"
    else:
        g198["group"] = clean_group_values(g198[group_col])

    combined = pd.concat([g155, g198], axis=0, join="outer", ignore_index=False)
    combined.to_csv(outdir / "combined_calls_with_dataset_group.tsv", sep="\t")

    per_sample = summarize(combined, args.sample_col)
    per_sample.to_csv(outdir / "pnp_fraction_by_dataset_group_sample.tsv", sep="\t", index=False)

    per_group = (
        per_sample.groupby(["dataset", "group"], observed=True)
        .agg(
            n_samples=(args.sample_col, "nunique"),
            total_cells=("n_total", "sum"),
            total_p=("P_only", "sum"),
            total_np=("NP_only", "sum"),
            total_ambiguous=("ambiguous", "sum"),
            mean_p_fraction_of_pnp=("p_fraction_of_pnp", "mean"),
            median_p_fraction_of_pnp=("p_fraction_of_pnp", "median"),
        )
        .reset_index()
    )
    per_group.to_csv(outdir / "pnp_fraction_by_dataset_group.tsv", sep="\t", index=False)

    available_198_cols = pd.DataFrame({"gse198809_available_columns": list(g198.columns)})
    available_198_cols.to_csv(outdir / "gse198809_available_call_columns.tsv", sep="\t", index=False)
    pd.DataFrame([{"gse198809_group_col_used": group_col or "none_found"}]).to_csv(
        outdir / "comparison_settings.tsv", sep="\t", index=False
    )

    print(f"[done] wrote {outdir / 'pnp_fraction_by_dataset_group_sample.tsv'}")
    print(f"[done] wrote {outdir / 'pnp_fraction_by_dataset_group.tsv'}")
    print(f"[info] GSE198809 group column used: {group_col or 'none_found'}")


if __name__ == "__main__":
    main()
