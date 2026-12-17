#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Build multi-method TWAS evidence matrix from S-PrediXcan / FUSION / JTI.

For each phenotype, collect per-method × tissue gene p-values and summarize:
  - best p / tissue per method
  - n tissues significant (Bonferroni within method-tissue)
  - methods hitting the gene
"""

from __future__ import annotations
import os

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
RES = ROOT / "data/08_results"
OUT = RES / "06_TWAS_matrix"


def ensembl_id(x: str) -> str:
    s = str(x)
    m = re.match(r"(ENSG\d+)", s)
    return m.group(1) if m else s


def load_spredixcan(pheno: str) -> pd.DataFrame:
    d = RES / "01_SPrediXcan" / pheno
    rows = []
    for f in sorted(d.glob("*.csv")):
        df = pd.read_csv(f)
        if "pvalue" not in df.columns:
            continue
        gcol = "gene" if "gene" in df.columns else "gene_name"
        n = max(len(df), 1)
        thr = 0.05 / n
        for _, r in df.dropna(subset=["pvalue"]).iterrows():
            gid = ensembl_id(r[gcol])
            rows.append(
                {
                    "gene": gid,
                    "gene_name": r.get("gene_name", gid),
                    "method": "SPrediXcan",
                    "tissue": f.stem,
                    "pvalue": float(r["pvalue"]),
                    "zscore": float(r["zscore"]) if pd.notna(r.get("zscore")) else np.nan,
                    "sig_bonf": float(r["pvalue"]) < thr,
                }
            )
    return pd.DataFrame(rows)


def load_jti(pheno: str) -> pd.DataFrame:
    d = RES / "05_JTI" / pheno
    if not d.exists():
        return pd.DataFrame()
    rows = []
    for f in sorted(d.glob("*.csv")):
        df = pd.read_csv(f)
        if "pvalue" not in df.columns:
            continue
        n = max(len(df), 1)
        thr = 0.05 / n
        for _, r in df.dropna(subset=["pvalue"]).iterrows():
            gid = ensembl_id(r["gene"])
            rows.append(
                {
                    "gene": gid,
                    "gene_name": r.get("gene_name", gid),
                    "method": "JTI",
                    "tissue": f.stem,
                    "pvalue": float(r["pvalue"]),
                    "zscore": float(r["zscore"]) if pd.notna(r.get("zscore")) else np.nan,
                    "sig_bonf": float(r["pvalue"]) < thr,
                }
            )
    return pd.DataFrame(rows)


def load_fusion(pheno: str) -> pd.DataFrame:
    d = RES / "04_FUSION" / pheno
    if not d.exists():
        return pd.DataFrame()
    rows = []
    for f in sorted(d.glob("*/*.fusion.tsv")):
        tissue = f.parent.name
        df = pd.read_csv(f, sep="\t")
        if "TWAS.P" not in df.columns:
            continue
        # FUSION pads fields with spaces
        for c in ["TWAS.P", "TWAS.Z", "ID"]:
            if c in df.columns:
                df[c] = df[c].astype(str).str.strip()
        df["TWAS.P"] = pd.to_numeric(df["TWAS.P"], errors="coerce")
        df["TWAS.Z"] = pd.to_numeric(df["TWAS.Z"], errors="coerce")
        df = df.dropna(subset=["TWAS.P"])
        n = max(len(df), 1)
        thr = 0.05 / n
        for _, r in df.iterrows():
            gid = ensembl_id(r["ID"])
            rows.append(
                {
                    "gene": gid,
                    "gene_name": gid,
                    "method": "FUSION",
                    "tissue": tissue,
                    "pvalue": float(r["TWAS.P"]),
                    "zscore": float(r["TWAS.Z"]) if pd.notna(r["TWAS.Z"]) else np.nan,
                    "sig_bonf": float(r["TWAS.P"]) < thr,
                }
            )
    return pd.DataFrame(rows)


def summarize(long_df: pd.DataFrame) -> pd.DataFrame:
    if long_df.empty:
        return long_df
    # best per method
    parts = []
    for method, sub in long_df.groupby("method"):
        best = sub.sort_values("pvalue").groupby("gene", as_index=False).first()
        best = best.rename(
            columns={
                "pvalue": f"{method}_best_p",
                "zscore": f"{method}_best_z",
                "tissue": f"{method}_best_tissue",
            }
        )
        n_sig = (
            sub.loc[sub["sig_bonf"]]
            .groupby("gene")["tissue"]
            .nunique()
            .rename(f"{method}_n_tissue_bonf")
        )
        gname = sub.groupby("gene")["gene_name"].agg(
            lambda s: s.dropna().astype(str).replace(s.name, np.nan).mode().iloc[0]
            if len(s.dropna())
            else s.name
        )
        # simpler gene_name: first non-ENSG-looking or first
        names = {}
        for g, gg in sub.groupby("gene"):
            nm = gg["gene_name"].dropna().astype(str)
            pref = [x for x in nm if not x.startswith("ENSG")]
            names[g] = pref[0] if pref else (nm.iloc[0] if len(nm) else g)
        out = best[
            ["gene", f"{method}_best_p", f"{method}_best_z", f"{method}_best_tissue"]
        ].copy()
        out[f"{method}_n_tissue_bonf"] = out["gene"].map(n_sig).fillna(0).astype(int)
        out["gene_name"] = out["gene"].map(names)
        parts.append(out.set_index("gene"))

    mat = parts[0]
    for p in parts[1:]:
        mat = mat.join(p.drop(columns=["gene_name"], errors="ignore"), how="outer")
        if "gene_name" not in mat.columns and "gene_name" in p.columns:
            mat["gene_name"] = p["gene_name"]
        elif "gene_name" in p.columns:
            mat["gene_name"] = mat["gene_name"].fillna(p["gene_name"])

    methods = sorted(long_df["method"].unique())
    mat["n_methods"] = sum(
        (mat[f"{m}_best_p"].notna()).astype(int) for m in methods if f"{m}_best_p" in mat.columns
    )
    mat["n_methods_bonf"] = sum(
        (mat.get(f"{m}_n_tissue_bonf", 0) > 0).astype(int) for m in methods
    )
    # best p across methods
    pcols = [f"{m}_best_p" for m in methods if f"{m}_best_p" in mat.columns]
    mat["best_p_any"] = mat[pcols].min(axis=1, skipna=True)
    mat = mat.reset_index().sort_values(["n_methods_bonf", "best_p_any"], ascending=[False, True])
    return mat


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("phenotypes", nargs="*", default=["MIGRAINE", "MA", "MO"])
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    for pheno in args.phenotypes:
        print(f"== {pheno} ==")
        chunks = [load_spredixcan(pheno), load_jti(pheno), load_fusion(pheno)]
        long_df = pd.concat([c for c in chunks if c is not None and len(c)], ignore_index=True)
        if long_df.empty:
            print(f"  no data for {pheno}")
            continue
        long_path = OUT / f"{pheno}.twas_long.tsv.gz"
        long_df.to_csv(long_path, sep="\t", index=False, compression="gzip")
        mat = summarize(long_df)
        mat_path = OUT / f"{pheno}.twas_matrix.tsv"
        mat.to_csv(mat_path, sep="\t", index=False)
        print(f"  long={len(long_df)} rows -> {long_path}")
        print(f"  matrix genes={len(mat)} -> {mat_path}")
        top = mat.head(15)
        cols = [c for c in ["gene", "gene_name", "n_methods_bonf", "best_p_any"] if c in top.columns]
        print(top[cols].to_string(index=False))


if __name__ == "__main__":
    main()
