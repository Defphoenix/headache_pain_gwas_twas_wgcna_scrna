#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Convert FinnGen standard GWAS -> FUSION sumstats (SNP A1 A2 Z [BETA SE P N]).

Keeps only SNPs present in FUSION LDREF (1000G EUR) to shrink I/O.
"""

from __future__ import annotations
import os

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
GWAS_DIR = ROOT / "data/08_results/00_GWAS_QC"
LDREF_DIR = ROOT / "data/04_FUSION/LDREF/LDREF"
OUT_DIR = ROOT / "data/08_results/04_FUSION/sumstats"


def load_ldref_snps() -> set[str]:
    snps: set[str] = set()
    for bim in sorted(LDREF_DIR.glob("1000G.EUR.*.bim")):
        # CHR SNP CM BP A1 A2
        df = pd.read_csv(
            bim,
            sep="\t",
            header=None,
            usecols=[1],
            names=["SNP"],
            dtype=str,
        )
        snps.update(df["SNP"].tolist())
    return snps


def convert_one(pheno: str, ldref_snps: set[str], force: bool = False) -> Path:
    src = GWAS_DIR / f"{pheno}.standard.tsv.gz"
    out = OUT_DIR / f"{pheno}.fusion.sumstats.txt"
    if out.exists() and not force:
        print(f"SKIP exists: {out}")
        return out
    if not src.exists():
        raise FileNotFoundError(src)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    keep_chunks = []
    n_in = n_rs = n_keep = 0
    usecols = ["SNP", "EA", "NEA", "BETA", "SE", "P", "N"]
    for chunk in pd.read_csv(
        src, sep="\t", compression="gzip", usecols=usecols, chunksize=1_000_000
    ):
        n_in += len(chunk)
        c = chunk.dropna(subset=["SNP", "EA", "NEA", "BETA", "SE"]).copy()
        c = c[c["SNP"].astype(str).str.startswith("rs")]
        n_rs += len(c)
        c = c[c["SNP"].isin(ldref_snps)]
        if c.empty:
            continue
        c["SE"] = pd.to_numeric(c["SE"], errors="coerce")
        c["BETA"] = pd.to_numeric(c["BETA"], errors="coerce")
        c = c[(c["SE"] > 0) & c["BETA"].notna()]
        c["Z"] = c["BETA"] / c["SE"]
        c = c.rename(columns={"EA": "A1", "NEA": "A2"})
        keep_chunks.append(c[["SNP", "A1", "A2", "Z", "BETA", "SE", "P", "N"]])
        n_keep += len(c)

    if not keep_chunks:
        raise RuntimeError(f"No overlapping SNPs for {pheno}")

    out_df = pd.concat(keep_chunks, ignore_index=True)
    # Prefer first occurrence if duplicates
    out_df = out_df.drop_duplicates(subset=["SNP"], keep="first")
    out_df.to_csv(out, sep="\t", index=False, float_format="%.6g")
    print(
        f"OK {pheno}: in={n_in} rs={n_rs} ldref_overlap={n_keep} "
        f"unique={len(out_df)} -> {out}"
    )
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("phenotypes", nargs="*", default=["MIGRAINE", "MA", "MO"])
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    print("Loading LDREF SNP ids...")
    ldref = load_ldref_snps()
    print(f"LDREF SNPs: {len(ldref)}")
    for pheno in args.phenotypes:
        convert_one(pheno, ldref, force=args.force)


if __name__ == "__main__":
    main()
