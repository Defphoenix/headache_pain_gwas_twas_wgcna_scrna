#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Initial QC / overview plots for migraine pipeline.

Outputs under data/08_results/02_plots/
- GWAS: QQ plot (subsampled) + Manhattan (P < 1e-3 only, for speed)
- S-PrediXcan: volcano + top hits barplot per available tissue CSV
"""

from __future__ import annotations
import os

import argparse
import gzip
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DATA = ROOT / "data"
GWAS_DIR = DATA / "08_results/00_GWAS_QC"
SPX_DIR = DATA / "08_results/01_SPrediXcan"
OUT_DIR = DATA / "08_results/02_plots"


def ensure_outdir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def plot_gwas_qq(pheno: str, n_sample: int = 500_000) -> Path | None:
    path = GWAS_DIR / f"{pheno}.standard.tsv.gz"
    if not path.exists():
        print(f"SKIP GWAS missing: {path}")
        return None

    # reservoir-style: read P in chunks and keep random sample
    rng = np.random.default_rng(42)
    sample = []
    n_seen = 0
    for chunk in pd.read_csv(
        path, sep="\t", compression="gzip", usecols=["P"], chunksize=1_000_000
    ):
        p = chunk["P"].to_numpy(dtype=float)
        p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
        for val in p:
            n_seen += 1
            if len(sample) < n_sample:
                sample.append(val)
            else:
                j = rng.integers(0, n_seen)
                if j < n_sample:
                    sample[j] = val

    if not sample:
        print(f"SKIP empty P for {pheno}")
        return None

    obs = -np.log10(np.sort(np.asarray(sample)))
    exp = -np.log10(np.linspace(1 / len(obs), 1, len(obs)))

    out = OUT_DIR / "gwas" / f"{pheno}_QQ.png"
    ensure_outdir(out.parent)
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(exp, obs, s=4, alpha=0.35, c="#1f4e79", linewidths=0)
    m = max(exp.max(), obs.max())
    ax.plot([0, m], [0, m], color="#b35c1e", lw=1)
    ax.set_xlabel(r"Expected $-\log_{10}(P)$")
    ax.set_ylabel(r"Observed $-\log_{10}(P)$")
    ax.set_title(f"{pheno} GWAS QQ (n≈{len(obs):,})")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)
    print(f"OK {out}")
    return out


def plot_gwas_manhattan(pheno: str, p_keep: float = 1e-3) -> Path | None:
    path = GWAS_DIR / f"{pheno}.standard.tsv.gz"
    if not path.exists():
        return None

    keep = []
    for chunk in pd.read_csv(
        path,
        sep="\t",
        compression="gzip",
        usecols=["CHR", "BP", "P"],
        chunksize=1_000_000,
    ):
        c = chunk[(chunk["P"] > 0) & (chunk["P"] <= p_keep)].copy()
        if len(c):
            keep.append(c)
    if not keep:
        print(f"SKIP no variants with P<{p_keep} for {pheno}")
        return None

    df = pd.concat(keep, ignore_index=True)
    df["CHR"] = df["CHR"].astype(str).str.replace("^chr", "", regex=True)
    # numeric chrom order
    def chrom_key(x: str) -> int:
        if x.isdigit():
            return int(x)
        return {"X": 23, "Y": 24, "MT": 25, "M": 25}.get(x.upper(), 99)

    chroms = sorted(df["CHR"].unique(), key=chrom_key)
    offset = 0
    xs = []
    ys = []
    colors = []
    ticks = []
    tick_labels = []
    palette = ["#1f4e79", "#6b8cae"]
    for i, chrom in enumerate(chroms):
        sub = df[df["CHR"] == chrom]
        x = sub["BP"].to_numpy(dtype=float) + offset
        xs.append(x)
        ys.append(-np.log10(sub["P"].to_numpy(dtype=float)))
        colors.append(np.full(len(sub), palette[i % 2]))
        ticks.append(offset + (sub["BP"].max() - sub["BP"].min()) / 2 + sub["BP"].min())
        tick_labels.append(chrom)
        offset += float(sub["BP"].max()) + 1e7

    out = OUT_DIR / "gwas" / f"{pheno}_Manhattan_p{p_keep:g}.png"
    ensure_outdir(out.parent)
    fig, ax = plt.subplots(figsize=(12, 4))
    ax.scatter(
        np.concatenate(xs),
        np.concatenate(ys),
        c=np.concatenate(colors),
        s=6,
        alpha=0.7,
        linewidths=0,
    )
    ax.axhline(-np.log10(5e-8), color="#b35c1e", ls="--", lw=1)
    ax.set_xticks(ticks)
    ax.set_xticklabels(tick_labels, fontsize=7)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title(f"{pheno} Manhattan (shown P ≤ {p_keep:g})")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)
    print(f"OK {out}")
    return out


def plot_spredixcan(pheno: str, tissue: str) -> list[Path]:
    path = SPX_DIR / pheno / f"{tissue}.csv"
    if not path.exists():
        print(f"SKIP SPrediXcan missing: {path}")
        return []

    df = pd.read_csv(path)
    if "pvalue" not in df.columns or "zscore" not in df.columns:
        print(f"SKIP bad columns: {path}")
        return []

    df = df.dropna(subset=["pvalue", "zscore"]).copy()
    df = df[df["pvalue"] > 0]
    if df.empty:
        return []

    outs = []
    outdir = OUT_DIR / "spredixcan" / pheno
    ensure_outdir(outdir)

    # volcano
    df["neglogp"] = -np.log10(df["pvalue"])
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(df["zscore"], df["neglogp"], s=8, alpha=0.4, c="#1f4e79", linewidths=0)
    thr = -np.log10(0.05 / max(len(df), 1))
    ax.axhline(thr, color="#b35c1e", ls="--", lw=1, label=f"Bonferroni 0.05 (n={len(df)})")
    ax.set_xlabel("zscore")
    ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title(f"{pheno} / {tissue} S-PrediXcan")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    p1 = outdir / f"{tissue}_volcano.png"
    fig.savefig(p1, dpi=150)
    plt.close(fig)
    outs.append(p1)
    print(f"OK {p1}")

    # top hits
    top = df.nsmallest(20, "pvalue").copy()
    label = top["gene_name"].fillna(top["gene"]) if "gene_name" in top.columns else top["gene"]
    fig, ax = plt.subplots(figsize=(7, 6))
    y = np.arange(len(top))[::-1]
    ax.barh(y, -np.log10(top["pvalue"]), color="#1f4e79")
    ax.set_yticks(y)
    ax.set_yticklabels(label, fontsize=8)
    ax.set_xlabel(r"$-\log_{10}(P)$")
    ax.set_title(f"{pheno} / {tissue} top 20 genes")
    fig.tight_layout()
    p2 = outdir / f"{tissue}_top20.png"
    fig.savefig(p2, dpi=150)
    plt.close(fig)
    outs.append(p2)
    print(f"OK {p2}")
    return outs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--phenotypes",
        nargs="+",
        default=["MIGRAINE", "MA", "MO"],
    )
    ap.add_argument(
        "--skip-gwas-plots",
        action="store_true",
        help="Only plot S-PrediXcan outputs",
    )
    args = ap.parse_args()
    ensure_outdir(OUT_DIR)

    if not args.skip_gwas_plots:
        for pheno in args.phenotypes:
            plot_gwas_qq(pheno)
            plot_gwas_manhattan(pheno)

    # plot every available SPrediXcan csv for requested phenotypes
    for pheno in args.phenotypes:
        d = SPX_DIR / pheno
        if not d.exists():
            continue
        for csv in sorted(d.glob("*.csv")):
            plot_spredixcan(pheno, csv.stem)

    print(f"Plots written under: {OUT_DIR}")


if __name__ == "__main__":
    main()
