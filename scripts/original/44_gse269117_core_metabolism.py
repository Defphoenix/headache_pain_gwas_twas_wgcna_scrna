#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""GSE269117: core 9-gene maps + metabolism scores + MI_VM vs HC summaries.

Input:  22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad
Output: 22_scRNA_GSE269117/03_core_genes/ 04_metabolism/
"""
from __future__ import annotations
import os

import argparse
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse
from scipy.stats import mannwhitneyu

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DEFAULT_H5AD = ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad"
DEFAULT_OUT = ROOT / "data/08_results/22_scRNA_GSE269117"
CORE_PANEL = ROOT / "data/08_results/21_core_story_MR/core_panel.tsv"
CAND34 = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"

# compact curated gene sets for mito / energy story
GENESETS = {
    "OXPHOS": [
        "NDUFA1", "NDUFA4", "NDUFB3", "NDUFS2", "SDHA", "SDHB", "UQCRB", "UQCRC1",
        "COX4I1", "COX5A", "COX6A1", "COX7A2", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PF",
    ],
    "Glycolysis": [
        "HK1", "HK2", "GPI", "PFKL", "ALDOA", "TPI1", "GAPDH", "PGK1", "PGAM1",
        "ENO1", "PKM", "LDHA", "LDHB",
    ],
    "BCAA_metabolism": [
        "BCAT1", "BCAT2", "BCKDHA", "BCKDHB", "DBT", "DLD", "IVD", "MCCC1", "MCCC2",
        "ACADSB", "HMGCL", "OXCT1",
    ],
    "Heme_iron": [
        "ALAS1", "ALAS2", "HMBS", "UROD", "CPOX", "PPOX", "FECH", "HMOX1", "FTH1",
        "FTL", "TFRC", "SLC25A37", "SLC25A38",
    ],
    "Lactate_citrate": [
        "LDHA", "LDHB", "SLC16A1", "SLC16A3", "CS", "ACO2", "IDH2", "IDH3A", "MDH2",
        "SUCLG1", "FH",
    ],
}


def _X_col(adata: sc.AnnData, gene: str):
    if gene not in adata.var_names:
        return None
    x = adata[:, gene].X
    if sparse.issparse(x):
        return np.asarray(x.todense()).ravel()
    return np.asarray(x).ravel()


def gene_by_celltype(adata: sc.AnnData, genes: list[str]) -> pd.DataFrame:
    rows = []
    for g in genes:
        vec = _X_col(adata, g)
        if vec is None:
            rows.append(
                {
                    "gene": g,
                    "present": 0,
                    "celltype_coarse": "NA",
                    "mean_expr": np.nan,
                    "pct_expr": np.nan,
                    "n_cells": 0,
                }
            )
            continue
        df = pd.DataFrame(
            {
                "expr": vec,
                "celltype_coarse": adata.obs["celltype_coarse"].astype(str).values,
                "Contrast": adata.obs["Contrast"].astype(str).values,
            }
        )
        for ct, sub in df.groupby("celltype_coarse", observed=True):
            rows.append(
                {
                    "gene": g,
                    "present": 1,
                    "celltype_coarse": ct,
                    "mean_expr": float(sub["expr"].mean()),
                    "pct_expr": float((sub["expr"] > 0).mean() * 100),
                    "n_cells": int(len(sub)),
                }
            )
    return pd.DataFrame(rows)


def contrast_tests(adata: sc.AnnData, genes: list[str]) -> pd.DataFrame:
    """Per celltype, MI_VM vs HC Mann-Whitney on expression."""
    rows = []
    mask_base = adata.obs["Contrast"].isin(["MI_VM", "HC"])
    ad = adata[mask_base].copy()
    for g in genes:
        vec = _X_col(ad, g)
        if vec is None:
            continue
        tmp = pd.DataFrame(
            {
                "expr": vec,
                "ct": ad.obs["celltype_coarse"].astype(str).values,
                "contrast": ad.obs["Contrast"].astype(str).values,
            }
        )
        for ct, sub in tmp.groupby("ct", observed=True):
            a = sub.loc[sub["contrast"] == "MI_VM", "expr"]
            b = sub.loc[sub["contrast"] == "HC", "expr"]
            if len(a) < 20 or len(b) < 20:
                continue
            try:
                stat, p = mannwhitneyu(a, b, alternative="two-sided")
            except ValueError:
                continue
            rows.append(
                {
                    "gene": g,
                    "celltype_coarse": ct,
                    "n_MI_VM": int(len(a)),
                    "n_HC": int(len(b)),
                    "mean_MI_VM": float(a.mean()),
                    "mean_HC": float(b.mean()),
                    "delta_mean": float(a.mean() - b.mean()),
                    "pct_MI_VM": float((a > 0).mean() * 100),
                    "pct_HC": float((b > 0).mean() * 100),
                    "pval_mw": float(p),
                }
            )
    out = pd.DataFrame(rows)
    if len(out):
        out["padj_bh"] = _bh(out["pval_mw"].values)
    return out


def _bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = np.empty(n)
    ranked[order] = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(ranked, 0, 1)


def score_sets(adata: sc.AnnData) -> list[str]:
    scored = []
    for name, genes in GENESETS.items():
        g = [x for x in genes if x in adata.var_names]
        if len(g) < 3:
            print(f"  skip {name}: only {len(g)} genes")
            continue
        sc.tl.score_genes(adata, g, score_name=f"gs_{name}", use_raw=False)
        scored.append(name)
        print(f"  scored {name}: {len(g)} genes")
    return scored


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    out_core = args.outdir / "03_core_genes"
    out_met = args.outdir / "04_metabolism"
    out_core.mkdir(parents=True, exist_ok=True)
    out_met.mkdir(parents=True, exist_ok=True)

    print("[1] load", args.h5ad)
    adata = sc.read_h5ad(args.h5ad)
    print(f"  {adata.n_obs} cells × {adata.n_vars} genes")

    core = pd.read_csv(CORE_PANEL, sep="\t")
    genes9 = core["gene_symbol"].tolist()
    genes34 = pd.read_csv(CAND34, sep="\t")["gene_symbol"].tolist()

    print("[2] core 9 gene×celltype")
    gct = gene_by_celltype(adata, genes9)
    gct.to_csv(out_core / "core9_gene_by_celltype.tsv", sep="\t", index=False)
    # wide pct heatmap
    pivot = gct[gct["present"] == 1].pivot(
        index="gene", columns="celltype_coarse", values="pct_expr"
    )
    pivot = pivot.reindex(genes9)
    pivot.to_csv(out_core / "core9_pct_expr_heatmap.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.heatmap(pivot.fillna(0), cmap="YlOrRd", annot=True, fmt=".0f", ax=ax)
    ax.set_title("Core 9 genes: % expressing cells")
    fig.tight_layout()
    fig.savefig(out_core / "core9_pct_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # UMAP feature plots
    present9 = [g for g in genes9 if g in adata.var_names]
    if present9 and "X_umap" in adata.obsm:
        sc.settings.figdir = str(out_core)
        sc.pl.umap(
            adata,
            color=present9,
            ncols=3,
            show=False,
            frameon=False,
            save="_core9_features.png",
        )

    print("[3] MI_VM vs HC tests (core 9)")
    tests = contrast_tests(adata, genes9)
    tests.to_csv(out_core / "core9_MI_VM_vs_HC_by_celltype.tsv", sep="\t", index=False)
    if len(tests):
        top = tests.sort_values("pval_mw").head(30)
        top.to_csv(out_core / "core9_MI_VM_vs_HC_top30.tsv", sep="\t", index=False)

    print("[4] 34-gene overlay (supplement)")
    g34 = gene_by_celltype(adata, genes34)
    g34.to_csv(out_core / "panel34_gene_by_celltype.tsv", sep="\t", index=False)
    # presence summary
    summ = (
        g34.groupby("gene", observed=True)
        .agg(
            present=("present", "max"),
            best_pct=("pct_expr", "max"),
            best_celltype=("pct_expr", lambda s: g34.loc[s.idxmax(), "celltype_coarse"] if s.notna().any() else "NA"),
        )
        .reset_index()
    )
    # fix best_celltype properly
    rows = []
    for g, sub in g34.groupby("gene", observed=True):
        sub2 = sub.dropna(subset=["pct_expr"])
        if sub2.empty or sub2["present"].max() == 0:
            rows.append({"gene": g, "present": 0, "best_pct": np.nan, "best_celltype": "NA"})
        else:
            i = sub2["pct_expr"].idxmax()
            rows.append(
                {
                    "gene": g,
                    "present": 1,
                    "best_pct": float(sub2.loc[i, "pct_expr"]),
                    "best_celltype": sub2.loc[i, "celltype_coarse"],
                }
            )
    pd.DataFrame(rows).to_csv(out_core / "panel34_best_celltype.tsv", sep="\t", index=False)

    print("[5] metabolism gene-set scores")
    scored = score_sets(adata)
    score_rows = []
    for name in scored:
        col = f"gs_{name}"
        for (ct, contrast), sub in adata.obs.groupby(
            ["celltype_coarse", "Contrast"], observed=True
        ):
            score_rows.append(
                {
                    "geneset": name,
                    "celltype_coarse": ct,
                    "Contrast": contrast,
                    "n": int(len(sub)),
                    "mean_score": float(sub[col].mean()),
                    "median_score": float(sub[col].median()),
                }
            )
    score_df = pd.DataFrame(score_rows)
    score_df.to_csv(out_met / "geneset_scores_by_celltype_contrast.tsv", sep="\t", index=False)

    # MI_VM vs HC on scores within celltype
    met_tests = []
    mask = adata.obs["Contrast"].isin(["MI_VM", "HC"])
    for name in scored:
        col = f"gs_{name}"
        tmp = adata.obs.loc[mask, ["celltype_coarse", "Contrast", col]].copy()
        for ct, sub in tmp.groupby("celltype_coarse", observed=True):
            a = sub.loc[sub["Contrast"] == "MI_VM", col]
            b = sub.loc[sub["Contrast"] == "HC", col]
            if len(a) < 20 or len(b) < 20:
                continue
            stat, p = mannwhitneyu(a, b, alternative="two-sided")
            met_tests.append(
                {
                    "geneset": name,
                    "celltype_coarse": ct,
                    "n_MI_VM": int(len(a)),
                    "n_HC": int(len(b)),
                    "mean_MI_VM": float(a.mean()),
                    "mean_HC": float(b.mean()),
                    "delta_mean": float(a.mean() - b.mean()),
                    "pval_mw": float(p),
                }
            )
    met_t = pd.DataFrame(met_tests)
    if len(met_t):
        met_t["padj_bh"] = _bh(met_t["pval_mw"].values)
        met_t.to_csv(out_met / "geneset_MI_VM_vs_HC.tsv", sep="\t", index=False)

    if scored:
        # boxplot per geneset for main cell types
        for name in scored:
            col = f"gs_{name}"
            plot_df = adata.obs.loc[
                adata.obs["Contrast"].isin(["MI_VM", "HC"]),
                ["celltype_coarse", "Contrast", col],
            ]
            fig, ax = plt.subplots(figsize=(10, 4))
            sns.boxplot(
                data=plot_df,
                x="celltype_coarse",
                y=col,
                hue="Contrast",
                ax=ax,
                fliersize=0.5,
            )
            ax.set_title(f"{name}: MI_VM vs HC")
            ax.tick_params(axis="x", rotation=45)
            fig.tight_layout()
            fig.savefig(out_met / f"boxplot_{name}.png", dpi=150, bbox_inches="tight")
            plt.close(fig)

    # write updated object with scores
    adata.write_h5ad(
        args.outdir / "objects/GSE269117.annotated_scored.h5ad", compression="gzip"
    )

    (out_core / "README.md").write_text(
        """# 03_core_genes

- `core9_gene_by_celltype.tsv` / heatmap: expression of story genes
- `core9_MI_VM_vs_HC_by_celltype.tsv`: Mann-Whitney per cell type
- `panel34_*`: supplement overlay for full TWAS panel
"""
    )
    (out_met / "README.md").write_text(
        """# 04_metabolism

Gene-set scores (OXPHOS, Glycolysis, BCAA, Heme_iron, Lactate_citrate)
compared MI_VM vs HC within each coarse cell type.
"""
    )
    print("OK core+metabolism →", args.outdir)


if __name__ == "__main__":
    main()
