#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Native scanpy panels A/B/C for Fig5 (GSE269117 PBMC, genes11).

A — atlas / QC / dendrogram
B — genes11 dotplot / heatmap / stacked violin / feature UMAP
C — rank_genes_groups markers (heatmap / dotplot / matrixplot)

Outputs under:
  data/08_results/22_scRNA_GSE269117/09_scanpy_native/{A_atlas,B_genes11,C_markers}/
"""
from __future__ import annotations
import os

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
H5AD = ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad"
OUT = ROOT / "data/08_results/22_scRNA_GSE269117/09_scanpy_native"

GENES11 = [
    "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "LYVE1", "REEP3",
    "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1",
]
PBMC_ORDER = ["T_CD4", "T_CD8", "NK", "B", "Mono_CD14", "Mono_CD16"]


def _save(fig, path: Path, dpi: int = 150):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote {path.relative_to(OUT.parent)}")


def _save_scanpy_fig(obj, path: Path, dpi: int = 150):
    """Save DotPlot/MatrixPlot/StackedViolin or matplotlib Figure."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if hasattr(obj, "savefig"):
        obj.savefig(path, dpi=dpi, bbox_inches="tight")
    elif hasattr(obj, "figure"):
        obj.figure.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(obj.figure)
    else:
        # Axes / list of Axes
        try:
            fig = obj[0].figure if isinstance(obj, (list, tuple)) else obj.figure
        except Exception:
            fig = plt.gcf()
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    print(f"  wrote {path.relative_to(OUT.parent)}")


def plot_A(adata: sc.AnnData, out: Path):
    print("== A atlas ==")
    # A1 UMAP overview (refresh native)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for ax, color in zip(axes, ["leiden", "celltype_coarse", "Contrast"]):
        sc.pl.umap(adata, color=color, ax=ax, show=False, frameon=False, title=color)
    fig.tight_layout()
    _save(fig, out / "A1_umap_leiden_celltype_Contrast.png")

    # A2 UMAP split by Contrast (cell type color)
    contrasts = [c for c in ["HC", "MI_VM", "MD"] if c in set(adata.obs["Contrast"])]
    fig, axes = plt.subplots(1, len(contrasts), figsize=(5 * len(contrasts), 4.2))
    if len(contrasts) == 1:
        axes = [axes]
    for ax, c in zip(axes, contrasts):
        sub = adata[adata.obs["Contrast"] == c]
        sc.pl.umap(
            sub, color="celltype_coarse", ax=ax, show=False, frameon=False,
            title=f"Contrast = {c}", legend_loc="right margin" if c == contrasts[-1] else "none",
        )
    fig.tight_layout()
    _save(fig, out / "A2_umap_celltype_by_Contrast.png")

    # A3 UMAP Group_code
    fig, ax = plt.subplots(figsize=(6.5, 5))
    sc.pl.umap(adata, color="Group_code", ax=ax, show=False, frameon=False, title="Group_code")
    _save(fig, out / "A3_umap_Group_code.png")

    # A4 QC violins
    sc.pl.violin(
        adata,
        keys=["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        groupby="Contrast",
        rotation=0,
        show=False,
    )
    _save(plt.gcf(), out / "A4_qc_violin_by_Contrast.png")

    # A5 PCA variance
    sc.pl.pca_variance_ratio(adata, n_pcs=30, show=False)
    _save(plt.gcf(), out / "A5_pca_variance_ratio.png")

    # A6 dendrogram of cell types
    sc.tl.dendrogram(adata, groupby="celltype_coarse")
    sc.pl.dendrogram(adata, groupby="celltype_coarse", show=False)
    _save(plt.gcf(), out / "A6_dendrogram_celltype_coarse.png")
    # A7 composition stacked bar (scanpy-style from obs)
    ct = [c for c in PBMC_ORDER if c in adata.obs["celltype_coarse"].cat.categories]
    adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].cat.reorder_categories(
        [c for c in ct if c in adata.obs["celltype_coarse"].unique()]
        + [c for c in adata.obs["celltype_coarse"].cat.categories if c not in ct],
        ordered=True,
    )
    tab = pd.crosstab(adata.obs["Contrast"], adata.obs["celltype_coarse"], normalize="index")
    fig, ax = plt.subplots(figsize=(7, 4))
    tab.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("fraction")
    ax.set_title("Cell-type composition (stacked) by Contrast")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
    fig.tight_layout()
    _save(fig, out / "A7_composition_stacked_by_Contrast.png")


def plot_B(adata: sc.AnnData, genes: list[str], out: Path):
    print("== B genes11 ==")
    # ensure category order
    present_ct = [c for c in PBMC_ORDER if c in adata.obs["celltype_coarse"].unique()]
    adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].cat.reorder_categories(
        present_ct + [c for c in adata.obs["celltype_coarse"].cat.categories if c not in present_ct],
        ordered=True,
    )

    # B1 official bubble / dotplot
    dp = sc.pl.dotplot(
        adata, var_names=genes, groupby="celltype_coarse",
        standard_scale="var", show=False, return_fig=True,
    )
    _save_scanpy_fig(dp, out / "B1_dotplot_genes11_by_celltype.png")

    # B2 matrixplot
    mp = sc.pl.matrixplot(
        adata, var_names=genes, groupby="celltype_coarse",
        standard_scale="var", cmap="viridis", show=False, return_fig=True,
    )
    _save_scanpy_fig(mp, out / "B2_matrixplot_genes11_by_celltype.png")

    # B3 stacked violin
    sv = sc.pl.stacked_violin(
        adata, var_names=genes, groupby="celltype_coarse",
        show=False, return_fig=True,
    )
    _save_scanpy_fig(sv, out / "B3_stacked_violin_genes11.png")
    # B4 heatmap (scanpy)
    # subsample for speed/clarity if huge
    sc.pl.heatmap(
        adata, var_names=genes, groupby="celltype_coarse",
        standard_scale="var", show_gene_labels=True, show=False,
        swap_axes=True, figsize=(8, 5),
    )
    _save(plt.gcf(), out / "B4_heatmap_genes11_scanpy.png")

    # B5 % expressing heatmap (table-faithful, same as 44 style but genes11)
    rows = []
    X = adata[:, genes].X
    if hasattr(X, "toarray"):
        X = X.toarray()
    for i, g in enumerate(genes):
        for ct in present_ct:
            mask = (adata.obs["celltype_coarse"].values == ct)
            v = X[mask, i]
            rows.append({"gene": g, "celltype_coarse": ct, "pct_expr": float((v > 0).mean() * 100)})
    pct = pd.DataFrame(rows).pivot(index="gene", columns="celltype_coarse", values="pct_expr")
    pct = pct.reindex(index=genes, columns=present_ct)
    pct.to_csv(out / "B5_genes11_pct_expr.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(8, 5.5))
    sns.heatmap(pct.fillna(0), cmap="YlOrRd", annot=True, fmt=".1f", ax=ax)
    ax.set_title("genes11 % expressing by cell type")
    fig.tight_layout()
    _save(fig, out / "B5_genes11_pct_heatmap.png")

    # B6 feature UMAPs (batch in pages of 6)
    for page, start in enumerate(range(0, len(genes), 6), start=1):
        chunk = genes[start:start + 6]
        n = len(chunk)
        fig, axes = plt.subplots(2, 3, figsize=(12, 7))
        axes = axes.ravel()
        for ax, g in zip(axes, chunk):
            sc.pl.umap(adata, color=g, ax=ax, show=False, frameon=False, cmap="Reds", vmin=0)
        for ax in axes[n:]:
            ax.axis("off")
        fig.suptitle(f"genes11 feature UMAP (page {page})", y=1.01)
        fig.tight_layout()
        _save(fig, out / f"B6_umap_genes11_features_p{page}.png")

    # B7 tracksplot
    sc.pl.tracksplot(
        adata, var_names=genes, groupby="celltype_coarse", show=False,
    )
    _save(plt.gcf(), out / "B7_tracksplot_genes11.png")


def plot_C(adata: sc.AnnData, out: Path, n_genes: int = 10):
    print("== C rank_genes_groups ==")
    # Wilcoxon DE per cell type
    sc.tl.rank_genes_groups(
        adata, groupby="celltype_coarse", method="wilcoxon",
        pts=True, key_added="rank_genes_celltype",
    )
    # export top table
    df = sc.get.rank_genes_groups_df(adata, group=None, key="rank_genes_celltype")
    df.to_csv(out / "C0_rank_genes_groups_celltype_all.tsv", sep="\t", index=False)
    top = (
        df.sort_values(["group", "scores"], ascending=[True, False])
        .groupby("group", observed=True)
        .head(n_genes)
    )
    top.to_csv(out / f"C0_rank_genes_groups_celltype_top{n_genes}.tsv", sep="\t", index=False)

    # C1 classic rank plot
    sc.pl.rank_genes_groups(
        adata, n_genes=n_genes, key="rank_genes_celltype", show=False, sharey=False,
    )
    _save(plt.gcf(), out / "C1_rank_genes_groups_overview.png")

    # C2 heatmap of top markers
    sc.pl.rank_genes_groups_heatmap(
        adata, n_genes=n_genes, key="rank_genes_celltype", show=False,
        show_gene_labels=True, figsize=(12, 8),
    )
    _save(plt.gcf(), out / f"C2_rank_genes_groups_heatmap_top{n_genes}.png")

    # C3 dotplot of top markers
    sc.pl.rank_genes_groups_dotplot(
        adata, n_genes=n_genes, key="rank_genes_celltype", show=False,
    )
    _save(plt.gcf(), out / f"C3_rank_genes_groups_dotplot_top{n_genes}.png")

    # C4 matrixplot
    sc.pl.rank_genes_groups_matrixplot(
        adata, n_genes=n_genes, key="rank_genes_celltype", show=False,
    )
    _save(plt.gcf(), out / f"C4_rank_genes_groups_matrixplot_top{n_genes}.png")

    # C5 stacked violin (top markers)
    sc.pl.rank_genes_groups_stacked_violin(
        adata, n_genes=min(5, n_genes), key="rank_genes_celltype", show=False,
    )
    _save(plt.gcf(), out / "C5_rank_genes_groups_stacked_violin_top5.png")

    # optional: also DE within MI_VM vs HC overall (coarse disease)
    # keep as secondary — only if both present
    if set(["MI_VM", "HC"]).issubset(set(adata.obs["Contrast"].astype(str))):
        print("  + C6 Contrast MI_VM vs HC (global)")
        ad2 = adata[adata.obs["Contrast"].isin(["MI_VM", "HC"])].copy()
        sc.tl.rank_genes_groups(
            ad2, groupby="Contrast", groups=["MI_VM"], reference="HC",
            method="wilcoxon", key_added="rank_genes_contrast",
        )
        sc.get.rank_genes_groups_df(ad2, group="MI_VM", key="rank_genes_contrast").to_csv(
            out / "C6_rank_genes_MI_VM_vs_HC.tsv", sep="\t", index=False,
        )
        sc.pl.rank_genes_groups(
            ad2, n_genes=20, key="rank_genes_contrast", show=False, sharey=False,
        )
        _save(plt.gcf(), out / "C6_rank_genes_MI_VM_vs_HC_overview.png")


def main():
    sc.settings.verbosity = 1
    sc.settings.set_figure_params(dpi=120, facecolor="white", fontsize=10)
    sc.settings.figdir = str(OUT / "_scanpy_autosave")
    Path(sc.settings.figdir).mkdir(parents=True, exist_ok=True)

    for sub in ("A_atlas", "B_genes11", "C_markers"):
        (OUT / sub).mkdir(parents=True, exist_ok=True)

    print("load", H5AD)
    adata = sc.read_h5ad(H5AD)
    # categorical
    if not isinstance(adata.obs["celltype_coarse"].dtype, pd.CategoricalDtype):
        adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].astype("category")

    genes = [g for g in GENES11 if g in adata.var_names]
    missing = [g for g in GENES11 if g not in adata.var_names]
    print(f"genes11 present {len(genes)}/{len(GENES11)}; missing={missing}")

    plot_A(adata, OUT / "A_atlas")
    plot_B(adata, genes, OUT / "B_genes11")
    plot_C(adata, OUT / "C_markers", n_genes=10)

    # skip full h5ad rewrite (nullable-string write issues on this anndata build);
    # DE tables already exported under C_markers/

    (OUT / "README.md").write_text(
        f"""# 09_scanpy_native — Fig5 A/B/C (scanpy native)

Object: `{H5AD.name}`  
Gene set: soft+causal genes11 ({len(genes)} present).

## A_atlas
UMAP (overview / by Contrast / Group), QC violin, PCA variance, dendrogram, stacked composition.

## B_genes11
dotplot, matrixplot, stacked violin, heatmap, %expressing heatmap, feature UMAPs, tracksplot.

## C_markers
`rank_genes_groups` (wilcoxon) by `celltype_coarse` → heatmap / dotplot / matrixplot / violin;
optional MI_VM vs HC overview.

Re-run:
```bash
{ROOT}/miniconda3/envs/gfh01/bin/python {ROOT}/scripts/62_gse269117_scanpy_native_ABC.py
```
""",
        encoding="utf-8",
    )
    print("DONE →", OUT)


if __name__ == "__main__":
    main()
