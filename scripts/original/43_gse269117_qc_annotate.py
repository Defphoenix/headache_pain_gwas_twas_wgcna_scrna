#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""GSE269117 PBMC scRNA: load h5 → QC → integrate → cluster → annotate.

Inputs:  data/09_scRNA/GSE269117/
Outputs: data/08_results/22_scRNA_GSE269117/
Contrast policy (approved): primary MI+VM vs HC; MD retained as disease control.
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

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DEFAULT_IN = ROOT / "data/09_scRNA/GSE269117"
DEFAULT_OUT = ROOT / "data/08_results/22_scRNA_GSE269117"

# Canonical PBMC markers (coarse)
MARKERS = {
    "T_CD4": ["IL7R", "CD3D", "CD4", "LTB"],
    "T_CD8": ["CD8A", "CD8B", "CD3D", "GZMK"],
    "NK": ["NKG7", "GNLY", "KLRD1", "PRF1"],
    "B": ["MS4A1", "CD79A", "CD79B", "BANK1"],
    "Plasma": ["JCHAIN", "MZB1", "IGHG1"],
    "Mono_CD14": ["LYZ", "S100A8", "S100A9", "CD14"],
    "Mono_CD16": ["FCGR3A", "MS4A7", "CSF1R"],
    "DC": ["FCER1A", "CST3", "CLEC10A"],
    "Platelet": ["PPBP", "PF4", "GP9"],
    "HSPC": ["CD34", "SPINK2"],
}


def load_merged(indir: Path) -> sc.AnnData:
    clin = pd.read_csv(indir / "clinical.tsv", sep="\t")
    adatas = []
    for _, row in clin.iterrows():
        h5 = indir / "RAW" / row["h5_file"]
        ad = sc.read_10x_h5(h5)
        ad.var_names_make_unique()
        ad.obs["SampleID"] = row["SampleID"]
        ad.obs["GSM"] = row["GSM"]
        ad.obs["Group_code"] = row["Group_code"]
        ad.obs["Group"] = row["Group"]
        # approved primary contrast label
        if row["Group_code"] in ("MI", "VM"):
            ad.obs["Contrast"] = "MI_VM"
        elif row["Group_code"] == "HC":
            ad.obs["Contrast"] = "HC"
        else:
            ad.obs["Contrast"] = "MD"
        adatas.append(ad)
        print(f"  loaded {row['SampleID']}: {ad.n_obs} cells × {ad.n_vars} genes")
    adata = sc.concat(adatas, join="outer", label="batch_idx", index_unique="-")
    adata.obs_names_make_unique()
    return adata


def annotate_coarse(adata: sc.AnnData) -> sc.AnnData:
    """Score marker sets and assign majority label per leiden cluster."""
    present = {}
    for name, genes in MARKERS.items():
        g = [x for x in genes if x in adata.var_names]
        if len(g) >= 2:
            sc.tl.score_genes(adata, g, score_name=f"score_{name}", use_raw=False)
            present[name] = g
    score_cols = [f"score_{k}" for k in present]
    # cluster-level mean scores
    cl = (
        adata.obs[["leiden"] + score_cols]
        .groupby("leiden", observed=True)[score_cols]
        .mean()
    )
    mapping = {}
    for cluster, row in cl.iterrows():
        best = row.idxmax().replace("score_", "")
        mapping[str(cluster)] = best
    adata.obs["celltype_coarse"] = adata.obs["leiden"].astype(str).map(mapping)
    cl.to_csv(adata.uns["_out_cluster_scores"])
    pd.Series(mapping, name="celltype_coarse").to_csv(
        adata.uns["_out_cluster_map"], header=True
    )
    return adata


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--indir", type=Path, default=DEFAULT_IN)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--min_genes", type=int, default=200)
    ap.add_argument("--max_genes", type=int, default=5000)
    ap.add_argument("--max_mt", type=float, default=20.0)
    ap.add_argument("--n_hvg", type=int, default=3000)
    ap.add_argument("--n_pcs", type=int, default=30)
    ap.add_argument("--resolution", type=float, default=0.6)
    args = ap.parse_args()

    out = args.outdir
    for sub in ("00_qc", "01_umap", "02_annotation", "objects"):
        (out / sub).mkdir(parents=True, exist_ok=True)

    sc.settings.figdir = str(out / "01_umap")
    sc.settings.set_figure_params(dpi=120, facecolor="white")

    print("[1] load")
    adata = load_merged(args.indir)
    print(f"  merged: {adata.n_obs} cells × {adata.n_vars} genes")

    print("[2] QC")
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    qc_before = adata.obs.groupby("SampleID", observed=True).size().rename("n_before")
    adata = adata[
        (adata.obs["n_genes_by_counts"] >= args.min_genes)
        & (adata.obs["n_genes_by_counts"] <= args.max_genes)
        & (adata.obs["pct_counts_mt"] <= args.max_mt)
    ].copy()
    qc_after = adata.obs.groupby("SampleID", observed=True).size().rename("n_after")
    qc_tab = pd.concat([qc_before, qc_after], axis=1).fillna(0).astype(int)
    qc_tab["Group_code"] = (
        adata.obs.drop_duplicates("SampleID").set_index("SampleID")["Group_code"]
    )
    qc_tab.to_csv(out / "00_qc/cells_per_sample.tsv", sep="\t")
    adata.obs.groupby(["Group_code", "Contrast"], observed=True).size().rename("n_cells").to_csv(
        out / "00_qc/cells_per_group.tsv", sep="\t"
    )
    print(f"  after QC: {adata.n_obs} cells")

    print("[3] normalize + HVG + PCA")
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_hvg, batch_key="SampleID", flavor="seurat")
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=args.n_pcs, svd_solver="arpack")

    print("[4] Harmony + neighbors + UMAP + leiden")
    use_rep = "X_pca"
    try:
        import harmonypy as hm

        ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs[["SampleID"]], "SampleID")
        Z = np.asarray(ho.Z_corr)
        if Z.shape[0] != adata.n_obs:
            Z = Z.T
        adata.obsm["X_pca_harmony"] = Z
        use_rep = "X_pca_harmony"
        print("  Harmony OK", Z.shape)
    except Exception as e:
        print(f"  Harmony failed ({e}); using PCA")
    sc.pp.neighbors(adata, use_rep=use_rep, n_pcs=args.n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden")

    print("[5] annotate")
    adata.uns["_out_cluster_scores"] = str(out / "02_annotation/cluster_marker_scores.tsv")
    adata.uns["_out_cluster_map"] = str(out / "02_annotation/leiden_to_celltype.tsv")
    # score on full expression: temporarily use raw for scores
    # restore gene space via raw
    full = adata.raw.to_adata()
    full.obs = adata.obs.copy()
    full.obsm = adata.obsm.copy()
    full.uns = adata.uns.copy()
    # put leiden etc already in obs
    adata_ann = full
    adata_ann.uns["_out_cluster_scores"] = str(out / "02_annotation/cluster_marker_scores.tsv")
    adata_ann.uns["_out_cluster_map"] = str(out / "02_annotation/leiden_to_celltype.tsv")
    # need leiden on full - copy from adata
    annotate_coarse(adata_ann)
    # sync labels back
    adata.obs["celltype_coarse"] = adata_ann.obs["celltype_coarse"]
    for c in adata_ann.obs.columns:
        if c.startswith("score_"):
            adata.obs[c] = adata_ann.obs[c]

    # composition tables
    comp = (
        adata.obs.groupby(["Contrast", "celltype_coarse"], observed=True)
        .size()
        .rename("n")
        .reset_index()
    )
    comp["frac"] = comp.groupby("Contrast")["n"].transform(lambda s: s / s.sum())
    comp.to_csv(out / "02_annotation/composition_by_contrast.tsv", sep="\t", index=False)
    comp_g = (
        adata.obs.groupby(["Group_code", "celltype_coarse"], observed=True)
        .size()
        .rename("n")
        .reset_index()
    )
    comp_g["frac"] = comp_g.groupby("Group_code")["n"].transform(lambda s: s / s.sum())
    comp_g.to_csv(out / "02_annotation/composition_by_group.tsv", sep="\t", index=False)

    print("[6] plots")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for ax, color in zip(axes, ["leiden", "celltype_coarse", "Contrast"]):
        sc.pl.umap(adata, color=color, ax=ax, show=False, frameon=False, title=color)
    fig.tight_layout()
    fig.savefig(out / "01_umap/umap_overview.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    pivot = comp.pivot(index="celltype_coarse", columns="Contrast", values="frac").fillna(0)
    pivot.plot(kind="bar", ax=ax)
    ax.set_ylabel("fraction of cells")
    ax.set_title("Cell-type composition by Contrast")
    fig.tight_layout()
    fig.savefig(out / "02_annotation/composition_bar.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # marker dotplot on raw genes
    marker_flat = []
    for gs in MARKERS.values():
        marker_flat.extend([g for g in gs if g in adata_ann.var_names])
    marker_flat = list(dict.fromkeys(marker_flat))
    if marker_flat:
        sc.pl.dotplot(
            adata_ann,
            var_names=marker_flat,
            groupby="celltype_coarse",
            show=False,
            save="_markers_celltype.png",
        )
        # scanpy writes to figdir with prefix
        src = Path(sc.settings.figdir) / "dotplot_markers_celltype.png"
        if src.exists():
            src.replace(out / "02_annotation/dotplot_markers_celltype.png")

    print("[7] save object")
    # save annotated object with log-normalized full genes for downstream
    adata_ann.write_h5ad(out / "objects/GSE269117.annotated.h5ad", compression="gzip")
    # also save reduced for quick umap
    adata.write_h5ad(out / "objects/GSE269117.hvg_umap.h5ad", compression="gzip")

    (out / "README.md").write_text(
        f"""# 22_scRNA_GSE269117

PBMC scRNA from `data/09_scRNA/GSE269117/`.

## Contrast (approved)
- Primary: **MI_VM** (MI+VM) vs **HC**
- MD retained as disease control only

## QC
- min_genes={args.min_genes}, max_genes={args.max_genes}, max_mt={args.max_mt}%
- After QC: {adata.n_obs} cells
- Harmony on SampleID; leiden res={args.resolution}

## Key outputs
- `00_qc/cells_per_sample.tsv`
- `01_umap/umap_overview.png`
- `02_annotation/composition_by_contrast.tsv`
- `objects/GSE269117.annotated.h5ad`  ← next scripts

## Next
`44_gse269117_core_metabolism.py` — core 9 genes + metabolism scores.
"""
    )
    print("OK", out)


if __name__ == "__main__":
    main()
