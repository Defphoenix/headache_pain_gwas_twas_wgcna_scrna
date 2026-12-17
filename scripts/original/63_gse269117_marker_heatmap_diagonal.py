#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fix C2-style marker heatmap: specific DE genes + matched diagonal order.

Writes under 09_scanpy_native/C_markers/:
  C2b_specific_markers.tsv
  C2b_rank_genes_heatmap_diagonal.png
  C2c_classical_PBMC_markers_heatmap.png  (textbook markers; may be weak if not DE)
  C2d_classical_significant_markers.tsv
  C2d_classical_significant_heatmap.png  (classical ∩ significant DE)
  C2e_unique_classical_markers.tsv
  C2e_unique_classical_heatmap.png  (unique-sig first; RdYlBu_r)
"""
from __future__ import annotations
import os

import argparse
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
H5AD = ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad"
OUT = ROOT / "data/08_results/22_scRNA_GSE269117/09_scanpy_native/C_markers"
TOP_TSV = OUT / "C0_rank_genes_groups_celltype_top10.tsv"
ALL_TSV = OUT / "C0_rank_genes_groups_celltype_all.tsv"

# Row / column block order (left→right = top→bottom on diagonal)
CT_ORDER = ["B", "Mono_CD14", "Mono_CD16", "T_CD4", "NK", "T_CD8"]

# Classical PBMC markers (expanded candidate pool; C2d keeps only significant)
CLASSICAL = {
    "B": ["MS4A1", "CD79A", "CD79B", "BANK1", "IGHM", "CD19", "CD74", "HLA-DRA", "HLA-DQA1", "CD37", "PAX5", "FCRL1"],
    "Mono_CD14": ["LYZ", "S100A8", "S100A9", "CD14", "VCAN", "FCN1", "CST3", "TYROBP", "CTSS", "AIF1"],
    "Mono_CD16": ["FCGR3A", "MS4A7", "CSF1R", "CDKN1C", "CX3CR1", "LST1", "IFITM3", "SERPINA1", "CD68", "VCAN", "S100A8"],
    "T_CD4": ["IL7R", "CD3D", "CD4", "LTB", "LEF1", "TCF7", "CCR7", "MAL", "CD3E", "CD3G", "CD40LG"],
    "NK": ["NKG7", "GNLY", "KLRD1", "PRF1", "GZMB", "KLRF1", "NCAM1", "FCGR3A", "CST7", "GZMA", "FGFBP2"],
    "T_CD8": ["CD8A", "CD8B", "CD3D", "GZMK", "CCL5", "GZMH", "CD3E", "CD3G", "NKG7", "CTSW"],
}

# Curated: unique-sig first, then type-specific shared (approved panel)
C2E_PANEL = {
    "B": ["BANK1", "MS4A1", "IGHM", "PAX5", "CD79A", "CD79B"],
    "Mono_CD14": ["LYZ"],
    "Mono_CD16": ["CSF1R", "MS4A7", "CD68", "LST1", "VCAN", "S100A8"],
    "T_CD4": ["LEF1", "TCF7", "IL7R", "LTB", "CD4", "MAL"],
    "NK": ["GNLY", "KLRD1", "NKG7", "FGFBP2", "GZMB", "KLRF1"],
    "T_CD8": ["CD8A", "CD8B", "GZMK"],
}


def select_specific(df: pd.DataFrame, n_per: int = 8) -> dict[str, list[str]]:
    """Filter wilcoxon hits for cell-type specificity."""
    d = df.copy()
    # specificity: high in group, low in others, decent fold-change
    d = d[
        (d["logfoldchanges"] >= 1.0)
        & (d["pct_nz_group"] >= 0.35)
        & (d["pct_nz_reference"] <= 0.35)
        & ((d["pct_nz_group"] - d["pct_nz_reference"]) >= 0.25)
        & (d["pvals_adj"] < 0.05)
    ]
    d["delta_pct"] = d["pct_nz_group"] - d["pct_nz_reference"]
    d = d.sort_values(["group", "delta_pct", "logfoldchanges"], ascending=[True, False, False])
    out: dict[str, list[str]] = {}
    used: set[str] = set()
    for ct in CT_ORDER:
        sub = d[d["group"] == ct]
        genes = []
        for g in sub["names"]:
            if g in used:
                continue
            genes.append(g)
            used.add(g)
            if len(genes) >= n_per:
                break
        out[ct] = genes
    return out


def select_classical_significant(
    df: pd.DataFrame,
    n_per: int = 6,
    padj: float = 0.05,
    min_lfc: float = 0.25,
) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """Significant DE first, then keep classical markers (exclusive by max delta)."""
    rows = []
    for ct in CT_ORDER:
        pool = set(CLASSICAL.get(ct, []))
        sub = df[
            (df["group"] == ct)
            & (df["names"].isin(pool))
            & (df["pvals_adj"] < padj)
            & (df["logfoldchanges"] >= min_lfc)
        ].copy()
        if sub.empty:
            continue
        sub["delta_pct"] = sub["pct_nz_group"] - sub["pct_nz_reference"]
        for _, r in sub.iterrows():
            rows.append({
                "group": ct,
                "gene": r["names"],
                "logfoldchanges": r["logfoldchanges"],
                "pct_nz_group": r["pct_nz_group"],
                "pct_nz_reference": r["pct_nz_reference"],
                "delta_pct": r["delta_pct"],
                "pvals_adj": r["pvals_adj"],
                "scores": r["scores"],
            })
    tab = pd.DataFrame(rows)
    if tab.empty:
        return {ct: [] for ct in CT_ORDER}, tab

    # one gene → one cell type (strongest delta among classical∩sig)
    best = tab.sort_values(["gene", "delta_pct"], ascending=[True, False]).groupby("gene", as_index=False).first()
    best = best.sort_values(["group", "delta_pct", "logfoldchanges"], ascending=[True, False, False])

    out: dict[str, list[str]] = {ct: [] for ct in CT_ORDER}
    kept_rows = []
    for ct in CT_ORDER:
        sub = best[best["group"] == ct]
        for _, r in sub.iterrows():
            if len(out[ct]) >= n_per:
                break
            out[ct].append(r["gene"])
            kept_rows.append({**r.to_dict(), "rank": len(out[ct])})
    kept = pd.DataFrame(kept_rows)
    if not kept.empty:
        kept = kept[["rank", "group", "gene", "logfoldchanges", "pct_nz_group",
                     "pct_nz_reference", "delta_pct", "pvals_adj", "scores"]]
    return out, kept


def plot_dict_heatmap(
    adata,
    gene_dict: dict[str, list[str]],
    path: Path,
    title: str,
    cmap: str = "viridis",
):
    # keep only genes present; drop empty groups
    gd = {k: [g for g in vs if g in adata.var_names] for k, vs in gene_dict.items()}
    gd = {k: vs for k, vs in gd.items() if vs}
    order = [c for c in CT_ORDER if c in gd]
    adata = adata[adata.obs["celltype_coarse"].isin(order)].copy()
    adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].cat.remove_unused_categories()
    adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].cat.reorder_categories(order, ordered=True)

    # subsample cells per type for readable heatmap (max 400 / type)
    idx = []
    for ct in order:
        ix = adata.obs.index[adata.obs["celltype_coarse"] == ct].to_list()
        if len(ix) > 400:
            ix = list(pd.Series(ix).sample(400, random_state=0))
        idx.extend(ix)
    ad = adata[idx].copy()

    sc.pl.heatmap(
        ad,
        var_names={k: gd[k] for k in order},
        groupby="celltype_coarse",
        standard_scale="var",
        cmap=cmap,
        show_gene_labels=True,
        swap_axes=False,
        figsize=(max(10, sum(len(gd[k]) for k in order) * 0.28), 6.5),
        show=False,
    )
    fig = plt.gcf()
    fig.suptitle(title, y=1.02, fontsize=11)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", path)


def panel_with_uniqueness(
    df: pd.DataFrame,
    panel: dict[str, list[str]],
    padj: float = 0.05,
    min_lfc: float = 0.25,
) -> pd.DataFrame:
    """Annotate curated panel with DE stats + whether sig is unique to that type."""
    pool = sorted({g for vs in panel.values() for g in vs})
    sub = df[df["names"].isin(pool)].copy()
    sub["sig"] = (sub["pvals_adj"] < padj) & (sub["logfoldchanges"] >= min_lfc)
    sig_cts = (
        sub[sub["sig"]]
        .groupby("names")["group"]
        .apply(lambda s: sorted(set(s.astype(str))))
        .to_dict()
    )
    rows = []
    for ct in CT_ORDER:
        for i, g in enumerate(panel.get(ct, []), 1):
            hit = df[(df["group"] == ct) & (df["names"] == g)]
            if hit.empty:
                continue
            r = hit.iloc[0]
            cts = sig_cts.get(g, [])
            unique = len(cts) == 1 and cts[0] == ct
            rows.append({
                "rank": i,
                "group": ct,
                "gene": g,
                "unique_sig": unique,
                "sig_in": ",".join(cts) if cts else "",
                "n_sig_cts": len(cts),
                "logfoldchanges": r["logfoldchanges"],
                "pct_nz_group": r["pct_nz_group"],
                "pct_nz_reference": r["pct_nz_reference"],
                "delta_pct": r["pct_nz_group"] - r["pct_nz_reference"],
                "pvals_adj": r["pvals_adj"],
                "scores": r["scores"],
            })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only-c2e", action="store_true", help="Only write C2e panel heatmap")
    args = ap.parse_args()

    sc.settings.set_figure_params(dpi=120, facecolor="white")
    print("load", H5AD)
    adata = sc.read_h5ad(H5AD)
    if not isinstance(adata.obs["celltype_coarse"].dtype, pd.CategoricalDtype):
        adata.obs["celltype_coarse"] = adata.obs["celltype_coarse"].astype("category")

    # Prefer full DE table if present (more candidates after filter)
    src = ALL_TSV if ALL_TSV.exists() else TOP_TSV
    df = pd.read_csv(src, sep="\t")
    print("DE source", src.name, "rows", len(df))

    if not args.only_c2e:
        specific = select_specific(df, n_per=8)
        rows = []
        for ct, genes in specific.items():
            for i, g in enumerate(genes, 1):
                hit = df[(df["group"] == ct) & (df["names"] == g)].iloc[0]
                rows.append({
                    "rank": i, "group": ct, "gene": g,
                    "logfoldchanges": hit["logfoldchanges"],
                    "pct_nz_group": hit["pct_nz_group"],
                    "pct_nz_reference": hit["pct_nz_reference"],
                    "delta_pct": hit["pct_nz_group"] - hit["pct_nz_reference"],
                    "pvals_adj": hit["pvals_adj"],
                })
        tab = pd.DataFrame(rows)
        tab.to_csv(OUT / "C2b_specific_markers.tsv", sep="\t", index=False)
        print(tab.to_string(index=False))

        plot_dict_heatmap(
            adata, specific,
            OUT / "C2b_rank_genes_heatmap_diagonal.png",
            "Specific markers (filtered DE) · ordered diagonal",
        )

        # classical reference (all textbook; may include non-sig)
        classical = {k: [g for g in vs[:5] if g in adata.var_names] for k, vs in CLASSICAL.items()}
        plot_dict_heatmap(
            adata, classical,
            OUT / "C2c_classical_PBMC_markers_heatmap.png",
            "Classical PBMC markers · ordered diagonal (reference)",
        )

        # classical ∩ significant DE
        classical_sig, tab_cs = select_classical_significant(df, n_per=6)
        tab_cs.to_csv(OUT / "C2d_classical_significant_markers.tsv", sep="\t", index=False)
        print("\n=== C2d classical ∩ significant ===")
        print(tab_cs.to_string(index=False) if len(tab_cs) else "(empty)")
        for ct, genes in classical_sig.items():
            print(f"  {ct}: {genes}")
        plot_dict_heatmap(
            adata, classical_sig,
            OUT / "C2d_classical_significant_heatmap.png",
            "Classical ∩ significant DE (padj<0.05, lfc≥0.25) · ordered diagonal",
        )

    # C2e: curated unique-first classical panel + RdYlBu_r
    tab_e = panel_with_uniqueness(df, C2E_PANEL)
    tab_e.to_csv(OUT / "C2e_unique_classical_markers.tsv", sep="\t", index=False)
    print("\n=== C2e unique-first classical ===")
    print(tab_e.to_string(index=False) if len(tab_e) else "(empty)")
    for ct, genes in C2E_PANEL.items():
        print(f"  {ct}: {genes}")
    plot_dict_heatmap(
        adata, C2E_PANEL,
        OUT / "C2e_unique_classical_heatmap.png",
        "Unique-sig classical markers (priority) · RdYlBu_r · ordered diagonal",
        cmap="RdYlBu_r",
    )
    print("DONE")


if __name__ == "__main__":
    main()
