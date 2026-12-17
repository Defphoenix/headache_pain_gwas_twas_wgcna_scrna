#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""GSE269117 deep modules: cell-cell communication, metabolism, immune, virtual KO.

Inputs:  22_scRNA_GSE269117/objects/GSE269117.annotated_scored.h5ad
         (fallback: GSE269117.annotated.h5ad)
Outputs: 22_scRNA_GSE269117/{05_cellcomm,06_metabolism_deep,07_immune,08_virtual_ko}/

Virtual KO = computational proxy: high vs low/zero expressors of each core gene
within the best cell type + correlated-neighbor enrichment (not wet-lab KO).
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
DEFAULT_OUT = ROOT / "data/08_results/22_scRNA_GSE269117"
KO_GENES = ["PHACTR1", "LRP1", "CFDP1", "BCAR1", "STAT6", "SLC25A38"]

# Curated human ligand–receptor pairs (CellChatDB-style subset; immune/vascular focus)
LR_PAIRS = [
    ("TGFB1", "TGFBR1"), ("TGFB1", "TGFBR2"), ("TNF", "TNFRSF1A"), ("TNF", "TNFRSF1B"),
    ("IFNG", "IFNGR1"), ("IFNG", "IFNGR2"), ("IL1B", "IL1R1"), ("IL6", "IL6R"),
    ("IL10", "IL10RA"), ("CXCL10", "CXCR3"), ("CXCL12", "CXCR4"), ("CCL2", "CCR2"),
    ("CCL5", "CCR5"), ("CX3CL1", "CX3CR1"), ("ICAM1", "ITGAL"), ("ICAM1", "ITGB2"),
    ("VCAM1", "ITGA4"), ("HLA-DRA", "CD4"), ("HLA-A", "CD8A"), ("CD40LG", "CD40"),
    ("CD86", "CD28"), ("CD274", "PDCD1"), ("LGALS9", "HAVCR2"), ("GAS6", "AXL"),
    ("VEGFA", "FLT1"), ("VEGFA", "KDR"), ("PDGFA", "PDGFRA"), ("PDGFB", "PDGFRB"),
    ("ANGPT1", "TEK"), ("JAG1", "NOTCH1"), ("DLL1", "NOTCH1"), ("WNT5A", "FZD5"),
    ("APOE", "LRP1"), ("APP", "LRP1"), ("LPL", "LRP1"), ("THBS1", "CD47"),
    ("S100A8", "TLR4"), ("S100A9", "TLR4"), ("HMGB1", "TLR4"), ("CALR", "LRP1"),
]

MET_SETS = {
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
    "Fatty_acid_ox": [
        "CPT1A", "CPT2", "ACADM", "ACADL", "HADHA", "HADHB", "ACOX1", "ECI1",
    ],
}

IMMUNE_SETS = {
    "IFN_response": [
        "ISG15", "IFIT1", "IFIT3", "OAS1", "OAS2", "MX1", "STAT1", "IRF7", "IFI6", "IFI44L",
    ],
    "Cytotoxicity": [
        "GZMB", "GZMA", "PRF1", "GNLY", "NKG7", "CST7", "FGFBP2",
    ],
    "Inflammation": [
        "IL1B", "TNF", "IL6", "NLRP3", "CXCL8", "CCL2", "CCL3", "S100A8", "S100A9",
    ],
    "Tcell_activation": [
        "CD69", "IL2RA", "ICOS", "TNFRSF9", "LCK", "ZAP70", "IL2",
    ],
    "Exhaustion": [
        "PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX",
    ],
    "Antigen_presentation": [
        "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "CIITA", "HLA-A", "HLA-B",
    ],
}


def _vec(adata, gene):
    if gene not in adata.var_names:
        return None
    x = adata[:, gene].X
    if sparse.issparse(x):
        return np.asarray(x.todense()).ravel()
    return np.asarray(x).ravel()


def _bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = np.empty(n)
    ranked[order] = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(ranked, 0, 1)


def mean_expr_by_ct(adata, genes, ct_key="celltype_coarse"):
    out = {}
    for g in genes:
        v = _vec(adata, g)
        if v is None:
            continue
        s = pd.Series(v, index=adata.obs_names)
        out[g] = s.groupby(adata.obs[ct_key].astype(str), observed=True).mean()
    return pd.DataFrame(out)


def run_cellcomm(adata, outdir: Path, max_cells: int = 12000):
    outdir.mkdir(parents=True, exist_ok=True)
    # subsample for speed, keep contrast balance
    rng = np.random.default_rng(0)
    if adata.n_obs > max_cells:
        idx = []
        for c, sub in adata.obs.groupby("Contrast", observed=True):
            take = min(len(sub), max_cells // max(1, adata.obs["Contrast"].nunique()))
            idx.extend(rng.choice(sub.index.to_numpy(), size=take, replace=False).tolist())
        ad = adata[idx].copy()
    else:
        ad = adata

    cts = sorted(ad.obs["celltype_coarse"].astype(str).unique())
    genes_needed = sorted({g for pair in LR_PAIRS for g in pair})
    means = mean_expr_by_ct(ad, genes_needed)

    rows = []
    for lig, rec in LR_PAIRS:
        if lig not in means.columns or rec not in means.columns:
            continue
        for src in cts:
            for tgt in cts:
                score = float(means.loc[src, lig] * means.loc[tgt, rec])
                rows.append(
                    {
                        "ligand": lig,
                        "receptor": rec,
                        "source": src,
                        "target": tgt,
                        "score": score,
                        "pair": f"{lig}|{rec}",
                    }
                )
    full = pd.DataFrame(rows)
    full.to_csv(outdir / "lr_scores_all_celltypes.tsv", sep="\t", index=False)

    # contrast-specific
    contrast_rows = []
    for contrast in ["MI_VM", "HC"]:
        sub = ad[ad.obs["Contrast"] == contrast]
        if sub.n_obs < 100:
            continue
        m = mean_expr_by_ct(sub, genes_needed)
        for lig, rec in LR_PAIRS:
            if lig not in m.columns or rec not in m.columns:
                continue
            for src in m.index:
                for tgt in m.index:
                    contrast_rows.append(
                        {
                            "Contrast": contrast,
                            "ligand": lig,
                            "receptor": rec,
                            "source": src,
                            "target": tgt,
                            "score": float(m.loc[src, lig] * m.loc[tgt, rec]),
                            "pair": f"{lig}|{rec}",
                        }
                    )
    cdf = pd.DataFrame(contrast_rows)
    cdf.to_csv(outdir / "lr_scores_by_contrast.tsv", sep="\t", index=False)

    # differential: MI_VM - HC for each edge
    if len(cdf):
        wide = cdf.pivot_table(
            index=["ligand", "receptor", "source", "target"],
            columns="Contrast",
            values="score",
            aggfunc="mean",
        ).reset_index()
        if "MI_VM" in wide.columns and "HC" in wide.columns:
            wide["delta_MI_VM_minus_HC"] = wide["MI_VM"] - wide["HC"]
            wide = wide.sort_values("delta_MI_VM_minus_HC", key=np.abs, ascending=False)
            wide.to_csv(outdir / "lr_delta_MI_VM_vs_HC.tsv", sep="\t", index=False)
            top = wide.head(40)
            # heatmap of top pairs aggregated source→target
            pivot = (
                top.assign(edge=top["source"] + "→" + top["target"] + ":" + top["ligand"] + "|" + top["receptor"])
                .set_index("edge")[["HC", "MI_VM"]]
            )
            fig, ax = plt.subplots(figsize=(6, max(4, len(pivot) * 0.22)))
            sns.heatmap(pivot, cmap="coolwarm", center=0, ax=ax)
            ax.set_title("Top |Δ| LR edges: HC vs MI_VM")
            fig.tight_layout()
            fig.savefig(outdir / "lr_top_delta_heatmap.png", dpi=140, bbox_inches="tight")
            plt.close(fig)

    # LRP1 / CX3CR1 focused edges
    focus = full[full["receptor"].isin(["LRP1", "CX3CR1"]) | full["ligand"].isin(["CX3CL1", "APOE", "APP"])]
    focus.sort_values("score", ascending=False).head(50).to_csv(
        outdir / "lr_focus_LRP1_CX3CR1.tsv", sep="\t", index=False
    )

    (outdir / "README.md").write_text(
        """# 05_cellcomm

Ligand–receptor scores = mean(ligand in source) × mean(receptor in target).
Curated LR list (immune/vascular). Contrast: MI_VM vs HC.
Not full CellChat R package; interpretable CellChat-style summary.
"""
    )
    print("[cellcomm] done", outdir)


def score_sets(adata, sets, prefix):
    scored = []
    for name, genes in sets.items():
        g = [x for x in genes if x in adata.var_names]
        if len(g) < 3:
            print(f"  skip {prefix}_{name}: {len(g)} genes")
            continue
        col = f"{prefix}_{name}"
        sc.tl.score_genes(adata, g, score_name=col, use_raw=False)
        scored.append(name)
    return scored


def summarize_scores(adata, scored, prefix, outdir, tag):
    rows = []
    for name in scored:
        col = f"{prefix}_{name}"
        for (ct, contrast), sub in adata.obs.groupby(
            ["celltype_coarse", "Contrast"], observed=True
        ):
            rows.append(
                {
                    "module": name,
                    "celltype_coarse": ct,
                    "Contrast": contrast,
                    "n": len(sub),
                    "mean": float(sub[col].mean()),
                    "median": float(sub[col].median()),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(outdir / f"{tag}_scores_by_celltype_contrast.tsv", sep="\t", index=False)

    tests = []
    mask = adata.obs["Contrast"].isin(["MI_VM", "HC"])
    for name in scored:
        col = f"{prefix}_{name}"
        tmp = adata.obs.loc[mask, ["celltype_coarse", "Contrast", col]]
        for ct, sub in tmp.groupby("celltype_coarse", observed=True):
            a = sub.loc[sub["Contrast"] == "MI_VM", col]
            b = sub.loc[sub["Contrast"] == "HC", col]
            if len(a) < 20 or len(b) < 20:
                continue
            _, p = mannwhitneyu(a, b, alternative="two-sided")
            tests.append(
                {
                    "module": name,
                    "celltype_coarse": ct,
                    "n_MI_VM": len(a),
                    "n_HC": len(b),
                    "mean_MI_VM": float(a.mean()),
                    "mean_HC": float(b.mean()),
                    "delta": float(a.mean() - b.mean()),
                    "pval_mw": float(p),
                }
            )
    tdf = pd.DataFrame(tests)
    if len(tdf):
        tdf["padj_bh"] = _bh(tdf["pval_mw"].values)
        tdf.to_csv(outdir / f"{tag}_MI_VM_vs_HC.tsv", sep="\t", index=False)
        # heatmap of deltas
        piv = tdf.pivot(index="module", columns="celltype_coarse", values="delta")
        fig, ax = plt.subplots(figsize=(8, 3.5))
        sns.heatmap(piv, cmap="coolwarm", center=0, ax=ax)
        ax.set_title(f"{tag}: MI_VM − HC mean score")
        fig.tight_layout()
        fig.savefig(outdir / f"{tag}_delta_heatmap.png", dpi=140, bbox_inches="tight")
        plt.close(fig)
    return tdf


def run_metabolism(adata, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    scored = score_sets(adata, MET_SETS, "met")
    summarize_scores(adata, scored, "met", outdir, "metabolism")
    # co-score with SLC25A38 / REEP3
    for gene in ["SLC25A38", "REEP3"]:
        v = _vec(adata, gene)
        if v is None:
            continue
        adata.obs[f"expr_{gene}"] = v
        corr_rows = []
        for name in scored:
            col = f"met_{name}"
            for ct, sub in adata.obs.groupby("celltype_coarse", observed=True):
                if len(sub) < 50:
                    continue
                r = np.corrcoef(sub[f"expr_{gene}"], sub[col])[0, 1]
                corr_rows.append({"gene": gene, "module": name, "celltype_coarse": ct, "pearson_r": r})
        pd.DataFrame(corr_rows).to_csv(
            outdir / f"corr_{gene}_vs_metabolism.tsv", sep="\t", index=False
        )
    (outdir / "README.md").write_text(
        "# 06_metabolism_deep\nExpanded metabolism modules + MI_VM vs HC + correlation with SLC25A38/REEP3.\n"
    )
    print("[metabolism] done")


def run_immune(adata, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    scored = score_sets(adata, IMMUNE_SETS, "imm")
    summarize_scores(adata, scored, "imm", outdir, "immune")
    # STAT6 / CX3CR1 correlation
    for gene in ["STAT6", "CX3CR1"]:
        v = _vec(adata, gene)
        if v is None:
            continue
        adata.obs[f"expr_{gene}"] = v
        rows = []
        for name in scored:
            col = f"imm_{name}"
            for ct, sub in adata.obs.groupby("celltype_coarse", observed=True):
                if len(sub) < 50:
                    continue
                r = np.corrcoef(sub[f"expr_{gene}"], sub[col])[0, 1]
                rows.append({"gene": gene, "module": name, "celltype_coarse": ct, "pearson_r": r})
        pd.DataFrame(rows).to_csv(outdir / f"corr_{gene}_vs_immune.tsv", sep="\t", index=False)
    # composition already exists; copy contrast note
    (outdir / "README.md").write_text(
        "# 07_immune\nImmune program scores (IFN, cytotoxicity, inflammation, exhaustion, etc.) MI_VM vs HC.\n"
    )
    print("[immune] done")


def virtual_ko_gene(adata, gene: str, outdir: Path, min_high: int = 40):
    """Proxy virtual KO: DE of other genes between high vs low expressors in best cell type."""
    v = _vec(adata, gene)
    if v is None:
        return {"gene": gene, "status": "absent"}
    obs = adata.obs.copy()
    obs["_g"] = v
    # pick cell type with highest % expressing
    pct = obs.groupby("celltype_coarse", observed=True)["_g"].apply(lambda s: (s > 0).mean())
    if pct.max() <= 0:
        return {"gene": gene, "status": "no_expression"}
    ct = pct.idxmax()
    sub_idx = obs.index[obs["celltype_coarse"].astype(str) == str(ct)]
    ad = adata[sub_idx].copy()
    g = _vec(ad, gene)
    thr = np.quantile(g[g > 0], 0.75) if (g > 0).sum() >= min_high else 0
    high = g >= max(thr, np.finfo(float).eps)
    low = g <= 0
    if high.sum() < 20 or low.sum() < 20:
        # fallback: top vs bottom quartile
        q75, q25 = np.quantile(g, [0.75, 0.25])
        high = g >= q75
        low = g <= q25
    if high.sum() < 15 or low.sum() < 15:
        return {"gene": gene, "status": "too_few_cells", "celltype": ct}

    # restrict to highly variable / informative genes for speed
    if "highly_variable" in adata.var.columns:
        genes = adata.var_names[adata.var["highly_variable"]].tolist()
    else:
        # top variance genes
        X = ad.X
        if sparse.issparse(X):
            # approximate on sample
            var = np.asarray(X.power(2).mean(0) - np.square(X.mean(0))).ravel()
        else:
            var = X.var(axis=0)
        genes = ad.var_names[np.argsort(var)[-2000:]].tolist()
    genes = [g0 for g0 in genes if g0 != gene]

    rows = []
    X = ad[:, genes].X
    if sparse.issparse(X):
        X = X.tocsc()
    for j, gname in enumerate(genes):
        col = X[:, j]
        if sparse.issparse(col):
            col = np.asarray(col.todense()).ravel()
        else:
            col = np.asarray(col).ravel()
        a = col[high]
        b = col[low]
        if a.std() == 0 and b.std() == 0:
            continue
        try:
            _, p = mannwhitneyu(a, b, alternative="two-sided")
        except ValueError:
            continue
        rows.append(
            {
                "target_KO": gene,
                "celltype": ct,
                "gene": gname,
                "mean_high": float(a.mean()),
                "mean_low": float(b.mean()),
                "delta_high_minus_low": float(a.mean() - b.mean()),
                "pval": float(p),
                "n_high": int(high.sum()),
                "n_low": int(low.sum()),
            }
        )
    deg = pd.DataFrame(rows)
    if len(deg) == 0:
        return {"gene": gene, "status": "no_deg", "celltype": ct}
    deg["padj_bh"] = _bh(deg["pval"].values)
    deg = deg.sort_values("pval")
    deg.to_csv(outdir / f"vKO_{gene}_high_vs_low_DEG.tsv", sep="\t", index=False)
    top = deg.head(50)
    top.to_csv(outdir / f"vKO_{gene}_top50.tsv", sep="\t", index=False)

    # neighbor correlation in same CT
    gvec = g
    corrs = []
    for j, gname in enumerate(genes[:1500]):
        col = X[:, j]
        if sparse.issparse(col):
            col = np.asarray(col.todense()).ravel()
        else:
            col = np.asarray(col).ravel()
        if col.std() == 0 or gvec.std() == 0:
            continue
        r = float(np.corrcoef(gvec, col)[0, 1])
        if np.isfinite(r):
            corrs.append({"target_KO": gene, "neighbor": gname, "pearson_r": r})
    cdf = pd.DataFrame(corrs).sort_values("pearson_r", key=np.abs, ascending=False)
    cdf.head(100).to_csv(outdir / f"vKO_{gene}_top_correlates.tsv", sep="\t", index=False)

    return {
        "gene": gene,
        "status": "ok",
        "celltype": ct,
        "n_high": int(high.sum()),
        "n_low": int(low.sum()),
        "n_deg_padj05": int((deg["padj_bh"] < 0.05).sum()),
        "pct_expr_in_ct": float((g > 0).mean() * 100),
    }


def run_virtual_ko(adata, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    summaries = []
    for gene in KO_GENES:
        print(f"  vKO {gene} ...")
        summaries.append(virtual_ko_gene(adata, gene, outdir))
    pd.DataFrame(summaries).to_csv(outdir / "virtual_ko_summary.tsv", sep="\t", index=False)
    (outdir / "README.md").write_text(
        """# 08_virtual_ko

**Computational proxy (not experimental KO).**
For each of 6 genes: within the cell type with highest % expression,
compare transcriptomes of high vs low/zero expressors (Mann–Whitney),
plus top expression correlates.

Genes: PHACTR1, LRP1, CFDP1, BCAR1, STAT6, SLC25A38.
"""
    )
    print("[virtual_ko] done")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument(
        "--h5ad",
        type=Path,
        default=None,
        help="annotated h5ad; default prefers annotated_scored",
    )
    args = ap.parse_args()
    h5 = args.h5ad
    if h5 is None:
        p1 = args.outdir / "objects/GSE269117.annotated_scored.h5ad"
        p2 = args.outdir / "objects/GSE269117.annotated.h5ad"
        h5 = p1 if p1.is_file() else p2
    print("load", h5)
    adata = sc.read_h5ad(h5)
    print(adata.n_obs, "cells", adata.n_vars, "genes")

    run_cellcomm(adata, args.outdir / "05_cellcomm")
    run_metabolism(adata, args.outdir / "06_metabolism_deep")
    run_immune(adata, args.outdir / "07_immune")
    run_virtual_ko(adata, args.outdir / "08_virtual_ko")

    # persist scores on object
    out_obj = args.outdir / "objects/GSE269117.deep_scored.h5ad"
    adata.write_h5ad(out_obj, compression="gzip")
    print("OK wrote", out_obj)


if __name__ == "__main__":
    main()
