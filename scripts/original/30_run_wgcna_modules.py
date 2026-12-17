#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 bulk: WGCNA-like co-expression modules (Python approximation).

Uses soft-thresholded correlation adjacency + hierarchical clustering.
Not identical to R WGCNA::blockwiseModules, but produces module assignment,
module–trait correlations, and hub genes for narrative overlay.

Requires: 19_bulk_network/00_qc/logcpm.filtered.tsv.gz + clinical.corrected.tsv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CLIN = ROOT / "data/07_WGCNA/PRJEB40032/clinical.corrected.tsv"
DEFAULT_LCPM = ROOT / "data/08_results/19_bulk_network/00_qc/logcpm.filtered.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/19_bulk_network/02_WGCNA"


def pick_power(dat: np.ndarray, powers: list[int] | None = None) -> tuple[int, pd.DataFrame]:
    """Scale-free R^2 vs soft power on a gene subsample."""
    if powers is None:
        powers = list(range(1, 13))
    # subsample genes for speed
    rng = np.random.default_rng(42)
    n = dat.shape[0]
    idx = rng.choice(n, size=min(1500, n), replace=False)
    sub = dat[idx]
    # correlation of genes across samples -> gene×gene
    # dat is genes × samples
    c = np.corrcoef(sub)
    np.fill_diagonal(c, 0.0)
    abs_c = np.abs(c)
    rows = []
    best_p, best_r2 = powers[0], -1.0
    for p in powers:
        adj = abs_c**p
        k = adj.sum(axis=1)
        k = k[k > 0]
        if k.size < 20:
            rows.append({"power": p, "R2": np.nan, "slope": np.nan, "mean_k": float(np.mean(adj.sum(axis=1)))})
            continue
        # log-log degree distribution fit
        hist, bins = np.histogram(k, bins=20)
        xc = 0.5 * (bins[:-1] + bins[1:])
        mask = (hist > 0) & (xc > 0)
        if mask.sum() < 5:
            rows.append({"power": p, "R2": np.nan, "slope": np.nan, "mean_k": float(k.mean())})
            continue
        x = np.log10(xc[mask])
        y = np.log10(hist[mask].astype(float))
        coef = np.polyfit(x, y, 1)
        yhat = np.polyval(coef, x)
        ss_res = np.sum((y - yhat) ** 2)
        ss_tot = np.sum((y - y.mean()) ** 2) + 1e-12
        r2 = 1 - ss_res / ss_tot
        rows.append({"power": p, "R2": float(r2), "slope": float(coef[0]), "mean_k": float(k.mean())})
        if r2 > best_r2:
            best_r2, best_p = r2, p
    # prefer smallest power with R2>=0.8 else best
    tab = pd.DataFrame(rows)
    ok = tab.dropna().query("R2 >= 0.8")
    if len(ok):
        best_p = int(ok["power"].iloc[0])
    return best_p, tab


def module_eigengene(expr: pd.DataFrame, members: list[str]) -> np.ndarray:
    """First PC of module genes (samples)."""
    X = expr.loc[members].T.to_numpy()  # samples × genes
    X = X - X.mean(axis=0, keepdims=True)
    if X.shape[1] == 0:
        return np.zeros(X.shape[0])
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    me = u[:, 0] * s[0]
    # orient so mean correlation with genes positive
    cors = np.corrcoef(me, expr.loc[members].to_numpy())[0, 1:]
    if np.nanmean(cors) < 0:
        me = -me
    return me


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lcpm", type=Path, default=DEFAULT_LCPM)
    ap.add_argument("--clinical", type=Path, default=DEFAULT_CLIN)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--n_top_var", type=int, default=5000)
    ap.add_argument("--deep_split", type=float, default=None, help="unused; kept for CLI compat")
    ap.add_argument("--min_module_size", type=int, default=30)
    ap.add_argument("--cut_height", type=float, default=0.95, help="distance cut on 1-TOM dendrogram")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    clin = pd.read_csv(args.clinical, sep="\t")
    lcpm = pd.read_csv(args.lcpm, sep="\t", compression="gzip", index_col=0)
    samples = clin["SampleID"].tolist()
    lcpm = lcpm[samples]

    # top variable genes
    v = lcpm.var(axis=1)
    keep = v.nlargest(min(args.n_top_var, lcpm.shape[0])).index
    dat = lcpm.loc[keep]
    print(f"WGCNA-like on {dat.shape[0]} genes × {dat.shape[1]} samples")

    power, sft = pick_power(dat.to_numpy())
    sft.to_csv(args.outdir / "soft_threshold.tsv", sep="\t", index=False)
    print(f"Selected soft power = {power}")

    # adjacency / TOM
    cor = np.corrcoef(dat.to_numpy())
    np.fill_diagonal(cor, 0.0)
    adj = np.abs(cor) ** power
    # topological overlap
    a2 = adj @ adj
    k = adj.sum(axis=1)
    denom = np.minimum.outer(k, k) + 1e-12
    tom = (a2 + adj) / (denom + 1.0 - adj)
    np.fill_diagonal(tom, 1.0)
    tom = np.clip(tom, 0, 1)
    dist = 1.0 - tom
    np.fill_diagonal(dist, 0.0)
    # numerical fix
    dist = np.maximum(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    labels = fcluster(Z, t=args.cut_height, criterion="distance")

    # merge tiny modules into grey (0)
    assign = pd.Series(labels, index=dat.index, name="module_raw")
    sizes = assign.value_counts()
    small = set(sizes[sizes < args.min_module_size].index.tolist())
    colors = []
    mapping = {}
    next_id = 1
    for m in sorted(assign.unique()):
        if m in small:
            mapping[m] = 0
        else:
            mapping[m] = next_id
            next_id += 1
    mod = assign.map(mapping)
    # palette-like names
    def mod_name(i: int) -> str:
        return "grey" if i == 0 else f"M{i:02d}"

    gene_mod = pd.DataFrame(
        {
            "gene_id": dat.index,
            "module": [mod_name(i) for i in mod],
            "module_id": mod.values,
        }
    )
    gene_mod.to_csv(args.outdir / "gene_module.tsv", sep="\t", index=False)
    sizes_out = gene_mod["module"].value_counts().rename_axis("module").reset_index(name="n_genes")
    sizes_out.to_csv(args.outdir / "module_sizes.tsv", sep="\t", index=False)
    print(sizes_out.head(20).to_string(index=False))

    # module eigengenes + trait correlation
    traits = pd.get_dummies(clin.set_index("SampleID")["Condition"])
    traits = traits.reindex(samples).astype(float)
    mes = {}
    for mname, sub in gene_mod.groupby("module"):
        if mname == "grey":
            continue
        members = sub["gene_id"].tolist()
        mes[mname] = module_eigengene(dat, members)
    me_df = pd.DataFrame(mes, index=samples)
    me_df.to_csv(args.outdir / "module_eigengenes.tsv", sep="\t")

    rows = []
    for m in me_df.columns:
        for t in traits.columns:
            x = me_df[m].to_numpy()
            y = traits[t].to_numpy()
            if np.std(x) < 1e-12 or np.std(y) < 1e-12:
                r, p = np.nan, np.nan
            else:
                r, p = float(np.corrcoef(x, y)[0, 1]), None
                # t-test based p for Pearson
                n = len(x)
                if abs(r) < 1:
                    tstat = r * np.sqrt((n - 2) / (1 - r**2))
                    from scipy import stats

                    p = float(2 * stats.t.sf(abs(tstat), df=n - 2))
                else:
                    p = 0.0
            rows.append({"module": m, "trait": t, "cor": r, "pval": p})
    mt = pd.DataFrame(rows)
    mt.to_csv(args.outdir / "module_trait_cor.tsv", sep="\t", index=False)

    # hub genes: high intramodular connectivity
    hubs = []
    gene_list = dat.index.tolist()
    gpos = {g: i for i, g in enumerate(gene_list)}
    for mname, sub in gene_mod.groupby("module"):
        if mname == "grey":
            continue
        idxs = [gpos[g] for g in sub["gene_id"]]
        sub_adj = adj[np.ix_(idxs, idxs)]
        k_in = sub_adj.sum(axis=1)
        order = np.argsort(-k_in)
        for rank, j in enumerate(order[:20], start=1):
            hubs.append(
                {
                    "module": mname,
                    "gene_id": gene_list[idxs[j]],
                    "k_within": float(k_in[j]),
                    "hub_rank": rank,
                }
            )
    pd.DataFrame(hubs).to_csv(args.outdir / "module_hubs_top20.tsv", sep="\t", index=False)

    meta = pd.DataFrame(
        [
            {
                "soft_power": power,
                "n_genes": int(dat.shape[0]),
                "n_modules_non_grey": int((sizes_out["module"] != "grey").sum()),
                "min_module_size": args.min_module_size,
                "cut_height": args.cut_height,
                "method": "python_softCor_TOM_hclust_average",
            }
        ]
    )
    meta.to_csv(args.outdir / "run_params.tsv", sep="\t", index=False)
    print("Wrote", args.outdir)


if __name__ == "__main__":
    main()
