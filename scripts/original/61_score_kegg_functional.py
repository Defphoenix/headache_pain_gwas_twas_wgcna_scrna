#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Score functional KEGG pathways. Official membership is not edited.

SLC25A38 is absent from the metabolic maps. The gene is tested on the
same samples, and its correlation with each pathway score is reported.
Writes under 25_keygene_mechanism/07_prespecified_modules.
Does not replace the NP primary pseudobulk claim from script 52.
"""
from __future__ import annotations
import os

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
MOD = ROOT / "data/08_results/25_keygene_mechanism/07_prespecified_modules"
KEGG = MOD / "inputs/genesets/kegg"
OUT = MOD
OUT.mkdir(parents=True, exist_ok=True)

PATHS = [
    ("hsa04630", "JAK-STAT signaling", "immune", "STAT6"),
    ("hsa04658", "Th1 and Th2 cell differentiation", "immune", "STAT6"),
    ("hsa04659", "Th17 cell differentiation", "immune", "STAT6"),
    ("hsa04217", "Necroptosis", "immune", "STAT6"),
    ("hsa00860", "Porphyrin metabolism", "metabolism", "SLC25A38"),
    ("hsa00190", "Oxidative phosphorylation", "metabolism", "SLC25A38"),
    ("hsa00020", "Citrate cycle TCA", "metabolism", "SLC25A38"),
]
MIN_GENES = 8


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / (i + 1)
        prev = min(prev, val)
        adj[i] = prev
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0, 1)
    return out


def zscore_rows(mat: pd.DataFrame) -> pd.DataFrame:
    x = mat.to_numpy(dtype=float)
    mu = np.nanmean(x, axis=1, keepdims=True)
    sd = np.nanstd(x, axis=1, keepdims=True)
    sd[sd == 0] = np.nan
    z = (x - mu) / sd
    return pd.DataFrame(z, index=mat.index, columns=mat.columns)


def mouse_symbol(g: str) -> str:
    return g[0].upper() + g[1:].lower() if g else g


def contrast(scores: pd.Series, labels: pd.Series, a: str, b: str) -> dict:
    xa = scores[labels == a].dropna()
    xb = scores[labels == b].dropna()
    if len(xa) < 3 or len(xb) < 3:
        return {"n_a": len(xa), "n_b": len(xb), "delta": np.nan, "pval": np.nan}
    stat = stats.mannwhitneyu(xa, xb, alternative="two-sided")
    return {
        "n_a": int(len(xa)),
        "n_b": int(len(xb)),
        "median_a": float(xa.median()),
        "median_b": float(xb.median()),
        "delta": float(xa.median() - xb.median()),
        "pval": float(stat.pvalue),
    }


def load_sets() -> dict[str, set[str]]:
    sym = {}
    for line in (KEGG / "hsa_genes.tsv").read_text().splitlines():
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        symbol = parts[3].split(";", 1)[0].split(",", 1)[0].strip()
        if symbol:
            sym[parts[0].replace("hsa:", "")] = symbol
    sets = {}
    for pid, _name, _fam, _core in PATHS:
        genes = set()
        for line in (KEGG / f"{pid}.tsv").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            entrez = parts[1].replace("hsa:", "")
            if entrez in sym:
                genes.add(sym[entrez])
        sets[pid] = genes
    return sets


def gene_row(z: pd.DataFrame, symbol: str) -> pd.Series | None:
    if symbol in z.index:
        return z.loc[symbol]
    hit = [i for i in z.index if str(i).upper() == symbol.upper()]
    if hit:
        return z.loc[hit[0]]
    return None


def main() -> None:
    sets = load_sets()
    for pid, name, _fam, core in PATHS:
        flag = "YES" if core in sets[pid] else "NO"
        print(f"{pid} {name}: n={len(sets[pid])} contains_{core}={flag}")

    clin = pd.read_csv(ROOT / "data/07_WGCNA/PRJEB40032/clinical.corrected.tsv", sep="\t")
    counts = pd.read_csv(
        ROOT / "data/07_WGCNA/PRJEB40032/counts.raw.tsv.gz",
        sep="\t",
        usecols=["gene_id"] + clin["SampleID"].tolist(),
    )
    mp = pd.read_csv(ROOT / "data/08_results/19_bulk_network/03_pathway/ensembl_to_symbol.tsv", sep="\t")
    mp = mp.drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    counts["symbol"] = counts["gene_id"].map(mp)
    counts = counts.dropna(subset=["symbol"]).groupby("symbol").sum(numeric_only=True)
    lib = counts.sum(axis=0)
    logcpm = np.log2(counts.div(lib, axis=1) * 1e6 + 1)
    z_blood = zscore_rows(logcpm.loc[counts.sum(axis=1) > 10])
    lab_blood = clin.set_index("SampleID")["Condition"].loc[z_blood.columns]

    import scanpy as sc
    ad = sc.read_h5ad(ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad")
    mask = (ad.obs["celltype_coarse"].astype(str) == "Mono_CD16") & (ad.obs["Contrast"].isin(["MI_VM", "HC"]))
    sub = ad[mask]
    genes = sub.var_names.astype(str)
    samples = sub.obs["SampleID"].astype(str).to_numpy()
    contrast_pb = sub.obs["Contrast"].astype(str).to_numpy()
    X = sub.X
    rec, lab = {}, {}
    for s in pd.unique(samples):
        ix = np.where(samples == s)[0]
        block = X[ix]
        vec = np.asarray(block.mean(axis=0)).ravel()
        rec[s] = vec
        lab[s] = contrast_pb[ix[0]]
    z_pb = zscore_rows(pd.DataFrame(rec, index=genes))
    lab_pb = pd.Series(lab).loc[z_pb.columns]

    np_mat = pd.read_csv(MOD / "inputs/np_logcpm.tsv", sep="\t").set_index("gene")
    meta = pd.read_csv(MOD / "inputs/np_samples.tsv", sep="\t").set_index("sample_name")
    z_np = zscore_rows(np_mat)
    lab_np = meta.loc[z_np.columns, "model"]

    datasets = {
        "immune": [
            ("PRJEB40032_blood", z_blood, lab_blood, [("Ictal_vs_Control", "Ictal", "Control")], "STAT6"),
            ("GSE269117_Mono_CD16", z_pb, lab_pb, [("MI_VM_vs_HC", "MI_VM", "HC")], "STAT6"),
        ],
        "metabolism": [
            ("GSE197289_mouse_NP", z_np, lab_np, [("IS_vs_Naive", "IS", "Naive"), ("CSD_vs_Naive", "CSD", "Naive")], "Slc25a38"),
        ],
    }

    rows = []
    link_rows = []
    for pid, name, family, core in PATHS:
        human_genes = sets[pid]
        for dataset, z, labels, contrasts, core_sym in datasets[family]:
            use_genes = human_genes if dataset != "GSE197289_mouse_NP" else {mouse_symbol(g) for g in human_genes}
            use = [g for g in use_genes if g in z.index]
            contains = core_sym in z.index and (
                core in human_genes if dataset != "GSE197289_mouse_NP" else mouse_symbol(core) in use_genes
            )
            # membership uses the human symbol list, mouse name is only the expression key
            official_member = core in human_genes
            if len(use) < MIN_GENES:
                continue
            scores = z.loc[use].mean(axis=0)
            core_vec = gene_row(z, core_sym)
            if core_vec is not None:
                aligned = pd.concat([scores.rename("path"), core_vec.rename("gene")], axis=1).dropna()
                rho, rp = stats.spearmanr(aligned["path"], aligned["gene"])
            else:
                rho, rp = np.nan, np.nan
            for cname, a, b in contrasts:
                est = contrast(scores, labels, a, b)
                grow = contrast(core_vec, labels, a, b) if core_vec is not None else {"delta": np.nan, "pval": np.nan}
                same = (
                    np.isfinite(est["delta"]) and np.isfinite(grow["delta"]) and est["delta"] * grow["delta"] > 0
                )
                rows.append({
                    "pathway_id": pid,
                    "pathway": name,
                    "family": family,
                    "dataset": dataset,
                    "contrast": cname,
                    "n_genes_present": len(use),
                    "core_gene": core,
                    "core_in_kegg": official_member,
                    "pathway_delta": est["delta"],
                    "pathway_pval": est["pval"],
                    "core_delta": grow["delta"],
                    "core_pval": grow["pval"],
                    "same_direction_gene_and_pathway": bool(same),
                    "spearman_gene_vs_pathway": rho,
                    "spearman_pval": rp,
                })
            link_rows.append({
                "pathway_id": pid,
                "pathway": name,
                "dataset": dataset,
                "core_gene": core_sym,
                "core_in_kegg": official_member,
                "spearman_r": rho,
                "spearman_pval": rp,
                "n_samples": int(scores.notna().sum()),
            })

    df = pd.DataFrame(rows)
    for (dataset, contrast_name), idx in df.groupby(["dataset", "contrast"]).groups.items():
        p = df.loc[idx, "pathway_pval"].to_numpy()
        adj = np.full(len(p), np.nan)
        ok = np.isfinite(p)
        if ok.any():
            adj[np.where(ok)[0]] = bh(p[ok])
        df.loc[idx, "pathway_padj"] = adj
    df.to_csv(OUT / "kegg_functional_contrasts.tsv", sep="\t", index=False)
    pd.DataFrame(link_rows).to_csv(OUT / "kegg_gene_pathway_correlation.tsv", sep="\t", index=False)

    sig = df[df["pathway_pval"] < 0.05]
    print("\nPATHWAY raw P < 0.05")
    if sig.empty:
        print("(none)")
    else:
        cols = ["pathway_id", "pathway", "dataset", "contrast", "pathway_delta", "pathway_pval", "pathway_padj", "core_in_kegg", "core_delta", "core_pval", "same_direction_gene_and_pathway"]
        print(sig[cols].to_string(index=False))
    print("\nALL")
    print(df[["pathway_id", "dataset", "contrast", "n_genes_present", "pathway_delta", "pathway_pval", "pathway_padj", "core_in_kegg", "core_pval", "same_direction_gene_and_pathway", "spearman_gene_vs_pathway"]].to_string(index=False))


if __name__ == "__main__":
    main()
