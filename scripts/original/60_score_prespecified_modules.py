#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Pre-specified immune and metabolic gene-set scores.

Reads existing expression matrices. Writes under 25_keygene_mechanism/07_prespecified_modules.
Does not replace the NP primary pseudobulk claim from script 52.
A set is called replicated only if both contrasts survive BH FDR < 0.05
with the same sign of median difference.
"""
from __future__ import annotations
import os

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
MOD = ROOT / "data/08_results/25_keygene_mechanism/07_prespecified_modules"
GS = MOD / "inputs/genesets"
OUT = MOD
OUT.mkdir(parents=True, exist_ok=True)

IMMUNE = [
    ("H_inflammatory", "hallmark", "Inflammatory Response"),
    ("H_ifna", "hallmark", "Interferon Alpha Response"),
    ("H_ifng", "hallmark", "Interferon Gamma Response"),
    ("H_il6_jak_stat3", "hallmark", "IL-6/JAK/STAT3 Signaling"),
    ("H_tnf", "hallmark", "TNF-alpha Signaling via NF-kB"),
    ("H_complement", "hallmark", "Complement"),
    ("H_allograft", "hallmark", "Allograft Rejection"),
    ("H_il2_stat5", "hallmark", "IL-2/STAT5 Signaling"),
    ("R_innate", "reactome", "Innate Immune System R-HSA-168249"),
    ("R_adaptive", "reactome", "Adaptive Immune System R-HSA-1280218"),
    ("R_cytokine", "reactome", "Cytokine Signaling In Immune System R-HSA-1280215"),
    ("R_il4_il13", "reactome", "Interleukin-4 And Interleukin-13 Signaling R-HSA-6785807"),
    ("R_mhc2", "reactome", "MHC Class II Antigen Presentation R-HSA-2132295"),
    ("R_fcgr", "reactome", "Fcgamma Receptor (FCGR) Dependent Phagocytosis R-HSA-2029480"),
]

METAB = [
    ("H_oxphos", "hallmark", "Oxidative Phosphorylation"),
    ("H_glycolysis", "hallmark", "Glycolysis"),
    ("H_fatty_acid", "hallmark", "Fatty Acid Metabolism"),
    ("H_heme", "hallmark", "heme Metabolism"),
    ("H_ros", "hallmark", "Reactive Oxygen Species Pathway"),
    ("H_cholesterol", "hallmark", "Cholesterol Homeostasis"),
    ("H_mtorc1", "hallmark", "mTORC1 Signaling"),
    ("H_hypoxia", "hallmark", "Hypoxia"),
    ("H_bile", "hallmark", "Bile Acid Metabolism"),
    ("H_xenobiotic", "hallmark", "Xenobiotic Metabolism"),
    ("H_adipogenesis", "hallmark", "Adipogenesis"),
    ("R_heme_syn", "reactome", "Heme Biosynthesis R-HSA-189451"),
    ("R_heme_deg", "reactome", "Heme Degradation R-HSA-189483"),
    ("R_tca", "reactome", "Citric Acid Cycle (TCA Cycle) R-HSA-71403"),
    ("R_etc", "reactome", "Respiratory Electron Transport R-HSA-611105"),
    ("R_pyr_tca", "reactome", "Pyruvate Metabolism And Citric Acid (TCA) Cycle R-HSA-71406"),
    ("R_fa_ox", "reactome", "Mitochondrial Fatty Acid Beta-Oxidation R-HSA-77289"),
    ("R_hri_heme", "reactome", "Response Of EIF2AK1 (HRI) To Heme Deficiency R-HSA-9648895"),
    ("R_glyco", "reactome", "Glycolysis R-HSA-70171"),
]

MIN_GENES = 8


def load_library(path: Path) -> dict[str, set[str]]:
    lib = {}
    for line in path.read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        lib[parts[0]] = {g.strip() for g in parts[1:] if g.strip()}
    return lib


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


def score_sets(z: pd.DataFrame, sets: list[tuple[str, str, str]], genes_of: dict[str, set[str]]) -> pd.DataFrame:
    rows = []
    for sid, _src, name in sets:
        genes = genes_of.get(name)
        if not genes:
            rows.append({"set_id": sid, "set_name": name, "n_genes": 0, "scores": None})
            continue
        use = [g for g in genes if g in z.index]
        rows.append({"set_id": sid, "set_name": name, "n_genes": len(use), "genes": use,
                     "scores": z.loc[use].mean(axis=0) if len(use) >= MIN_GENES else None})
    return rows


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


def mouse_symbol(g: str) -> str:
    if not g:
        return g
    return g[0].upper() + g[1:].lower()


def run_family(rows, label_series, contrasts, family: str, dataset: str) -> pd.DataFrame:
    recs = []
    for r in rows:
        base = {"family": family, "dataset": dataset, "set_id": r["set_id"], "set_name": r["set_name"], "n_genes": r["n_genes"]}
        if r["scores"] is None:
            for cname, a, b in contrasts:
                recs.append({**base, "contrast": cname, "delta": np.nan, "pval": np.nan, "note": "too_few_genes"})
            continue
        for cname, a, b in contrasts:
            recs.append({**base, "contrast": cname, **contrast(r["scores"], label_series, a, b), "note": ""})
    df = pd.DataFrame(recs)
    for cname, _, _ in contrasts:
        m = df["contrast"] == cname
        p = df.loc[m, "pval"].to_numpy()
        adj = np.full(p.shape, np.nan)
        ok = np.isfinite(p)
        if ok.any():
            adj[ok] = bh(p[ok])
        df.loc[m, "padj"] = adj
    return df


def main() -> None:
    hall = load_library(GS / "hallmark.txt")
    rea = load_library(GS / "reactome.txt")
    libs = {"hallmark": hall, "reactome": rea}

    def genes_for(spec):
        return {name: libs[src][name] for _sid, src, name in spec if name in libs[src]}

    # ----- blood bulk -----
    clin = pd.read_csv(ROOT / "data/07_WGCNA/PRJEB40032/clinical.corrected.tsv", sep="\t")
    counts = pd.read_csv(ROOT / "data/07_WGCNA/PRJEB40032/counts.raw.tsv.gz", sep="\t", usecols=["gene_id"] + clin["SampleID"].tolist())
    mp = pd.read_csv(ROOT / "data/08_results/19_bulk_network/03_pathway/ensembl_to_symbol.tsv", sep="\t")
    mp = mp.drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    counts["symbol"] = counts["gene_id"].map(mp)
    counts = counts.dropna(subset=["symbol"])
    counts = counts.groupby("symbol").sum(numeric_only=True)
    lib = counts.sum(axis=0)
    logcpm = np.log2(counts.div(lib, axis=1) * 1e6 + 1)
    keep = (counts.sum(axis=1) > 10)
    z = zscore_rows(logcpm.loc[keep])
    labels = clin.set_index("SampleID")["Condition"]
    labels = labels.loc[z.columns]

    imm_rows = score_sets(z, IMMUNE, genes_for(IMMUNE))
    blood = run_family(
        imm_rows, labels,
        [("Ictal_vs_Control", "Ictal", "Control"), ("Interictal_vs_Control", "Interictal", "Control")],
        "immune", "PRJEB40032_blood",
    )

    # ----- PBMC Mono_CD16, sample means -----
    import scanpy as sc
    ad = sc.read_h5ad(ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad")
    mask = (ad.obs["celltype_coarse"].astype(str) == "Mono_CD16") & (ad.obs["Contrast"].isin(["MI_VM", "HC"]))
    sub = ad[mask].copy()
    # sample x gene mean of stored expression
    genes = sub.var_names.astype(str)
    samples = sub.obs["SampleID"].astype(str)
    contrast = sub.obs["Contrast"].astype(str)
    X = sub.X
    if hasattr(X, "toarray"):
        # aggregate without densifying all cells: per sample mean
        rec = {}
        lab = {}
        for s in samples.unique():
            ix = np.where(samples.to_numpy() == s)[0]
            block = X[ix]
            if hasattr(block, "mean"):
                vec = np.asarray(block.mean(axis=0)).ravel()
            else:
                vec = np.mean(block, axis=0)
            rec[s] = vec
            lab[s] = contrast.to_numpy()[ix[0]]
        mat = pd.DataFrame(rec, index=genes)
    else:
        mat = pd.DataFrame(np.asarray(X).T, index=genes, columns=samples.to_numpy())
        # if duplicate columns, mean them
        mat = mat.T.groupby(level=0).mean().T
        lab = contrast.groupby(samples).first().to_dict()
    z_pb = zscore_rows(mat)
    lab_s = pd.Series(lab)
    lab_s = lab_s.loc[z_pb.columns]
    pbmc_rows = score_sets(z_pb, IMMUNE, genes_for(IMMUNE))
    pbmc = run_family(pbmc_rows, lab_s, [("MI_VM_vs_HC", "MI_VM", "HC")], "immune", "GSE269117_Mono_CD16")

    # ----- mouse NP -----
    np_path = MOD / "inputs/np_logcpm.tsv"
    if not np_path.exists():
        raise SystemExit(f"missing {np_path}; run scripts/59_export_np_module_matrix.R first")
    np_mat = pd.read_csv(np_path, sep="\t").set_index("gene")
    meta = pd.read_csv(MOD / "inputs/np_samples.tsv", sep="\t").set_index("sample_name")
    # human symbols -> mouse title case
    metab_h = genes_for(METAB)
    metab_m = {k: {mouse_symbol(g) for g in v} for k, v in metab_h.items()}
    z_np = zscore_rows(np_mat)
    meta = meta.loc[z_np.columns]
    # reuse score_sets by injecting mouse genes into a fake name map
    met_rows = score_sets(z_np, METAB, metab_m)
    mouse = run_family(
        met_rows, meta["model"],
        [("IS_vs_Naive", "IS", "Naive"), ("CSD_vs_Naive", "CSD", "Naive")],
        "metabolism", "GSE197289_mouse_NP",
    )

    all_df = pd.concat([blood, pbmc, mouse], ignore_index=True)
    all_df.to_csv(OUT / "all_contrasts.tsv", sep="\t", index=False)

    # replication calls
    b = blood[blood.contrast == "Ictal_vs_Control"].set_index("set_id")
    p = pbmc[pbmc.contrast == "MI_VM_vs_HC"].set_index("set_id")
    imm_calls = []
    for sid in b.index.intersection(p.index):
        db, dp = b.loc[sid, "delta"], p.loc[sid, "delta"]
        same = np.isfinite(db) and np.isfinite(dp) and (db * dp > 0)
        ok = same and b.loc[sid, "padj"] < 0.05 and p.loc[sid, "padj"] < 0.05
        imm_calls.append({
            "set_id": sid,
            "set_name": b.loc[sid, "set_name"],
            "n_genes_blood": int(b.loc[sid, "n_genes"]),
            "blood_delta_Ictal_minus_Control": db,
            "blood_padj": b.loc[sid, "padj"],
            "mono_delta_MIVM_minus_HC": dp,
            "mono_padj": p.loc[sid, "padj"],
            "same_direction": bool(same),
            "replicated_fdr05": bool(ok),
        })
    imm = pd.DataFrame(imm_calls).sort_values(["replicated_fdr05", "blood_padj"], ascending=[False, True])
    imm.to_csv(OUT / "immune_replication.tsv", sep="\t", index=False)

    is_ = mouse[mouse.contrast == "IS_vs_Naive"].set_index("set_id")
    csd = mouse[mouse.contrast == "CSD_vs_Naive"].set_index("set_id")
    met_calls = []
    for sid in is_.index.intersection(csd.index):
        d1, d2 = is_.loc[sid, "delta"], csd.loc[sid, "delta"]
        same = np.isfinite(d1) and np.isfinite(d2) and (d1 * d2 > 0)
        ok = same and is_.loc[sid, "padj"] < 0.05 and csd.loc[sid, "padj"] < 0.05
        met_calls.append({
            "set_id": sid,
            "set_name": is_.loc[sid, "set_name"],
            "n_genes": int(is_.loc[sid, "n_genes"]),
            "IS_delta": d1,
            "IS_padj": is_.loc[sid, "padj"],
            "CSD_delta": d2,
            "CSD_padj": csd.loc[sid, "padj"],
            "same_direction": bool(same),
            "replicated_fdr05": bool(ok),
        })
    met = pd.DataFrame(met_calls).sort_values(["replicated_fdr05", "IS_padj"], ascending=[False, True])
    met.to_csv(OUT / "metabolism_replication.tsv", sep="\t", index=False)

    print("IMMUNE replicated", int(imm["replicated_fdr05"].sum()), "of", len(imm))
    print(imm.loc[imm.replicated_fdr05, ["set_id", "set_name", "blood_delta_Ictal_minus_Control", "blood_padj", "mono_delta_MIVM_minus_HC", "mono_padj"]].to_string(index=False))
    print("METAB replicated", int(met["replicated_fdr05"].sum()), "of", len(met))
    print(met.loc[met.replicated_fdr05, ["set_id", "set_name", "IS_delta", "IS_padj", "CSD_delta", "CSD_padj"]].to_string(index=False))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
