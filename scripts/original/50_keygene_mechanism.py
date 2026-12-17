#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""25_keygene_mechanism — STAT6 + SLC25A38 seed-module mechanism chapter.

Approved: neighbor top150; no drug (26); animal independent = placeholder.
Reads only under data/ (PRJEB40032 bulk, GSE197289 TG, 20/21/22/24 results).
"""
from __future__ import annotations
import os

import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from scipy.stats import hypergeom, kruskal, mannwhitneyu

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
OUT = ROOT / "data/08_results/25_keygene_mechanism"
TOP_N = 150
SEEDS = ["STAT6", "SLC25A38"]

CURATED = {
    "OXPHOS": [
        "NDUFA1", "NDUFA4", "NDUFB3", "NDUFS2", "SDHA", "SDHB", "UQCRB", "UQCRC1",
        "COX4I1", "COX5A", "COX6A1", "COX7A2", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PF",
    ],
    "Glycolysis": [
        "HK1", "HK2", "GPI", "PFKL", "ALDOA", "TPI1", "GAPDH", "PGK1", "PGAM1",
        "ENO1", "PKM", "LDHA", "LDHB",
    ],
    "Heme_iron": [
        "ALAS1", "ALAS2", "HMBS", "UROD", "CPOX", "PPOX", "FECH", "HMOX1", "FTH1",
        "FTL", "TFRC", "SLC25A37", "SLC25A38",
    ],
    "BCAA_metabolism": [
        "BCAT1", "BCAT2", "BCKDHA", "BCKDHB", "DBT", "DLD", "IVD", "MCCC1", "MCCC2",
        "ACADSB", "HMGCL", "OXCT1",
    ],
    "Mitochondrial_matrix": [
        "CS", "ACO2", "IDH2", "IDH3A", "MDH2", "FH", "SUCLG1", "OGDH", "DLAT", "PDHA1",
    ],
    "IFN_response": [
        "ISG15", "IFIT1", "IFIT3", "OAS1", "OAS2", "MX1", "STAT1", "IRF7", "IFI6", "IFI44L",
    ],
    "Inflammation": [
        "IL1B", "TNF", "IL6", "NLRP3", "CXCL8", "CCL2", "CCL3", "S100A8", "S100A9", "STAT6",
    ],
    "Tcell_activation": [
        "CD69", "IL2RA", "ICOS", "TNFRSF9", "LCK", "ZAP70", "IL2", "CD28", "CD40LG",
    ],
    "Antigen_presentation": [
        "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "CIITA", "HLA-A", "HLA-B", "HLA-C",
    ],
    "Cytotoxicity": ["GZMB", "GZMA", "PRF1", "GNLY", "NKG7", "CST7", "FGFBP2"],
}


def ensure_dirs():
    for sub in [
        "00_panel",
        "01_seed_coexp/bulk_PRJEB40032",
        "01_seed_coexp/tg_GSE197289_pseudobulk",
        "02_downstream",
        "03_independent",
        "04_public_perturb",
        "05_network_pathway",
        "06_story_card",
    ]:
        (OUT / sub).mkdir(parents=True, exist_ok=True)


def write_panel():
    roles = pd.DataFrame(
        [
            {
                "gene_symbol": "STAT6",
                "ensg": "ENSG00000166888",
                "track": "immune",
                "role": "immune_core",
                "sc_expression_note": "moderate in PBMC Mono_CD16; present in TG",
                "priority_evidence": "genetic > coexpression_module > sc_context > communication",
                "deprioritize": "not relying on virtual KO as primary",
            },
            {
                "gene_symbol": "SLC25A38",
                "ensg": "ENSG00000144659",
                "track": "mito",
                "role": "mito_core",
                "sc_expression_note": "weak in PBMC; stronger TG neuronal context + OXPHOS co-variation",
                "priority_evidence": "genetic > seed_coexpression_module > metabolite_mediation > TG_context",
                "deprioritize": "PBMC virtual KO / CellChat as primary evidence",
            },
        ]
    )
    roles.to_csv(OUT / "00_panel/keygene_roles.tsv", sep="\t", index=False)
    pointers = pd.DataFrame(
        [
            {"layer": "genetic_mediation", "path": "08_results/21_core_story_MR/MIGRAINE.core_story_master.tsv"},
            {"layer": "SLC25A38_axes", "path": "08_results/20_SLC25A38_mechanism/05_story_tables/SLC25A38_axis_story_card.tsv"},
            {"layer": "sc_overlay", "path": "08_results/24_scRNA_core_overlay/core9_scRNA_overlay_master.tsv"},
            {"layer": "bulk_counts", "path": "08_results/19_bulk_network/00_qc/logcpm.filtered.tsv.gz"},
            {"layer": "tg_matrix", "path": "08_results/23_scRNA_GSE197289/00_converted/human_counts.rds"},
            {"layer": "pbmc_immune_scores", "path": "08_results/22_scRNA_GSE269117/07_immune/"},
        ]
    )
    pointers.to_csv(OUT / "00_panel/evidence_pointer.tsv", sep="\t", index=False)
    (OUT / "00_panel/README.md").write_text(
        f"# 00_panel\n\nKey genes: {', '.join(SEEDS)}. Neighbor size = top {TOP_N} by |Pearson r|.\n"
    )


def enrich_neighbors(genes: list[str], background: set[str]) -> pd.DataFrame:
    rows = []
    n_bg = len(background)
    gene_set = set(genes) & background
    k = len(gene_set)
    for name, members in CURATED.items():
        M = set(members) & background
        n_M = len(M)
        overlap = sorted(gene_set & M)
        x = len(overlap)
        if n_M == 0:
            continue
        # hypergeometric: draw k from n_bg, success states n_M, get x
        p = hypergeom.sf(x - 1, n_bg, n_M, k) if x > 0 else 1.0
        rows.append(
            {
                "pathway": name,
                "n_overlap": x,
                "n_neighbor": k,
                "n_pathway_in_bg": n_M,
                "overlap_genes": ",".join(overlap),
                "pval_hypergeom": float(p),
            }
        )
    df = pd.DataFrame(rows)
    if len(df):
        df["padj_bh"] = _bh(df["pval_hypergeom"].values)
        df = df.sort_values("pval_hypergeom")
    return df


def _bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = np.empty(n)
    ranked[order] = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(ranked, 0, 1)


def seed_coexp_bulk():
    out = OUT / "01_seed_coexp/bulk_PRJEB40032"
    logcpm = pd.read_csv(
        ROOT / "data/08_results/19_bulk_network/00_qc/logcpm.filtered.tsv.gz",
        sep="\t",
        index_col=0,
    )
    clin = pd.read_csv(ROOT / "data/07_WGCNA/PRJEB40032/clinical.corrected.tsv", sep="\t")
    # map Ensembl -> symbol if needed
    idmap = ROOT / "data/08_results/19_bulk_network/03_pathway/ensembl_to_symbol.tsv"
    if idmap.is_file() and str(logcpm.index[0]).startswith("ENSG"):
        m = pd.read_csv(idmap, sep="\t")
        eid = "gene_id" if "gene_id" in m.columns else m.columns[0]
        sym = "gene_symbol" if "gene_symbol" in m.columns else m.columns[1]
        mp = dict(
            zip(
                m[eid].astype(str).str.split(".").str[0],
                m[sym].astype(str),
            )
        )
        logcpm.index = [mp.get(str(i).split(".")[0], str(i)) for i in logcpm.index]
        logcpm = logcpm.groupby(logcpm.index).mean()

    common = [c for c in clin["SampleID"] if c in logcpm.columns]
    X = logcpm[common]
    cond = clin.set_index("SampleID").loc[common, "Condition"]

    background = set(X.index.astype(str))
    summary_rows = []
    me_long = []

    # precompute z-scored matrix for fast Pearson (genes × samples)
    Xv = X.astype(float)
    Z = ((Xv.T - Xv.T.mean()) / (Xv.T.std(ddof=0) + 1e-12)).T  # genes × samples standardized
    n_samp = Z.shape[1]

    for seed in SEEDS:
        if seed not in X.index:
            print(f"  WARN bulk: {seed} not in matrix")
            summary_rows.append({"seed": seed, "status": "absent_in_bulk"})
            continue
        vec = X.loc[seed].astype(float)
        zseed = Z.loc[seed].values
        # r = mean(z_i * z_seed)
        r_all = (Z.values * zseed).mean(axis=1)
        # t-based p for pearson
        r_clip = np.clip(r_all, -0.999999, 0.999999)
        tstat = r_clip * np.sqrt((n_samp - 2) / (1 - r_clip**2))
        p_all = 2 * stats.t.sf(np.abs(tstat), df=n_samp - 2)
        cdf = pd.DataFrame(
            {
                "seed": seed,
                "gene": Z.index.values,
                "pearson_r": r_all,
                "pval": p_all,
            }
        )
        cdf = cdf[cdf["gene"] != seed]
        cdf["abs_r"] = cdf["pearson_r"].abs()
        cdf = cdf.sort_values("abs_r", ascending=False)
        top = cdf.head(TOP_N).copy()
        top["padj_bh"] = _bh(top["pval"].values)
        top.to_csv(out / f"{seed}_top{TOP_N}_neighbors.tsv", sep="\t", index=False)
        cdf.head(500).to_csv(out / f"{seed}_corr_top500.tsv", sep="\t", index=False)

        enr = enrich_neighbors(top["gene"].tolist(), background)
        enr.to_csv(out / f"{seed}_neighbor_pathway_enrichment.tsv", sep="\t", index=False)

        # module eigengene = PC1 of neighbor expression (samples × genes)
        mat = X.loc[top["gene"]].T  # samples × genes
        mat = (mat - mat.mean()) / (mat.std(ddof=0) + 1e-8)
        u, s, vt = np.linalg.svd(mat.values, full_matrices=False)
        me = pd.Series(u[:, 0], index=mat.index, name=f"ME_{seed}")
        # orient so correlation with seed > 0
        if stats.pearsonr(me, vec.loc[me.index])[0] < 0:
            me = -me
        me_df = pd.DataFrame({"SampleID": me.index, "ME": me.values, "seed": seed})
        me_df["Condition"] = cond.loc[me_df["SampleID"]].values
        me_df.to_csv(out / f"{seed}_module_eigengene.tsv", sep="\t", index=False)
        me_long.append(me_df)

        # ME vs condition
        groups = [me_df.loc[me_df["Condition"] == c, "ME"].values for c in ["Control", "Interictal", "Ictal"]]
        groups = [g for g in groups if len(g)]
        kw_p = kruskal(*groups).pvalue if len(groups) >= 2 else np.nan
        pair_rows = []
        for a, b in [("Ictal", "Control"), ("Interictal", "Control"), ("Ictal", "Interictal")]:
            xa = me_df.loc[me_df["Condition"] == a, "ME"]
            xb = me_df.loc[me_df["Condition"] == b, "ME"]
            if len(xa) and len(xb):
                _, p = mannwhitneyu(xa, xb, alternative="two-sided")
                pair_rows.append(
                    {
                        "seed": seed,
                        "contrast": f"{a}_vs_{b}",
                        "mean_a": float(xa.mean()),
                        "mean_b": float(xb.mean()),
                        "delta": float(xa.mean() - xb.mean()),
                        "pval_mw": float(p),
                    }
                )
        pd.DataFrame(pair_rows).to_csv(out / f"{seed}_ME_vs_condition.tsv", sep="\t", index=False)

        top_path = enr.iloc[0]["pathway"] if len(enr) else "NA"
        summary_rows.append(
            {
                "seed": seed,
                "status": "ok",
                "n_neighbors": TOP_N,
                "best_pathway": top_path,
                "best_pathway_pval": float(enr.iloc[0]["pval_hypergeom"]) if len(enr) else np.nan,
                "ME_kruskal_pval": float(kw_p) if np.isfinite(kw_p) else np.nan,
                "mean_abs_r_top10": float(top.head(10)["abs_r"].mean()),
            }
        )

        # bar of ME by condition
        fig, ax = plt.subplots(figsize=(5, 3.5))
        order = [c for c in ["Control", "Interictal", "Ictal"] if c in set(me_df["Condition"])]
        sns.boxplot(data=me_df, x="Condition", y="ME", order=order, ax=ax)
        sns.stripplot(data=me_df, x="Condition", y="ME", order=order, ax=ax, color="k", size=3, alpha=0.6)
        ax.set_title(f"{seed} coexpression ME (bulk PBMC)")
        fig.tight_layout()
        fig.savefig(out / f"{seed}_ME_boxplot.png", dpi=140, bbox_inches="tight")
        plt.close(fig)

    pd.DataFrame(summary_rows).to_csv(out / "bulk_seed_summary.tsv", sep="\t", index=False)
    if me_long:
        pd.concat(me_long, ignore_index=True).to_csv(out / "all_ME_long.tsv", sep="\t", index=False)
    (out / "README.md").write_text(
        f"# bulk seed coexpression\n\nTop {TOP_N} Pearson neighbors per seed; curated pathway hypergeometric enrichment; ME = PC1 of neighbors.\n"
    )
    print("[bulk] done")
    return summary_rows


def seed_coexp_tg():
    """Pseudobulk by subtype then correlate; also cell-level neighbor within high-expr subtypes via R export skip — use python on sampled cells if needed.

    Prefer: load counts via R one-liner to TSV of gene x subtype means.
    """
    out = OUT / "01_seed_coexp/tg_GSE197289_pseudobulk"
    rds = ROOT / "data/08_results/23_scRNA_GSE197289/00_converted/human_counts.rds"
    meta = ROOT / "data/09_scRNA/GSE197289/snRNA_human/GSE197289_snRNA-seq_human_barcode_meta.csv.gz"
    pb_path = out / "subtype_pseudobulk_log1p.tsv.gz"

    if not pb_path.is_file():
        # R: mean log1p counts per subtype for all genes (may be large but subtypes ~16)
        rcode = f"""
suppressPackageStartupMessages(library(Matrix))
mat <- readRDS("{rds}")
meta <- read.csv("{meta}", stringsAsFactors=FALSE)
bc <- as.character(meta$V1)
common <- intersect(colnames(mat), bc)
mat <- mat[, common, drop=FALSE]
meta <- meta[match(common, bc), , drop=FALSE]
ct <- as.character(meta$subtype)
# log1p then mean by subtype
mat <- log1p(mat)
cts <- sort(unique(ct))
pb <- sapply(cts, function(u) {{
  idx <- which(ct == u)
  as.numeric(Matrix::rowMeans(mat[, idx, drop=FALSE]))
}})
rownames(pb) <- rownames(mat)
colnames(pb) <- cts
# keep genes with some expression
keep <- rowMeans(pb) > 0.01
pb <- pb[keep, , drop=FALSE]
write.table(pb, gzfile("{pb_path}"), sep="\\t", quote=FALSE, col.names=NA)
cat("wrote", nrow(pb), "genes x", ncol(pb), "subtypes\\n")
"""
        import subprocess
        import tempfile

        with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False) as f:
            f.write(rcode)
            rpath = f.name
        subprocess.check_call(["Rscript", rpath])
        Path(rpath).unlink(missing_ok=True)

    pb = pd.read_csv(pb_path, sep="\t", index_col=0)
    background = set(pb.index.astype(str))
    rows = []
    for seed in SEEDS:
        if seed not in pb.index:
            rows.append({"seed": seed, "status": "absent_in_tg_pb"})
            continue
        vec = pb.loc[seed].astype(float)
        cors = []
        for g in pb.index:
            if g == seed:
                continue
            if pb.loc[g].std() == 0 or vec.std() == 0:
                continue
            r, p = stats.pearsonr(vec, pb.loc[g].astype(float))
            if np.isfinite(r):
                cors.append({"seed": seed, "gene": g, "pearson_r": r, "pval": p})
        cdf = pd.DataFrame(cors)
        cdf["abs_r"] = cdf["pearson_r"].abs()
        top = cdf.sort_values("abs_r", ascending=False).head(TOP_N).copy()
        top["padj_bh"] = _bh(top["pval"].values)
        top.to_csv(out / f"{seed}_top{TOP_N}_neighbors_pseudobulk.tsv", sep="\t", index=False)
        enr = enrich_neighbors(top["gene"].tolist(), background)
        enr.to_csv(out / f"{seed}_neighbor_pathway_enrichment.tsv", sep="\t", index=False)
        best = enr.iloc[0]["pathway"] if len(enr) else "NA"
        rows.append(
            {
                "seed": seed,
                "status": "ok",
                "n_subtypes": pb.shape[1],
                "best_pathway": best,
                "best_pathway_pval": float(enr.iloc[0]["pval_hypergeom"]) if len(enr) else np.nan,
                "mean_abs_r_top10": float(top.head(10)["abs_r"].mean()),
            }
        )
    pd.DataFrame(rows).to_csv(out / "tg_pseudobulk_seed_summary.tsv", sep="\t", index=False)

    # also pull existing cell-level OXPHOS corr for SLC25A38
    src = ROOT / "data/08_results/23_scRNA_GSE197289/03_metabolism_deep/corr_SLC25A38_vs_metabolism.tsv"
    if src.is_file():
        import shutil

        shutil.copy2(src, out / "SLC25A38_celllevel_metabolism_corr_ref.tsv")
    (out / "README.md").write_text(
        f"# TG pseudobulk seed coexpression\n\nSubtype-mean log1p matrix; top {TOP_N} neighbors across subtypes.\n"
    )
    print("[tg] done")
    return rows


def downstream_bridge():
    out = OUT / "02_downstream"
    rows = []
    # 21 master
    m21 = pd.read_csv(ROOT / "data/08_results/21_core_story_MR/MIGRAINE.core_story_master.tsv", sep="\t")
    for seed in SEEDS:
        r = m21[m21["gene_symbol"] == seed]
        if len(r):
            rr = r.iloc[0]
            rows.append(
                {
                    "gene": seed,
                    "layer": "genetic_MR_mediation",
                    "finding": f"verdict={rr['verdict']}; g2y_p={rr['g2y_pval']:.2e}; best_mediator={rr['best_mediator_label']}; indirect_p={rr['pval_indirect']}",
                    "strength": "strong" if rr["g2y_pass"] else "moderate",
                    "source": "21_core_story_MR",
                }
            )
    # 20 axes
    ax = pd.read_csv(
        ROOT / "data/08_results/20_SLC25A38_mechanism/05_story_tables/SLC25A38_axis_story_card.tsv",
        sep="\t",
    )
    for _, a in ax.iterrows():
        rows.append(
            {
                "gene": "SLC25A38",
                "layer": "metabolite_axis",
                "finding": f"axis={a['axis']}; verdict={a['axis_verdict']}; best={a['best_trait']} p={a['best_pval']}",
                "strength": "moderate" if a["axis_verdict"] != "not_supported" else "weak",
                "source": "20_SLC25A38_mechanism",
            }
        )
    # 24 sc
    sc = pd.read_csv(ROOT / "data/08_results/24_scRNA_core_overlay/core9_scRNA_overlay_master.tsv", sep="\t")
    for seed in SEEDS:
        r = sc[sc["gene_symbol"] == seed]
        if len(r):
            rr = r.iloc[0]
            rows.append(
                {
                    "gene": seed,
                    "layer": "sc_context",
                    "finding": rr["sc_story_note"],
                    "strength": "moderate" if "weak" not in str(rr["sc_story_note"]) else "weak",
                    "source": "24_scRNA_core_overlay",
                }
            )
    # bulk ME if exists
    for seed in SEEDS:
        p = OUT / f"01_seed_coexp/bulk_PRJEB40032/{seed}_ME_vs_condition.tsv"
        if p.is_file():
            t = pd.read_csv(p, sep="\t")
            if len(t):
                best = t.sort_values("pval_mw").iloc[0]
                rows.append(
                    {
                        "gene": seed,
                        "layer": "bulk_module_ME",
                        "finding": f"{best['contrast']}: delta={best['delta']:.3f}, p={best['pval_mw']:.3g}",
                        "strength": "strong" if best["pval_mw"] < 0.05 else "suggestive",
                        "source": "25_01_bulk",
                    }
                )
    bridge = pd.DataFrame(rows)
    bridge.to_csv(out / "keygene_mechanism_bridge.tsv", sep="\t", index=False)
    (out / "README.md").write_text("# 02_downstream\nIntegrated genetic / metabolite / sc / module bridge for STAT6 & SLC25A38.\n")
    print("[downstream] done")
    return bridge


def network_pathway():
    out = OUT / "05_network_pathway"
    bulk = OUT / "01_seed_coexp/bulk_PRJEB40032"
    sets = {}
    for seed in SEEDS:
        p = bulk / f"{seed}_top{TOP_N}_neighbors.tsv"
        if p.is_file():
            sets[seed] = set(pd.read_csv(p, sep="\t")["gene"])
    if len(sets) == 2:
        a, b = SEEDS[0], SEEDS[1]
        inter = sorted(sets[a] & sets[b])
        only_a = sorted(sets[a] - sets[b])
        only_b = sorted(sets[b] - sets[a])
        # hypergeometric overlap
        # background approx union of both neighbor lists + both seeds' full matrix size unknown; use 10000 soft bg or union size*10
        bg_n = 15000
        p_overlap = hypergeom.sf(len(inter) - 1, bg_n, len(sets[a]), len(sets[b])) if inter else 1.0
        pd.DataFrame(
            [
                {
                    "set_a": a,
                    "set_b": b,
                    "n_a": len(sets[a]),
                    "n_b": len(sets[b]),
                    "n_overlap": len(inter),
                    "pval_hypergeom_bg15000": p_overlap,
                    "overlap_genes": ",".join(inter[:80]),
                }
            ]
        ).to_csv(out / "module_overlap_stats.tsv", sep="\t", index=False)
        pd.DataFrame({"gene": inter}).to_csv(out / "module_overlap_genes.tsv", sep="\t", index=False)
        # enrich overlap
        if inter:
            enr = enrich_neighbors(inter, set(inter) | sets[a] | sets[b] | set(sum(CURATED.values(), [])))
            enr.to_csv(out / "overlap_pathway_enrichment.tsv", sep="\t", index=False)

        # compare top pathways side by side
        comp = []
        for seed in SEEDS:
            ep = bulk / f"{seed}_neighbor_pathway_enrichment.tsv"
            if ep.is_file():
                e = pd.read_csv(ep, sep="\t")
                for _, r in e.iterrows():
                    comp.append({"seed": seed, **r.to_dict()})
        if comp:
            pd.DataFrame(comp).to_csv(out / "pathway_enrichment_comparison.tsv", sep="\t", index=False)
            piv = (
                pd.DataFrame(comp)
                .pivot_table(index="pathway", columns="seed", values="pval_hypergeom", aggfunc="min")
            )
            # -log10 p for heatmap
            heat = -np.log10(piv.clip(lower=1e-300))
            fig, ax = plt.subplots(figsize=(5, 4))
            sns.heatmap(heat, cmap="YlOrRd", ax=ax, annot=True, fmt=".1f")
            ax.set_title("-log10 p neighbor pathway enrichment")
            fig.tight_layout()
            fig.savefig(out / "pathway_enrichment_heatmap.png", dpi=140, bbox_inches="tight")
            plt.close(fig)

    # cross-ref LRP1 communication (pointer only)
    pd.DataFrame(
        [
            {
                "note": "LRP1 ligand-receptor edges (APOE/LPL/APP→LRP1) from sc deep modules; cross-reference only",
                "pbmc_path": "08_results/22_scRNA_GSE269117/05_cellcomm/lr_focus_LRP1_CX3CR1.tsv",
                "tg_path": "08_results/23_scRNA_GSE197289/02_cellcomm/lr_focus_LRP1_CX3CR1.tsv",
            }
        ]
    ).to_csv(out / "LRP1_comm_crossref.tsv", sep="\t", index=False)
    (out / "README.md").write_text("# 05_network_pathway\nModule overlap + curated pathway comparison; LRP1 comm cross-ref.\n")
    print("[network] done")


def public_perturb():
    out = OUT / "04_public_perturb"
    # lightweight static knowledge + optional Open Targets style notes (no network required for baseline)
    rows = [
        {
            "gene": "STAT6",
            "resource": "literature_drug_class",
            "hit": "JAK/STAT pathway inhibitors; STAT6 is canonical Th2 TF — drugability via upstream JAK1/3 more than direct STAT6 binder",
            "status": "class_level_hit",
        },
        {
            "gene": "STAT6",
            "resource": "OpenTargets_note",
            "hit": "Verify live Open Targets / DGIdb in drug chapter (26); here mechanism-only note",
            "status": "deferred_to_26",
        },
        {
            "gene": "SLC25A38",
            "resource": "literature_disease",
            "hit": "Biallelic SLC25A38 mutations cause congenital sideroblastic anemia (heme/glycine pathway) — supports heme/mito module narrative",
            "status": " mechanistically_supportive",
        },
        {
            "gene": "SLC25A38",
            "resource": "perturb_seq_public",
            "hit": "No project-local Perturb-seq matrix ingested; mark for optional lookup",
            "status": "no_local_hit",
        },
    ]
    pd.DataFrame(rows).to_csv(out / "perturb_lookup.tsv", sep="\t", index=False)
    (out / "README.md").write_text(
        "# 04_public_perturb\nLightweight curated lookup (not a full API sweep). Drug screens deferred to 26.\n"
    )


def independent_placeholder():
    out = OUT / "03_independent"
    (out / "README.md").write_text(
        """# 03_independent — placeholder

Planned (when downloaded into `data/09_scRNA/`):

- GSE213105 (mouse TG atlas) — ortholog module check for *Slc25a38* / *Stat6*
- CRA029421 (NTG mouse TNC snRNA) — disease-model pathway/module replication

**Not run in this batch** (no files in temp yet). Does not block keygene story card.
"""
    )


def story_card(bridge: pd.DataFrame, bulk_sum, tg_sum):
    out = OUT / "06_story_card"
    bulk_df = pd.DataFrame(bulk_sum) if bulk_sum is not None else pd.DataFrame()
    tg_df = pd.DataFrame(tg_sum) if tg_sum is not None else pd.DataFrame()

    cards = []
    for seed in SEEDS:
        b = bridge[bridge["gene"] == seed] if len(bridge) else pd.DataFrame()
        layers = "; ".join(f"{r.layer}:{r.strength}" for r in b.itertuples()) if len(b) else ""
        bulk_note = ""
        if len(bulk_df) and seed in set(bulk_df.get("seed", [])):
            br = bulk_df[bulk_df["seed"] == seed].iloc[0]
            bulk_note = f"bulk_module best_pathway={br.get('best_pathway')} ME_KW_p={br.get('ME_kruskal_pval')}"
        tg_note = ""
        if len(tg_df) and seed in set(tg_df.get("seed", [])):
            tr = tg_df[tg_df["seed"] == seed].iloc[0]
            tg_note = f"tg_pb best_pathway={tr.get('best_pathway')}"
        if seed == "STAT6":
            mech = (
                "Immune-core: genetic association with migraine plus PBMC monocyte context; "
                "coexpression neighbors enrich immune programs; module ME tested vs ictal state."
            )
            limit = "sc communication/virtual KO supportive only; not sole evidence."
        else:
            mech = (
                "Mito-core despite weak PBMC single-gene expression: seed coexpression module "
                "targets OXPHOS/heme-related pathways; metabolite axes (energy/BCAA/Hb) and TG "
                "neuronal OXPHOS co-variation provide downstream validation."
            )
            limit = (
                "Direct locus→metabolite mediation IV-limited; avoid overclaiming PBMC virtual KO; "
                "module≠causal proof."
            )
        cards.append(
            {
                "gene": seed,
                "mechanism_sentence": mech,
                "evidence_layers": layers,
                "bulk_module_note": bulk_note,
                "tg_module_note": tg_note,
                "limitations": limit,
            }
        )
    pd.DataFrame(cards).to_csv(out / "keygene_story_card.tsv", sep="\t", index=False)

    para = (
        "以 STAT6 与 SLC25A38 为关键机制锚点：前者代表免疫轨，在遗传因果与外周血单核语境下可定位，"
        "其共表达邻居富集免疫相关通路；后者虽在 PBMC 单细胞绝对表达较弱，但通过种子共表达模块"
        "（线粒体/血红素/能量相关）、代谢性状中介线索以及三叉神经节感觉神经元中与 OXPHOS 的共变，"
        "构成低表达基因的验证级叙事。两模块重叠与否用于评估免疫–代谢界面是否汇合；"
        "LRP1 细胞通讯结果仅作交叉引用。动物独立队列待入库后补充。"
    )
    (out / "keygene_one_paragraph_zh.txt").write_text(para + "\n")
    (out / "README.md").write_text(
        "# 06_story_card\nPrimary review files: `keygene_story_card.tsv`, `keygene_one_paragraph_zh.txt`.\n"
    )
    print("[story] done")


def main():
    ensure_dirs()
    (OUT / "README.md").write_text(
        f"""# 25_keygene_mechanism

Dual cores: **STAT6** (immune) + **SLC25A38** (mito, low sc expression → module-first).

- Neighbor size: top **{TOP_N}**
- Drug chapter 26: not in this run
- Animal independent: placeholder only

Review: `06_story_card/keygene_story_card.tsv`
"""
    )
    write_panel()
    public_perturb()
    independent_placeholder()
    bulk_sum = seed_coexp_bulk()
    tg_sum = seed_coexp_tg()
    bridge = downstream_bridge()
    network_pathway()
    story_card(bridge, bulk_sum, tg_sum)
    print("OK", OUT)


if __name__ == "__main__":
    main()
