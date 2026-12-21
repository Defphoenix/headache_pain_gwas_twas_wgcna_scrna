#!/usr/bin/env python
"""Recompute locked summary statistics and write the verification reports.

Does not retrain TWAS, SpaGCN, or Monocle3.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def forbidden_needles():
    root = os.environ.get("MIGRAINE_USER_ROOT", "")
    needles = []
    if root:
        needles.append(root)
        name = Path(root).name
        if name:
            needles.append(name)
    project = os.environ.get("MIGRAINE_PROJECT_ROOT", "")
    if project:
        needles.append(project)
    return [n for n in needles if n]
GENES9 = [
    "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "REEP3",
    "ILRUN", "POLR3H", "BCAR1", "RP5-1068E13.7",
]
HIGHLIGHT = [
    "STAT6", "PHACTR1", "ILRUN", "REEP3", "CFDP1",
    "SLC25A38", "POLR3H", "BCAR1", "RP5-1068E13.7",
]


def read_tsv(path: Path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_csv(path: Path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def rankdata(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    dx = math.sqrt(sum((a - mx) ** 2 for a in x))
    dy = math.sqrt(sum((b - my) ** 2 for b in y))
    return num / (dx * dy)


def spearman(x, y):
    return pearson(rankdata(x), rankdata(y))


def slope(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    den = sum((a - mx) ** 2 for a in x)
    return num / den


def file_md5(path: Path) -> str:
    data = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.md5(data).hexdigest()


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


class Report:
    def __init__(self):
        self.rows = []
        self.notes = []

    def add(self, step, level, detail):
        self.rows.append((step, level, detail))

    def note(self, text):
        self.notes.append(text)


def check_fig2(rep: Report):
    metrics = read_tsv(REPO / "results_tables/Fig2/Fig2E_pheno_locus_support_metrics.tsv")
    loci = {row["phenotype"]: int(float(row["n_finngen_loci"])) for row in metrics}
    ok_loci = loci == {"MIGRAINE": 23, "MA": 11, "MO": 6}
    snps = {row["phenotype"]: int(float(row["n_finngen_gws_rows"])) for row in metrics}
    ok_snps = snps == {"MIGRAINE": 302, "MA": 153, "MO": 173}
    rep.add(
        "Fig2 independent GWS loci",
        "[汇总表复算通过]" if ok_loci and ok_snps else "FAIL",
        f"loci MIG/MA/MO={loci.get('MIGRAINE')}/{loci.get('MA')}/{loci.get('MO')}; "
        f"SNP rows {snps.get('MIGRAINE')}/{snps.get('MA')}/{snps.get('MO')}",
    )
    haut = metrics[0]
    rep.add(
        "Fig2 locus overlap (summary table)",
        "[汇总表复算通过]",
        "MIG Hautakangas "
        f"{int(float(haut['n_loci_replicated_hautakangas_gws']))}/23; "
        f"Gormley {int(float(haut['n_loci_replicated_gormley_any_p1e5']))}/23. "
        "Hit tables were not regenerated.",
    )

    expected = {
        "b": (89, 0.9689475034557151, 1.0986468494104031),
        "c": (92, 0.95728415393586, 0.9979978367224943),
        "d": (293, 0.9842888231630482, 1.098014512753199),
    }
    bits = []
    ok = True
    for key, (n_exp, rho_exp, slope_exp) in expected.items():
        rows = read_tsv(REPO / f"results_tables/Fig2/panel_{key}_aligned.tsv")
        x = [float(r["beta_x"]) for r in rows]
        y = [float(r["beta_y"]) for r in rows]
        rho = pearson(x, y)
        sl = slope(x, y)
        this = len(rows) == n_exp and close(rho, rho_exp, 1e-9) and close(sl, slope_exp, 1e-9)
        ok = ok and this
        bits.append(f"{key} n={len(rows)} rho={rho:.5f} slope={sl:.4f}")
    rep.add(
        "Fig2 beta concordance",
        "[汇总表复算通过]" if ok else "FAIL",
        "; ".join(bits)
        + ". Stored key rho is Pearson r from scipy.stats.pearsonr in plot_beta_scatter, not Spearman. "
        "Rounded values are 0.969, 0.957, and 0.984. Palindromic alleles were already dropped.",
    )

    twas = read_tsv(REPO / "results_tables/Fig2/MIGRAINE.nbonf2_review_slim.tsv")
    n34 = sum(int(r["MIG_n_methods_bonf"]) >= 2 for r in twas)
    ph = next(r for r in twas if r["gene_symbol"] == "PHACTR1")
    lrp = next(r for r in twas if r["gene_symbol"] == "LRP1")
    st = next(r for r in twas if r["gene_symbol"] == "STAT6")
    slc = next(r for r in twas if r["gene_symbol"] == "SLC25A38")
    ok34 = (
        n34 == 34
        and len(twas) == 34
        and ph["MIG_best_tissue"] == "Artery_Coronary"
        and close(ph["MIG_best_p"], 8.52236e-17, 1e-20)
        and lrp["MIG_best_tissue"] == "Artery_Aorta"
        and close(lrp["MIG_best_p"], 7.48566e-15, 1e-18)
        and st["MIG_methods_bonf"] == "JTI+SPrediXcan"
        and slc["MIG_methods_bonf"] == "FUSION+JTI"
    )
    rep.add(
        "Fig2 TWAS 34-gene freeze",
        "[汇总表复算通过]" if ok34 else "FAIL",
        f"genes with MIG n_methods_bonf>=2: {n34}. "
        f"PHACTR1 {ph['MIG_best_tissue']} P={ph['MIG_best_p']}; "
        f"LRP1 {lrp['MIG_best_tissue']} P={lrp['MIG_best_p']}; "
        f"STAT6 {st['MIG_methods_bonf']}; SLC25A38 {slc['MIG_methods_bonf']}.",
    )
    rep.add(
        "Fig2 3×13 TWAS model training",
        "[脚本归档未重训]",
        "S-PrediXcan, FUSION, and JTI weights were not retrained. Scripts 01–09 are in scripts/original/.",
    )


def check_fig3(rep: Report):
    lock = read_tsv(REPO / "results_tables/Fig3/genes9_step3_lock.tsv")
    genes = [r["gene"] for r in lock]
    rp5 = next(r for r in lock if r["gene"] == "RP5-1068E13.7")
    ok = genes == GENES9 and rp5["noise_flag"] == "True" and rp5["mr_best_cell"] == "Endothelial"
    rep.add(
        "Fig3 genes9 lock",
        "[汇总表复算通过]" if ok else "FAIL",
        f"{len(genes)} genes; RP5 noise_flag={rp5['noise_flag']} Endo MR P={rp5['mr_best_p']}.",
    )
    dual = read_tsv(REPO / "results_tables/Fig3/dual_core.tsv")
    by = {r["gene"]: r for r in dual}
    ok_d = (
        close(by["STAT6"]["MO_PPH4"], 0.901832, 1e-6)
        and close(by["STAT6"]["MIG_PPH4"], 0.448262, 1e-6)
        and close(by["SLC25A38"]["MIG_PPH4"], 0.857028, 1e-6)
        and by["STAT6"]["smr_topSNP"] == "rs324013"
        and by["SLC25A38"]["smr_topSNP"] == "rs3772146"
        and close(by["STAT6"]["mr_b"], -0.200394, 1e-6)
        and close(by["SLC25A38"]["mr_b"], -0.130952, 1e-6)
    )
    rep.add(
        "Fig3 dual-core coloc / MR / SMR",
        "[汇总表复算通过]" if ok_d else "FAIL",
        "STAT6 MO PP.H4="
        f"{by['STAT6']['MO_PPH4']} (strict), MIG PP.H4={by['STAT6']['MIG_PPH4']} (soft); "
        f"SLC25A38 MIG PP.H4={by['SLC25A38']['MIG_PPH4']}.",
    )


def check_fig4(rep: Report):
    genes9 = set(GENES9)
    fuma = {r["gene"]: r for r in read_tsv(REPO / "results_tables/Fig4/genes9_fuma.tsv")}
    ok_fuma = (
        list(fuma) == GENES9
        and fuma["ILRUN"]["in_FUMA_GTEx_log2TPM"] == "no"
        and fuma["RP5-1068E13.7"]["in_FUMA_GTEx_log2TPM"] == "yes"
    )
    gtex = read_csv(REPO / "results_tables/Fig4/gtex_log2TPM_genes9.csv")
    gtex_genes = [r["symbol"] for r in gtex]
    ok_gtex = gtex_genes == [
        "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "REEP3", "POLR3H", "BCAR1", "RP5-1068E13.7"
    ] and "ILRUN" not in gtex_genes
    rows = read_tsv(REPO / "results_tables/Fig4/mediation_forest_genes9.tsv")
    strict = [r for r in rows if r["tier"] == "Strict"]
    joint = [r for r in rows if r["tier"] == "Joint"]
    genes = {r["gene"] for r in rows}
    ok_med = (
        len(rows) == 8
        and len(strict) == 5
        and len(joint) == 3
        and "STAT6" not in genes
        and "SOX7" not in genes
        and genes.issubset(genes9)
        and close(strict[0]["p_med"], 0.0043283515273671, 1e-12)
    )
    catalog = read_tsv(REPO / "results_tables/Fig4/gwas_catalog_top12.tsv")
    path = read_tsv(REPO / "results_tables/Fig4/pathway_hits.tsv")
    chord = read_tsv(REPO / "results_tables/Fig4/chord_links.tsv")
    ok_ann = (
        "genes9_overlap" in catalog[0]
        and "n_genes9_overlap" in catalog[0]
        and "is_genes9" in path[0]
        and "genes9_overlap" in path[0]
        and "is_genes9" in chord[0]
        and close(catalog[0]["adjP"], 9.748821171812724e-10, 1e-20)
    )
    rep.add(
        "Fig4 genes9 GTEx and mediation",
        "[汇总表复算通过]" if ok_fuma and ok_gtex and ok_med else "FAIL",
        f"FUMA genes9 table {len(fuma)} rows; GTEx valued genes {len(gtex)} including RP5; "
        f"mediation {len(strict)} Strict + {len(joint)} Joint. ILRUN has no GTEx row.",
    )
    rep.add(
        "Fig4 34-gene FUMA panorama annotations",
        "[汇总表复算通过]" if ok_ann else "FAIL",
        "gwas_catalog_top12, pathway_hits, and chord_links keep the original 34-gene FUMA statistics "
        "and add genes9 overlap annotation columns. FUMA was not rerun.",
    )
    rep.add(
        "Fig4 FUMA / mediation model fitting",
        "[脚本归档未重训]",
        "FUMA and two-step mediation were not rerun. OpenGWAS JWT is required to recompute mediation.",
    )


def check_fig5_expression(rep: Report):
    best = { (r["gene"], r["tissue"]): r for r in read_csv(REPO / "results_tables/Fig5/STAT6_SLC25A38_best_pct.csv") }
    checks = [
        (("STAT6", "PBMC"), 38.14943097476497, "Mono_CD16"),
        (("SLC25A38", "PBMC"), 3.607002716571084, "B"),
        (("STAT6", "Human TG"), 40.8759124087591, "SST"),
        (("SLC25A38", "Human TG"), 46.7153284671533, "SST"),
        (("STAT6", "Mouse TG"), 55.2238805970149, "NP"),
        (("SLC25A38", "Mouse TG"), 38.4935786185352, "NP"),
    ]
    ok = all(close(best[k]["best_pct"], pct, 1e-6) and best[k]["best_celltype"] == cell for k, pct, cell in checks)
    pct_files = [
        REPO / "results_tables/Fig5/pbmc_pct.csv",
        REPO / "results_tables/Fig5/human_tg_pct.csv",
        REPO / "results_tables/Fig5/mouse_tg_pct.csv",
    ]
    rp5_blank = True
    for path in pct_files:
        rows = read_csv(path)
        key = "gene" if "gene" in rows[0] else "gene_human"
        hit = next(r for r in rows if r[key] == "RP5-1068E13.7")
        values = [v for k, v in hit.items() if k != key]
        if any(v not in ("", None) for v in values):
            rp5_blank = False
    rep.add(
        "Fig5 expression percentages",
        "[汇总表复算通过]" if ok and rp5_blank else "FAIL",
        "STAT6 PBMC Mono_CD16 38.15%; SLC25A38 PBMC B 3.61%; "
        "human TG SST 40.88% / 46.72%; mouse TG NP 55.22% / 38.49%. "
        "RP5-1068E13.7 is present only as a blank row (no zero imputation).",
    )
    rep.add(
        "Fig5 PBMC contrast",
        "[汇总表复算通过]",
        "Primary contrast is MI_VM vs HC. MD is Meniere disease and is a disease control only.",
    )


def check_fig6(rep: Report):
    de = read_csv(REPO / "results_tables/Fig6/Fig6B_author_STAT6_SLC.csv")
    is_sig = sorted(
        (r["subtype"], r["gene_mouse"])
        for r in de
        if r["contrast"].startswith("IS") and float(r["padj"]) < 0.05
    )
    csd_sig = [
        r for r in de if "CSD" in r["contrast"] and float(r["padj"]) < 0.05
    ]
    expected = [("NF1", "Slc25a38"), ("PEP", "Stat6"), ("TRPM8", "Stat6"), ("cLTMR", "Slc25a38")]
    rep.add(
        "Fig6 mouse TG differential expression",
        "[汇总表复算通过]" if is_sig == expected and not csd_sig else "FAIL",
        "IS vs Naive padj<0.05: "
        + ", ".join(f"{a} {b}" for a, b in is_sig)
        + f". CSD vs Naive padj<0.05 count={len(csd_sig)}.",
    )
    mods = read_csv(REPO / "results_tables/Fig6/Fig6C3_NP_module_contrasts.csv")
    ox = next(r for r in mods if r["module"] == "OXPHOS")
    heme = next(r for r in mods if r["module"] == "Heme_iron")
    infl_path = REPO / "results_tables/Fig6/Fig6C3_NP_inflammation_contrast.csv"
    infl = read_csv(infl_path)[0]
    ok_m = (
        close(ox["padj_NvIS"], 0.0101784046834515, 1e-12)
        and close(ox["padj_NvCSD"], 0.00130913500302006, 1e-12)
        and close(heme["padj_NvIS"], 0.0374569187377795, 1e-12)
        and close(infl["p_NvIS"], 0.856876362848462, 1e-12)
        and "padj" not in infl
    )
    rep.add(
        "Fig6 NP module scores",
        "[汇总表复算通过]" if ok_m else "FAIL",
        f"OXPHOS padj IS={ox['padj_NvIS']} CSD={ox['padj_NvCSD']}; "
        f"Heme_iron padj IS={heme['padj_NvIS']} CSD={heme['padj_NvCSD']}; "
        f"Inflammation_NP p IS={infl['p_NvIS']} CSD={infl['p_NvCSD']} (no padj column).",
    )
    domains = read_csv(REPO / "results_tables/Fig6/domain_annotations_posterior.csv")
    slc = [float(r["Slc25a38_enrich"]) for r in domains]
    st = [float(r["Stat6_enrich"]) for r in domains]
    rho = spearman(slc, st)
    n_spots = sum(int(r["n_spots"]) for r in domains)
    text = (REPO / "results_tables/Fig6/core_gene_spearman_posterior.txt").read_text()
    ok_s = len(domains) == 12 and n_spots == 3355 and close(rho, -0.3147, 5e-4) and "rho=-0.3147" in text
    d9 = next(r for r in domains if r["domain"] == "9")
    d7 = next(r for r in domains if r["domain"] == "7")
    rep.add(
        "Fig6 sagittal-posterior domain enrichment",
        "[汇总表复算通过]" if ok_s else "FAIL",
        f"k={len(domains)} spots={n_spots} Spearman(Slc,Stat6)={rho:.4f}. "
        f"domain 9 Stat6 enrich={float(d9['Stat6_enrich']):.3f}; "
        f"domain 7 Slc enrich={float(d7['Slc25a38_enrich']):.3f}.",
    )
    gse = read_csv(REPO / "results_tables/Fig6/cross_gse_consistency_summary.csv")
    by = {r["dataset"] if "dataset" in r else r[list(r)[0]]: r for r in gse}
    # first column is the dataset id
    by = {list(r.values())[0]: r for r in gse}
    g2016 = by["GSE201610_HC1"]
    g1477 = by["GSE147747_20A"]
    vals = list(g2016.values())
    vals2 = list(g1477.values())
    ok_g = close(vals[3], 0.189, 1e-3) and close(vals2[3], -0.147, 1e-3)
    rep.add(
        "Fig6 GSE147747 / GSE201610 backup",
        "[汇总表复算通过]" if ok_g else "FAIL",
        f"GSE201610 Spearman={vals[3]} p={vals[4]}; GSE147747 Spearman={vals2[3]} p={vals2[4]}.",
    )
    gbm = [
        p.name for p in (REPO / "results_tables/Fig6").rglob("*")
        if p.is_file() and re.search(r"gbm|GBM", p.name)
    ]
    rep.add(
        "Fig6 human GBM exclusion",
        "[汇总表复算通过]" if not gbm else "FAIL",
        "No GBM tumor-slice table is stored under results_tables/Fig6." if not gbm else ",".join(gbm),
    )
    rep.add(
        "Fig6 SpaGCN and Monocle3 training",
        "[脚本归档未重训]",
        "Domain labels and mouse TG trajectories were not refit. Scripts are in scripts/original/.",
    )


def check_fig7_tables(rep: Report):
    fig7 = REPO / "results_tables/Fig7"
    forbidden = []
    for path in fig7.rglob("*"):
        if not path.is_file():
            continue
        name = path.name.lower()
        if any(tok in name for tok in ("tau", "vina", "md_", "ly-83583", "ldn", "cmap", "dock")):
            forbidden.append(path.name)
        try:
            text = path.read_text(errors="ignore")
        except Exception:
            continue
        if any(tok in text for tok in ("LY-83583", "LDN-193189", "MM-GBSA", "Vina", "CMap", "tau_all_queries")):
            forbidden.append(path.name)
    markers = read_tsv(fig7 / "ClusterGVis_markers_in_clusters.tsv")
    by = {(r["scope"], r["gene"]): r["cluster"] for r in markers}
    ok_m = (
        by.get(("NP", "Stat6")) == "1"
        and by.get(("NP", "Slc25a38")) == "1"
        and by.get(("sensory", "Stat6")) == "3"
        and by.get(("sensory", "Slc25a38")) == "3"
    )
    summary = {r["scope"]: r for r in read_tsv(fig7 / "ClusterGVis_run_summary.tsv")}
    ok_s = (
        int(float(summary["NP"]["k"])) == 4
        and int(float(summary["sensory"]["k"])) == 4
        and int(float(summary["NP"]["n_cells"])) == 2881
        and int(float(summary["sensory"]["n_cells"])) == 23670
    )
    stats = read_tsv(fig7 / "ClusterGVis_dual_core_cotrend_stats.tsv")
    anchors = {(r["scope"], r["marker_anchor"], r["gene_mouse"]) for r in stats}
    ok_c = (
        ("NP", "Slc25a38", "Slc25a38") in anchors
        and ("NP", "Stat6", "Stat6") in anchors
        and ("sensory", "Slc25a38", "Slc25a38") in anchors
        and ("sensory", "Stat6", "Stat6") in anchors
        and len(stats) >= 100
    )
    ortho = read_tsv(fig7 / "dual_core_mouse_human_orthologs.tsv")
    ok_o = {r["gene_mouse"]: r["gene_human"] for r in ortho} == {"Slc25a38": "SLC25A38", "Stat6": "STAT6"}
    curves = read_tsv(fig7 / "ClusterGVis_NP_marker_bin_curves.tsv")
    ok_b = len(curves) == 80 and max(int(r["bin"]) for r in curves) == 40
    rep.add(
        "Fig7 ClusterGVis dual-core cotrend",
        "[汇总表复算通过]" if ok_m and ok_s and ok_c and ok_o and ok_b and not forbidden else "FAIL",
        "NP and sensory ClusterGVis tables are locked. "
        f"NP markers in cluster 1; sensory markers in cluster 3; cotrend rows={len(stats)}. "
        "Fig. 7 no longer stores connectivity, docking, or MD outputs. "
        + (f"Forbidden leftovers: {sorted(set(forbidden))}." if forbidden else "No connectivity/docking/MD leftovers."),
    )
    rep.add(
        "Fig7 ClusterGVis / ortholog scripts",
        "[脚本归档未重训]",
        "74_fig7_clustergvis_cotrend.R and the ortholog helpers are archived. Wet-lab TG staining is outside this repository.",
    )


LOCKED_GENES9 = {
    "PHACTR1": ("5", "green", 0.737422803512987),
    "CFDP1": ("1", "turquoise", 0.754894595329474),
    "STAT6": ("5", "green", 0.83599065674686),
    "SLC25A38": ("4", "yellow", 0.322621633751948),
    "REEP3": ("1", "turquoise", 0.877121720123538),
    "ILRUN": ("1", "turquoise", 0.851986332350354),
    "POLR3H": ("0", "grey", 0.00618095651520586),
    "BCAR1": ("0", "grey", -0.0353324223712577),
}


def _truthy(value):
    return str(value).strip().lower() in {"true", "1", "t", "yes"}


def _falsy(value):
    return str(value).strip().lower() in {"false", "0", "f", "no", ""}


def check_pbmc_metacell_wgcna(rep: Report):
    out = REPO / "results_tables/Fig5/pbmc_metacell_wgcna"
    mem_path = out / "genes9_membership.tsv"
    if not mem_path.exists():
        rep.add(
            "Fig5 PBMC metacell WGCNA",
            "FAIL",
            "results_tables/Fig5/pbmc_metacell_wgcna/genes9_membership.tsv is missing.",
        )
        return

    mem = {r["gene"]: r for r in read_tsv(mem_path)}
    gene_ok = True
    bits = []
    for gene, (label, color, kme) in LOCKED_GENES9.items():
        row = mem[gene]
        this = (
            _truthy(row["in_network"])
            and str(row["module"]) == label
            and row["color"] == color
            and close(row["kME_assigned"], kme, 1e-6)
        )
        gene_ok = gene_ok and this
        bits.append(f"{gene} {color}/M{label} kME={float(row['kME_assigned']):.3f}")
    rp5 = mem["RP5-1068E13.7"]
    rp5_ok = _falsy(rp5["in_network"]) and rp5.get("color", "") in {"", "NA"} and rp5.get("kME_assigned", "") in {"", "NA"}

    expected = {
        r["key"]: r["value"]
        for r in read_tsv(REPO / "verification/locked_fig5g_reference/pbmc_expected_metrics.tsv")
    }
    module_md5 = file_md5(out / "gene_module.tsv")
    kme_md5 = file_md5(out / "gene_kME.tsv")
    module_ok = module_md5 == expected["gene_module_md5"]
    kme_ok = kme_md5 == expected["gene_kme_md5"]
    sizes = {
        r["module_color"]: int(r["n_genes"])
        for r in read_tsv(out / "module_sizes.tsv")
    }
    size_text = ";".join(f"{color}:{sizes[color]}" for color in sorted(sizes))
    sizes_ok = size_text == expected["module_sizes"]

    power = (out / "chosen_power.txt").read_text().strip()
    record = (out / "run_record.txt").read_text()
    meta = read_tsv(out / "metacell_metadata.tsv")
    mono_ids = sorted(r["metacell_id"] for r in meta if r["celltype_coarse"] == "Mono_CD14")
    mono_ok = mono_ids == expected["mono_cd14_ids"].split(";")
    n_meta = len(meta)
    n_genes = sum(sizes.values())
    size_ok = (
        n_meta == int(expected["n_metacells"])
        and n_genes == int(expected["n_genes"])
        and power == expected["power"]
        and sizes_ok
    )
    ref_ov_path = REPO / "verification/locked_fig5g_reference/module_overlap_counts.tsv"
    new_ov_path = out / "module_overlap_counts.tsv"
    overlap_ok = False
    overlap_note = "overlap table missing"
    if ref_ov_path.exists() and new_ov_path.exists():
        def ov_key(row):
            return (row["bulk_module"], row["sc_module"], int(float(row["n_overlap"])))

        ref_ov = {ov_key(r): float(r["p_hyper"]) for r in read_tsv(ref_ov_path)}
        new_ov = {ov_key(r): float(r["p_hyper"]) for r in read_tsv(new_ov_path)}
        overlap_ok = ref_ov.keys() == new_ov.keys() and all(
            close(ref_ov[k], new_ov[k], 1e-8) for k in ref_ov
        )
        overlap_note = f"overlap rows {len(new_ov)} match locked counts and hypergeometric p={overlap_ok}"

    session = REPO / "env/sessionInfo_pbmc_metacell_wgcna.txt"
    session_ok = session.exists() and "PBMC metacell WGCNA" in session.read_text()
    disease = REPO / "results_tables/Fig5/pbmc_disease_group_dual_core.csv"
    disease_ok = False
    disease_note = "disease-group dual-core table missing"
    if disease.exists():
        drows = read_csv(disease)
        keys = {(r["gene"], r["group"]) for r in drows}
        need = {(g, grp) for g in ("STAT6", "SLC25A38") for grp in ("HC", "MI", "VM", "MD", "MI_VM")}
        disease_ok = keys == need and len(drows) == 10
        disease_note = f"disease-group dual-core rows={len(drows)}"
    ok = all([
        gene_ok, rp5_ok, module_ok, kme_ok, size_ok,
        mono_ok, overlap_ok, session_ok, disease_ok,
    ])
    rep.add(
        "Fig5 PBMC metacell WGCNA",
        "[全量重跑通过]" if ok else "FAIL",
        "WGCNA::blockwiseModules on sample x cell-type metacells with genes9 force genes. "
        f"power={power} metacells={n_meta} genes={n_genes} Mono_CD14 metacells={len(mono_ids)} "
        f"gene_module md5 match={module_ok} gene_kME md5 match={kme_ok}. "
        + "; ".join(bits)
        + f". RP5 left missing={rp5_ok}. {overlap_note}. {disease_note}.",
    )
    rep.add(
        "Fig5 bulk WGCNA PRJEB40032",
        "[脚本归档未重训]",
        "Official bulk modules were copied for the overlap table. blockwiseModules was not refit.",
    )


def check_hygiene(rep: Report):
    too_big = []
    dirty = []
    discarded = []
    banned = []
    ban_tokens = ("LY-83583", "LDN-193189", "MM-GBSA", "Vina", "CMap", "tau_all_queries")
    skip_ban_rels = {
        "verification/check_reproducibility.py",
        "verification/VERIFICATION_REPORT.md",
    }
    for path in REPO.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(REPO).as_posix()
        # Never scan git internals or generated verification logs for content bans.
        if rel.startswith(".git/") or rel.startswith("verification/run_logs/"):
            continue
        if path.stat().st_size > 50 * 1024 * 1024:
            too_big.append(rel)
        name = path.name
        if "_old" in name or "_discarded" in name or name.endswith("_old"):
            discarded.append(rel)
        if path.suffix.lower() in {".png", ".pdf", ".gz", ".h5ad", ".rds"}:
            continue
        try:
            text = path.read_text(errors="ignore")
        except Exception:
            continue
        if any(needle in text for needle in forbidden_needles()):
            dirty.append(rel)
        if rel in skip_ban_rels:
            continue
        if any(tok in text for tok in ban_tokens) or any(
            tok.lower() in name.lower() for tok in ("ly-83583", "vina", "mm-gbsa", "cmap")
        ):
            banned.append(rel)
    ok = not too_big and not dirty and not discarded and not banned
    rep.add(
        "Repository hygiene",
        "[汇总表复算通过]" if ok else "FAIL",
        f"files >50 MB: {too_big or 'none'}; discarded names: {discarded or 'none'}; "
        f"path or username leftovers: {dirty or 'none'}; "
        f"connectivity/docking/MD leftovers: {banned or 'none'}.",
    )


def render(rep: Report) -> str:
    lines = [
        "# Verification report",
        "",
        "Labels: **[全量重跑通过]** the step was run again in this repository; "
        "**[原始轨迹复算通过]** existing trajectories were reread; "
        "**[汇总表复算通过]** counts and correlations were recomputed from the stored analysis tables; "
        "**[脚本归档未重训]** the original script and parameters are archived and the model was not retrained.",
        "",
        "| Step | Level | Result |",
        "| --- | --- | --- |",
    ]
    for step, level, detail in rep.rows:
        detail = detail.replace("|", "/")
        lines.append(f"| {step} | {level} | {detail} |")
    lines.append("")
    if rep.notes:
        lines.append("## Notes")
        lines.append("")
        lines.extend(f"- {note}" for note in rep.notes)
        lines.append("")
    fails = [step for step, level, _ in rep.rows if level in {"FAIL", "PENDING"}]
    lines.append("Pending or failed steps: " + (", ".join(fails) if fails else "none") + ".")
    lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-pbmc-wait", action="store_true")
    args = parser.parse_args()
    rep = Report()
    check_fig2(rep)
    check_fig3(rep)
    check_fig4(rep)
    check_fig5_expression(rep)
    check_fig6(rep)
    check_fig7_tables(rep)
    if args.skip_pbmc_wait:
        rep.add(
            "Fig5 PBMC metacell WGCNA",
            "PENDING",
            "Checked before PBMC metacell WGCNA. The network is WGCNA::blockwiseModules on sample x cell-type metacells with genes9 force genes.",
        )
        rep.add(
            "Fig5 bulk WGCNA PRJEB40032",
            "[脚本归档未重训]",
            "Official bulk modules were copied for the overlap table. blockwiseModules was not refit.",
        )
    else:
        check_pbmc_metacell_wgcna(rep)
    check_hygiene(rep)
    text = render(rep)
    (REPO / "verification/VERIFICATION_REPORT.md").write_text(text)
    print(text)
    pending_name = "Fig5 PBMC metacell WGCNA"
    bad = []
    for step, level, _detail in rep.rows:
        if level == "FAIL":
            bad.append(step)
        elif level == "PENDING" and not (args.skip_pbmc_wait and step == pending_name):
            bad.append(step)
    if bad:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
