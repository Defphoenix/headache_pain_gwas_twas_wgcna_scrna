#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 S1a — build cell-type up/down gene signatures for formal CMap τ.

Source: Fig6B2 author-subtype sample-pseudobulk Welch DE (IS/CSD vs Naive).
Orthologs: biomaRt cache if present, else mouse symbol.upper() (1:1 coding majority).
When FDR sets are tiny (glial/immune), use expression-filtered ranked top-N by log2FC.
Writes GMT (symbol) + entrez lists for CLUE/cmapPy.
"""
from __future__ import annotations
import os

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DE_CSV = ROOT / "figures/fig6_v3/stats_tables/Fig6B2_subtype_gene_contrasts.csv"
OUT = ROOT / "data/08_results/27_fig7_sc_drug/00_signatures"
META = ROOT / "data/08_results/27_fig7_sc_drug/meta"
OUT.mkdir(parents=True, exist_ok=True)
META.mkdir(parents=True, exist_ok=True)

# Key subtypes for Fig7 reverse story
FOCUS = ["PEP", "NP", "Satglia", "Schwann_M", "Schwann_N", "Immune"]
POOL = {
    "Nociceptor_PEP_NP": ["PEP", "NP"],
    "Schwann": ["Schwann_M", "Schwann_N"],
}
TOP_N = 150
MIN_MEAN_CP10K = 0.1
FDR = 0.05
MIN_ABS_FC = 0.25
MIN_SIDE = 10  # if FDR sides smaller → ranked fallback


def load_ortholog_map(genes: list[str]) -> dict[str, str]:
    cache = META / "mouse_to_human_symbol.tsv"
    if cache.exists():
        m = pd.read_csv(cache, sep="\t")
        d = dict(zip(m["gene_mouse"].astype(str), m["gene_human"].astype(str)))
        return {g: d[g] for g in genes if g in d and isinstance(d[g], str) and d[g]}
    # fallback: uppercase (document in manifest)
    return {g: g.upper() for g in genes}


def load_entrez_map(human_syms: list[str]) -> dict[str, str]:
    """Optional: human symbol → entrez from LINCS gene_info if present."""
    gi = META / "gene_info.txt.gz"
    gi2 = META / "gene_info.txt"
    path = gi if gi.exists() else (gi2 if gi2.exists() else None)
    if path is None:
        return {}
    df = pd.read_csv(path, sep="\t", compression="gzip" if str(path).endswith(".gz") else None)
    # Broad LINCS columns: pr_gene_id, pr_gene_symbol
    sym_col = "pr_gene_symbol" if "pr_gene_symbol" in df.columns else "gene_symbol"
    id_col = "pr_gene_id" if "pr_gene_id" in df.columns else "gene_id"
    d = dict(zip(df[sym_col].astype(str), df[id_col].astype(str)))
    return {s: d[s] for s in human_syms if s in d}


def pick_sides(sub: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Return (up, down, method)."""
    expressed = sub[sub[["mean_cp10k_ref", "mean_cp10k_test"]].max(axis=1) >= MIN_MEAN_CP10K]
    fdr_up = expressed[(expressed["padj"] < FDR) & (expressed["log2FC"] > MIN_ABS_FC)]
    fdr_dn = expressed[(expressed["padj"] < FDR) & (expressed["log2FC"] < -MIN_ABS_FC)]
    if len(fdr_up) >= MIN_SIDE and len(fdr_dn) >= MIN_SIDE:
        up = fdr_up.nlargest(TOP_N, "log2FC")
        dn = fdr_dn.nsmallest(TOP_N, "log2FC")
        return up, dn, "FDR_padj0.05_absFC0.25_topN"
    # ranked fallback for sparse subtypes
    ranked = expressed.dropna(subset=["log2FC"]).copy()
    up = ranked.nlargest(TOP_N, "log2FC")
    dn = ranked.nsmallest(TOP_N, "log2FC")
    return up, dn, "ranked_topN_by_log2FC_expr_filter"


def gmt_line(name: str, genes: list[str]) -> str:
    return name + "\tna\t" + "\t".join(genes)


def sides_from_pool(df: pd.DataFrame, subtypes: list[str], contrast: str) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Pool by taking per-gene mean log2FC / min padj across subtypes."""
    parts = [df[(df["subtype"] == s) & (df["contrast"] == contrast)] for s in subtypes]
    parts = [p for p in parts if not p.empty]
    if not parts:
        return pd.DataFrame(), pd.DataFrame(), "empty"
    cat = pd.concat(parts, ignore_index=True)
    g = cat.groupby("gene_mouse", as_index=False).agg(
        log2FC=("log2FC", "mean"),
        padj=("padj", "min"),
        mean_cp10k_ref=("mean_cp10k_ref", "mean"),
        mean_cp10k_test=("mean_cp10k_test", "mean"),
        n_ref=("n_ref", "max"),
        n_test=("n_test", "max"),
    )
    g["subtype"] = "+".join(subtypes)
    g["contrast"] = contrast
    return pick_sides(g)


def main() -> None:
    df = pd.read_csv(DE_CSV)
    df["contrast"] = df["contrast"].astype(str).str.replace("_", " ", regex=False)
    # normalize to "IS vs Naive"
    df["contrast"] = df["contrast"].str.replace("vs", "vs", regex=False)
    # ensure standard labels
    cmap = {"IS vs Naive": "IS vs Naive", "CSD vs Naive": "CSD vs Naive",
            "IS vs Naive": "IS vs Naive"}
    # already space form after replace of underscore
    df.loc[df["contrast"].str.contains("IS"), "contrast"] = "IS vs Naive"
    df.loc[df["contrast"].str.contains("CSD"), "contrast"] = "CSD vs Naive"

    all_mouse = sorted(df["gene_mouse"].astype(str).unique())
    ortho = load_ortholog_map(all_mouse)
    ortho_note = "biomaRt_cache" if (META / "mouse_to_human_symbol.tsv").exists() else "uppercase_fallback"

    rows = []
    gmt_up_lines = []
    gmt_dn_lines = []
    gene_tables = []

    jobs = [(s, [s]) for s in FOCUS] + list(POOL.items())

    for label, subtypes in jobs:
        for contrast in ["IS vs Naive", "CSD vs Naive"]:
            if len(subtypes) == 1:
                sub = df[(df["subtype"] == subtypes[0]) & (df["contrast"] == contrast)]
                if sub.empty:
                    continue
                up, dn, method = pick_sides(sub)
            else:
                up, dn, method = sides_from_pool(df, subtypes, contrast)
                if method == "empty":
                    continue

            def to_human(block: pd.DataFrame) -> list[str]:
                hs = []
                seen = set()
                for g in block["gene_mouse"].astype(str):
                    h = ortho.get(g, g.upper())
                    if not h or h in seen:
                        continue
                    seen.add(h)
                    hs.append(h)
                return hs

            up_h = to_human(up)
            dn_h = to_human(dn)
            # drop genes that appear in both (rare after ranking)
            both = set(up_h) & set(dn_h)
            up_h = [g for g in up_h if g not in both]
            dn_h = [g for g in dn_h if g not in both]

            tag = f"{label}__{contrast.replace(' ', '_')}"
            gmt_up_lines.append(gmt_line(f"{tag}__UP", up_h))
            gmt_dn_lines.append(gmt_line(f"{tag}__DN", dn_h))

            for direction, block, hs in [("UP", up, up_h), ("DN", dn, dn_h)]:
                b = block.copy()
                b["gene_human"] = b["gene_mouse"].map(lambda g: ortho.get(str(g), str(g).upper()))
                b["signature"] = tag
                b["direction"] = direction
                b["method"] = method
                gene_tables.append(b)

            rows.append(
                {
                    "signature": tag,
                    "label": label,
                    "subtypes": ",".join(subtypes),
                    "contrast": contrast,
                    "method": method,
                    "n_up": len(up_h),
                    "n_dn": len(dn_h),
                    "ortholog_map": ortho_note,
                }
            )

    manifest = pd.DataFrame(rows)
    manifest.to_csv(OUT / "signature_manifest.tsv", sep="\t", index=False)

    genes_long = pd.concat(gene_tables, ignore_index=True) if gene_tables else pd.DataFrame()
    genes_long.to_csv(OUT / "signature_genes_long.tsv", sep="\t", index=False)

    (OUT / "uptag.gmt").write_text("\n".join(gmt_up_lines) + "\n")
    (OUT / "dntag.gmt").write_text("\n".join(gmt_dn_lines) + "\n")

    # also per-signature gene lists (human symbols)
    for r in rows:
        tag = r["signature"]
        up = [ln.split("\t")[2:] for ln in gmt_up_lines if ln.startswith(tag + "__UP")]
        dn = [ln.split("\t")[2:] for ln in gmt_dn_lines if ln.startswith(tag + "__DN")]
        if up:
            (OUT / f"{tag}__UP.genes.txt").write_text("\n".join(up[0]) + "\n")
        if dn:
            (OUT / f"{tag}__DN.genes.txt").write_text("\n".join(dn[0]) + "\n")

    # entrez if gene_info available
    all_h = sorted({g for ln in gmt_up_lines + gmt_dn_lines for g in ln.split("\t")[2:]})
    entrez = load_entrez_map(all_h)
    if entrez:
        pd.DataFrame({"gene_human": list(entrez), "entrez_id": [entrez[k] for k in entrez]}).to_csv(
            OUT / "human_symbol_to_entrez.tsv", sep="\t", index=False
        )

    meta = {
        "de_source": str(DE_CSV),
        "top_n": TOP_N,
        "fdr": FDR,
        "min_abs_fc": MIN_ABS_FC,
        "min_mean_cp10k": MIN_MEAN_CP10K,
        "min_side_for_fdr": MIN_SIDE,
        "ortholog_map": ortho_note,
        "n_signatures": len(rows),
        "note": "Formal CMap tau is computed in 71_fig7_cmap_tau.py (CLUE API or local Level5). Enrichr is not used.",
    }
    (OUT / "build_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(manifest.to_string(index=False))
    print(f"Wrote {OUT}/uptag.gmt dntag.gmt ({len(rows)} signatures)")


if __name__ == "__main__":
    main()
