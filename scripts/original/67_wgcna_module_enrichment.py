#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Enrich each WGCNA module (bulk official + PBMC metacell) via Enrichr.

Outputs:
  19_bulk_network/02_WGCNA_official/enrichment/
  22_scRNA_GSE269117/<historical_export>/enrichment/
  The PBMC network is metacell WGCNA. The default path still points at the historical MTX export folder.
  fig_exports/Fig5G_wgcna/enrichment/  (or MIGRAINE_OUT_ROOT)
"""
from __future__ import annotations
import os

import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
_out = os.environ.get("MIGRAINE_OUT_ROOT")
BULK = Path(os.environ["MIGRAINE_BULK_MODULE_DIR"]) if os.environ.get("MIGRAINE_BULK_MODULE_DIR") else ROOT / "data/08_results/19_bulk_network/02_WGCNA_official"
SC = Path(os.environ["MIGRAINE_PBMC_MODULE_DIR"]) if os.environ.get("MIGRAINE_PBMC_MODULE_DIR") else ROOT / "data/08_results/22_scRNA_GSE269117/10_hdWGCNA"
if _out:
    FIG5 = Path(_out) / "fig_exports/Fig5G_wgcna/enrichment"
    OVERLAP = Path(_out) / "wgcna_bulk_sc_overlap"
else:
    FIG5 = ROOT / "fig_exports/Fig5G_wgcna/enrichment"
    OVERLAP = ROOT / "data/08_results/26_wgcna_bulk_sc_overlap"

LIBRARIES = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
    "MSigDB_Hallmark_2020",
]
ENRICHR = "https://maayanlab.cloud/Enrichr"
MAX_GENES = 400  # Enrichr-friendly; prefer high |kME|


def enrichr_genes(gene_symbols: list[str], description: str) -> list[dict]:
    genes = sorted({g for g in gene_symbols if g and isinstance(g, str) and g != "NA"})
    if len(genes) < 5:
        print(f"  skip {description}: n={len(genes)}")
        return []
    payload = {"list": (None, "\n".join(genes)), "description": (None, description[:200])}
    for attempt in range(3):
        try:
            r = requests.post(f"{ENRICHR}/addList", files=payload, timeout=180)
            r.raise_for_status()
            user_list_id = r.json()["userListId"]
            break
        except Exception as e:
            print(f"  addList retry {attempt+1}: {e}")
            time.sleep(2)
    else:
        return []

    rows = []
    for lib in LIBRARIES:
        for attempt in range(3):
            try:
                rr = requests.get(
                    f"{ENRICHR}/enrich",
                    params={"userListId": user_list_id, "backgroundType": lib},
                    timeout=180,
                )
                rr.raise_for_status()
                data = rr.json().get(lib, [])
                for item in data[:40]:
                    rows.append(
                        {
                            "set_name": description,
                            "library": lib,
                            "rank": item[0],
                            "term": item[1],
                            "pval": item[2],
                            "odds_ratio": item[3] if len(item) > 3 else None,
                            "combined_score": item[4] if len(item) > 4 else None,
                            "genes": item[5] if len(item) > 5 else None,
                            "adj_pval": item[6] if len(item) > 6 else None,
                        }
                    )
                break
            except Exception as e:
                print(f"  enrich {lib} retry {attempt+1}: {e}")
                time.sleep(2)
        time.sleep(0.35)
    return rows


def module_gene_lists(gm: pd.DataFrame, kme: pd.DataFrame | None) -> dict[str, list[str]]:
    """Prefer high |kME| within each colored module."""
    out: dict[str, list[str]] = {}
    # kME columns
    kcols = [c for c in (kme.columns if kme is not None else []) if c.startswith("kME")]
    for color, sub in gm.groupby("module_color"):
        if color == "grey":
            continue
        genes = sub["gene"].astype(str).tolist()
        if kme is not None and kcols:
            # own module kME column: kME + color name (e.g. kMEturquoise)
            own = f"kME{color}"
            # numeric label path: module_label in gm
            lab = int(sub["module_label"].iloc[0]) if "module_label" in sub.columns else None
            cand = []
            if own in kme.columns:
                cand = [own]
            elif lab is not None and f"kME{lab}" in kme.columns:
                cand = [f"kME{lab}"]
            else:
                # match ME color via any kME* — use max abs across
                cand = kcols
            kk = kme[kme["gene"].isin(genes)].copy()
            if cand:
                if len(cand) == 1:
                    kk["score"] = kk[cand[0]].abs()
                else:
                    kk["score"] = kk[cand].abs().max(axis=1)
                kk = kk.sort_values("score", ascending=False)
                genes = kk["gene"].astype(str).tolist()
        if len(genes) > MAX_GENES:
            genes = genes[:MAX_GENES]
        out[str(color)] = genes
    return out


def run_dataset(name: str, gm_path: Path, kme_path: Path, outdir: Path) -> pd.DataFrame:
    outdir.mkdir(parents=True, exist_ok=True)
    gm = pd.read_csv(gm_path, sep="\t")
    kme = pd.read_csv(kme_path, sep="\t") if kme_path.is_file() else None
    lists = module_gene_lists(gm, kme)
    print(f"\n=== {name}: {len(lists)} modules ===")
    all_rows: list[dict] = []
    for color, genes in sorted(lists.items(), key=lambda x: -len(x[1])):
        desc = f"{name}::{color}"
        print(f"Enrich {desc}: n={len(genes)}")
        all_rows.extend(enrichr_genes(genes, desc))
        time.sleep(0.5)
    df = pd.DataFrame(all_rows)
    if len(df):
        df.to_csv(outdir / "module_enrichr_full.tsv", sep="\t", index=False)
        top = (
            df.sort_values(["set_name", "library", "adj_pval", "pval"])
            .groupby(["set_name", "library"], as_index=False)
            .head(10)
        )
        top.to_csv(outdir / "module_enrichr_top10.tsv", sep="\t", index=False)
        # one-line summary: best Hallmark or GO BP by adj_pval
        summaries = []
        for set_name, sub in df.groupby("set_name"):
            prefer = sub[sub["library"].isin(["MSigDB_Hallmark_2020", "GO_Biological_Process_2023"])]
            if prefer.empty:
                prefer = sub
            prefer = prefer.sort_values(["adj_pval", "pval"])
            hit = prefer[prefer["adj_pval"] < 0.05]
            if hit.empty:
                hit = prefer.head(1)
            else:
                hit = hit.head(1)
            r = hit.iloc[0]
            color = set_name.split("::")[-1]
            summaries.append(
                {
                    "dataset": name,
                    "module_color": color,
                    "n_genes_enriched": len(lists[color]),
                    "top_library": r["library"],
                    "top_term": r["term"],
                    "adj_pval": r["adj_pval"],
                    "pval": r["pval"],
                }
            )
        summ = pd.DataFrame(summaries).sort_values(["dataset", "module_color"])
        summ.to_csv(outdir / "module_function_oneline.tsv", sep="\t", index=False)
    else:
        summ = pd.DataFrame()
    print("wrote", outdir, "rows", len(df))
    return df


def plot_top_bars(df: pd.DataFrame, dataset: str, modules: list[str], out_png: Path):
    """Horizontal bars of top GO/Hallmark terms for selected modules."""
    sub = df[df["set_name"].str.startswith(dataset)]
    sub = sub[sub["library"].isin(["GO_Biological_Process_2023", "MSigDB_Hallmark_2020", "Reactome_2022"])]
    mods = [m for m in modules if f"{dataset}::{m}" in set(sub["set_name"])]
    if not mods:
        return
    n = len(mods)
    fig, axes = plt.subplots(n, 1, figsize=(10, max(2.2 * n, 4)), sharex=False)
    if n == 1:
        axes = [axes]
    for ax, color in zip(axes, mods):
        s = sub[sub["set_name"] == f"{dataset}::{color}"].sort_values("adj_pval").head(8)
        if s.empty:
            ax.set_visible(False)
            continue
        s = s.iloc[::-1]
        terms = [t if len(t) < 70 else t[:67] + "..." for t in s["term"]]
        y = np.arange(len(s))
        ax.barh(y, -np.log10(s["adj_pval"].clip(lower=1e-300)), color=color if color != "grey" else "#888888")
        ax.set_yticks(y)
        ax.set_yticklabels(terms, fontsize=8)
        ax.set_xlabel("-log10(adj_p)")
        ax.set_title(f"{dataset} · {color}", fontsize=10, loc="left")
        ax.axvline(-np.log10(0.05), color="black", ls="--", lw=0.8)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_png)


def main():
    FIG5.mkdir(parents=True, exist_ok=True)
    OVERLAP.mkdir(parents=True, exist_ok=True)

    bulk_df = run_dataset(
        "bulk",
        BULK / "gene_module.tsv",
        BULK / "gene_kME.tsv",
        BULK / "enrichment",
    )
    sc_df = run_dataset(
        "scRNA",
        SC / "gene_module.tsv",
        SC / "gene_kME.tsv",
        SC / "enrichment",
    )

    # combined oneline
    parts = []
    for p in [BULK / "enrichment/module_function_oneline.tsv", SC / "enrichment/module_function_oneline.tsv"]:
        if p.is_file():
            parts.append(pd.read_csv(p, sep="\t"))
    if parts:
        comb = pd.concat(parts, ignore_index=True)
        comb.to_csv(FIG5 / "module_function_oneline.tsv", sep="\t", index=False)
        comb.to_csv(OVERLAP / "module_function_oneline.tsv", sep="\t", index=False)

    # copy tops
    for src, tag in [
        (BULK / "enrichment/module_enrichr_top10.tsv", "bulk_module_enrichr_top10.tsv"),
        (SC / "enrichment/module_enrichr_top10.tsv", "scRNA_module_enrichr_top10.tsv"),
    ]:
        if src.is_file():
            df = pd.read_csv(src, sep="\t")
            df.to_csv(FIG5 / tag, sep="\t", index=False)
            df.to_csv(OVERLAP / tag, sep="\t", index=False)

    # plots for priority modules
    if len(bulk_df):
        plot_top_bars(
            bulk_df, "bulk",
            ["turquoise", "blue", "yellow", "brown", "green"],
            FIG5 / "bulk_priority_modules_enrich_bars.png",
        )
        plot_top_bars(
            bulk_df, "bulk",
            ["turquoise", "blue", "yellow", "brown", "green"],
            BULK / "enrichment/priority_modules_enrich_bars.png",
        )
    if len(sc_df):
        plot_top_bars(
            sc_df, "scRNA",
            ["turquoise", "green", "blue", "yellow", "brown"],
            FIG5 / "scRNA_priority_modules_enrich_bars.png",
        )
        plot_top_bars(
            sc_df, "scRNA",
            ["turquoise", "green", "blue", "yellow", "brown"],
            SC / "enrichment/priority_modules_enrich_bars.png",
        )

    # short markdown for Fig5
    lines = [
        "# Module biological function (Enrichr)",
        "",
        "Libraries: GO_BP_2023, KEGG_2021_Human, Reactome_2022, MSigDB_Hallmark_2020.",
        "Gene input: up to 400 highest-|kME| genes per non-grey module.",
        "",
        "## One-line labels",
        "",
        "See `module_function_oneline.tsv`.",
        "",
        "## Priority barplots",
        "",
        "- `bulk_priority_modules_enrich_bars.png`",
        "- `scRNA_priority_modules_enrich_bars.png`",
        "",
    ]
    if parts:
        for _, r in comb.iterrows():
            lines.append(
                f"- **{r['dataset']} / {r['module_color']}** (n={r['n_genes_enriched']}): "
                f"{r['top_term']} [{r['top_library']}; adj_p={r['adj_pval']:.2g}]"
            )
    (FIG5 / "README.md").write_text("\n".join(lines) + "\n")
    print("DONE enrichment →", FIG5)


if __name__ == "__main__":
    main()
