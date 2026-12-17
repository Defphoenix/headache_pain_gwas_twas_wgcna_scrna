#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate GSE269117 + GSE197289 core-gene cellular maps → story overlay.

Outputs: data/08_results/24_scRNA_core_overlay/
"""
from __future__ import annotations
import os

from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
PANEL = ROOT / "data/08_results/21_core_story_MR/core_panel.tsv"
OUT = ROOT / "data/08_results/24_scRNA_core_overlay"
PBMC = ROOT / "data/08_results/22_scRNA_GSE269117"
TG = ROOT / "data/08_results/23_scRNA_GSE197289"


def best_from_long(path: Path, gene_col: str = "gene", pct_col: str = "pct_expr", ct_col: str = "celltype_coarse"):
    if not path.is_file():
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t")
    rows = []
    for g, sub in df.groupby(gene_col, observed=True):
        sub2 = sub.dropna(subset=[pct_col])
        if sub2.empty or ("present" in sub2.columns and sub2["present"].max() == 0):
            rows.append({gene_col: g, "best_pct": None, "best_celltype": None, "present": 0})
            continue
        i = sub2[pct_col].idxmax()
        rows.append(
            {
                gene_col: g,
                "best_pct": float(sub2.loc[i, pct_col]),
                "best_celltype": sub2.loc[i, ct_col],
                "present": 1,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(PANEL, sep="\t")

    pbmc_best = best_from_long(PBMC / "03_core_genes/core9_gene_by_celltype.tsv")
    pbmc_best = pbmc_best.rename(
        columns={
            "gene": "gene_symbol",
            "best_pct": "pbmc_best_pct",
            "best_celltype": "pbmc_best_celltype",
            "present": "pbmc_present",
        }
    )

    tg_h = pd.read_csv(TG / "01_core_maps/human_core9_best_celltype.tsv", sep="\t")
    tg_h = tg_h.rename(
        columns={
            "gene": "gene_symbol",
            "best_pct": "tg_human_best_pct",
            "best_celltype": "tg_human_best_celltype",
            "present": "tg_human_present",
        }
    )

    tg_m_path = TG / "01_core_maps/mouse_core9_best_celltype.tsv"
    if tg_m_path.is_file():
        tg_m = pd.read_csv(tg_m_path, sep="\t")
        # may have gene_human
        if "gene_human" in tg_m.columns:
            tg_m = tg_m.rename(
                columns={
                    "gene_human": "gene_symbol",
                    "best_pct": "tg_mouse_best_pct",
                    "best_celltype": "tg_mouse_best_celltype",
                    "present": "tg_mouse_present",
                }
            )
        else:
            tg_m = tg_m.rename(
                columns={
                    "gene": "gene_symbol",
                    "best_pct": "tg_mouse_best_pct",
                    "best_celltype": "tg_mouse_best_celltype",
                    "present": "tg_mouse_present",
                }
            )
        keep_m = [c for c in tg_m.columns if c.startswith("tg_mouse") or c == "gene_symbol"]
        tg_m = tg_m[keep_m]
    else:
        tg_m = pd.DataFrame(columns=["gene_symbol"])

    # PBMC contrast highlights
    tests = PBMC / "03_core_genes/core9_MI_VM_vs_HC_by_celltype.tsv"
    pbmc_sig = pd.DataFrame()
    if tests.is_file():
        t = pd.read_csv(tests, sep="\t")
        if "padj_bh" in t.columns:
            sig = t[t["padj_bh"] < 0.05].copy()
        else:
            sig = t[t["pval_mw"] < 0.05].copy()
        if len(sig):
            pbmc_sig = (
                sig.sort_values("pval_mw")
                .groupby("gene", as_index=False)
                .first()[
                    ["gene", "celltype_coarse", "delta_mean", "pval_mw"]
                    + (["padj_bh"] if "padj_bh" in sig.columns else [])
                ]
                .rename(
                    columns={
                        "gene": "gene_symbol",
                        "celltype_coarse": "pbmc_sig_celltype",
                        "delta_mean": "pbmc_sig_delta",
                        "pval_mw": "pbmc_sig_pval",
                    }
                )
            )

    met = PBMC / "04_metabolism/geneset_MI_VM_vs_HC.tsv"
    met_note = ""
    if met.is_file():
        m = pd.read_csv(met, sep="\t")
        if "padj_bh" in m.columns:
            hits = m[m["padj_bh"] < 0.05]
        else:
            hits = m[m["pval_mw"] < 0.05]
        met_note = f"metabolism sets with padj/p<0.05 rows: {len(hits)}/{len(m)}"

    master = panel.merge(pbmc_best, on="gene_symbol", how="left")
    master = master.merge(tg_h, on="gene_symbol", how="left")
    master = master.merge(tg_m, on="gene_symbol", how="left")
    if len(pbmc_sig):
        master = master.merge(pbmc_sig, on="gene_symbol", how="left")

    def verdict(r):
        bits = []
        if pd.notna(r.get("pbmc_best_pct")) and r.get("pbmc_best_pct", 0) >= 5:
            bits.append(f"PBMC:{r['pbmc_best_celltype']}({r['pbmc_best_pct']:.0f}%)")
        if pd.notna(r.get("tg_human_best_pct")) and r.get("tg_human_best_pct", 0) >= 10:
            bits.append(f"TG:{r['tg_human_best_celltype']}({r['tg_human_best_pct']:.0f}%)")
        if pd.notna(r.get("tg_mouse_best_pct")) and r.get("tg_mouse_best_pct", 0) >= 10:
            bits.append(f"mTG:{r['tg_mouse_best_celltype']}({r['tg_mouse_best_pct']:.0f}%)")
        if not bits:
            return "weak_or_absent_sc_signal"
        # story fit
        if r["track"] == "immune" and any("PBMC" in b or "Immune" in b for b in bits):
            return "supports_immune_track; " + "; ".join(bits)
        if r["track"] == "vascular" and any("TG" in b for b in bits):
            return "supports_vascular_track; " + "; ".join(bits)
        if r["track"] == "mito" and bits:
            return "supports_mito_context; " + "; ".join(bits)
        return "detected; " + "; ".join(bits)

    master["sc_story_note"] = master.apply(verdict, axis=1)
    master.to_csv(OUT / "core9_scRNA_overlay_master.tsv", sep="\t", index=False)

    # track card
    cards = []
    for track, sub in master.groupby("track"):
        cards.append(
            {
                "track": track,
                "n_genes": len(sub),
                "n_pbmc_pct_ge5": int((sub["pbmc_best_pct"].fillna(0) >= 5).sum()),
                "n_tg_human_pct_ge10": int((sub["tg_human_best_pct"].fillna(0) >= 10).sum()),
                "genes": ",".join(sub["gene_symbol"]),
                "one_liner": "; ".join(
                    f"{r.gene_symbol}:{r.sc_story_note.split(';')[0]}" for r in sub.itertuples()
                ),
            }
        )
    pd.DataFrame(cards).to_csv(OUT / "track_scRNA_card.tsv", sep="\t", index=False)

    (OUT / "README.md").write_text(
        f"""# 24_scRNA_core_overlay

Integrates cellular maps for the 9-gene core panel.

| Source | Role |
|--------|------|
| GSE269117 PBMC | immune + peripheral metabolism (`22_scRNA_GSE269117`) |
| GSE197289 human TG | vascular / sensory / mito localization |
| GSE197289 mouse TG | ortholog side support |

## Main table
`core9_scRNA_overlay_master.tsv`

{met_note}

## Contrast policy
PBMC primary contrast: **MI_VM vs HC** (MD disease control only).
"""
    )
    print(master[["gene_symbol", "track", "sc_story_note"]].to_string(index=False))
    print("OK", OUT)


if __name__ == "__main__":
    main()
