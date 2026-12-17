#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 bulk: overlay 34-gene panel onto DEG / WGCNA / pathway / PPI."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_NET = ROOT / "data/08_results/19_bulk_network"
DEFAULT_OUT = ROOT / "data/08_results/19_bulk_network/05_panel_overlay"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--netdir", type=Path, default=DEFAULT_NET)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    cand = pd.read_csv(args.candidates, sep="\t")
    base = cand[
        [
            "gene_symbol",
            "gene_id",
            "module",
            "evidence_tier",
            "screen_priority",
            "cross_pheno",
            "MIG_best_p",
            "MIG_best_tissue",
        ]
    ].copy()
    base = base.rename(columns={"module": "twos_module"})

    deg_wide = args.netdir / "01_DEG/gene_deg_wide.tsv.gz"
    if deg_wide.is_file():
        dw = pd.read_csv(deg_wide, sep="\t", compression="gzip")
        # index may be gene_id column or unnamed
        if "gene_id" in dw.columns:
            dw = dw.set_index("gene_id")
        else:
            dw = dw.rename(columns={dw.columns[0]: "gene_id"}).set_index("gene_id")
        base = base.merge(dw.reset_index(), on="gene_id", how="left")

    mod = args.netdir / "02_WGCNA/gene_module.tsv"
    if mod.is_file():
        m = pd.read_csv(mod, sep="\t")
        base = base.merge(m.rename(columns={"module": "wgcna_module"}), on="gene_id", how="left")

    mt = args.netdir / "02_WGCNA/module_trait_cor.tsv"
    if mt.is_file() and "wgcna_module" in base.columns:
        mtc = pd.read_csv(mt, sep="\t")
        # best absolute cor trait per module
        mtc["abs_cor"] = mtc["cor"].abs()
        best = mtc.sort_values("abs_cor", ascending=False).groupby("module").first().reset_index()
        best = best.rename(
            columns={
                "module": "wgcna_module",
                "trait": "wgcna_best_trait",
                "cor": "wgcna_best_trait_cor",
                "pval": "wgcna_best_trait_pval",
            }
        )[["wgcna_module", "wgcna_best_trait", "wgcna_best_trait_cor", "wgcna_best_trait_pval"]]
        base = base.merge(best, on="wgcna_module", how="left")

    hubs = args.netdir / "02_WGCNA/module_hubs_top20.tsv"
    if hubs.is_file():
        h = pd.read_csv(hubs, sep="\t")
        h = h.rename(columns={"hub_rank": "wgcna_hub_rank", "k_within": "wgcna_k_within"})
        base = base.merge(h[["gene_id", "wgcna_hub_rank", "wgcna_k_within"]], on="gene_id", how="left")

    ppi = args.netdir / "04_PPI/node_degree.tsv"
    if ppi.is_file():
        n = pd.read_csv(ppi, sep="\t")
        base = base.merge(
            n.rename(columns={"degree": "ppi_degree"})[["gene_symbol", "ppi_degree"]],
            on="gene_symbol",
            how="left",
        )

    # simple bulk role label
    roles = []
    for r in base.itertuples(index=False):
        deg_flags = []
        for c in [
            "Interictal_vs_Control.sig_fdr10",
            "Ictal_vs_Interictal.sig_fdr10",
            "Ictal_vs_Control.sig_fdr10",
        ]:
            if hasattr(r, c.replace(".", "_")):
                pass
        # use dict access via series
        row = base.loc[base["gene_id"] == r.gene_id].iloc[0]
        for col, tag in [
            ("Interictal_vs_Control.sig_fdr10", "disease_state_DEG"),
            ("Ictal_vs_Interictal.sig_fdr10", "attack_DEG"),
            ("Ictal_vs_Control.sig_fdr10", "ictal_vs_ctrl_DEG"),
        ]:
            if col in row.index and bool(row[col]) is True:
                deg_flags.append(tag)
        in_mod = pd.notna(row.get("wgcna_module")) and row.get("wgcna_module") != "grey"
        role = []
        if deg_flags:
            role.append("+".join(deg_flags))
        if in_mod:
            role.append(f"module:{row['wgcna_module']}")
        if pd.notna(row.get("ppi_degree")) and row["ppi_degree"] >= 3:
            role.append("ppi_connected")
        roles.append(";".join(role) if role else "genetic_only_no_bulk_signal")
    base["bulk_role"] = roles

    out = args.outdir / "MIGRAINE.panel_bulk_summary.tsv"
    base.to_csv(out, sep="\t", index=False)

    # story focus subset
    focus_genes = {
        "PHACTR1",
        "LRP1",
        "STAT6",
        "SLC25A38",
        "BCAR1",
        "CX3CR1",
        "UFL1",
        "SOX7",
        "CFDP1",
    }
    focus = base[base["gene_symbol"].isin(focus_genes)].copy()
    focus.to_csv(args.outdir / "core_story_bulk_focus.tsv", sep="\t", index=False)

    readme = f"""# 05_panel_overlay

Merges 34-gene panel with PRJEB40032 DEG / WGCNA / PPI.

Main table: `{out.name}`
Story focus: `core_story_bulk_focus.tsv`
"""
    (args.outdir / "README.md").write_text(readme)

    # refresh top-level README
    top = args.netdir / "README.md"
    prev = top.read_text() if top.is_file() else ""
    if "05_panel_overlay" not in prev:
        top.write_text(
            prev
            + "\n## Outputs\n"
            + "- `00_qc/` sample QC + filtered logCPM\n"
            + "- `01_DEG/` Welch DEG contrasts\n"
            + "- `02_WGCNA/` Python WGCNA-like modules\n"
            + "- `03_pathway/` Enrichr GO/KEGG/Reactome\n"
            + "- `04_PPI/` STRING network\n"
            + "- `05_panel_overlay/MIGRAINE.panel_bulk_summary.tsv` ← main\n"
        )
    print("Wrote", out, "n=", len(base))


if __name__ == "__main__":
    main()
