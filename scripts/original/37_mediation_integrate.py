#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate metabolite + vascular mediation into gene-level role table."""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_BASE = ROOT / "data/08_results/18_mediation_MR"
DEFAULT_BULK = ROOT / "data/08_results/19_bulk_network/05_panel_overlay/MIGRAINE.panel_bulk_summary.tsv"
DEFAULT_OUT = ROOT / "data/08_results/18_mediation_MR/integration"


def summarize_arm(path: Path, arm: str) -> pd.DataFrame:
    tw = path / "twostep_indirect.tsv"
    if not tw.is_file():
        return pd.DataFrame(columns=["gene_symbol", f"{arm}_n_med", f"{arm}_best_pval", f"{arm}_best_med", f"{arm}_pass"])
    df = pd.read_csv(tw, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["gene_symbol", f"{arm}_n_med", f"{arm}_best_pval", f"{arm}_best_med", f"{arm}_pass"])
    rows = []
    for gene, sub in df.groupby("gene_symbol"):
        sub = sub.sort_values("pval_indirect")
        best = sub.iloc[0]
        rows.append(
            {
                "gene_symbol": gene,
                f"{arm}_n_med": int(len(sub)),
                f"{arm}_best_pval": float(best["pval_indirect"]),
                f"{arm}_best_med": str(best["mediator_id"]),
                f"{arm}_best_beta": float(best["beta_indirect"]),
                f"{arm}_pass": bool(best["pval_indirect"] < 0.05),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", type=Path, default=DEFAULT_BASE)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    cand = pd.read_csv(DEFAULT_CAND, sep="\t")[
        ["gene_symbol", "gene_id", "module", "evidence_tier", "screen_priority", "cross_pheno"]
    ]
    met = summarize_arm(args.base / "A_metabolite", "met")
    vasc = summarize_arm(args.base / "C_vascular", "vasc")
    out = cand.merge(met, on="gene_symbol", how="left").merge(vasc, on="gene_symbol", how="left")

    if DEFAULT_BULK.is_file():
        bulk = pd.read_csv(DEFAULT_BULK, sep="\t")[
            [c for c in ["gene_symbol", "wgcna_module", "bulk_role", "ppi_degree"] if c in pd.read_csv(DEFAULT_BULK, sep="\t", nrows=0).columns]
        ]
        # re-read properly
        bulk = pd.read_csv(DEFAULT_BULK, sep="\t")
        cols = [c for c in ["gene_symbol", "wgcna_module", "bulk_role", "ppi_degree"] if c in bulk.columns]
        out = out.merge(bulk[cols], on="gene_symbol", how="left")

    roles = []
    for r in out.itertuples(index=False):
        met_p = getattr(r, "met_pass", False)
        vasc_p = getattr(r, "vasc_pass", False)
        met_p = bool(met_p) if pd.notna(met_p) else False
        vasc_p = bool(vasc_p) if pd.notna(vasc_p) else False
        if met_p and vasc_p:
            roles.append("Indirect_mixed_met_vasc")
        elif met_p:
            roles.append("Indirect_via_metabolite")
        elif vasc_p:
            roles.append("Indirect_via_vascular")
        else:
            # unresolved mediation (may still be direct from prior MR/SMR)
            roles.append("Unresolved_or_direct_preferred")
    out["mediation_role"] = roles
    out.to_csv(args.outdir / "MIGRAINE.mediation_gene_roles.tsv", sep="\t", index=False)

    readme = """# 18_mediation_MR / integration

Gene-level mediation roles from metabolite (A) + vascular (C) two-step MR.

- `MIGRAINE.mediation_gene_roles.tsv` — main
- Roles are **indirect** flags only; combine with Step3/4 for Direct vs Indirect narrative.
"""
    (args.outdir / "README.md").write_text(readme)
    (args.base / "README.md").write_text(
        "# 18_mediation_MR — Step5 extra causal mediation\n\n"
        "- `A_metabolite/` met-d → MIGRAINE + gene→met two-step\n"
        "- `C_vascular/` BP/CAD mediation\n"
        "- `B_protein/` deferred\n"
        "- `integration/MIGRAINE.mediation_gene_roles.tsv` ← main\n"
        "Requires OpenGWAS JWT (`.opengwas_jwt` or `OPENGWAS_JWT`).\n"
    )
    print("Wrote", args.outdir)


if __name__ == "__main__":
    main()
