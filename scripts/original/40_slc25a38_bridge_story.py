#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Bridge locus→mech with mech→MIG; build SLC25A38 story tables for paper."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/08_results/20_SLC25A38_mechanism"
MECH = BASE / "01_mech_Twosample/mech_trait_to_MIG.tsv"
LOC = BASE / "03_locus_to_mech/locus_to_mech_traits.tsv"
PHEWAS = BASE / "02_cis_PheWAS/rs3772146.phewas_five_axes.tsv"
SMR = ROOT / "data/08_results/13_SMR_HEIDI/MIGRAINE.smr_by_gene.tsv"
TMSR = ROOT / "data/08_results/11_multiSNP_MR/twosample_sensitivity/MIGRAINE.tmsr_by_gene.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", type=Path, default=BASE)
    args = ap.parse_args()
    bridge_dir = args.base / "04_twostep_bridge"
    story_dir = args.base / "05_story_tables"
    bridge_dir.mkdir(parents=True, exist_ok=True)
    story_dir.mkdir(parents=True, exist_ok=True)

    mech = pd.read_csv(MECH, sep="\t") if MECH.is_file() else pd.DataFrame()
    loc = pd.read_csv(LOC, sep="\t") if LOC.is_file() else pd.DataFrame()

    if len(mech) and len(loc):
        m = mech.rename(columns={
            "beta": "beta_m2y", "se": "se_m2y", "pval": "pval_m2y",
            "n_IV": "n_IV_m2y", "method_primary": "method_m2y",
        })
        l = loc.rename(columns={
            "beta": "beta_g2m", "se": "se_g2m", "pval": "pval_g2m",
            "n_IV": "n_IV_g2m", "method": "method_g2m", "trait": "trait_opengwas",
        })
        tw = l.merge(
            m[["mediator_id", "axis", "trait_label", "beta_m2y", "se_m2y", "pval_m2y", "n_IV_m2y", "method_m2y", "pass_p05", "fdr"]],
            on="mediator_id", how="inner",
        )
        tw["beta_indirect"] = tw["beta_g2m"] * tw["beta_m2y"]
        tw["se_indirect"] = np.sqrt((tw["beta_m2y"] * tw["se_g2m"]) ** 2 + (tw["beta_g2m"] * tw["se_m2y"]) ** 2)
        z = tw["beta_indirect"] / tw["se_indirect"].replace(0, np.nan)
        from math import erfc
        tw["pval_indirect"] = [erfc(abs(float(zz)) / np.sqrt(2)) if pd.notna(zz) else np.nan for zz in z]
        tw["bridge_support"] = (tw["pval_g2m"] < 0.05) & (tw["pval_m2y"] < 0.05)
        tw["bridge_suggestive"] = (tw["pval_indirect"] < 0.05) | (
            (tw["pval_g2m"] < 0.1) & (tw["pval_m2y"] < 0.05)
        )
        tw = tw.sort_values(["bridge_support", "pval_indirect"], ascending=[False, True])
        tw.to_csv(bridge_dir / "locus_mech_MIG_bridge.tsv", sep="\t", index=False)
    else:
        tw = pd.DataFrame()

    # story axis card
    axis_rows = []
    if len(mech):
        for axis, sub in mech.groupby("axis"):
            best = sub.sort_values("pval").iloc[0]
            n_pass = int(sub["pass_p05"].sum())
            bridge_n = 0
            bridge_best = ""
            if len(tw):
                bsub = tw[tw["axis"] == axis]
                bridge_n = int(bsub["bridge_support"].sum()) if "bridge_support" in bsub else 0
                if len(bsub):
                    bb = bsub.sort_values("pval_indirect").iloc[0]
                    bridge_best = f"{bb['mediator_id']} (p_ind={bb['pval_indirect']:.3g})"
            axis_rows.append({
                "axis": axis,
                "n_traits_tested": len(sub),
                "n_trait_to_MIG_p05": n_pass,
                "best_trait": best["trait_label"],
                "best_id": best["mediator_id"],
                "best_beta": best["beta"],
                "best_pval": best["pval"],
                "best_n_IV": best["n_IV"],
                "best_method": best["method_primary"],
                "n_locus_bridge_support": bridge_n,
                "best_bridge": bridge_best,
                "axis_verdict": (
                    "supported" if n_pass >= 1 and bridge_n >= 1 else
                    "trait_to_MIG_only" if n_pass >= 1 else
                    "locus_only" if bridge_n >= 1 else
                    "not_supported"
                ),
            })
    axis_card = pd.DataFrame(axis_rows)
    axis_card.to_csv(story_dir / "SLC25A38_axis_story_card.tsv", sep="\t", index=False)

    # gene evidence snapshot
    snap = {
        "gene_symbol": "SLC25A38",
        "gene_id": "ENSG00000144659",
        "chr": 3,
        "tss": 39383347,
        "smr_best_cell": "",
        "smr_p": np.nan,
        "smr_heidi_p": np.nan,
        "smr_topSNP": "rs3772146",
        "tmsr_layer": "",
        "n_axes_supported": int((axis_card["axis_verdict"] == "supported").sum()) if len(axis_card) else 0,
        "n_axes_trait_only": int((axis_card["axis_verdict"] == "trait_to_MIG_only").sum()) if len(axis_card) else 0,
    }
    if SMR.is_file():
        s = pd.read_csv(SMR, sep="\t")
        s = s[s["gene_symbol"] == "SLC25A38"]
        if len(s):
            r = s.iloc[0]
            snap["smr_best_cell"] = r.get("best_cell", "")
            snap["smr_p"] = r.get("best_p_SMR", np.nan)
            snap["smr_heidi_p"] = r.get("best_p_HEIDI", np.nan)
            snap["smr_topSNP"] = r.get("best_topSNP", "rs3772146")
    if TMSR.is_file():
        t = pd.read_csv(TMSR, sep="\t")
        t = t[t["gene_symbol"] == "SLC25A38"]
        if len(t):
            snap["tmsr_layer"] = t.iloc[0].get("layer", t.iloc[0].get("best_layer", ""))

    # phewas summary
    if PHEWAS.is_file():
        pw = pd.read_csv(PHEWAS, sep="\t")
        snap["cis_phewas_five_axis_hits"] = len(pw)
        snap["cis_phewas_axes"] = ",".join(sorted(pw["axis_hint"].unique())) if "axis_hint" in pw.columns else ""
    else:
        snap["cis_phewas_five_axis_hits"] = 0
        snap["cis_phewas_axes"] = ""

    pd.DataFrame([snap]).to_csv(story_dir / "SLC25A38_evidence_snapshot.tsv", sep="\t", index=False)

    # paper-facing narrative bullets as tsv
    bullets = []
    if len(axis_card):
        for r in axis_card.itertuples(index=False):
            bullets.append({
                "section": "mechanism_axis",
                "axis": r.axis,
                "verdict": r.axis_verdict,
                "one_liner": (
                    f"{r.axis}: trait→MIG best={r.best_trait} ({r.best_id}) "
                    f"beta={r.best_beta:.4g} p={r.best_pval:.3g} nIV={r.best_n_IV}; "
                    f"locus-bridge supports={r.n_locus_bridge_support}"
                ),
            })
    bullets.append({
        "section": "gene_anchor",
        "axis": "SMR",
        "verdict": "primary",
        "one_liner": (
            f"SLC25A38 SMR+HEIDI Exc topSNP={snap['smr_topSNP']} "
            f"p_SMR={snap['smr_p']} p_HEIDI={snap['smr_heidi_p']}; "
            "gene-level Twosample limited by single IV — mechanism Twosample is the multi-IV layer."
        ),
    })
    pd.DataFrame(bullets).to_csv(story_dir / "SLC25A38_narrative_bullets.tsv", sep="\t", index=False)

    readme = """# 20_SLC25A38_mechanism — innovation pack

Approach 1: five biological axes (trait → FinnGen MIG Twosample).
Approach 3: cis-PheWAS (rs3772146) + locus → mech bridge.

## Main tables for review
- `01_mech_Twosample/mech_trait_to_MIG.tsv`
- `01_mech_Twosample/by_axis_summary.tsv`
- `02_cis_PheWAS/rs3772146.phewas_five_axes.tsv` (if any)
- `03_locus_to_mech/locus_to_mech_traits.tsv`
- `04_twostep_bridge/locus_mech_MIG_bridge.tsv`
- `05_story_tables/SLC25A38_axis_story_card.tsv` ← start here
- `05_story_tables/SLC25A38_evidence_snapshot.tsv`
- `05_story_tables/SLC25A38_narrative_bullets.tsv`
"""
    (args.base / "README.md").write_text(readme)
    (bridge_dir / "README.md").write_text("Two-step product: locus→mech × mech→MIG.\n")
    (story_dir / "README.md").write_text("Paper-facing SLC25A38 story tables.\n")
    print("Wrote story tables →", story_dir)
    if len(axis_card):
        print(axis_card.to_string(index=False))


if __name__ == "__main__":
    main()
