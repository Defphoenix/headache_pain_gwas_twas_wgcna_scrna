#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate supplements A/B/C into 08_results/17_supplement_integration/."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_STEP34 = ROOT / "data/08_results/13_SMR_HEIDI/MIGRAINE.step3_4_gene_summary.tsv"
DEFAULT_OUT = ROOT / "data/08_results/17_supplement_integration"

GTEX_COLOC = ROOT / "data/08_results/14_GTEx_vascular_blood/coloc/MIGRAINE.gtex_coloc_by_gene.tsv"
GTEX_SMR = ROOT / "data/08_results/14_GTEx_vascular_blood/smr_besd/MIGRAINE.gtex_smr_by_gene.tsv"
SUSIE_LD = ROOT / "data/08_results/15_coloc_susie_ld/MIGRAINE.coloc_susie_ld_by_gene.tsv"
MO_COLOC = ROOT / "data/08_results/16_subtype_MO_MA/MO/coloc/MO.coloc_by_gene.tsv"
MA_COLOC = ROOT / "data/08_results/16_subtype_MO_MA/MA/coloc/MA.coloc_by_gene.tsv"


def read_tsv(path: Path) -> pd.DataFrame | None:
    if not path.is_file():
        return None
    return pd.read_csv(path, sep="\t")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cand = pd.read_csv(DEFAULT_CAND, sep="\t")
    out = cand[
        ["gene_symbol", "gene_id", "chr", "module", "evidence_tier", "screen_priority"]
    ].copy()

    step34 = read_tsv(DEFAULT_STEP34)
    if step34 is not None:
        keep = [c for c in step34.columns if c.startswith(("best_", "n_", "max_", "any_"))]
        cols = ["gene_symbol"] + [c for c in keep if c != "gene_symbol"]
        out = out.merge(step34[cols], on="gene_symbol", how="left", suffixes=("", "_s34"))

    gtex_c = read_tsv(GTEX_COLOC)
    if gtex_c is not None:
        out = out.merge(
            gtex_c.rename(
                columns={
                    "max_PPH4": "gtex_max_PPH4",
                    "best_tissue": "gtex_coloc_best_tissue",
                    "best_layer": "gtex_coloc_layer",
                    "n_pass_strict": "gtex_coloc_n_strict",
                }
            )[
                [
                    "gene_symbol",
                    "gtex_max_PPH4",
                    "gtex_coloc_best_tissue",
                    "gtex_coloc_layer",
                    "gtex_coloc_n_strict",
                ]
            ],
            on="gene_symbol",
            how="left",
        )

    gtex_s = read_tsv(GTEX_SMR)
    if gtex_s is not None:
        out = out.merge(
            gtex_s.rename(
                columns={
                    "best_p_SMR": "gtex_best_p_SMR",
                    "best_tissue": "gtex_smr_best_tissue",
                    "best_layer": "gtex_smr_layer",
                    "n_pass_smr_heidi": "gtex_n_pass_smr_heidi",
                }
            )[
                [
                    "gene_symbol",
                    "gtex_best_p_SMR",
                    "gtex_smr_best_tissue",
                    "gtex_smr_layer",
                    "gtex_n_pass_smr_heidi",
                ]
            ],
            on="gene_symbol",
            how="left",
        )

    susie = read_tsv(SUSIE_LD)
    if susie is not None:
        out = out.merge(
            susie.rename(
                columns={
                    "max_PPH4": "susie_ld_max_PPH4",
                    "best_cell": "susie_ld_best_cell",
                    "best_layer": "susie_ld_layer",
                    "n_pass_strict": "susie_ld_n_strict",
                }
            )[
                [
                    "gene_symbol",
                    "susie_ld_max_PPH4",
                    "susie_ld_best_cell",
                    "susie_ld_layer",
                    "susie_ld_n_strict",
                ]
            ],
            on="gene_symbol",
            how="left",
        )

    for pheno, path in (("MO", MO_COLOC), ("MA", MA_COLOC)):
        df = read_tsv(path)
        if df is None:
            continue
        out = out.merge(
            df.rename(
                columns={
                    "max_PPH4": f"{pheno}_max_PPH4",
                    "best_cell": f"{pheno}_coloc_best_cell",
                    "best_layer": f"{pheno}_coloc_layer",
                    "n_pass_strict": f"{pheno}_coloc_n_strict",
                }
            )[
                [
                    "gene_symbol",
                    f"{pheno}_max_PPH4",
                    f"{pheno}_coloc_best_cell",
                    f"{pheno}_coloc_layer",
                    f"{pheno}_coloc_n_strict",
                ]
            ],
            on="gene_symbol",
            how="left",
        )

    # flags for narrative
    def flag_pass(series, tokens):
        return series.fillna("").isin(tokens).astype(int)

    if "gtex_coloc_layer" in out.columns:
        out["supp_gtex_coloc_pass"] = flag_pass(
            out["gtex_coloc_layer"], ["pass_strict", "pass_suggestive"]
        )
    if "gtex_smr_layer" in out.columns:
        out["supp_gtex_smr_pass"] = flag_pass(
            out["gtex_smr_layer"],
            ["pass_smr_heidi", "pass_smr_heidi_fail", "pass_smr_no_heidi"],
        )
    if "susie_ld_layer" in out.columns:
        out["supp_susie_ld_pass"] = flag_pass(
            out["susie_ld_layer"], ["pass_strict", "pass_suggestive"]
        )

    out_path = args.out_dir / "MIGRAINE.supplement_gene_summary.tsv"
    out.to_csv(out_path, sep="\t", index=False)

    (args.out_dir / "README.md").write_text(
        f"""# 17_supplement_integration

Merges Supplement A (GTEx coloc/SMR), B (full-LD coloc.susie), C (MO/MA coloc)
with the main Step3+4 gene summary. All 34 genes retained.

Main table: `MIGRAINE.supplement_gene_summary.tsv`
Missing input files → empty columns (run unfinished supplements first).
""",
        encoding="utf-8",
    )
    print(f"Wrote {out_path}  n={len(out)}")
    present = [p.name for p in (GTEX_COLOC, GTEX_SMR, SUSIE_LD, MO_COLOC, MA_COLOC) if p.is_file()]
    print("Present inputs:", ", ".join(present) if present else "(none yet)")


if __name__ == "__main__":
    main()
