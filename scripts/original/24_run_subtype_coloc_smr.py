#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Supplement C: MO/MA coloc.abf + SMR prep against Bryois (34 genes).

Reuses Step3a coloc helpers and Step4 SMR input layout, swapping GWAS to
MO/MA FinnGen standards. Outputs under 08_results/16_subtype_MO_MA/.
"""
from __future__ import annotations
import os

import argparse
import csv
import importlib.util
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
PY = os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniconda3/envs/gfh01/bin/python")

DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_OUT = ROOT / "data/08_results/16_subtype_MO_MA"
GWAS = {
    "MO": ROOT / "data/08_results/00_GWAS_QC/MO.standard.tsv.gz",
    "MA": ROOT / "data/08_results/00_GWAS_QC/MA.standard.tsv.gz",
}

_SPEC = importlib.util.spec_from_file_location("coloc11", ROOT / "scripts/11_run_coloc.py")
coloc11 = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(coloc11)


def run_coloc_for_pheno(pheno: str, out_dir: Path) -> None:
    gwas_path = GWAS[pheno]
    pair_dir = DEFAULT_PAIR
    long_table = DEFAULT_LONG
    cand = DEFAULT_CAND
    coloc_out = out_dir / pheno / "coloc"
    coloc_out.mkdir(parents=True, exist_ok=True)
    (coloc_out / "by_pair").mkdir(exist_ok=True)

    cands = list(csv.DictReader(cand.open(), delimiter="\t"))
    long_rows = list(csv.DictReader(long_table.open(), delimiter="\t"))
    pairs_meta = [
        (r["gene_symbol"], r["gene_id"], r["cell_type"], int(r["has_usable_eqtl"]))
        for r in long_rows
    ]
    needed = coloc11.collect_needed_snps(pair_dir)
    gwas = coloc11.load_gwas_subset(gwas_path, needed)

    full_rows = []
    for sym, gid, cell, usable in pairs_meta:
        pair_name = f"{sym}__{cell}"
        eqtl_path = pair_dir / pair_name / "eqtl.cis.tsv.gz"
        base = {
            "phenotype": pheno,
            "gene_symbol": sym,
            "gene_id": gid,
            "cell_type": cell,
            "has_usable_eqtl": usable,
        }
        if usable != 1 or not eqtl_path.is_file():
            row = {
                **base,
                "status": "no_Bryois_eqtl",
                "nsnps": 0,
                "PP.H0.abf": "",
                "PP.H1.abf": "",
                "PP.H2.abf": "",
                "PP.H3.abf": "",
                "PP.H4.abf": "",
                "coloc_layer": "not_tested",
            }
        else:
            res = coloc11.run_coloc_pair(eqtl_path, gwas)
            pp4 = res.get("PP.H4.abf")
            row = {
                **base,
                "status": res.get("status", ""),
                "nsnps": res.get("nsnps", 0),
                "PP.H0.abf": res.get("PP.H0.abf", ""),
                "PP.H1.abf": res.get("PP.H1.abf", ""),
                "PP.H2.abf": res.get("PP.H2.abf", ""),
                "PP.H3.abf": res.get("PP.H3.abf", ""),
                "PP.H4.abf": res.get("PP.H4.abf", ""),
                "coloc_layer": coloc11.layer_pp(pp4 if isinstance(pp4, float) else None),
            }
        full_rows.append(row)

    full_path = coloc_out / f"{pheno}.coloc_full.tsv"
    with full_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(full_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in full_rows:
            for k in ("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"):
                if isinstance(r.get(k), float):
                    r[k] = f"{r[k]:.6g}"
            w.writerow(r)

    # by gene
    by_gene: dict[str, list] = {}
    for r in full_rows:
        by_gene.setdefault(r["gene_symbol"], []).append(r)
    with (coloc_out / f"{pheno}.coloc_by_gene.tsv").open("w", newline="") as f:
        gf = [
            "phenotype",
            "gene_symbol",
            "gene_id",
            "n_pairs_tested",
            "n_pass_strict",
            "n_pass_suggestive",
            "max_PPH4",
            "best_cell",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for c in cands:
            sym = c["gene_symbol"]
            rows = by_gene.get(sym, [])
            tested = [x for x in rows if x["status"] == "ok"]
            strict = [x for x in tested if x["coloc_layer"] == "pass_strict"]
            sug = [x for x in tested if x["coloc_layer"] in ("pass_strict", "pass_suggestive")]
            best = max(tested, key=lambda x: float(x["PP.H4.abf"])) if tested else None
            w.writerow(
                {
                    "phenotype": pheno,
                    "gene_symbol": sym,
                    "gene_id": c["gene_id"],
                    "n_pairs_tested": len(tested),
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "max_PPH4": best["PP.H4.abf"] if best else "",
                    "best_cell": best["cell_type"] if best else "",
                    "best_layer": best["coloc_layer"] if best else "not_tested",
                }
            )
    n_ok = sum(1 for r in full_rows if r["status"] == "ok")
    n_s = sum(1 for r in full_rows if r["coloc_layer"] == "pass_strict")
    print(f"[{pheno}] coloc ok={n_ok} strict={n_s} → {full_path}")


def prep_smr_for_pheno(pheno: str, out_dir: Path) -> None:
    """Call 15_prep_smr_inputs logic via subprocess with env overrides — or inline copy.

    Simplest robust path: temporarily point defaults by invoking a small wrapper
    that imports and monkeypatches module paths.
    """
    import pandas as pd

    from pathlib import Path as P

    # Import prep module
    spec = importlib.util.spec_from_file_location("prep15", ROOT / "scripts/15_prep_smr_inputs.py")
    prep = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(prep)

    smr_out = out_dir / pheno / "smr"
    # monkeypatch module-level paths
    prep.DEFAULT_GWAS = GWAS[pheno]
    prep.DEFAULT_OUT = smr_out
    # run main with argparse override
    import sys

    sys.argv = ["15_prep_smr_inputs.py", "--out-dir", str(smr_out)]
    prep.main()
    # rename gwas.ma
    ma = smr_out / "inputs" / "MIGRAINE.gwas.ma"
    if ma.is_file():
        ma.rename(smr_out / "inputs" / f"{pheno}.gwas.ma")
    print(f"[{pheno}] SMR inputs → {smr_out / 'inputs'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--phenos", nargs="+", default=["MO", "MA"])
    ap.add_argument("--skip-coloc", action="store_true")
    ap.add_argument("--skip-smr-prep", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for pheno in args.phenos:
        if not GWAS[pheno].is_file():
            raise SystemExit(f"Missing GWAS: {GWAS[pheno]}")
        if not args.skip_coloc:
            run_coloc_for_pheno(pheno, args.out_dir)
        if not args.skip_smr_prep:
            prep_smr_for_pheno(pheno, args.out_dir)

    (args.out_dir / "README.md").write_text(
        f"""# 16_subtype_MO_MA — subtype coloc + SMR (Supplement C)

- Phenotypes: {', '.join(args.phenos)}
- eQTL: Bryois 8 cells (same as MIGRAINE Step3/4)
- Genes: 34 TWAS candidates; layered thresholds; no row drops
- Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Done subtype coloc/SMR-prep ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
