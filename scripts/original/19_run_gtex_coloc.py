#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Supplement A: classic coloc.abf for 34 genes × GTEx artery/blood tissues."""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# reuse coloc helpers from Step3a
_SPEC = importlib.util.spec_from_file_location(
    "coloc11", ROOT / "scripts/11_run_coloc.py"
)
coloc11 = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(coloc11)

DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/14_GTEx_vascular_blood/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/14_GTEx_vascular_blood/MIGRAINE.gene_tissue_long.tsv"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/14_GTEx_vascular_blood/coloc"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--pair-dir", type=Path, default=DEFAULT_PAIR)
    ap.add_argument("--long-table", type=Path, default=DEFAULT_LONG)
    ap.add_argument("--gwas", type=Path, default=DEFAULT_GWAS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    # monkey-patch cell_type → tissue by rewriting long table column alias
    import csv
    import math
    import time

    import pandas as pd

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "by_pair").mkdir(exist_ok=True)

    cands = list(csv.DictReader(args.candidates.open(), delimiter="\t"))
    long_rows = list(csv.DictReader(args.long_table.open(), delimiter="\t"))
    pairs_meta = [
        (
            r["gene_symbol"],
            r["gene_id"],
            r["tissue"],
            int(r["has_usable_eqtl"]),
        )
        for r in long_rows
    ]

    needed = coloc11.collect_needed_snps(args.pair_dir)
    gwas = coloc11.load_gwas_subset(args.gwas, needed)

    full_rows = []
    for sym, gid, tissue, usable in pairs_meta:
        pair_name = f"{sym}__{tissue}"
        eqtl_path = args.pair_dir / pair_name / "eqtl.cis.tsv.gz"
        base = {
            "gene_symbol": sym,
            "gene_id": gid,
            "tissue": tissue,
            "has_usable_eqtl": usable,
        }
        if usable != 1 or not eqtl_path.is_file():
            row = {
                **base,
                "status": "no_GTEx_eqtl",
                "nsnps": 0,
                "PP.H0.abf": "",
                "PP.H1.abf": "",
                "PP.H2.abf": "",
                "PP.H3.abf": "",
                "PP.H4.abf": "",
                "n_flip": "",
                "n_allele_mismatch": "",
                "coloc_layer": "not_tested",
            }
            full_rows.append(row)
            continue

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
            "n_flip": res.get("n_flip", ""),
            "n_allele_mismatch": res.get("n_allele_mismatch", ""),
            "coloc_layer": coloc11.layer_pp(pp4 if isinstance(pp4, float) else None),
        }
        full_rows.append(row)
        outp = args.out_dir / "by_pair" / f"{pair_name}.coloc.tsv"
        with outp.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})

        if len(full_rows) % 20 == 0:
            print(f"  processed {len(full_rows)} / {len(pairs_meta)}")

    fields = list(full_rows[0].keys())
    full_path = args.out_dir / "MIGRAINE.gtex_coloc_full.tsv"
    with full_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in full_rows:
            for k in ("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"):
                if isinstance(r[k], float):
                    r[k] = f"{r[k]:.6g}"
            w.writerow(r)

    gene_path = args.out_dir / "MIGRAINE.gtex_coloc_by_gene.tsv"
    by_gene: dict[str, list] = {}
    for r in full_rows:
        by_gene.setdefault(r["gene_symbol"], []).append(r)
    with gene_path.open("w", newline="") as f:
        gf = [
            "gene_symbol",
            "gene_id",
            "n_pairs_tested",
            "n_pass_strict",
            "n_pass_suggestive",
            "max_PPH4",
            "best_tissue",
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
                    "gene_symbol": sym,
                    "gene_id": c["gene_id"],
                    "n_pairs_tested": len(tested),
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "max_PPH4": best["PP.H4.abf"] if best else "",
                    "best_tissue": best["tissue"] if best else "",
                    "best_layer": best["coloc_layer"] if best else "not_tested",
                }
            )

    n_ok = sum(1 for r in full_rows if r["status"] == "ok")
    n_s = sum(1 for r in full_rows if r["coloc_layer"] == "pass_strict")
    n_g = sum(1 for r in full_rows if r["coloc_layer"] == "pass_suggestive")
    (args.out_dir / "README.md").write_text(
        f"""# GTEx coloc.abf (Supplement A)

- Genes: 34; tissues: Artery_Aorta/Coronary/Tibial + Whole_Blood
- Method: same as Step3a (Wakefield ABF)
- ok={n_ok} strict={n_s} suggestive={n_g}
- Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Wrote {full_path} ok={n_ok} strict={n_s} sug={n_g} ({time.time()-t0:.1f}s)")
    _ = pd, math  # silence linters if unused


if __name__ == "__main__":
    main()
