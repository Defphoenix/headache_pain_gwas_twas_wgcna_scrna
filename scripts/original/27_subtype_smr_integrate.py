#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate MO/MA SMR+HEIDI results into layered tables."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/08_results/16_subtype_MO_MA"
P_SMR_STRICT = 0.05
P_HEIDI_PASS = 0.05


def layer_row(p_smr, p_heidi, has_heidi: bool) -> str:
    if p_smr is None or str(p_smr) in ("", "nan"):
        return "not_tested"
    try:
        ps = float(p_smr)
    except Exception:
        return "fail"
    if ps >= P_SMR_STRICT:
        return "fail"
    if has_heidi:
        try:
            ph = float(p_heidi)
        except Exception:
            return "pass_smr_no_heidi"
        if ph >= P_HEIDI_PASS:
            return "pass_smr_heidi"
        return "pass_smr_heidi_fail"
    return "pass_smr_no_heidi"


def integrate_pheno(pheno: str) -> None:
    out = BASE / pheno / "smr"
    pairs = list(csv.DictReader((out / "inputs/pairs.tsv").open(), delimiter="\t"))
    by = out / "by_pair"
    rows = []
    for p in pairs:
        sym, cell = p["gene_symbol"], p["cell_type"]
        tag = f"{sym}__{cell}"
        smr_path = by / f"{tag}.smr"
        base = {
            "phenotype": pheno,
            "gene_symbol": sym,
            "gene_id": p["gene_id"],
            "cell_type": cell,
            "chr": p["chr"],
            "prep_status": p["status"],
        }
        if p["status"] != "ready" or not smr_path.is_file():
            rows.append(
                {
                    **base,
                    "status": "no_smr_output" if p["status"] == "ready" else p["status"],
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "smr_layer": "not_tested",
                }
            )
            continue
        df = pd.read_csv(smr_path, sep=r"\s+")
        if df.empty:
            rows.append(
                {
                    **base,
                    "status": "empty_smr",
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "smr_layer": "fail",
                }
            )
            continue
        if "p_SMR" in df.columns:
            df = df.sort_values("p_SMR")
        r0 = df.iloc[0]
        p_smr = r0.get("p_SMR", "")
        p_heidi = r0.get("p_HEIDI", "")
        has_h = str(p_heidi) not in ("", "nan", "NA")
        rows.append(
            {
                **base,
                "status": "ok",
                "p_SMR": f"{float(p_smr):.6g}" if str(p_smr) not in ("", "nan") else "",
                "p_HEIDI": f"{float(p_heidi):.6g}" if has_h else "",
                "smr_layer": layer_row(p_smr, p_heidi, has_h),
            }
        )

    full = out / f"{pheno}.smr_full.tsv"
    with full.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    by_gene: dict[str, list] = {}
    for r in rows:
        by_gene.setdefault(r["gene_symbol"], []).append(r)
    gene_path = out / f"{pheno}.smr_by_gene.tsv"
    with gene_path.open("w", newline="") as f:
        gf = [
            "phenotype",
            "gene_symbol",
            "gene_id",
            "n_pairs_ok",
            "n_pass_smr_heidi",
            "best_p_SMR",
            "best_cell",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for sym, rs in by_gene.items():
            ok = [x for x in rs if x["status"] == "ok" and x["p_SMR"]]
            heidi = [x for x in ok if x["smr_layer"] == "pass_smr_heidi"]
            best = min(ok, key=lambda x: float(x["p_SMR"])) if ok else None
            w.writerow(
                {
                    "phenotype": pheno,
                    "gene_symbol": sym,
                    "gene_id": rs[0]["gene_id"],
                    "n_pairs_ok": len(ok),
                    "n_pass_smr_heidi": len(heidi),
                    "best_p_SMR": best["p_SMR"] if best else "",
                    "best_cell": best["cell_type"] if best else "",
                    "best_layer": best["smr_layer"] if best else "not_tested",
                }
            )
    print(f"[{pheno}] wrote {full.name} / {gene_path.name}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phenos", nargs="+", default=["MO", "MA"])
    args = ap.parse_args()
    for ph in args.phenos:
        integrate_pheno(ph)


if __name__ == "__main__":
    main()
