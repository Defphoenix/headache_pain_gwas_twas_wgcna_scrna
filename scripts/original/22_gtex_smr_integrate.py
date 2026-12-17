#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate GTEx SMR+HEIDI results (layered, no row drops)."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "data/08_results/14_GTEx_vascular_blood/smr_besd"
DEFAULT_PAIRS = DEFAULT_OUT / "pairs.tsv"
DEFAULT_BY = DEFAULT_OUT / "by_pair"

P_SMR_STRICT = 0.05
P_HEIDI_PASS = 0.05


def layer_row(p_smr, p_heidi, has_heidi: bool) -> str:
    if p_smr is None:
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    pairs_path = args.out_dir / "pairs.tsv"
    if not pairs_path.is_file():
        pairs_path = args.out_dir / "inputs/pairs.tsv"
    pairs = list(csv.DictReader(pairs_path.open(), delimiter="\t"))
    by = args.out_dir / "by_pair"

    rows = []
    for p in pairs:
        sym, tissue = p["gene_symbol"], p["tissue"]
        tag = f"{sym}__{tissue}"
        smr_path = by / f"{tag}.smr"
        prep = p.get("status", "")
        base = {
            "gene_symbol": sym,
            "gene_id": p["gene_id"],
            "tissue": tissue,
            "chr": p["chr"],
            "prep_status": prep,
            "n_eqtl_snps_ldref": p.get("n_eqtl_snps_ldref", ""),
        }
        # besd path writes status ok/empty_smr/fail; qfile path uses ready
        if prep not in ("ready", "ok") or not smr_path.is_file():
            rows.append(
                {
                    **base,
                    "status": prep if prep not in ("ready", "ok") else "no_smr_output",
                    "b_SMR": "",
                    "se_SMR": "",
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "nsnp_HEIDI": "",
                    "smr_layer": "not_tested" if prep in ("", "missing_besd") else "fail",
                }
            )
            continue
        df = pd.read_csv(smr_path, sep=r"\s+")
        if df.empty:
            rows.append(
                {
                    **base,
                    "status": "empty_smr",
                    "b_SMR": "",
                    "se_SMR": "",
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "nsnp_HEIDI": "",
                    "smr_layer": "fail",
                }
            )
            continue
        # pick lowest p_SMR
        if "p_SMR" in df.columns:
            df = df.sort_values("p_SMR")
        r0 = df.iloc[0]
        p_smr = r0.get("p_SMR", "")
        p_heidi = r0.get("p_HEIDI", "")
        ns = r0.get("nsnp_HEIDI", "")
        has_h = str(p_heidi) not in ("", "nan", "NA")
        rows.append(
            {
                **base,
                "status": "ok",
                "b_SMR": f"{float(r0.get('b_SMR', float('nan'))):.6g}"
                if pd.notna(r0.get("b_SMR", float("nan")))
                else "",
                "se_SMR": f"{float(r0.get('se_SMR', float('nan'))):.6g}"
                if pd.notna(r0.get("se_SMR", float("nan")))
                else "",
                "p_SMR": f"{float(p_smr):.6g}" if str(p_smr) not in ("", "nan") else "",
                "p_HEIDI": f"{float(p_heidi):.6g}" if has_h else "",
                "nsnp_HEIDI": ns,
                "smr_layer": layer_row(p_smr, p_heidi, has_h),
            }
        )

    full = args.out_dir / "MIGRAINE.gtex_smr_full.tsv"
    with full.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # by gene
    by_gene: dict[str, list] = {}
    for r in rows:
        by_gene.setdefault(r["gene_symbol"], []).append(r)
    gene_path = args.out_dir / "MIGRAINE.gtex_smr_by_gene.tsv"
    with gene_path.open("w", newline="") as f:
        gf = [
            "gene_symbol",
            "gene_id",
            "n_pairs_ok",
            "n_pass_smr_heidi",
            "n_pass_smr_any",
            "best_p_SMR",
            "best_tissue",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for sym, rs in by_gene.items():
            ok = [x for x in rs if x["status"] == "ok" and x["p_SMR"]]
            heidi = [x for x in ok if x["smr_layer"] == "pass_smr_heidi"]
            any_pass = [
                x
                for x in ok
                if x["smr_layer"] in ("pass_smr_heidi", "pass_smr_heidi_fail", "pass_smr_no_heidi")
            ]
            best = min(ok, key=lambda x: float(x["p_SMR"])) if ok else None
            w.writerow(
                {
                    "gene_symbol": sym,
                    "gene_id": rs[0]["gene_id"],
                    "n_pairs_ok": len(ok),
                    "n_pass_smr_heidi": len(heidi),
                    "n_pass_smr_any": len(any_pass),
                    "best_p_SMR": best["p_SMR"] if best else "",
                    "best_tissue": best["tissue"] if best else "",
                    "best_layer": best["smr_layer"] if best else "not_tested",
                }
            )
    print(f"Wrote {full} and {gene_path}")


if __name__ == "__main__":
    main()
