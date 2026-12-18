#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Integrate SMR+HEIDI results; layered accept matrix for all 34 genes (no drops)."""
from __future__ import annotations

import argparse
import os
import csv
import math
from collections import Counter
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIRS = ROOT / "data/08_results/13_SMR_HEIDI/inputs/pairs.tsv"
DEFAULT_BY = ROOT / "data/08_results/13_SMR_HEIDI/by_pair"
DEFAULT_STEP3 = ROOT / "data/08_results/12_step3_integration/MIGRAINE.step3_gene_summary.tsv"
DEFAULT_OUT = ROOT / "data/08_results/13_SMR_HEIDI"

CORE8 = {
    "SLC25A38",
    "BCAR1",
    "CFDP1",
    "ILRUN",
    "STAT6",
    "REEP3",
    "PHACTR1",
    "POLR3H",
}

# nominal SMR p (lenient); HEIDI pass = p > 0.05
PSMR_SUG = 0.05
PSMR_STRICT = 0.05 / 132  # rough Bonferroni on usable pairs
PHEIDI_PASS = 0.05


def yn(x: bool) -> str:
    return "1" if x else "0"


def parse_smr_file(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    rows = []
    with path.open() as f:
        header = f.readline().rstrip("\n").split()
        for line in f:
            parts = line.rstrip("\n").split()
            if len(parts) < len(header):
                continue
            d = dict(zip(header, parts))
            rows.append(d)
    return rows


def ffloat(x, default=float("nan")):
    try:
        return float(x)
    except Exception:
        return default


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    cands = list(csv.DictReader(DEFAULT_CAND.open(), delimiter="\t"))
    pairs = list(csv.DictReader(DEFAULT_PAIRS.open(), delimiter="\t"))
    step3 = {}
    if DEFAULT_STEP3.is_file():
        step3 = {
            r["gene_symbol"]: r
            for r in csv.DictReader(DEFAULT_STEP3.open(), delimiter="\t")
        }

    full_rows = []
    for p in pairs:
        sym = p["gene_symbol"]
        cell = p["cell_type"]
        tag = f"{sym}__{cell}"
        smr_path = DEFAULT_BY / f"{tag}.smr"
        base = {
            "gene_symbol": sym,
            "gene_id": p["gene_id"],
            "cell_type": cell,
            "chr": p.get("chr", ""),
            "brain_core8": p.get("brain_core8", int(sym in CORE8)),
            "prep_status": p.get("status", ""),
            "n_eqtl_snps_ldref": p.get("n_eqtl_snps_ldref", ""),
        }
        if p.get("status") != "ready":
            full_rows.append(
                {
                    **base,
                    "smr_status": "not_tested",
                    "topSNP": "",
                    "b_SMR": "",
                    "se_SMR": "",
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "nsnp_HEIDI": "",
                    "smr_layer": "not_tested",
                }
            )
            continue

        recs = parse_smr_file(smr_path)
        if not recs:
            full_rows.append(
                {
                    **base,
                    "smr_status": "no_smr_output",
                    "topSNP": "",
                    "b_SMR": "",
                    "se_SMR": "",
                    "p_SMR": "",
                    "p_HEIDI": "",
                    "nsnp_HEIDI": "",
                    "smr_layer": "fail",
                }
            )
            continue

        # pick best by p_SMR
        def pkey(d):
            return ffloat(d.get("p_SMR", d.get("p_SMR".lower(), "nan")))

        # column names in SMR output: p_SMR, p_HEIDI, b_SMR, se_SMR, topSNP, nsnp_HEIDI
        best = min(recs, key=lambda d: ffloat(d.get("p_SMR", "nan"), 1.0))
        p_smr = ffloat(best.get("p_SMR", "nan"))
        p_heidi = ffloat(best.get("p_HEIDI", "nan"))
        if math.isnan(p_smr):
            layer = "fail"
        elif p_smr < PSMR_STRICT and (math.isnan(p_heidi) or p_heidi > PHEIDI_PASS):
            layer = "pass_strict"
        elif p_smr < PSMR_SUG and (math.isnan(p_heidi) or p_heidi > PHEIDI_PASS):
            layer = "pass_suggestive"
        elif p_smr < PSMR_SUG and (not math.isnan(p_heidi) and p_heidi <= PHEIDI_PASS):
            layer = "smr_sig_heidi_fail"
        else:
            layer = "fail"

        full_rows.append(
            {
                **base,
                "smr_status": "ok",
                "topSNP": best.get("topSNP", best.get("topSNP", "")),
                "b_SMR": best.get("b_SMR", ""),
                "se_SMR": best.get("se_SMR", ""),
                "p_SMR": best.get("p_SMR", ""),
                "p_HEIDI": best.get("p_HEIDI", ""),
                "nsnp_HEIDI": best.get("nsnp_HEIDI", ""),
                "smr_layer": layer,
            }
        )

    # write full + layered
    full_path = args.out_dir / "MIGRAINE.smr_full.tsv"
    with full_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(full_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(full_rows)

    layer_path = args.out_dir / "MIGRAINE.smr_layered.tsv"
    lf = [
        "gene_symbol",
        "gene_id",
        "cell_type",
        "brain_core8",
        "smr_status",
        "p_SMR",
        "p_HEIDI",
        "nsnp_HEIDI",
        "topSNP",
        "smr_layer",
    ]
    with layer_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=lf, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in full_rows:
            w.writerow(r)

    # by gene + accept matrix
    gene_rows = []
    accept_rows = []
    for c in cands:
        sym = c["gene_symbol"]
        rs = [x for x in full_rows if x["gene_symbol"] == sym]
        tested = [x for x in rs if x["smr_status"] == "ok"]
        strict = [x for x in tested if x["smr_layer"] == "pass_strict"]
        sug = [x for x in tested if x["smr_layer"] in ("pass_strict", "pass_suggestive")]
        heidi_fail = [x for x in tested if x["smr_layer"] == "smr_sig_heidi_fail"]
        best = None
        if tested:
            best = min(tested, key=lambda x: ffloat(x["p_SMR"], 1.0))

        S0 = True
        S1 = any(x.get("prep_status") == "ready" for x in rs)
        S2 = any(
            x["smr_status"] == "ok" and ffloat(x["p_SMR"]) < PSMR_SUG for x in tested
        )
        S3 = any(
            x["smr_status"] == "ok"
            and ffloat(x["p_SMR"]) < PSMR_SUG
            and (ffloat(x["p_HEIDI"]) != ffloat(x["p_HEIDI"]) or ffloat(x["p_HEIDI"]) > PHEIDI_PASS)
            for x in tested
        )
        # fix S3: HEIDI pass when nan or > 0.05
        S3 = False
        for x in tested:
            ps = ffloat(x["p_SMR"])
            ph = ffloat(x["p_HEIDI"])
            if ps < PSMR_SUG and (math.isnan(ph) or ph > PHEIDI_PASS):
                S3 = True
                break
        S4 = len(strict) >= 1

        if S4:
            overall = "smr_heidi_strict"
        elif S3:
            overall = "smr_heidi_suggestive"
        elif S2:
            overall = "smr_sig_heidi_fail"
        elif S1:
            overall = "tested_ns"
        else:
            overall = "not_tested"

        s3 = step3.get(sym, {})
        gene_rows.append(
            {
                "rank_mig": c.get("rank_mig", ""),
                "gene_symbol": sym,
                "gene_id": c["gene_id"],
                "brain_core8": yn(sym in CORE8),
                "screen_priority": c.get("screen_priority", ""),
                "n_pairs_ready": sum(1 for x in rs if x.get("prep_status") == "ready"),
                "n_pairs_smr_ok": len(tested),
                "n_pass_strict": len(strict),
                "n_pass_suggestive": len(sug),
                "n_smr_sig_heidi_fail": len(heidi_fail),
                "best_cell": best["cell_type"] if best else "",
                "best_p_SMR": best["p_SMR"] if best else "",
                "best_p_HEIDI": best["p_HEIDI"] if best else "",
                "best_b_SMR": best["b_SMR"] if best else "",
                "best_topSNP": best["topSNP"] if best else "",
                "best_smr_layer": best["smr_layer"] if best else "not_tested",
                "overall_smr_tier": overall,
                "step3_overall_tier": s3.get("overall_tier", ""),
                "step3_coloc_max_PPH4": s3.get("coloc_max_PPH4", ""),
                "S0_in_panel": yn(S0),
                "S1_ready": yn(S1),
                "S2_SMR_p_lt0.05": yn(S2),
                "S3_SMR_and_HEIDI": yn(S3),
                "S4_SMR_bonf_and_HEIDI": yn(S4),
            }
        )
        accept_rows.append(
            {
                "gene_symbol": sym,
                "gene_id": c["gene_id"],
                "brain_core8": yn(sym in CORE8),
                "overall_smr_tier": overall,
                "step3_overall_tier": s3.get("overall_tier", ""),
                "S0_in_panel": yn(S0),
                "S1_ready": yn(S1),
                "S2_SMR_p_lt0.05": yn(S2),
                "S3_SMR_and_HEIDI": yn(S3),
                "S4_SMR_bonf_and_HEIDI": yn(S4),
            }
        )

    with (args.out_dir / "MIGRAINE.smr_by_gene.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gene_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(gene_rows)

    with (args.out_dir / "MIGRAINE.step4_accept_matrix.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(accept_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(accept_rows)

    # combined step3+4 summary
    with (args.out_dir / "MIGRAINE.step3_4_gene_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gene_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(gene_rows)

    tiers = Counter(r["overall_smr_tier"] for r in gene_rows)
    layers = Counter(r["smr_layer"] for r in full_rows)
    (args.out_dir / "README.md").write_text(
        f"""# 13_SMR_HEIDI — Step4 (34 genes, layered, no drops)

## Software
- SMR **1.4.3** at `software/SMR/smr`

## Thresholds
- SMR suggestive: p_SMR < 0.05 and HEIDI p > 0.05 (or NA)
- SMR strict: p_SMR < 0.05/132 and HEIDI pass
- `brain_core8` is a **narrative flag only**

## Main tables
- `MIGRAINE.smr_full.tsv` / `MIGRAINE.smr_layered.tsv`
- `MIGRAINE.smr_by_gene.tsv`
- `MIGRAINE.step4_accept_matrix.tsv`
- `MIGRAINE.step3_4_gene_summary.tsv`

## Counts
gene tiers: {dict(tiers)}
pair layers: {dict(layers)}
""",
        encoding="utf-8",
    )
    print("gene tiers:", dict(tiers))
    print("pair layers:", dict(layers))
    print(f"Wrote tables under {args.out_dir}")


if __name__ == "__main__":
    main()
