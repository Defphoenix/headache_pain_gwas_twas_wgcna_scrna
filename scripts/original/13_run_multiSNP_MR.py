#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step3c: cis-eQTL → migraine multi-SNP / Wald MR (distance clumping).

Primary clump: 250 kb (lenient). Sensitivity flag if also survives 1000 kb.
No rows dropped; layers label support.
"""
from __future__ import annotations

import argparse
import os
import csv
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/11_multiSNP_MR"

EQTL_P_IV = 1e-4  # lenient IV threshold
CLUMP_KB = 250
CLUMP_KB_STRICT = 1000


def alleles_match_flip(ea1, nea1, ea2, nea2):
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    if ea1 in comp and ea2 in comp:
        if comp.get(ea1) == ea2 and comp.get(nea1) == nea2:
            return 1
        if comp.get(ea1) == nea2 and comp.get(nea1) == ea2:
            return -1
    return None


def collect_needed_snps(pair_dir: Path, pmax: float) -> set[str]:
    needed = set()
    for d in pair_dir.iterdir():
        if not d.is_dir():
            continue
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        eq = pd.read_csv(fp, sep="\t", compression="gzip", usecols=["snp", "pval"])
        needed.update(eq.loc[eq["pval"] < pmax, "snp"].astype(str))
    return needed


def load_gwas(gwas_path: Path, needed: set[str]) -> dict:
    out = {}
    if not needed:
        return out
    print(f"Scanning GWAS for {len(needed):,} candidate IV SNPs …")
    for chunk in pd.read_csv(
        gwas_path,
        sep="\t",
        compression="gzip",
        usecols=["SNP", "EA", "NEA", "BETA", "SE", "P", "BP"],
        chunksize=400_000,
        dtype={"SNP": str},
    ):
        sub = chunk[chunk["SNP"].isin(needed)]
        for r in sub.itertuples(index=False):
            if r.SNP in out:
                continue
            out[r.SNP] = (float(r.BETA), float(r.SE), float(r.P), str(r.EA), str(r.NEA), int(r.BP))
    print(f"  matched: {len(out):,}")
    return out


def distance_clump(snps: list[dict], kb: int) -> list[dict]:
    """snps already sorted by eQTL p ascending; each has bp."""
    keep = []
    for s in snps:
        if all(abs(s["bp"] - k["bp"]) >= kb * 1000 for k in keep):
            keep.append(s)
    return keep


def ivw(betas_exp, ses_exp, betas_out, ses_out):
    """IVW fixed-effect on Wald ratios."""
    # Wald
    wald = betas_out / betas_exp
    # delta-method se
    se_w = np.sqrt((ses_out / betas_exp) ** 2 + (betas_out * ses_exp / betas_exp**2) ** 2)
    w = 1.0 / se_w**2
    if np.sum(w) <= 0:
        return None
    b = float(np.sum(w * wald) / np.sum(w))
    se = float(math.sqrt(1.0 / np.sum(w)))
    z = b / se if se > 0 else 0.0
    # two-sided normal p
    from math import erfc

    p = float(erfc(abs(z) / math.sqrt(2.0)))
    return {"b": b, "se": se, "z": z, "p": p, "n_iv": len(wald)}


def run_mr(eqtl_path: Path, gwas: dict) -> dict:
    eq = pd.read_csv(eqtl_path, sep="\t", compression="gzip")
    eq = eq[eq["pval"] < EQTL_P_IV].copy()
    if eq.empty:
        return {"status": "no_iv_pass_p", "n_iv": 0, "mr_layer": "not_tested"}

    cands = []
    for r in eq.sort_values("pval").itertuples(index=False):
        if r.snp not in gwas:
            continue
        gb, gse, gp, gea, gnea, gbp = gwas[r.snp]
        eb = float(r.beta)
        ese = float(r.se) if str(r.se) != "" else float("nan")
        if not np.isfinite(ese) or ese <= 0 or abs(eb) < 1e-12 or gse <= 0:
            continue
        ea = str(getattr(r, "effect_allele", "") or "")
        oa = str(getattr(r, "other_allele", "") or "")
        if ea and oa:
            sign = alleles_match_flip(gea, gnea, ea, oa)
            if sign is None:
                continue
            if sign < 0:
                eb = -eb
        # position
        bp = gbp
        hg = str(getattr(r, "snp_hg38", "") or "")
        if ":" in hg:
            try:
                bp = int(hg.split(":")[1])
            except ValueError:
                pass
        cands.append(
            {
                "snp": r.snp,
                "bp": bp,
                "beta_e": eb,
                "se_e": ese,
                "p_e": float(r.pval),
                "beta_g": gb,
                "se_g": gse,
            }
        )

    if not cands:
        return {"status": "no_iv_in_gwas", "n_iv": 0, "mr_layer": "not_tested"}

    cands = sorted(cands, key=lambda x: x["p_e"])
    iv_pri = distance_clump(cands, CLUMP_KB)
    iv_str = distance_clump(cands, CLUMP_KB_STRICT)

    def pack(ivs, tag):
        be = np.array([x["beta_e"] for x in ivs])
        se = np.array([x["se_e"] for x in ivs])
        bg = np.array([x["beta_g"] for x in ivs])
        sg = np.array([x["se_g"] for x in ivs])
        res = ivw(be, se, bg, sg)
        if res is None:
            return {}
        return {
            f"{tag}_b": f"{res['b']:.6g}",
            f"{tag}_se": f"{res['se']:.6g}",
            f"{tag}_p": f"{res['p']:.6g}",
            f"{tag}_n_iv": res["n_iv"],
            f"{tag}_snps": ",".join(x["snp"] for x in ivs[:10]),
        }

    out = {"status": "ok", **pack(iv_pri, "primary"), **pack(iv_str, "strict_clump")}
    # layer on primary
    p = float(out.get("primary_p", "nan"))
    n_iv = int(out.get("primary_n_iv", 0))
    if not math.isfinite(p):
        out["mr_layer"] = "not_tested"
    elif p < 0.05 and n_iv >= 2:
        out["mr_layer"] = "pass_strict"
    elif p < 0.05 and n_iv >= 1:
        out["mr_layer"] = "pass_suggestive"
    else:
        out["mr_layer"] = "fail"
    out["n_iv"] = n_iv
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--pair-dir", type=Path, default=DEFAULT_PAIR)
    ap.add_argument("--long-table", type=Path, default=DEFAULT_LONG)
    ap.add_argument("--gwas", type=Path, default=DEFAULT_GWAS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "by_pair").mkdir(exist_ok=True)
    (args.out_dir / "instruments").mkdir(exist_ok=True)

    cands = list(csv.DictReader(args.candidates.open(), delimiter="\t"))
    long_rows = list(csv.DictReader(args.long_table.open(), delimiter="\t"))

    needed = collect_needed_snps(args.pair_dir, EQTL_P_IV)
    gwas = load_gwas(args.gwas, needed)

    rows = []
    for r in long_rows:
        sym, gid, cell = r["gene_symbol"], r["gene_id"], r["cell_type"]
        usable = int(r["has_usable_eqtl"])
        base = {"gene_symbol": sym, "gene_id": gid, "cell_type": cell, "has_usable_eqtl": usable}
        eqtl_path = args.pair_dir / f"{sym}__{cell}" / "eqtl.cis.tsv.gz"
        if usable != 1 or not eqtl_path.is_file():
            rows.append(
                {
                    **base,
                    "status": "no_Bryois_eqtl",
                    "n_iv": 0,
                    "primary_b": "",
                    "primary_se": "",
                    "primary_p": "",
                    "primary_n_iv": "",
                    "primary_snps": "",
                    "strict_clump_b": "",
                    "strict_clump_se": "",
                    "strict_clump_p": "",
                    "strict_clump_n_iv": "",
                    "strict_clump_snps": "",
                    "mr_layer": "not_tested",
                }
            )
            continue
        mr = run_mr(eqtl_path, gwas)
        row = {
            **base,
            "status": mr.get("status", ""),
            "n_iv": mr.get("n_iv", mr.get("primary_n_iv", 0)),
            "primary_b": mr.get("primary_b", ""),
            "primary_se": mr.get("primary_se", ""),
            "primary_p": mr.get("primary_p", ""),
            "primary_n_iv": mr.get("primary_n_iv", ""),
            "primary_snps": mr.get("primary_snps", ""),
            "strict_clump_b": mr.get("strict_clump_b", ""),
            "strict_clump_se": mr.get("strict_clump_se", ""),
            "strict_clump_p": mr.get("strict_clump_p", ""),
            "strict_clump_n_iv": mr.get("strict_clump_n_iv", ""),
            "strict_clump_snps": mr.get("strict_clump_snps", ""),
            "mr_layer": mr.get("mr_layer", "not_tested"),
        }
        rows.append(row)
        with (args.out_dir / "by_pair" / f"{sym}__{cell}.mr.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)

    fields = list(rows[0].keys())
    full = args.out_dir / "MIGRAINE.mr_full.tsv"
    with full.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    layered = args.out_dir / "MIGRAINE.mr_layered.tsv"
    lf = [
        "gene_symbol",
        "gene_id",
        "cell_type",
        "status",
        "primary_n_iv",
        "primary_b",
        "primary_p",
        "mr_layer",
    ]
    with layered.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=lf, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    gene_out = args.out_dir / "MIGRAINE.mr_by_gene.tsv"
    with gene_out.open("w", newline="") as f:
        gf = [
            "gene_symbol",
            "gene_id",
            "n_pass_strict",
            "n_pass_suggestive",
            "best_cell",
            "best_p",
            "best_b",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for c in cands:
            sym = c["gene_symbol"]
            rs = [x for x in rows if x["gene_symbol"] == sym]
            scored = [x for x in rs if x["mr_layer"] in ("pass_strict", "pass_suggestive", "fail")]
            strict = [x for x in scored if x["mr_layer"] == "pass_strict"]
            sug = [x for x in scored if x["mr_layer"] in ("pass_strict", "pass_suggestive")]
            best = None
            with_p = [x for x in scored if x.get("primary_p")]
            if with_p:
                best = min(with_p, key=lambda x: float(x["primary_p"]))
            w.writerow(
                {
                    "gene_symbol": sym,
                    "gene_id": c["gene_id"],
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "best_cell": best["cell_type"] if best else "",
                    "best_p": best["primary_p"] if best else "",
                    "best_b": best["primary_b"] if best else "",
                    "best_layer": best["mr_layer"] if best else "not_tested",
                }
            )

    n_s = sum(1 for r in rows if r["mr_layer"] == "pass_strict")
    n_g = sum(1 for r in rows if r["mr_layer"] == "pass_suggestive")
    (args.out_dir / "README.md").write_text(
        f"""# 11_multiSNP_MR — cis eQTL → migraine MR (Step3c)

- IV: Bryois eQTL p < {EQTL_P_IV:g}
- Primary distance clump: {CLUMP_KB} kb; sensitivity: {CLUMP_KB_STRICT} kb
- Estimator: IVW of Wald ratios (1 IV → Wald)
- `pass_strict`: primary p<0.05 and n_IV≥2
- `pass_suggestive`: primary p<0.05 and n_IV≥1

strict pairs: {n_s}; suggestive: {n_g}
Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Wrote {full} strict={n_s} suggestive={n_g} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
