#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step3a: classic coloc.abf for all TWAS candidates × Bryois cells.

- All 34 genes retained (pairs without Bryois → not_tested).
- Full PP.H0–H4 table written; layered labels do not drop rows.
"""
from __future__ import annotations
import os

import argparse
import csv
import gzip
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
PY = os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniconda3/envs/gfh01/bin/python")

DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/09_coloc"

# coloc priors (coloc defaults)
P1 = 1e-4
P2 = 1e-4
P12 = 1e-5
W_CC = 0.2**2
W_QUANT = 0.15**2


def logsum(x: np.ndarray) -> float:
    m = float(np.max(x))
    return m + math.log(float(np.sum(np.exp(x - m))))


def logdiff(x: float, y: float) -> float:
    """log(exp(x)-exp(y)), require x >= y."""
    if x < y:
        return -np.inf
    if np.isclose(x, y):
        return -np.inf
    m = max(x, y)
    return m + math.log(math.exp(x - m) - math.exp(y - m))


def wakefield_labf(beta: np.ndarray, se: np.ndarray, W: float) -> np.ndarray:
    V = se**2
    z2 = (beta / se) ** 2
    r = W / (V + W)
    return 0.5 * (np.log(1.0 - r) + r * z2)


def combine_abf(l1: np.ndarray, l2: np.ndarray, p1=P1, p2=P2, p12=P12) -> dict:
    """Giambartolomei / coloc::combine.abf."""
    lsum = l1 + l2
    lH0 = 0.0
    lH1 = math.log(p1) + logsum(l1)
    lH2 = math.log(p2) + logsum(l2)
    lH3 = math.log(p1) + math.log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(lsum))
    lH4 = math.log(p12) + logsum(lsum)
    all_abf = np.array([lH0, lH1, lH2, lH3, lH4], dtype=float)
    # guard non-finite
    all_abf = np.where(np.isfinite(all_abf), all_abf, -1e300)
    denom = logsum(all_abf)
    pp = np.exp(all_abf - denom)
    return {
        "PP.H0.abf": float(pp[0]),
        "PP.H1.abf": float(pp[1]),
        "PP.H2.abf": float(pp[2]),
        "PP.H3.abf": float(pp[3]),
        "PP.H4.abf": float(pp[4]),
        "nsnps": int(len(l1)),
    }


def alleles_match_flip(ea1, nea1, ea2, nea2) -> int | None:
    """Return +1 same, -1 flip, None incompatible."""
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    # ambiguous strand complements for SNPs
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    if ea1 in comp and ea2 in comp:
        if comp[ea1] == ea2 and comp[nea1] == nea2:
            return 1
        if comp[ea1] == nea2 and comp[nea1] == ea2:
            return -1
    return None


def collect_needed_snps(pair_dir: Path) -> set[str]:
    needed: set[str] = set()
    for d in pair_dir.iterdir():
        if not d.is_dir():
            continue
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        with gzip.open(fp, "rt") as f:
            next(f, None)
            for line in f:
                snp = line.split("\t", 3)[2]
                needed.add(snp)
    return needed


def load_gwas_subset(gwas_path: Path, needed: set[str]) -> dict[str, tuple]:
    """SNP -> (beta, se, p, ea, nea, chr, bp)."""
    out: dict[str, tuple] = {}
    if not needed:
        return out
    print(f"Scanning GWAS for {len(needed):,} eQTL SNPs …")
    usecols = ["CHR", "BP", "SNP", "EA", "NEA", "BETA", "SE", "P"]
    for chunk in pd.read_csv(
        gwas_path,
        sep="\t",
        compression="gzip",
        usecols=usecols,
        chunksize=400_000,
        dtype={"SNP": str, "EA": str, "NEA": str},
    ):
        sub = chunk[chunk["SNP"].isin(needed)]
        if sub.empty:
            continue
        for r in sub.itertuples(index=False):
            # CHR BP SNP EA NEA BETA SE P
            snp = r.SNP
            if snp in out:
                continue
            try:
                out[snp] = (
                    float(r.BETA),
                    float(r.SE),
                    float(r.P),
                    str(r.EA),
                    str(r.NEA),
                    str(r.CHR),
                    int(r.BP),
                )
            except Exception:
                continue
    print(f"  GWAS matched SNPs: {len(out):,}")
    return out


def run_coloc_pair(eqtl_path: Path, gwas: dict) -> dict:
    eq = pd.read_csv(eqtl_path, sep="\t", compression="gzip")
    if eq.empty:
        return {"status": "empty_eqtl", "nsnps": 0}

    betas_g, ses_g, betas_e, ses_e = [], [], [], []
    n_flip = 0
    n_mismatch = 0
    for r in eq.itertuples(index=False):
        snp = r.snp
        if snp not in gwas:
            continue
        gb, gse, gp, gea, gnea, gchr, gbp = gwas[snp]
        ea = getattr(r, "effect_allele", "")
        oa = getattr(r, "other_allele", "")
        eb = float(r.beta)
        ese = float(r.se) if r.se == r.se and str(r.se) != "" else float("nan")
        if not np.isfinite(ese) or ese <= 0 or gse <= 0:
            continue
        if ea and oa and gea and gnea:
            sign = alleles_match_flip(gea, gnea, ea, oa)
            if sign is None:
                n_mismatch += 1
                continue
            if sign < 0:
                eb = -eb
                n_flip += 1
        betas_g.append(gb)
        ses_g.append(gse)
        betas_e.append(eb)
        ses_e.append(ese)

    n = len(betas_g)
    if n < 5:
        return {
            "status": "too_few_shared_snps",
            "nsnps": n,
            "n_flip": n_flip,
            "n_allele_mismatch": n_mismatch,
        }

    bg = np.asarray(betas_g, float)
    sg = np.asarray(ses_g, float)
    be = np.asarray(betas_e, float)
    se = np.asarray(ses_e, float)
    l1 = wakefield_labf(bg, sg, W_CC)  # GWAS
    l2 = wakefield_labf(be, se, W_QUANT)  # eQTL
    res = combine_abf(l1, l2)
    res.update(
        {
            "status": "ok",
            "n_flip": n_flip,
            "n_allele_mismatch": n_mismatch,
            "max_labf_shared": float(np.max(l1 + l2)),
        }
    )
    return res


def layer_pp(pp4: float | None) -> str:
    if pp4 is None or (isinstance(pp4, float) and math.isnan(pp4)):
        return "not_tested"
    if pp4 >= 0.8:
        return "pass_strict"
    if pp4 >= 0.5:
        return "pass_suggestive"
    return "fail"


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

    cands = list(csv.DictReader(args.candidates.open(), delimiter="\t"))
    long_rows = list(csv.DictReader(args.long_table.open(), delimiter="\t"))
    # all gene×cell from long table (34×8)
    pairs_meta = [
        (r["gene_symbol"], r["gene_id"], r["cell_type"], int(r["has_usable_eqtl"]))
        for r in long_rows
    ]

    needed = collect_needed_snps(args.pair_dir)
    gwas = load_gwas_subset(args.gwas, needed)

    full_rows = []
    for sym, gid, cell, usable in pairs_meta:
        pair_name = f"{sym}__{cell}"
        eqtl_path = args.pair_dir / pair_name / "eqtl.cis.tsv.gz"
        base = {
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
                "n_flip": "",
                "n_allele_mismatch": "",
                "coloc_layer": "not_tested",
            }
            full_rows.append(row)
            continue

        res = run_coloc_pair(eqtl_path, gwas)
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
            "coloc_layer": layer_pp(pp4 if isinstance(pp4, float) else None),
        }
        full_rows.append(row)

        # per-pair json-ish tsv
        outp = args.out_dir / "by_pair" / f"{pair_name}.coloc.tsv"
        with outp.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)

        if len(full_rows) % 20 == 0:
            print(f"  processed {len(full_rows)} / {len(pairs_meta)}")

    fields = list(full_rows[0].keys())
    full_path = args.out_dir / "MIGRAINE.coloc_full.tsv"
    with full_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        # format floats
        for r in full_rows:
            for k in ("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"):
                if isinstance(r[k], float):
                    r[k] = f"{r[k]:.6g}"
            w.writerow(r)

    # layered view (same rows, key columns)
    layer_path = args.out_dir / "MIGRAINE.coloc_layered.tsv"
    layer_fields = [
        "gene_symbol",
        "gene_id",
        "cell_type",
        "status",
        "nsnps",
        "PP.H4.abf",
        "PP.H3.abf",
        "coloc_layer",
    ]
    with layer_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=layer_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in full_rows:
            w.writerow(r)

    # gene-level max PP4
    gene_path = args.out_dir / "MIGRAINE.coloc_by_gene.tsv"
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
            best = None
            max_pp = ""
            if tested:
                best = max(tested, key=lambda x: float(x["PP.H4.abf"]))
                max_pp = best["PP.H4.abf"]
            w.writerow(
                {
                    "gene_symbol": sym,
                    "gene_id": c["gene_id"],
                    "n_pairs_tested": len(tested),
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "max_PPH4": max_pp,
                    "best_cell": best["cell_type"] if best else "",
                    "best_layer": best["coloc_layer"] if best else "not_tested",
                }
            )

    readme = args.out_dir / "README.md"
    n_ok = sum(1 for r in full_rows if r["status"] == "ok")
    n_s = sum(1 for r in full_rows if r["coloc_layer"] == "pass_strict")
    n_g = sum(1 for r in full_rows if r["coloc_layer"] == "pass_suggestive")
    readme.write_text(
        f"""# 09_coloc — classic coloc.abf (Step3a)

- Genes: all 34 TWAS candidates (equal treatment)
- Method: Wakefield ABF + coloc combine.abf (priors p1=p2=1e-4, p12=1e-5)
- GWAS: MIGRAINE FinnGen R13 standard; eQTL: Bryois cell cis
- Layers: `pass_strict` PP.H4≥0.8; `pass_suggestive` PP.H4≥0.5; else `fail` / `not_tested`
- Rows are **never dropped**

Pairs ok: {n_ok}; strict: {n_s}; suggestive-only: {n_g}
Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Wrote {full_path}")
    print(f"ok={n_ok} strict={n_s} suggestive={n_g}  ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
