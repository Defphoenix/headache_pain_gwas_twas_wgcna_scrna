#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step3b: FinnGen SuSiE credible-set support vs Bryois eQTL.

True coloc.susie needs LD; here we use FinnGen official SuSiE CS as the GWAS
fine-map, then score overlap with cell eQTL (pragmatic, publication-transparent).

All 34 genes retained; layers label support without dropping rows.
"""
from __future__ import annotations

import argparse
import os
import csv
import gzip
import time
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_SUSIE_SNP = (
    ROOT
    / "data/01_finngen_R13/SuSiE/G6_MIGRAINE/finngen_R13_G6_MIGRAINE.SUSIE.snp.filter.tsv"
)
DEFAULT_OUT = ROOT / "data/08_results/10_coloc_susie"

# eQTL strength inside CS
EQTL_P_STRICT = 1e-5
EQTL_P_SUG = 1e-3


def load_susie_cs(path: Path) -> pd.DataFrame:
    """Load SuSiE filtered CS SNPs; keep useful columns."""
    df = pd.read_csv(path, sep="\t")
    # chromosome may be chr2 or 2
    if "chromosome" in df.columns:
        df["chr"] = df["chromosome"].astype(str).str.replace("chr", "", regex=False)
    elif "v" in df.columns:
        df["chr"] = df["v"].astype(str).str.split(":").str[0]
    df["pos"] = df["position"].astype(int) if "position" in df.columns else pd.NA
    # rsid may be chr1_3195714_G_A — also keep v
    return df


def cs_in_window(susie: pd.DataFrame, chrom: str, start: int, end: int) -> pd.DataFrame:
    chrom = str(chrom).replace("chr", "")
    sub = susie[susie["chr"].astype(str) == chrom]
    if "pos" in sub.columns:
        sub = sub[(sub["pos"] >= start) & (sub["pos"] <= end)]
    return sub


def score_pair(eqtl_path: Path, cs: pd.DataFrame) -> dict:
    if cs.empty:
        return {
            "status": "no_gwas_cs_in_window",
            "n_cs_snps": 0,
            "n_cs_in_eqtl": 0,
            "min_eqtl_p_in_cs": "",
            "best_cs_snp": "",
            "susie_layer": "not_tested",
        }
    eq = pd.read_csv(eqtl_path, sep="\t", compression="gzip")
    # map eQTL by hg38 pos and by rsID
    eq_by_rs = {r.snp: float(r.pval) for r in eq.itertuples(index=False)}
    eq_by_pos = {}
    for r in eq.itertuples(index=False):
        hg = str(getattr(r, "snp_hg38", "") or "")
        # chr3:38310449
        if ":" in hg:
            try:
                pos = int(hg.split(":")[1])
                eq_by_pos[pos] = min(eq_by_pos.get(pos, 1.0), float(r.pval))
            except ValueError:
                pass

    hits = []
    for r in cs.itertuples(index=False):
        p_eq = None
        rsid = getattr(r, "rsid", None)
        # filter file may not have rsid — use v
        v = getattr(r, "v", "")
        pos = int(r.pos) if pd.notna(r.pos) else None
        # try match rs from snp.filter — column might be absent; use position
        if pos is not None and pos in eq_by_pos:
            p_eq = eq_by_pos[pos]
        # also try constructing match via allele in v: chrom:pos:a1:a2
        if p_eq is None and isinstance(rsid, str) and rsid in eq_by_rs:
            p_eq = eq_by_rs[rsid]
        if p_eq is not None:
            hits.append((v or str(pos), p_eq))

    if not hits:
        return {
            "status": "cs_present_no_eqtl_overlap",
            "n_cs_snps": int(len(cs)),
            "n_cs_in_eqtl": 0,
            "min_eqtl_p_in_cs": "",
            "best_cs_snp": "",
            "susie_layer": "fail",
        }

    best = min(hits, key=lambda x: x[1])
    min_p = best[1]
    if min_p < EQTL_P_STRICT:
        layer = "pass_strict"
    elif min_p < EQTL_P_SUG:
        layer = "pass_suggestive"
    else:
        layer = "fail"
    return {
        "status": "ok",
        "n_cs_snps": int(len(cs)),
        "n_cs_in_eqtl": len(hits),
        "min_eqtl_p_in_cs": f"{min_p:.6g}",
        "best_cs_snp": best[0],
        "susie_layer": layer,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--pair-dir", type=Path, default=DEFAULT_PAIR)
    ap.add_argument("--long-table", type=Path, default=DEFAULT_LONG)
    ap.add_argument("--susie-snp", type=Path, default=DEFAULT_SUSIE_SNP)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--cis-window", type=int, default=1_000_000)
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "by_pair").mkdir(exist_ok=True)

    cands = {r["gene_symbol"]: r for r in csv.DictReader(args.candidates.open(), delimiter="\t")}
    long_rows = list(csv.DictReader(args.long_table.open(), delimiter="\t"))
    print(f"Loading SuSiE CS: {args.susie_snp}")
    susie = load_susie_cs(args.susie_snp)
    print(f"  CS SNP rows: {len(susie):,}")

    rows = []
    for r in long_rows:
        sym = r["gene_symbol"]
        gid = r["gene_id"]
        cell = r["cell_type"]
        usable = int(r["has_usable_eqtl"])
        crow = cands[sym]
        chrom = crow.get("chr", "")
        tss = crow.get("tss", "")
        base = {
            "gene_symbol": sym,
            "gene_id": gid,
            "cell_type": cell,
            "chr": chrom,
            "has_usable_eqtl": usable,
        }
        if usable != 1 or not chrom or not tss:
            rows.append(
                {
                    **base,
                    "status": "no_Bryois_eqtl" if usable != 1 else "no_tss",
                    "n_cs_snps": 0,
                    "n_cs_in_eqtl": 0,
                    "min_eqtl_p_in_cs": "",
                    "best_cs_snp": "",
                    "susie_layer": "not_tested",
                }
            )
            continue

        start = max(0, int(tss) - args.cis_window)
        end = int(tss) + args.cis_window
        cs = cs_in_window(susie, chrom, start, end)
        eqtl_path = args.pair_dir / f"{sym}__{cell}" / "eqtl.cis.tsv.gz"
        if not eqtl_path.is_file():
            rows.append(
                {
                    **base,
                    "status": "missing_pair_file",
                    "n_cs_snps": int(len(cs)),
                    "n_cs_in_eqtl": 0,
                    "min_eqtl_p_in_cs": "",
                    "best_cs_snp": "",
                    "susie_layer": "not_tested",
                }
            )
            continue

        sc = score_pair(eqtl_path, cs)
        row = {**base, **sc}
        rows.append(row)
        with (args.out_dir / "by_pair" / f"{sym}__{cell}.susie_support.tsv").open(
            "w", newline=""
        ) as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)

    fields = list(rows[0].keys())
    full = args.out_dir / "MIGRAINE.susie_coloc_full.tsv"
    with full.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    layered = args.out_dir / "MIGRAINE.susie_coloc_layered.tsv"
    lf = [
        "gene_symbol",
        "gene_id",
        "cell_type",
        "status",
        "n_cs_snps",
        "n_cs_in_eqtl",
        "min_eqtl_p_in_cs",
        "susie_layer",
    ]
    with layered.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=lf, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # by gene
    gene_out = args.out_dir / "MIGRAINE.susie_by_gene.tsv"
    with gene_out.open("w", newline="") as f:
        gf = [
            "gene_symbol",
            "gene_id",
            "n_pass_strict",
            "n_pass_suggestive",
            "best_cell",
            "best_min_eqtl_p_in_cs",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for sym, crow in cands.items():
            rs = [x for x in rows if x["gene_symbol"] == sym]
            scored = [x for x in rs if x["susie_layer"] in ("pass_strict", "pass_suggestive", "fail")]
            strict = [x for x in scored if x["susie_layer"] == "pass_strict"]
            sug = [x for x in scored if x["susie_layer"] in ("pass_strict", "pass_suggestive")]
            best = None
            if any(x["min_eqtl_p_in_cs"] for x in scored):
                best = min(
                    (x for x in scored if x["min_eqtl_p_in_cs"]),
                    key=lambda x: float(x["min_eqtl_p_in_cs"]),
                )
            w.writerow(
                {
                    "gene_symbol": sym,
                    "gene_id": crow["gene_id"],
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "best_cell": best["cell_type"] if best else "",
                    "best_min_eqtl_p_in_cs": best["min_eqtl_p_in_cs"] if best else "",
                    "best_layer": best["susie_layer"] if best else "not_tested",
                }
            )

    n_s = sum(1 for r in rows if r["susie_layer"] == "pass_strict")
    n_g = sum(1 for r in rows if r["susie_layer"] == "pass_suggestive")
    (args.out_dir / "README.md").write_text(
        f"""# 10_coloc_susie — SuSiE CS × Bryois eQTL support (Step3b)

Pragmatic fine-map support (not full LD-based coloc.susie):
- GWAS side: FinnGen R13 SuSiE filtered CS SNPs in gene cis window
- eQTL side: Bryois cell cis
- `pass_strict`: CS SNP with eQTL p < {EQTL_P_STRICT:g}
- `pass_suggestive`: CS SNP with eQTL p < {EQTL_P_SUG:g}

strict pairs: {n_s}; suggestive-only: {n_g}
Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Wrote {full}  strict={n_s} suggestive={n_g} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
