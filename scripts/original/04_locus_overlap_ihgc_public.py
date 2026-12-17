#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""FinnGen GWAS vs IHGC public significant SNP locus-level overlap.

IHGC public tables are NOT genome-wide; use only for locus / lead SNP replication.
FinnGen R13 is GRCh38; Hautakangas/Gormley public tables are GRCh37 — primary
match is by rsID (not raw chr:pos).
"""

from __future__ import annotations
import os

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DATA = ROOT / "data"
GWAS_DIR = DATA / "08_results/00_GWAS_QC"
OUT_DIR = DATA / "08_results/03_locus_overlap"
PUBLIC = DATA / "06_external_GWAS/public_hits"

HAUTA = PUBLIC / "hautakangas_2022/migraine_ihgc2021_gws_gwama_0.txt"
GORMLEY_ANY = PUBLIC / "gormley_2016/any_migraine_p1e-5.txt"
GORMLEY_MA = PUBLIC / "gormley_2016/MA_p1e-5.txt"
GORMLEY_MO = PUBLIC / "gormley_2016/MO_p1e-5.txt"

LOCUS_KB = 250


def load_ihgc_public(path: Path, pcol_candidates=("p.value", "p-value")) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    pcol = None
    for c in pcol_candidates:
        if c in df.columns:
            pcol = c
            break
    if pcol is None:
        raise ValueError(f"No p column in {path}: {list(df.columns)}")
    out = pd.DataFrame(
        {
            "rsid": df["rs_number"].astype(str),
            "chr_b37": df["chromosome"].astype(str),
            "pos_b37": pd.to_numeric(df["position"], errors="coerce"),
            "ea": df["reference_allele"].astype(str),
            "nea": df["other_allele"].astype(str),
            "beta": pd.to_numeric(df["beta"], errors="coerce"),
            "se": pd.to_numeric(df["se"], errors="coerce"),
            "p": pd.to_numeric(df[pcol], errors="coerce"),
        }
    )
    out = out.dropna(subset=["rsid", "p"])
    out = out[out["rsid"].str.startswith("rs")]
    return out


def extract_finngen_hits(pheno: str, p_thresh: float = 5e-8) -> pd.DataFrame:
    path = GWAS_DIR / f"{pheno}.standard.tsv.gz"
    if not path.exists():
        raise FileNotFoundError(path)
    keep = []
    usecols = ["CHR", "BP", "SNP", "EA", "NEA", "BETA", "SE", "P", "VARIANT"]
    for chunk in pd.read_csv(
        path, sep="\t", compression="gzip", usecols=usecols, chunksize=1_000_000
    ):
        c = chunk[(chunk["P"] > 0) & (chunk["P"] < p_thresh)].copy()
        if len(c):
            keep.append(c)
    if not keep:
        return pd.DataFrame(
            columns=[
                "CHR",
                "BP",
                "SNP",
                "EA",
                "NEA",
                "BETA",
                "SE",
                "P",
                "VARIANT",
                "rsid",
            ]
        )
    df = pd.concat(keep, ignore_index=True)
    # Expand multi-rsid fields
    rows = []
    for _, r in df.iterrows():
        snp = str(r["SNP"]) if pd.notna(r["SNP"]) else ""
        rsids = [x.strip() for x in snp.replace(";", ",").split(",") if x.strip().startswith("rs")]
        if not rsids:
            rows.append({**r.to_dict(), "rsid": np.nan})
        else:
            for rs in rsids:
                d = r.to_dict()
                d["rsid"] = rs
                rows.append(d)
    out = pd.DataFrame(rows)
    out["CHR"] = out["CHR"].astype(str).str.replace("^chr", "", regex=True)
    out["BP"] = pd.to_numeric(out["BP"], errors="coerce")
    return out


def clump_loci(hits: pd.DataFrame, window_bp: int = LOCUS_KB * 1000) -> pd.DataFrame:
    """Greedy distance clumping on FinnGen hits; returns one lead per locus."""
    if hits.empty:
        return hits.copy()
    df = hits.sort_values("P").copy()
    # Prefer rows with rsid for matching
    taken = []
    leads = []
    for _, r in df.iterrows():
        chrom, bp = str(r["CHR"]), float(r["BP"]) if pd.notna(r["BP"]) else None
        if bp is None:
            continue
        overlap = False
        for t in taken:
            if t["CHR"] == chrom and abs(t["BP"] - bp) <= window_bp:
                overlap = True
                break
        if not overlap:
            taken.append({"CHR": chrom, "BP": bp})
            leads.append(r)
    return pd.DataFrame(leads)


def annotate_overlap(
    finngen: pd.DataFrame, ihgc: pd.DataFrame, source_name: str
) -> tuple[pd.DataFrame, pd.DataFrame]:
    ihgc_rs = set(ihgc["rsid"])
    fg = finngen.copy()
    fg[f"in_{source_name}"] = fg["rsid"].isin(ihgc_rs)

    # SNP-level matched table
    matched = fg[fg[f"in_{source_name}"] & fg["rsid"].notna()].copy()
    if len(matched):
        ih = ihgc.rename(
            columns={
                "p": f"{source_name}_p",
                "beta": f"{source_name}_beta",
                "chr_b37": f"{source_name}_chr_b37",
                "pos_b37": f"{source_name}_pos_b37",
            }
        )
        matched = matched.merge(
            ih[
                [
                    "rsid",
                    f"{source_name}_p",
                    f"{source_name}_beta",
                    f"{source_name}_chr_b37",
                    f"{source_name}_pos_b37",
                ]
            ],
            on="rsid",
            how="left",
        )
    return fg, matched


def locus_replication(leads: pd.DataFrame, all_hits: pd.DataFrame, ihgc: pd.DataFrame, source: str, window_bp: int) -> pd.DataFrame:
    """A FinnGen locus replicates if any FinnGen GWS SNP in the window has rsID in IHGC public."""
    ihgc_rs = set(ihgc["rsid"])
    rows = []
    for _, lead in leads.iterrows():
        chrom, bp = str(lead["CHR"]), float(lead["BP"])
        members = all_hits[
            (all_hits["CHR"].astype(str) == chrom)
            & (all_hits["BP"].sub(bp).abs() <= window_bp)
        ]
        member_rs = set(members["rsid"].dropna().astype(str))
        overlap_rs = sorted(member_rs & ihgc_rs)
        rows.append(
            {
                "lead_variant": lead.get("VARIANT"),
                "lead_rsid": lead.get("rsid"),
                "CHR": chrom,
                "BP": int(bp),
                "lead_P": lead["P"],
                "lead_BETA": lead["BETA"],
                "n_finngen_hits_in_locus": len(members.drop_duplicates(subset=["VARIANT"])),
                f"replicates_{source}": len(overlap_rs) > 0,
                f"n_overlap_rsid_{source}": len(overlap_rs),
                f"overlap_rsids_{source}": ",".join(overlap_rs[:20]),
            }
        )
    return pd.DataFrame(rows)


def run_pheno(pheno: str, ihgc_map: dict[str, pd.DataFrame]) -> None:
    print(f"==== {pheno}: extracting FinnGen P<5e-8 ====")
    hits = extract_finngen_hits(pheno, 5e-8)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hits_path = OUT_DIR / f"{pheno}_finngen_gws_snps.tsv.gz"
    hits.to_csv(hits_path, sep="\t", index=False, compression="gzip")
    print(f"FinnGen GWS rows (expanded rsids): {len(hits)} -> {hits_path}")

    leads = clump_loci(hits)
    leads_path = OUT_DIR / f"{pheno}_finngen_loci_leads.tsv"
    leads.to_csv(leads_path, sep="\t", index=False)
    print(f"FinnGen independent loci (~{LOCUS_KB}kb): {len(leads)} -> {leads_path}")

    summary = {
        "phenotype": pheno,
        "n_finngen_gws_rows": int(len(hits)),
        "n_finngen_loci": int(len(leads)),
    }

    for source, ihgc in ihgc_map.items():
        _, matched = annotate_overlap(hits, ihgc, source)
        mpath = OUT_DIR / f"{pheno}_snp_overlap_{source}.tsv"
        matched.to_csv(mpath, sep="\t", index=False)
        loc = locus_replication(leads, hits, ihgc, source, LOCUS_KB * 1000)
        lpath = OUT_DIR / f"{pheno}_locus_replication_{source}.tsv"
        loc.to_csv(lpath, sep="\t", index=False)
        n_rep = int(loc[f"replicates_{source}"].sum()) if len(loc) else 0
        summary[f"n_snp_rsid_overlap_{source}"] = int(len(matched.drop_duplicates("rsid")))
        summary[f"n_loci_replicated_{source}"] = n_rep
        summary[f"frac_loci_replicated_{source}"] = (
            float(n_rep / len(loc)) if len(loc) else np.nan
        )
        print(
            f"  {source}: SNP rsid overlap={summary[f'n_snp_rsid_overlap_{source}']}, "
            f"loci replicated={n_rep}/{len(loc)}"
        )

    pd.DataFrame([summary]).to_csv(
        OUT_DIR / f"{pheno}_overlap_summary.tsv", sep="\t", index=False
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--phenotypes",
        nargs="+",
        default=["MIGRAINE", "MA", "MO"],
    )
    args = ap.parse_args()

    ihgc_map = {
        "hautakangas_gws": load_ihgc_public(HAUTA),
        "gormley_any_p1e5": load_ihgc_public(GORMLEY_ANY),
    }
    # subtype-specific gormley for MA/MO
    gormley_ma = load_ihgc_public(GORMLEY_MA)
    gormley_mo = load_ihgc_public(GORMLEY_MO)

    print(
        f"IHGC loaded: hautakangas={len(ihgc_map['hautakangas_gws'])}, "
        f"gormley_any={len(ihgc_map['gormley_any_p1e5'])}, "
        f"MA={len(gormley_ma)}, MO={len(gormley_mo)}"
    )

    for pheno in args.phenotypes:
        m = dict(ihgc_map)
        if pheno == "MA":
            m["gormley_MA_p1e5"] = gormley_ma
        if pheno == "MO":
            m["gormley_MO_p1e5"] = gormley_mo
        run_pheno(pheno, m)

    # Combined summary
    sums = []
    for pheno in args.phenotypes:
        p = OUT_DIR / f"{pheno}_overlap_summary.tsv"
        if p.exists():
            sums.append(pd.read_csv(p, sep="\t"))
    if sums:
        all_sum = pd.concat(sums, ignore_index=True)
        all_sum.to_csv(OUT_DIR / "ALL_overlap_summary.tsv", sep="\t", index=False)
        print("\n==== SUMMARY ====")
        print(all_sum.to_string(index=False))
    print(f"\nResults under: {OUT_DIR}")


if __name__ == "__main__":
    main()
