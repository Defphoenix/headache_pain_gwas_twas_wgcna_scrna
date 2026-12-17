#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Prepare SMR inputs for all TWAS candidates × Bryois cells (34 genes, layered later).

Outputs under 08_results/13_SMR_HEIDI/inputs/:
  - MIGRAINE.gwas.ma
  - pairs.tsv (run list)
  - {gene}__{cell}/eqtl.smr.txt  (text for --eqtl-summary --make-besd)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/13_SMR_HEIDI"
LDREF = ROOT / "data/04_FUSION/LDREF/LDREF"

# Bryois donor N (approx.; cell-type eQTL study)
N_EQTL = 192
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


def load_ldref_snps() -> set[str]:
    snps: set[str] = set()
    for chrom in range(1, 23):
        bim = LDREF / f"1000G.EUR.{chrom}.bim"
        if not bim.is_file():
            continue
        with bim.open() as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 2:
                    snps.add(parts[1])
    return snps


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    t0 = time.time()
    inp = args.out_dir / "inputs"
    inp.mkdir(parents=True, exist_ok=True)

    cands = {r["gene_symbol"]: r for r in csv.DictReader(DEFAULT_CAND.open(), delimiter="\t")}
    long_rows = list(csv.DictReader(DEFAULT_LONG.open(), delimiter="\t"))

    print("Loading LDREF SNP IDs …")
    ld_snps = load_ldref_snps()
    print(f"  LDREF SNPs: {len(ld_snps):,}")

    # Collect eQTL SNPs needed + write per-pair SMR text
    needed: set[str] = set()
    pair_rows = []
    for r in long_rows:
        sym, gid, cell = r["gene_symbol"], r["gene_id"], r["cell_type"]
        usable = int(r["has_usable_eqtl"])
        crow = cands[sym]
        chrom = crow.get("chr", "")
        tss = crow.get("tss", "")
        base = {
            "gene_symbol": sym,
            "gene_id": gid,
            "cell_type": cell,
            "chr": chrom,
            "tss": tss,
            "has_usable_eqtl": usable,
            "brain_core8": int(sym in CORE8),
            "status": "",
            "eqtl_path": "",
            "n_eqtl_snps_ldref": 0,
        }
        if usable != 1 or not chrom or not tss:
            base["status"] = "skip_no_Bryois_or_tss"
            pair_rows.append(base)
            continue

        src = DEFAULT_PAIR / f"{sym}__{cell}" / "eqtl.cis.tsv.gz"
        if not src.is_file():
            base["status"] = "skip_missing_pair"
            pair_rows.append(base)
            continue

        eq = pd.read_csv(src, sep="\t", compression="gzip")
        # keep SNPs in LDREF with alleles + se
        rows_out = []
        for x in eq.itertuples(index=False):
            snp = str(x.snp)
            if snp not in ld_snps:
                continue
            ea = str(getattr(x, "effect_allele", "") or "")
            oa = str(getattr(x, "other_allele", "") or "")
            if not ea or not oa or ea == "nan":
                continue
            try:
                beta = float(x.beta)
                se = float(x.se)
                pval = float(x.pval)
                maf = float(x.maf) if str(x.maf) not in ("", "nan") else 0.1
            except Exception:
                continue
            if se <= 0 or not (pval > 0):
                continue
            # SNP BP must match probe build (TSS from GTExv8 FUSION .pos = hg38).
            # LDREF is hg19 but SMR matches LD by SNP ID; cis-wind uses these coords.
            hg38 = str(getattr(x, "snp_hg38", "") or "")
            bp = None
            if ":" in hg38:
                try:
                    bp = int(hg38.split(":")[1])
                except ValueError:
                    bp = None
            if bp is None:
                continue
            freq = maf if 0 < maf < 1 else 0.1
            probe_bp = int(float(tss))
            rows_out.append(
                (
                    gid,
                    str(chrom),
                    probe_bp,
                    sym,
                    "+",
                    snp,
                    str(chrom),
                    bp,
                    ea.upper(),
                    oa.upper(),
                    freq,
                    beta,
                    se,
                    pval,
                )
            )
            needed.add(snp)

        if len(rows_out) < 3:
            base["status"] = "skip_too_few_ldref_snps"
            base["n_eqtl_snps_ldref"] = len(rows_out)
            pair_rows.append(base)
            continue

        pair_dir = inp / f"{sym}__{cell}"
        pair_dir.mkdir(parents=True, exist_ok=True)
        eqtl_path = pair_dir / "eqtl.smr.txt"
        # SMR text format for --eqtl-summary (no header):
        # ProbeID ProbeChr ProbeBP Gene Orientation SNP SNPChr SNPBP A1 A2 Freq b se p
        with eqtl_path.open("w") as f:
            for t in rows_out:
                f.write(
                    f"{t[0]}\t{t[1]}\t{t[2]}\t{t[3]}\t{t[4]}\t{t[5]}\t{t[6]}\t{t[7]}\t"
                    f"{t[8]}\t{t[9]}\t{t[10]:.6g}\t{t[11]:.6g}\t{t[12]:.6g}\t{t[13]:.6g}\n"
                )
        # meta
        (pair_dir / "meta.tsv").write_text(
            f"gene_symbol\t{sym}\ngene_id\t{gid}\ncell_type\t{cell}\nchr\t{chrom}\n"
            f"tss\t{tss}\nn_eqtl_snps\t{len(rows_out)}\nn_eqtl\t{N_EQTL}\n"
            f"brain_core8\t{int(sym in CORE8)}\n"
        )
        base["status"] = "ready"
        base["eqtl_path"] = str(eqtl_path.relative_to(args.out_dir))
        base["n_eqtl_snps_ldref"] = len(rows_out)
        pair_rows.append(base)

    print(f"Unique eQTL SNPs for GWAS extract: {len(needed):,}")
    print("Scanning GWAS → .ma …")
    gwas_ma = inp / "MIGRAINE.gwas.ma"
    n_g = 0
    with gwas_ma.open("w") as out:
        out.write("SNP A1 A2 freq b se p n\n")
        for chunk in pd.read_csv(
            DEFAULT_GWAS,
            sep="\t",
            compression="gzip",
            usecols=["SNP", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"],
            chunksize=400_000,
            dtype={"SNP": str, "EA": str, "NEA": str},
        ):
            sub = chunk[chunk["SNP"].isin(needed)]
            for row in sub.itertuples(index=False):
                try:
                    freq = float(row.EAF)
                    b = float(row.BETA)
                    se = float(row.SE)
                    p = float(row.P)
                    n = float(row.N)
                except Exception:
                    continue
                if se <= 0:
                    continue
                out.write(
                    f"{row.SNP} {str(row.EA).upper()} {str(row.NEA).upper()} "
                    f"{freq:.6g} {b:.6g} {se:.6g} {p:.6g} {n:.0f}\n"
                )
                n_g += 1
    print(f"  GWAS .ma lines: {n_g:,}")

    pairs_path = inp / "pairs.tsv"
    with pairs_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

    n_ready = sum(1 for x in pair_rows if x["status"] == "ready")
    (args.out_dir / "README_inputs.md").write_text(
        f"""# SMR inputs

- SMR binary: `software/SMR/smr` (v1.4.3)
- GWAS: `inputs/MIGRAINE.gwas.ma` (n_SNP={n_g})
- Pairs ready: **{n_ready}** / {len(pair_rows)}
- eQTL N assumed: {N_EQTL}
- brain_core8 flag is narrative-only (not a filter)
- Runtime prep: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Ready pairs: {n_ready}  ({time.time()-t0:.1f}s)")
    print(f"Wrote {pairs_path}")


if __name__ == "__main__":
    main()
