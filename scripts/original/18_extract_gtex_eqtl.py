#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Extract GTEx v8 cis-eQTL (eQTL Catalogue) for 34 TWAS candidates × vascular/blood.

Uses remote tabix against EBI FTP (range requests). Writes Bryois-compatible
per-pair tables under 08_results/14_GTEx_vascular_blood/.
"""
from __future__ import annotations
import os

import argparse
import csv
import gzip
import math
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_OUT = ROOT / "data/08_results/14_GTEx_vascular_blood"
TABIX = os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniconda3/envs/gfh01/bin/tabix")
FTP_BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge"

TISSUES = {
    "Artery_Aorta": {"n_eqtl": 387, "file": "Artery_Aorta.tsv.gz"},
    "Artery_Coronary": {"n_eqtl": 213, "file": "Artery_Coronary.tsv.gz"},
    "Artery_Tibial": {"n_eqtl": 584, "file": "Artery_Tibial.tsv.gz"},
    "Whole_Blood": {"n_eqtl": 670, "file": "Whole_Blood.tsv.gz"},
}

MIN_SNPS_USABLE = 1
P_SIG = 1e-5


def erfcinv(y: float) -> float:
    if y <= 0.0:
        return float("inf")
    if y >= 2.0:
        return float("-inf")
    if abs(y - 1.0) < 1e-16:
        return 0.0
    x = 1.0 - y
    a = 0.147
    sign = 1.0 if x >= 0 else -1.0
    x = abs(x)
    ln = math.log(1.0 - x * x)
    t1 = 2.0 / (math.pi * a) + ln / 2.0
    t2 = ln / a
    erfinv = sign * math.sqrt(math.sqrt(t1 * t1 - t2) - t1)
    for _ in range(3):
        err = math.erf(erfinv) - (1.0 - y if sign > 0 else -(1.0 - y))
        # stick with initial approx; refinement optional
        _ = err
    return erfinv


def se_from_beta_p(beta: float, p: float) -> float:
    p = min(max(p, 1e-300), 1.0 - 1e-16)
    z = math.sqrt(2.0) * abs(erfcinv(p))
    if z <= 0:
        return float("nan")
    return abs(beta) / z


def tabix_region(url: str, chrom: str, start: int, end: int) -> list[str]:
    cmd = [TABIX, url, f"{chrom}:{start}-{end}"]
    try:
        r = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=600,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return []
    if r.returncode != 0:
        return []
    return [ln for ln in r.stdout.splitlines() if ln.strip()]


def parse_line(ln: str) -> dict | None:
    # variant r2 pvalue mol_obj mol_id maf gene_id median_tpm beta se an ac chrom pos ref alt type rsid
    parts = ln.split("\t")
    if len(parts) < 18:
        return None
    try:
        return {
            "pvalue": float(parts[2]),
            "maf": float(parts[5]) if parts[5] not in ("", "NA") else float("nan"),
            "gene_id": parts[6].split(".")[0],
            "beta": float(parts[8]),
            "se": float(parts[9]) if parts[9] not in ("", "NA") else float("nan"),
            "an": float(parts[10]) if parts[10] not in ("", "NA") else float("nan"),
            "chromosome": parts[12].replace("chr", ""),
            "position": int(parts[13]),
            "ref": parts[14].upper(),
            "alt": parts[15].upper(),
            "rsid": parts[17],
        }
    except Exception:
        return None


def extract_one(
    cand: dict, tissue: str, url: str, out_pair: Path
) -> dict:
    sym = cand["gene_symbol"]
    gid = cand["gene_id"].split(".")[0]
    chrom = str(cand["chr"]).replace("chr", "")
    start = int(float(cand["cis_start"]))
    end = int(float(cand["cis_end"]))
    tss = int(float(cand["tss"]))

    lines = tabix_region(url, chrom, start, end)
    rows = []
    for ln in lines:
        d = parse_line(ln)
        if d is None or d["gene_id"] != gid:
            continue
        if not d["rsid"] or d["rsid"] in (".", "NA"):
            continue
        se = d["se"]
        if not math.isfinite(se) or se <= 0:
            se = se_from_beta_p(d["beta"], d["pvalue"])
        if not math.isfinite(se) or se <= 0:
            continue
        maf = d["maf"] if math.isfinite(d["maf"]) else 0.1
        # eQTL Catalogue: beta for ALT
        rows.append(
            {
                "gene_id": gid,
                "gene_symbol": sym,
                "snp": d["rsid"],
                "distance": d["position"] - tss,
                "pval": d["pvalue"],
                "beta": d["beta"],
                "se": se,
                "effect_allele": d["alt"],
                "other_allele": d["ref"],
                "maf": maf,
                "snp_hg38": f"chr{chrom}:{d['position']}",
                "snp_hg19": "",
            }
        )

    pair_dir = out_pair / f"{sym}__{tissue}"
    pair_dir.mkdir(parents=True, exist_ok=True)
    out_gz = pair_dir / "eqtl.cis.tsv.gz"
    fields = [
        "gene_id",
        "gene_symbol",
        "snp",
        "distance",
        "pval",
        "beta",
        "se",
        "effect_allele",
        "other_allele",
        "maf",
        "snp_hg38",
        "snp_hg19",
    ]
    with gzip.open(out_gz, "wt") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    n_sig = sum(1 for r in rows if r["pval"] < P_SIG)
    usable = int(n >= MIN_SNPS_USABLE)
    return {
        "gene_symbol": sym,
        "gene_id": gid,
        "tissue": tissue,
        "chr": chrom,
        "tss": tss,
        "cis_start": start,
        "cis_end": end,
        "n_eqtl_snps": n,
        "n_sig_1e-5": n_sig,
        "has_usable_eqtl": usable,
        "min_pval": f"{min((r['pval'] for r in rows), default=1.0):.6g}",
        "eqtl_path": str(out_gz.relative_to(out_pair.parent)),
        "status": "ok" if usable else "empty",
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="Local dir with {Tissue}.tsv.gz (+.tbi); preferred over remote FTP",
    )
    ap.add_argument(
        "--tissues",
        nargs="+",
        default=list(TISSUES.keys()),
        help="Subset of tissues",
    )
    args = ap.parse_args()
    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pair_root = args.out_dir / "by_pair"
    pair_root.mkdir(exist_ok=True)

    cands = list(csv.DictReader(args.candidates.open(), delimiter="\t"))
    jobs = []
    for tissue in args.tissues:
        meta = TISSUES[tissue]
        if args.local_dir is not None:
            local = args.local_dir / meta["file"]
            if not local.is_file():
                raise SystemExit(f"Missing local eQTL file: {local}")
            url = str(local)
        else:
            url = f"{FTP_BASE}/{meta['file']}"
        for c in cands:
            jobs.append((c, tissue, url))

    print(f"Jobs: {len(jobs)} (genes×tissues)  threads={args.threads}")
    long_rows = []
    with ThreadPoolExecutor(max_workers=args.threads) as ex:
        futs = {
            ex.submit(extract_one, c, tissue, url, pair_root): (c["gene_symbol"], tissue)
            for c, tissue, url in jobs
        }
        done = 0
        for fut in as_completed(futs):
            sym, tissue = futs[fut]
            try:
                row = fut.result()
            except Exception as e:
                row = {
                    "gene_symbol": sym,
                    "gene_id": "",
                    "tissue": tissue,
                    "chr": "",
                    "tss": "",
                    "cis_start": "",
                    "cis_end": "",
                    "n_eqtl_snps": 0,
                    "n_sig_1e-5": 0,
                    "has_usable_eqtl": 0,
                    "min_pval": "",
                    "eqtl_path": "",
                    "status": f"error:{e}",
                }
            long_rows.append(row)
            done += 1
            if done % 10 == 0 or done == len(jobs):
                print(f"  {done}/{len(jobs)}  last={sym}__{tissue} n={row.get('n_eqtl_snps')}")

    # stable order
    order = {(c["gene_symbol"], t): i for i, (c, t, _) in enumerate(jobs)}
    long_rows.sort(key=lambda r: order.get((r["gene_symbol"], r["tissue"]), 10**9))

    long_path = args.out_dir / "MIGRAINE.gene_tissue_long.tsv"
    with long_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(long_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(long_rows)

    # binary / -log10P matrices
    tissues = args.tissues
    genes = [c["gene_symbol"] for c in cands]
    lookup = {(r["gene_symbol"], r["tissue"]): r for r in long_rows}

    bin_path = args.out_dir / "MIGRAINE.gene_tissue_matrix_binary.tsv"
    plog_path = args.out_dir / "MIGRAINE.gene_tissue_matrix_plog.tsv"
    with bin_path.open("w", newline="") as fb, plog_path.open("w", newline="") as fp:
        wb = csv.writer(fb, delimiter="\t")
        wp = csv.writer(fp, delimiter="\t")
        wb.writerow(["gene_symbol"] + tissues)
        wp.writerow(["gene_symbol"] + tissues)
        for g in genes:
            brow, prow = [g], [g]
            for t in tissues:
                r = lookup.get((g, t))
                if not r or int(r["has_usable_eqtl"]) != 1:
                    brow.append(0)
                    prow.append("")
                else:
                    brow.append(1)
                    try:
                        mp = float(r["min_pval"])
                        prow.append(f"{-math.log10(max(mp, 1e-300)):.4g}")
                    except Exception:
                        prow.append("")
            wb.writerow(brow)
            wp.writerow(prow)

    n_ok = sum(1 for r in long_rows if int(r["has_usable_eqtl"]) == 1)
    (args.out_dir / "README.md").write_text(
        f"""# 14_GTEx_vascular_blood — GTEx v8 cis-eQTL extract

- Source: eQTL Catalogue FTP `imported/GTEx_V8/ge/` (remote tabix)
- Tissues: {', '.join(tissues)}
- Genes: 34 TWAS candidates; cis window from candidates.tsv (±1 Mb)
- Format: Bryois-compatible `by_pair/{{gene}}__{{tissue}}/eqtl.cis.tsv.gz`
- Sample N (GTEx v8): Artery_Aorta=387, Coronary=213, Tibial=584, Whole_Blood=670
- usable pairs: **{n_ok}** / {len(long_rows)}
- Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )
    print(f"Wrote {long_path}  usable={n_ok}/{len(long_rows)}  ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
