#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Freeze MIGRAINE TWAS n_methods_bonf>=2 candidates for Part2 (Bryois → coloc).

All 34 genes from the review table are kept equally (no positive-control filter).
Narrative subsetting is deferred to plotting.
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_REVIEW = ROOT / "data/08_results/06_TWAS_matrix/MIGRAINE.nbonf2_review.tsv"
DEFAULT_OUT = ROOT / "data/08_results/07_candidates"
FUSION_POS_DIR = ROOT / "data/04_FUSION/weights_unpacked"
CIS_WINDOW = 1_000_000

# Genes absent from FUSION .pos; chr from Bryois presence (TSS filled later if needed)
MANUAL_CHR = {
    "ENSG00000241370": "6",  # RPP21
}


def load_fusion_coords() -> dict[str, tuple[str, int, int]]:
    """Map ENSG (no version) -> (chr, P0, P1) from GTEx FUSION .pos files."""
    coord: dict[str, tuple[str, int, int]] = {}
    if not FUSION_POS_DIR.is_dir():
        return coord
    for pf in sorted(FUSION_POS_DIR.glob("GTExv8.ALL.*.pos")):
        if "nofilter" in pf.name:
            continue
        with pf.open() as f:
            header = f.readline()
            if not header.startswith("PANEL"):
                continue
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                gid = parts[2].split(".")[0]
                if gid in coord:
                    continue
                try:
                    chrom = str(parts[3]).replace("chr", "")
                    p0 = int(float(parts[4]))
                    p1 = int(float(parts[5]))
                except ValueError:
                    continue
                coord[gid] = (chrom, p0, p1)
    return coord


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--review", type=Path, default=DEFAULT_REVIEW)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--cis-window", type=int, default=CIS_WINDOW)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    coords = load_fusion_coords()

    rows_out = []
    with args.review.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            gid = r["gene_id"]
            sym = r["gene_symbol"]
            chrom, tss, p0, p1 = "", "", "", ""
            if gid in coords:
                chrom, p0i, p1i = coords[gid]
                tss_i = p0i
                chrom, tss, p0, p1 = chrom, tss_i, p0i, p1i
            elif gid in MANUAL_CHR:
                chrom = MANUAL_CHR[gid]
                tss = p0 = p1 = ""

            win = args.cis_window
            start = end = ""
            if tss != "":
                start = max(0, int(tss) - win)
                end = int(tss) + win

            rows_out.append(
                {
                    "rank_mig": r.get("rank_mig", ""),
                    "gene_symbol": sym,
                    "gene_id": gid,
                    "chr": chrom,
                    "tss": tss,
                    "gene_start": p0,
                    "gene_end": p1,
                    "cis_window_bp": win,
                    "cis_start": start,
                    "cis_end": end,
                    "module": r.get("module", ""),
                    "evidence_tier": r.get("evidence_tier", ""),
                    "screen_priority": r.get("screen_priority", ""),
                    "cross_pheno": r.get("cross_pheno", ""),
                    "MIG_n_methods_bonf": r.get("MIG_n_methods_bonf", ""),
                    "MIG_best_p": r.get("MIG_best_p", ""),
                    "MIG_best_tissue": r.get("MIG_best_tissue", ""),
                    "MIG_methods_bonf": r.get("MIG_methods_bonf", ""),
                    "MO_n_methods_bonf": r.get("MO_n_methods_bonf", ""),
                    "MA_n_methods_bonf": r.get("MA_n_methods_bonf", ""),
                    "literature_note": r.get("literature_note", ""),
                    "include_part2": "1",
                    "note": "all nbonf>=2 genes; narrative filter deferred to plots",
                }
            )

    fields = list(rows_out[0].keys()) if rows_out else []
    cand_path = args.out_dir / "MIGRAINE.candidates.tsv"
    with cand_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows_out)

    bed_path = args.out_dir / "MIGRAINE.loci.bed"
    with bed_path.open("w") as f:
        for r in rows_out:
            if r["cis_start"] == "" or r["chr"] == "":
                continue
            f.write(
                f"{r['chr']}\t{r['cis_start']}\t{r['cis_end']}\t{r['gene_id']}\t{r['gene_symbol']}\n"
            )

    readme = args.out_dir / "README.md"
    readme.write_text(
        f"""# 07_candidates — Part2 gene freeze

- Source: `{args.review.relative_to(ROOT)}`
- Rule: **all** MIGRAINE `n_methods_bonf≥2` genes (`n={len(rows_out)}`), equal treatment
- Cis window: TSS ± {args.cis_window:,} bp (hg38; TSS from FUSION GTEx `.pos` when available)
- `screen_priority` / known-locus labels are kept for **narrative/plots only**, not for dropping genes
- Outputs:
  - `MIGRAINE.candidates.tsv`
  - `MIGRAINE.loci.bed` (chr/start/end/gene_id/symbol; genes without TSS skipped)
""",
        encoding="utf-8",
    )

    missing_tss = [r["gene_id"] for r in rows_out if r["tss"] == ""]
    print(f"Wrote {cand_path}  n={len(rows_out)}")
    print(f"Wrote {bed_path}")
    print(f"Wrote {readme}")
    if missing_tss:
        print(f"WARNING: no FUSION TSS for {missing_tss} (chr from manual/Bryois)")


if __name__ == "__main__":
    main()
