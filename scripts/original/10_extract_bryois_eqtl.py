#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Extract Bryois brain cell-type cis-eQTL for frozen TWAS candidates.

Builds gene × cell long table + two wide matrices (-log10P and binary),
and per (gene, cell) cis SNP tables for downstream coloc / MR / SMR.

Bryois per-chromosome files (no header, whitespace-separated):
  geneSymbol_ENSG  rsID  distance_to_TSS  pvalue  beta
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_BRYOIS = ROOT / "data/02_Bryois_brain_eQTL"
DEFAULT_OUT = ROOT / "data/08_results/08_Bryois_eQTL"

CELL_TYPES = [
    "Astrocytes",
    "Endothelial",
    "Excitatory_neurons",
    "Inhibitory_neurons",
    "Microglia",
    "Oligodendrocytes",
    "OPC",
    "Pericytes",
]

# Directory name -> per-chromosome file prefix (Bryois download naming)
CELL_FILE_PREFIX = {
    "Astrocytes": "Astrocytes",
    "Endothelial": "Endothelial.cells",
    "Excitatory_neurons": "Excitatory.neurons",
    "Inhibitory_neurons": "Inhibitory.neurons",
    "Microglia": "Microglia",
    "Oligodendrocytes": "Oligodendrocytes",
    "OPC": "OPCs...COPs",
    "Pericytes": "Pericytes",
}

# Nominal thresholds (documented in README)
P_SIG = 1e-5  # count of "strong" SNPs / has_sig_eqtl
# Step3 gate: gene was tested in this cell (Bryois already cis-filtered)
MIN_SNPS_USABLE = 1


def norm_ppf_two_tailed(p: float) -> float:
    """Approximate |z| from two-tailed p via erfcinv (no scipy required)."""
    p = min(max(p, 1e-300), 1.0 - 1e-16)
    # z such that 2*(1-Phi(|z|)) = p  =>  Phi(|z|) = 1 - p/2
    # erfcinv(p) related: for standard normal, ppf(1-a) ≈ sqrt(2)*erfcinv(2a)
    a = p / 2.0
    return math.sqrt(2.0) * erfcinv(2.0 * a)


def erfcinv(y: float) -> float:
    """Inverse complementary error function (rational approx)."""
    # Winitzki-style approximation + Halley refinement
    if y <= 0.0:
        return float("inf")
    if y >= 2.0:
        return float("-inf")
    if abs(y - 1.0) < 1e-16:
        return 0.0
    # Map to erfinv: erfcinv(y) = erfinv(1-y)
    x = 1.0 - y
    a = 0.147
    sign = 1.0 if x >= 0 else -1.0
    x = abs(x)
    ln = math.log(1.0 - x * x)
    t1 = 2.0 / (math.pi * a) + ln / 2.0
    t2 = ln / a
    r = sign * math.sqrt(math.sqrt(t1 * t1 - t2) - t1)
    # one Newton step on erf
    for _ in range(3):
        err = math.erf(r) - x
        d = (2.0 / math.sqrt(math.pi)) * math.exp(-r * r)
        r = r - err / d
    return r


def beta_se_from_p(beta: float, p: float) -> float:
    if p <= 0 or not math.isfinite(p) or abs(beta) < 1e-30:
        return float("nan")
    z = norm_ppf_two_tailed(p)
    if z <= 0 or not math.isfinite(z):
        return float("nan")
    return abs(beta) / z


def load_candidates(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_snp_pos(path: Path) -> dict[str, tuple[str, str, str, str, str]]:
    """rsID -> (SNP_id_hg38, SNP_id_hg19, effect_allele, other_allele, MAF)."""
    out: dict[str, tuple[str, str, str, str, str]] = {}
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        # SNP SNP_id_hg38 SNP_id_hg19 effect_allele other_allele MAF
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            out[p[0]] = (p[1], p[2], p[3], p[4], p[5])
    return out


def parse_gene_field(field: str) -> tuple[str, str]:
    """'CX3CR1_ENSG00000168329' -> (symbol, ENSG)."""
    if "_ENSG" in field:
        sym, ensg = field.split("_ENSG", 1)
        return sym, "ENSG" + ensg
    if field.startswith("ENSG"):
        return field, field
    return field, field


def extract_for_cell(
    cell: str,
    bryois_dir: Path,
    gene_ids: set[str],
    gene_chr: dict[str, str],
) -> dict[str, list[tuple]]:
    """Return gene_id -> list of (snp, dist, p, beta)."""
    buckets: dict[str, list[tuple]] = defaultdict(list)
    # Group genes by chromosome to open each file once
    by_chr: dict[str, set[str]] = defaultdict(set)
    unknown_chr: set[str] = set()
    for gid in gene_ids:
        chrom = gene_chr.get(gid, "")
        if chrom:
            by_chr[str(chrom)].add(gid)
        else:
            unknown_chr.add(gid)

    chrs = sorted(by_chr.keys(), key=lambda x: int(x) if x.isdigit() else 99)
    # If any gene lacks chr, scan all chromosomes once for those
    if unknown_chr:
        chrs = [str(i) for i in range(1, 23)]

    prefix = CELL_FILE_PREFIX.get(cell, cell)
    for chrom in chrs:
        fp = bryois_dir / cell / f"{prefix}.{chrom}.gz"
        if not fp.is_file():
            continue
        want = by_chr.get(chrom, set()) | unknown_chr
        if not want and not unknown_chr:
            continue
        with gzip.open(fp, "rt") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 5:
                    continue
                sym, gid = parse_gene_field(parts[0])
                if gid not in want:
                    continue
                try:
                    dist = int(float(parts[2]))
                    pval = float(parts[3])
                    beta = float(parts[4])
                except ValueError:
                    continue
                snp = parts[1]
                buckets[gid].append((snp, dist, pval, beta, sym))
                if gid in unknown_chr and gid not in gene_chr:
                    gene_chr[gid] = chrom
    return buckets


def summarize_snps(
    snps: list[tuple],
) -> dict[str, Any]:
    if not snps:
        return {
            "n_snps_cis": 0,
            "n_sig_snps": 0,
            "top_snp": "",
            "top_p": "",
            "top_beta": "",
            "top_se": "",
            "top_distance": "",
            "bryois_symbol": "",
            "neglog10_top_p": 0.0,
            "has_usable_eqtl": 0,
            "has_sig_eqtl": 0,
        }
    # snps: (snp, dist, p, beta, sym)
    best = min(snps, key=lambda x: x[2])
    snp, dist, pval, beta, sym = best
    se = beta_se_from_p(beta, pval)
    n_sig = sum(1 for s in snps if s[2] < P_SIG)
    neglog = -math.log10(pval) if pval > 0 else 0.0
    # Usable for coloc/MR: cis SNPs present in this cell (not a GWAS-style p cutoff)
    usable = int(len(snps) >= MIN_SNPS_USABLE)
    has_sig = int(pval < P_SIG)
    return {
        "n_snps_cis": len(snps),
        "n_sig_snps": n_sig,
        "top_snp": snp,
        "top_p": f"{pval:.6g}",
        "top_beta": f"{beta:.6g}",
        "top_se": f"{se:.6g}" if math.isfinite(se) else "",
        "top_distance": dist,
        "bryois_symbol": sym,
        "neglog10_top_p": neglog,
        "has_usable_eqtl": usable,
        "has_sig_eqtl": has_sig,
    }


def write_pair_file(
    out_dir: Path,
    gene_symbol: str,
    gene_id: str,
    cell: str,
    snps: list[tuple],
    snp_pos: dict[str, tuple[str, str, str, str, str]] | None,
    meta_extra: dict,
) -> None:
    safe_sym = gene_symbol.replace("/", "_")
    pair_dir = out_dir / "by_pair" / f"{safe_sym}__{cell}"
    pair_dir.mkdir(parents=True, exist_ok=True)
    eqtl_path = pair_dir / "eqtl.cis.tsv.gz"
    with gzip.open(eqtl_path, "wt") as f:
        f.write(
            "gene_id\tgene_symbol\tsnp\tdistance\tpval\tbeta\tse\t"
            "effect_allele\tother_allele\tmaf\tsnp_hg38\tsnp_hg19\n"
        )
        for snp, dist, pval, beta, sym in sorted(snps, key=lambda x: x[2]):
            se = beta_se_from_p(beta, pval)
            ea = oa = maf = hg38 = hg19 = ""
            if snp_pos and snp in snp_pos:
                hg38, hg19, ea, oa, maf = snp_pos[snp]
            se_s = f"{se:.6g}" if math.isfinite(se) else ""
            f.write(
                f"{gene_id}\t{gene_symbol}\t{snp}\t{dist}\t{pval:.6g}\t{beta:.6g}\t{se_s}\t"
                f"{ea}\t{oa}\t{maf}\t{hg38}\t{hg19}\n"
            )
    meta = {
        "gene_id": gene_id,
        "gene_symbol": gene_symbol,
        "cell_type": cell,
        "n_snps": len(snps),
        **meta_extra,
    }
    (pair_dir / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--bryois-dir", type=Path, default=DEFAULT_BRYOIS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument(
        "--cells",
        default=",".join(CELL_TYPES),
        help="Comma-separated cell types (default: 8 Bryois types)",
    )
    ap.add_argument(
        "--skip-snp-pos",
        action="store_true",
        help="Do not join snp_pos alleles (faster; alleles empty in by_pair)",
    )
    ap.add_argument(
        "--skip-pair-files",
        action="store_true",
        help="Only write summary matrices (no by_pair dumps)",
    )
    args = ap.parse_args()

    t0 = time.time()
    cells = [c.strip() for c in args.cells.split(",") if c.strip()]
    cands = load_candidates(args.candidates)
    if not cands:
        raise SystemExit(f"No candidates in {args.candidates}")

    gene_ids = {r["gene_id"] for r in cands}
    gene_chr = {r["gene_id"]: r["chr"] for r in cands if r.get("chr")}
    id_to_row = {r["gene_id"]: r for r in cands}

    print(f"Candidates: {len(cands)}  cells: {len(cells)}")
    snp_pos = None
    if not args.skip_snp_pos:
        snp_path = args.bryois_dir / "snp_pos.txt.gz"
        print(f"Loading snp_pos: {snp_path}")
        snp_pos = load_snp_pos(snp_path)
        print(f"  snp_pos entries: {len(snp_pos):,}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    long_rows: list[dict[str, Any]] = []
    # matrices: gene_id -> cell -> value
    mat_plog: dict[str, dict[str, float]] = {g: {} for g in gene_ids}
    mat_bin: dict[str, dict[str, int]] = {g: {} for g in gene_ids}

    for cell in cells:
        print(f"[{cell}] extracting …")
        tc = time.time()
        buckets = extract_for_cell(cell, args.bryois_dir, gene_ids, gene_chr)
        print(f"  genes with any SNP: {len(buckets)}  ({time.time()-tc:.1f}s)")

        cell_hits = args.out_dir / "by_celltype" / cell
        cell_hits.mkdir(parents=True, exist_ok=True)
        hit_rows = []

        for gid in sorted(gene_ids, key=lambda g: int(id_to_row[g].get("rank_mig") or 999)):
            crow = id_to_row[gid]
            sym = crow["gene_symbol"]
            snps = buckets.get(gid, [])
            summ = summarize_snps(snps)
            mat_plog[gid][cell] = summ["neglog10_top_p"]
            mat_bin[gid][cell] = summ["has_usable_eqtl"]

            long_rows.append(
                {
                    "rank_mig": crow.get("rank_mig", ""),
                    "gene_symbol": sym,
                    "gene_id": gid,
                    "chr": gene_chr.get(gid, crow.get("chr", "")),
                    "cell_type": cell,
                    "n_snps_cis": summ["n_snps_cis"],
                    "n_sig_snps": summ["n_sig_snps"],
                    "top_snp": summ["top_snp"],
                    "top_p": summ["top_p"],
                    "top_beta": summ["top_beta"],
                    "top_se": summ["top_se"],
                    "top_distance": summ["top_distance"],
                    "neglog10_top_p": f"{summ['neglog10_top_p']:.6g}"
                    if summ["n_snps_cis"]
                    else "0",
                    "has_usable_eqtl": summ["has_usable_eqtl"],
                    "has_sig_eqtl": summ["has_sig_eqtl"],
                    "module": crow.get("module", ""),
                    "screen_priority": crow.get("screen_priority", ""),
                    "bryois_symbol": summ["bryois_symbol"],
                }
            )
            if summ["n_snps_cis"] > 0:
                hit_rows.append(
                    {
                        "gene_symbol": sym,
                        "gene_id": gid,
                        "n_snps_cis": summ["n_snps_cis"],
                        "n_sig_snps": summ["n_sig_snps"],
                        "top_snp": summ["top_snp"],
                        "top_p": summ["top_p"],
                        "has_usable_eqtl": summ["has_usable_eqtl"],
                    }
                )
            if not args.skip_pair_files and snps:
                write_pair_file(
                    args.out_dir,
                    sym,
                    gid,
                    cell,
                    snps,
                    snp_pos,
                    {
                        "top_snp": summ["top_snp"],
                        "top_p": summ["top_p"],
                        "has_usable_eqtl": summ["has_usable_eqtl"],
                        "chr": gene_chr.get(gid, ""),
                    },
                )

        hit_path = cell_hits / "hits.tsv"
        with hit_path.open("w", newline="") as f:
            fields = [
                "gene_symbol",
                "gene_id",
                "n_snps_cis",
                "n_sig_snps",
                "top_snp",
                "top_p",
                "has_usable_eqtl",
            ]
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(sorted(hit_rows, key=lambda r: float(r["top_p"] or 1)))

    # Long table
    long_path = args.out_dir / "MIGRAINE.gene_cell_long.tsv"
    long_fields = [
        "rank_mig",
        "gene_symbol",
        "gene_id",
        "chr",
        "cell_type",
        "n_snps_cis",
        "n_sig_snps",
        "top_snp",
        "top_p",
        "top_beta",
        "top_se",
        "top_distance",
        "neglog10_top_p",
        "has_usable_eqtl",
        "has_sig_eqtl",
        "module",
        "screen_priority",
        "bryois_symbol",
    ]
    with long_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=long_fields, delimiter="\t")
        w.writeheader()
        w.writerows(long_rows)

    # Wide matrices (gene order by rank)
    ordered = sorted(cands, key=lambda r: int(r.get("rank_mig") or 999))
    for kind, mat, cast in [
        ("plog", mat_plog, lambda v: f"{v:.6g}"),
        ("binary", mat_bin, lambda v: str(int(v))),
    ]:
        path = args.out_dir / f"MIGRAINE.gene_cell_matrix_{kind}.tsv"
        with path.open("w", newline="") as f:
            fields = ["rank_mig", "gene_symbol", "gene_id"] + cells
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            w.writeheader()
            for r in ordered:
                gid = r["gene_id"]
                row = {
                    "rank_mig": r.get("rank_mig", ""),
                    "gene_symbol": r["gene_symbol"],
                    "gene_id": gid,
                }
                for c in cells:
                    row[c] = cast(mat[gid].get(c, 0))
                w.writerow(row)

    # Compact hits summary
    hits_path = args.out_dir / "MIGRAINE.bryois_hits.tsv"
    with hits_path.open("w", newline="") as f:
        fields = [
            "rank_mig",
            "gene_symbol",
            "gene_id",
            "n_cells_with_snps",
            "n_cells_usable",
            "best_cell",
            "best_p",
            "usable_cells",
        ]
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        by_gene: dict[str, list] = defaultdict(list)
        for row in long_rows:
            by_gene[row["gene_id"]].append(row)
        for r in ordered:
            gid = r["gene_id"]
            rows = by_gene[gid]
            with_snps = [x for x in rows if int(x["n_snps_cis"]) > 0]
            usable = [x for x in rows if int(x["has_usable_eqtl"]) == 1]
            best = min(
                with_snps,
                key=lambda x: float(x["top_p"]),
            ) if with_snps else None
            w.writerow(
                {
                    "rank_mig": r.get("rank_mig", ""),
                    "gene_symbol": r["gene_symbol"],
                    "gene_id": gid,
                    "n_cells_with_snps": len(with_snps),
                    "n_cells_usable": len(usable),
                    "best_cell": best["cell_type"] if best else "",
                    "best_p": best["top_p"] if best else "",
                    "usable_cells": ",".join(x["cell_type"] for x in usable),
                }
            )

    readme = args.out_dir / "README.md"
    n_usable_pairs = sum(1 for r in long_rows if int(r["has_usable_eqtl"]) == 1)
    readme.write_text(
        f"""# 08_Bryois_eQTL — Part2 Step2 (brain cell-type eQTL resource)

## Scope
- Phenotype: MIGRAINE TWAS candidates (`n_methods_bonf≥2`, all genes equal)
- Cells: {", ".join(cells)}
- Source: `data/02_Bryois_brain_eQTL/` (Bryois et al. cis-eQTL; already cis-filtered)

## Bryois file schema
Whitespace-separated, no header: `geneSymbol_ENSG  rsID  distance_to_TSS  pvalue  beta`

## Thresholds
- `has_usable_eqtl = 1` if gene has cis SNPs in that cell (`n_snps_cis ≥ {MIN_SNPS_USABLE}`) → **Step3 coloc gate**
- `has_sig_eqtl = 1` if `top_p < {P_SIG:g}` (strong nominal hit; for annotation)
- `n_sig_snps`: count of SNPs with `p < {P_SIG:g}`
- File prefixes differ by cell (e.g. `Endothelial.cells.`, `Excitatory.neurons.`, `OPCs...COPs.`)

## Outputs
| File | Meaning |
|------|---------|
| `MIGRAINE.gene_cell_long.tsv` | gene × cell long table |
| `MIGRAINE.gene_cell_matrix_plog.tsv` | wide matrix of `-log10(top_p)` |
| `MIGRAINE.gene_cell_matrix_binary.tsv` | wide matrix of `has_usable_eqtl` (0/1; tested in cell) |
| `MIGRAINE.bryois_hits.tsv` | per-gene usable-cell summary |
| `by_pair/{{SYMBOL}}__{{Cell}}/eqtl.cis.tsv.gz` | SNP-level input for coloc/MR/SMR |
| `by_celltype/{{Cell}}/hits.tsv` | per-cell hit list |

## Narrative note
Do **not** drop known migraine loci here. Subset rows only when plotting heatmaps.

Usable gene×cell pairs: **{n_usable_pairs}** / {len(long_rows)}  
Runtime: {time.time()-t0:.1f}s
""",
        encoding="utf-8",
    )

    print(f"Wrote {long_path}")
    print(f"Wrote matrices + bryois_hits + README")
    print(f"Usable pairs: {n_usable_pairs} / {len(long_rows)}")
    print(f"Done in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
