#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 extra: gene → metabolite → migraine mediation (OpenGWAS met-d + FinnGen).

OpenGWAS JWT: env OPENGWAS_JWT or file project/newheadache/.opengwas_jwt
Gene IVs: Bryois cis eQTL p<1e-4, 250 kb distance clump (per gene, best cell SNPs pooled).
"""
from __future__ import annotations

import argparse
import os
import time
from math import erfc
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/18_mediation_MR/A_metabolite"
API = "https://api.opengwas.io/api"

MET_IDS = [
    "met-d-Gly",
    "met-d-GlycA",
    "met-d-Glucose",
    "met-d-Lactate",
    "met-d-Total_BCAA",
    "met-d-Alanine",
    "met-d-Gln",
    "met-d-His",
    "met-d-Tyr",
    "met-d-L_LDL_L",
    "met-d-M_LDL_L",
    "met-d-S_LDL_L",
    "met-d-L_HDL_L",
    "met-d-TG",
    "met-d-Phosphoglyc",
    "met-d-Total_C",
    "met-d-LDL_C",
    "met-d-HDL_C",
    "met-d-ApoB",
    "met-d-ApoA1",
]


def load_jwt() -> str | None:
    if os.environ.get("OPENGWAS_JWT"):
        return os.environ["OPENGWAS_JWT"].strip()
    path = os.environ.get("OPENGWAS_JWT_FILE")
    cands = []
    if path:
        cands.append(Path(path))
    cands += [ROOT / ".opengwas_jwt", Path.home() / ".opengwas_jwt"]
    for p in cands:
        if p.is_file():
            tok = p.read_text().strip().splitlines()[0].strip()
            if tok and "REPLACE" not in tok and tok.lower() != "xxx":
                return tok
    return None


def api_post(path: str, jwt: str, payload: dict, retries: int = 4):
    headers = {"Authorization": f"Bearer {jwt}"}
    last = None
    for i in range(retries):
        r = requests.post(f"{API}{path}", json=payload, headers=headers, timeout=300)
        last = r
        if r.status_code == 429:
            wait = int(r.headers.get("Retry-After", 20))
            print(f"  429 rate limit, sleep {wait}s")
            time.sleep(wait)
            continue
        if r.status_code >= 500:
            time.sleep(5 * (i + 1))
            continue
        r.raise_for_status()
        return r.json()
    last.raise_for_status()
    return last.json()


def alleles_match_flip(ea1, nea1, ea2, nea2):
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    return None


def parse_chr_bp(snp_hg38: str) -> tuple[int, int]:
    # chr11:113240058
    try:
        chrom, bp = str(snp_hg38).split(":")
        chrom = chrom.replace("chr", "")
        return int(chrom), int(bp)
    except Exception:
        return 0, 0


def distance_clump(snps: list[dict], kb: int = 250) -> list[dict]:
    snps = sorted(snps, key=lambda x: x["pval"])
    keep = []
    for s in snps:
        if any(s["chr"] == k["chr"] and abs(s["bp"] - k["bp"]) < kb * 1000 for k in keep):
            continue
        keep.append(s)
    return keep


def wald(bx, by, sex, sey):
    ratio = by / bx
    se = np.sqrt((sey / bx) ** 2 + (by * sex / bx**2) ** 2)
    z = ratio / se
    p = erfc(abs(z) / np.sqrt(2.0))
    return float(ratio), float(se), float(p)


def ivw(bx, by, sey):
    w = 1.0 / (sey / bx) ** 2
    beta = np.sum(w * (by / bx)) / np.sum(w)
    se = np.sqrt(1.0 / np.sum(w))
    z = beta / se
    p = erfc(abs(z) / np.sqrt(2.0))
    return float(beta), float(se), float(p)


def load_gwas_for_snps(gwas_path: Path, snps: set[str]) -> dict:
    out = {}
    if not snps:
        return out
    usecols = ["SNP", "EA", "NEA", "BETA", "SE", "P", "BP", "CHR"]
    for chunk in pd.read_csv(
        gwas_path,
        sep="\t",
        compression="gzip",
        usecols=usecols,
        chunksize=500_000,
        dtype={"SNP": str},
    ):
        sub = chunk[chunk["SNP"].isin(snps)]
        for r in sub.itertuples(index=False):
            if r.SNP not in out:
                out[r.SNP] = r
    return out


def collect_gene_ivs(pair_dir: Path, genes: set[str], pmax: float = 1e-4) -> dict[str, list[dict]]:
    """Return gene -> list of IV dicts (clumped)."""
    raw: dict[str, list[dict]] = {g: [] for g in genes}
    for d in sorted(pair_dir.iterdir()):
        if not d.is_dir():
            continue
        gene = d.name.split("__")[0]
        if gene not in genes:
            continue
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        eq = pd.read_csv(fp, sep="\t", compression="gzip")
        eq = eq[eq["pval"] < pmax]
        if eq.empty:
            continue
        for r in eq.itertuples(index=False):
            chrom, bp = parse_chr_bp(getattr(r, "snp_hg38", ""))
            raw[gene].append(
                {
                    "SNP": str(r.snp),
                    "pval": float(r.pval),
                    "beta": float(r.beta),
                    "se": float(r.se),
                    "chr": chrom,
                    "bp": bp,
                    "ea": str(r.effect_allele),
                    "nea": str(r.other_allele),
                    "cell": d.name.split("__", 1)[-1],
                }
            )
    out = {}
    for gene, lst in raw.items():
        if not lst:
            continue
        # keep best pval per SNP across cells
        best = {}
        for s in lst:
            if s["SNP"] not in best or s["pval"] < best[s["SNP"]]["pval"]:
                best[s["SNP"]] = s
        out[gene] = distance_clump(list(best.values()), 250)
    return out


def mr_from_aligned(bx, by, sex, sey):
    bx, by, sex, sey = map(np.asarray, (bx, by, sex, sey),)
    if len(bx) == 0:
        return None
    if len(bx) == 1:
        b, se, p = wald(bx[0], by[0], sex[0], sey[0])
        return "Wald", 1, b, se, p
    b, se, p = ivw(bx, by, sey)
    return "IVW", int(len(bx)), b, se, p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--met_ids", nargs="*", default=MET_IDS)
    ap.add_argument("--genes", nargs="*", default=None, help="optional gene symbol subset")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    jwt = load_jwt()
    if not jwt:
        (args.outdir / "README.md").write_text(
            "# BLOCKED: no OpenGWAS JWT\nPut token in `.opengwas_jwt`.\n"
        )
        raise SystemExit("No JWT")

    cand = pd.read_csv(DEFAULT_CAND, sep="\t")
    if args.genes:
        cand = cand[cand["gene_symbol"].isin(args.genes)]
    genes = set(cand["gene_symbol"].astype(str))
    print(f"Genes: {len(genes)}; mediators: {len(args.met_ids)}")

    # ----- M → Y -----
    med_out_rows = []
    all_top_snps: set[str] = set()
    tops_cache: dict[str, list] = {}
    for mid in args.met_ids:
        try:
            tops = api_post("/tophits", jwt, {"id": [mid], "clump": 1})
        except Exception as e:
            print(f"tophits fail {mid}: {e}")
            continue
        if not isinstance(tops, list) or not tops:
            print(f"no tophits {mid}")
            continue
        tops_cache[mid] = tops
        all_top_snps.update(t["rsid"] for t in tops if t.get("rsid"))
        print(f"tophits {mid}: {len(tops)}")
        time.sleep(0.2)

    print(f"Loading FinnGen for {len(all_top_snps)} mediator IVs …")
    gwas = load_gwas_for_snps(DEFAULT_GWAS, all_top_snps)
    print(f"  matched {len(gwas)}")

    for mid, tops in tops_cache.items():
        bx, by, sex, sey, used = [], [], [], [], []
        for t in tops:
            rs = t.get("rsid")
            if not rs or rs not in gwas:
                continue
            g = gwas[rs]
            flip = alleles_match_flip(t.get("ea"), t.get("nea"), g.EA, g.NEA)
            if flip is None:
                continue
            bx.append(float(t["beta"]))
            sex.append(float(t["se"]))
            by.append(float(g.BETA) * flip)
            sey.append(float(g.SE))
            used.append(rs)
        res = mr_from_aligned(bx, by, sex, sey)
        if res is None:
            print(f"M→Y {mid}: no overlapping IVs")
            continue
        method, n_iv, b, se, p = res
        med_out_rows.append(
            {
                "mediator_id": mid,
                "trait": tops[0].get("trait"),
                "method": method,
                "n_IV": n_iv,
                "beta": b,
                "se": se,
                "pval": p,
                "snps": ",".join(used[:30]),
            }
        )
        print(f"M→Y {mid}: nIV={n_iv} beta={b:.4g} p={p:.3g}")

    med_out = pd.DataFrame(med_out_rows)
    med_out.to_csv(args.outdir / "mediator_to_migraine.tsv", sep="\t", index=False)

    # ----- gene → M -----
    gene_ivs = collect_gene_ivs(DEFAULT_PAIR, genes)
    print(f"Genes with IVs: {len(gene_ivs)}")
    gene_med_rows = []
    for gene, ivs in sorted(gene_ivs.items()):
        snps = [x["SNP"] for x in ivs]
        if not snps:
            continue
        iv_df = pd.DataFrame(ivs)
        try:
            assoc = api_post(
                "/associations",
                jwt,
                {"variant": snps, "id": list(args.met_ids), "proxies": 0},
            )
        except Exception as e:
            print(f"assoc fail {gene}: {e}")
            continue
        if not assoc:
            print(f"gene→M {gene}: empty assoc")
            continue
        adf = pd.DataFrame(assoc)
        if adf.empty or "rsid" not in adf.columns:
            print(f"gene→M {gene}: bad assoc payload")
            continue
        for mid, sub in adf.groupby("id"):
            bx, by, sex, sey = [], [], [], []
            for r in sub.itertuples(index=False):
                hit = iv_df[iv_df["SNP"] == str(r.rsid)]
                if hit.empty:
                    continue
                iv = hit.iloc[0]
                flip = alleles_match_flip(iv["ea"], iv["nea"], r.ea, r.nea)
                if flip is None:
                    continue
                try:
                    bx.append(float(iv["beta"]))
                    sex.append(float(iv["se"]))
                    by.append(float(r.beta) * flip)
                    sey.append(float(r.se))
                except Exception:
                    continue
            res = mr_from_aligned(bx, by, sex, sey)
            if res is None:
                continue
            method, n_iv, b, se, p = res
            gene_med_rows.append(
                {
                    "gene_symbol": gene,
                    "mediator_id": mid,
                    "method": method,
                    "n_IV": n_iv,
                    "beta": b,
                    "se": se,
                    "pval": p,
                }
            )
        print(f"gene→M {gene}: n_iv={len(snps)} rows_added={sum(1 for x in gene_med_rows if x['gene_symbol']==gene)}")
        time.sleep(0.3)

    gene_med = pd.DataFrame(gene_med_rows)
    gene_med.to_csv(args.outdir / "gene_to_mediator.tsv", sep="\t", index=False)

    # ----- two-step -----
    if len(gene_med) and len(med_out):
        g2m = gene_med.rename(columns={"beta": "beta_g2m", "se": "se_g2m", "pval": "pval_g2m", "n_IV": "n_IV_g2m", "method": "method_g2m"})
        m2y = med_out.rename(columns={"beta": "beta_m2y", "se": "se_m2y", "pval": "pval_m2y", "n_IV": "n_IV_m2y", "method": "method_m2y"})
        tw = g2m.merge(
            m2y[["mediator_id", "trait", "beta_m2y", "se_m2y", "pval_m2y", "n_IV_m2y", "method_m2y"]],
            on="mediator_id",
            how="inner",
        )
        tw["beta_indirect"] = tw["beta_g2m"] * tw["beta_m2y"]
        tw["se_indirect"] = np.sqrt((tw["beta_m2y"] * tw["se_g2m"]) ** 2 + (tw["beta_g2m"] * tw["se_m2y"]) ** 2)
        z = tw["beta_indirect"] / tw["se_indirect"].replace(0, np.nan)
        tw["pval_indirect"] = [erfc(abs(float(zz)) / np.sqrt(2.0)) if pd.notna(zz) else np.nan for zz in z]
        tw = tw.sort_values(["gene_symbol", "pval_indirect"])
        tw.to_csv(args.outdir / "twostep_indirect.tsv", sep="\t", index=False)
        # gene-level best
        best = tw.sort_values("pval_indirect").groupby("gene_symbol", as_index=False).first()
        best.to_csv(args.outdir / "twostep_best_per_gene.tsv", sep="\t", index=False)
        print(f"two-step pairs: {len(tw)}; genes with any path: {best.shape[0]}")

    (args.outdir / "README.md").write_text(
        "# A_metabolite — gene → met-d → FinnGen MIGRAINE\n\n"
        "Two-step product of coefficients.\n"
        "- IVs gene→M: Bryois cis (p<1e-4, 250kb clump)\n"
        "- IVs M→Y: OpenGWAS tophits (clumped)\n"
        "- Outcome: local FinnGen MIGRAINE\n"
        "Main: `twostep_indirect.tsv`, `twostep_best_per_gene.tsv`\n"
    )
    print("Done →", args.outdir)


if __name__ == "__main__":
    main()
