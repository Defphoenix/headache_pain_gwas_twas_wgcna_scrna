#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""SLC25A38 innovation pack — Approach 3: cis-PheWAS + locus→mech bridge.

Instruments:
  - primary: rs3772146 (Exc SMR topSNP)
  - secondary: independent Bryois cis SNPs for SLC25A38 (p<1e-4, 250kb clump across cells)

Scan OpenGWAS batches: met-d, met-a, met-c, plus curated iron/RBC/folate/B6 IDs.
Then for PheWAS hits (p<1e-5) and for curated mech traits, estimate locus→trait (Wald/IVW).

Outputs: data/08_results/20_SLC25A38_mechanism/02_cis_PheWAS/ and 03_locus_to_mech/
"""
from __future__ import annotations

import argparse
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
PAIR_GLOB = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_OUT = ROOT / "data/08_results/20_SLC25A38_mechanism"
API = "https://api.opengwas.io/api"
PRIMARY_SNP = "rs3772146"

# curated mech IDs (same philosophy as script 38)
CURATED = [
    "met-d-Gly", "met-d-Gln", "met-d-Total_BCAA", "met-d-His", "met-d-Tyr",
    "met-d-Lactate", "met-d-Glucose", "met-d-Citrate",
    "ukb-b-11349", "ukb-b-7864", "ieu-a-1073",
    "ieu-a-1049", "ieu-a-1050",
    "ukb-d-30010_irnt", "ukb-d-30020_irnt", "ukb-d-30040_irnt", "ukb-d-30050_irnt",
]


def load_jwt() -> str:
    if os.environ.get("OPENGWAS_JWT"):
        return os.environ["OPENGWAS_JWT"].strip()
    p = ROOT / ".opengwas_jwt"
    return p.read_text().strip().splitlines()[0].strip()


def api_post(path: str, jwt: str, payload: dict, retries: int = 5):
    headers = {"Authorization": f"Bearer {jwt}"}
    last = None
    for i in range(retries):
        r = requests.post(f"{API}{path}", json=payload, headers=headers, timeout=300)
        last = r
        if r.status_code == 429:
            time.sleep(int(r.headers.get("Retry-After", 25)))
            continue
        if r.status_code >= 500:
            time.sleep(5 * (i + 1))
            continue
        r.raise_for_status()
        return r.json()
    last.raise_for_status()
    return last.json()


def parse_chr_bp(s: str):
    try:
        c, b = str(s).split(":")
        return int(c.replace("chr", "")), int(b)
    except Exception:
        return 0, 0


def collect_locus_ivs(pmax: float = 1e-4, kb: int = 250) -> pd.DataFrame:
    rows = []
    for d in sorted(PAIR_GLOB.glob("SLC25A38__*")):
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        eq = pd.read_csv(fp, sep="\t", compression="gzip")
        eq = eq[eq["pval"] < pmax]
        cell = d.name.split("__", 1)[-1]
        for r in eq.itertuples(index=False):
            chrom, bp = parse_chr_bp(r.snp_hg38)
            rows.append({
                "SNP": str(r.snp), "pval": float(r.pval), "beta": float(r.beta), "se": float(r.se),
                "ea": str(r.effect_allele), "nea": str(r.other_allele),
                "chr": chrom, "bp": bp, "cell": cell,
            })
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    # best p across cells
    best = df.sort_values("pval").drop_duplicates("SNP")
    # distance clump
    keep = []
    for r in best.sort_values("pval").itertuples(index=False):
        if any(r.chr == k["chr"] and abs(r.bp - k["bp"]) < kb * 1000 for k in keep):
            continue
        keep.append(r._asdict() if hasattr(r, "_asdict") else {
            "SNP": r.SNP, "pval": r.pval, "beta": r.beta, "se": r.se,
            "ea": r.ea, "nea": r.nea, "chr": r.chr, "bp": r.bp, "cell": r.cell,
        })
    return pd.DataFrame(keep)


def alleles_flip(ea1, nea1, ea2, nea2):
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    return None


def norm_sf(z):
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--phewas_p", type=float, default=1e-5)
    args = ap.parse_args()
    phewas_dir = args.outdir / "02_cis_PheWAS"
    locus_dir = args.outdir / "03_locus_to_mech"
    phewas_dir.mkdir(parents=True, exist_ok=True)
    locus_dir.mkdir(parents=True, exist_ok=True)

    jwt = load_jwt()
    ivs = collect_locus_ivs()
    ivs.to_csv(locus_dir / "locus_ivs_clumped.tsv", sep="\t", index=False)
    print(f"Locus IVs (clumped): {len(ivs)}")
    print(ivs[["SNP", "pval", "cell", "chr", "bp"]].to_string(index=False))

    # --- PheWAS for primary SNP ---
    print(f"PheWAS {PRIMARY_SNP} …")
    try:
        ph = api_post("/phewas", jwt, {
            "variant": PRIMARY_SNP,
            "pval": args.phewas_p,
            "batch": ["met-d", "met-a", "met-c", "ukb-b", "ukb-d", "ieu-a", "ebi-a"],
        })
    except Exception as e:
        print(f"phewas fail: {e}")
        ph = []
    ph_df = pd.DataFrame(ph) if ph else pd.DataFrame()
    if len(ph_df):
        ph_df.to_csv(phewas_dir / f"{PRIMARY_SNP}.phewas.tsv.gz", sep="\t", index=False, compression="gzip")
        # annotate axis hints
        def axis_hint(trait, id_):
            t = f"{trait} {id_}".lower()
            if any(k in t for k in ["glycine", "serine", "glutamine", "bcaa", "histidine", "tyrosine", "alanine"]):
                return "glycine_aa"
            if any(k in t for k in ["folate", "homocyst", "b12", "cobalamin", "methyl"]):
                return "folate_onecarbon"
            if any(k in t for k in ["vitamin b6", "pyridox", "b6"]):
                return "b6_plp"
            if any(k in t for k in ["iron", "ferritin", "haemoglobin", "hemoglobin", "red blood", "erythrocyte", "mcv", "mch", "transferrin", "heme"]):
                return "iron_heme_rbc"
            if any(k in t for k in ["lactate", "glucose", "citrate", "pyruvate", "mitochond"]):
                return "energy_mito"
            return "other"
        trait_col = "trait" if "trait" in ph_df.columns else ("phenotype" if "phenotype" in ph_df.columns else None)
        id_col = "id" if "id" in ph_df.columns else None
        if trait_col and id_col:
            ph_df["axis_hint"] = [axis_hint(a, b) for a, b in zip(ph_df[trait_col], ph_df[id_col])]
            ph_df.to_csv(phewas_dir / f"{PRIMARY_SNP}.phewas.tsv.gz", sep="\t", index=False, compression="gzip")
            focus = ph_df[ph_df["axis_hint"] != "other"].copy()
            focus.to_csv(phewas_dir / f"{PRIMARY_SNP}.phewas_five_axes.tsv", sep="\t", index=False)
            print(f"PheWAS hits: {len(ph_df)}; five-axis related: {len(focus)}")
            print(focus.groupby("axis_hint").size().to_string() if len(focus) else "none")
        else:
            print("PheWAS columns:", ph_df.columns.tolist())
    else:
        print("No PheWAS hits at threshold")
        (phewas_dir / "README.md").write_text(
            f"No PheWAS associations for {PRIMARY_SNP} at p<{args.phewas_p} in scanned batches.\n"
        )

    # --- locus → curated mech traits ---
    snps = ivs["SNP"].astype(str).tolist()
    if PRIMARY_SNP not in snps:
        # ensure primary included even if not in clump set from all cells
        snps = [PRIMARY_SNP] + snps
    # associations for all curated IDs in one/few calls
    rows = []
    # batch curated ids
    try:
        assoc = api_post("/associations", jwt, {"variant": snps, "id": CURATED, "proxies": 1})
    except Exception as e:
        print(f"assoc curated fail: {e}")
        assoc = []
    adf = pd.DataFrame(assoc) if assoc else pd.DataFrame()
    if len(adf):
        adf.to_csv(locus_dir / "locus_assoc_curated_raw.tsv.gz", sep="\t", index=False, compression="gzip")
        ivmap = ivs.set_index("SNP") if len(ivs) else pd.DataFrame()
        for mid, sub in adf.groupby("id"):
            bx, by, sex, sey, used = [], [], [], [], []
            for r in sub.itertuples(index=False):
                rs = str(r.rsid)
                if rs in ivmap.index:
                    iv = ivmap.loc[rs]
                    if isinstance(iv, pd.DataFrame):
                        iv = iv.iloc[0]
                    flip = alleles_flip(iv["ea"], iv["nea"], r.ea, r.nea)
                    if flip is None:
                        continue
                    bx.append(float(iv["beta"]))
                    sex.append(float(iv["se"]))
                    by.append(float(r.beta) * flip)
                    sey.append(float(r.se))
                    used.append(rs)
                elif rs == PRIMARY_SNP and len(ivs):
                    # use Exc beta for primary if present in ivs
                    hit = ivs[ivs["SNP"] == PRIMARY_SNP]
                    if len(hit):
                        iv = hit.iloc[0]
                        flip = alleles_flip(iv["ea"], iv["nea"], r.ea, r.nea)
                        if flip is None:
                            continue
                        bx.append(float(iv["beta"]))
                        sex.append(float(iv["se"]))
                        by.append(float(r.beta) * flip)
                        sey.append(float(r.se))
                        used.append(rs)
            if not bx:
                continue
            bx = np.asarray(bx, dtype=float)
            by = np.asarray(by, dtype=float)
            sex = np.asarray(sex, dtype=float)
            sey = np.asarray(sey, dtype=float)
            if len(bx) == 1:
                ratio = by[0] / bx[0]
                se = math.sqrt((sey[0] / bx[0]) ** 2 + (by[0] * sex[0] / bx[0] ** 2) ** 2)
                method, b, se, p = "Wald", float(ratio), float(se), norm_sf(ratio / se)
            else:
                w = 1.0 / (sey / bx) ** 2
                b = float(np.sum(w * (by / bx)) / np.sum(w))
                se = float(math.sqrt(1.0 / np.sum(w)))
                method, p = "IVW", norm_sf(b / se)
            rows.append({
                "mediator_id": mid,
                "trait": sub.iloc[0].get("trait", ""),
                "method": method,
                "n_IV": int(len(bx)),
                "beta": b,
                "se": se,
                "pval": p,
                "snps": ",".join(used),
            })
            print(f"locus→{mid}: nIV={len(bx)} p={p:.3g}")

    loc = pd.DataFrame(rows)
    loc.to_csv(locus_dir / "locus_to_mech_traits.tsv", sep="\t", index=False)

    # add PheWAS five-axis IDs if any new
    if len(ph_df) and "id" in ph_df.columns and "axis_hint" in ph_df.columns:
        extra_ids = ph_df.loc[ph_df["axis_hint"] != "other", "id"].astype(str).unique().tolist()
        extra_ids = [i for i in extra_ids if i not in CURATED][:30]
        if extra_ids:
            print(f"Extra PheWAS axis IDs: {len(extra_ids)}")
            try:
                assoc2 = api_post("/associations", jwt, {"variant": snps, "id": extra_ids, "proxies": 1})
                adf2 = pd.DataFrame(assoc2) if assoc2 else pd.DataFrame()
                if len(adf2):
                    adf2.to_csv(locus_dir / "locus_assoc_phewas_extra_raw.tsv.gz", sep="\t", index=False, compression="gzip")
            except Exception as e:
                print(f"extra assoc fail: {e}")

    (phewas_dir / "README.md").write_text(
        f"# 02_cis_PheWAS\n\nPrimary instrument: `{PRIMARY_SNP}` (SLC25A38 Exc SMR).\n"
        f"p threshold: {args.phewas_p}. Batches: met-d/a/c, ukb-b/d, ieu-a, ebi-a.\n"
    )
    (locus_dir / "README.md").write_text(
        "# 03_locus_to_mech\n\nBryois-clumped cis IVs → curated mechanism traits.\n"
        "Main: `locus_to_mech_traits.tsv`, `locus_ivs_clumped.tsv`.\n"
    )
    print("Done PheWAS + locus→mech")


if __name__ == "__main__":
    main()
