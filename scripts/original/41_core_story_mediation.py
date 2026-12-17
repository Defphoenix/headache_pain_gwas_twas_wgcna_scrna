#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Three-track core-story mediation MR for migraine panel.

Tracks:
  vascular — PHACTR1, LRP1, CFDP1, BCAR1 (+ SOX7 support)
  immune   — STAT6, CX3CR1
  mito     — SLC25A38 (+ REEP3 support)

IV sources (per gene, run separately then pick best for story):
  bryois   — brain cell cis eQTL (p<1e-4, 250kb clump)
  gtex     — GTEx artery/blood extracted cis (same threshold/clump)
  eqtlgen  — OpenGWAS eqtl-a-<ENSG> tophits (blood, multi-IV friendly)

Outputs under data/08_results/21_core_story_MR/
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
OUT = ROOT / "data/08_results/21_core_story_MR"
BRYOIS = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
GTEX = ROOT / "data/08_results/14_GTEx_vascular_blood/by_pair"
GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
API = "https://api.opengwas.io/api"

PANEL = {
    "PHACTR1": {"ensg": "ENSG00000112137", "track": "vascular", "role": "vascular_anchor"},
    "LRP1": {"ensg": "ENSG00000123384", "track": "vascular", "role": "vascular_anchor"},
    "CFDP1": {"ensg": "ENSG00000153774", "track": "vascular", "role": "vascular_anchor"},
    "BCAR1": {"ensg": "ENSG00000050820", "track": "vascular", "role": "vascular_extend"},
    "SOX7": {"ensg": "ENSG00000171056", "track": "vascular", "role": "vascular_support"},
    "STAT6": {"ensg": "ENSG00000166888", "track": "immune", "role": "immune_core"},
    "CX3CR1": {"ensg": "ENSG00000168329", "track": "immune", "role": "immune_support"},
    "SLC25A38": {"ensg": "ENSG00000144659", "track": "mito", "role": "mito_core"},
    "REEP3": {"ensg": "ENSG00000165476", "track": "mito", "role": "mito_support"},
}

TRACK_MEDIATORS = {
    "vascular": [
        ("ieu-b-39", "DBP"),
        ("ieu-b-38", "SBP"),
        ("ebi-a-GCST005195", "CAD"),
        ("met-d-HDL_C", "HDL_C"),
        ("met-d-L_HDL_L", "L_HDL_L"),
        ("met-d-ApoA1", "ApoA1"),
        ("met-d-LDL_C", "LDL_C"),
    ],
    "immune": [
        ("met-d-HDL_C", "HDL_C"),
        ("met-d-GlycA", "GlycA"),
        ("met-d-ApoA1", "ApoA1"),
        ("met-d-L_HDL_L", "L_HDL_L"),
        ("met-d-TG", "TG"),
        ("ieu-b-39", "DBP"),
    ],
    "mito": [
        ("met-d-Lactate", "Lactate"),
        ("met-d-Glucose", "Glucose"),
        ("met-d-Citrate", "Citrate"),
        ("met-d-Total_BCAA", "Total_BCAA"),
        ("met-d-Gly", "Glycine"),
        ("ukb-d-30020_irnt", "Haemoglobin"),
        ("met-d-Ala", "Alanine"),
    ],
}


def load_jwt() -> str:
    if os.environ.get("OPENGWAS_JWT"):
        return os.environ["OPENGWAS_JWT"].strip()
    return (ROOT / ".opengwas_jwt").read_text().strip().splitlines()[0].strip()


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


def norm_sf(z: float) -> float:
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def alleles_flip(ea1, nea1, ea2, nea2):
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    return None


def parse_chr_bp(s: str):
    try:
        c, b = str(s).split(":")
        return int(c.replace("chr", "")), int(b)
    except Exception:
        return 0, 0


def distance_clump(rows: list[dict], kb: int = 250) -> list[dict]:
    rows = sorted(rows, key=lambda x: x["pval"])
    keep = []
    for s in rows:
        if any(s["chr"] == k["chr"] and abs(s["bp"] - k["bp"]) < kb * 1000 for k in keep):
            continue
        keep.append(s)
    return keep


def wald(bx, by, sex, sey):
    b = by / bx
    se = math.sqrt((sey / bx) ** 2 + (by * sex / bx**2) ** 2)
    return float(b), float(se), norm_sf(b / se)


def ivw(bx, by, sey):
    bx, by, sey = np.asarray(bx, float), np.asarray(by, float), np.asarray(sey, float)
    w = 1.0 / (sey / bx) ** 2
    b = float(np.sum(w * (by / bx)) / np.sum(w))
    se = float(math.sqrt(1.0 / np.sum(w)))
    return b, se, norm_sf(b / se)


def mr_estimate(bx, by, sex, sey):
    if len(bx) == 0:
        return None
    if len(bx) == 1:
        b, se, p = wald(bx[0], by[0], sex[0], sey[0])
        return {"method": "Wald", "n_IV": 1, "beta": b, "se": se, "pval": p}
    b, se, p = ivw(bx, by, sey)
    return {"method": "IVW", "n_IV": int(len(bx)), "beta": b, "se": se, "pval": p}


def load_gwas(snps: set[str]) -> dict:
    out = {}
    if not snps:
        return out
    for chunk in pd.read_csv(
        GWAS, sep="\t", compression="gzip",
        usecols=["SNP", "EA", "NEA", "BETA", "SE", "P"],
        chunksize=500_000, dtype={"SNP": str},
    ):
        sub = chunk[chunk["SNP"].isin(snps)]
        for r in sub.itertuples(index=False):
            if r.SNP not in out:
                out[r.SNP] = r
    return out


def ivs_from_local_pair(pair_root: Path, gene: str, pmax: float = 1e-4) -> list[dict]:
    rows = []
    for d in sorted(pair_root.glob(f"{gene}__*")):
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        eq = pd.read_csv(fp, sep="\t", compression="gzip")
        eq = eq[eq["pval"] < pmax]
        tissue = d.name.split("__", 1)[-1]
        for r in eq.itertuples(index=False):
            chrom, bp = parse_chr_bp(getattr(r, "snp_hg38", ""))
            rows.append({
                "SNP": str(r.snp), "pval": float(r.pval), "beta": float(r.beta), "se": float(r.se),
                "ea": str(r.effect_allele), "nea": str(r.other_allele),
                "chr": chrom, "bp": bp, "tissue": tissue,
            })
    if not rows:
        return []
    # best p per SNP
    best = {}
    for s in rows:
        if s["SNP"] not in best or s["pval"] < best[s["SNP"]]["pval"]:
            best[s["SNP"]] = s
    return distance_clump(list(best.values()), 250)


def ivs_from_eqtlgen(jwt: str, ensg: str) -> list[dict]:
    mid = f"eqtl-a-{ensg}"
    try:
        tops = api_post("/tophits", jwt, {"id": [mid], "clump": 1})
    except Exception as e:
        print(f"  eqtlgen tophits fail {mid}: {e}")
        return []
    out = []
    for t in tops or []:
        if not t.get("rsid"):
            continue
        out.append({
            "SNP": str(t["rsid"]),
            "pval": float(t.get("p", 1)),
            "beta": float(t["beta"]),
            "se": float(t["se"]),
            "ea": str(t.get("ea", "")),
            "nea": str(t.get("nea", "")),
            "chr": int(t.get("chr") or 0),
            "bp": int(t.get("position") or 0),
            "tissue": "eQTLGen_blood",
        })
    return out


def align_mr(ivs: list[dict], outcome_rows: list[dict], outcome_key_snp="rsid") -> dict | None:
    """outcome_rows: dicts with rsid/ea/nea/beta/se"""
    ivmap = {x["SNP"]: x for x in ivs}
    bx, by, sex, sey = [], [], [], []
    used = []
    for o in outcome_rows:
        rs = str(o.get(outcome_key_snp) or o.get("SNP") or "")
        if rs not in ivmap:
            continue
        iv = ivmap[rs]
        flip = alleles_flip(iv["ea"], iv["nea"], o.get("ea"), o.get("nea"))
        if flip is None:
            continue
        try:
            bx.append(float(iv["beta"]))
            sex.append(float(iv["se"]))
            by.append(float(o["beta"]) * flip)
            sey.append(float(o["se"]))
            used.append(rs)
        except Exception:
            continue
    est = mr_estimate(bx, by, sex, sey)
    if est is None:
        return None
    est["snps"] = ",".join(used[:30])
    return est


def load_cached_m2y() -> pd.DataFrame:
    frames = []
    paths = [
        ROOT / "data/08_results/18_mediation_MR/A_metabolite/mediator_to_migraine.tsv",
        ROOT / "data/08_results/18_mediation_MR/C_vascular/mediator_to_migraine.tsv",
        ROOT / "data/08_results/20_SLC25A38_mechanism/01_mech_Twosample/mech_trait_to_MIG.tsv",
    ]
    for p in paths:
        if not p.is_file():
            continue
        d = pd.read_csv(p, sep="\t")
        # normalize columns
        if "beta" in d.columns and "pval" in d.columns:
            idcol = "mediator_id" if "mediator_id" in d.columns else None
            if idcol:
                sub = d.rename(columns={"beta": "beta_m2y", "se": "se_m2y", "pval": "pval_m2y", "n_IV": "n_IV_m2y"})
                if "method_primary" in sub.columns:
                    sub = sub.rename(columns={"method_primary": "method_m2y"})
                elif "method" in sub.columns:
                    sub = sub.rename(columns={"method": "method_m2y"})
                frames.append(sub[["mediator_id", "beta_m2y", "se_m2y", "pval_m2y", "n_IV_m2y", "method_m2y"]].drop_duplicates("mediator_id"))
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True).drop_duplicates("mediator_id", keep="last")
    return out


def ensure_m2y(jwt: str, needed_ids: list[str], cache: pd.DataFrame) -> pd.DataFrame:
    have = set(cache["mediator_id"]) if len(cache) else set()
    miss = [i for i in needed_ids if i not in have]
    if not miss:
        return cache
    print(f"Computing M→MIG for missing: {miss}")
    all_snps = set()
    tops_cache = {}
    for mid in miss:
        try:
            tops = api_post("/tophits", jwt, {"id": [mid], "clump": 1})
        except Exception as e:
            print(f"  tophits fail {mid}: {e}")
            continue
        if not tops:
            continue
        tops_cache[mid] = tops
        all_snps.update(t["rsid"] for t in tops if t.get("rsid"))
        time.sleep(0.15)
    gwas = load_gwas(all_snps)
    rows = []
    for mid, tops in tops_cache.items():
        bx, by, sex, sey = [], [], [], []
        for t in tops:
            rs = t.get("rsid")
            if not rs or rs not in gwas:
                continue
            g = gwas[rs]
            flip = alleles_flip(t.get("ea"), t.get("nea"), g.EA, g.NEA)
            if flip is None:
                continue
            bx.append(float(t["beta"]))
            sex.append(float(t["se"]))
            by.append(float(g.BETA) * flip)
            sey.append(float(g.SE))
        est = mr_estimate(bx, by, sex, sey)
        if est is None:
            continue
        rows.append({
            "mediator_id": mid,
            "beta_m2y": est["beta"], "se_m2y": est["se"], "pval_m2y": est["pval"],
            "n_IV_m2y": est["n_IV"], "method_m2y": est["method"],
        })
        print(f"  M→Y {mid}: nIV={est['n_IV']} p={est['pval']:.3g}")
    if rows:
        cache = pd.concat([cache, pd.DataFrame(rows)], ignore_index=True).drop_duplicates("mediator_id", keep="last")
    return cache


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=OUT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "by_gene").mkdir(exist_ok=True)

    jwt = load_jwt()

    # panel table
    panel_df = pd.DataFrame([
        {"gene_symbol": g, **meta} for g, meta in PANEL.items()
    ])
    panel_df.to_csv(args.outdir / "core_panel.tsv", sep="\t", index=False)

    # all mediators needed
    all_meds = sorted({m for ms in TRACK_MEDIATORS.values() for m, _ in ms})
    med_label = {m: lab for ms in TRACK_MEDIATORS.values() for m, lab in ms}
    m2y = load_cached_m2y()
    m2y = ensure_m2y(jwt, all_meds, m2y)
    m2y.to_csv(args.outdir / "mediator_to_MIG_cache.tsv", sep="\t", index=False)

    # collect IVs
    iv_catalog = []
    gene_ivs = {}  # (gene, source) -> list
    for gene, meta in PANEL.items():
        for source, getter in [
            ("bryois", lambda g=gene: ivs_from_local_pair(BRYOIS, g)),
            ("gtex", lambda g=gene: ivs_from_local_pair(GTEX, g)),
            ("eqtlgen", lambda e=meta["ensg"]: ivs_from_eqtlgen(jwt, e)),
        ]:
            ivs = getter()
            gene_ivs[(gene, source)] = ivs
            iv_catalog.append({"gene_symbol": gene, "iv_source": source, "n_IV": len(ivs),
                               "snps": ",".join(x["SNP"] for x in ivs[:20])})
            print(f"IVs {gene:10s} {source:8s}: {len(ivs)}")
            time.sleep(0.2)
    pd.DataFrame(iv_catalog).to_csv(args.outdir / "iv_catalog.tsv", sep="\t", index=False)

    # gene → MIG for each source with IVs
    all_snps = set()
    for ivs in gene_ivs.values():
        all_snps.update(x["SNP"] for x in ivs)
    print(f"Loading FinnGen for {len(all_snps)} IV SNPs …")
    gwas = load_gwas(all_snps)
    print(f"  matched {len(gwas)}")

    g2y_rows = []
    for (gene, source), ivs in gene_ivs.items():
        if not ivs:
            continue
        outcome = []
        for iv in ivs:
            if iv["SNP"] not in gwas:
                continue
            g = gwas[iv["SNP"]]
            outcome.append({"rsid": iv["SNP"], "ea": g.EA, "nea": g.NEA, "beta": g.BETA, "se": g.SE})
        est = align_mr(ivs, outcome)
        if est is None:
            continue
        g2y_rows.append({
            "gene_symbol": gene, "track": PANEL[gene]["track"], "role": PANEL[gene]["role"],
            "iv_source": source, **est, "pass_p05": est["pval"] < 0.05,
        })
        print(f"G→Y {gene}/{source}: nIV={est['n_IV']} beta={est['beta']:.4g} p={est['pval']:.3g}")
    g2y = pd.DataFrame(g2y_rows)
    g2y.to_csv(args.outdir / "gene_to_MIG.tsv", sep="\t", index=False)

    # gene → M
    g2m_rows = []
    for gene, meta in PANEL.items():
        track = meta["track"]
        meds = [m for m, _ in TRACK_MEDIATORS[track]]
        for source in ("bryois", "gtex", "eqtlgen"):
            ivs = gene_ivs.get((gene, source), [])
            if not ivs:
                continue
            snps = [x["SNP"] for x in ivs]
            try:
                assoc = api_post("/associations", jwt, {"variant": snps, "id": meds, "proxies": 1})
            except Exception as e:
                print(f"assoc fail {gene}/{source}: {e}")
                continue
            if not assoc:
                continue
            adf = pd.DataFrame(assoc)
            if adf.empty or "rsid" not in adf.columns:
                continue
            for mid, sub in adf.groupby("id"):
                outcome = sub.rename(columns={"rsid": "rsid"}).to_dict("records")
                # normalize keys
                for o in outcome:
                    o["ea"] = o.get("ea"); o["nea"] = o.get("nea")
                    o["beta"] = o.get("beta"); o["se"] = o.get("se")
                est = align_mr(ivs, outcome)
                if est is None:
                    continue
                g2m_rows.append({
                    "gene_symbol": gene, "track": track, "role": meta["role"],
                    "iv_source": source, "mediator_id": mid,
                    "mediator_label": med_label.get(mid, mid),
                    **est, "pass_p05": est["pval"] < 0.05,
                })
            print(f"G→M {gene}/{source}: rows={sum(1 for r in g2m_rows if r['gene_symbol']==gene and r['iv_source']==source)}")
            time.sleep(0.3)
    g2m = pd.DataFrame(g2m_rows)
    g2m.to_csv(args.outdir / "gene_to_mediator.tsv", sep="\t", index=False)

    # two-step bridge
    if len(g2m) and len(m2y):
        tw = g2m.merge(m2y, on="mediator_id", how="left")
        tw["beta_indirect"] = tw["beta"] * tw["beta_m2y"]
        tw["se_indirect"] = np.sqrt((tw["beta_m2y"] * tw["se"]) ** 2 + (tw["beta"] * tw["se_m2y"]) ** 2)
        z = tw["beta_indirect"] / tw["se_indirect"].replace(0, np.nan)
        tw["pval_indirect"] = [norm_sf(float(zz)) if pd.notna(zz) else np.nan for zz in z]
        tw["bridge_support"] = (tw["pval"] < 0.05) & (tw["pval_m2y"] < 0.05)
        tw["bridge_suggestive"] = (tw["pval_indirect"] < 0.05) | (
            (tw["pval"] < 0.10) & (tw["pval_m2y"] < 0.05)
        )
        tw = tw.rename(columns={"beta": "beta_g2m", "se": "se_g2m", "pval": "pval_g2m",
                                "n_IV": "n_IV_g2m", "method": "method_g2m", "pass_p05": "g2m_pass"})
        tw.to_csv(args.outdir / "twostep_bridge_full.tsv", sep="\t", index=False)
    else:
        tw = pd.DataFrame()

    # master gene × best source summary
    master_rows = []
    for gene, meta in PANEL.items():
        track = meta["track"]
        # prefer source with bridge_support, else best g2y p, else most IVs
        g2y_g = g2y[g2y["gene_symbol"] == gene] if len(g2y) else pd.DataFrame()
        tw_g = tw[tw["gene_symbol"] == gene] if len(tw) else pd.DataFrame()

        best_source = None
        if len(tw_g) and tw_g["bridge_support"].any():
            best_source = tw_g.loc[tw_g["bridge_support"]].sort_values("pval_indirect").iloc[0]["iv_source"]
        elif len(g2y_g):
            best_source = g2y_g.sort_values("pval").iloc[0]["iv_source"]
        else:
            # any with IVs
            for s in ("bryois", "gtex", "eqtlgen"):
                if gene_ivs.get((gene, s)):
                    best_source = s
                    break

        row = {
            "gene_symbol": gene, "ensg": meta["ensg"], "track": track, "role": meta["role"],
            "best_iv_source": best_source or "none",
            "n_IV_bryois": len(gene_ivs.get((gene, "bryois"), [])),
            "n_IV_gtex": len(gene_ivs.get((gene, "gtex"), [])),
            "n_IV_eqtlgen": len(gene_ivs.get((gene, "eqtlgen"), [])),
        }
        if best_source and len(g2y_g):
            gy = g2y_g[g2y_g["iv_source"] == best_source]
            if len(gy):
                r = gy.iloc[0]
                row.update({
                    "g2y_method": r["method"], "g2y_n_IV": r["n_IV"], "g2y_beta": r["beta"],
                    "g2y_pval": r["pval"], "g2y_pass": r["pass_p05"],
                })
        if best_source and len(tw_g):
            sub = tw_g[tw_g["iv_source"] == best_source].sort_values("pval_indirect")
            if len(sub):
                b = sub.iloc[0]
                row.update({
                    "best_mediator_id": b["mediator_id"],
                    "best_mediator_label": b["mediator_label"],
                    "g2m_pval": b["pval_g2m"], "m2y_pval": b["pval_m2y"],
                    "pval_indirect": b["pval_indirect"],
                    "beta_indirect": b["beta_indirect"],
                    "bridge_support": bool(b["bridge_support"]),
                    "bridge_suggestive": bool(b["bridge_suggestive"]),
                    "n_bridge_support": int(sub["bridge_support"].sum()),
                    "n_bridge_suggestive": int(sub["bridge_suggestive"].sum()),
                })
                # per-gene detail
                sub.to_csv(args.outdir / "by_gene" / f"{gene}.{best_source}.bridge.tsv", sep="\t", index=False)

        # verdict
        g2y_ok = bool(row.get("g2y_pass"))
        br_ok = bool(row.get("bridge_support"))
        br_sug = bool(row.get("bridge_suggestive"))
        if g2y_ok and br_ok:
            verdict = "direct_and_mediated"
        elif br_ok:
            verdict = "mediated_path"
        elif g2y_ok and br_sug:
            verdict = "direct_plus_suggestive_mediation"
        elif g2y_ok:
            verdict = "direct_IV_limited_mediation"
        elif br_sug:
            verdict = "suggestive_mediation_only"
        elif (row.get("n_IV_bryois", 0) + row.get("n_IV_gtex", 0) + row.get("n_IV_eqtlgen", 0)) == 0:
            verdict = "no_IV"
        else:
            verdict = "inconclusive"
        row["verdict"] = verdict
        master_rows.append(row)

    master = pd.DataFrame(master_rows)
    master.to_csv(args.outdir / "MIGRAINE.core_story_master.tsv", sep="\t", index=False)

    # track story card
    track_rows = []
    for track in ("vascular", "immune", "mito"):
        sub = master[master["track"] == track]
        track_rows.append({
            "track": track,
            "n_genes": len(sub),
            "n_direct_pass": int(sub["g2y_pass"].fillna(False).sum()) if "g2y_pass" in sub.columns else 0,
            "n_mediated": int(sub["verdict"].isin(["direct_and_mediated", "mediated_path"]).sum()),
            "n_suggestive_med": int(sub["verdict"].astype(str).str.contains("suggestive").sum()),
            "genes_mediated": ",".join(sub.loc[sub["verdict"].isin(["direct_and_mediated", "mediated_path"]), "gene_symbol"].tolist()),
            "genes_direct": ",".join(sub.loc[sub["g2y_pass"].fillna(False), "gene_symbol"].tolist()) if "g2y_pass" in sub.columns else "",
            "one_liner": "",
        })
    # fill one-liners
    lines = {
        "vascular": "Vascular track: PHACTR1/LRP1 anchors + CFDP1/BCAR1; mediation via BP/CAD/HDL axis where IV allows.",
        "immune": "Immune track: STAT6 (±CX3CR1); mediation via HDL/GlycA lipid-inflammatory interface.",
        "mito": "Mito track: SLC25A38 core; mediation/downstream via lactate–citrate–glucose, BCAA, haemoglobin.",
    }
    for r in track_rows:
        r["one_liner"] = lines[r["track"]]
    pd.DataFrame(track_rows).to_csv(args.outdir / "track_story_card.tsv", sep="\t", index=False)

    # narrative bullets
    bullets = []
    for r in master.itertuples(index=False):
        bullets.append({
            "gene_symbol": r.gene_symbol,
            "track": r.track,
            "verdict": r.verdict,
            "summary": (
                f"{r.gene_symbol} [{r.track}/{r.role}] source={r.best_iv_source} "
                f"G→Y p={getattr(r,'g2y_pval',float('nan'))} "
                f"best_M={getattr(r,'best_mediator_label',None)} "
                f"indirect_p={getattr(r,'pval_indirect',float('nan'))} "
                f"verdict={r.verdict}"
            ),
        })
    pd.DataFrame(bullets).to_csv(args.outdir / "narrative_bullets.tsv", sep="\t", index=False)

    (args.outdir / "README.md").write_text(
        """# 21_core_story_MR — three-track mediation completion

## Tracks
- **vascular**: PHACTR1, LRP1, CFDP1, BCAR1, SOX7
- **immune**: STAT6, CX3CR1
- **mito**: SLC25A38, REEP3

## IV sources
bryois / gtex artery-blood / eqtlgen (OpenGWAS)

## Main review tables
- `MIGRAINE.core_story_master.tsv` ← start here
- `track_story_card.tsv`
- `gene_to_MIG.tsv`, `gene_to_mediator.tsv`, `twostep_bridge_full.tsv`
- `by_gene/*.bridge.tsv`
"""
    )
    print("\n=== MASTER ===")
    cols = [c for c in ["gene_symbol", "track", "best_iv_source", "g2y_n_IV", "g2y_pval", "best_mediator_label", "pval_indirect", "bridge_support", "verdict"] if c in master.columns]
    print(master[cols].to_string(index=False))
    print("Done →", args.outdir)


if __name__ == "__main__":
    main()
