#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""SLC25A38 innovation pack — Approach 1: mechanism traits → FinnGen MIG Twosample MR.

Five biological axes aligned to SLC25A38 (glycine / 1C-folate / B6 / iron-heme-RBC / energy).
Instruments: OpenGWAS tophits (clumped). Outcome: local FinnGen MIGRAINE.
Methods: IVW/Wald + Weighted median (n>=3) + MR-Egger (n>=3).

Outputs: data/08_results/20_SLC25A38_mechanism/01_mech_Twosample/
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
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/20_SLC25A38_mechanism/01_mech_Twosample"
API = "https://api.opengwas.io/api"

# curated IDs (verified via tophits probe 2026-10-14)
AXIS_TRAITS: dict[str, list[tuple[str, str]]] = {
    "glycine_aa": [
        ("met-d-Gly", "Glycine"),
        ("met-d-Ala", "Alanine"),
        ("met-d-Gln", "Glutamine"),
        ("met-d-Total_BCAA", "Total BCAA"),
        ("met-d-His", "Histidine"),
        ("met-d-Tyr", "Tyrosine"),
    ],
    "folate_onecarbon": [
        ("ukb-b-11349", "Folate"),
        ("ukb-d-30750_irnt", "Glycated haemoglobin (HbA1c)"),  # one-carbon / metabolic companion
    ],
    "b6_plp": [
        ("ukb-b-7864", "Vitamin B6"),
        ("ieu-a-1073", "Copper"),
    ],
    "iron_heme_rbc": [
        ("ieu-a-1049", "Iron"),
        ("ieu-a-1050", "Ferritin"),
        ("ieu-a-1051", "Transferrin saturation"),
        ("ukb-d-30010_irnt", "RBC count"),
        ("ukb-d-30020_irnt", "Haemoglobin concentration"),
        ("ukb-d-30040_irnt", "MCV"),
        ("ukb-d-30050_irnt", "MCH"),
        ("ebi-a-GCST90025972", "Reticulocyte count"),
    ],
    "energy_mito": [
        ("met-d-Lactate", "Lactate"),
        ("met-d-Glucose", "Glucose"),
        ("met-d-Citrate", "Citrate"),
    ],
}


def load_jwt() -> str:
    if os.environ.get("OPENGWAS_JWT"):
        return os.environ["OPENGWAS_JWT"].strip()
    p = ROOT / ".opengwas_jwt"
    if p.is_file():
        return p.read_text().strip().splitlines()[0].strip()
    raise SystemExit("No OpenGWAS JWT")


def api_post(path: str, jwt: str, payload: dict, retries: int = 5):
    headers = {"Authorization": f"Bearer {jwt}"}
    last = None
    for i in range(retries):
        r = requests.post(f"{API}{path}", json=payload, headers=headers, timeout=300)
        last = r
        if r.status_code == 429:
            time.sleep(int(r.headers.get("Retry-After", 20)))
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


def norm_sf(z: float) -> float:
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def wald(bx, by, sex, sey):
    ratio = by / bx
    se = math.sqrt((sey / bx) ** 2 + (by * sex / bx**2) ** 2)
    return float(ratio), float(se), norm_sf(ratio / se)


def ivw(bx, by, sey):
    bx = np.asarray(bx, dtype=float)
    by = np.asarray(by, dtype=float)
    sey = np.asarray(sey, dtype=float)
    w = 1.0 / (sey / bx) ** 2
    b = float(np.sum(w * (by / bx)) / np.sum(w))
    se = float(math.sqrt(1.0 / np.sum(w)))
    return b, se, norm_sf(b / se)


def weighted_median(bx, by, sex, sey, n_boot=1000, seed=1):
    n = len(bx)
    if n < 3:
        return None
    theta = by / bx
    se = np.sqrt((sey / bx) ** 2 + (by * sex / bx**2) ** 2)
    w = 1.0 / se**2
    order = np.argsort(theta)
    theta_s, w_s = theta[order], w[order]
    cum = np.cumsum(w_s) / np.sum(w_s)

    def _wm(th, ww):
        o = np.argsort(th)
        th, ww = th[o], ww[o]
        c = np.cumsum(ww) / np.sum(ww)
        k = int(np.searchsorted(c, 0.5, side="left"))
        k = min(max(k, 1), len(th) - 1)
        if c[k] == c[k - 1]:
            return float(th[k])
        return float(th[k - 1] + (0.5 - c[k - 1]) / (c[k] - c[k - 1]) * (th[k] - th[k - 1]))

    b = _wm(theta, w)
    rng = np.random.default_rng(seed)
    boots = np.array([_wm(theta[rng.integers(0, n, n)], w[rng.integers(0, n, n)]) for _ in range(n_boot)])
    se_b = float(np.std(boots, ddof=1))
    if se_b <= 0:
        se_b = float(math.sqrt(1.0 / np.sum(w)))
    return b, se_b, norm_sf(b / se_b)


def mr_egger(bx, by, sey):
    n = len(bx)
    if n < 3:
        return None
    bx = np.asarray(bx, float).copy()
    by = np.asarray(by, float).copy()
    sey = np.asarray(sey, float).copy()
    flip = bx < 0
    bx[flip] *= -1
    by[flip] *= -1
    w = 1.0 / sey**2
    sw, swx, swy = np.sum(w), np.sum(w * bx), np.sum(w * by)
    swxx, swxy = np.sum(w * bx * bx), np.sum(w * bx * by)
    den = sw * swxx - swx**2
    if abs(den) < 1e-20:
        return None
    slope = (sw * swxy - swx * swy) / den
    intercept = (swy * swxx - swx * swxy) / den
    resid = by - (intercept + slope * bx)
    sigma2 = float(np.sum(w * resid**2)) / max(n - 2, 1)
    se_slope = math.sqrt(sigma2 * sw / den)
    se_int = math.sqrt(sigma2 * swxx / den)
    return {
        "b": float(slope),
        "se": float(se_slope),
        "p": norm_sf(slope / se_slope),
        "egger_intercept": float(intercept),
        "egger_intercept_p": norm_sf(intercept / se_int),
    }


def load_gwas(gwas_path: Path, snps: set[str]) -> dict:
    out = {}
    if not snps:
        return out
    for chunk in pd.read_csv(
        gwas_path, sep="\t", compression="gzip",
        usecols=["SNP", "EA", "NEA", "BETA", "SE", "P"],
        chunksize=500_000, dtype={"SNP": str},
    ):
        sub = chunk[chunk["SNP"].isin(snps)]
        for r in sub.itertuples(index=False):
            if r.SNP not in out:
                out[r.SNP] = r
    return out


def run_trait(mid: str, axis: str, label: str, tops: list, gwas: dict) -> tuple[dict | None, list[dict]]:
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
    if not bx:
        return None, []
    bx = np.asarray(bx, dtype=float)
    by = np.asarray(by, dtype=float)
    sex = np.asarray(sex, dtype=float)
    sey = np.asarray(sey, dtype=float)
    methods = []
    if len(bx) == 1:
        b, se, p = wald(bx[0], by[0], sex[0], sey[0])
        methods.append({"method": "Wald", "b": b, "se": se, "p": p, "n_iv": 1})
        primary = methods[0]
    else:
        b, se, p = ivw(bx, by, sey)
        methods.append({"method": "IVW", "b": b, "se": se, "p": p, "n_iv": int(len(bx))})
        wm = weighted_median(bx, by, sex, sey)
        if wm:
            methods.append({"method": "Weighted median", "b": wm[0], "se": wm[1], "p": wm[2], "n_iv": int(len(bx))})
        eg = mr_egger(bx, by, sey)
        if eg:
            methods.append({
                "method": "MR Egger", "b": eg["b"], "se": eg["se"], "p": eg["p"], "n_iv": int(len(bx)),
                "egger_intercept": eg["egger_intercept"], "egger_intercept_p": eg["egger_intercept_p"],
            })
        primary = methods[0]
    row = {
        "axis": axis,
        "mediator_id": mid,
        "trait_label": label,
        "trait_opengwas": tops[0].get("trait"),
        "method_primary": primary["method"],
        "n_IV": int(len(bx)),
        "beta": primary["b"],
        "se": primary["se"],
        "pval": primary["p"],
        "pass_p05": primary["p"] < 0.05,
        "snps_n_show": ",".join(used[:25]),
    }
    # attach sensitivity
    for m in methods:
        if m["method"] == "Weighted median":
            row["wm_beta"], row["wm_se"], row["wm_pval"] = m["b"], m["se"], m["p"]
        if m["method"] == "MR Egger":
            row["egger_beta"], row["egger_se"], row["egger_pval"] = m["b"], m["se"], m["p"]
            row["egger_intercept_p"] = m.get("egger_intercept_p")
    long_rows = []
    for m in methods:
        long_rows.append({
            "axis": axis, "mediator_id": mid, "trait_label": label,
            "method": m["method"], "n_IV": m["n_iv"], "beta": m["b"], "se": m["se"], "pval": m["p"],
            "egger_intercept_p": m.get("egger_intercept_p"),
        })
    return row, long_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    jwt = load_jwt()
    id_list = []
    meta_rows = []
    for axis, items in AXIS_TRAITS.items():
        for mid, lab in items:
            id_list.append(mid)
            meta_rows.append({"axis": axis, "mediator_id": mid, "trait_label": lab})
    pd.DataFrame(meta_rows).to_csv(args.outdir / "planned_traits.tsv", sep="\t", index=False)

    tops_cache = {}
    all_snps: set[str] = set()
    for mid in id_list:
        try:
            tops = api_post("/tophits", jwt, {"id": [mid], "clump": 1})
        except Exception as e:
            print(f"tophits fail {mid}: {e}")
            continue
        if not tops:
            print(f"empty tophits {mid}")
            continue
        tops_cache[mid] = tops
        all_snps.update(t["rsid"] for t in tops if t.get("rsid"))
        print(f"tophits {mid}: {len(tops)}  {tops[0].get('trait')}")
        time.sleep(0.15)

    print(f"Loading FinnGen for {len(all_snps)} SNPs …")
    gwas = load_gwas(DEFAULT_GWAS, all_snps)
    print(f"  matched {len(gwas)}")

    primary_rows, long_rows = [], []
    for axis, items in AXIS_TRAITS.items():
        for mid, lab in items:
            if mid not in tops_cache:
                continue
            row, longs = run_trait(mid, axis, lab, tops_cache[mid], gwas)
            if row is None:
                print(f"no overlap {mid}")
                continue
            primary_rows.append(row)
            long_rows.extend(longs)
            print(f"{axis} | {mid}: nIV={row['n_IV']} beta={row['beta']:.4g} p={row['pval']:.3g} pass={row['pass_p05']}")

    prim = pd.DataFrame(primary_rows)
    prim.to_csv(args.outdir / "mech_trait_to_MIG.tsv", sep="\t", index=False)
    pd.DataFrame(long_rows).to_csv(args.outdir / "mech_methods_long.tsv", sep="\t", index=False)

    if len(prim):
        # BH within all traits
        p = prim["pval"].to_numpy()
        order = np.argsort(p)
        ranked = p[order]
        n = len(p)
        fdr = ranked * n / np.arange(1, n + 1)
        fdr = np.minimum.accumulate(fdr[::-1])[::-1]
        out_fdr = np.empty_like(fdr)
        out_fdr[order] = np.clip(fdr, 0, 1)
        prim["fdr"] = out_fdr
        prim["pass_fdr05"] = prim["fdr"] < 0.05
        prim.to_csv(args.outdir / "mech_trait_to_MIG.tsv", sep="\t", index=False)

        axis_sum = (
            prim.groupby("axis")
            .agg(
                n_traits=("mediator_id", "count"),
                n_pass_p05=("pass_p05", "sum"),
                n_pass_fdr05=("pass_fdr05", "sum"),
                best_pval=("pval", "min"),
            )
            .reset_index()
        )
        # best trait per axis
        best = prim.sort_values("pval").groupby("axis", as_index=False).first()[
            ["axis", "mediator_id", "trait_label", "beta", "pval", "n_IV", "method_primary"]
        ].rename(columns={
            "mediator_id": "best_id", "trait_label": "best_trait",
            "beta": "best_beta", "pval": "best_pval", "n_IV": "best_n_IV",
            "method_primary": "best_method",
        })
        axis_sum = axis_sum.merge(best, on="axis")
        axis_sum.to_csv(args.outdir / "by_axis_summary.tsv", sep="\t", index=False)

    (args.outdir / "README.md").write_text(
        "# 01_mech_Twosample — SLC25A38 mechanism traits → MIGRAINE\n\n"
        "Five axes: glycine_aa / folate_onecarbon / b6_plp / iron_heme_rbc / energy_mito.\n"
        "Main: `mech_trait_to_MIG.tsv`, `by_axis_summary.tsv`, `mech_methods_long.tsv`.\n"
    )
    print("Done →", args.outdir)


if __name__ == "__main__":
    main()
