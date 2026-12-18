#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step3c sensitivity: TwoSampleMR-style multi-method cis-MR.

Same IV design as scripts/13_run_multiSNP_MR.py (Bryois eQTL → FinnGen MIGRAINE),
but reports IVW / Wald, weighted median, and MR-Egger (when n_IV allows).

Estimators follow Bowden et al. / TwoSampleMR definitions (fixed-effect IVW,
weighted median, MR-Egger with intercept). Distance clump matches primary MR
(250 kb); LD-based clump can be added later.

Outputs under 08_results/11_multiSNP_MR/twosample_sensitivity/.
"""
from __future__ import annotations

import argparse
import os
import csv
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_PAIR = ROOT / "data/08_results/08_Bryois_eQTL/by_pair"
DEFAULT_LONG = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"
DEFAULT_GWAS = ROOT / "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/11_multiSNP_MR/twosample_sensitivity"

EQTL_P_IV = 1e-4
CLUMP_KB = 250
MIN_IV_MEDIAN = 3
MIN_IV_EGGER = 3


def alleles_match_flip(ea1, nea1, ea2, nea2):
    ea1, nea1, ea2, nea2 = [str(x).upper() for x in (ea1, nea1, ea2, nea2)]
    if ea1 == ea2 and nea1 == nea2:
        return 1
    if ea1 == nea2 and nea1 == ea2:
        return -1
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    if ea1 in comp and ea2 in comp:
        if comp.get(ea1) == ea2 and comp.get(nea1) == nea2:
            return 1
        if comp.get(ea1) == nea2 and comp.get(nea1) == ea2:
            return -1
    return None


def norm_sf(z: float) -> float:
    """Two-sided normal p from |z| via erfc."""
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def collect_needed_snps(pair_dir: Path, pmax: float) -> set[str]:
    needed: set[str] = set()
    for d in pair_dir.iterdir():
        if not d.is_dir():
            continue
        fp = d / "eqtl.cis.tsv.gz"
        if not fp.is_file():
            continue
        eq = pd.read_csv(fp, sep="\t", compression="gzip", usecols=["snp", "pval"])
        needed.update(eq.loc[eq["pval"] < pmax, "snp"].astype(str))
    return needed


def load_gwas(gwas_path: Path, needed: set[str]) -> dict:
    out = {}
    if not needed:
        return out
    print(f"Scanning GWAS for {len(needed):,} candidate IV SNPs …")
    for chunk in pd.read_csv(
        gwas_path,
        sep="\t",
        compression="gzip",
        usecols=["SNP", "EA", "NEA", "BETA", "SE", "P", "BP"],
        chunksize=400_000,
        dtype={"SNP": str},
    ):
        sub = chunk[chunk["SNP"].isin(needed)]
        for r in sub.itertuples(index=False):
            if r.SNP in out:
                continue
            out[r.SNP] = (
                float(r.BETA),
                float(r.SE),
                float(r.P),
                str(r.EA),
                str(r.NEA),
                int(r.BP),
            )
    print(f"  matched: {len(out):,}")
    return out


def distance_clump(snps: list[dict], kb: int) -> list[dict]:
    keep = []
    for s in snps:
        if all(abs(s["bp"] - k["bp"]) >= kb * 1000 for k in keep):
            keep.append(s)
    return keep


def wald_ratios(bx, by, sex, sey):
    theta = by / bx
    se = np.sqrt((sey / bx) ** 2 + (by * sex / bx**2) ** 2)
    return theta, se


def mr_ivw(bx, by, sex, sey) -> dict | None:
    theta, se = wald_ratios(bx, by, sex, sey)
    w = 1.0 / se**2
    if np.sum(w) <= 0 or not np.all(np.isfinite(w)):
        return None
    b = float(np.sum(w * theta) / np.sum(w))
    se_b = float(math.sqrt(1.0 / np.sum(w)))
    z = b / se_b if se_b > 0 else 0.0
    return {
        "method": "IVW" if len(bx) > 1 else "Wald",
        "b": b,
        "se": se_b,
        "p": norm_sf(z),
        "n_iv": int(len(bx)),
    }


def _weighted_median_point(theta: np.ndarray, w: np.ndarray) -> float:
    order = np.argsort(theta)
    theta_s = theta[order]
    w_s = w[order]
    cum = np.cumsum(w_s) - w_s / 2.0
    cum = cum / np.sum(w_s)
    n = len(theta_s)
    if cum[0] >= 0.5:
        return float(theta_s[0])
    if cum[-1] <= 0.5:
        return float(theta_s[-1])
    k = int(np.searchsorted(cum, 0.5, side="left"))
    k = min(max(k, 1), n - 1)
    c0, c1 = cum[k - 1], cum[k]
    t0, t1 = theta_s[k - 1], theta_s[k]
    if c1 == c0:
        return float(t1)
    return float(t0 + (0.5 - c0) / (c1 - c0) * (t1 - t0))


def mr_weighted_median(bx, by, sex, sey, n_boot: int = 1000, seed: int = 1) -> dict | None:
    """Bowden weighted median + bootstrap SE (TwoSampleMR-like)."""
    n = len(bx)
    if n < MIN_IV_MEDIAN:
        return None
    theta, se = wald_ratios(bx, by, sex, sey)
    if not np.all(np.isfinite(theta)) or not np.all(np.isfinite(se)) or np.any(se <= 0):
        return None
    w = 1.0 / se**2
    b = _weighted_median_point(theta, w)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, float)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[i] = _weighted_median_point(theta[idx], w[idx])
    se_b = float(np.std(boots, ddof=1))
    if se_b <= 0 or not np.isfinite(se_b):
        se_b = float(np.sqrt(1.0 / np.sum(w)))
    z = b / se_b if se_b > 0 else 0.0
    return {
        "method": "Weighted median",
        "b": b,
        "se": se_b,
        "p": norm_sf(z),
        "n_iv": n,
    }


def mr_egger(bx, by, sex, sey) -> dict | None:
    """MR-Egger (Bowden): orient bx>0, WLS by ~ 1 + bx, weights 1/sey^2."""
    n = len(bx)
    if n < MIN_IV_EGGER:
        return None
    bx = np.asarray(bx, float).copy()
    by = np.asarray(by, float).copy()
    sey = np.asarray(sey, float).copy()
    # orient
    flip = bx < 0
    bx[flip] *= -1
    by[flip] *= -1
    w = 1.0 / sey**2
    if not np.all(np.isfinite(w)) or np.sum(w) <= 0:
        return None
    # weighted least squares with intercept
    sw = np.sum(w)
    swx = np.sum(w * bx)
    swy = np.sum(w * by)
    swxx = np.sum(w * bx * bx)
    swxy = np.sum(w * bx * by)
    den = sw * swxx - swx**2
    if abs(den) < 1e-20:
        return None
    slope = (sw * swxy - swx * swy) / den
    intercept = (swy * swxx - swx * swxy) / den
    # residual variance
    resid = by - (intercept + slope * bx)
    rss = float(np.sum(w * resid**2))
    sigma2 = rss / max(n - 2, 1)
    se_slope = math.sqrt(sigma2 * sw / den)
    se_int = math.sqrt(sigma2 * swxx / den)
    z_s = slope / se_slope if se_slope > 0 else 0.0
    z_i = intercept / se_int if se_int > 0 else 0.0
    return {
        "method": "MR Egger",
        "b": float(slope),
        "se": float(se_slope),
        "p": norm_sf(z_s),
        "egger_intercept": float(intercept),
        "egger_intercept_se": float(se_int),
        "egger_intercept_p": norm_sf(z_i),
        "n_iv": n,
    }


def gather_ivs(eqtl_path: Path, gwas: dict) -> list[dict]:
    eq = pd.read_csv(eqtl_path, sep="\t", compression="gzip")
    eq = eq[eq["pval"] < EQTL_P_IV].copy()
    if eq.empty:
        return []
    cands = []
    for r in eq.sort_values("pval").itertuples(index=False):
        if r.snp not in gwas:
            continue
        gb, gse, gp, gea, gnea, gbp = gwas[r.snp]
        eb = float(r.beta)
        ese = float(r.se) if str(r.se) != "" else float("nan")
        if not np.isfinite(ese) or ese <= 0 or abs(eb) < 1e-12 or gse <= 0:
            continue
        ea = str(getattr(r, "effect_allele", "") or "")
        oa = str(getattr(r, "other_allele", "") or "")
        if ea and oa:
            sign = alleles_match_flip(gea, gnea, ea, oa)
            if sign is None:
                continue
            if sign < 0:
                eb = -eb
        bp = gbp
        hg = str(getattr(r, "snp_hg38", "") or "")
        if ":" in hg:
            try:
                bp = int(hg.split(":")[1])
            except ValueError:
                pass
        cands.append(
            {
                "snp": r.snp,
                "bp": bp,
                "beta_e": eb,
                "se_e": ese,
                "p_e": float(r.pval),
                "beta_g": gb,
                "se_g": gse,
            }
        )
    if not cands:
        return []
    cands = sorted(cands, key=lambda x: x["p_e"])
    return distance_clump(cands, CLUMP_KB)


def run_methods(ivs: list[dict]) -> list[dict]:
    if not ivs:
        return []
    bx = np.array([x["beta_e"] for x in ivs], float)
    sex = np.array([x["se_e"] for x in ivs], float)
    by = np.array([x["beta_g"] for x in ivs], float)
    sey = np.array([x["se_g"] for x in ivs], float)
    out = []
    ivw = mr_ivw(bx, by, sex, sey)
    if ivw:
        out.append(ivw)
    wm = mr_weighted_median(bx, by, sex, sey)
    if wm:
        out.append(wm)
    eg = mr_egger(bx, by, sex, sey)
    if eg:
        out.append(eg)
    return out


def layer_from_ivw(p: float | None, n_iv: int) -> str:
    if p is None or not math.isfinite(p):
        return "not_tested"
    if p < 0.05 and n_iv >= 2:
        return "pass_strict"
    if p < 0.05 and n_iv >= 1:
        return "pass_suggestive"
    return "fail"


def empty_pair_row(base: dict, status: str) -> dict:
    return {
        **base,
        "status": status,
        "n_iv": 0,
        "iv_snps": "",
        "ivw_method": "",
        "ivw_b": "",
        "ivw_se": "",
        "ivw_p": "",
        "wm_b": "",
        "wm_se": "",
        "wm_p": "",
        "wm_status": "skipped_n_iv",
        "egger_b": "",
        "egger_se": "",
        "egger_p": "",
        "egger_intercept": "",
        "egger_intercept_p": "",
        "egger_status": "skipped_n_iv",
        "concordant_ivw_wm": "",
        "tmsr_layer": "not_tested",
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--pair-dir", type=Path, default=DEFAULT_PAIR)
    ap.add_argument("--long-table", type=Path, default=DEFAULT_LONG)
    ap.add_argument("--gwas", type=Path, default=DEFAULT_GWAS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "by_pair").mkdir(exist_ok=True)

    cands = list(csv.DictReader(args.candidates.open(), delimiter="\t"))
    long_rows = list(csv.DictReader(args.long_table.open(), delimiter="\t"))

    needed = collect_needed_snps(args.pair_dir, EQTL_P_IV)
    gwas = load_gwas(args.gwas, needed)

    rows = []
    long_method_rows = []
    for r in long_rows:
        sym, gid, cell = r["gene_symbol"], r["gene_id"], r["cell_type"]
        usable = int(r["has_usable_eqtl"])
        base = {
            "gene_symbol": sym,
            "gene_id": gid,
            "cell_type": cell,
            "has_usable_eqtl": usable,
        }
        eqtl_path = args.pair_dir / f"{sym}__{cell}" / "eqtl.cis.tsv.gz"
        if usable != 1 or not eqtl_path.is_file():
            row = empty_pair_row(base, "no_Bryois_eqtl")
            rows.append(row)
            continue

        ivs = gather_ivs(eqtl_path, gwas)
        if not ivs:
            row = empty_pair_row(base, "no_iv")
            rows.append(row)
            continue

        methods = run_methods(ivs)
        by_m = {m["method"]: m for m in methods}
        ivw = by_m.get("IVW") or by_m.get("Wald")
        wm = by_m.get("Weighted median")
        eg = by_m.get("MR Egger")

        ivw_p = float(ivw["p"]) if ivw else None
        n_iv = len(ivs)
        concord = ""
        if ivw and wm:
            # same sign and both p<0.05, or both NS
            same_sign = (ivw["b"] * wm["b"]) > 0
            both_sig = ivw["p"] < 0.05 and wm["p"] < 0.05
            both_ns = ivw["p"] >= 0.05 and wm["p"] >= 0.05
            concord = "yes" if (same_sign and (both_sig or both_ns)) else "no"

        row = {
            **base,
            "status": "ok",
            "n_iv": n_iv,
            "iv_snps": ",".join(x["snp"] for x in ivs[:15]),
            "ivw_method": ivw["method"] if ivw else "",
            "ivw_b": f"{ivw['b']:.6g}" if ivw else "",
            "ivw_se": f"{ivw['se']:.6g}" if ivw else "",
            "ivw_p": f"{ivw['p']:.6g}" if ivw else "",
            "wm_b": f"{wm['b']:.6g}" if wm else "",
            "wm_se": f"{wm['se']:.6g}" if wm else "",
            "wm_p": f"{wm['p']:.6g}" if wm else "",
            "wm_status": "ok" if wm else f"skipped_n_iv<{MIN_IV_MEDIAN}",
            "egger_b": f"{eg['b']:.6g}" if eg else "",
            "egger_se": f"{eg['se']:.6g}" if eg else "",
            "egger_p": f"{eg['p']:.6g}" if eg else "",
            "egger_intercept": f"{eg['egger_intercept']:.6g}" if eg else "",
            "egger_intercept_p": f"{eg['egger_intercept_p']:.6g}" if eg else "",
            "egger_status": "ok" if eg else f"skipped_n_iv<{MIN_IV_EGGER}",
            "concordant_ivw_wm": concord,
            "tmsr_layer": layer_from_ivw(ivw_p, n_iv),
        }
        rows.append(row)

        with (args.out_dir / "by_pair" / f"{sym}__{cell}.tmsr.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)

        for m in methods:
            long_method_rows.append(
                {
                    "gene_symbol": sym,
                    "gene_id": gid,
                    "cell_type": cell,
                    "method": m["method"],
                    "n_iv": m["n_iv"],
                    "b": f"{m['b']:.6g}",
                    "se": f"{m['se']:.6g}",
                    "p": f"{m['p']:.6g}",
                    "egger_intercept": f"{m.get('egger_intercept', float('nan')):.6g}"
                    if "egger_intercept" in m
                    else "",
                    "egger_intercept_p": f"{m.get('egger_intercept_p', float('nan')):.6g}"
                    if "egger_intercept_p" in m
                    else "",
                    "iv_snps": ",".join(x["snp"] for x in ivs[:15]),
                }
            )

        if len(rows) % 40 == 0:
            print(f"  processed {len(rows)} / {len(long_rows)}")

    full = args.out_dir / "MIGRAINE.tmsr_full.tsv"
    with full.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    longp = args.out_dir / "MIGRAINE.tmsr_methods_long.tsv"
    if long_method_rows:
        with longp.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(long_method_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(long_method_rows)

    layered = args.out_dir / "MIGRAINE.tmsr_layered.tsv"
    lf = [
        "gene_symbol",
        "gene_id",
        "cell_type",
        "status",
        "n_iv",
        "ivw_p",
        "wm_p",
        "egger_p",
        "egger_intercept_p",
        "concordant_ivw_wm",
        "tmsr_layer",
    ]
    with layered.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=lf, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    gene_out = args.out_dir / "MIGRAINE.tmsr_by_gene.tsv"
    with gene_out.open("w", newline="") as f:
        gf = [
            "gene_symbol",
            "gene_id",
            "n_pairs_ok",
            "n_pass_strict",
            "n_pass_suggestive",
            "n_wm_tested",
            "n_wm_p_lt0.05",
            "n_concordant_ivw_wm",
            "best_cell",
            "best_ivw_p",
            "best_ivw_b",
            "best_wm_p",
            "best_layer",
        ]
        w = csv.DictWriter(f, fieldnames=gf, delimiter="\t")
        w.writeheader()
        for c in cands:
            sym = c["gene_symbol"]
            rs = [x for x in rows if x["gene_symbol"] == sym]
            ok = [x for x in rs if x["status"] == "ok"]
            strict = [x for x in ok if x["tmsr_layer"] == "pass_strict"]
            sug = [x for x in ok if x["tmsr_layer"] in ("pass_strict", "pass_suggestive")]
            wm_t = [x for x in ok if x["wm_status"] == "ok"]
            wm_sig = [x for x in wm_t if x["wm_p"] and float(x["wm_p"]) < 0.05]
            conc = [x for x in ok if x["concordant_ivw_wm"] == "yes"]
            best = None
            with_p = [x for x in ok if x.get("ivw_p")]
            if with_p:
                best = min(with_p, key=lambda x: float(x["ivw_p"]))
            w.writerow(
                {
                    "gene_symbol": sym,
                    "gene_id": c["gene_id"],
                    "n_pairs_ok": len(ok),
                    "n_pass_strict": len(strict),
                    "n_pass_suggestive": len(sug),
                    "n_wm_tested": len(wm_t),
                    "n_wm_p_lt0.05": len(wm_sig),
                    "n_concordant_ivw_wm": len(conc),
                    "best_cell": best["cell_type"] if best else "",
                    "best_ivw_p": best["ivw_p"] if best else "",
                    "best_ivw_b": best["ivw_b"] if best else "",
                    "best_wm_p": best["wm_p"] if best and best.get("wm_p") else "",
                    "best_layer": best["tmsr_layer"] if best else "not_tested",
                }
            )

    n_ok = sum(1 for r in rows if r["status"] == "ok")
    n_s = sum(1 for r in rows if r["tmsr_layer"] == "pass_strict")
    n_g = sum(1 for r in rows if r["tmsr_layer"] == "pass_suggestive")
    n_wm = sum(1 for r in rows if r["wm_status"] == "ok")
    n_eg = sum(1 for r in rows if r["egger_status"] == "ok")
    (args.out_dir / "README.md").write_text(
        f"""# twosample_sensitivity — TwoSampleMR-style cis-MR (Step3c sensitivity)

Companion to parent `11_multiSNP_MR/` (simplified IVW/Wald).

## Design
- Exposure: Bryois brain cell cis-eQTL (p < {EQTL_P_IV:g})
- Outcome: FinnGen R13 MIGRAINE
- Clump: distance {CLUMP_KB} kb (same as primary MR)
- Methods (Bowden / TwoSampleMR definitions):
  - **IVW** (or **Wald** if n_IV=1)
  - **Weighted median** if n_IV ≥ {MIN_IV_MEDIAN}
  - **MR-Egger** (slope + intercept p) if n_IV ≥ {MIN_IV_EGGER}

## Layers (on IVW)
- `pass_strict`: IVW p<0.05 and n_IV≥2
- `pass_suggestive`: IVW p<0.05 and n_IV≥1
- `concordant_ivw_wm`: same sign; both significant or both NS

## Counts
- pairs ok: {n_ok}
- IVW strict / suggestive: {n_s} / {n_g}
- pairs with weighted median: {n_wm}
- pairs with MR-Egger: {n_eg}
- Runtime: {time.time()-t0:.1f}s

## Main tables
- `MIGRAINE.tmsr_full.tsv` — wide gene×cell
- `MIGRAINE.tmsr_methods_long.tsv` — long method rows
- `MIGRAINE.tmsr_by_gene.tsv` — gene summary
- `MIGRAINE.tmsr_layered.tsv` — compact view
""",
        encoding="utf-8",
    )
    # bump parent README note
    parent_readme = args.out_dir.parent / "README.md"
    if parent_readme.is_file():
        txt = parent_readme.read_text(encoding="utf-8")
        note = (
            "\n\n## Sensitivity\n"
            "- TwoSampleMR-style multi-method results: `twosample_sensitivity/` "
            "(IVW + weighted median + MR-Egger).\n"
        )
        if "twosample_sensitivity" not in txt:
            parent_readme.write_text(txt.rstrip() + note, encoding="utf-8")

    print(
        f"Wrote {full} ok={n_ok} strict={n_s} sug={n_g} "
        f"wm_pairs={n_wm} egger_pairs={n_eg} ({time.time()-t0:.1f}s)"
    )


if __name__ == "__main__":
    main()
