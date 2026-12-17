#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 bulk: QC + DEG for PRJEB40032 PBMC counts.

Inputs: data/07_WGCNA/PRJEB40032/
Outputs: data/08_results/19_bulk_network/{00_qc,01_DEG}/
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_IN = ROOT / "data/07_WGCNA/PRJEB40032"
DEFAULT_OUT = ROOT / "data/08_results/19_bulk_network"


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    fdr = ranked * n / (np.arange(1, n + 1))
    fdr = np.minimum.accumulate(fdr[::-1])[::-1]
    fdr = np.clip(fdr, 0, 1)
    out = np.empty_like(fdr)
    out[order] = fdr
    return out


def log_cpm(counts: pd.DataFrame, prior: float = 1.0) -> pd.DataFrame:
    lib = counts.sum(axis=0).astype(float)
    # avoid zero library
    lib = lib.clip(lower=1.0)
    return np.log2(counts.div(lib, axis=1) * 1e6 + prior)


def welch_deg(mat: pd.DataFrame, g1: list[str], g2: list[str], label: str) -> pd.DataFrame:
    a = mat[g1].to_numpy(dtype=float)
    b = mat[g2].to_numpy(dtype=float)
    # per-gene Welch
    tstat, p = stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    mean1 = np.nanmean(a, axis=1)
    mean2 = np.nanmean(b, axis=1)
    logfc = mean1 - mean2
    p = np.where(np.isfinite(p), p, 1.0)
    fdr = bh_fdr(p)
    out = pd.DataFrame(
        {
            "gene_id": mat.index,
            "contrast": label,
            "mean_group1": mean1,
            "mean_group2": mean2,
            "log2FC": logfc,
            "t": tstat,
            "pval": p,
            "fdr": fdr,
        }
    )
    out["abs_log2FC"] = out["log2FC"].abs()
    out["sig_fdr05"] = (out["fdr"] < 0.05) & (out["abs_log2FC"] >= 0.5)
    out["sig_fdr10"] = (out["fdr"] < 0.10) & (out["abs_log2FC"] >= 0.25)
    return out.sort_values(["fdr", "abs_log2FC"], ascending=[True, False])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path, default=DEFAULT_IN)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--min_count", type=float, default=10.0, help="min total counts across samples")
    ap.add_argument("--min_samples_expr", type=int, default=5, help="min samples with count>=1")
    args = ap.parse_args()

    qc_dir = args.outdir / "00_qc"
    deg_dir = args.outdir / "01_DEG"
    qc_dir.mkdir(parents=True, exist_ok=True)
    deg_dir.mkdir(parents=True, exist_ok=True)

    clin = pd.read_csv(args.indir / "clinical.corrected.tsv", sep="\t")
    counts = pd.read_csv(args.indir / "counts.raw.tsv.gz", sep="\t", compression="gzip")
    sample_cols = [c for c in counts.columns if c.startswith("ERR")]
    clin = clin[clin["SampleID"].isin(sample_cols)].copy()
    assert clin["SampleID"].is_unique

    mat = counts.set_index("gene_id")[clin["SampleID"].tolist()].astype(float)
    # filter
    keep = (mat.sum(axis=1) >= args.min_count) & ((mat >= 1).sum(axis=1) >= args.min_samples_expr)
    mat_f = mat.loc[keep]
    lcpm = log_cpm(mat_f)

    libsize = mat.sum(axis=0).rename("libsize")
    qc_sample = clin.merge(libsize, left_on="SampleID", right_index=True)
    qc_sample["n_genes_detected"] = (mat[clin["SampleID"]] >= 1).sum(axis=0).values
    qc_sample.to_csv(qc_dir / "sample_qc.tsv", sep="\t", index=False)

    # PCA on top variable genes
    top = lcpm.var(axis=1).nlargest(min(2000, lcpm.shape[0])).index
    X = lcpm.loc[top].T.to_numpy()
    X = X - X.mean(axis=0, keepdims=True)
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    pcs = pd.DataFrame(
        {
            "SampleID": lcpm.columns,
            "PC1": u[:, 0] * s[0],
            "PC2": u[:, 1] * s[1],
            "PC3": u[:, 2] * s[2],
        }
    ).merge(clin, on="SampleID")
    pcs.to_csv(qc_dir / "pca_samples.tsv", sep="\t", index=False)

    filt_stats = pd.DataFrame(
        [
            {
                "n_genes_raw": int(mat.shape[0]),
                "n_genes_filtered": int(mat_f.shape[0]),
                "n_samples": int(mat.shape[1]),
                "min_count": args.min_count,
                "min_samples_expr": args.min_samples_expr,
            }
        ]
    )
    filt_stats.to_csv(qc_dir / "filter_summary.tsv", sep="\t", index=False)
    lcpm.to_csv(qc_dir / "logcpm.filtered.tsv.gz", sep="\t", compression="gzip")
    mat_f.to_csv(qc_dir / "counts.filtered.tsv.gz", sep="\t", compression="gzip")

    by = clin.set_index("SampleID")["Condition"]
    ctrl = by.index[by == "Control"].tolist()
    inter = by.index[by == "Interictal"].tolist()
    ictal = by.index[by == "Ictal"].tolist()

    contrasts = [
        (inter, ctrl, "Interictal_vs_Control"),
        (ictal, inter, "Ictal_vs_Interictal"),
        (ictal, ctrl, "Ictal_vs_Control"),
    ]
    all_deg = []
    for g1, g2, lab in contrasts:
        d = welch_deg(lcpm, g1, g2, lab)
        d.to_csv(deg_dir / f"{lab}.deg.tsv.gz", sep="\t", index=False, compression="gzip")
        all_deg.append(d)
        print(
            f"{lab}: n1={len(g1)} n2={len(g2)} "
            f"sig_fdr05={int(d['sig_fdr05'].sum())} sig_fdr10={int(d['sig_fdr10'].sum())}"
        )

    deg_all = pd.concat(all_deg, ignore_index=True)
    deg_all.to_csv(deg_dir / "all_contrasts.deg.tsv.gz", sep="\t", index=False, compression="gzip")

    # wide gene summary
    piv = []
    for lab, sub in deg_all.groupby("contrast"):
        s = sub.set_index("gene_id")[["log2FC", "pval", "fdr", "sig_fdr05", "sig_fdr10"]]
        s = s.add_prefix(lab + ".")
        piv.append(s)
    gene_sum = piv[0].join(piv[1:], how="outer")
    gene_sum.to_csv(deg_dir / "gene_deg_wide.tsv.gz", sep="\t", compression="gzip")

    readme = f"""# 19_bulk_network — 00_qc / 01_DEG

PRJEB40032 PBMC (labels corrected to ENA).

- Filtered genes: {int(mat_f.shape[0])} / {int(mat.shape[0])}
- Samples: Control={len(ctrl)}, Interictal={len(inter)}, Ictal={len(ictal)}
- DEG: Welch t-test on log2(CPM+1); BH-FDR
- Contrasts: Interictal_vs_Control, Ictal_vs_Interictal, Ictal_vs_Control
"""
    (args.outdir / "README.md").write_text(readme)
    print("Wrote", qc_dir, deg_dir)


if __name__ == "__main__":
    main()
