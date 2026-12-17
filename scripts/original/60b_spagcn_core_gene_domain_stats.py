#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""
Step 2–3 after SpaGCN domains:
  - core-gene mean / detection rate per domain
  - DotPlot (genes × domains)
  - spatial log1p overlay with domain contours
  - rank domains by enrichment for Slc25a38 / Stat6

Default: sagittal_anterior (Domain 0–11, full-brain-like outline).
"""
from __future__ import annotations
import os

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
sys.path.insert(0, str(ROOT / "scripts"))
from importlib import import_module

sp = import_module("60_spagcn_mouse_brain_domains")

OUT_BASE = ROOT / "figures/fig6_updated_candidates"
STAT_BASE = OUT_BASE / "stats_tables" / "spagcn_domains"
CORE_GENES = ["Slc25a38", "Stat6"]


def _get_vals(adata, gene: str) -> np.ndarray:
    x = adata[:, gene].X
    return x.toarray().ravel() if hasattr(x, "toarray") else np.asarray(x).ravel()


def prepare_log1p(adata_raw):
    ad = adata_raw.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    ad.obs["spagcn_domain"] = adata_raw.obs["spagcn_domain"].astype(str)
    return ad


def domain_table(adata_spg, genes, out_csv: Path) -> pd.DataFrame:
    domains = sorted(adata_spg.obs["spagcn_domain"].unique(), key=lambda z: int(z))
    rows = []
    for d in domains:
        mask = (adata_spg.obs["spagcn_domain"] == d).to_numpy()
        rec = {"domain": f"Domain {d}", "domain_id": int(d), "n_spots": int(mask.sum())}
        for g in genes:
            vals = _get_vals(adata_spg, g)[mask]
            rec[f"{g}_mean_log1p"] = float(vals.mean())
            rec[f"{g}_pct_expr"] = float((vals > 0).mean() * 100.0)
        rows.append(rec)
    df = pd.DataFrame(rows)
    # enrichment vs whole-slice mean
    for g in genes:
        global_mean = float(_get_vals(adata_spg, g).mean())
        df[f"{g}_enrich_vs_global"] = df[f"{g}_mean_log1p"] / (global_mean + 1e-12)
    df.to_csv(out_csv, index=False)
    print("wrote", out_csv)
    return df


def plot_dotplot(adata_spg, genes, domains, out_png: Path):
    adata_spg.obs["Domain_label"] = pd.Categorical(
        ["Domain " + str(x) for x in adata_spg.obs["spagcn_domain"]],
        categories=["Domain " + str(x) for x in domains],
        ordered=True,
    )
    dp = sc.pl.dotplot(
        adata_spg,
        var_names=genes,
        groupby="Domain_label",
        standard_scale="var",
        show=False,
        return_fig=True,
    )
    dp.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close("all")
    print("wrote", out_png)


def plot_spatial_overlay(adata_spg, img_rgb, x_img, y_img, genes, out_png: Path, title_prefix: str):
    array_row = adata_spg.obs["array_row"].to_numpy()
    array_col = adata_spg.obs["array_col"].to_numpy()
    domains = sorted(adata_spg.obs["spagcn_domain"].unique(), key=lambda z: int(z))

    n = len(genes)
    fig, axes = plt.subplots(1, n, figsize=(6.2 * n, 5.8), dpi=300)
    if n == 1:
        axes = [axes]

    for ax, g in zip(axes, genes):
        vals = _get_vals(adata_spg, g)
        if img_rgb is not None:
            h, w, _ = img_rgb.shape
            ax.imshow(img_rgb, origin="upper", alpha=0.45)
            pad_x = max(40, int((x_img.max() - x_img.min()) * 0.08))
            pad_y = max(40, int((y_img.max() - y_img.min()) * 0.08))
            ax.set_xlim(max(0, x_img.min() - pad_x), min(w, x_img.max() + pad_x))
            ax.set_ylim(min(h, y_img.max() + pad_y), max(0, y_img.min() - pad_y))
        else:
            ax.invert_yaxis()

        sc_plot = ax.scatter(
            x_img, y_img, c=vals, cmap="magma", s=16,
            alpha=0.9, edgecolors="none",
        )
        for d in domains:
            mask = (adata_spg.obs["spagcn_domain"] == d).to_numpy()
            contours, _ = sp._domain_contours_img(
                array_row, array_col, x_img, y_img, mask
            )
            for poly in contours:
                ax.plot(poly[:, 0], poly[:, 1], color="#FFFFFF",
                        linewidth=0.75, alpha=0.7)

        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{title_prefix}\n{g} (log1p)", fontsize=11, fontweight="bold")
        plt.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)

    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_png)


def summarize(df: pd.DataFrame, genes) -> str:
    lines = []
    for g in genes:
        top = df.sort_values(f"{g}_mean_log1p", ascending=False).head(3)
        bot = df.sort_values(f"{g}_mean_log1p", ascending=True).head(2)
        lines.append(
            f"{g}: top domains "
            + ", ".join(
                f"{r.domain} (mean={r[f'{g}_mean_log1p']:.3f}, "
                f"pct={r[f'{g}_pct_expr']:.1f}%, enrich={r[f'{g}_enrich_vs_global']:.2f}x)"
                for _, r in top.iterrows()
            )
        )
        lines.append(
            f"  low: "
            + ", ".join(f"{r.domain} (mean={r[f'{g}_mean_log1p']:.3f})" for _, r in bot.iterrows())
        )
    # overlap of top domains
    if len(genes) >= 2:
        t0 = set(df.sort_values(f"{genes[0]}_mean_log1p", ascending=False).head(3)["domain"])
        t1 = set(df.sort_values(f"{genes[1]}_mean_log1p", ascending=False).head(3)["domain"])
        lines.append(f"top3 overlap {genes[0]}∩{genes[1]}: {sorted(t0 & t1) or 'none'}")
        # Spearman across domains
        rho = df[f"{genes[0]}_mean_log1p"].corr(df[f"{genes[1]}_mean_log1p"], method="spearman")
        lines.append(f"domain-mean Spearman({genes[0]}, {genes[1]}) = {rho:.3f}")
    return "\n".join(lines)


def process(key: str):
    cfg = sp.SAMPLES[key]
    h5ad = STAT_BASE / key / f"{cfg['label']}_spagcn.h5ad"
    if not h5ad.exists():
        raise FileNotFoundError(h5ad)

    out_dir = STAT_BASE / key / "core_gene_stats"
    out_dir.mkdir(parents=True, exist_ok=True)
    OUT_BASE.mkdir(parents=True, exist_ok=True)

    print(f"==== {key}")
    adata_raw = sc.read_h5ad(h5ad)
    genes = [g for g in CORE_GENES if g in adata_raw.var_names]
    print("Found core genes:", genes)
    if not genes:
        raise RuntimeError("no core genes in adata")

    adata_spg = prepare_log1p(adata_raw)
    x_img = adata_spg.obs["x_img"].to_numpy()
    y_img = adata_spg.obs["y_img"].to_numpy()
    _, img_rgb, *_ = sp.load_visium(cfg["dir"])

    df = domain_table(adata_spg, genes, out_dir / "core_genes_by_spagcn_domain.csv")
    print(df.to_string(index=False))
    summary = summarize(df, genes)
    (out_dir / "core_genes_domain_summary.txt").write_text(summary + "\n")
    print(summary)

    domains = sorted(adata_spg.obs["spagcn_domain"].unique(), key=lambda z: int(z))
    plot_dotplot(adata_spg, genes, domains, out_dir / "core_genes_domain_dotplot.png")
    # also copy-friendly figure into fig6 candidates
    stem = f"Fig6D3_10x_{key}_core_on_spagcn"
    plot_spatial_overlay(
        adata_spg, img_rgb, x_img, y_img, genes,
        OUT_BASE / f"{stem}_spatial.png",
        title_prefix=cfg["label"].replace("_", " "),
    )
    # mirror dotplot next to figures
    plot_dotplot(adata_spg, genes, domains, OUT_BASE / f"{stem}_dotplot.png")
    return df, summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "samples", nargs="*", default=["sagittal_anterior"],
        help="coronal sagittal_anterior sagittal_posterior all",
    )
    args = ap.parse_args()
    keys = list(sp.SAMPLES.keys()) if "all" in args.samples else args.samples
    for k in keys:
        process(k)


if __name__ == "__main__":
    main()
