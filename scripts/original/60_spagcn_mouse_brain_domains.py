#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""
SpaGCN spatial domains for 10x Visium Mouse Brain slices.

Default: official Adult Mouse Brain Coronal.
Optional: Sagittal Anterior / Posterior.

Outputs:
  - domain map over H&E + vector-ish domain contours
  - spot-level domain table (+ Slc25a38 / Stat6 log1p)
"""
from __future__ import annotations

import argparse
import json
import os
import random
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import cv2
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import SpaGCN as spg
import torch
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import binary_dilation
from skimage import measure

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
WORK = ROOT / "data/09_spatial/_work_visium_core"
OUT_BASE = ROOT / "figures/fig6_updated_candidates"
STAT_BASE = OUT_BASE / "stats_tables" / "spagcn_domains"

SAMPLES = {
    "coronal": {
        "label": "Adult_Coronal",
        "dir": WORK / "10x_coronal" / "V1_Adult_Mouse_Brain",
        "n_clusters": 10,
        "title": "10x Mouse Brain Coronal — SpaGCN Spatial Domains",
        "stem": "Fig6D3_10x_coronal_spagcn_domains",
    },
    "sagittal_anterior": {
        "label": "Sagittal_Anterior",
        "dir": WORK / "10x_sagittal" / "V1_Mouse_Brain_Sagittal_Anterior",
        "n_clusters": 12,
        "title": "10x Mouse Brain Sagittal Anterior — SpaGCN Spatial Domains",
        "stem": "Fig6D3_10x_sagittal_anterior_spagcn_domains",
    },
    "sagittal_posterior": {
        "label": "Sagittal_Posterior",
        "dir": WORK / "10x_sagittal" / "V1_Mouse_Brain_Sagittal_Posterior",
        "n_clusters": 12,
        "title": "10x Mouse Brain Sagittal Posterior — SpaGCN Spatial Domains",
        "stem": "Fig6D3_10x_sagittal_posterior_spagcn_domains",
    },
}

ALPHA_HISTO = 1.0
BETA_DIST = 49.0
P_PROP = 0.5
SEED = 100
CORE_GENES = ["Slc25a38", "Stat6"]

PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#2B6CB0", "#D53E4F", "#66C2A5", "#3288BD",
]


def set_seed(seed: int = SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def load_visium(visium_dir: Path):
    h5_path = visium_dir / "filtered_feature_bc_matrix.h5"
    spatial_dir = visium_dir / "spatial"
    if not h5_path.exists():
        # also accept linked/original naming
        hits = list(visium_dir.glob("*filtered_feature_bc_matrix.h5"))
        if not hits:
            raise FileNotFoundError(h5_path)
        h5_path = hits[0]

    adata = sc.read_10x_h5(str(h5_path))
    adata.var_names_make_unique()

    pos_parquet = spatial_dir / "tissue_positions.parquet"
    pos_csv = spatial_dir / "tissue_positions_list.csv"
    if pos_parquet.exists():
        pos_df = pd.read_parquet(pos_parquet).set_index("barcode")
        if "in_tissue" in pos_df.columns:
            pos_df = pos_df[pos_df["in_tissue"] == 1]
        common = [b for b in adata.obs_names if b in pos_df.index]
        adata = adata[common, :].copy()
        pos_df = pos_df.loc[common]
        array_row = pos_df["array_row"].to_numpy()
        array_col = pos_df["array_col"].to_numpy()
        pxl_x = pos_df["pxl_col_in_fullres"].to_numpy()
        pxl_y = pos_df["pxl_row_in_fullres"].to_numpy()
    elif pos_csv.exists():
        pos_df = pd.read_csv(pos_csv, header=None, index_col=0)
        pos_df.columns = ["in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
        pos_df = pos_df[pos_df["in_tissue"] == 1]
        common = [b for b in adata.obs_names if b in pos_df.index]
        adata = adata[common, :].copy()
        pos_df = pos_df.loc[common]
        array_row = pos_df["array_row"].to_numpy()
        array_col = pos_df["array_col"].to_numpy()
        pxl_x = pos_df["pxl_col"].to_numpy()
        pxl_y = pos_df["pxl_row"].to_numpy()
    else:
        raise FileNotFoundError(f"no tissue_positions in {spatial_dir}")

    img_hires = spatial_dir / "tissue_hires_image.png"
    img_lowres = spatial_dir / "tissue_lowres_image.png"
    sf_path = spatial_dir / "scalefactors_json.json"
    scale_factor = 1.0
    if sf_path.exists():
        sf = json.loads(sf_path.read_text())
        if img_hires.exists():
            scale_factor = float(sf.get("tissue_hires_scalef", 1.0))
        elif img_lowres.exists():
            scale_factor = float(sf.get("tissue_lowres_scalef", 1.0))

    img_path = img_hires if img_hires.exists() else (img_lowres if img_lowres.exists() else None)
    if img_path is not None:
        img_bgr = cv2.imread(str(img_path))
        img_rgb = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2RGB)
        x_img = pxl_x * scale_factor
        y_img = pxl_y * scale_factor
    else:
        img_rgb = None
        x_img = pxl_x.astype(float)
        y_img = pxl_y.astype(float)

    adata.obs["array_row"] = array_row
    adata.obs["array_col"] = array_col
    adata.obs["x_img"] = x_img
    adata.obs["y_img"] = y_img
    adata.obsm["spatial"] = np.column_stack([x_img, y_img])
    return adata, img_rgb, array_row, array_col, x_img, y_img


def run_spagcn(adata, img_rgb, array_row, array_col, x_img, y_img, n_clusters: int):
    adata_spg = adata.copy()
    spg.prefilter_genes(adata_spg, min_cells=3)
    spg.prefilter_specialgenes(adata_spg)
    sc.pp.normalize_per_cell(adata_spg)
    sc.pp.log1p(adata_spg)
    # SpaGCN 1.2.x calls adata.X.A (legacy scipy); np.matrix still exposes .A
    if hasattr(adata_spg.X, "toarray"):
        adata_spg.X = adata_spg.X.toarray()
    adata_spg.X = np.matrix(np.asarray(adata_spg.X, dtype=np.float32))

    # SpaGCN image indexing requires integer pixel coordinates
    x_pixel = np.asarray(np.rint(x_img), dtype=int).tolist()
    y_pixel = np.asarray(np.rint(y_img), dtype=int).tolist()
    adj = spg.calculate_adj_matrix(
        x=x_img.tolist(),
        y=y_img.tolist(),
        x_pixel=x_pixel,
        y_pixel=y_pixel,
        image=img_rgb,
        beta=BETA_DIST,
        alpha=ALPHA_HISTO,
        histology=(img_rgb is not None),
    )
    l_val = spg.search_l(P_PROP, adj, start=0.01, end=1000, tol=0.01, max_run=100)
    print(f"  l={l_val:.4f}")
    res_val = spg.search_res(
        adata_spg, adj, l_val, n_clusters,
        start=0.4, step=0.1, tol=5e-3, lr=0.05, max_epochs=20,
        r_seed=SEED, t_seed=SEED, n_seed=SEED,
    )
    print(f"  res={res_val}")

    # SpaGCN 1.2.7 train() has no r_seed/t_seed/n_seed; seed via set_seed above
    set_seed(SEED)
    clf = spg.SpaGCN()
    clf.set_l(l_val)
    clf.train(
        adata_spg, adj,
        init_spa=True, init="louvain",
        res=res_val, tol=5e-3, lr=0.05, max_epochs=200,
    )
    y_pred, _ = clf.predict()

    adj_2d = spg.calculate_adj_matrix(
        x=array_row.tolist(),
        y=array_col.tolist(),
        histology=False,
    )
    refined_pred = spg.refine(
        sample_id=adata_spg.obs_names.tolist(),
        pred=y_pred,
        dis=adj_2d,
        shape="hexagon",
    )
    adata.obs["spagcn_raw"] = pd.Categorical(y_pred)
    adata.obs["spagcn_domain"] = pd.Categorical(refined_pred)
    return adata, adata_spg


def export_table(adata, adata_spg, array_row, array_col, x_img, y_img, out_csv: Path):
    export_df = pd.DataFrame({
        "barcode": adata.obs_names,
        "array_row": array_row,
        "array_col": array_col,
        "x_img": x_img,
        "y_img": y_img,
        "spagcn_domain": adata.obs["spagcn_domain"].astype(str),
    })
    for g in CORE_GENES:
        if g in adata_spg.var_names:
            vals = adata_spg[:, g].X
            vals = vals.toarray().ravel() if hasattr(vals, "toarray") else np.asarray(vals).ravel()
            export_df[f"{g}_log1p"] = vals
        else:
            print(f"  WARNING missing gene {g}")
    export_df.to_csv(out_csv, index=False)
    print("wrote", out_csv)
    return export_df


def _domain_contours_img(array_row, array_col, x_img, y_img, domain_mask):
    """Marching-squares contours on Visium array grid, mapped to image coords.

    Avoids ConvexHull spider-web artifacts on non-convex / multi-lobed domains.
    """
    rows = np.asarray(array_row, dtype=int)
    cols = np.asarray(array_col, dtype=int)
    mask = np.asarray(domain_mask, dtype=bool)
    if mask.sum() < 3:
        return [], None

    r0, r1 = int(rows.min()), int(rows.max())
    c0, c1 = int(cols.min()), int(cols.max())
    grid = np.zeros((r1 - r0 + 3, c1 - c0 + 3), dtype=bool)
    grid[rows[mask] - r0 + 1, cols[mask] - c0 + 1] = True
    # slight dilation fills Visium hex gaps so contours stay continuous
    grid = binary_dilation(grid, iterations=1)

    interp_x = LinearNDInterpolator(
        np.column_stack([rows, cols]), np.asarray(x_img, dtype=float)
    )
    interp_y = LinearNDInterpolator(
        np.column_stack([rows, cols]), np.asarray(y_img, dtype=float)
    )

    contours_xy = []
    for cont in measure.find_contours(grid.astype(float), 0.5):
        rr = cont[:, 0] + (r0 - 1)
        cc = cont[:, 1] + (c0 - 1)
        xx = interp_x(rr, cc)
        yy = interp_y(rr, cc)
        ok = np.isfinite(xx) & np.isfinite(yy)
        if ok.sum() < 4:
            continue
        # drop NaN gaps; keep longest contiguous run
        if not ok.all():
            # simple: keep only finite points (may break closed loop slightly)
            xx, yy = xx[ok], yy[ok]
        contours_xy.append(np.column_stack([xx, yy]))

    pts = np.column_stack([x_img[mask], y_img[mask]])
    centroid = (float(pts[:, 0].mean()), float(pts[:, 1].mean()))
    return contours_xy, centroid


def plot_domains(adata, img_rgb, x_img, y_img, title: str, out_stem: Path):
    domains = sorted(adata.obs["spagcn_domain"].unique().tolist(), key=lambda z: int(z))
    dom_colors = {d: PALETTE[i % len(PALETTE)] for i, d in enumerate(domains)}
    array_row = adata.obs["array_row"].to_numpy()
    array_col = adata.obs["array_col"].to_numpy()

    plt.rcParams["font.sans-serif"] = "DejaVu Sans"
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.8

    fig, ax = plt.subplots(figsize=(8.8, 7.2), dpi=300)

    if img_rgb is not None:
        h, w, _ = img_rgb.shape
        ax.imshow(img_rgb, origin="upper", alpha=0.55)
        pad_x = max(40, int((x_img.max() - x_img.min()) * 0.08))
        pad_y = max(40, int((y_img.max() - y_img.min()) * 0.08))
        ax.set_xlim(max(0, x_img.min() - pad_x), min(w, x_img.max() + pad_x))
        ax.set_ylim(min(h, y_img.max() + pad_y), max(0, y_img.min() - pad_y))
    else:
        ax.invert_yaxis()

    for d in domains:
        mask = (adata.obs["spagcn_domain"].astype(str) == str(d)).to_numpy()
        pts = np.column_stack([x_img[mask], y_img[mask]])
        ax.scatter(
            pts[:, 0], pts[:, 1],
            s=18, c=dom_colors[d], alpha=0.82,
            edgecolors="none", label=f"Domain {d}",
        )
        contours, centroid = _domain_contours_img(
            array_row, array_col, x_img, y_img, mask
        )
        for poly in contours:
            ax.plot(
                poly[:, 0], poly[:, 1],
                color="#1A202C", linewidth=1.05, alpha=0.9,
            )
        if centroid is not None:
            ax.text(
                centroid[0], centroid[1], str(d),
                fontsize=8.5, fontweight="bold", color="#111111",
                ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                          edgecolor="none", alpha=0.72),
            )

    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(
        f"{title} (k={len(domains)})",
        fontsize=11.5, fontweight="bold", pad=10, color="#111111",
    )
    legend_patches = [
        mpatches.Patch(facecolor=dom_colors[d], edgecolor="#222222",
                       linewidth=0.5, label=f"Domain {d}")
        for d in domains
    ]
    ax.legend(
        handles=legend_patches,
        loc="center left", bbox_to_anchor=(1.01, 0.5),
        frameon=False, fontsize=8.5, title="Spatial Domain", title_fontsize=9,
    )
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def replot_one(key: str):
    """Re-draw domain map from cached h5ad (skip SpaGCN)."""
    cfg = SAMPLES[key]
    h5ad = STAT_BASE / key / f"{cfg['label']}_spagcn.h5ad"
    if not h5ad.exists():
        raise FileNotFoundError(h5ad)
    adata = sc.read_h5ad(h5ad)
    x_img = adata.obs["x_img"].to_numpy()
    y_img = adata.obs["y_img"].to_numpy()
    # reload H&E for background
    _, img_rgb, *_ = load_visium(cfg["dir"])
    OUT_BASE.mkdir(parents=True, exist_ok=True)
    plot_domains(adata, img_rgb, x_img, y_img, cfg["title"], OUT_BASE / cfg["stem"])


def process_one(key: str):
    cfg = SAMPLES[key]
    visium_dir = cfg["dir"]
    if not visium_dir.exists():
        raise FileNotFoundError(visium_dir)

    out_dir = STAT_BASE / key
    out_dir.mkdir(parents=True, exist_ok=True)
    OUT_BASE.mkdir(parents=True, exist_ok=True)

    print(f"==== {key}: {visium_dir}")
    set_seed(SEED)
    adata, img_rgb, array_row, array_col, x_img, y_img = load_visium(visium_dir)
    print(f"  spots={adata.n_obs} genes={adata.n_vars}")

    adata, adata_spg = run_spagcn(
        adata, img_rgb, array_row, array_col, x_img, y_img, cfg["n_clusters"]
    )
    n_dom = adata.obs["spagcn_domain"].nunique()
    print(f"  domains={n_dom}")

    export_table(
        adata, adata_spg, array_row, array_col, x_img, y_img,
        out_dir / f"{cfg['label']}_spagcn_domains.csv",
    )
    # also save anndata for reuse
    adata.write_h5ad(out_dir / f"{cfg['label']}_spagcn.h5ad")

    plot_domains(
        adata, img_rgb, x_img, y_img,
        cfg["title"],
        OUT_BASE / cfg["stem"],
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "samples", nargs="*", default=["coronal"],
        help="one or more of: coronal sagittal_anterior sagittal_posterior all",
    )
    ap.add_argument(
        "--replot", action="store_true",
        help="only redraw figures from cached *_spagcn.h5ad (skip SpaGCN)",
    )
    args = ap.parse_args()
    keys = args.samples
    if "all" in keys:
        keys = list(SAMPLES.keys())
    for k in keys:
        if k not in SAMPLES:
            raise SystemExit(f"unknown sample key: {k}; choose from {list(SAMPLES)}")
        if args.replot:
            replot_one(k)
        else:
            process_one(k)


if __name__ == "__main__":
    main()
