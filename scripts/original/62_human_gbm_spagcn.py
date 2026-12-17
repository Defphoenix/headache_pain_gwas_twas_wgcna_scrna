#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""
SpaGCN (k=12, alpha=1.0, beta=49.0, seed=100) for 10x Human Glioblastoma Visium:

1) CytAssist FFPE Human Brain Cancer, 11 mm capture area
2) Parent Visium Human Glioblastoma (fresh frozen, whole transcriptome)

Human gene symbols: SLC25A38, STAT6.
Note: these are tumor/pathology slices, NOT healthy whole-brain sections.
"""
from __future__ import annotations
import os

import argparse
import json
import random
import tarfile
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import cv2
import geopandas as gpd
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import SpaGCN as spg
import torch
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from shapely.geometry import MultiPolygon, Point, Polygon
from shapely.ops import unary_union

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
RAW = ROOT / "data/09_spatial/10x_human_gbm"
WORK = ROOT / "data/09_spatial/_work_visium_core/10x_human_gbm"
OUT_FIG = ROOT / "figures/fig6_updated_candidates"
OUT_STAT = OUT_FIG / "stats_tables" / "human_gbm_spagcn"

N_CLUSTERS = 12
ALPHA_HISTO = 1.0
BETA_DIST = 49.0
P_PROP = 0.5
SEED = 100
CORE_GENES = ["SLC25A38", "STAT6"]
SMOOTH_RATIO = 1.15
SIMPLIFY_RATIO = 0.22
MIN_POLY_AREA_RATIO = 0.03
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#8CD17D",
    "#2B6CB0", "#D53E4F",
]

SAMPLES = {
    "CytAssist_11mm_FFPE": {
        "raw_dir": RAW / "CytAssist_11mm_FFPE",
        "h5_glob": "*filtered_feature_bc_matrix.h5",
        "spatial_tar_glob": "*_spatial.tar.gz",
        "title": "10x CytAssist FFPE Human Brain Cancer (GBM, 11 mm)",
        "stem": "Fig6D3_human_CytAssist_11mm_FFPE_GBM",
        "note": "FFPE glioblastoma multiforme; pathology / TME slice (not healthy whole brain).",
    },
    "Parent_Visium_GBM": {
        "raw_dir": RAW / "Parent_Visium",
        "h5_glob": "*filtered_feature_bc_matrix.h5",
        "spatial_tar_glob": "*_spatial.tar.gz",
        "title": "10x Visium Human Glioblastoma (fresh frozen, WTA)",
        "stem": "Fig6D3_human_Parent_Visium_GBM",
        "note": "Fresh-frozen GBM whole-transcriptome Visium; tumor section, not healthy cortex atlas.",
    },
}


def set_seed(seed: int = SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def set_pub_rc() -> None:
    plt.rcParams.update({
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 10,
        "axes.titlesize": 11.5,
        "legend.fontsize": 9,
        "legend.title_fontsize": 10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def prepare_sample(key: str) -> Path:
    cfg = SAMPLES[key]
    raw_dir = cfg["raw_dir"]
    dest = WORK / key
    dest.mkdir(parents=True, exist_ok=True)
    spat = dest / "spatial"
    spat.mkdir(parents=True, exist_ok=True)

    h5s = list(raw_dir.glob(cfg["h5_glob"]))
    if not h5s:
        raise FileNotFoundError(f"no h5 in {raw_dir}")
    h5_dest = dest / "filtered_feature_bc_matrix.h5"
    if not h5_dest.exists():
        h5_dest.symlink_to(h5s[0].resolve())

    # extract spatial if needed
    need = not (spat / "scalefactors_json.json").exists()
    if need:
        tars = list(raw_dir.glob(cfg["spatial_tar_glob"]))
        if not tars:
            raise FileNotFoundError(f"no spatial tar in {raw_dir}")
        with tarfile.open(tars[0], "r:gz") as tf:
            tf.extractall(dest)
        # flatten if nested
        for cand in [dest / "spatial", *dest.glob("*/spatial")]:
            if cand.is_dir() and cand != spat:
                for f in cand.iterdir():
                    target = spat / f.name
                    if not target.exists():
                        target.symlink_to(f.resolve()) if f.is_file() else None
                        if f.is_file() and not target.exists():
                            import shutil
                            shutil.copy2(f, target)
                break
        # also copy files dumped directly into dest/spatial or dest/
        for name in [
            "tissue_hires_image.png", "tissue_lowres_image.png",
            "scalefactors_json.json", "tissue_positions_list.csv",
            "tissue_positions.csv", "tissue_positions.parquet",
        ]:
            for hit in dest.rglob(name):
                target = spat / name
                if hit.is_file() and not target.exists():
                    target.symlink_to(hit.resolve())
    return dest


def load_visium(sample_dir: Path):
    h5 = sample_dir / "filtered_feature_bc_matrix.h5"
    spatial_dir = sample_dir / "spatial"
    adata = sc.read_10x_h5(str(h5))
    adata.var_names_make_unique()

    pos_parquet = spatial_dir / "tissue_positions.parquet"
    pos_csv_new = spatial_dir / "tissue_positions.csv"
    pos_csv = spatial_dir / "tissue_positions_list.csv"

    if pos_parquet.exists():
        pos_df = pd.read_parquet(pos_parquet)
        if "barcode" in pos_df.columns:
            pos_df = pos_df.set_index("barcode")
        else:
            pos_df = pos_df.set_index(pos_df.columns[0])
    elif pos_csv_new.exists():
        pos_df = pd.read_csv(pos_csv_new)
        if "barcode" in pos_df.columns:
            pos_df = pos_df.set_index("barcode")
        else:
            pos_df = pos_df.set_index(pos_df.columns[0])
    elif pos_csv.exists():
        pos_df = pd.read_csv(pos_csv, header=None, index_col=0)
        pos_df.columns = ["in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    else:
        raise FileNotFoundError(f"no tissue positions in {spatial_dir}")

    # normalize column names
    rename = {
        "pxl_col_in_fullres": "pxl_col",
        "pxl_row_in_fullres": "pxl_row",
        "pxl_col_in_fullres ".strip(): "pxl_col",
    }
    pos_df = pos_df.rename(columns=rename)
    if "pxl_col" not in pos_df.columns and "pxl_col_in_fullres" in pos_df.columns:
        pos_df["pxl_col"] = pos_df["pxl_col_in_fullres"]
        pos_df["pxl_row"] = pos_df["pxl_row_in_fullres"]
    if "in_tissue" in pos_df.columns:
        pos_df = pos_df[pos_df["in_tissue"] == 1]

    common = [b for b in adata.obs_names if b in pos_df.index]
    adata = adata[common, :].copy()
    pos_df = pos_df.loc[common]
    array_row = pos_df["array_row"].to_numpy()
    array_col = pos_df["array_col"].to_numpy()
    # support both naming schemes
    if "pxl_col" in pos_df.columns:
        pxl_x = pos_df["pxl_col"].to_numpy(dtype=float)
        pxl_y = pos_df["pxl_row"].to_numpy(dtype=float)
    else:
        pxl_x = pos_df["pxl_col_in_fullres"].to_numpy(dtype=float)
        pxl_y = pos_df["pxl_row_in_fullres"].to_numpy(dtype=float)

    img_hires = spatial_dir / "tissue_hires_image.png"
    img_lowres = spatial_dir / "tissue_lowres_image.png"
    sf_path = spatial_dir / "scalefactors_json.json"
    scale_factor = 1.0
    spot_radius_px = None
    if sf_path.exists():
        sf = json.loads(sf_path.read_text())
        if img_hires.exists():
            scale_factor = float(sf.get("tissue_hires_scalef", 1.0))
        elif img_lowres.exists():
            scale_factor = float(sf.get("tissue_lowres_scalef", 1.0))
        if "spot_diameter_fullres" in sf:
            spot_radius_px = 0.5 * float(sf["spot_diameter_fullres"]) * scale_factor

    img_path = img_hires if img_hires.exists() else (img_lowres if img_lowres.exists() else None)
    img_rgb = cv2.cvtColor(cv2.imread(str(img_path)), cv2.COLOR_BGR2RGB) if img_path else None
    x_img = pxl_x * scale_factor
    y_img = pxl_y * scale_factor
    coords = np.column_stack([x_img, y_img])
    nn_dist = float(np.median(cKDTree(coords).query(coords, k=2)[0][:, 1]))
    if spot_radius_px is None or spot_radius_px <= 0:
        spot_radius_px = nn_dist * 0.52

    adata.obs["array_row"] = array_row
    adata.obs["array_col"] = array_col
    adata.obs["x_img"] = x_img
    adata.obs["y_img"] = y_img
    return adata, array_row, array_col, x_img, y_img, coords, img_rgb, spot_radius_px, nn_dist


def run_spagcn(adata, img_rgb, array_row, array_col, x_img, y_img):
    set_seed(SEED)
    adata_spg = adata.copy()
    spg.prefilter_genes(adata_spg, min_cells=3)
    spg.prefilter_specialgenes(adata_spg)
    sc.pp.normalize_per_cell(adata_spg)
    sc.pp.log1p(adata_spg)
    if hasattr(adata_spg.X, "toarray"):
        adata_spg.X = adata_spg.X.toarray()
    adata_spg.X = np.matrix(np.asarray(adata_spg.X, dtype=np.float32))

    # SpaGCN indexes image as image[x_pixel, y_pixel] == image[row, col]
    # so x_pixel must be pxl_row (y_img), y_pixel must be pxl_col (x_img).
    if img_rgb is not None:
        h_img, w_img = img_rgb.shape[:2]
        row_pix = np.clip(np.rint(y_img).astype(int), 0, h_img - 1)
        col_pix = np.clip(np.rint(x_img).astype(int), 0, w_img - 1)
    else:
        row_pix = np.rint(y_img).astype(int)
        col_pix = np.rint(x_img).astype(int)

    use_histo = img_rgb is not None
    adj = spg.calculate_adj_matrix(
        x=x_img.tolist(), y=y_img.tolist(),
        x_pixel=row_pix.tolist(), y_pixel=col_pix.tolist(),
        image=img_rgb, beta=BETA_DIST, alpha=ALPHA_HISTO,
        histology=use_histo,
    )
    if use_histo and (not np.isfinite(adj).all()):
        print("  histology adj has NaN/Inf — fallback to xy-only adj")
        adj = spg.calculate_adj_matrix(
            x=x_img.tolist(), y=y_img.tolist(), histology=False
        )
        use_histo = False

    l_val = spg.search_l(P_PROP, adj, start=0.01, end=1000, tol=0.01, max_run=100)
    if l_val is None:
        print("  search_l failed — retry xy-only adj")
        adj = spg.calculate_adj_matrix(
            x=x_img.tolist(), y=y_img.tolist(), histology=False
        )
        l_val = spg.search_l(P_PROP, adj, start=0.01, end=1000, tol=0.01, max_run=100)
    if l_val is None:
        raise RuntimeError("SpaGCN search_l returned None")
    print(f"  l={l_val:.4f} histology={use_histo}")
    res_val = spg.search_res(
        adata_spg, adj, l_val, N_CLUSTERS,
        start=0.4, step=0.1, tol=5e-3, lr=0.05, max_epochs=20,
        r_seed=SEED, t_seed=SEED, n_seed=SEED,
    )
    print(f"  res={res_val}")
    set_seed(SEED)
    clf = spg.SpaGCN()
    clf.set_l(l_val)
    clf.train(
        adata_spg, adj, init_spa=True, init="louvain",
        res=res_val, tol=5e-3, lr=0.05, max_epochs=200,
    )
    y_pred, _ = clf.predict()
    adj_2d = spg.calculate_adj_matrix(
        x=array_row.tolist(), y=array_col.tolist(), histology=False
    )
    refined = spg.refine(
        sample_id=adata_spg.obs_names.tolist(),
        pred=y_pred, dis=adj_2d, shape="hexagon",
    )
    domains = sorted({str(x) for x in refined}, key=lambda z: int(z))
    adata_spg.obs["spagcn_domain"] = pd.Categorical(
        [str(x) for x in refined], categories=domains, ordered=True
    )
    return adata_spg, domains


def _vals(adata, gene: str) -> np.ndarray:
    x = adata[:, gene].X
    return x.toarray().ravel().astype(float) if hasattr(x, "toarray") else np.asarray(x).ravel().astype(float)


def core_stats(adata_spg, sample_name: str) -> pd.DataFrame:
    present = [g for g in CORE_GENES if g in adata_spg.var_names]
    print(f"  Found core genes: {present}")
    if not present:
        raise RuntimeError("SLC25A38/STAT6 not found in var_names")
    domains = list(adata_spg.obs["spagcn_domain"].cat.categories)
    arrays = {g: _vals(adata_spg, g) for g in present}
    gmean = {g: float(v.mean()) for g, v in arrays.items()}
    rows = []
    for d in domains:
        mask = (adata_spg.obs["spagcn_domain"].astype(str) == str(d)).to_numpy()
        r = {"dataset": sample_name, "domain": int(d), "n_spots": int(mask.sum())}
        for g in present:
            sub = arrays[g][mask]
            m_v = float(sub.mean())
            r[f"{g}_mean_log1p"] = m_v
            r[f"{g}_pct_expr"] = float((sub > 0).mean() * 100.0)
            r[f"{g}_enrich"] = m_v / gmean[g] if gmean[g] > 0 else np.nan
        rows.append(r)
    return pd.DataFrame(rows), present


def domain_markers(adata_spg, sample_name: str) -> pd.DataFrame:
    sc.tl.rank_genes_groups(adata_spg, groupby="spagcn_domain", method="wilcoxon", use_raw=False)
    rows = []
    for d in adata_spg.obs["spagcn_domain"].cat.categories:
        mdf = sc.get.rank_genes_groups_df(adata_spg, group=d).head(15)
        for rank_i, (_, row) in enumerate(mdf.iterrows(), start=1):
            rows.append({
                "dataset": sample_name, "domain": int(d), "rank": rank_i,
                "gene": row["names"],
                "logfoldchanges": row.get("logfoldchanges", np.nan),
                "pvals_adj": row.get("pvals_adj", np.nan),
            })
    return pd.DataFrame(rows)


def build_smoothed_gdf(domains, coords, labels, spot_radius_px, nn_dist):
    smooth_dist = nn_dist * SMOOTH_RATIO
    simplify_tol = nn_dist * SIMPLIFY_RATIO
    recs = []
    for d in domains:
        mask = labels == str(d)
        pts = coords[mask]
        if len(pts) == 0:
            continue
        merged = unary_union([
            Point(float(px), float(py)).buffer(spot_radius_px * 1.15, resolution=12)
            for px, py in pts
        ])
        closed = merged.buffer(smooth_dist, resolution=12).buffer(-smooth_dist, resolution=12)
        simp = closed.simplify(tolerance=simplify_tol, preserve_topology=True)
        polys = []
        if isinstance(simp, Polygon) and not simp.is_empty:
            polys.append(simp)
        elif isinstance(simp, MultiPolygon):
            polys.extend([g for g in simp.geoms if not g.is_empty])
        if not polys:
            continue
        max_a = max(p.area for p in polys)
        kept = [p for p in polys if p.area >= max_a * MIN_POLY_AREA_RATIO]
        recs.append({"domain_id": int(d), "geometry": unary_union(kept) if kept else unary_union(polys)})
    return gpd.GeoDataFrame(recs, geometry="geometry")


def plot_domains(gdf, img_rgb, x_img, y_img, title, subtitle, out_stem: Path):
    set_pub_rc()
    domains = sorted(gdf["domain_id"].tolist())
    colors = {int(d): PALETTE[i % len(PALETTE)] for i, d in enumerate(domains)}
    fig, ax = plt.subplots(figsize=(9.0, 7.6), dpi=300)
    if img_rgb is not None:
        h, w, _ = img_rgb.shape
        ax.imshow(img_rgb, origin="upper", alpha=0.55)
        px = max(35, int((x_img.max() - x_img.min()) * 0.06))
        py = max(35, int((y_img.max() - y_img.min()) * 0.06))
        ax.set_xlim(max(0, x_img.min() - px), min(w, x_img.max() + px))
        ax.set_ylim(min(h, y_img.max() + py), max(0, y_img.min() - py))
    else:
        ax.invert_yaxis()
    ax.scatter(x_img, y_img, s=4, color="#222222", alpha=0.15, edgecolors="none", zorder=2)
    for _, row in gdf.iterrows():
        did = int(row["domain_id"])
        col = colors[did]
        geom = row["geometry"]
        polys = [geom] if isinstance(geom, Polygon) else list(geom.geoms)
        for p in polys:
            if p.is_empty:
                continue
            ex, ey = p.exterior.xy
            ax.fill(ex, ey, facecolor=col, alpha=0.36, edgecolor="none", zorder=3)
            ax.plot(ex, ey, color="#1F2937", linewidth=1.15, alpha=0.92, zorder=4)
        pt = max(polys, key=lambda p: p.area).representative_point()
        ax.text(pt.x, pt.y, str(did), fontsize=8.5, fontweight="bold",
                ha="center", va="center", zorder=5,
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                          edgecolor="#333333", linewidth=0.5, alpha=0.82))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{title}\nSpaGCN Domains (k={N_CLUSTERS}) — {subtitle}",
                 fontweight="bold", pad=10, fontsize=11)
    handles = [mpatches.Patch(facecolor=colors[int(d)], alpha=0.55,
                              edgecolor="#1F2937", label=f"Domain {d}") for d in domains]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
              frameon=False, title="Spatial Domain")
    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_stem.with_suffix(f".{ext}"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def plot_core_spatial(adata_spg, img_rgb, x_img, y_img, gdf, genes, title, out_stem: Path):
    set_pub_rc()
    n = len(genes)
    fig, axes = plt.subplots(1, n, figsize=(6.2 * n, 5.6), dpi=300)
    if n == 1:
        axes = [axes]
    for ax, g in zip(axes, genes):
        vals = _vals(adata_spg, g)
        if img_rgb is not None:
            h, w, _ = img_rgb.shape
            ax.imshow(img_rgb, origin="upper", alpha=0.45)
            px = max(35, int((x_img.max() - x_img.min()) * 0.06))
            py = max(35, int((y_img.max() - y_img.min()) * 0.06))
            ax.set_xlim(max(0, x_img.min() - px), min(w, x_img.max() + px))
            ax.set_ylim(min(h, y_img.max() + py), max(0, y_img.min() - py))
        scp = ax.scatter(x_img, y_img, c=vals, cmap="magma", s=10, alpha=0.9, edgecolors="none")
        for _, row in gdf.iterrows():
            geom = row["geometry"]
            polys = [geom] if isinstance(geom, Polygon) else list(geom.geoms)
            for p in polys:
                if not p.is_empty:
                    ex, ey = p.exterior.xy
                    ax.plot(ex, ey, color="#FFFFFF", linewidth=0.65, alpha=0.7)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{title}\n{g} (log1p)", fontweight="bold")
        plt.colorbar(scp, ax=ax, fraction=0.04, pad=0.02)
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def summarize(df_stats: pd.DataFrame, present: list[str], sample_name: str) -> dict:
    rho = pval = np.nan
    if len(present) >= 2:
        rho, pval = spearmanr(df_stats[f"{present[0]}_mean_log1p"], df_stats[f"{present[1]}_mean_log1p"])
    tops = {}
    for g in present:
        top = df_stats.sort_values(f"{g}_enrich", ascending=False).head(3)
        tops[g] = "; ".join(
            f"D{int(r.domain)}({r[f'{g}_enrich']:.2f}x,{r[f'{g}_pct_expr']:.1f}%)"
            for _, r in top.iterrows()
        )
    overlap = "NA"
    if len(present) >= 2:
        t0 = set(df_stats.sort_values(f"{present[0]}_enrich", ascending=False).head(3)["domain"].astype(int))
        t1 = set(df_stats.sort_values(f"{present[1]}_enrich", ascending=False).head(3)["domain"].astype(int))
        ov = t0 & t1
        overlap = str(sorted(ov)) if ov else "None"
    return {
        "dataset": sample_name,
        "n_spots": int(df_stats["n_spots"].sum()),
        "n_domains": int(df_stats.shape[0]),
        "genes_found": ",".join(present),
        "spearman_rho": round(float(rho), 3) if np.isfinite(rho) else np.nan,
        "spearman_p": round(float(pval), 4) if np.isfinite(pval) else np.nan,
        "SLC25A38_enrich_range": (
            f"{df_stats['SLC25A38_enrich'].min():.2f}-{df_stats['SLC25A38_enrich'].max():.2f}x"
            if "SLC25A38_enrich" in df_stats else "NA"
        ),
        "STAT6_enrich_range": (
            f"{df_stats['STAT6_enrich'].min():.2f}-{df_stats['STAT6_enrich'].max():.2f}x"
            if "STAT6_enrich" in df_stats else "NA"
        ),
        "SLC25A38_top3": tops.get("SLC25A38", "NA"),
        "STAT6_top3": tops.get("STAT6", "NA"),
        "top3_overlap": overlap,
        "context": "GBM tumor / pathology slice (not healthy whole-brain atlas)",
    }


def process_one(key: str):
    cfg = SAMPLES[key]
    out_dir = OUT_STAT / key
    out_dir.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)

    print(f"==== {key}")
    sample_dir = prepare_sample(key)
    adata, array_row, array_col, x_img, y_img, coords, img_rgb, spot_r, nn_dist = load_visium(sample_dir)
    print(f"  spots={adata.n_obs} genes={adata.n_vars}")
    present0 = [g for g in CORE_GENES if g in adata.var_names]
    print(f"  raw gene check: {present0}")

    adata_spg, domains = run_spagcn(adata, img_rgb, array_row, array_col, x_img, y_img)
    print(f"  domains={len(domains)}")

    df_stats, present = core_stats(adata_spg, key)
    df_stats.to_csv(out_dir / f"core_gene_stats_{key}.csv", index=False)
    df_markers = domain_markers(adata_spg, key)
    df_markers.to_csv(out_dir / f"domain_markers_{key}.csv", index=False)

    labels = adata_spg.obs["spagcn_domain"].astype(str).to_numpy()
    gdf = build_smoothed_gdf(domains, coords, labels, spot_r, nn_dist)
    try:
        gdf.to_file(out_dir / f"smoothed_domains_{key}.geojson", driver="GeoJSON")
    except Exception as e:
        print("  geojson warn:", e)

    plot_domains(
        gdf, img_rgb, x_img, y_img, cfg["title"], cfg["note"],
        OUT_FIG / f"{cfg['stem']}_spagcn_domains_smooth",
    )
    plot_core_spatial(
        adata_spg, img_rgb, x_img, y_img, gdf, present, cfg["title"],
        OUT_FIG / f"{cfg['stem']}_core_on_spagcn_smooth",
    )
    adata_spg.write_h5ad(out_dir / f"{key}_spagcn.h5ad")
    summary = summarize(df_stats, present, key)
    print(summary)
    return summary, df_stats


def plot_human_vs_mouse_consistency(df_summary: pd.DataFrame, out_stem: Path):
    """Optional tiny summary bar of Spearman + enrich ranges for human GBM samples."""
    set_pub_rc()
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=300)
    names = df_summary["dataset"].tolist()
    rhos = df_summary["spearman_rho"].astype(float).tolist()
    cols = ["#E15759" if r < 0.35 else "#F28E2B" for r in rhos]
    ax.barh(names, rhos, color=cols)
    ax.axvline(0, color="#333", lw=0.8)
    ax.set_xlabel("Domain-mean Spearman (SLC25A38 vs STAT6)")
    ax.set_title("Human GBM Visium — core-gene spatial offset\n(tumor/pathology slices; not healthy atlas)",
                 fontweight="bold")
    for i, r in enumerate(rhos):
        ax.text(r + 0.02 * np.sign(r + 1e-9), i, f"{r:.2f}", va="center", fontsize=9)
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "samples", nargs="*",
        default=["Parent_Visium_GBM", "CytAssist_11mm_FFPE"],
        help="Parent_Visium_GBM and/or CytAssist_11mm_FFPE",
    )
    args = ap.parse_args()
    OUT_STAT.mkdir(parents=True, exist_ok=True)

    rows = []
    for key in args.samples:
        if key not in SAMPLES:
            raise SystemExit(f"unknown {key}; choose from {list(SAMPLES)}")
        summary, _ = process_one(key)
        rows.append(summary)

    df_summary = pd.DataFrame(rows)
    df_summary.to_csv(OUT_STAT / "human_gbm_consistency_summary.csv", index=False)
    print(df_summary.to_string(index=False))
    plot_human_vs_mouse_consistency(
        df_summary, OUT_FIG / "Fig6D3_human_GBM_spagcn_consistency"
    )
    (OUT_STAT / "README.txt").write_text(
        "Human GBM Visium SpaGCN (k=12, alpha=1, beta=49, seed=100)\n"
        "Genes: SLC25A38, STAT6 (human uppercase).\n"
        "Context: official 10x public human brain Visium demos are tumor/pathology\n"
        "sections (glioblastoma), NOT healthy whole-brain coronal/sagittal atlases.\n"
        "Use as tumor-microenvironment spatial reference complementary to mouse brain\n"
        "atlas slices and TG single-cell/snRNA mainline.\n"
    )
    print("Done.")


if __name__ == "__main__":
    main()
