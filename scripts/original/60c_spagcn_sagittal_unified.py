#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""
Unified SpaGCN (k=12) + core-gene stats + domain markers + smoothed vector contours
for 10x Visium Mouse Brain Sagittal Anterior / Posterior.

Default: reuse cached *_spagcn.h5ad (same k/alpha/beta/seed as prior run).
Use --rerun-spagcn to recompute domains from Visium.
"""
from __future__ import annotations
import os

import argparse
import json
import random
import sys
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
WORK = ROOT / "data/09_spatial/_work_visium_core"
OUT_BASE = ROOT / "figures/fig6_updated_candidates"
STAT_BASE = OUT_BASE / "stats_tables" / "spagcn_domains"

SLICES = {
    "anterior": {
        "key": "sagittal_anterior",
        "label": "Sagittal_Anterior",
        "dir": WORK / "10x_sagittal" / "V1_Mouse_Brain_Sagittal_Anterior",
        "title": "10x Mouse Brain Sagittal (Anterior) — SpaGCN Domains",
        "fig_stem": "Fig6D3_10x_sagittal_anterior",
    },
    "posterior": {
        "key": "sagittal_posterior",
        "label": "Sagittal_Posterior",
        "dir": WORK / "10x_sagittal" / "V1_Mouse_Brain_Sagittal_Posterior",
        "title": "10x Mouse Brain Sagittal (Posterior) — SpaGCN Domains",
        "fig_stem": "Fig6D3_10x_sagittal_posterior",
    },
}

N_CLUSTERS = 12
ALPHA_HISTO = 1.0
BETA_DIST = 49.0
P_PROP = 0.5
SEED = 100
SMOOTH_RATIO = 1.15
SIMPLIFY_RATIO = 0.22
MIN_POLY_AREA_RATIO = 0.03
CORE_GENES = ["Slc25a38", "Stat6"]
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#8CD17D",
    "#2B6CB0", "#D53E4F",
]

# Heuristic marker → anatomy hints for annotation notes
MARKER_HINTS = {
    "olfactory": {"Omp", "Cnga2", "Gng13", "S100a5", "Pcp4l1", "Nqo1", "Doc2g"},
    "cortex_L2/3": {"Cux2", "Lamp5", "Satb2", "Mef2c", "Pou3f2"},
    "cortex_L4/5": {"Rorb", "Rspo1", "Scnn1a"},
    "cortex_L5/6": {"Fezf2", "Bcl11b", "Foxp2", "Tle4", "Nxph4", "Syt6"},
    "excitatory": {"Slc17a7", "Neurod6", "Snap25", "Camk2a"},
    "inhibitory": {"Gad1", "Gad2", "Pvalb", "Sst", "Vip", "Npy"},
    "striatum": {"Ppp1r1b", "Drd1", "Drd2", "Penk", "Adora2a", "Rgs9", "Gpr88"},
    "hippocampus": {"Prox1", "Fibcd1", "Wfs1", "Dsp", "Neurod6", "Book", "Spink8", "Iapp"},
    "dentate": {"Prox1", "C1ql2", "Dock10"},
    "thalamus": {"Rora", "Synpo2", "Tnnt1", "Ptpn3"},
    "hypothalamus": {"Agrp", "Pomc", "Hcrt", "Oxt", "Avp"},
    "cerebellum": {"Pcp2", "Pcp4", "Car8", "Calb1", "Gabra6", "Grid2", "Aldoc", "Neurod1"},
    "granule_cb": {"Gabra6", "Cbln3", "Rgs8", "Neurod1"},
    "purkinje": {"Pcp2", "Pcp4", "Car8", "Calb1", "Itpr1"},
    "brainstem": {"Slc6a5", "Chat", "Tph2", "Dbh", "En1"},
    "fiber_tract": {"Plp1", "Mbp", "Mobp", "Mag", "Mog", "Olig1", "Olig2"},
    "choroid": {"Ttr", "Folr1", "Kl", "Enpp2"},
    "vascular": {"Cldn5", "Flt1", "Pecam1", "Igfbp7"},
}


def set_seed(seed: int = SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def set_pub_rc() -> None:
    plt.rcParams.update({
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 10,
        "axes.titlesize": 12,
        "legend.fontsize": 9.5,
        "legend.title_fontsize": 10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def load_visium(visium_dir: Path):
    h5_path = visium_dir / "filtered_feature_bc_matrix.h5"
    if not h5_path.exists():
        hits = list(visium_dir.glob("*filtered_feature_bc_matrix.h5"))
        if not hits:
            raise FileNotFoundError(h5_path)
        h5_path = hits[0]
    spatial_dir = visium_dir / "spatial"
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
        pxl_x = pos_df["pxl_col_in_fullres"].to_numpy(dtype=float)
        pxl_y = pos_df["pxl_row_in_fullres"].to_numpy(dtype=float)
    elif pos_csv.exists():
        pos_df = pd.read_csv(pos_csv, header=None, index_col=0)
        pos_df.columns = ["in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
        pos_df = pos_df[pos_df["in_tissue"] == 1]
        common = [b for b in adata.obs_names if b in pos_df.index]
        adata = adata[common, :].copy()
        pos_df = pos_df.loc[common]
        array_row = pos_df["array_row"].to_numpy()
        array_col = pos_df["array_col"].to_numpy()
        pxl_x = pos_df["pxl_col"].to_numpy(dtype=float)
        pxl_y = pos_df["pxl_row"].to_numpy(dtype=float)
    else:
        raise FileNotFoundError(spatial_dir)

    img_hires = spatial_dir / "tissue_hires_image.png"
    img_lowres = spatial_dir / "tissue_lowres_image.png"
    sf_path = spatial_dir / "scalefactors_json.json"
    scale_factor = 1.0
    spot_diameter_fullres = None
    if sf_path.exists():
        sf = json.loads(sf_path.read_text())
        if img_hires.exists():
            scale_factor = float(sf.get("tissue_hires_scalef", 1.0))
        elif img_lowres.exists():
            scale_factor = float(sf.get("tissue_lowres_scalef", 1.0))
        spot_diameter_fullres = sf.get("spot_diameter_fullres")

    img_path = img_hires if img_hires.exists() else (img_lowres if img_lowres.exists() else None)
    img_rgb = None
    if img_path is not None:
        img_rgb = cv2.cvtColor(cv2.imread(str(img_path)), cv2.COLOR_BGR2RGB)

    x_img = pxl_x * scale_factor
    y_img = pxl_y * scale_factor
    spot_radius_px = None
    if spot_diameter_fullres is not None:
        spot_radius_px = 0.5 * float(spot_diameter_fullres) * scale_factor

    adata.obs["array_row"] = array_row
    adata.obs["array_col"] = array_col
    adata.obs["x_img"] = x_img
    adata.obs["y_img"] = y_img
    adata.obsm["spatial"] = np.column_stack([x_img, y_img])
    return adata, img_rgb, array_row, array_col, x_img, y_img, spot_radius_px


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

    x_pixel = np.asarray(np.rint(x_img), dtype=int).tolist()
    y_pixel = np.asarray(np.rint(y_img), dtype=int).tolist()
    adj = spg.calculate_adj_matrix(
        x=x_img.tolist(), y=y_img.tolist(),
        x_pixel=x_pixel, y_pixel=y_pixel,
        image=img_rgb, beta=BETA_DIST, alpha=ALPHA_HISTO,
        histology=(img_rgb is not None),
    )
    l_val = spg.search_l(P_PROP, adj, start=0.01, end=1000, tol=0.01, max_run=100)
    print(f"  l={l_val:.4f}")
    res_val = spg.search_res(
        adata_spg, adj, l_val, N_CLUSTERS,
        start=0.4, step=0.1, tol=5e-3, lr=0.05, max_epochs=20,
        r_seed=SEED, t_seed=SEED, n_seed=SEED,
    )
    print(f"  res={res_val}")
    set_seed(SEED)
    clf = spg.SpaGCN()
    clf.set_l(l_val)
    # SpaGCN 1.2.7 train() has no seed kwargs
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
    adata.obs["spagcn_raw"] = pd.Categorical([str(x) for x in y_pred])
    adata.obs["spagcn_domain"] = pd.Categorical(
        [str(x) for x in refined], categories=domains, ordered=True
    )
    # keep log1p matrix for downstream on filtered genes
    adata_spg.obs["spagcn_domain"] = adata.obs["spagcn_domain"].values
    return adata, adata_spg


def prepare_from_cache(h5ad_path: Path, visium_dir: Path):
    adata = sc.read_h5ad(h5ad_path)
    _, img_rgb, array_row, array_col, x_img, y_img, spot_radius_px = load_visium(visium_dir)
    # align coordinates from cached obs (already present)
    x_img = adata.obs["x_img"].to_numpy(dtype=float)
    y_img = adata.obs["y_img"].to_numpy(dtype=float)
    array_row = adata.obs["array_row"].to_numpy()
    array_col = adata.obs["array_col"].to_numpy()
    adata_spg = adata.copy()
    sc.pp.normalize_total(adata_spg, target_sum=1e4)
    sc.pp.log1p(adata_spg)
    domains = sorted(adata.obs["spagcn_domain"].astype(str).unique(), key=lambda z: int(z))
    adata_spg.obs["spagcn_domain"] = pd.Categorical(
        adata.obs["spagcn_domain"].astype(str), categories=domains, ordered=True
    )
    return adata, adata_spg, img_rgb, array_row, array_col, x_img, y_img, spot_radius_px


def _vals(adata, gene: str) -> np.ndarray:
    x = adata[:, gene].X
    return x.toarray().ravel().astype(float) if hasattr(x, "toarray") else np.asarray(x).ravel().astype(float)


def core_gene_stats(adata_spg, out_dir: Path, slice_name: str) -> tuple[pd.DataFrame, float | None, float | None]:
    domains = list(adata_spg.obs["spagcn_domain"].cat.categories)
    genes = [g for g in CORE_GENES if g in adata_spg.var_names]
    arrays = {g: _vals(adata_spg, g) for g in genes}
    gmeans = {g: float(v.mean()) for g, v in arrays.items()}

    rows = []
    for d in domains:
        mask = (adata_spg.obs["spagcn_domain"].astype(str) == str(d)).to_numpy()
        rec = {"slice": slice_name, "domain": int(d), "n_spots": int(mask.sum())}
        for g in genes:
            sub = arrays[g][mask]
            mean_v = float(sub.mean())
            pct_v = float((sub > 0).mean() * 100.0)
            enrich = mean_v / gmeans[g] if gmeans[g] > 0 else np.nan
            rec[f"{g}_mean_log1p"] = mean_v
            rec[f"{g}_pct_expr"] = pct_v
            rec[f"{g}_enrich_vs_global"] = enrich
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / f"core_gene_domain_stats_{slice_name}.csv", index=False)

    rho = pval = None
    if len(genes) >= 2:
        rho, pval = spearmanr(df[f"{genes[0]}_mean_log1p"], df[f"{genes[1]}_mean_log1p"])
        txt = (
            f"Slice: {slice_name}\n"
            f"Domain-level Spearman ({genes[0]} vs {genes[1]}): "
            f"rho={rho:.4f}, p={pval:.4e}\n"
        )
        (out_dir / f"core_gene_spearman_{slice_name}.txt").write_text(txt)
        print(f"[{slice_name}] Domain mean Spearman ({genes[0]} vs {genes[1]}): "
              f"rho={rho:.4f}, p={pval:.4e}")

    for g in genes:
        top = df.sort_values(f"{g}_enrich_vs_global", ascending=False).head(3)
        top_str = ", ".join(
            f"D{int(r.domain)}({r[f'{g}_enrich_vs_global']:.2f}x, {r[f'{g}_pct_expr']:.1f}%)"
            for _, r in top.iterrows()
        )
        print(f"[{slice_name}] {g} top3 domains: {top_str}")
    return df, rho, pval


def domain_markers(adata_spg, out_dir: Path, slice_name: str) -> pd.DataFrame:
    sc.tl.rank_genes_groups(
        adata_spg, groupby="spagcn_domain", method="wilcoxon", use_raw=False
    )
    domains = list(adata_spg.obs["spagcn_domain"].cat.categories)
    rows = []
    for d in domains:
        mdf = sc.get.rank_genes_groups_df(adata_spg, group=d).head(15)
        for rank_idx, (_, r) in enumerate(mdf.iterrows(), start=1):
            rows.append({
                "slice": slice_name,
                "domain": int(d),
                "rank": rank_idx,
                "gene": r["names"],
                "logfoldchanges": r.get("logfoldchanges", np.nan),
                "pvals_adj": r.get("pvals_adj", np.nan),
                "scores": r.get("scores", np.nan),
            })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / f"domain_top15_markers_{slice_name}.csv", index=False)
    print("wrote", out_dir / f"domain_top15_markers_{slice_name}.csv")
    return df


def hint_anatomy(top_genes: list[str]) -> str:
    hits = []
    topset = set(top_genes)
    for name, genes in MARKER_HINTS.items():
        n = len(topset & genes)
        if n:
            hits.append((n, name, sorted(topset & genes)))
    hits.sort(reverse=True)
    if not hits:
        return "unassigned (no strong canonical markers in top15)"
    parts = [f"{name} [{', '.join(gs[:4])}]" for _, name, gs in hits[:3]]
    return "; ".join(parts)


def build_annotations(df_markers: pd.DataFrame, df_stats: pd.DataFrame,
                      slice_name: str, focus_domains: list[int] | None,
                      out_path: Path) -> pd.DataFrame:
    rows = []
    domains = sorted(df_markers["domain"].unique())
    for d in domains:
        top = df_markers[df_markers["domain"] == d].sort_values("rank").head(10)
        genes = top["gene"].tolist()
        anatomy = hint_anatomy(genes)
        srow = df_stats[df_stats["domain"] == d].iloc[0]
        focus = (focus_domains is None) or (int(d) in focus_domains)
        rows.append({
            "slice": slice_name,
            "domain": int(d),
            "focus": bool(focus),
            "n_spots": int(srow["n_spots"]),
            "top_markers": ", ".join(genes[:8]),
            "anatomy_hint": anatomy,
            "Slc25a38_enrich": float(srow.get("Slc25a38_enrich_vs_global", np.nan)),
            "Stat6_enrich": float(srow.get("Stat6_enrich_vs_global", np.nan)),
            "note": "",
        })
    ann = pd.DataFrame(rows)
    # free-text notes for known focus sets (refined after run by reading markers)
    ann.to_csv(out_path, index=False)
    return ann


def build_smoothed_gdf(domains, coords, labels, spot_radius_px, nn_dist) -> gpd.GeoDataFrame:
    smooth_dist = nn_dist * SMOOTH_RATIO
    simplify_tol = nn_dist * SIMPLIFY_RATIO
    records = []
    for d in domains:
        mask = labels == str(d)
        pts = coords[mask]
        if len(pts) == 0:
            continue
        spot_polys = [
            Point(float(px), float(py)).buffer(spot_radius_px * 1.15, resolution=20)
            for px, py in pts
        ]
        merged = unary_union(spot_polys)
        closed = merged.buffer(smooth_dist, resolution=20).buffer(-smooth_dist, resolution=20)
        simplified = closed.simplify(tolerance=simplify_tol, preserve_topology=True)
        polys = []
        if isinstance(simplified, Polygon) and not simplified.is_empty:
            polys.append(simplified)
        elif isinstance(simplified, MultiPolygon):
            polys.extend([g for g in simplified.geoms if not g.is_empty])
        if not polys:
            continue
        max_a = max(p.area for p in polys)
        kept = [p for p in polys if p.area >= max_a * MIN_POLY_AREA_RATIO]
        final_geom = unary_union(kept) if kept else unary_union(polys)
        records.append({
            "domain_id": int(d),
            "domain_label": f"Domain {d}",
            "geometry": final_geom,
        })
    return gpd.GeoDataFrame(records, geometry="geometry")


def plot_smooth_domains(gdf, img_rgb, x_img, y_img, title, out_stem: Path):
    set_pub_rc()
    domains = sorted(gdf["domain_id"].tolist())
    dom_colors = {int(d): PALETTE[i % len(PALETTE)] for i, d in enumerate(domains)}

    fig, ax = plt.subplots(figsize=(9.2, 7.6), dpi=300)
    if img_rgb is not None:
        h, w, _ = img_rgb.shape
        ax.imshow(img_rgb, origin="upper", alpha=0.55)
        pad_x = max(35, int((x_img.max() - x_img.min()) * 0.06))
        pad_y = max(35, int((y_img.max() - y_img.min()) * 0.06))
        ax.set_xlim(max(0, x_img.min() - pad_x), min(w, x_img.max() + pad_x))
        ax.set_ylim(min(h, y_img.max() + pad_y), max(0, y_img.min() - pad_y))
    else:
        ax.invert_yaxis()

    ax.scatter(x_img, y_img, s=6, color="#222222", alpha=0.22, edgecolors="none", zorder=2)

    for _, row in gdf.iterrows():
        did = int(row["domain_id"])
        col = dom_colors[did]
        geom = row["geometry"]
        polys = [geom] if isinstance(geom, Polygon) else list(geom.geoms)
        for poly in polys:
            if poly.is_empty:
                continue
            ex, ey = poly.exterior.xy
            ax.fill(ex, ey, facecolor=col, alpha=0.36, edgecolor="none", zorder=3)
            ax.plot(ex, ey, color="#1F2937", linewidth=1.3, alpha=0.92, zorder=4)
        main_p = max(polys, key=lambda p: p.area)
        pt = main_p.representative_point()
        ax.text(
            pt.x, pt.y, str(did),
            fontsize=9, fontweight="bold", color="#111111",
            ha="center", va="center", zorder=5,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                      edgecolor="#333333", linewidth=0.5, alpha=0.82),
        )

    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{title} (k={N_CLUSTERS})", fontweight="bold", pad=12, color="#111111")
    handles = [
        mpatches.Patch(
            facecolor=dom_colors[int(d)], alpha=0.55,
            edgecolor="#1F2937", linewidth=1.0, label=f"Domain {d}",
        )
        for d in domains
    ]
    ax.legend(
        handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
        frameon=False, title="Spatial Domain",
    )
    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_stem.with_suffix(f".{ext}"), dpi=300, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def plot_core_spatial(adata_spg, img_rgb, x_img, y_img, gdf, out_stem: Path, slice_name: str):
    set_pub_rc()
    genes = [g for g in CORE_GENES if g in adata_spg.var_names]
    n = len(genes)
    fig, axes = plt.subplots(1, n, figsize=(6.4 * n, 5.8), dpi=300)
    if n == 1:
        axes = [axes]
    for ax, g in zip(axes, genes):
        vals = _vals(adata_spg, g)
        if img_rgb is not None:
            h, w, _ = img_rgb.shape
            ax.imshow(img_rgb, origin="upper", alpha=0.45)
            pad_x = max(35, int((x_img.max() - x_img.min()) * 0.06))
            pad_y = max(35, int((y_img.max() - y_img.min()) * 0.06))
            ax.set_xlim(max(0, x_img.min() - pad_x), min(w, x_img.max() + pad_x))
            ax.set_ylim(min(h, y_img.max() + pad_y), max(0, y_img.min() - pad_y))
        sc_plot = ax.scatter(x_img, y_img, c=vals, cmap="magma", s=14,
                             alpha=0.9, edgecolors="none", zorder=2)
        for _, row in gdf.iterrows():
            geom = row["geometry"]
            polys = [geom] if isinstance(geom, Polygon) else list(geom.geoms)
            for poly in polys:
                if poly.is_empty:
                    continue
                ex, ey = poly.exterior.xy
                ax.plot(ex, ey, color="#FFFFFF", linewidth=0.8, alpha=0.7, zorder=3)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Sagittal {slice_name.capitalize()}\n{g} (log1p)",
                     fontweight="bold")
        plt.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def process_slice(slice_name: str, rerun_spagcn: bool = False):
    cfg = SLICES[slice_name]
    out_dir = STAT_BASE / cfg["key"] / "unified"
    out_dir.mkdir(parents=True, exist_ok=True)
    OUT_BASE.mkdir(parents=True, exist_ok=True)
    cache_h5ad = STAT_BASE / cfg["key"] / f"{cfg['label']}_spagcn.h5ad"

    print(f"==== {slice_name} (k={N_CLUSTERS}, seed={SEED})")
    if rerun_spagcn or not cache_h5ad.exists():
        adata0, img_rgb, array_row, array_col, x_img, y_img, spot_radius_px = load_visium(cfg["dir"])
        adata, adata_spg = run_spagcn(adata0, img_rgb, array_row, array_col, x_img, y_img)
        adata.write_h5ad(cache_h5ad)
        x_img = adata.obs["x_img"].to_numpy(dtype=float)
        y_img = adata.obs["y_img"].to_numpy(dtype=float)
    else:
        print(f"  reuse cache {cache_h5ad.name}")
        adata, adata_spg, img_rgb, array_row, array_col, x_img, y_img, spot_radius_px = \
            prepare_from_cache(cache_h5ad, cfg["dir"])

    coords = np.column_stack([x_img, y_img])
    dists, _ = cKDTree(coords).query(coords, k=2)
    nn_dist = float(np.median(dists[:, 1]))
    if spot_radius_px is None or spot_radius_px <= 0:
        spot_radius_px = nn_dist * 0.52

    domains = list(adata_spg.obs["spagcn_domain"].cat.categories)
    labels = adata_spg.obs["spagcn_domain"].astype(str).to_numpy()

    df_stats, rho, pval = core_gene_stats(adata_spg, out_dir, slice_name)
    df_markers = domain_markers(adata_spg, out_dir, slice_name)

    focus = [11, 3, 8, 5, 6, 10] if slice_name == "anterior" else None
    # for posterior: focus = top enrich domains for either gene
    if slice_name == "posterior":
        focus = sorted(set(
            df_stats.sort_values("Slc25a38_enrich_vs_global", ascending=False).head(3)["domain"].astype(int).tolist()
            + df_stats.sort_values("Stat6_enrich_vs_global", ascending=False).head(3)["domain"].astype(int).tolist()
        ))

    ann = build_annotations(
        df_markers, df_stats, slice_name, focus,
        out_dir / f"domain_annotations_{slice_name}.csv",
    )

    gdf = build_smoothed_gdf(domains, coords, labels, spot_radius_px, nn_dist)
    gdf.to_file(out_dir / f"smoothed_domains_{slice_name}.geojson", driver="GeoJSON")

    plot_smooth_domains(
        gdf, img_rgb, x_img, y_img, cfg["title"],
        OUT_BASE / f"{cfg['fig_stem']}_spagcn_domains_smooth",
    )
    plot_core_spatial(
        adata_spg, img_rgb, x_img, y_img, gdf,
        OUT_BASE / f"{cfg['fig_stem']}_core_on_spagcn_smooth",
        slice_name,
    )

    # also write a concise summary txt
    lines = [
        f"Slice: sagittal {slice_name}",
        f"n_spots={adata_spg.n_obs}, n_domains={len(domains)}, k={N_CLUSTERS}",
        f"SpaGCN params: alpha={ALPHA_HISTO}, beta={BETA_DIST}, seed={SEED}",
    ]
    if rho is not None:
        lines.append(f"Domain-mean Spearman(Slc25a38, Stat6)={rho:.4f} (p={pval:.4e})")
    lines.append("Focus domain anatomy hints:")
    for _, r in ann[ann["focus"]].iterrows():
        lines.append(
            f"  D{int(r.domain)}: {r.anatomy_hint} | markers: {r.top_markers}"
        )
    summary = "\n".join(lines) + "\n"
    (out_dir / f"summary_{slice_name}.txt").write_text(summary)
    print(summary)
    return df_stats, df_markers, ann, rho


def refine_notes(ann_path: Path, slice_name: str, notes: dict[int, str]):
    ann = pd.read_csv(ann_path)
    for d, note in notes.items():
        ann.loc[ann["domain"] == d, "note"] = note
    ann.to_csv(ann_path, index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "slices", nargs="*", default=["posterior", "anterior"],
        help="posterior / anterior / both (default: posterior then anterior)",
    )
    ap.add_argument("--rerun-spagcn", action="store_true",
                    help="recompute SpaGCN instead of using cached h5ad")
    args = ap.parse_args()
    names = args.slices
    if "both" in names or "all" in names:
        names = ["posterior", "anterior"]
    results = {}
    for name in names:
        if name not in SLICES:
            raise SystemExit(f"unknown slice {name}; choose from {list(SLICES)}")
        results[name] = process_slice(name, rerun_spagcn=args.rerun_spagcn)

    # After markers known, write curated notes (anatomy + core-gene role)
    # Notes filled in a second pass in __main__ caller / post-hook below
    return results


if __name__ == "__main__":
    main()
