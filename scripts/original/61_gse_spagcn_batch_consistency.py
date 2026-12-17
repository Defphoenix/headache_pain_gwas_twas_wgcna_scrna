#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""
Batch SpaGCN (k=12, alpha=1.0, beta=49.0, seed=100) on two GSE brain sections
(GSE201610 Visium + GSE147747 Stereo-seq), cross-dataset consistency for
Slc25a38/Stat6, spatial comparison panel, and drug-prediction overview figure.
"""
from __future__ import annotations
import os

import json
import random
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
OUT_ROOT = ROOT / "figures/fig6_updated_candidates" / "stats_tables" / "gse_spagcn_batch"
OUT_FIG = ROOT / "figures/fig6_updated_candidates"
DRUG_DIR = ROOT / "data/08_results/26_drug_prediction"

N_CLUSTERS = 12
ALPHA_HISTO = 1.0
BETA_DIST = 49.0
P_PROP = 0.5
SEED = 100
CORE_GENES = ["Slc25a38", "Stat6"]
SMOOTH_RATIO = 1.15
SIMPLIFY_RATIO = 0.22
MIN_POLY_AREA_RATIO = 0.03
PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#8CD17D",
    "#2B6CB0", "#D53E4F",
]


def set_seed(seed: int = SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def set_pub_rc() -> None:
    plt.rcParams.update({
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 10,
        "axes.titlesize": 12,
        "legend.fontsize": 9,
        "legend.title_fontsize": 10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_visium_sample(sample_dir: Path):
    """Standard 10x Visium folder (filtered_feature_bc_matrix.h5 + spatial/)."""
    h5 = sample_dir / "filtered_feature_bc_matrix.h5"
    if not h5.exists():
        hits = list(sample_dir.glob("*filtered_feature_bc_matrix.h5"))
        if not hits:
            raise FileNotFoundError(h5)
        h5 = hits[0]
    spatial_dir = sample_dir / "spatial"
    adata = sc.read_10x_h5(str(h5))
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
    return adata, array_row, array_col, x_img, y_img, coords, img_rgb, spot_radius_px, nn_dist, "hexagon"


def load_gse147747_section(section_dir: Path, section_tag: str = "20A"):
    """Stereo-seq style section: expr tsv (spots×genes) + meta HE_X/Y + HE jpg."""
    expr_path = next(section_dir.glob(f"*expr*{section_tag}*.tsv"))
    meta_path = next(section_dir.glob(f"*meta*{section_tag}*.tsv"))
    he_path = next(section_dir.glob(f"*HE*{section_tag}*.jpg"))

    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    meta = pd.read_csv(meta_path, sep="\t", index_col=0)
    if "passed_QC" in meta.columns:
        meta = meta[meta["passed_QC"].astype(bool)]
    common = [i for i in expr.index if i in meta.index]
    expr = expr.loc[common]
    meta = meta.loc[common]

    adata = sc.AnnData(expr.values.astype(np.float32))
    adata.obs_names = pd.Index(common.astype(str) if hasattr(common, "astype") else [str(c) for c in common])
    adata.var_names = pd.Index(expr.columns.astype(str))
    adata.var_names_make_unique()

    x_img = meta["HE_X"].to_numpy(dtype=float)
    y_img = meta["HE_Y"].to_numpy(dtype=float)
    # pseudo array grid for refine (square neighborhood)
    array_row = pd.Series(y_img).rank(method="dense").astype(int).to_numpy()
    array_col = pd.Series(x_img).rank(method="dense").astype(int).to_numpy()

    img_bgr = cv2.imread(str(he_path))
    img_rgb = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2RGB) if img_bgr is not None else None
    coords = np.column_stack([x_img, y_img])
    nn_dist = float(np.median(cKDTree(coords).query(coords, k=2)[0][:, 1]))
    if "spot_radius" in meta.columns:
        spot_radius_px = float(np.median(meta["spot_radius"])) * 0.5
    else:
        spot_radius_px = nn_dist * 0.52
    return adata, array_row, array_col, x_img, y_img, coords, img_rgb, spot_radius_px, nn_dist, "square"


# ---------------------------------------------------------------------------
# SpaGCN core
# ---------------------------------------------------------------------------
def run_spagcn(adata, img_rgb, array_row, array_col, x_img, y_img, refine_shape: str):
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
        pred=y_pred, dis=adj_2d, shape=refine_shape,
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
    domains = list(adata_spg.obs["spagcn_domain"].cat.categories)
    present = [g for g in CORE_GENES if g in adata_spg.var_names]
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
    return pd.DataFrame(rows)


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
                "scores": row.get("scores", np.nan),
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
            Point(float(px), float(py)).buffer(spot_radius_px * 1.15, resolution=16)
            for px, py in pts
        ])
        closed = merged.buffer(smooth_dist, resolution=16).buffer(-smooth_dist, resolution=16)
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


def plot_domains(gdf, img_rgb, x_img, y_img, title, out_stem: Path):
    set_pub_rc()
    domains = sorted(gdf["domain_id"].tolist())
    colors = {int(d): PALETTE[i % len(PALETTE)] for i, d in enumerate(domains)}
    fig, ax = plt.subplots(figsize=(9.0, 7.4), dpi=300)
    if img_rgb is not None:
        h, w, _ = img_rgb.shape
        ax.imshow(img_rgb, origin="upper", alpha=0.55)
        px = max(35, int((x_img.max() - x_img.min()) * 0.06))
        py = max(35, int((y_img.max() - y_img.min()) * 0.06))
        ax.set_xlim(max(0, x_img.min() - px), min(w, x_img.max() + px))
        ax.set_ylim(min(h, y_img.max() + py), max(0, y_img.min() - py))
    else:
        ax.invert_yaxis()
    ax.scatter(x_img, y_img, s=5, color="#222222", alpha=0.18, edgecolors="none", zorder=2)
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
            ax.plot(ex, ey, color="#1F2937", linewidth=1.25, alpha=0.92, zorder=4)
        pt = max(polys, key=lambda p: p.area).representative_point()
        ax.text(pt.x, pt.y, str(did), fontsize=8.8, fontweight="bold",
                ha="center", va="center", zorder=5,
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white",
                          edgecolor="#333333", linewidth=0.5, alpha=0.82))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{title} — SpaGCN Domains (k={N_CLUSTERS})", fontweight="bold", pad=10)
    handles = [mpatches.Patch(facecolor=colors[int(d)], alpha=0.55,
                              edgecolor="#1F2937", label=f"Domain {d}") for d in domains]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
              frameon=False, title="Spatial Domain")
    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_stem.with_suffix(f".{ext}"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def plot_core_spatial(adata_spg, img_rgb, x_img, y_img, gdf, title, out_stem: Path):
    set_pub_rc()
    genes = [g for g in CORE_GENES if g in adata_spg.var_names]
    fig, axes = plt.subplots(1, len(genes), figsize=(6.2 * len(genes), 5.6), dpi=300)
    if len(genes) == 1:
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
        scp = ax.scatter(x_img, y_img, c=vals, cmap="magma", s=12, alpha=0.9, edgecolors="none")
        for _, row in gdf.iterrows():
            geom = row["geometry"]
            polys = [geom] if isinstance(geom, Polygon) else list(geom.geoms)
            for p in polys:
                if not p.is_empty:
                    ex, ey = p.exterior.xy
                    ax.plot(ex, ey, color="#FFFFFF", linewidth=0.7, alpha=0.7)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{title}\n{g} (log1p)", fontweight="bold")
        plt.colorbar(scp, ax=ax, fraction=0.04, pad=0.02)
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def summarize_one(df_stats: pd.DataFrame, sample_name: str) -> dict:
    present = [g for g in CORE_GENES if f"{g}_mean_log1p" in df_stats.columns]
    rho = pval = np.nan
    if len(present) >= 2:
        rho, pval = spearmanr(df_stats[f"{present[0]}_mean_log1p"], df_stats[f"{present[1]}_mean_log1p"])
    slc_top = df_stats.sort_values("Slc25a38_enrich", ascending=False).head(3)
    st6_top = df_stats.sort_values("Stat6_enrich", ascending=False).head(3)
    overlap = set(slc_top["domain"].astype(int)) & set(st6_top["domain"].astype(int))
    return {
        "dataset": sample_name,
        "n_spots": int(df_stats["n_spots"].sum()),
        "n_domains": int(df_stats.shape[0]),
        "spearman_rho": round(float(rho), 3) if np.isfinite(rho) else np.nan,
        "spearman_p": round(float(pval), 4) if np.isfinite(pval) else np.nan,
        "Slc25a38_enrich_range": f"{df_stats['Slc25a38_enrich'].min():.2f}-{df_stats['Slc25a38_enrich'].max():.2f}x",
        "Stat6_enrich_range": f"{df_stats['Stat6_enrich'].min():.2f}-{df_stats['Stat6_enrich'].max():.2f}x",
        "Slc25a38_top3": "; ".join(
            f"D{int(r.domain)}({r.Slc25a38_enrich:.2f}x,{r.Slc25a38_pct_expr:.1f}%)"
            for _, r in slc_top.iterrows()
        ),
        "Stat6_top3": "; ".join(
            f"D{int(r.domain)}({r.Stat6_enrich:.2f}x,{r.Stat6_pct_expr:.1f}%)"
            for _, r in st6_top.iterrows()
        ),
        "top3_overlap_domains": str(sorted(overlap)) if overlap else "None",
        "pattern": "low-background / mild preference + spatially offset"
        if (np.isfinite(rho) and rho < 0.3 and df_stats["Slc25a38_enrich"].max() < 2.0)
        else "check",
    }


def run_one(sample_name: str, loader_fn, *loader_args):
    set_seed(SEED)
    out_dir = OUT_ROOT / sample_name
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"==== {sample_name}")
    adata, array_row, array_col, x_img, y_img, coords, img_rgb, spot_r, nn_dist, refine_shape = \
        loader_fn(*loader_args)
    print(f"  spots={adata.n_obs} genes={adata.n_vars} refine={refine_shape}")

    adata_spg, domains = run_spagcn(
        adata, img_rgb, array_row, array_col, x_img, y_img, refine_shape
    )
    print(f"  domains={len(domains)}")

    df_stats = core_stats(adata_spg, sample_name)
    df_stats.to_csv(out_dir / f"core_gene_stats_{sample_name}.csv", index=False)
    df_markers = domain_markers(adata_spg, sample_name)
    df_markers.to_csv(out_dir / f"domain_markers_{sample_name}.csv", index=False)

    labels = adata_spg.obs["spagcn_domain"].astype(str).to_numpy()
    gdf = build_smoothed_gdf(domains, coords, labels, spot_r, nn_dist)
    try:
        gdf.to_file(out_dir / f"smoothed_domains_{sample_name}.geojson", driver="GeoJSON")
    except Exception as e:
        print("  geojson warn:", e)

    plot_domains(
        gdf, img_rgb, x_img, y_img, sample_name,
        OUT_FIG / f"Fig6D3_{sample_name}_spagcn_domains_smooth",
    )
    plot_core_spatial(
        adata_spg, img_rgb, x_img, y_img, gdf, sample_name,
        OUT_FIG / f"Fig6D3_{sample_name}_core_on_spagcn_smooth",
    )
    adata_spg.write_h5ad(out_dir / f"{sample_name}_spagcn.h5ad")
    return summarize_one(df_stats, sample_name), df_stats


def plot_consistency_panel(df_summary: pd.DataFrame, stats_by_ds: dict[str, pd.DataFrame], out_stem: Path):
    set_pub_rc()
    fig = plt.figure(figsize=(11.5, 8.2), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.35, wspace=0.3)

    # A: enrich ranges as grouped bars (max enrich)
    ax0 = fig.add_subplot(gs[0, 0])
    ds_names = list(stats_by_ds.keys())
    x = np.arange(len(ds_names))
    w = 0.35
    slc_max = [stats_by_ds[d]["Slc25a38_enrich"].max() for d in ds_names]
    st6_max = [stats_by_ds[d]["Stat6_enrich"].max() for d in ds_names]
    ax0.bar(x - w / 2, slc_max, w, label="Slc25a38 max enrich", color="#4E79A7")
    ax0.bar(x + w / 2, st6_max, w, label="Stat6 max enrich", color="#E15759")
    ax0.axhline(1.0, color="#666666", ls="--", lw=0.8)
    ax0.set_xticks(x)
    ax0.set_xticklabels([d.replace("_", "\n") for d in ds_names], fontsize=8)
    ax0.set_ylabel("Max domain enrich (× global)")
    ax0.set_title("A. Mild enrichment across datasets", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8)
    ax0.set_ylim(0, max(max(slc_max), max(st6_max)) * 1.25)

    # B: Spearman rho
    ax1 = fig.add_subplot(gs[0, 1])
    rhos = [float(df_summary.loc[df_summary.dataset == d, "spearman_rho"].iloc[0]) for d in ds_names]
    cols = ["#59A14F" if r < 0.3 else "#F28E2B" for r in rhos]
    ax1.barh(ds_names, rhos, color=cols)
    ax1.axvline(0, color="#333333", lw=0.8)
    ax1.set_xlabel("Domain-mean Spearman (Slc25a38 vs Stat6)")
    ax1.set_title("B. Spatial preference offset", fontweight="bold")
    for i, r in enumerate(rhos):
        ax1.text(r + 0.02 * np.sign(r + 1e-9), i, f"{r:.2f}", va="center", fontsize=9)

    # C/D: per-dataset enrich profiles
    for j, d in enumerate(ds_names[:2]):
        ax = fig.add_subplot(gs[1, j])
        df = stats_by_ds[d].sort_values("domain")
        ax.plot(df["domain"], df["Slc25a38_enrich"], "-o", color="#4E79A7", ms=4, label="Slc25a38")
        ax.plot(df["domain"], df["Stat6_enrich"], "-o", color="#E15759", ms=4, label="Stat6")
        ax.axhline(1.0, color="#999999", ls="--", lw=0.7)
        ax.set_xlabel("SpaGCN Domain")
        ax.set_ylabel("Enrich vs global mean")
        ax.set_title(f"{'C' if j == 0 else 'D'}. {d}", fontweight="bold", fontsize=10)
        ax.legend(frameon=False, fontsize=8)

    fig.suptitle(
        "Cross-GSE SpaGCN consistency (k=12, α=1, β=49, seed=100)\n"
        "Pattern: low background / mild preference + spatially offset core genes",
        fontsize=12, fontweight="bold", y=0.98,
    )
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def plot_drug_prediction(out_stem: Path):
    set_pub_rc()
    ranked = pd.read_csv(DRUG_DIR / "04_ranked_candidates.tsv", sep="\t")
    # focus tracks
    tracks = {
        "STAT6_pathway_target": "STAT6 / JAK pathway",
        "SLC_mito_signature_reverse": "SLC–mito signature reverse",
        "migraine_ref_target": "Migraine reference targets",
    }
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.8), dpi=300, sharey=False)
    for ax, (track, title) in zip(axes, tracks.items()):
        sub = ranked[ranked["track"] == track].copy()
        sub = sub.sort_values("score", ascending=False).head(12)
        sub = sub.iloc[::-1]
        # shorten names
        names = sub["drug"].astype(str).str.slice(0, 28)
        scores = sub["score"].astype(float)
        colors = {
            "STAT6_pathway_target": "#E15759",
            "SLC_mito_signature_reverse": "#4E79A7",
            "migraine_ref_target": "#59A14F",
        }[track]
        ax.barh(names, scores, color=colors, alpha=0.85)
        ax.set_xlabel("Score")
        ax.set_title(title, fontweight="bold", fontsize=10)
        ax.set_xlim(0, max(1.05, scores.max() * 1.1))
        # annotate migraine class if present
        if "migraine_class" in sub.columns:
            for y_i, (_, r) in enumerate(sub.iterrows()):
                mc = r.get("migraine_class")
                if isinstance(mc, str) and mc.strip():
                    ax.text(float(r["score"]) + 0.02, y_i, mc, va="center", fontsize=7, color="#444444")
    fig.suptitle(
        "Drug prediction dual-track (ch26)\n"
        "STAT6→JAK pathway pharmacology  |  SLC25A38→mito/heme signature reverse  |  migraine refs",
        fontsize=12, fontweight="bold",
    )
    plt.tight_layout()
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    # also copy overview if exists
    src = DRUG_DIR / "figures" / "Fig_ch26_drug_prediction_overview.png"
    if src.exists():
        import shutil
        shutil.copy2(src, OUT_FIG / "Fig6E_drug_prediction_overview_ch26.png")
        pdf = src.with_suffix(".pdf")
        if pdf.exists():
            shutil.copy2(pdf, OUT_FIG / "Fig6E_drug_prediction_overview_ch26.pdf")
    print("wrote", out_stem.with_suffix(".png"))


def main():
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)

    samples = [
        ("GSE201610_HC1", load_visium_sample, (WORK / "GSE_batch" / "HC1",)),
        ("GSE147747_20A", load_gse147747_section, (WORK / "GSE147747_sections", "20A")),
    ]

    summary_rows = []
    stats_by_ds = {}
    for name, loader, args in samples:
        summary, df_stats = run_one(name, loader, *args)
        summary_rows.append(summary)
        stats_by_ds[name] = df_stats

    df_summary = pd.DataFrame(summary_rows)
    df_summary.to_csv(OUT_ROOT / "cross_gse_consistency_summary.csv", index=False)
    print(df_summary.to_string(index=False))

    plot_consistency_panel(
        df_summary, stats_by_ds,
        OUT_FIG / "Fig6D3_cross_GSE_spagcn_consistency",
    )
    plot_drug_prediction(OUT_FIG / "Fig6E_drug_prediction_tracks")

    # short text wrap-up
    lines = [
        "Cross-GSE SpaGCN consistency wrap-up",
        f"params: k={N_CLUSTERS}, alpha={ALPHA_HISTO}, beta={BETA_DIST}, seed={SEED}",
        "",
        df_summary.to_string(index=False),
        "",
        "Interpretation: both GSE sections show mild domain enrichment (<~2x) for",
        "Slc25a38/Stat6 and low/negative domain-mean Spearman → spatially offset,",
        "low-background preferences rather than domain-defining markers.",
        "Drug panel: STAT6→JAK inhibitors; SLC→mito signature reverse (hypothesis only);",
        "migraine reference targets as positive controls.",
    ]
    (OUT_ROOT / "WRAPUP.txt").write_text("\n".join(lines) + "\n")
    print("Done. Outputs in", OUT_ROOT, "and", OUT_FIG)


if __name__ == "__main__":
    main()
