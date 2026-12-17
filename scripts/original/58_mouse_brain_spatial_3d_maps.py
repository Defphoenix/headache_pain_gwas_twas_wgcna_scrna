#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Mouse brain spatial distribution maps (2D projections + 3D) for key genes.

Uses Allen stereo coords (ML, DV, AP) from GSE147747 meta.
Outputs under mouse_brain_spatial_Slc25a38/figures/
"""
from __future__ import annotations
import os

import io
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cm
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DATA = ROOT / "data/09_spatial/mouse_brain_visium"
OUT = ROOT / "data/08_results/25_keygene_mechanism/03_independent/mouse_brain_spatial_Slc25a38"
FIG = OUT / "figures"
TAB = OUT / "tables"
FIG.mkdir(parents=True, exist_ok=True)

EXPR = DATA / "GSE147747_expr_raw_counts_table.tsv.gz"
META = DATA / "GSE147747_meta_table.tsv.gz"

# genes to map in space (focus set for readable figures)
MAP_GENES = ["Slc25a38", "Stat6", "Bcar1", "Hmox2", "Vdac1", "Phactr1"]


def save_fig(fig, out_png: Path, dpi: int = 180, **kwargs) -> None:
    """Write PNG + PDF + SVG beside each other."""
    fig.savefig(out_png, dpi=dpi, **kwargs)
    fig.savefig(out_png.with_suffix(".pdf"), **kwargs)
    fig.savefig(out_png.with_suffix(".svg"), **kwargs)


def read_tsv_gz_lenient(path: Path, **kwargs) -> pd.DataFrame:
    proc = subprocess.run(["gzip", "-dc", str(path)], capture_output=True)
    return pd.read_csv(io.BytesIO(proc.stdout), sep="\t", **kwargs)


def load():
    header = pd.read_csv(EXPR, sep="\t", nrows=0)
    spot_col = header.columns[0]
    use = [spot_col] + [g for g in MAP_GENES if g in header.columns]
    expr = pd.read_csv(EXPR, sep="\t", usecols=use).rename(columns={spot_col: "spot_id"})
    meta = read_tsv_gz_lenient(META, index_col=0).reset_index()
    meta = meta.rename(columns={meta.columns[0]: "spot_id"})
    df = expr.merge(meta, on="spot_id", how="inner")
    if "passed_QC" in df.columns:
        df = df[df.passed_QC.astype(str).str.upper().isin(["TRUE", "1", "T"])].copy()
    for g in MAP_GENES:
        if g in df.columns:
            df[g] = pd.to_numeric(df[g], errors="coerce").fillna(0)
            df[f"{g}_log1p"] = np.log1p(df[g])
    return df


def plot_2d_projections(df: pd.DataFrame, gene: str, out_png: Path):
    """Sagittal-like (AP×DV) and coronal-like (ML×DV) projections."""
    g = f"{gene}_log1p"
    # show zeros faintly, detected on top
    zero = df[df[gene] <= 0]
    pos = df[df[gene] > 0]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    for ax, x, y, xlab, ylab, title in [
        (axes[0], "stereo_AP", "stereo_DV", "AP (mm)", "DV (mm)", "Sagittal-like (AP × DV)"),
        (axes[1], "stereo_ML", "stereo_DV", "ML (mm)", "DV (mm)", "Coronal-like (ML × DV)"),
    ]:
        ax.scatter(zero[x], zero[y], s=2, c="#dddddd", alpha=0.25, linewidths=0, rasterized=True)
        sc = ax.scatter(
            pos[x], pos[y], c=pos[g], s=6, cmap="magma",
            alpha=0.85, linewidths=0, rasterized=True,
        )
        ax.set_xlabel(xlab); ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_aspect("equal", adjustable="datalim")
        fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02, label=f"log1p({gene})")
    fig.suptitle(f"Mouse brain spatial distribution — {gene} (GSE147747)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, out_png, dpi=180)
    plt.close()


def plot_2d_region_map(df: pd.DataFrame, out_png: Path):
    """ABA_parent painted on AP×DV for anatomical legend."""
    parents = df.ABA_parent.fillna("NA").astype(str)
    cats = parents.astype("category")
    codes = cats.cat.codes.to_numpy()
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    sc = ax.scatter(
        df.stereo_AP, df.stereo_DV, c=codes, s=4, cmap="tab20",
        alpha=0.85, linewidths=0, rasterized=True,
    )
    ax.set_xlabel("AP (mm)"); ax.set_ylabel("DV (mm)")
    ax.set_title("ABA_parent map (AP × DV)", loc="left", fontweight="bold")
    ax.set_aspect("equal", adjustable="datalim")
    # legend
    handles = []
    for i, name in enumerate(cats.cat.categories):
        handles.append(plt.Line2D([0], [0], marker="o", color="w",
                                  markerfacecolor=cm.tab20(i / max(len(cats.cat.categories) - 1, 1)),
                                  markersize=6, label=str(name)))
    ax.legend(handles=handles, fontsize=6, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)
    fig.tight_layout()
    save_fig(fig, out_png, dpi=180, bbox_inches="tight")
    plt.close()


def plot_static_3d(df: pd.DataFrame, gene: str, out_png: Path, max_points: int = 12000):
    """Static 3D scatter (ML, AP, DV)."""
    g = f"{gene}_log1p"
    # prefer keeping detected spots
    pos = df[df[gene] > 0]
    zero = df[df[gene] <= 0]
    rng = np.random.default_rng(1)
    if len(zero) > max_points // 3:
        zero = zero.iloc[rng.choice(len(zero), max_points // 3, replace=False)]
    if len(pos) > max_points - len(zero):
        pos = pos.iloc[rng.choice(len(pos), max_points - len(zero), replace=False)]

    fig = plt.figure(figsize=(8.2, 6.4))
    ax = fig.add_subplot(111, projection="3d")
    ax.scatter(
        zero.stereo_ML, zero.stereo_AP, zero.stereo_DV,
        s=2, c="#cccccc", alpha=0.15, linewidths=0,
    )
    sc = ax.scatter(
        pos.stereo_ML, pos.stereo_AP, pos.stereo_DV,
        c=pos[g], s=8, cmap="magma", alpha=0.9, linewidths=0,
    )
    ax.set_xlabel("ML (mm)"); ax.set_ylabel("AP (mm)"); ax.set_zlabel("DV (mm)")
    ax.set_title(f"3D brain map — {gene}\n(Allen stereo coords)", fontweight="bold")
    fig.colorbar(sc, ax=ax, shrink=0.65, label=f"log1p({gene})")
    # nice view
    ax.view_init(elev=18, azim=-60)
    fig.tight_layout()
    save_fig(fig, out_png, dpi=180)
    plt.close()

    # second angle
    fig = plt.figure(figsize=(8.2, 6.4))
    ax = fig.add_subplot(111, projection="3d")
    ax.scatter(zero.stereo_ML, zero.stereo_AP, zero.stereo_DV, s=2, c="#cccccc", alpha=0.15, linewidths=0)
    sc = ax.scatter(pos.stereo_ML, pos.stereo_AP, pos.stereo_DV, c=pos[g], s=8, cmap="magma", alpha=0.9, linewidths=0)
    ax.set_xlabel("ML"); ax.set_ylabel("AP"); ax.set_zlabel("DV")
    ax.set_title(f"3D brain map — {gene} (alt view)", fontweight="bold")
    fig.colorbar(sc, ax=ax, shrink=0.65, label=f"log1p({gene})")
    ax.view_init(elev=25, azim=40)
    fig.tight_layout()
    alt = out_png.with_name(out_png.stem + "_view2.png")
    save_fig(fig, alt, dpi=180)
    plt.close()


def plot_static_3d_regions(df: pd.DataFrame, out_png: Path, max_points: int = 15000):
    rng = np.random.default_rng(2)
    if len(df) > max_points:
        sub = df.iloc[rng.choice(len(df), max_points, replace=False)]
    else:
        sub = df
    cats = sub.ABA_parent.fillna("NA").astype(str).astype("category")
    fig = plt.figure(figsize=(9, 6.5))
    ax = fig.add_subplot(111, projection="3d")
    sc = ax.scatter(
        sub.stereo_ML, sub.stereo_AP, sub.stereo_DV,
        c=cats.cat.codes, s=5, cmap="tab20", alpha=0.85, linewidths=0,
    )
    ax.set_xlabel("ML (mm)"); ax.set_ylabel("AP (mm)"); ax.set_zlabel("DV (mm)")
    ax.set_title("3D brain — ABA_parent regions", fontweight="bold")
    ax.view_init(elev=18, azim=-60)
    # colorbar with ticks is messy; write legend file instead
    fig.tight_layout()
    save_fig(fig, out_png, dpi=180)
    plt.close()
    legend = pd.DataFrame({
        "code": range(len(cats.cat.categories)),
        "ABA_parent": list(cats.cat.categories),
    })
    legend.to_csv(TAB / "Fig_3d_ABA_parent_color_legend.tsv", sep="\t", index=False)


def plot_interactive_3d(df: pd.DataFrame, gene: str, out_html: Path, max_points: int = 8000):
    import plotly.graph_objects as go

    g = f"{gene}_log1p"
    rng = np.random.default_rng(3)
    pos = df[df[gene] > 0]
    zero = df[df[gene] <= 0]
    n_pos = min(len(pos), int(max_points * 0.7))
    n_zero = min(len(zero), max_points - n_pos)
    if len(pos) > n_pos:
        pos = pos.iloc[rng.choice(len(pos), n_pos, replace=False)]
    if len(zero) > n_zero:
        zero = zero.iloc[rng.choice(len(zero), n_zero, replace=False)]

    fig = go.Figure()
    fig.add_trace(go.Scatter3d(
        x=zero.stereo_ML, y=zero.stereo_AP, z=zero.stereo_DV,
        mode="markers",
        marker=dict(size=1.5, color="#cccccc", opacity=0.2),
        name=f"{gene}=0",
        hoverinfo="skip",
    ))
    fig.add_trace(go.Scatter3d(
        x=pos.stereo_ML, y=pos.stereo_AP, z=pos.stereo_DV,
        mode="markers",
        marker=dict(
            size=3,
            color=pos[g],
            colorscale="Magma",
            colorbar=dict(title=f"log1p({gene})"),
            opacity=0.9,
        ),
        text=pos.ABA_parent.astype(str) + " | " + pos.ABA_name.astype(str),
        name=f"{gene}>0",
        hovertemplate="ML=%{x:.2f}<br>AP=%{y:.2f}<br>DV=%{z:.2f}<br>%{text}<br>expr=%{marker.color:.3f}<extra></extra>",
    ))
    fig.update_layout(
        title=f"Interactive 3D — {gene} (GSE147747 Allen stereo)",
        scene=dict(
            xaxis_title="ML (mm)",
            yaxis_title="AP (mm)",
            zaxis_title="DV (mm)",
            aspectmode="data",
        ),
        margin=dict(l=0, r=0, t=40, b=0),
        legend=dict(x=0.02, y=0.98),
    )
    fig.write_html(str(out_html), include_plotlyjs="cdn")


def plot_gallery_2d(df: pd.DataFrame, genes: list[str], out_png: Path):
    genes = [g for g in genes if g in df.columns]
    n = len(genes)
    fig, axes = plt.subplots(n, 2, figsize=(10, 2.6 * n), squeeze=False)
    for i, gene in enumerate(genes):
        g = f"{gene}_log1p"
        zero = df[df[gene] <= 0]
        pos = df[df[gene] > 0]
        for j, (x, y, title) in enumerate([
            ("stereo_AP", "stereo_DV", "AP×DV"),
            ("stereo_ML", "stereo_DV", "ML×DV"),
        ]):
            ax = axes[i][j]
            ax.scatter(zero[x], zero[y], s=1.5, c="#e8e8e8", alpha=0.2, linewidths=0, rasterized=True)
            sc = ax.scatter(pos[x], pos[y], c=pos[g], s=4, cmap="magma", linewidths=0, rasterized=True)
            ax.set_title(f"{gene}  {title}", loc="left", fontsize=9, fontweight="bold")
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_aspect("equal", adjustable="datalim")
            fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
    fig.suptitle("Key-gene spatial distributions (Allen stereo projections)", fontsize=12)
    fig.tight_layout()
    save_fig(fig, out_png, dpi=160)
    plt.close()


def main():
    print("load ...")
    df = load()
    print("spots", len(df))

    print("ABA region reference map ...")
    plot_2d_region_map(df, FIG / "Fig_brain_ABA_parent_APDV.png")

    print("2D gallery ...")
    plot_gallery_2d(df, MAP_GENES, FIG / "Fig_keygenes_spatial_projections.png")

    for gene in ["Slc25a38", "Stat6"]:
        if gene not in df.columns:
            continue
        print("2D + 3D for", gene)
        plot_2d_projections(df, gene, FIG / f"Fig_{gene}_spatial_2D_projections.png")
        plot_static_3d(df, gene, FIG / f"Fig_{gene}_spatial_3D.png")
        try:
            plot_interactive_3d(df, gene, FIG / f"Fig_{gene}_spatial_3D_interactive.html")
            print("  wrote interactive html")
        except Exception as e:
            print("  interactive failed:", e)

    print("3D region map ...")
    plot_static_3d_regions(df, FIG / "Fig_brain_ABA_parent_3D.png")

    # short note
    note = FIG / "README_spatial_3d.txt"
    note.write_text(
        "Spatial maps use Allen stereotaxic coordinates from GSE147747 meta "
        "(stereo_ML, stereo_AP, stereo_DV).\n"
        "- Fig_*_spatial_2D_projections.png : AP×DV and ML×DV\n"
        "- Fig_*_spatial_3D.png (+ _view2) : static 3D PNG\n"
        "- Fig_*_spatial_3D_interactive.html : open in browser, rotate/zoom\n"
        "- Fig_brain_ABA_parent_*.png : anatomical region reference\n"
        "- Fig_keygenes_spatial_projections.png : multi-gene overview\n"
    )
    print("DONE →", FIG)


if __name__ == "__main__":
    main()
