#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""GSE147747 mouse brain Visium: key-gene brain-region localization (ch25).

Purpose: where Slc25a38 + other key genes are expressed across ABA regions.
Not a migraine disease contrast.

Reads:  data/09_spatial/mouse_brain_visium/
Writes: 08_results/25_.../mouse_brain_spatial_Slc25a38/
"""
from __future__ import annotations
import os

import io
import subprocess
import tarfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DATA = ROOT / "data/09_spatial/mouse_brain_visium"
OUT = ROOT / "data/08_results/25_keygene_mechanism/03_independent/mouse_brain_spatial_Slc25a38"
TAB = OUT / "tables"
FIG = OUT / "figures"
for d in (TAB, FIG):
    d.mkdir(parents=True, exist_ok=True)

EXPR = DATA / "GSE147747_expr_raw_counts_table.tsv.gz"
META = DATA / "GSE147747_meta_table.tsv.gz"
RAW_TAR = DATA / "GSE147747_RAW.tar"

# Dual-core + neighbors from ch25 panel (mouse symbols in matrix)
KEY_GENES = [
    "Slc25a38",  # mito core
    "Stat6",     # immune core
    "Bcar1",
    "Reep3",
    "Hmox2",
    "Mtch1",
    "Vdac1",
    "Sucla2",
    "Phactr1",
]
CTRL_GENES = ["Actb"]  # housekeeping reference only
ALL_GENES = KEY_GENES + CTRL_GENES


def read_tsv_gz_lenient(path: Path, **kwargs) -> pd.DataFrame:
    proc = subprocess.run(["gzip", "-dc", str(path)], capture_output=True)
    if not proc.stdout:
        raise RuntimeError(f"empty decompress: {path}")
    return pd.read_csv(io.BytesIO(proc.stdout), sep="\t", **kwargs)


def load_expr_genes(path: Path, genes: list[str]) -> pd.DataFrame:
    header = pd.read_csv(path, sep="\t", nrows=0)
    cols = header.columns.tolist()
    spot_col = cols[0]
    present = [g for g in genes if g in cols]
    missing = [g for g in genes if g not in cols]
    if missing:
        print("WARNING missing genes:", missing)
    use = [spot_col] + present
    df = pd.read_csv(path, sep="\t", usecols=use)
    return df.rename(columns={spot_col: "spot_id"}), present


def load_meta(path: Path) -> pd.DataFrame:
    meta = read_tsv_gz_lenient(path, index_col=0)
    meta = meta.reset_index()
    meta = meta.rename(columns={meta.columns[0]: "spot_id"})
    return meta


def region_summary(df: pd.DataFrame, genes: list[str], key: str) -> pd.DataFrame:
    rows = []
    for region, sub in df.groupby(key, dropna=False):
        n = len(sub)
        if n == 0:
            continue
        row = {key: region, "n_spots": n}
        for g in genes:
            x = pd.to_numeric(sub[g], errors="coerce").fillna(0)
            row[f"{g}_mean_raw"] = float(x.mean())
            row[f"{g}_mean_log1p"] = float(np.log1p(x).mean())
            row[f"{g}_pct_detected"] = float(100.0 * (x > 0).mean())
        rows.append(row)
    out = pd.DataFrame(rows)
    # rank by Slc25a38 if present
    if "Slc25a38_mean_log1p" in out.columns:
        out = out.sort_values("Slc25a38_mean_log1p", ascending=False)
    return out


def pick_sections(df: pd.DataFrame, n: int = 4) -> list[str]:
    sec = (
        df.groupby("section_index")
        .agg(n=("spot_id", "size"), ap=("stereo_AP", "median"))
        .reset_index()
    )
    sec = sec[sec.n >= 200].sort_values("ap")
    if len(sec) <= n:
        return sec.section_index.astype(str).tolist()
    idxs = np.linspace(0, len(sec) - 1, n).round().astype(int)
    return sec.iloc[idxs].section_index.astype(str).tolist()


def find_he_in_tar(section: str) -> bytes | None:
    if not RAW_TAR.exists():
        return None
    tag = f"HE_{section}.jpg.gz"
    with tarfile.open(RAW_TAR, "r") as tf:
        for m in tf.getmembers():
            if m.name.endswith(tag):
                f = tf.extractfile(m)
                if f is None:
                    return None
                import gzip

                return gzip.decompress(f.read())
    return None


def plot_heatmap(parent_df: pd.DataFrame, genes: list[str], out_png: Path, min_spots: int = 80):
    d = parent_df[parent_df.n_spots >= min_spots].copy()
    # order regions by Slc25a38
    if "Slc25a38_mean_log1p" in d.columns:
        d = d.sort_values("Slc25a38_mean_log1p", ascending=False)
    mat = d[[f"{g}_mean_log1p" for g in genes if f"{g}_mean_log1p" in d.columns]].to_numpy()
    guse = [g for g in genes if f"{g}_mean_log1p" in d.columns]
    # z-score per gene for comparability
    z = mat.copy()
    for j in range(z.shape[1]):
        col = z[:, j]
        sd = col.std()
        z[:, j] = (col - col.mean()) / sd if sd > 0 else 0.0

    fig, ax = plt.subplots(figsize=(8.5, max(4.5, 0.35 * len(d))))
    im = ax.imshow(z, aspect="auto", cmap="coolwarm", vmin=-2, vmax=2)
    ax.set_xticks(range(len(guse)))
    ax.set_xticklabels(guse, rotation=45, ha="right")
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(d["ABA_parent"].astype(str), fontsize=8)
    ax.set_title("Key genes × ABA parent (z-scored mean log1p)", loc="left", fontweight="bold")
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="z-score (within gene)")
    fig.tight_layout()
    fig.savefig(out_png, dpi=180)
    fig.savefig(out_png.with_suffix(".pdf"))
    plt.close()


def plot_region_bars_multi(parent_df: pd.DataFrame, genes: list[str], out_png: Path, topn: int = 12):
    """One panel per key gene: top ABA parents by mean log1p."""
    genes = [g for g in genes if f"{g}_mean_log1p" in parent_df.columns]
    n = len(genes)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(12, 3.2 * nrow), squeeze=False)
    for i, g in enumerate(genes):
        ax = axes[i // ncol][i % ncol]
        col = f"{g}_mean_log1p"
        d = parent_df[parent_df.n_spots >= 50].sort_values(col, ascending=False).head(topn).iloc[::-1]
        ax.barh(d.ABA_parent.astype(str), d[col], color="#4575b4")
        ax.set_xlabel("mean log1p")
        ax.set_title(g, fontweight="bold", loc="left")
        ax.tick_params(axis="y", labelsize=7)
    for j in range(i + 1, nrow * ncol):
        axes[j // ncol][j % ncol].set_axis_off()
    fig.suptitle("Mouse brain Visium (GSE147747): top ABA parents per key gene", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_png, dpi=180)
    fig.savefig(out_png.with_suffix(".pdf"))
    plt.close()


def plot_sections_gene(df: pd.DataFrame, sections: list[str], gene: str, out_png: Path):
    n = len(sections)
    fig, axes = plt.subplots(2, n, figsize=(3.2 * n, 6.2), squeeze=False)
    glog = f"{gene}_log1p"
    for j, sec in enumerate(sections):
        sub = df[df.section_index.astype(str) == str(sec)].copy()
        ax0, ax1 = axes[0, j], axes[1, j]
        he = find_he_in_tar(str(sec))
        plotted = False
        if he is not None:
            try:
                img = Image.open(io.BytesIO(he)).convert("RGB")
                max_side = 2000
                w0, h0 = img.size
                scale = min(1.0, max_side / max(w0, h0))
                if scale < 1.0:
                    img = img.resize((int(w0 * scale), int(h0 * scale)), Image.BILINEAR)
                ax0.imshow(img)
                ax0.scatter(
                    sub.HE_X * scale, sub.HE_Y * scale,
                    c=sub[glog], s=8, cmap="magma", alpha=0.85, linewidths=0,
                )
                ax0.set_xlim(0, img.size[0]); ax0.set_ylim(img.size[1], 0)
                sm = plt.cm.ScalarMappable(
                    cmap="magma",
                    norm=Normalize(vmin=0, vmax=max(float(sub[glog].max()), 0.1)),
                )
                fig.colorbar(sm, ax=ax0, fraction=0.046, pad=0.02)
                plotted = True
            except Exception:
                plotted = False
        if not plotted:
            sc = ax0.scatter(sub.HE_X, sub.HE_Y, c=sub[glog], s=8, cmap="magma", linewidths=0)
            ax0.invert_yaxis()
            fig.colorbar(sc, ax=ax0, fraction=0.046, pad=0.02)
        ax0.set_title(f"{sec}  {gene}", fontsize=10, fontweight="bold")
        ax0.set_xticks([]); ax0.set_yticks([]); ax0.set_aspect("equal")

        cats = sub.ABA_parent.fillna("NA").astype(str).astype("category")
        ax1.scatter(sub.HE_X, sub.HE_Y, c=cats.cat.codes, s=8, cmap="tab20", linewidths=0)
        ax1.invert_yaxis()
        ax1.set_title(f"{sec}  ABA_parent", fontsize=10)
        ax1.set_xticks([]); ax1.set_yticks([]); ax1.set_aspect("equal")

    fig.suptitle(f"GSE147747 — {gene} localization (brain regions)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_png, dpi=170)
    fig.savefig(out_png.with_suffix(".pdf"))
    plt.close()


def main():
    print("load expr ...")
    expr, present = load_expr_genes(EXPR, ALL_GENES)
    key_present = [g for g in KEY_GENES if g in present]
    print("  genes:", present)

    print("load meta ...")
    meta = load_meta(META)
    df = expr.merge(meta, on="spot_id", how="inner")
    if "passed_QC" in df.columns:
        qc = df.passed_QC.astype(str).str.upper().isin(["TRUE", "1", "T", "YES"])
        df = df[qc].copy()
    print("  QC spots", len(df), "sections", df.section_index.nunique())

    for g in present:
        df[f"{g}_log1p"] = np.log1p(pd.to_numeric(df[g], errors="coerce").fillna(0))

    # global
    glob_rows = []
    for g in present:
        x = df[g]
        glob_rows.append({
            "gene": g,
            "role": "key" if g in KEY_GENES else "control",
            "n_spots_QC": len(df),
            "pct_detected": 100.0 * (x > 0).mean(),
            "mean_raw": float(x.mean()),
            "mean_log1p": float(np.log1p(x).mean()),
            "median_raw": float(x.median()),
        })
    glob = pd.DataFrame(glob_rows).sort_values("pct_detected", ascending=False)
    glob.to_csv(TAB / "keygenes_global_summary.tsv", sep="\t", index=False)
    # keep old name for Slc
    glob[glob.gene == "Slc25a38"].to_csv(TAB / "Slc25a38_global_summary.tsv", sep="\t", index=False)

    print("region tables ...")
    parent = region_summary(df, present, "ABA_parent")
    parent.to_csv(TAB / "keygenes_by_ABA_parent.tsv", sep="\t", index=False)
    # backward-compatible Slc-focused exports
    slc_cols = ["ABA_parent", "n_spots"] + [c for c in parent.columns if c.startswith("Slc25a38_")]
    parent[slc_cols].sort_values("Slc25a38_mean_log1p", ascending=False).to_csv(
        TAB / "Slc25a38_by_ABA_parent.tsv", sep="\t", index=False
    )

    name = region_summary(df, present, "ABA_name")
    name.to_csv(TAB / "keygenes_by_ABA_name.tsv", sep="\t", index=False)
    acronym = region_summary(df, present, "ABA_acronym")
    acronym.to_csv(TAB / "keygenes_by_ABA_acronym.tsv", sep="\t", index=False)

    # long format for easy filtering: gene × parent
    long_rows = []
    for _, r in parent.iterrows():
        for g in present:
            long_rows.append({
                "ABA_parent": r["ABA_parent"],
                "n_spots": r["n_spots"],
                "gene": g,
                "mean_raw": r[f"{g}_mean_raw"],
                "mean_log1p": r[f"{g}_mean_log1p"],
                "pct_detected": r[f"{g}_pct_detected"],
            })
    long_df = pd.DataFrame(long_rows)
    long_df.to_csv(TAB / "keygenes_by_ABA_parent_long.tsv", sep="\t", index=False)

    # top 5 regions per key gene (paper-facing)
    tops = []
    for g in key_present:
        sub = long_df[(long_df.gene == g) & (long_df.n_spots >= 50)].sort_values("mean_log1p", ascending=False).head(5)
        for rank, (_, rr) in enumerate(sub.iterrows(), 1):
            tops.append({
                "gene": g, "rank": rank, "ABA_parent": rr.ABA_parent,
                "n_spots": rr.n_spots, "mean_log1p": rr.mean_log1p, "pct_detected": rr.pct_detected,
            })
    tops_df = pd.DataFrame(tops)
    tops_df.to_csv(TAB / "keygenes_top5_ABA_parents.tsv", sep="\t", index=False)

    sections = pick_sections(df, n=4)
    pd.DataFrame({"section_index": sections}).to_csv(TAB / "representative_sections.tsv", sep="\t", index=False)
    print("sections:", sections)

    print("figures ...")
    plot_heatmap(parent, key_present, FIG / "Fig_keygenes_ABA_parent_heatmap.png")
    plot_region_bars_multi(parent, key_present, FIG / "Fig_keygenes_region_bars.png")
    # keep Slc spatial map as primary localization figure
    plot_sections_gene(df, sections, "Slc25a38", FIG / "Fig_Slc25a38_spatial_sections.png")
    # also Stat6 map
    if "Stat6" in present:
        plot_sections_gene(df, sections, "Stat6", FIG / "Fig_Stat6_spatial_sections.png")

    # simple bar for Slc only (compatibility)
    d = parent[parent.n_spots >= 50].sort_values("Slc25a38_mean_log1p", ascending=False).head(15).iloc[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.0))
    axes[0].barh(d.ABA_parent.astype(str), d.Slc25a38_mean_log1p, color="#4575b4")
    axes[0].set_xlabel("mean log1p(Slc25a38)")
    axes[0].set_title("A  Top ABA parents — Slc25a38", loc="left", fontweight="bold")
    axes[1].barh(d.ABA_parent.astype(str), d.Slc25a38_pct_detected, color="#74add1")
    axes[1].set_xlabel("% spots detected")
    axes[1].set_title("B  Detection rate", loc="left", fontweight="bold")
    fig.suptitle("Slc25a38 brain-region localization (GSE147747)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "Fig_Slc25a38_region_bar.png", dpi=180)
    fig.savefig(FIG / "Fig_Slc25a38_region_bar.pdf")
    plt.close()

    readme = f"""# mouse_brain_spatial_Slc25a38 — key-gene brain localization

**Goal:** map where **Slc25a38** and other chapter-25 key genes sit across mouse brain ABA regions (GSE147747 Visium).  
**Not** a migraine case–control analysis.

## Genes
Key: {", ".join(key_present)}  
Control: {", ".join([g for g in CTRL_GENES if g in present])}

## Data
- `data/09_spatial/mouse_brain_visium/GSE147747_expr_raw_counts_table.tsv.gz`
- `.../GSE147747_meta_table.tsv.gz` (+ RAW.tar for HE)
- Script: `scripts/57_mouse_brain_spatial_slc25a38.py`

## QC
- spots: **{len(df)}**; sections: **{df.section_index.nunique()}**

## Main tables (start here)
- `tables/keygenes_top5_ABA_parents.tsv` ← each gene’s top 5 brain parents
- `tables/keygenes_by_ABA_parent.tsv` / `_long.tsv`
- `tables/keygenes_global_summary.tsv`

## Figures
- `figures/Fig_keygenes_ABA_parent_heatmap.png` — genes × regions
- `figures/Fig_keygenes_region_bars.png` — per-gene top regions
- `figures/Fig_Slc25a38_spatial_sections.png` / `Fig_Stat6_spatial_sections.png`

## Caveat
Visium spots are multicellular; sparse genes have modest detection rates. Localization only.
"""
    (OUT / "README.md").write_text(readme)
    print("DONE →", OUT)
    print(tops_df.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
