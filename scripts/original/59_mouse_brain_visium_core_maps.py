#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Core-gene Visium maps: GSE201610 + GSE212903.

Per dataset figure:
  Top rows  — H&E tissue + expression overlay (brain-shaped)
  Bottom    — spot-only scatter (same coords)

Core genes: Slc25a38, Stat6
"""
from __future__ import annotations
import os

import json
import tarfile
import zipfile
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from PIL import Image
from scipy import sparse
from scipy.io import mmread

Image.MAX_IMAGE_PIXELS = None

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
SPATIAL = ROOT / "data/09_spatial"
WORK = SPATIAL / "_work_visium_core"
OUT_FIG = ROOT / "figures/fig6_updated_candidates"
OUT_STAT = OUT_FIG / "stats_tables" / "visium_core_maps"
for d in (WORK, OUT_FIG, OUT_STAT):
    d.mkdir(parents=True, exist_ok=True)

CORE_GENES = ["Slc25a38", "Stat6"]


def find_one(root: Path, patterns: list[str]) -> Path | None:
    for pat in patterns:
        hits = sorted(root.rglob(pat))
        if hits:
            return hits[0]
    return None


def load_10x_h5(h5_path: Path) -> tuple[sparse.csr_matrix, list[str], list[str]]:
    """Return genes x spots CSR, gene symbols, barcodes."""
    with h5py.File(h5_path, "r") as f:
        # 10x: matrix/ or directly under root
        if "matrix" in f:
            g = f["matrix"]
        else:
            # sometimes only one group
            keys = list(f.keys())
            g = f[keys[0]] if len(keys) == 1 and "data" in f[keys[0]] else f
        data = g["data"][:]
        indices = g["indices"][:]
        indptr = g["indptr"][:]
        shape = tuple(g["shape"][:])  # (n_genes, n_barcodes) typically
        mat = sparse.csc_matrix((data, indices, indptr), shape=shape).tocsr()
        # features
        if "features" in g and "name" in g["features"]:
            genes = [x.decode() if isinstance(x, (bytes, np.bytes_)) else str(x)
                     for x in g["features"]["name"][:]]
        elif "gene_names" in g:
            genes = [x.decode() if isinstance(x, (bytes, np.bytes_)) else str(x)
                     for x in g["gene_names"][:]]
        else:
            raise RuntimeError(f"no gene names in {h5_path}")
        bcs = [x.decode() if isinstance(x, (bytes, np.bytes_)) else str(x)
               for x in g["barcodes"][:]]
    if mat.shape[0] != len(genes) and mat.shape[1] == len(genes):
        mat = mat.T.tocsr()
    return mat, genes, bcs


def load_mtx_dir(mtx_dir: Path) -> tuple[sparse.csr_matrix, list[str], list[str]]:
    import gzip

    mat_p = find_one(mtx_dir, ["matrix.mtx.gz", "matrix.mtx"])
    feat_p = find_one(mtx_dir, ["features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"])
    bc_p = find_one(mtx_dir, ["barcodes.tsv.gz", "barcodes.tsv"])
    if not (mat_p and feat_p and bc_p):
        raise FileNotFoundError(mtx_dir)

    def _open(p: Path):
        return gzip.open(p, "rt") if p.name.endswith(".gz") else open(p)

    with _open(feat_p) as f:
        feats = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
    genes = [r[1] if len(r) > 1 else r[0] for r in feats]
    with _open(bc_p) as f:
        barcodes = [ln.strip().split("\t")[0] for ln in f if ln.strip()]
    raw = mmread(gzip.open(mat_p, "rb") if mat_p.name.endswith(".gz") else mat_p)
    mat = sparse.csr_matrix(raw)
    if mat.shape[0] != len(genes) and mat.shape[1] == len(genes):
        mat = mat.T.tocsr()
    return mat, genes, barcodes


def load_expression(sample_dir: Path) -> tuple[sparse.csr_matrix, list[str], list[str]]:
    h5 = find_one(sample_dir, ["*_filtered_feature_bc_matrix.h5", "filtered_feature_bc_matrix.h5", "*.h5"])
    if h5 is not None:
        return load_10x_h5(h5)
    # mtx folder
    mtx = find_one(sample_dir, ["matrix.mtx.gz", "matrix.mtx"])
    if mtx is None:
        raise FileNotFoundError(f"no expression in {sample_dir}")
    return load_mtx_dir(mtx.parent)


def load_positions(spatial_dir: Path) -> pd.DataFrame:
    pos = find_one(spatial_dir, ["tissue_positions_list.csv", "tissue_positions.csv"])
    if pos is None:
        raise FileNotFoundError(f"no positions in {spatial_dir}")
    peek = pd.read_csv(pos, nrows=1, header=None)
    if str(peek.iloc[0, 0]).lower().startswith("barcode"):
        df = pd.read_csv(pos)
        cols = {c.lower(): c for c in df.columns}
        mapping = {}
        for c in df.columns:
            cl = c.lower()
            if "barcode" in cl:
                mapping[c] = "barcode"
            elif cl == "in_tissue":
                mapping[c] = "in_tissue"
            elif "array_row" in cl or cl.endswith("row"):
                mapping[c] = "array_row"
            elif "array_col" in cl or cl.endswith("col"):
                mapping[c] = "array_col"
            elif "pxl_row" in cl:
                mapping[c] = "pxl_row"
            elif "pxl_col" in cl:
                mapping[c] = "pxl_col"
        df = df.rename(columns=mapping)
    else:
        df = pd.read_csv(pos, header=None)
        df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][: df.shape[1]]
    df["barcode"] = df["barcode"].astype(str)
    if "in_tissue" in df.columns:
        df = df[pd.to_numeric(df["in_tissue"], errors="coerce").fillna(0).astype(int) == 1].copy()
    return df


def load_scale(spatial_dir: Path, prefer_hires: bool = True) -> float:
    p = find_one(spatial_dir, ["scalefactors_json.json"])
    if p is None:
        return 0.1
    sf = json.loads(p.read_text())
    if prefer_hires and "tissue_hires_scalef" in sf:
        return float(sf["tissue_hires_scalef"])
    return float(sf.get("tissue_lowres_scalef", sf.get("tissue_hires_scalef", 0.1)))


def load_image(spatial_dir: Path) -> tuple[Image.Image | None, float]:
    hires = find_one(spatial_dir, ["tissue_hires_image.png"])
    if hires is not None:
        return Image.open(hires).convert("RGB"), load_scale(spatial_dir, prefer_hires=True)
    low = find_one(spatial_dir, ["tissue_lowres_image.png"])
    if low is not None:
        return Image.open(low).convert("RGB"), load_scale(spatial_dir, prefer_hires=False)
    return None, 0.1


def gene_vals(mat: sparse.csr_matrix, genes: list[str], gene: str) -> np.ndarray | None:
    idx = None
    for i, g in enumerate(genes):
        if g == gene:
            idx = i
            break
    if idx is None:
        gl = gene.lower()
        for i, g in enumerate(genes):
            if g.lower() == gl:
                idx = i
                break
    if idx is None:
        return None
    return np.asarray(mat[idx, :].todense()).ravel().astype(float)


def match_indices(barcodes: list[str], pos_bc: list[str]) -> np.ndarray:
    index = {b: i for i, b in enumerate(barcodes)}
    # also map without GEM well suffix
    index2 = {b.split("-")[0]: i for i, b in enumerate(barcodes)}
    out = []
    for b in pos_bc:
        if b in index:
            out.append(index[b])
        elif b.split("-")[0] in index2:
            out.append(index2[b.split("-")[0]])
        else:
            out.append(-1)
    return np.asarray(out, dtype=int)


def prep_sample(label: str, dataset: str, sample_dir: Path) -> dict | None:
    spat = sample_dir
    # if nested HC1/HC1 structure, use inner
    if find_one(sample_dir, ["tissue_positions_list.csv"]) is None:
        return None
    mat, genes, bcs = load_expression(sample_dir)
    pos = load_positions(spat)
    img, scale = load_image(spat)
    idx = match_indices(bcs, pos["barcode"].astype(str).tolist())
    keep = idx >= 0
    if keep.sum() == 0:
        print("WARNING no barcode overlap", label)
        return None
    pos = pos.loc[keep].copy()
    idx = idx[keep]
    x = pos["pxl_col"].astype(float).to_numpy() * scale
    y = pos["pxl_row"].astype(float).to_numpy() * scale
    expr = {}
    for g in CORE_GENES:
        v = gene_vals(mat, genes, g)
        if v is None:
            print(f"  missing {g} in {label}")
            continue
        expr[g] = v[idx]
    return {
        "dataset": dataset,
        "label": label,
        "x": x,
        "y": y,
        "expr": expr,
        "image": img,
        "n_spots": int(keep.sum()),
    }


def discover_gse201610() -> list[dict]:
    root = WORK / "GSE201610_raw"
    samples = []
    for h5 in sorted(root.rglob("*_filtered_feature_bc_matrix.h5")):
        sdir = h5.parent
        name = sdir.name  # HC1 / SOR1
        if name.startswith("HC"):
            label = f"{name}_HomeCage"
        elif name.startswith("SOR"):
            label = f"{name}_SOR"
        else:
            label = name
        samples.append({"dataset": "GSE201610", "label": label, "dir": sdir})
    return samples


def discover_gse212903() -> list[dict]:
    raw_tar = SPATIAL / "GSE212903" / "GSE212903_RAW.tar"
    spat_tar = SPATIAL / "mouse_brain_visium" / "GSE212903_spatial.tar.gz"
    if not raw_tar.exists() or raw_tar.stat().st_size < 1_300_000_000 * 0.98:
        print(f"GSE212903 RAW incomplete: {raw_tar} size={raw_tar.stat().st_size if raw_tar.exists() else 0}")
        return []

    raw_root = WORK / "GSE212903_raw"
    spat_root = WORK / "GSE212903_spatial"
    if not (raw_root / ".extracted_ok").exists():
        raw_root.mkdir(parents=True, exist_ok=True)
        print("extract GSE212903_RAW.tar ...")
        with tarfile.open(raw_tar, "r:*") as tf:
            tf.extractall(raw_root)
        # expand nested archives
        for z in list(raw_root.glob("*.tar.gz")) + list(raw_root.glob("*.zip")) + list(raw_root.glob("*.tar")):
            dest = raw_root / z.name.replace(".tar.gz", "").replace(".zip", "").replace(".tar", "")
            dest.mkdir(parents=True, exist_ok=True)
            try:
                if z.suffix == ".zip":
                    with zipfile.ZipFile(z, "r") as zf:
                        zf.extractall(dest)
                else:
                    with tarfile.open(z, "r:*") as tf:
                        tf.extractall(dest)
            except Exception as e:
                print("  nested extract fail", z.name, e)
        (raw_root / ".extracted_ok").write_text("ok\n")

    if not (spat_root / ".extracted_ok").exists():
        spat_root.mkdir(parents=True, exist_ok=True)
        print("extract GSE212903_spatial.tar.gz ...")
        with tarfile.open(spat_tar, "r:*") as tf:
            tf.extractall(spat_root)
        for z in spat_root.glob("*_spatial.zip"):
            dest = spat_root / z.stem
            dest.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(z, "r") as zf:
                zf.extractall(dest)
        (spat_root / ".extracted_ok").write_text("ok\n")

    # spatial dirs keyed by Young_R01_S1 etc.
    spat_map = {}
    for img in spat_root.rglob("tissue_hires_image.png"):
        key = img.parent.name.replace("_spatial", "")
        spat_map[key] = img.parent

    samples = []
    # match expression folders
    expr_hits = list(raw_root.rglob("matrix.mtx*")) + list(raw_root.rglob("*filtered_feature_bc_matrix.h5"))
    used = set()
    for key, sdir in sorted(spat_map.items()):
        tokens = key.split("_")  # Young, R01, S1
        hit_dir = None
        for eh in expr_hits:
            path_l = str(eh).lower()
            if tokens[0].lower() in path_l and (len(tokens) < 2 or tokens[1].lower() in path_l):
                hit_dir = eh.parent if eh.name.startswith("matrix") or eh.suffix == ".h5" else eh.parent
                # for matrix.mtx, parent may be filtered_feature_bc_matrix
                if eh.name.startswith("matrix"):
                    hit_dir = eh.parent
                else:
                    hit_dir = eh.parent
                break
        if hit_dir is None:
            print("WARNING no expr for", key)
            continue
        # unify: if spatial is separate, we need both dirs — prep will load expr from hit_dir and spatial from sdir
        # store as custom
        if str(hit_dir) in used:
            continue
        used.add(str(hit_dir))
        samples.append({
            "dataset": "GSE212903",
            "label": key,
            "dir": hit_dir,
            "spatial_dir": sdir,
        })
    return samples


def prep_from_spec(spec: dict) -> dict | None:
    if "spatial_dir" in spec and spec["spatial_dir"] != spec["dir"]:
        # expression in dir, spatial elsewhere — temporarily merge view via copy of helper
        mat, genes, bcs = load_expression(spec["dir"])
        pos = load_positions(spec["spatial_dir"])
        img, scale = load_image(spec["spatial_dir"])
        idx = match_indices(bcs, pos["barcode"].astype(str).tolist())
        keep = idx >= 0
        if keep.sum() == 0:
            print("WARNING no overlap", spec["label"])
            return None
        pos = pos.loc[keep].copy()
        idx = idx[keep]
        x = pos["pxl_col"].astype(float).to_numpy() * scale
        y = pos["pxl_row"].astype(float).to_numpy() * scale
        expr = {}
        for g in CORE_GENES:
            v = gene_vals(mat, genes, g)
            if v is None:
                print(f"  missing {g} in {spec['label']}")
                continue
            expr[g] = v[idx]
        return {
            "dataset": spec["dataset"],
            "label": spec["label"],
            "x": x, "y": y, "expr": expr, "image": img,
            "n_spots": int(keep.sum()),
        }
    return prep_sample(spec["label"], spec["dataset"], spec["dir"])


def plot_dataset(dataset: str, prepared: list[dict], out_stem: Path, max_samples: int = 6):
    prepared = [p for p in prepared if p and p["expr"]]
    if not prepared:
        print("nothing to plot for", dataset)
        return
    use = prepared[:max_samples]
    genes = [g for g in CORE_GENES if any(g in p["expr"] for p in use)]
    n_s, n_g = len(use), len(genes)
    fig, axes = plt.subplots(n_g * 2, n_s, figsize=(3.5 * n_s, 3.2 * n_g * 2), squeeze=False)

    for gi, gene in enumerate(genes):
        vals = [np.log1p(p["expr"][gene]) for p in use if gene in p["expr"]]
        vmax = float(np.percentile(np.concatenate(vals), 99)) if vals else 1.0
        vmax = max(vmax, 0.4)
        norm = Normalize(vmin=0, vmax=vmax)
        for j, p in enumerate(use):
            ax_he, ax_pt = axes[gi * 2, j], axes[gi * 2 + 1, j]
            if gene not in p["expr"]:
                ax_he.axis("off"); ax_pt.axis("off")
                continue
            logv = np.log1p(p["expr"][gene])
            if p["image"] is not None:
                ax_he.imshow(p["image"])
                ax_he.set_xlim(0, p["image"].size[0])
                ax_he.set_ylim(p["image"].size[1], 0)
            sc = ax_he.scatter(p["x"], p["y"], c=logv, s=5, cmap="magma",
                               norm=norm, linewidths=0, alpha=0.92)
            ax_he.set_aspect("equal")
            ax_he.set_xticks([]); ax_he.set_yticks([])
            if j == 0:
                ax_he.set_ylabel(f"{gene}\nH&E + expr", fontsize=9, fontweight="bold")
            if gi == 0:
                ax_he.set_title(p["label"], fontsize=8.5, fontweight="bold")
            fig.colorbar(sc, ax=ax_he, fraction=0.046, pad=0.02)

            sc2 = ax_pt.scatter(p["x"], p["y"], c=logv, s=6, cmap="magma",
                                norm=norm, linewidths=0)
            ax_pt.set_aspect("equal")
            ax_pt.invert_yaxis()
            ax_pt.set_xticks([]); ax_pt.set_yticks([])
            if j == 0:
                ax_pt.set_ylabel(f"{gene}\nspots", fontsize=9, fontweight="bold")
            fig.colorbar(sc2, ax=ax_pt, fraction=0.046, pad=0.02)

    fig.suptitle(
        f"{dataset} — core gene spatial localization (log1p)\n"
        "Top: tissue image + expression; Bottom: spot coordinates only",
        fontsize=11, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_stem.with_suffix(".png"), dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out_stem.with_suffix(".png"))


def summarize(prepared: list[dict], out_csv: Path):
    rows = []
    for p in prepared:
        if not p:
            continue
        for g, v in p["expr"].items():
            rows.append({
                "dataset": p["dataset"],
                "sample": p["label"],
                "gene": g,
                "n_spots": p["n_spots"],
                "pct_detected": 100.0 * float((v > 0).mean()),
                "mean_raw": float(v.mean()),
                "mean_log1p": float(np.log1p(v).mean()),
                "max_raw": float(v.max()),
            })
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print("wrote", out_csv)


def run_gse201610():
    specs = discover_gse201610()
    print("GSE201610 samples:", [s["label"] for s in specs])
    prep = [prep_from_spec(s) for s in specs]
    summarize(prep, OUT_STAT / "GSE201610_core_gene_summary.csv")
    # plot all 6: 3 HC + 3 SOR
    plot_dataset("GSE201610", prep, OUT_FIG / "Fig6D3_GSE201610_core_spatial", max_samples=6)
    # also a compact 4-panel (2 HC + 2 SOR) for main figure
    order = []
    for want in ["HC1_HomeCage", "HC2_HomeCage", "SOR1_SOR", "SOR2_SOR"]:
        for p in prep:
            if p and p["label"] == want:
                order.append(p)
    if order:
        plot_dataset("GSE201610 (selected)", order,
                     OUT_FIG / "Fig6D3_GSE201610_core_spatial_main", max_samples=4)


def run_gse212903():
    specs = discover_gse212903()
    if not specs:
        return False
    print("GSE212903 samples:", [s["label"] for s in specs])
    prep = [prep_from_spec(s) for s in specs]
    summarize(prep, OUT_STAT / "GSE212903_core_gene_summary.csv")
    plot_dataset("GSE212903", prep, OUT_FIG / "Fig6D3_GSE212903_core_spatial", max_samples=6)
    return True


def main():
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    if which in ("201610", "gse201610", "both"):
        run_gse201610()
    if which in ("212903", "gse212903", "both"):
        ok = run_gse212903()
        if not ok:
            print("GSE212903 skipped (RAW not ready)")


if __name__ == "__main__":
    main()
