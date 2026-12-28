#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 6 Panels I-J (Canonical Real-H&E 10x Visium Spatial Atlas — Self-Contained Repo Version):
  1. 100% REAL 10x Visium H&E histology images (results_tables/Fig6/visium_hires/*_tissue_hires_image.png)
     rendered as honest contrast-inverted dark-field cytoarchitecture + hollow SpaGCN domain outlines
     and 3x ROI zoom insets (S1-S4) cropped directly from full-res 2000px H&E PNGs.
  2. Slice-independent 2D Gaussian kernel smoothing on Anterior (2,695), Posterior (3,355), and Coronal (2,702)
     (ZERO cross-seam interpolation!) with transparent absolute smoothed log1p scales.
  3. Verified marker-backed Coronal annotations (results_tables/Fig6/visium_hires/domain_top15_markers_coronal.csv):
     D0 Deep Ctx (Tbr1+), D3 L2/3 Ctx (Lamp5+), D5 WM/Oligo (Mbp+/Plp1+), D6 Thalamus (Prkcd+/Rora+),
     D9 Hippo. CA (Hpca+), D7 Hypothal. (Resp18+), D8 Striat./Amyg. (Penk+/Tac1+).
  4. Dual-enriched A6 Olfactory drawn in violet (#C084FC) with zero red/blue conflict.

Repo-relative paths ONLY — zero hardcoded local paths!
Outputs:
  plot/Fig6/classic_out/Fig6_Spatial_RealHE_v4.svg
  plot/Fig6/classic_out/Fig6_Spatial_RealHE_v4.html
"""
from __future__ import annotations

import base64
import csv
import io
import math
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape

from PIL import Image, ImageDraw

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR  = REPO_ROOT / "plot" / "data" / "Fig6"
HIRES_DIR = REPO_ROOT / "results_tables" / "Fig6" / "visium_hires"
OUT_DIR   = REPO_ROOT / "plot" / "Fig6" / "classic_out"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ANT_CSV  = DATA_DIR / "Sagittal_Anterior_spagcn_domains.csv"
POS_CSV  = DATA_DIR / "Sagittal_Posterior_spagcn_domains.csv"
COR_CSV  = DATA_DIR / "Adult_Coronal_spagcn_domains.csv"
STAT_CSV = DATA_DIR / "core_gene_domain_stats_posterior.csv"

DOMAIN_PALETTE = [
    (132, 165, 198), (222, 165, 128), (198, 134, 146), (158, 192, 214),
    (142, 186, 168), (226, 206, 142), (178, 152, 194), (216, 154, 168),
    (186, 164, 148), (112, 154, 196), (150, 178, 138), (194, 144, 166),
]
ANT_PALETTE = [
    (148, 182, 210), (172, 202, 224), (214, 158, 166), (154, 176, 198),
    (154, 190, 168), (226, 184, 138), (184, 158, 198), (222, 172, 180),
    (168, 144, 184), (164, 194, 176), (128, 162, 198), (204, 142, 152),
]
STOPS_SLC = [
    (0.00, (250, 248, 242)),
    (0.32, (186, 214, 236)),
    (0.68, (64, 120, 184)),
    (1.00, (20, 50, 102)),
]
STOPS_ST6 = [
    (0.00, (250, 248, 242)),
    (0.32, (244, 198, 184)),
    (0.68, (204, 92, 86)),
    (1.00, (136, 28, 36)),
]


def esc(s) -> str:
    return escape(str(s), {'"': "&quot;", "'": "&apos;"})


def read_csv(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def interp_rgb(t: float, stops: list[tuple[float, tuple[int, int, int]]]) -> tuple[int, int, int]:
    t = max(0.0, min(1.0, t))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t0 <= t <= t1:
            f = (t - t0) / max(1e-9, t1 - t0)
            return (
                int(round(c0[0] + f * (c1[0] - c0[0]))),
                int(round(c0[1] + f * (c1[1] - c0[1]))),
                int(round(c0[2] + f * (c1[2] - c0[2]))),
            )
    return stops[-1][1]


def img_to_data_uri(im: Image.Image) -> str:
    buf = io.BytesIO()
    im.save(buf, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def blur_2d(mat: list[list[float]], sigma: float) -> list[list[float]]:
    rad = max(2, int(round(sigma * 2.8)))
    kern = [math.exp(-0.5 * (k / sigma) ** 2) for k in range(-rad, rad + 1)]
    ks = sum(kern)
    kern = [v / ks for v in kern]
    h_m, w_m = len(mat), len(mat[0])
    tmp = [[0.0] * w_m for _ in range(h_m)]
    for y in range(h_m):
        row = mat[y]
        trow = tmp[y]
        for x in range(w_m):
            s = 0.0
            for ki, kv in enumerate(kern):
                xx = x + ki - rad
                if 0 <= xx < w_m:
                    s += row[xx] * kv
            trow[x] = s
    out = [[0.0] * w_m for _ in range(h_m)]
    for y in range(h_m):
        orow = out[y]
        for x in range(w_m):
            s = 0.0
            for ki, kv in enumerate(kern):
                yy = y + ki - rad
                if 0 <= yy < h_m:
                    s += tmp[yy][x] * kv
            orow[x] = s
    return out


def invert_he_darkfield(im_rgb: Image.Image) -> Image.Image:
    im = im_rgb.convert("RGB")
    w, h = im.size
    src = im.load()
    corners = [src[12, 12], src[w - 13, 12], src[12, h - 13], src[w - 13, h - 13]]
    bg_l = sum(0.299 * r + 0.587 * g + 0.114 * b for r, g, b in corners) / 4.0
    bg_l = max(115.0, min(235.0, bg_l))

    out = Image.new("RGBA", (w, h), (11, 13, 20, 255))
    dst = out.load()
    for y in range(h):
        for x in range(w):
            r, g, b = src[x, y]
            lum = 0.299 * r + 0.587 * g + 0.114 * b
            od = max(0.0, (bg_l - lum) / max(40.0, bg_l * 0.72))
            od = min(1.0, od ** 0.88)
            hema = max(0.0, min(1.0, (b - g) / 45.0 + 0.35))
            nr = int(11 + od * (128 + 38 * (1.0 - hema)))
            ng = int(13 + od * (52 + 26 * (1.0 - hema)))
            nb = int(20 + od * (108 + 68 * hema))
            dst[x, y] = (min(255, nr), min(255, ng), min(255, nb), 255)
    return out


def build_independent_slice(rows: list[dict], hires_png: Path,
                            grid_w: int, grid_h: int,
                            slc_hi: set[int], st6_hi: set[int], dual_hi: set[int],
                            dom_offset: int = 0,
                            bbox_override: tuple[float, float, float, float] | None = None):
    raw_pts = [
        (float(r["x_img"]), float(r["y_img"]), dom_offset + int(r["spagcn_domain"]),
         float(r["Slc25a38_log1p"]), float(r["Stat6_log1p"]))
        for r in rows
    ]
    xs = [p[0] for p in raw_pts]
    ys = [p[1] for p in raw_pts]
    xmin, xmax, ymin, ymax = bbox_override if bbox_override is not None else (min(xs), max(xs), min(ys), max(ys))

    pad = 8
    sc = min((grid_w - 2 * pad) / max(1e-6, xmax - xmin), (grid_h - 2 * pad) / max(1e-6, ymax - ymin))
    ox = (grid_w - (xmax - xmin) * sc) / 2.0
    oy = (grid_h - (ymax - ymin) * sc) / 2.0

    pts = []
    dom_pts = defaultdict(list)
    for x, y, d, vs, vt in raw_pts:
        px = ox + (x - xmin) * sc
        py = oy + (y - ymin) * sc
        pts.append((px, py, d, vs, vt, x, y))
        dom_pts[d].append((px, py))

    sample = pts[::max(1, len(pts) // 220)]
    dists = []
    for a in sample:
        md = 1e18
        for b in pts:
            if abs(a[0] - b[0]) < 1e-4 and abs(a[1] - b[1]) < 1e-4:
                continue
            d2 = (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
            if d2 < md:
                md = d2
        if md < 1e17:
            dists.append(math.sqrt(md))
    dists.sort()
    spot_step = dists[len(dists) // 2] if dists else 4.0

    cell_sz = max(3.0, spot_step * 1.4)
    buckets = defaultdict(list)
    for px, py, d, _, _, _, _ in pts:
        buckets[(int(px // cell_sz), int(py // cell_sz))].append((px, py, d))

    r_mask2 = (spot_step * 1.24) ** 2
    dom_grid = [[-1] * grid_w for _ in range(grid_h)]
    for gy in range(grid_h):
        by = int(gy // cell_sz)
        for gx in range(grid_w):
            bx = int(gx // cell_sz)
            best_d2 = r_mask2
            best_dom = -1
            for ny in (by - 1, by, by + 1):
                for nx in (bx - 1, bx, bx + 1):
                    for px, py, dom in buckets.get((nx, ny), ()):
                        d2 = (gx - px) ** 2 + (gy - py) ** 2
                        if d2 < best_d2:
                            best_d2 = d2
                            best_dom = dom
            dom_grid[gy][gx] = best_dom

    dom_smooth = [row[:] for row in dom_grid]
    for gy in range(1, grid_h - 1):
        for gx in range(1, grid_w - 1):
            if dom_grid[gy][gx] == -1:
                continue
            cnt = defaultdict(int)
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    v = dom_grid[gy + dy][gx + dx]
                    if v != -1:
                        cnt[v] += 1
            tv, tc = max(cnt.items(), key=lambda kv: kv[1])
            if tc >= 6:
                dom_smooth[gy][gx] = tv

    he_full = Image.open(hires_png).convert("RGB")
    hw, hh = he_full.size
    hx0 = xmin - ox / sc
    hy0 = ymin - oy / sc
    hx1 = xmin + (grid_w - ox) / sc
    hy1 = ymin + (grid_h - oy) / sc

    crop_w = int(round(hx1 - hx0))
    crop_h = int(round(hy1 - hy0))
    bg_rgb = he_full.getpixel((12, 12))
    he_crop = Image.new("RGB", (max(1, crop_w), max(1, crop_h)), bg_rgb)
    sx0 = max(0, int(round(hx0)))
    sy0 = max(0, int(round(hy0)))
    sx1 = min(hw, int(round(hx1)))
    sy1 = min(hh, int(round(hy1)))
    he_crop.paste(he_full.crop((sx0, sy0, sx1, sy1)), (sx0 - int(round(hx0)), sy0 - int(round(hy0))))
    he_grid_rgb = he_crop.resize((grid_w, grid_h), Image.Resampling.LANCZOS)
    he_dark_grid = invert_he_darkfield(he_grid_rgb)

    im_dom = Image.new("RGBA", (grid_w, grid_h), (255, 255, 255, 0))
    px_dom = im_dom.load()
    im_dark_masked = Image.new("RGBA", (grid_w, grid_h), (11, 13, 20, 255))
    px_dm = im_dark_masked.load()
    px_hd = he_dark_grid.load()
    im_ol_dark = Image.new("RGBA", (grid_w, grid_h), (255, 255, 255, 0))
    px_old = im_ol_dark.load()

    for gy in range(1, grid_h - 1):
        for gx in range(1, grid_w - 1):
            d = dom_smooth[gy][gx]
            if d == -1:
                r, g, b, _ = px_hd[gx, gy]
                px_dm[gx, gy] = (int(11 + (r - 11) * 0.30), int(13 + (g - 13) * 0.30), int(20 + (b - 20) * 0.30), 255)
                continue
            px_dm[gx, gy] = px_hd[gx, gy]

            nb4 = (dom_smooth[gy - 1][gx], dom_smooth[gy + 1][gx], dom_smooth[gy][gx - 1], dom_smooth[gy][gx + 1])
            nb8 = [dom_smooth[gy + dy][gx + dx] for dy in (-1, 0, 1) for dx in (-1, 0, 1) if not (dx == 0 and dy == 0)]
            is_outer = (-1 in nb4)
            is_inner = any(v != d and v != -1 for v in nb4)
            is_edge8 = any(v != d for v in nb8)

            if is_outer:
                px_dom[gx, gy] = (55, 65, 81, 255)
            elif is_inner:
                px_dom[gx, gy] = (71, 85, 105, 195)
            else:
                if d >= 100:
                    r, g, b = ANT_PALETTE[(d - 100) % len(ANT_PALETTE)]
                else:
                    r, g, b = DOMAIN_PALETTE[d % len(DOMAIN_PALETTE)]
                px_dom[gx, gy] = (r, g, b, 232)

            if d in dual_hi and is_edge8:
                px_old[gx, gy] = (192, 132, 252, 255)
            elif d in st6_hi and is_edge8:
                px_old[gx, gy] = (255, 92, 102, 255)
            elif d in slc_hi and is_edge8:
                px_old[gx, gy] = (78, 172, 255, 255)
            elif is_outer:
                px_old[gx, gy] = (176, 190, 212, 200)
            elif is_inner:
                px_old[gx, gy] = (148, 163, 196, 80)

    comp_dark = Image.alpha_composite(im_dark_masked, im_ol_dark)

    def compute_smooth_field(val_idx: int, sigma_mult: float):
        g_num = [[0.0] * grid_w for _ in range(grid_h)]
        g_den = [[0.0] * grid_w for _ in range(grid_h)]
        for p in pts:
            ix = max(0, min(grid_w - 1, int(round(p[0]))))
            iy = max(0, min(grid_h - 1, int(round(p[1]))))
            g_num[iy][ix] += float(p[val_idx])
            g_den[iy][ix] += 1.0
        rb = max(3.2, spot_step * sigma_mult)
        bn = blur_2d(g_num, rb)
        bd = blur_2d(g_den, rb)
        sg = [[0.0] * grid_w for _ in range(grid_h)]
        vals = []
        for gy in range(grid_h):
            for gx in range(grid_w):
                if dom_smooth[gy][gx] != -1 and bd[gy][gx] > 1e-6:
                    v = bn[gy][gx] / bd[gy][gx]
                    sg[gy][gx] = v
                    vals.append(v)
        return sg, vals

    sg_slc, vals_slc = compute_smooth_field(3, 2.5)
    sg_st6, vals_st6 = compute_smooth_field(4, 2.8)
    centroids = {d: (sum(p[0] for p in pl) / len(pl), sum(p[1] for p in pl) / len(pl)) for d, pl in dom_pts.items()}

    return {
        "he_full": he_full,
        "hx0": hx0, "hy0": hy0, "sc": sc, "ox": ox, "oy": oy, "xmin": xmin, "ymin": ymin,
        "dom_smooth": dom_smooth,
        "im_dom": im_dom, "im_ol_dark": im_ol_dark, "comp_dark": comp_dark,
        "sg_slc": sg_slc, "vals_slc": vals_slc,
        "sg_st6": sg_st6, "vals_st6": vals_st6,
        "pts": pts, "centroids": centroids,
        "grid_w": grid_w, "grid_h": grid_h, "spot_step": spot_step,
        "slc_hi": slc_hi, "st6_hi": st6_hi, "dual_hi": dual_hi,
    }


def colorize_smooth(sec: dict, sg, vmin: float, vmax: float, stops: list,
                    hi_set: set[int], hi_rgb: tuple[int, int, int]) -> Image.Image:
    gw, gh = sec["grid_w"], sec["grid_h"]
    dom_smooth = sec["dom_smooth"]
    im = Image.new("RGBA", (gw, gh), (255, 255, 255, 0))
    px = im.load()
    lvl = [[-1] * gw for _ in range(gh)]
    for gy in range(gh):
        for gx in range(gw):
            if dom_smooth[gy][gx] == -1:
                continue
            t = max(0.0, min(1.0, (sg[gy][gx] - vmin) / max(1e-6, vmax - vmin)))
            lvl[gy][gx] = min(5, int(t * 5.0))
            r, g, b = interp_rgb(t, stops)
            px[gx, gy] = (r, g, b, 255)
    for gy in range(1, gh - 1):
        for gx in range(1, gw - 1):
            d = dom_smooth[gy][gx]
            if d == -1:
                continue
            nb = (dom_smooth[gy - 1][gx], dom_smooth[gy + 1][gx], dom_smooth[gy][gx - 1], dom_smooth[gy][gx + 1])
            if -1 in nb:
                px[gx, gy] = (55, 65, 81, 255)
            else:
                lv = lvl[gy][gx]
                if any(v > lv and v != -1 for v in (lvl[gy - 1][gx], lvl[gy + 1][gx], lvl[gy][gx - 1], lvl[gy][gx + 1])):
                    r, g, b, _ = px[gx, gy]
                    px[gx, gy] = (int(r * 0.72), int(g * 0.72), int(b * 0.72), 255)
                if d in hi_set and any(v != d for v in nb) and ((gx + gy) // 3) % 2 == 0:
                    px[gx, gy] = (hi_rgb[0], hi_rgb[1], hi_rgb[2], 255)
    return im


def render_real_he_zoom(sec: dict, cx_g: float, cy_g: float, half_w: float, half_h: float):
    gw, gh = sec["grid_w"], sec["grid_h"]
    x1 = max(2.0, min(gw - 2 * half_w - 2.0, cx_g - half_w))
    y1 = max(2.0, min(gh - 2 * half_h - 2.0, cy_g - half_h))
    x2 = min(gw - 2.0, x1 + 2 * half_w)
    y2 = min(gh - 2.0, y1 + 2 * half_h)

    hx1 = sec["hx0"] + x1 / sec["sc"]
    hy1 = sec["hy0"] + y1 / sec["sc"]
    hx2 = sec["hx0"] + x2 / sec["sc"]
    hy2 = sec["hy0"] + y2 / sec["sc"]

    he_full = sec["he_full"]
    hw, hh = he_full.size
    ix1, iy1 = max(0, int(round(hx1))), max(0, int(round(hy1)))
    ix2, iy2 = min(hw, int(round(hx2))), min(hh, int(round(hy2)))

    out_w = 360
    out_h = int(round(out_w * (y2 - y1) / max(1e-6, x2 - x1)))
    he_sub = he_full.crop((ix1, iy1, ix2, iy2)).resize((out_w, out_h), Image.Resampling.LANCZOS)
    bg_dark = invert_he_darkfield(he_sub)

    ol_sub = sec["im_ol_dark"].crop((int(round(x1)), int(round(y1)), int(round(x2)), int(round(y2)))).resize(
        (out_w, out_h), Image.Resampling.NEAREST
    )

    spot_ov = Image.new("RGBA", (out_w, out_h), (0, 0, 0, 0))
    dr = ImageDraw.Draw(spot_ov)
    sx = out_w / max(1e-6, x2 - x1)
    sy = out_h / max(1e-6, y2 - y1)
    r_sp = max(2.5, sec["spot_step"] * sx * 0.30)

    for px_g, py_g, _, v_slc, v_st6, _, _ in sec["pts"]:
        if not (x1 <= px_g <= x2 and y1 <= py_g <= y2):
            continue
        ix = (px_g - x1) * sx
        iy = (py_g - y1) * sy
        if v_slc > 0.001 and v_st6 > 0.001:
            dr.ellipse((ix - r_sp * 1.1, iy - r_sp * 1.1, ix + r_sp * 1.1, iy + r_sp * 1.1), fill=(210, 130, 255, 225))
        elif v_st6 > 0.001:
            dr.ellipse((ix - r_sp, iy - r_sp, ix + r_sp, iy + r_sp), fill=(255, 102, 108, 225))
        elif v_slc > 0.001:
            dr.ellipse((ix - r_sp * 0.9, iy - r_sp * 0.9, ix + r_sp * 0.9, iy + r_sp * 0.9), fill=(78, 178, 255, 195))

    final_im = Image.alpha_composite(Image.alpha_composite(bg_dark, spot_ov), ol_sub)
    return img_to_data_uri(final_im), (x1, y1, x2, y2)


def build_svg() -> str:
    ant_rows  = read_csv(ANT_CSV)
    pos_rows  = read_csv(POS_CSV)
    cor_rows  = read_csv(COR_CSV)
    stat_rows = read_csv(STAT_CSV)

    ant_xs = [float(r["x_img"]) for r in ant_rows]
    ant_ys = [float(r["y_img"]) for r in ant_rows]
    pos_xs = [float(r["x_img"]) for r in pos_rows]
    ant_ymin, ant_ymax = min(ant_ys) - 20.0, max(ant_ys) + 20.0
    pos_ymin, pos_ymax = ant_ymin - 74.0, ant_ymax - 74.0

    ant_slc_hi, ant_st6_hi, ant_dual = {111}, {105, 110}, {106}
    pos_slc_hi, pos_st6_hi, pos_dual = {7, 6}, {9, 1, 10}, set()
    cor_slc_hi, cor_st6_hi, cor_dual = {5, 2, 8}, {0, 6}, set()

    ant_s = build_independent_slice(
        ant_rows, HIRES_DIR / "Sagittal_Anterior_tissue_hires_image.png",
        grid_w=240, grid_h=238, slc_hi=ant_slc_hi, st6_hi=ant_st6_hi, dual_hi=ant_dual,
        dom_offset=100, bbox_override=(min(ant_xs), max(ant_xs), ant_ymin, ant_ymax),
    )
    pos_s = build_independent_slice(
        pos_rows, HIRES_DIR / "Sagittal_Posterior_tissue_hires_image.png",
        grid_w=254, grid_h=238, slc_hi=pos_slc_hi, st6_hi=pos_st6_hi, dual_hi=pos_dual,
        dom_offset=0, bbox_override=(min(pos_xs), max(pos_xs), pos_ymin, pos_ymax),
    )
    cor_s = build_independent_slice(
        cor_rows, HIRES_DIR / "Adult_Coronal_tissue_hires_image.png",
        grid_w=192, grid_h=238, slc_hi=cor_slc_hi, st6_hi=cor_st6_hi, dual_hi=cor_dual,
        dom_offset=0,
    )

    all_slc = sorted(ant_s["vals_slc"] + pos_s["vals_slc"] + cor_s["vals_slc"])
    all_st6 = sorted(ant_s["vals_st6"] + pos_s["vals_st6"] + cor_s["vals_st6"])
    slc_vmin, slc_vmax = all_slc[int(len(all_slc) * 0.05)], all_slc[int(len(all_slc) * 0.96)]
    st6_vmin, st6_vmax = all_st6[int(len(all_st6) * 0.05)], all_st6[int(len(all_st6) * 0.96)]

    ant_slc_uri = img_to_data_uri(colorize_smooth(ant_s, ant_s["sg_slc"], slc_vmin, slc_vmax, STOPS_SLC, ant_slc_hi, (15, 23, 42)))
    pos_slc_uri = img_to_data_uri(colorize_smooth(pos_s, pos_s["sg_slc"], slc_vmin, slc_vmax, STOPS_SLC, pos_slc_hi, (15, 23, 42)))
    cor_slc_uri = img_to_data_uri(colorize_smooth(cor_s, cor_s["sg_slc"], slc_vmin, slc_vmax, STOPS_SLC, cor_slc_hi, (15, 23, 42)))

    ant_st6_uri = img_to_data_uri(colorize_smooth(ant_s, ant_s["sg_st6"], st6_vmin, st6_vmax, STOPS_ST6, ant_st6_hi, (127, 29, 29)))
    pos_st6_uri = img_to_data_uri(colorize_smooth(pos_s, pos_s["sg_st6"], st6_vmin, st6_vmax, STOPS_ST6, pos_st6_hi, (127, 29, 29)))
    cor_st6_uri = img_to_data_uri(colorize_smooth(cor_s, cor_s["sg_st6"], st6_vmin, st6_vmax, STOPS_ST6, cor_st6_hi, (127, 29, 29)))

    c_d9, c_d7 = pos_s["centroids"][9], pos_s["centroids"][7]
    c_c0, c_c5 = cor_s["centroids"][0], cor_s["centroids"][5]
    z_s1, b_s1 = render_real_he_zoom(pos_s, max(62.0, c_d9[0] + 14.0), c_d9[1] + 4.0, 50.0, 36.0)
    z_s2, b_s2 = render_real_he_zoom(pos_s, max(66.0, c_d7[0] + 10.0), c_d7[1] - 4.0, 54.0, 36.0)
    z_s3, b_s3 = render_real_he_zoom(cor_s, c_c0[0], c_c0[1], 44.0, 32.0)
    z_s4, b_s4 = render_real_he_zoom(cor_s, c_c5[0], c_c5[1], 46.0, 34.0)

    W, H = 1520, 876
    parts: list[str] = []
    parts.append(f'''<svg id="fig6-spatial-v4-svg" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">
<defs>
  <style>
    text {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; }}
    .ptag {{ font-size: 17px; font-weight: 800; fill: #0F172A; }}
    .ptitle {{ font-size: 13.0px; font-weight: 700; fill: #0F172A; }}
    .psub {{ font-size: 9.6px; fill: #4B5563; }}
    .gene-it {{ font-style: italic; }}
    .note {{ font-size: 8.8px; fill: #4B5563; }}
  </style>
  <linearGradient id="g-slc" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0%" stop-color="#FAF8F2"/><stop offset="32%" stop-color="#BAD6EC"/>
    <stop offset="68%" stop-color="#4078B8"/><stop offset="100%" stop-color="#143266"/>
  </linearGradient>
  <linearGradient id="g-st6" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0%" stop-color="#FAF8F2"/><stop offset="32%" stop-color="#F4C6B8"/>
    <stop offset="68%" stop-color="#CC5C56"/><stop offset="100%" stop-color="#881C24"/>
  </linearGradient>
</defs>
<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>''')

    parts.append('<text x="24" y="26" class="ptag">I</text>')
    parts.append('<text x="40" y="26" class="ptitle">Normal mouse brain spatial reference (10x Visium): SpaGCN domains, real H&amp;E zoom insets &amp; density contours</text>')
    parts.append('<text x="40" y="41" class="psub">Mapping central migraine-relay nuclei (thalamus, hypothalamus, cortex &amp; meninges; non-migraine reference: Sag. Ant 2,695 + Post 3,355; Coronal 2,702 spots)</text>')

    # Tier 1: SpaGCN Anatomical Domains
    t1_y, t1_h, t1_aw, t1_pw, t1_gap, t1_ax, t1_cx, t1_cw = 72.0, 244.0, 246.0, 260.0, 6.0, 46.0, 726.0, 198.0
    t1_px = t1_ax + t1_aw + t1_gap
    parts.append('<text x="34" y="62" font-size="9.8" font-weight="700" fill="#0F172A">1. SpaGCN Anatomical Domains — Sagittal Anterior (k = 12) | Posterior (k = 12)</text>')
    parts.append(f'<text x="{t1_cx+t1_cw/2:.1f}" y="62" text-anchor="middle" font-size="9.8" font-weight="700" fill="#0F172A">Coronal Hemisection (k = 10; marker-annotated)</text>')
    parts.append(f'<image x="{t1_ax:.1f}" y="{t1_y:.1f}" width="{t1_aw:.1f}" height="{t1_h:.1f}" href="{img_to_data_uri(ant_s["im_dom"])}"/>')
    parts.append(f'<image x="{t1_px:.1f}" y="{t1_y:.1f}" width="{t1_pw:.1f}" height="{t1_h:.1f}" href="{img_to_data_uri(pos_s["im_dom"])}"/>')
    seam_mid = t1_ax + t1_aw + t1_gap / 2.0
    parts.append(f'<line x1="{seam_mid:.1f}" y1="{t1_y+6:.1f}" x2="{seam_mid:.1f}" y2="{t1_y+t1_h-6:.1f}" stroke="#64748B" stroke-width="0.9" stroke-dasharray="3,3"/>')
    parts.append(f'<text x="{seam_mid-6:.1f}" y="{t1_y+5:.1f}" text-anchor="end" font-size="7.8" font-weight="700" fill="#475569">← Anterior</text>')
    parts.append(f'<text x="{seam_mid+6:.1f}" y="{t1_y+5:.1f}" text-anchor="start" font-size="7.8" font-weight="700" fill="#475569">Posterior →</text>')

    for sec_o, x0_o, w_o, lbl_map in [
        (ant_s, t1_ax, t1_aw, {106: ("A6 Olfactory", 0, -2), 101: ("Frontal Ctx", 4, -4), 102: ("Striatum", 0, 2), 105: ("A5 Mening.", -6, 0), 111: ("A11", 0, 2)}),
        (pos_s, t1_px, t1_pw, {3: ("D3 Cortex", 0, -2), 9: ("D9 Thalamus", 4, 2), 1: ("D1 Mening.", 2, 0), 10: ("D10 Hippo. CA", 2, 4), 7: ("D7 Hypothal.", 4, 2), 6: ("D6 Cerebellum", 4, -4)}),
    ]:
        rx_o, ry_o = w_o / sec_o["grid_w"], t1_h / sec_o["grid_h"]
        for d, (lbl, dx, dy) in lbl_map.items():
            if d in sec_o["centroids"]:
                gx, gy = sec_o["centroids"][d]
                px, py = x0_o + gx * rx_o + dx, t1_y + gy * ry_o + dy
                parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="8.0" font-weight="700" stroke="#FFFFFF" stroke-width="2.8" stroke-linejoin="round">{esc(lbl)}</text>')
                parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="8.0" font-weight="700" fill="#0F172A">{esc(lbl)}</text>')

    parts.append(f'<image x="{t1_cx:.1f}" y="{t1_y:.1f}" width="{t1_cw:.1f}" height="{t1_h:.1f}" href="{img_to_data_uri(cor_s["im_dom"])}"/>')
    cor_lbls = {
        3: ("D3 L2/3 Ctx", 14, -10), 0: ("D0 Deep Ctx", 22, -2), 9: ("D9 CA", -8, -4),
        6: ("D6 Thal.", -10, 4), 5: ("D5 WM/Oligo", 8, 2), 2: ("D2 Mid/Thal", -12, 2),
        8: ("D8 Striat.", 16, 4), 7: ("D7 Hypothal.", -4, 4),
    }
    rx_c, ry_c = t1_cw / cor_s["grid_w"], t1_h / cor_s["grid_h"]
    for d, (lbl, dx, dy) in cor_lbls.items():
        if d in cor_s["centroids"]:
            gx, gy = cor_s["centroids"][d]
            px, py = t1_cx + gx * rx_c + dx, t1_y + gy * ry_c + dy
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.7" font-weight="700" stroke="#FFFFFF" stroke-width="2.6" stroke-linejoin="round">{esc(lbl)}</text>')
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.7" font-weight="700" fill="#0F172A">{esc(lbl)}</text>')

    # Tier 2: Real H&E Dark-Field + Outlines + S1-S4 Zooms
    parts.append('<line x1="28" y1="322" x2="1058" y2="322" stroke="#E5E7EB" stroke-width="0.8"/>')
    parts.append('<text x="34" y="338" font-size="9.8" font-weight="700" fill="#0F172A">2. Real 10x H&amp;E Histology (Contrast-Inverted Dark-Field) + Hollow SpaGCN Outlines &amp; 3× ROI Insets (S1–S4)</text>')

    y2_top, h2_blk = 348.0, 236.0
    dmx, dmy, dmw, dmh = 28.0, y2_top, 468.0, h2_blk
    parts.append(f'<rect x="{dmx}" y="{dmy}" width="{dmw}" height="{dmh}" fill="#0B0D14" stroke="#1E293B" stroke-width="1.3"/>')
    s_im_h = 196.0
    s_aw = s_im_h * (ant_s["grid_w"] / ant_s["grid_h"])
    s_pw = s_im_h * (pos_s["grid_w"] / pos_s["grid_h"])
    s_gap = 4.0
    s_x0 = dmx + (dmw - (s_aw + s_gap + s_pw)) / 2.0
    s_y0 = dmy + 20.0
    s_px0 = s_x0 + s_aw + s_gap
    parts.append(f'<image x="{s_x0:.1f}" y="{s_y0:.1f}" width="{s_aw:.1f}" height="{s_im_h:.1f}" href="{img_to_data_uri(ant_s["comp_dark"])}"/>')
    parts.append(f'<image x="{s_px0:.1f}" y="{s_y0:.1f}" width="{s_pw:.1f}" height="{s_im_h:.1f}" href="{img_to_data_uri(pos_s["comp_dark"])}"/>')
    parts.append(f'<line x1="{s_x0+s_aw+s_gap/2:.1f}" y1="{s_y0+4:.1f}" x2="{s_x0+s_aw+s_gap/2:.1f}" y2="{s_y0+s_im_h-4:.1f}" stroke="#64748B" stroke-width="0.7" stroke-dasharray="2,2"/>')
    parts.append(f'<text x="{dmx+10}" y="{dmy+14}" font-size="8.6" font-weight="700" fill="#F8FAFC">Real H&amp;E Dark-Field — Sagittal Ant | Post (6,050 spots)</text>')
    parts.append(f'<line x1="{dmx+10}" y1="{dmy+dmh-9}" x2="{dmx+28}" y2="{dmy+dmh-9}" stroke="#4EACFF" stroke-width="2.1"/><text x="{dmx+33}" y="{dmy+dmh-6.5}" font-size="7.5" fill="#E2E8F0">Slc25a38-biased</text>')
    parts.append(f'<line x1="{dmx+134}" y1="{dmy+dmh-9}" x2="{dmx+152}" y2="{dmy+dmh-9}" stroke="#FF5C66" stroke-width="2.1"/><text x="{dmx+157}" y="{dmy+dmh-6.5}" font-size="7.5" fill="#E2E8F0">Stat6-biased</text>')
    parts.append(f'<line x1="{dmx+242}" y1="{dmy+dmh-9}" x2="{dmx+260}" y2="{dmy+dmh-9}" stroke="#C084FC" stroke-width="2.1"/><text x="{dmx+265}" y="{dmy+dmh-6.5}" font-size="7.5" fill="#E2E8F0">Dual (A6 Olf.)</text>')

    ix_s, iw_s, ih_s = 514.0, 178.0, 113.0
    sc_px, sc_py = s_pw / pos_s["grid_w"], s_im_h / pos_s["grid_h"]
    for box_g, uri, tag, title, col_b, iy in [
        (b_s1, z_s1, "S1", "S1: D9 Thalamus (Stat6 1.54×, P=0.015)", "#FF5C66", y2_top),
        (b_s2, z_s2, "S2", "S2: D7 Hypothal. (Slc 1.15×, FDR=6e-12)", "#4EACFF", y2_top + 123.0),
    ]:
        bx1, by1 = s_px0 + box_g[0] * sc_px, s_y0 + box_g[1] * sc_py
        bx2, by2 = s_px0 + box_g[2] * sc_px, s_y0 + box_g[3] * sc_py
        parts.append(f'<rect x="{bx1:.1f}" y="{by1:.1f}" width="{bx2-bx1:.1f}" height="{by2-by1:.1f}" fill="none" stroke="{col_b}" stroke-width="1.5" stroke-dasharray="3,2"/>')
        parts.append(f'<circle cx="{bx1:.1f}" cy="{by1:.1f}" r="6.8" fill="{col_b}"/><text x="{bx1:.1f}" y="{by1+2.5:.1f}" text-anchor="middle" font-size="6.8" font-weight="800" fill="#FFFFFF">{tag}</text>')
        parts.append(f'<line x1="{bx2:.1f}" y1="{(by1+by2)/2:.1f}" x2="{ix_s:.1f}" y2="{iy+ih_s/2:.1f}" stroke="{col_b}" stroke-width="1.05" stroke-dasharray="4,3"/>')
        parts.append(f'<rect x="{ix_s:.1f}" y="{iy:.1f}" width="{iw_s:.1f}" height="{ih_s:.1f}" fill="#0B0D14" stroke="{col_b}" stroke-width="1.4"/>')
        parts.append(f'<image x="{ix_s+1:.1f}" y="{iy+1:.1f}" width="{iw_s-2:.1f}" height="{ih_s-2:.1f}" href="{uri}" preserveAspectRatio="xMidYMid slice"/>')
        parts.append(f'<rect x="{ix_s+1:.1f}" y="{iy+ih_s-17:.1f}" width="{iw_s-2:.1f}" height="16" fill="#0B0D14" fill-opacity="0.88"/>')
        parts.append(f'<text x="{ix_s+5:.1f}" y="{iy+ih_s-5.5:.1f}" font-size="7.2" font-weight="700" fill="{col_b}">{esc(title)}</text>')

    cmx, cmy, cmw, cmh = 706.0, y2_top, 160.0, h2_blk
    parts.append(f'<rect x="{cmx}" y="{cmy}" width="{cmw}" height="{cmh}" fill="#0B0D14" stroke="#1E293B" stroke-width="1.3"/>')
    c_im_h = 194.0
    c_im_w = c_im_h * (cor_s["grid_w"] / cor_s["grid_h"])
    c_x0, c_y0 = cmx + (cmw - c_im_w) / 2.0, cmy + 20.0
    parts.append(f'<image x="{c_x0:.1f}" y="{c_y0:.1f}" width="{c_im_w:.1f}" height="{c_im_h:.1f}" href="{img_to_data_uri(cor_s["comp_dark"])}"/>')
    parts.append(f'<text x="{cmx+cmw/2:.1f}" y="{cmy+14}" text-anchor="middle" font-size="8.4" font-weight="700" fill="#F8FAFC">Coronal H&amp;E (2,702)</text>')
    parts.append(f'<text x="{cmx+cmw/2:.1f}" y="{cmy+cmh-6.5}" text-anchor="middle" font-size="7.3" font-weight="700" fill="#93C5FD">D5 WM 1.91× <tspan fill="#94A3B8">|</tspan> <tspan fill="#FCA5A5">D0 Ctx 1.72×</tspan></text>')

    ix_c, iw_c, ih_c = 882.0, 176.0, 113.0
    sc_cx, sc_cy = c_im_w / cor_s["grid_w"], c_im_h / cor_s["grid_h"]
    for box_g, uri, tag, title, col_b, iy in [
        (b_s3, z_s3, "S3", "S3: Cor. D0 Ctx (Stat6 1.72×, FDR=8e-12)", "#FF5C66", y2_top),
        (b_s4, z_s4, "S4", "S4: Cor. D5 WM (Slc 1.91×, FDR=2e-14)", "#4EACFF", y2_top + 123.0),
    ]:
        bx1, by1 = c_x0 + box_g[0] * sc_cx, c_y0 + box_g[1] * sc_cy
        bx2, by2 = c_x0 + box_g[2] * sc_cx, c_y0 + box_g[3] * sc_cy
        parts.append(f'<rect x="{bx1:.1f}" y="{by1:.1f}" width="{bx2-bx1:.1f}" height="{by2-by1:.1f}" fill="none" stroke="{col_b}" stroke-width="1.5" stroke-dasharray="3,2"/>')
        parts.append(f'<circle cx="{bx1:.1f}" cy="{by1:.1f}" r="6.8" fill="{col_b}"/><text x="{bx1:.1f}" y="{by1+2.5:.1f}" text-anchor="middle" font-size="6.8" font-weight="800" fill="#FFFFFF">{tag}</text>')
        parts.append(f'<line x1="{bx2:.1f}" y1="{(by1+by2)/2:.1f}" x2="{ix_c:.1f}" y2="{iy+ih_c/2:.1f}" stroke="{col_b}" stroke-width="1.05" stroke-dasharray="4,3"/>')
        parts.append(f'<rect x="{ix_c:.1f}" y="{iy:.1f}" width="{iw_c:.1f}" height="{ih_c:.1f}" fill="#0B0D14" stroke="{col_b}" stroke-width="1.4"/>')
        parts.append(f'<image x="{ix_c+1:.1f}" y="{iy+1:.1f}" width="{iw_c-2:.1f}" height="{ih_c-2:.1f}" href="{uri}" preserveAspectRatio="xMidYMid slice"/>')
        parts.append(f'<rect x="{ix_c+1:.1f}" y="{iy+ih_c-17:.1f}" width="{iw_c-2:.1f}" height="16" fill="#0B0D14" fill-opacity="0.88"/>')
        parts.append(f'<text x="{ix_c+5:.1f}" y="{iy+ih_c-5.5:.1f}" font-size="7.1" font-weight="700" fill="{col_b}">{esc(title)}</text>')

    # Tier 3: Independent 2D Gaussian Contours
    parts.append('<line x1="28" y1="598" x2="1058" y2="598" stroke="#E5E7EB" stroke-width="0.8"/>')
    parts.append('<text x="34" y="614" font-size="9.8" font-weight="700" fill="#0F172A">3. Slice-Independent 2D Gaussian Density Contours (zero cross-seam smoothing; absolute smoothed log1p scales in Panel J)</text>')
    y3_im, h3_im, g3 = 644.0, 184.0, 4.0
    aw3 = h3_im * (ant_s["grid_w"] / ant_s["grid_h"])
    pw3 = h3_im * (pos_s["grid_w"] / pos_s["grid_h"])
    cw3 = h3_im * (cor_s["grid_w"] / cor_s["grid_h"]) * 0.86
    ch3 = h3_im * 0.86

    slc_sag_pct = 100.0 * sum(1 for r in ant_rows + pos_rows if float(r["Slc25a38_log1p"]) > 0) / (len(ant_rows) + len(pos_rows))
    st6_sag_pct = 100.0 * sum(1 for r in ant_rows + pos_rows if float(r["Stat6_log1p"]) > 0) / (len(ant_rows) + len(pos_rows))
    slc_cor_pct = 100.0 * sum(1 for r in cor_rows if float(r["Slc25a38_log1p"]) > 0) / len(cor_rows)
    st6_cor_pct = 100.0 * sum(1 for r in cor_rows if float(r["Stat6_log1p"]) > 0) / len(cor_rows)
    parts.append('<line x1="540" y1="628" x2="540" y2="834" stroke="#E5E7EB" stroke-width="0.9" stroke-dasharray="3,3"/>')

    lx_a = 28.0; lx_p = lx_a + aw3 + g3; lx_c = 406.0
    parts.append(f'<text x="278" y="{y3_im-9:.1f}" text-anchor="middle" font-size="9.8" font-weight="700" fill="#1E3A5F"><tspan class="gene-it">Slc25a38</tspan> <tspan font-weight="400" font-size="8.4" fill="#475569">(Sag. {slc_sag_pct:.1f}% | Cor. {slc_cor_pct:.1f}% spots; log1p {slc_vmin:.2f}–{slc_vmax:.2f})</tspan></text>')
    parts.append(f'<image x="{lx_a:.1f}" y="{y3_im:.1f}" width="{aw3:.1f}" height="{h3_im:.1f}" href="{ant_slc_uri}"/>')
    parts.append(f'<image x="{lx_p:.1f}" y="{y3_im:.1f}" width="{pw3:.1f}" height="{h3_im:.1f}" href="{pos_slc_uri}"/>')
    parts.append(f'<image x="{lx_c:.1f}" y="{y3_im+12:.1f}" width="{cw3:.1f}" height="{ch3:.1f}" href="{cor_slc_uri}"/>')
    for sec_o, x0_o, y0_o, w_o, h_o, lmap in [
        (ant_s, lx_a, y3_im, aw3, h3_im, {106: ("A6 Olf.", 0, 2), 111: ("A11", 0, 2)}),
        (pos_s, lx_p, y3_im, pw3, h3_im, {7: ("D7 Hypothal.", 4, 2), 6: ("D6 Cereb.", 2, -2)}),
        (cor_s, lx_c, y3_im + 12, cw3, ch3, {5: ("D5 WM", 2, 2), 2: ("D2", -4, 2), 8: ("D8", 4, 2)}),
    ]:
        for d, (lbl, dx, dy) in lmap.items():
            gx, gy = sec_o["centroids"][d]
            px, py = x0_o + gx * (w_o / sec_o["grid_w"]) + dx, y0_o + gy * (h_o / sec_o["grid_h"]) + dy
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.4" font-weight="700" stroke="#FFFFFF" stroke-width="2.5">{esc(lbl)}</text>')
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.4" font-weight="700" fill="#0F172A">{esc(lbl)}</text>')

    rx_a = 552.0; rx_p = rx_a + aw3 + g3; rx_c = 930.0
    parts.append(f'<text x="802" y="{y3_im-9:.1f}" text-anchor="middle" font-size="9.8" font-weight="700" fill="#881C24"><tspan class="gene-it">Stat6</tspan> <tspan font-weight="400" font-size="8.4" fill="#475569">(Sag. {st6_sag_pct:.1f}% | Cor. {st6_cor_pct:.1f}% spots; log1p {st6_vmin:.2f}–{st6_vmax:.2f})</tspan></text>')
    parts.append(f'<image x="{rx_a:.1f}" y="{y3_im:.1f}" width="{aw3:.1f}" height="{h3_im:.1f}" href="{ant_st6_uri}"/>')
    parts.append(f'<image x="{rx_p:.1f}" y="{y3_im:.1f}" width="{pw3:.1f}" height="{h3_im:.1f}" href="{pos_st6_uri}"/>')
    parts.append(f'<image x="{rx_c:.1f}" y="{y3_im+12:.1f}" width="{cw3:.1f}" height="{ch3:.1f}" href="{cor_st6_uri}"/>')
    for sec_o, x0_o, y0_o, w_o, h_o, lmap in [
        (ant_s, rx_a, y3_im, aw3, h3_im, {105: ("A5 Mening.", -2, 0), 106: ("A6 Olf.", 0, 2)}),
        (pos_s, rx_p, y3_im, pw3, h3_im, {9: ("D9 Thal.", 4, 2), 1: ("D1 Mening.", 2, 2), 10: ("D10 CA", 2, 3)}),
        (cor_s, rx_c, y3_im + 12, cw3, ch3, {0: ("D0 Ctx", 4, 2), 6: ("D6 Thal.", -4, 2)}),
    ]:
        for d, (lbl, dx, dy) in lmap.items():
            gx, gy = sec_o["centroids"][d]
            px, py = x0_o + gx * (w_o / sec_o["grid_w"]) + dx, y0_o + gy * (h_o / sec_o["grid_h"]) + dy
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.4" font-weight="700" stroke="#FFFFFF" stroke-width="2.5">{esc(lbl)}</text>')
            parts.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="7.4" font-weight="700" fill="#7F1D1D">{esc(lbl)}</text>')

    # Panel J: Quadrant + 3-Slice Breakdown + Real Scales
    parts.append('<line x1="1070" y1="52" x2="1070" y2="844" stroke="#E5E7EB" stroke-width="0.9"/>')
    c3_x0 = 1086
    parts.append('<g id="panel-J">')
    parts.append(f'<text x="{c3_x0}" y="26" class="ptag">J</text>')
    parts.append(f'<text x="{c3_x0+18}" y="26" class="ptitle">Spatial enrichment &amp; detection summary</text>')
    parts.append(f'<text x="{c3_x0+18}" y="41" class="psub">Sagittal Posterior 12 domains (Spearman ρ = −0.315, P = 0.32; spatial offset)</text>')

    qx0, qy0, qw, qh = 1136, 80, 360, 304
    q_xmin, q_xmax, q_ymin, q_ymax = 0.56, 1.30, 0.52, 1.66
    qx = lambda v: qx0 + (v - q_xmin) / (q_xmax - q_xmin) * qw
    qy = lambda v: qy0 + qh - (v - q_ymin) / (q_ymax - q_ymin) * qh

    parts.append(f'<text x="{qx0+qw/2:.1f}" y="{qy0-10}" text-anchor="middle" font-size="10.6" font-weight="700" fill="#0F172A">Domain Fold-Enrichment Quadrant</text>')
    parts.append(f'<rect x="{qx0}" y="{qy0}" width="{qw}" height="{qh}" fill="#FFFFFF" stroke="#111827" stroke-width="0.9"/>')
    x_one, y_one = qx(1.0), qy(1.0)
    parts.append(f'<rect x="{qx0+0.6}" y="{qy0+0.6}" width="{x_one-qx0-0.6:.1f}" height="{y_one-qy0-0.6:.1f}" fill="#FDF2F2" fill-opacity="0.55"/>')
    parts.append(f'<rect x="{x_one:.1f}" y="{y_one:.1f}" width="{qx0+qw-x_one-0.6:.1f}" height="{qy0+qh-y_one-0.6:.1f}" fill="#EFF6FC" fill-opacity="0.65"/>')
    parts.append(f'<line x1="{x_one:.1f}" y1="{qy0}" x2="{x_one:.1f}" y2="{qy0+qh}" stroke="#64748B" stroke-width="0.9" stroke-dasharray="4,3"/>')
    parts.append(f'<line x1="{qx0}" y1="{y_one:.1f}" x2="{qx0+qw}" y2="{y_one:.1f}" stroke="#64748B" stroke-width="0.9" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{qx0+qw-8}" y="{qy0+16}" text-anchor="end" font-size="9.0" font-weight="700" fill="#1E293B">Spearman ρ = −0.315</text>')
    parts.append(f'<text x="{qx0+qw-8}" y="{qy0+28}" text-anchor="end" font-size="8.4" fill="#475569">P = 0.32 (spatial offset)</text>')

    dom_short_q = {
        0: "D0 WM", 1: "D1 Meningeal (1.31×*)", 2: "D2 Axonal", 3: "D3 Cortex",
        4: "D4 Purkinje", 5: "D5 Hippo. np.", 6: "D6 Cereb. gr.", 7: "D7 Hypothal. (1.15×***)",
        8: "D8 DG", 9: "D9 Thalamus (1.54×*)", 10: "D10 Hippo. CA", 11: "D11 Choroid",
    }
    lbl_nudge_q = {
        9: (-12, 3, "end"), 1: (-14, -4, "end"), 10: (-12, 3, "end"), 7: (-8, -14, "middle"),
        6: (0, -13, "middle"), 5: (10, 12, "start"), 2: (10, 11, "start"), 0: (-12, -8, "end"),
        3: (-11, -9, "end"), 4: (-12, 3, "end"), 8: (-9, -4, "end"), 11: (9, 3, "start"),
    }
    for r in stat_rows:
        d = int(r["domain"]); ns = int(r["n_spots"])
        px, py = qx(float(r["Slc25a38_enrich_vs_global"])), qy(float(r["Stat6_enrich_vs_global"]))
        rad = max(4.0, math.sqrt(ns / 460.0) * 11.0)
        if d in (9, 1, 10): col, sc_c, hi = "#C95B5B", "#7F1D1D", True
        elif d in (7, 6): col, sc_c, hi = "#3B6EB5", "#1E3A5F", True
        else: col, sc_c, hi = "#CBD5E1", "#64748B", False
        parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{rad:.1f}" fill="{col}" fill-opacity="{0.88 if hi else 0.72}" stroke="{sc_c}" stroke-width="{1.2 if hi else 0.8}"/>')
        dx, dy, anc = lbl_nudge_q[d]
        parts.append(f'<text x="{px+dx:.1f}" y="{py+dy:.1f}" text-anchor="{anc}" font-size="{8.4 if hi else 7.4}" font-weight="{"700" if hi else "400"}" fill="{sc_c if hi else "#475569"}">{esc(dom_short_q[d])}</text>')

    for tk in (0.6, 0.8, 1.0, 1.2):
        tx = qx(tk)
        parts.append(f'<line x1="{tx:.1f}" y1="{qy0+qh}" x2="{tx:.1f}" y2="{qy0+qh+4}" stroke="#111827" stroke-width="0.9"/>')
        parts.append(f'<text x="{tx:.1f}" y="{qy0+qh+15}" text-anchor="middle" font-size="8.4" fill="#374151">{tk:.1f}×</text>')
    for tk in (0.6, 0.8, 1.0, 1.2, 1.4, 1.6):
        ty = qy(tk)
        parts.append(f'<line x1="{qx0-4}" y1="{ty:.1f}" x2="{qx0}" y2="{ty:.1f}" stroke="#111827" stroke-width="0.9"/>')
        parts.append(f'<text x="{qx0-8}" y="{ty+3.2:.1f}" text-anchor="end" font-size="8.4" fill="#374151">{tk:.1f}×</text>')
    parts.append(f'<text x="{qx0+qw/2:.1f}" y="{qy0+qh+29}" text-anchor="middle" font-size="9.2" font-weight="700" fill="#111827"><tspan class="gene-it">Slc25a38</tspan> fold-enrichment (Wilcoxon: *P&lt;0.05, ***FDR&lt;1e-10)</text>')
    parts.append(f'<text x="{qx0-36}" y="{qy0+qh/2:.1f}" transform="rotate(-90 {qx0-36},{qy0+qh/2:.1f})" text-anchor="middle" font-size="9.2" font-weight="700" fill="#111827"><tspan class="gene-it">Stat6</tspan> fold-enrichment (vs slice mean)</text>')

    by_bar = 446
    parts.append(f'<text x="{qx0}" y="{by_bar}" font-size="10.0" font-weight="700" fill="#0F172A">Spot Detection Breakdown Across All 3 Slices</text>')
    parts.append(f'<text x="{qx0}" y="{by_bar+13}" class="note">% of tissue spots: Slc25a38 only (blue), both+ (plum), Stat6 only (coral)</text>')

    def calc_brk(rows_l):
        n = len(rows_l)
        so = 100.0 * sum(1 for r in rows_l if float(r["Slc25a38_log1p"]) > 0 and float(r["Stat6_log1p"]) == 0) / n
        bo = 100.0 * sum(1 for r in rows_l if float(r["Slc25a38_log1p"]) > 0 and float(r["Stat6_log1p"]) > 0) / n
        to = 100.0 * sum(1 for r in rows_l if float(r["Slc25a38_log1p"]) == 0 and float(r["Stat6_log1p"]) > 0) / n
        return so, bo, to

    bx_s0, bw_s, max_s = 1146, 316.0, 55.0
    for bi, (lbl, (so, bo, to)) in enumerate([("Coronal", calc_brk(cor_rows)), ("Sag. Ant.", calc_brk(ant_rows)), ("Sag. Post.", calc_brk(pos_rows))]):
        ry = by_bar + 26 + bi * 28
        parts.append(f'<text x="{bx_s0-8}" y="{ry+12.5}" text-anchor="end" font-size="8.6" font-weight="700" fill="#1F2937">{lbl}</text>')
        w1, w2, w3 = (so / max_s) * bw_s, (bo / max_s) * bw_s, (to / max_s) * bw_s
        parts.append(f'<rect x="{bx_s0}" y="{ry}" width="{w1:.1f}" height="17" fill="#3B6EB5"/><text x="{bx_s0+w1/2:.1f}" y="{ry+12}" text-anchor="middle" font-size="7.6" font-weight="700" fill="#FFFFFF">{so:.1f}%</text>')
        parts.append(f'<rect x="{bx_s0+w1:.1f}" y="{ry}" width="{w2:.1f}" height="17" fill="#62356E"/><text x="{bx_s0+w1+w2/2:.1f}" y="{ry+12}" text-anchor="middle" font-size="7.1" font-weight="700" fill="#FFFFFF">{bo:.1f}%</text>')
        parts.append(f'<rect x="{bx_s0+w1+w2:.1f}" y="{ry}" width="{w3:.1f}" height="17" fill="#C95B5B"/><text x="{bx_s0+w1+w2+w3/2:.1f}" y="{ry+12}" text-anchor="middle" font-size="7.3" font-weight="700" fill="#FFFFFF">{to:.1f}%</text>')
        parts.append(f'<text x="{bx_s0+w1+w2+w3+5:.1f}" y="{ry+12}" font-size="7.8" font-weight="700" fill="#334155">{so+bo+to:.1f}%</text>')

    y_sb = by_bar + 26 + 82
    parts.append(f'<line x1="{bx_s0}" y1="{y_sb}" x2="{bx_s0+bw_s}" y2="{y_sb}" stroke="#111827" stroke-width="0.9"/>')
    for tk in (0, 15, 30, 45):
        tx = bx_s0 + (tk / max_s) * bw_s
        parts.append(f'<line x1="{tx:.1f}" y1="{y_sb}" x2="{tx:.1f}" y2="{y_sb+4}" stroke="#111827" stroke-width="0.8"/>')
        parts.append(f'<text x="{tx:.1f}" y="{y_sb+14}" text-anchor="middle" font-size="8.0" fill="#374151">{tk}%</text>')

    ly_box = 602
    parts.append(f'<line x1="{c3_x0+6}" y1="{ly_box-10}" x2="1498" y2="{ly_box-10}" stroke="#E5E7EB" stroke-width="0.9"/>')
    parts.append(f'<text x="{c3_x0+10}" y="{ly_box+6}" font-size="9.4" font-weight="700" fill="#0F172A">Real H&amp;E Dark-Field Inset Key (Tier 2: S1–S4)</text>')
    parts.append(f'<rect x="{c3_x0+10}" y="{ly_box+14}" width="398" height="66" rx="4" fill="#0B0D14" stroke="#334155" stroke-width="0.8"/>')
    parts.append(f'<line x1="{c3_x0+22}" y1="{ly_box+31}" x2="{c3_x0+46}" y2="{ly_box+31}" stroke="#4EACFF" stroke-width="2.4"/><circle cx="{c3_x0+56}" cy="{ly_box+31}" r="3.5" fill="#4EB2FF"/>')
    parts.append(f'<text x="{c3_x0+66}" y="{ly_box+34}" font-size="8.1" fill="#E2E8F0"><tspan class="gene-it" font-weight="700">Slc25a38</tspan>-biased outline &amp; positive spots</text>')
    parts.append(f'<line x1="{c3_x0+22}" y1="{ly_box+51}" x2="{c3_x0+46}" y2="{ly_box+51}" stroke="#FF5C66" stroke-width="2.4"/><circle cx="{c3_x0+56}" cy="{ly_box+51}" r="3.5" fill="#FF666C"/>')
    parts.append(f'<text x="{c3_x0+66}" y="{ly_box+54}" font-size="8.1" fill="#E2E8F0"><tspan class="gene-it" font-weight="700">Stat6</tspan>-biased outline &amp; positive spots</text>')
    parts.append(f'<line x1="{c3_x0+22}" y1="{ly_box+69}" x2="{c3_x0+46}" y2="{ly_box+69}" stroke="#C084FC" stroke-width="2.4"/><circle cx="{c3_x0+56}" cy="{ly_box+69}" r="3.5" fill="#D282FF"/>')
    parts.append(f'<text x="{c3_x0+66}" y="{ly_box+72}" font-size="8.1" fill="#E2E8F0">Dual-enriched domain (A6 Olf.) &amp; co-expressed spots</text>')

    sy_cb = ly_box + 104
    parts.append(f'<text x="{c3_x0+10}" y="{sy_cb}" font-size="9.4" font-weight="700" fill="#0F172A">Smoothed Density Scale (Tier 3; real mean log1p)</text>')
    parts.append(f'<text x="{c3_x0+10}" y="{sy_cb+21}" font-size="8.8" font-weight="700" class="gene-it" fill="#1E3A5F">Slc25a38</text>')
    parts.append(f'<rect x="{c3_x0+70}" y="{sy_cb+13}" width="186" height="9.5" fill="url(#g-slc)" stroke="#64748B" stroke-width="0.5"/>')
    parts.append(f'<text x="{c3_x0+70}" y="{sy_cb+32}" font-size="7.7" font-weight="600" fill="#374151">{slc_vmin:.2f} log1p</text>')
    parts.append(f'<text x="{c3_x0+256}" y="{sy_cb+32}" text-anchor="end" font-size="7.7" font-weight="600" fill="#1E3A5F">≥{slc_vmax:.2f} log1p</text>')

    parts.append(f'<text x="{c3_x0+10}" y="{sy_cb+52}" font-size="8.8" font-weight="700" class="gene-it" fill="#881C24">Stat6</text>')
    parts.append(f'<rect x="{c3_x0+70}" y="{sy_cb+44}" width="186" height="9.5" fill="url(#g-st6)" stroke="#64748B" stroke-width="0.5"/>')
    parts.append(f'<text x="{c3_x0+70}" y="{sy_cb+63}" font-size="7.7" font-weight="600" fill="#374151">{st6_vmin:.2f} log1p</text>')
    parts.append(f'<text x="{c3_x0+256}" y="{sy_cb+63}" text-anchor="end" font-size="7.7" font-weight="600" fill="#881C24">≥{st6_vmax:.2f} log1p</text>')
    parts.append(f'<text x="{c3_x0+10}" y="{sy_cb+80}" font-size="7.6" fill="#475569">Note: independent per-gene ranges reflect 2.8× higher Slc25a38 abundance.</text>')
    parts.append('</g>')

    parts.append(f'<text x="24" y="{H-10}" class="note">100% real 10x Visium adult mouse brain H&amp;E tissue_hires_image.png (Tier 2 = contrast-inverted real H&amp;E dark-field; Anterior &amp; Posterior smoothed independently; Coronal markers from Wilcoxon rank_genes_groups). Backup: GSE147747 (ρ = −0.147), GSE201610 (ρ = +0.189).</text>')
    parts.append('</svg>')
    return "\n".join(parts)


def main():
    svg_s = build_svg()
    out_svg = OUT_DIR / "Fig6_Spatial_RealHE_v4.svg"
    out_html = OUT_DIR / "Fig6_Spatial_RealHE_v4.html"
    out_svg.write_text('<?xml version="1.0" encoding="UTF-8"?>\n' + svg_s, encoding="utf-8")
    out_html.write_text(
        f'<!DOCTYPE html><html><head><meta charset="utf-8"/><title>Fig 6 Spatial Real H&E v4</title>'
        f'<style>html,body{{margin:0;padding:0;background:#FFF;overflow:hidden;}} @page{{size:1520px 876px;margin:0;}}</style>'
        f'</head><body>{svg_s}</body></html>',
        encoding="utf-8",
    )
    print(f"[SAVED] {out_svg} ({out_svg.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
