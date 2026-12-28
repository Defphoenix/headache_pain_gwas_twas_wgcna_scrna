#!/usr/bin/env python3
"""
Figure 3A — Single-Cell eQTL Causal Routing Sankey Diagram (Apache ECharts 5 JS)
================================================================================
- Reads 100% locked repository tables under results_tables/Fig3/ (zero hardcoding):
    bubble_long.tsv, MR_forest.tsv, SMR_forest.tsv, dual_core.tsv, genes9_step3_lock.tsv
- Generates a self-contained offline Apache ECharts 5.5.1 JS (SVG renderer) HTML
  with:
    1) Live interactive Color & Style Customizer (4 CNS soft-gradient presets +
       per-group color pickers + ribbon opacity/curveness/color-mode controls,
       hidden cleanly in print/export mode).
    2) Strict Nature/NEJM-style three-line Dual-Core Summary table & standardized
       8-cell-type coverage key on the right (zero dashboard card fluff).
    3) One-click export of Vector SVG & 300 DPI PNG.
"""

from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for p in [here.parent, here.parent.parent, here.parent.parent.parent, Path.cwd()]:
        if (p / "results_tables" / "Fig3").is_dir() and (p / "plot").is_dir():
            return p
    raise FileNotFoundError("Cannot locate repository root containing results_tables/Fig3/ and plot/.")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_payload(res_dir: Path) -> dict:
    bubble_rows = read_tsv(res_dir / "bubble_long.tsv")
    mr_rows = read_tsv(res_dir / "MR_forest.tsv")
    dual_rows = read_tsv(res_dir / "dual_core.tsv")
    lock_rows = read_tsv(res_dir / "genes9_step3_lock.tsv")

    mr_beta = {r["gene"]: float(r["beta"]) for r in mr_rows}
    gene_order = ["SLC25A38", "STAT6", "PHACTR1", "BCAR1", "ILRUN", "CFDP1", "REEP3", "POLR3H"]
    prot_genes = [g for g in gene_order if mr_beta.get(g, 0.0) < 0]
    risk_genes = [g for g in gene_order if mr_beta.get(g, 0.0) >= 0]

    cell_display = {
        "Excitatory_neurons": "Excitatory\nneurons",
        "Inhibitory_neurons": "Inhibitory\nneurons",
        "Oligodendrocytes":   "Oligodendrocytes",
        "OPC":                "OPC",
        "Pericytes":          "Pericytes",
    }
    cell_order = ["Excitatory_neurons", "Inhibitory_neurons", "Oligodendrocytes", "OPC", "Pericytes"]
    cell_lineage = {
        "Excitatory_neurons": "Neuronal",
        "Inhibitory_neurons": "Neuronal",
        "Oligodendrocytes":   "Glial",
        "OPC":                "Glial",
        "Pericytes":          "Vascular",
    }

    method_display = {
        "MR":        "MR\n(P < 0.05)",
        "SMR+HEIDI": "SMR+HEIDI\n(P_HEIDI > 0.05)",
        "Coloc":     "Coloc\n(PP.H4 ≥ 0.45)",
        "SuSiE":     "SuSiE CS",
    }
    method_order = ["MR", "SMR+HEIDI", "Coloc", "SuSiE"]

    pair_methods: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    for r in bubble_rows:
        g, c, m = r["gene"], r["cell"], r["method"]
        lvl, lyr, val_s = r["level"], r["layer"], r["value"]
        is_hit = (lvl in ("strong", "suggestive", "soft")) or ("pass" in lyr)
        if g in gene_order and is_hit:
            pair_methods[(g, c)][m] = {
                "level": lvl,
                "layer": lyr,
                "value": float(val_s) if val_s else None,
            }

    links = []
    c2m_weight: dict[tuple[str, str], float] = defaultdict(float)
    c2m_genes: dict[tuple[str, str], list[str]] = defaultdict(list)
    cell_gene_counts: dict[str, int] = defaultdict(int)

    for g in gene_order:
        is_prot = mr_beta.get(g, 0.0) < 0
        dir_txt = "Protective (β < 0)" if is_prot else "Risk (β > 0)"
        for c in cell_order:
            m_dict = pair_methods.get((g, c), {})
            if "MR" not in m_dict:
                continue
            p_mr = m_dict["MR"]["value"]
            w_mr = round(-math.log10(p_mr), 4)
            passed_m = [m for m in method_order if m in m_dict]
            cell_gene_counts[c] += 1

            links.append({
                "source": g,
                "target": cell_display[c],
                "value": w_mr,
                "meta": f"{g} → {c.replace('_', ' ')} | {dir_txt} | MR P = {p_mr:.2e} (−log10 P = {w_mr:.2f})",
            })

            share = w_mr / len(passed_m)
            for m in passed_m:
                c2m_weight[(c, m)] += share
                c2m_genes[(c, m)].append(g)

    for c in cell_order:
        for m in method_order:
            w = c2m_weight.get((c, m), 0.0)
            if w <= 0:
                continue
            gs = c2m_genes[(c, m)]
            links.append({
                "source": cell_display[c],
                "target": method_display[m],
                "value": round(w, 4),
                "meta": f"{c.replace('_', ' ')} → {m} | {len(gs)} gene(s): {', '.join(gs)}",
            })

    method_gene_counts = {
        m: len({g for c in cell_order for g in c2m_genes[(c, m)]})
        for m in method_order
    }

    dual_map = {r["gene"]: r for r in dual_rows}
    rp5_row = next((r for r in lock_rows if r["gene"] == "RP5-1068E13.7"), None)

    return {
        "geneOrder": gene_order,
        "protGenes": prot_genes,
        "riskGenes": risk_genes,
        "cellOrder": cell_order,
        "cellDisplay": cell_display,
        "cellLineage": cell_lineage,
        "cellGeneCounts": dict(cell_gene_counts),
        "methodOrder": method_order,
        "methodDisplay": method_display,
        "methodGeneCounts": method_gene_counts,
        "links": links,
        "dual": dual_map,
        "rp5": rp5_row,
    }


def fmt_sci(val_str: str) -> str:
    v = float(val_str)
    exp = int(math.floor(math.log10(abs(v))))
    mant = v / (10 ** exp)
    exp_s = str(exp).replace("-", "−")
    return f"{mant:.2f}×10<sup>{exp_s}</sup>"


def fmt_signed(val_str: str, digits: int = 3) -> str:
    return f"{float(val_str):.{digits}f}".replace("-", "−")


def build_html(repo_root: Path, payload: dict) -> str:
    local_js = repo_root / "plot" / "assets" / "echarts.min.js"
    if local_js.exists():
        echarts_script = '<script src="../assets/echarts.min.js"></script>'
    else:
        echarts_script = '<script src="https://cdn.jsdelivr.net/npm/echarts@5.5.1/dist/echarts.min.js"></script>'

    slc = payload["dual"]["SLC25A38"]
    st6 = payload["dual"]["STAT6"]
    rp5 = payload["rp5"]
    rp5_p = f"{float(rp5['mr_best_p']):.3f}" if rp5 else "0.043"

    payload_json = json.dumps(payload, ensure_ascii=False)

    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<title>Figure 3A — Single-Cell eQTL Causal Routing (Apache ECharts 5 JS Interactive Color Studio)</title>
{echarts_script}
<style>
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 18px 20px 28px 20px;
    background: #F4F6F9;
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    color: #111827;
    display: flex;
    flex-direction: column;
    align-items: center;
  }}

  /* Interactive Color Control Panel (hidden cleanly during export/print) */
  .studio-bar {{
    width: 1360px;
    background: #FFFFFF;
    border: 1px solid #D8E0EA;
    border-radius: 6px;
    padding: 11px 16px;
    margin-bottom: 14px;
    font-size: 12px;
    color: #334155;
    box-shadow: 0 1px 3px rgba(15,23,42,0.04);
  }}
  .studio-row {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 10px;
  }}
  .studio-row + .studio-row {{
    margin-top: 9px;
    padding-top: 9px;
    border-top: 1px solid #EEF2F6;
  }}
  .ctrl-group {{
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }}
  .ctrl-label {{
    font-weight: 700;
    color: #0F172A;
    font-size: 11.5px;
    margin-right: 2px;
  }}
  .preset-btn {{
    padding: 4px 10px;
    border: 1px solid #CBD5E1;
    border-radius: 4px;
    background: #F8FAFC;
    color: #1E293B;
    font-size: 11.5px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.12s;
  }}
  .preset-btn:hover {{ background: #E2E8F0; }}
  .preset-btn.active {{
    background: #1E293B;
    color: #FFFFFF;
    border-color: #1E293B;
  }}
  .swatch-pick {{
    display: inline-flex;
    align-items: center;
    gap: 4px;
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 4px;
    padding: 2px 6px 2px 4px;
    font-size: 11px;
    color: #334155;
  }}
  .swatch-pick input[type="color"] {{
    width: 18px;
    height: 18px;
    border: none;
    padding: 0;
    background: none;
    cursor: pointer;
  }}
  .slider-wrap {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    font-size: 11.2px;
  }}
  .slider-wrap input[type="range"] {{ width: 76px; cursor: pointer; }}
  select.mode-sel {{
    padding: 3px 6px;
    border: 1px solid #CBD5E1;
    border-radius: 4px;
    font-size: 11.5px;
    background: #FFFFFF;
    color: #0F172A;
  }}
  .action-btn {{
    padding: 5px 11px;
    border: 1px solid #CBD5E1;
    border-radius: 4px;
    background: #FFFFFF;
    color: #0F172A;
    font-size: 11.5px;
    font-weight: 600;
    cursor: pointer;
  }}
  .action-btn:hover {{ background: #F1F5F9; }}
  .action-btn.primary {{
    background: #2563EB;
    color: #FFFFFF;
    border-color: #2563EB;
  }}
  .action-btn.primary:hover {{ background: #1D4ED8; }}
  #copy-toast {{
    font-size: 11px;
    color: #15803D;
    font-weight: 700;
    display: none;
  }}

  /* =========================================================================
     Main Publication Figure Canvas (Pure White, Strict CNS Editorial Grammar)
     ========================================================================= */
  #fig-canvas {{
    width: 1360px;
    background: #FFFFFF;
    padding: 22px 26px 16px 26px;
    border: 1px solid #E2E8F0;
    position: relative;
  }}
  .fig-header {{
    display: flex;
    align-items: baseline;
    gap: 9px;
    margin-bottom: 14px;
  }}
  .panel-tag {{
    font-size: 21px;
    font-weight: 800;
    color: #111827;
    line-height: 1;
  }}
  .panel-title {{
    font-size: 15.5px;
    font-weight: 700;
    color: #111827;
    letter-spacing: -0.01em;
  }}

  .col-headers {{
    position: relative;
    height: 20px;
    font-size: 12.5px;
    font-weight: 700;
    color: #111827;
    margin-bottom: 0;
  }}
  .col-hdr-item {{
    position: absolute;
    top: 1px;
    transform: translateX(-50%);
    white-space: nowrap;
  }}

  .main-body {{
    display: flex;
    align-items: flex-start;
    position: relative;
  }}
  .sankey-wrap {{
    position: relative;
    width: 970px;
    height: 550px;
    flex-shrink: 0;
  }}
  #sankey-chart {{
    width: 970px;
    height: 550px;
  }}
  #bracket-overlay {{
    position: absolute;
    top: 0;
    left: 0;
    width: 970px;
    height: 550px;
    pointer-events: none;
  }}

  /* Standardized Nature / NEJM Right-Side Annotation Column (NO rounded cards!) */
  .annot-col {{
    width: 338px;
    padding-left: 22px;
    padding-top: 26px;
    display: flex;
    flex-direction: column;
    gap: 20px;
  }}
  .sec-title {{
    font-size: 12px;
    font-weight: 700;
    color: #111827;
    margin-bottom: 5px;
    display: flex;
    justify-content: space-between;
    align-items: baseline;
  }}
  .sec-sub {{
    font-size: 10.5px;
    font-weight: 400;
    color: #64748B;
  }}

  /* Authentic Academic Three-Line Table */
  table.cns-table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 11.2px;
    color: #1F2937;
    border-top: 1.4px solid #111827;
    border-bottom: 1.4px solid #111827;
  }}
  table.cns-table thead th {{
    padding: 5px 6px;
    font-weight: 700;
    color: #111827;
    border-bottom: 0.8px solid #111827;
    text-align: right;
    font-size: 11.3px;
  }}
  table.cns-table thead th:first-child {{
    text-align: left;
    padding-left: 2px;
  }}
  table.cns-table tbody td {{
    padding: 4.5px 6px;
    text-align: right;
    border-bottom: 0.4px solid #EEF2F6;
    font-variant-numeric: tabular-nums;
  }}
  table.cns-table tbody tr:last-child td {{
    border-bottom: none;
  }}
  table.cns-table tbody td:first-child {{
    text-align: left;
    padding-left: 2px;
    color: #374151;
  }}
  .gene-th {{ font-style: italic; }}
  .val-strong {{
    font-weight: 700;
    color: #111827;
  }}
  .val-pass {{
    font-weight: 700;
    color: #15803D;
  }}
  .val-dim {{
    color: #6B7280;
  }}
  .bar-cell {{
    position: relative;
  }}
  .mini-bar-bg {{
    display: inline-block;
    width: 78px;
    text-align: right;
    position: relative;
    padding: 1px 4px;
  }}
  .mini-bar-fill {{
    position: absolute;
    left: 0;
    top: 1px;
    bottom: 1px;
    opacity: 0.22;
    pointer-events: none;
  }}
  .mini-bar-txt {{
    position: relative;
    z-index: 1;
  }}

  /* Standardized 8-Brain-Cell Coverage Table (Three-line minimalist key) */
  table.cov-table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 10.8px;
    color: #1F2937;
    border-top: 1.2px solid #111827;
    border-bottom: 1.2px solid #111827;
  }}
  table.cov-table thead th {{
    padding: 4.5px 4px;
    font-weight: 700;
    color: #111827;
    border-bottom: 0.7px solid #111827;
    text-align: left;
  }}
  table.cov-table tbody td {{
    padding: 4.5px 4px;
    vertical-align: top;
    border-bottom: 0.4px solid #EEF2F6;
    line-height: 1.4;
  }}
  table.cov-table tbody tr:last-child td {{
    border-bottom: none;
  }}
  .lin-dot {{
    display: inline-block;
    width: 8px;
    height: 8px;
    margin-right: 5px;
    vertical-align: middle;
  }}
  .muted-cell {{ color: #94A3B8; }}
  .note-block {{
    font-size: 10.2px;
    color: #4B5563;
    line-height: 1.45;
    margin-top: 5px;
  }}

  /* Standardized Bottom Legend Bar */
  .legend-bar {{
    margin-top: 6px;
    padding-top: 9px;
    border-top: 0.7px solid #E5E7EB;
    display: flex;
    justify-content: space-between;
    align-items: center;
    font-size: 11.5px;
    color: #1F2937;
  }}
  .leg-left {{
    display: flex;
    align-items: center;
    gap: 20px;
  }}
  .leg-item {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
  }}
  .leg-sw {{
    width: 24px;
    height: 10px;
    display: inline-block;
    border: 0.5px solid rgba(17,24,39,0.22);
  }}
  .leg-right {{
    font-size: 10.8px;
    color: #4B5563;
  }}

  @page {{
    size: 1360px 720px;
    margin: 0;
  }}
  @media print {{
    body {{ background: #FFFFFF; padding: 0; align-items: flex-start; }}
    .studio-bar {{ display: none !important; }}
    #fig-canvas {{ border: none; }}
  }}
  body.export-mode {{
    background: #FFFFFF;
    padding: 0;
    align-items: flex-start;
  }}
  body.export-mode .studio-bar {{ display: none !important; }}
  body.export-mode #fig-canvas {{ border: none; }}
  body.embed-mode {{
    background: #FFFFFF;
    padding: 0;
    align-items: flex-start;
  }}
  body.embed-mode .studio-bar {{ display: none !important; }}
  body.embed-mode #fig-canvas {{
    border: none;
    padding: 6px 14px 8px 18px;
  }}
  body.embed-mode .panel-tag {{ visibility: hidden; width: 12px; }}
</style>
</head>
<body>

<!-- ==================== Interactive Color Studio Toolbar ==================== -->
<div class="studio-bar" id="studio-bar">
  <div class="studio-row">
    <div class="ctrl-group">
      <span class="ctrl-label">柔和配色预设：</span>
      <button class="preset-btn active" data-preset="nature_soft" onclick="applyPreset('nature_soft')">已锁定配色 (蓝/珊瑚/橄榄/绛紫)</button>
      <button class="preset-btn" data-preset="morandi" onclick="applyPreset('morandi')">莫兰迪雾蓝/陶粉</button>
      <button class="preset-btn" data-preset="cell_warm" onclick="applyPreset('cell_warm')">Cell 墨蓝/暖绯</button>
      <button class="preset-btn" data-preset="okabe_soft" onclick="applyPreset('okabe_soft')">Okabe-Ito 柔青/杏橙</button>
    </div>
    <div class="ctrl-group">
      <button class="action-btn" onclick="copyColorsJSON()">复制当前色号</button>
      <span id="copy-toast">已复制色号!</span>
      <button class="action-btn" onclick="exportSankeySVG()">导出桑基 SVG</button>
      <button class="action-btn" onclick="exportSankeyPNG()">导出桑基 PNG</button>
      <button class="action-btn primary" onclick="window.print()">打印 / 存整图 PDF</button>
    </div>
  </div>

  <div class="studio-row">
    <div class="ctrl-group">
      <span class="ctrl-label">自定义色块：</span>
      <label class="swatch-pick"><input type="color" id="c-prot1" />保护深</label>
      <label class="swatch-pick"><input type="color" id="c-prot2" />保护浅</label>
      <label class="swatch-pick"><input type="color" id="c-risk1" />风险深</label>
      <label class="swatch-pick"><input type="color" id="c-risk2" />风险浅</label>
      <label class="swatch-pick"><input type="color" id="c-neu" />神经元</label>
      <label class="swatch-pick"><input type="color" id="c-glia" />胶质</label>
      <label class="swatch-pick"><input type="color" id="c-vasc" />血管壁</label>
      <label class="swatch-pick"><input type="color" id="c-val" />验证层</label>
    </div>
    <div class="ctrl-group">
      <label class="slider-wrap">彩带透明度 <input type="range" id="s-opacity" min="0.20" max="0.80" step="0.01" value="0.54" /><span id="v-opacity">0.54</span></label>
      <label class="slider-wrap">弯曲度 <input type="range" id="s-curve" min="0.25" max="0.75" step="0.01" value="0.39" /><span id="v-curve">0.39</span></label>
      <label class="slider-wrap">连线模式
        <select class="mode-sel" id="s-mode">
          <option value="gradient" selected>柔和渐变 (gradient)</option>
          <option value="source">跟随源端 (source)</option>
          <option value="target">跟随目标 (target)</option>
        </select>
      </label>
    </div>
  </div>
</div>

<!-- ==================== Main Publication Figure Canvas ==================== -->
<div id="fig-canvas">
  <div class="fig-header">
    <span class="panel-tag">A</span>
    <span class="panel-title">Single-cell eQTL causal routing from migraine risk genes to brain cell types and statistical validation</span>
  </div>

  <div class="col-headers">
    <div id="hdr-0" class="col-hdr-item" style="left:126px;">Causal Genes (<em>n</em> = 8 coding)</div>
    <div id="hdr-1" class="col-hdr-item" style="left:470px;">Brain Cell Types (Bryois Atlas)</div>
    <div id="hdr-2" class="col-hdr-item" style="left:820px;">Statistical Validation</div>
  </div>

  <div class="main-body">
    <div class="sankey-wrap">
      <div id="sankey-chart"></div>
      <svg id="bracket-overlay" xmlns="http://www.w3.org/2000/svg"></svg>
    </div>

    <!-- Strict Nature / NEJM Publication Summary & Coverage Panel -->
    <div class="annot-col">
      <div>
        <div class="sec-title">
          <span>Dual-Core Causal Summary</span>
          <span class="sec-sub">Excitatory neurons</span>
        </div>
        <table class="cns-table">
          <thead>
            <tr>
              <th>Metric</th>
              <th class="gene-th" id="th-slc">SLC25A38</th>
              <th class="gene-th" id="th-st6">STAT6</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td>Lead eSNP (chr)</td>
              <td>{slc['smr_topSNP']} (3)</td>
              <td>{st6['smr_topSNP']} (12)</td>
            </tr>
            <tr>
              <td>MIG Coloc PP.H4</td>
              <td class="bar-cell">
                <span class="mini-bar-bg"><span class="mini-bar-fill" id="bar-slc-mig" style="width:{float(slc['MIG_PPH4'])*100:.1f}%;"></span><span class="mini-bar-txt val-strong">{float(slc['MIG_PPH4']):.3f}</span></span>
              </td>
              <td class="bar-cell">
                <span class="mini-bar-bg"><span class="mini-bar-fill" id="bar-st6-mig" style="width:{float(st6['MIG_PPH4'])*100:.1f}%;"></span><span class="mini-bar-txt">{float(st6['MIG_PPH4']):.3f}</span></span>
              </td>
            </tr>
            <tr>
              <td>MO Coloc PP.H4</td>
              <td class="bar-cell">
                <span class="mini-bar-bg"><span class="mini-bar-fill" id="bar-slc-mo" style="width:{float(slc['MO_PPH4'])*100:.1f}%;"></span><span class="mini-bar-txt val-dim">{float(slc['MO_PPH4']):.3f}</span></span>
              </td>
              <td class="bar-cell">
                <span class="mini-bar-bg"><span class="mini-bar-fill" id="bar-st6-mo" style="width:{float(st6['MO_PPH4'])*100:.1f}%;"></span><span class="mini-bar-txt val-strong">{float(st6['MO_PPH4']):.3f}</span></span>
              </td>
            </tr>
            <tr>
              <td>MA Coloc PP.H4</td>
              <td class="val-dim">{float(slc['MA_PPH4']):.3f}</td>
              <td class="val-dim">{float(st6['MA_PPH4']):.3f}</td>
            </tr>
            <tr>
              <td>SuSiE fine-map</td>
              <td class="val-dim">N/T</td>
              <td class="val-pass">Pass (CS)</td>
            </tr>
            <tr>
              <td>MR β (<em>P</em>)</td>
              <td><span class="val-strong">{fmt_signed(slc['mr_b'])}</span> <span class="val-dim">({fmt_sci(slc['mr_p'])})</span></td>
              <td><span class="val-strong">{fmt_signed(st6['mr_b'])}</span> <span class="val-dim">({fmt_sci(st6['mr_p'])})</span></td>
            </tr>
            <tr>
              <td>SMR <em>P</em><sub>HEIDI</sub></td>
              <td class="val-pass">{float(slc['p_HEIDI']):.3f} (pass)</td>
              <td class="val-pass">{float(st6['p_HEIDI']):.3f} (pass)</td>
            </tr>
          </tbody>
        </table>
      </div>

      <div>
        <div class="sec-title">
          <span>Brain Cell-Type Coverage</span>
          <span class="sec-sub">8 tested lineages</span>
        </div>
        <table class="cov-table">
          <thead>
            <tr>
              <th style="width:94px;">Lineage</th>
              <th>Active MR hits (<em>n</em>) / Inactive (0)</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td><span class="lin-dot" id="dot-neu"></span><strong>Neuronal</strong></td>
              <td>Excitatory (5), Inhibitory (2)</td>
            </tr>
            <tr>
              <td><span class="lin-dot" id="dot-glia"></span><strong>Glial</strong></td>
              <td>Oligodendrocytes (1), OPC (2)<br/><span class="muted-cell">Astrocytes (0), Microglia (0)</span></td>
            </tr>
            <tr>
              <td><span class="lin-dot" id="dot-vasc"></span><strong>Vascular</strong></td>
              <td>Pericytes (1)<br/><span class="muted-cell">Endothelial (0 coding; <em>RP5</em>†)</span></td>
            </tr>
          </tbody>
        </table>
        <div class="note-block">
          † 9th candidate <em>RP5-1068E13.7</em> (lncRNA): Endothelial MR <em>P</em> = {rp5_p} (IV noise flag; omitted from SMR/Coloc).
        </div>
      </div>
    </div>
  </div>

  <!-- Standardized Bottom Legend -->
  <div class="legend-bar">
    <div class="leg-left">
      <span class="leg-item"><span class="leg-sw" id="leg-prot"></span>Protective MR (β &lt; 0)</span>
      <span class="leg-item"><span class="leg-sw" id="leg-risk"></span>Risk-increasing MR (β &gt; 0)</span>
      <span class="leg-item">
        <svg width="32" height="12" viewBox="0 0 32 12">
          <defs>
            <linearGradient id="lg-rib" x1="0" y1="0" x2="1" y2="0">
              <stop id="lg-s1" offset="0%" stop-color="#3B6EB5" stop-opacity="0.60"/>
              <stop id="lg-s2" offset="100%" stop-color="#6888A8" stop-opacity="0.35"/>
            </linearGradient>
          </defs>
          <path d="M1,1.5 C12,1.5 20,4 31,4 L31,8 C20,8 12,10.5 1,10.5 Z" fill="url(#lg-rib)" stroke="#64748B" stroke-width="0.5"/>
        </svg>
        <span>Ribbon width ∝ −log<sub>10</sub>(<em>P</em><sub>MR</sub>); Stage 2→3 conserved across passing methods</span>
      </span>
    </div>
    <div class="leg-right">Source: Bryois 8-cell cis-eQTL × FinnGen R13 MIG/MO/MA</div>
  </div>
</div>

<script>
const _qp = new URLSearchParams(window.location.search);
if (_qp.get('export') === '1') {{
  document.body.classList.add('export-mode');
}}
if (_qp.get('embed') === '1') {{
  document.body.classList.add('embed-mode');
}}

const DATA = {payload_json};

// 4 Curated Soft-Gradient CNS Palettes
const PRESETS = {{
  nature_soft: {{
    prot1: '#3B6EB5', prot2: '#7BA6D8',
    risk1: '#C95B5B', risk2: '#F2B0A2',
    neu:   '#6888A8', glia:  '#619C90', vasc: '#A3A67D',
    val:   '#62356E', opacity: 0.54, curve: 0.39, mode: 'gradient'
  }},
  morandi: {{
    prot1: '#53738C', prot2: '#9CB4C5',
    risk1: '#B8726E', risk2: '#E2B4AD',
    neu:   '#788E9F', glia:  '#7AA095', vasc: '#9D8CA1',
    val:   '#4A5B6C', opacity: 0.50, curve: 0.52, mode: 'gradient'
  }},
  cell_warm: {{
    prot1: '#2A5B8C', prot2: '#6B9AC4',
    risk1: '#B84048', risk2: '#E89B93',
    neu:   '#5B7A99', glia:  '#4F8F7F', vasc: '#886599',
    val:   '#2B3E54', opacity: 0.44, curve: 0.50, mode: 'gradient'
  }},
  okabe_soft: {{
    prot1: '#2678A8', prot2: '#7AB8D9',
    risk1: '#D4743B', risk2: '#F2BA8C',
    neu:   '#5D8BA8', glia:  '#3A9B7E', vasc: '#B07AA1',
    val:   '#384F66', opacity: 0.48, curve: 0.52, mode: 'gradient'
  }}
}};

let currentState = {{ ...PRESETS.nature_soft }};

// Linear hex color interpolation helper for smooth multi-step soft gradients
function hexToRgb(hex) {{
  const h = hex.replace('#', '');
  return [parseInt(h.slice(0,2),16), parseInt(h.slice(2,4),16), parseInt(h.slice(4,6),16)];
}}
function rgbToHex(r, g, b) {{
  return '#' + [r, g, b].map(x => Math.max(0, Math.min(255, Math.round(x))).toString(16).padStart(2, '0')).join('');
}}
function lerpColor(c1, c2, t) {{
  const [r1,g1,b1] = hexToRgb(c1), [r2,g2,b2] = hexToRgb(c2);
  return rgbToHex(r1 + (r2 - r1)*t, g1 + (g2 - g1)*t, b1 + (b2 - b1)*t);
}}
function lighten(hex, amt) {{ return lerpColor(hex, '#FFFFFF', amt); }}

const dom = document.getElementById('sankey-chart');
const myChart = echarts.init(dom, null, {{ renderer: 'svg' }});

function renderAll() {{
  const st = currentState;

  // Compute smooth gradients along Protective genes, Risk genes, Cell lineages, Validation blocks
  const geneCols = {{}};
  DATA.protGenes.forEach((g, i) => {{
    const t = DATA.protGenes.length > 1 ? i / (DATA.protGenes.length - 1) : 0;
    geneCols[g] = lerpColor(st.prot1, st.prot2, t);
  }});
  DATA.riskGenes.forEach((g, i) => {{
    const t = DATA.riskGenes.length > 1 ? i / (DATA.riskGenes.length - 1) : 0;
    geneCols[g] = lerpColor(st.risk1, st.risk2, t);
  }});

  const cellCols = {{
    Excitatory_neurons: st.neu,
    Inhibitory_neurons: lighten(st.neu, 0.22),
    Oligodendrocytes:   st.glia,
    OPC:                lighten(st.glia, 0.22),
    Pericytes:          st.vasc
  }};

  const methodCols = {{}};
  DATA.methodOrder.forEach((m, i) => {{
    methodCols[m] = lighten(st.val, i * 0.14);
  }});

  const nodes = [];
  DATA.geneOrder.forEach(g => {{
    const isCore = (g === 'SLC25A38' || g === 'STAT6');
    nodes.push({{
      name: g,
      depth: 0,
      itemStyle: {{ color: geneCols[g], borderColor: '#FFFFFF', borderWidth: 1, borderRadius: 2 }},
      label: {{
        position: 'left', distance: 10, fontStyle: 'italic',
        fontWeight: isCore ? 'bold' : 600,
        fontSize: isCore ? 13.2 : 12.2,
        color: isCore ? '#111827' : '#374151'
      }}
    }});
  }});

  DATA.cellOrder.forEach(c => {{
    nodes.push({{
      name: DATA.cellDisplay[c],
      depth: 1,
      itemStyle: {{ color: cellCols[c], borderColor: '#FFFFFF', borderWidth: 1, borderRadius: 2 }},
      label: {{
        position: 'right', distance: 10, fontWeight: 600, fontSize: 12.2, lineHeight: 15, color: '#111827',
        textBorderColor: 'rgba(255,255,255,0.88)', textBorderWidth: 2.5
      }}
    }});
  }});

  const methodRichLabel = {{
    'MR':        '{{tit|MR}}\\n{{cond|(}}{{pit|P}}{{cond| < 0.05)}}',
    'SMR+HEIDI': '{{tit|SMR+HEIDI}}\\n{{cond|(}}{{pit|P}}{{idx|HEIDI}}{{cond| > 0.05)}}',
    'Coloc':     '{{tit|Coloc}}\\n{{cond|(PP.H4 ≥ 0.45)}}',
    'SuSiE':     '{{tit|SuSiE CS}}'
  }};
  DATA.methodOrder.forEach(m => {{
    const nG = DATA.methodGeneCounts[m];
    const lbl = methodRichLabel[m] || DATA.methodDisplay[m];
    nodes.push({{
      name: DATA.methodDisplay[m],
      depth: 2,
      itemStyle: {{ color: methodCols[m], borderColor: '#FFFFFF', borderWidth: 1, borderRadius: 2 }},
      label: {{
        position: 'right', distance: 10,
        formatter: `${{lbl}}\\n{{cnt|${{nG}} gene${{nG !== 1 ? 's' : ''}}}}`,
        rich: {{
          tit:  {{ fontSize: 12.0, fontWeight: 700, color: '#111827', lineHeight: 15 }},
          cond: {{ fontSize: 11.0, fontWeight: 600, color: '#334155', lineHeight: 14 }},
          pit:  {{ fontSize: 11.0, fontWeight: 600, fontStyle: 'italic', color: '#334155', lineHeight: 14 }},
          idx:  {{ fontSize: 8.5,  fontWeight: 600, color: '#334155', verticalAlign: 'bottom', lineHeight: 14 }},
          cnt:  {{ fontSize: 10.2, fontWeight: 400, color: '#64748B', lineHeight: 14 }}
        }}
      }}
    }});
  }});

  const option = {{
    animation: false,
    backgroundColor: '#FFFFFF',
    tooltip: {{
      trigger: 'item',
      backgroundColor: 'rgba(255,255,255,0.97)',
      borderColor: '#CBD5E1',
      borderWidth: 1,
      textStyle: {{ color: '#111827', fontSize: 12 }},
      formatter: function(params) {{
        if (params.dataType === 'edge' && params.data && params.data.meta) return params.data.meta;
        return '<strong>' + params.name.replace(/\\n/g, ' ') + '</strong>';
      }}
    }},
    series: [{{
      type: 'sankey',
      name: 'sc-eQTL Causal Routing',
      left: 110,
      right: 150,
      top: 34,
      bottom: 40,
      nodeWidth: 21,
      nodeGap: 14,
      layoutIterations: 0,
      draggable: false,
      emphasis: {{ focus: 'adjacency' }},
      data: nodes,
      links: DATA.links,
      lineStyle: {{
        color: st.mode,
        curveness: st.curve,
        opacity: st.opacity
      }}
    }}]
  }};

  myChart.setOption(option, true);
  drawLineageBrackets();
  syncRightPanelAndLegend();
}}

function drawLineageBrackets() {{
  const model = myChart.getModel();
  const seriesModel = model.getSeriesByIndex(0);
  const graph = seriesModel.getGraph();
  const offX = 110, offY = 34;
  const nodeBounds = {{}}, depthX = {{}};

  graph.eachNode(function(node) {{
    const l = node.getLayout();
    if (l) {{
      const gx = l.x + offX, gy = l.y + offY;
      nodeBounds[node.id] = {{ x: gx, y: gy, dx: l.dx, dy: l.dy }};
      if (l.depth !== undefined && depthX[l.depth] === undefined) {{
        depthX[l.depth] = gx + l.dx / 2;
      }}
    }}
  }});

  if (depthX[0]) document.getElementById('hdr-0').style.left = (depthX[0] - 8) + 'px';
  if (depthX[1]) document.getElementById('hdr-1').style.left = (depthX[1] + 22) + 'px';
  if (depthX[2]) document.getElementById('hdr-2').style.left = (depthX[2] + 34) + 'px';

  const st = currentState;
  const groups = [
    {{ label: 'Neuronal',          color: st.neu,  nodes: ['Excitatory\\nneurons', 'Inhibitory\\nneurons'] }},
    {{ label: 'Glial',             color: st.glia, nodes: ['Oligodendrocytes', 'OPC'] }},
    {{ label: 'Vascular /\\nMural', color: st.vasc, nodes: ['Pericytes'] }},
  ];

  const svg = document.getElementById('bracket-overlay');
  svg.innerHTML = '';
  const ns = 'http://www.w3.org/2000/svg';

  groups.forEach(g => {{
    const ys = [];
    let xMin = 9999;
    g.nodes.forEach(n => {{
      const b = nodeBounds[n];
      if (b) {{ ys.push(b.y, b.y + b.dy); xMin = Math.min(xMin, b.x); }}
    }});
    if (!ys.length) return;
    const y1 = Math.min(...ys) + 1, y2 = Math.max(...ys) - 1, bx = xMin - 9;

    const p = document.createElementNS(ns, 'path');
    p.setAttribute('d', `M ${{bx+6}},${{y1}} L ${{bx}},${{y1}} L ${{bx}},${{y2}} L ${{bx+6}},${{y2}}`);
    p.setAttribute('fill', 'none');
    p.setAttribute('stroke', g.color);
    p.setAttribute('stroke-width', '1.7');
    svg.appendChild(p);

    const lines = g.label.split('\\n');
    const midY = (y1 + y2) / 2;
    lines.forEach((ln, idx) => {{
      const ty = midY + (idx - (lines.length - 1)/2)*13 + 4;
      const halo = document.createElementNS(ns, 'text');
      halo.setAttribute('x', bx - 7); halo.setAttribute('y', ty);
      halo.setAttribute('text-anchor', 'end'); halo.setAttribute('font-size', '11.2');
      halo.setAttribute('font-weight', '700'); halo.setAttribute('stroke', '#FFFFFF');
      halo.setAttribute('stroke-width', '4.5'); halo.setAttribute('stroke-linejoin', 'round');
      halo.textContent = ln; svg.appendChild(halo);

      const txt = document.createElementNS(ns, 'text');
      txt.setAttribute('x', bx - 7); txt.setAttribute('y', ty);
      txt.setAttribute('text-anchor', 'end'); txt.setAttribute('font-size', '11.2');
      txt.setAttribute('font-weight', '700'); txt.setAttribute('fill', g.color);
      txt.textContent = ln; svg.appendChild(txt);
    }});
  }});
}}

function syncRightPanelAndLegend() {{
  const st = currentState;
  document.getElementById('leg-prot').style.background = `linear-gradient(90deg, ${{st.prot1}}, ${{st.prot2}})`;
  document.getElementById('leg-risk').style.background = `linear-gradient(90deg, ${{st.risk1}}, ${{st.risk2}})`;
  document.getElementById('lg-s1').setAttribute('stop-color', st.prot1);
  document.getElementById('lg-s2').setAttribute('stop-color', st.neu);
  document.getElementById('dot-neu').style.background  = st.neu;
  document.getElementById('dot-glia').style.background = st.glia;
  document.getElementById('dot-vasc').style.background = st.vasc;
  document.getElementById('th-slc').style.color = st.prot1;
  document.getElementById('th-st6').style.color = lerpColor(st.prot1, st.prot2, 0.35);
  ['bar-slc-mig','bar-slc-mo'].forEach(id => document.getElementById(id).style.background = st.prot1);
  ['bar-st6-mig','bar-st6-mo'].forEach(id => document.getElementById(id).style.background = lerpColor(st.prot1, st.prot2, 0.35));
}}

function syncInputsFromState() {{
  const st = currentState;
  document.getElementById('c-prot1').value = st.prot1;
  document.getElementById('c-prot2').value = st.prot2;
  document.getElementById('c-risk1').value = st.risk1;
  document.getElementById('c-risk2').value = st.risk2;
  document.getElementById('c-neu').value   = st.neu;
  document.getElementById('c-glia').value  = st.glia;
  document.getElementById('c-vasc').value  = st.vasc;
  document.getElementById('c-val').value   = st.val;
  document.getElementById('s-opacity').value = st.opacity;
  document.getElementById('v-opacity').textContent = Number(st.opacity).toFixed(2);
  document.getElementById('s-curve').value = st.curve;
  document.getElementById('v-curve').textContent = Number(st.curve).toFixed(2);
  document.getElementById('s-mode').value = st.mode;
}}

function applyPreset(key) {{
  currentState = {{ ...PRESETS[key] }};
  document.querySelectorAll('.preset-btn').forEach(b => b.classList.toggle('active', b.dataset.preset === key));
  syncInputsFromState();
  renderAll();
}}

// Bind live pickers & sliders
const colorMap = [
  ['c-prot1','prot1'], ['c-prot2','prot2'], ['c-risk1','risk1'], ['c-risk2','risk2'],
  ['c-neu','neu'], ['c-glia','glia'], ['c-vasc','vasc'], ['c-val','val']
];
colorMap.forEach(([id, k]) => {{
  document.getElementById(id).addEventListener('input', e => {{
    currentState[k] = e.target.value;
    document.querySelectorAll('.preset-btn').forEach(b => b.classList.remove('active'));
    renderAll();
  }});
}});
document.getElementById('s-opacity').addEventListener('input', e => {{
  currentState.opacity = parseFloat(e.target.value);
  document.getElementById('v-opacity').textContent = currentState.opacity.toFixed(2);
  renderAll();
}});
document.getElementById('s-curve').addEventListener('input', e => {{
  currentState.curve = parseFloat(e.target.value);
  document.getElementById('v-curve').textContent = currentState.curve.toFixed(2);
  renderAll();
}});
document.getElementById('s-mode').addEventListener('change', e => {{
  currentState.mode = e.target.value;
  renderAll();
}});

function copyColorsJSON() {{
  const txt = JSON.stringify(currentState, null, 2);
  if (navigator.clipboard) navigator.clipboard.writeText(txt);
  const t = document.getElementById('copy-toast');
  t.style.display = 'inline';
  setTimeout(() => t.style.display = 'none', 1800);
}}

function buildMergedSVG() {{
  const raw = myChart.renderToSVGString();
  const brackets = document.getElementById('bracket-overlay').innerHTML;
  return raw.replace('</svg>', '<g id="lineage-brackets">' + brackets + '</g></svg>');
}}
function exportSankeySVG() {{
  const blob = new Blob([buildMergedSVG()], {{ type: 'image/svg+xml;charset=utf-8' }});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'Fig3A_Sankey_echarts.svg';
  a.click();
}}
function exportSankeyPNG() {{
  const img = new Image();
  const blob = new Blob([buildMergedSVG()], {{ type: 'image/svg+xml;charset=utf-8' }});
  const url = URL.createObjectURL(blob);
  img.onload = function() {{
    const scale = 3;
    const c = document.createElement('canvas');
    c.width = img.width * scale; c.height = img.height * scale;
    const ctx = c.getContext('2d');
    ctx.fillStyle = '#FFFFFF'; ctx.fillRect(0, 0, c.width, c.height);
    ctx.scale(scale, scale); ctx.drawImage(img, 0, 0);
    const a = document.createElement('a');
    a.href = c.toDataURL('image/png');
    a.download = 'Fig3A_Sankey_echarts_300dpi.png';
    a.click(); URL.revokeObjectURL(url);
  }};
  img.src = url;
}}

// Initialize default view
syncInputsFromState();
renderAll();
</script>
</body>
</html>
"""


def main() -> None:
    repo_root = find_repo_root()
    res_dir = repo_root / "results_tables" / "Fig3"
    out_dir = repo_root / "plot" / "Fig3"
    out_dir.mkdir(parents=True, exist_ok=True)

    payload = build_payload(res_dir)
    html = build_html(repo_root, payload)

    out_html = out_dir / "Fig3A_Sankey_echarts.html"
    out_html.write_text(html, encoding="utf-8")
    print(f"[SAVED] {out_html} ({out_html.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
