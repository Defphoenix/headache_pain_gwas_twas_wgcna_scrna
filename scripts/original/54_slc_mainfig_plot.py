#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
import os
"""4-panel main figure for SLC25A38 mouse TG NP story."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
BASE = ROOT / "data/08_results/25_keygene_mechanism/03_independent/mouse_TG_NP_SLC_boost"
OUT = BASE / "improved_vko"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

pb_ctr = pd.read_csv(BASE / "np_pseudobulk/NP_pseudobulk_contrasts.tsv", sep="\t")
mod_ctr = pd.read_csv(BASE / "modules/NP_module_contrasts.tsv", sep="\t")
slc = pb_ctr[pb_ctr.gene_human == "SLC25A38"].iloc[0]
ox = mod_ctr[mod_ctr.module == "OXPHOS"].iloc[0]

panelA = pd.read_csv(OUT / "panelA_Slc25a38_pct_by_subtype.tsv", sep="\t")
panelB = pd.read_csv(OUT / "panelB_NP_pseudobulk_Slc25a38.tsv", sep="\t")
panelC = pd.read_csv(OUT / "panelC_NP_OXPHOS_module_pb.tsv", sep="\t")
panelD = pd.read_csv(OUT / "panelD_improved_strat_all_models.tsv", sep="\t")
corrD = pd.read_csv(OUT / "panelD_expressor_partial_corr.tsv", sep="\t")

focus = ["Naive", "IS", "CSD"]
cols = ["#4575b4", "#fdae61", "#d73027"]


def stars(p):
    if pd.isna(p):
        return "n.s."
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


def simple_box(ax, groups, labels, colors):
    positions = list(range(1, len(groups) + 1))
    bp = ax.boxplot(
        groups,
        positions=positions,
        widths=0.55,
        patch_artist=True,
        showfliers=False,
    )
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.75)
    rng = np.random.default_rng(1)
    for i, y in enumerate(groups):
        ax.scatter(
            np.full(len(y), i + 1) + rng.normal(0, 0.04, size=len(y)),
            y,
            color="black",
            s=18,
            zorder=3,
        )
    ax.set_xticks(positions)
    ax.set_xticklabels(labels)
    return bp


fig = plt.figure(figsize=(12.5, 9.5), facecolor="white")
gs = GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.38)

# A
ax = fig.add_subplot(gs[0, 0])
A = panelA.sort_values("pct_expr", ascending=True)
colors_a = ["#2c7bb6" if c == "neuron" else "#bdbdbd" for c in A["class"]]
ax.barh(A["subtype"], A["pct_expr"], color=colors_a, edgecolor="none")
ax.set_xlabel("% nuclei expressing Slc25a38")
ax.set_title("A  Mouse TG subtype map", loc="left", fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(
    handles=[Patch(color="#2c7bb6", label="neuron"), Patch(color="#bdbdbd", label="non-neuron")],
    frameon=False,
    fontsize=8,
    loc="lower right",
)

# B
ax = fig.add_subplot(gs[0, 1])
B = panelB[panelB.model.isin(focus)].copy()
groups = [B.loc[B.model == m, "mean_logcpm"].to_numpy() for m in focus]
simple_box(ax, groups, focus, cols)
ymax = max(np.max(g) for g in groups)
y1, y2 = ymax * 1.08, ymax * 1.20
ax.plot([1, 2], [y1, y1], color="k", lw=0.8)
ax.text(1.5, y1 * 1.01, stars(slc.padj_NvIS), ha="center", fontsize=9)
ax.plot([1, 3], [y2, y2], color="k", lw=0.8)
ax.text(2.0, y2 * 1.01, stars(slc.padj_NvCSD), ha="center", fontsize=9)
ax.set_ylabel("Slc25a38 mean log1p(CP10k)\n(NP sample pseudobulk)")
ax.set_title("B  NP disease-model contrast (PRIMARY)", loc="left", fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.text(
    0.02,
    0.98,
    f"BH padj IS={slc.padj_NvIS:.3g}; CSD={slc.padj_NvCSD:.3g}\n"
    f"n={int(slc.n_Naive)}/{int(slc.n_IS)}/{int(slc.n_CSD)}",
    transform=ax.transAxes,
    va="top",
    fontsize=8,
)

# C
ax = fig.add_subplot(gs[1, 0])
C = panelC[panelC.model.isin(focus)].copy()
groups = [C.loc[C.model == m, "mean_module_logcpm"].to_numpy() for m in focus]
simple_box(ax, groups, focus, cols)
ymax = max(np.max(g) for g in groups)
y1, y2 = ymax * 1.08, ymax * 1.20
ax.plot([1, 2], [y1, y1], color="k", lw=0.8)
ax.text(1.5, y1 * 1.01, stars(ox.padj_NvIS), ha="center", fontsize=9)
ax.plot([1, 3], [y2, y2], color="k", lw=0.8)
ax.text(2.0, y2 * 1.01, stars(ox.padj_NvCSD), ha="center", fontsize=9)
ax.set_ylabel("OXPHOS module score\n(NP sample mean)")
ax.set_title("C  NP OXPHOS program (SUPPORT)", loc="left", fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.text(
    0.02,
    0.98,
    f"BH padj IS={ox.padj_NvIS:.3g}; CSD={ox.padj_NvCSD:.3g}",
    transform=ax.transAxes,
    va="top",
    fontsize=8,
)

# D
ax = fig.add_subplot(gs[1, 1])
met = panelD[panelD.type == "MET_module"].copy()
x = np.arange(len(met))
bar_cols = ["#1a9850" if p < 0.05 else "#91bfdb" for p in met.padj]
ax.bar(x, met.delta, color=bar_cols, edgecolor="none", width=0.65)
ax.axhline(0, color="k", lw=0.6)
ax.set_xticks(x)
ax.set_xticklabels(met.feature, rotation=25, ha="right")
ax.set_ylabel("Δ module (high − low Slc25a38)\nNP expressors, depth-matched")
ax.set_title("D  Improved in-silico stratification", loc="left", fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
for i, r in enumerate(met.itertuples()):
    ax.text(
        i,
        r.delta + (0.002 if r.delta >= 0 else -0.004),
        stars(r.padj),
        ha="center",
        va="bottom" if r.delta >= 0 else "top",
        fontsize=8,
    )
rox = corrD[corrD.comparison == "Slc25a38_vs_OXPHOS_resid_nCount"].iloc[0]
rhe = corrD[corrD.comparison == "Slc25a38_vs_Heme_resid_nCount"].iloc[0]
ax.text(
    0.98,
    0.98,
    "Among Slc25a38>0 NP cells:\n"
    f"partial r(OXPHOS|nCount)={rox.pearson_r:.3f} ({stars(rox.pval)})\n"
    f"partial r(Heme|nCount)={rhe.pearson_r:.3f} ({stars(rhe.pval)})\n"
    "→ coexpression not retained after\n"
    "depth control; rely on B–C.",
    transform=ax.transAxes,
    ha="right",
    va="top",
    fontsize=7.5,
    bbox=dict(boxstyle="round,pad=0.3", facecolor="#f7f7f7", edgecolor="#cccccc"),
)

fig.suptitle(
    "SLC25A38 in mouse trigeminal ganglion NP neurons (GSE197289)",
    fontsize=13,
    fontweight="bold",
    y=0.995,
)
out_png = FIG / "Fig_SLC25A38_mouse_TG_NP_main4panel.png"
out_pdf = FIG / "Fig_SLC25A38_mouse_TG_NP_main4panel.pdf"
fig.savefig(out_png, dpi=300, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
plt.close()
print("wrote", out_png)
print("wrote", out_pdf)

(FIG / "Fig_SLC25A38_mouse_TG_NP_main4panel_legend.txt").write_text(
    "Panel A: percent TG subtypes with Slc25a38 detected (NP highest among neurons).\n"
    f"Panel B (PRIMARY): NP sample pseudobulk; Naive vs IS/CSD BH padj="
    f"{slc.padj_NvIS:.3g}/{slc.padj_NvCSD:.3g}.\n"
    f"Panel C (SUPPORT): NP OXPHOS module; BH padj={ox.padj_NvIS:.3g}/{ox.padj_NvCSD:.3g}.\n"
    "Panel D: improved stratification (expressors-only + nCount-bin match); "
    "MET module deltas n.s.; depth-residual partial correlations n.s. "
    "Not a wet-lab KO; do not use as causal evidence.\n"
)
print("legend ok")
