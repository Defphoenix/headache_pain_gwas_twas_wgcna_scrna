#!/usr/bin/env bash
# ==============================================================================
# Master Runner for Canonical-Package Publication Figures (Fig 2 - Fig 7)
# Usage:
#   bash plot/run_all_classic_plots.sh
# Optional environment overrides:
#   RSCRIPT_BIN=/path/to/Rscript PYTHON_BIN=/path/to/python3 bash plot/run_all_classic_plots.sh
# ==============================================================================
set -u

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

cd "$REPO_ROOT" || exit 1

echo "========================================================================"
echo " Migraine Multi-Omics — Canonical-Package Figure Suite (Fig 2 - Fig 7)"
echo " Repo root : $REPO_ROOT"
echo " Rscript   : $(command -v "$RSCRIPT_BIN" || echo "$RSCRIPT_BIN")"
echo " Python    : $(command -v "$PYTHON_BIN" || echo "$PYTHON_BIN")"
echo "========================================================================"

FAIL_COUNT=0

run_step() {
  local label="$1"
  shift
  echo ""
  echo ">>> [$label] Running: $*"
  if "$@"; then
    echo "<<< [$label] OK"
  else
    echo "<<< [$label] FAILED (exit=$?)"
    FAIL_COUNT=$((FAIL_COUNT + 1))
  fi
}

# Pre-flight R package summary (informational only)
"$RSCRIPT_BIN" -e '
pkgs <- c("ggplot2","patchwork","ggrepel","eulerr","data.table","dplyr","tidyr",
          "ComplexHeatmap","circlize","forestploter","UpSetR","ComplexUpset",
          "EnhancedVolcano","ggalluvial","ggraph","igraph","ClusterGVis")
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
cat("[R PKG CHECK] Installed :", paste(pkgs[ok], collapse=", "), "\n")
if (any(!ok)) cat("[R PKG CHECK] Missing   :", paste(pkgs[!ok], collapse=", "), "\n")
' || true

# Fig 2: GWAS Manhattan + QQ + Venn (eulerr) + TWAS Bubble (ggplot2 + patchwork)
run_step "Fig2 (R: ggplot2 + eulerr + ggrepel + patchwork)" \
  "$RSCRIPT_BIN" "plot/Fig2/plot_fig2.R"

# Fig 3A: Locked Apache ECharts 5 Causal Routing Sankey
if [ -f "plot/Fig3/plot_fig3A_sankey_echarts.py" ]; then
  run_step "Fig3A (Python + Apache ECharts 5)" \
    "$PYTHON_BIN" "plot/Fig3/plot_fig3A_sankey_echarts.py"
fi

# Fig 3B-D: forestploter + UpSetR + Dual-Track LocusZoom
run_step "Fig3B-D (R: forestploter + UpSetR + ggplot2 LocusZoom)" \
  "$RSCRIPT_BIN" "plot/Fig3/plot_fig3_classic.R"

# Fig 4: ComplexHeatmap GTEx + circlize Chord + GWAS Catalog + forestploter Mediation
run_step "Fig4 (R: ComplexHeatmap + circlize + forestploter)" \
  "$RSCRIPT_BIN" "plot/Fig4/plot_fig4_classic.R"

# Fig 5: 3-Stage PBMC UMAP + EnhancedVolcano + ComplexHeatmap + ggalluvial WGCNA
run_step "Fig5 (R: EnhancedVolcano + ComplexHeatmap + ggalluvial)" \
  "$RSCRIPT_BIN" "plot/Fig5/plot_fig5_classic.R"

# Fig 6D-H: ggraph Ego Network + ComplexHeatmap 100-Bin Cascade + CellChat circlize
run_step "Fig6D-H (R: ggraph + ComplexHeatmap + circlize CellChat)" \
  "$RSCRIPT_BIN" "plot/Fig6/plot_fig6_classic.R"

# Fig 6I-J: Real 10x Visium H&E Dark-Field + Slice-Independent Gaussian Density
run_step "Fig6I-J (Python + PIL: Real 10x Visium H&E)" \
  "$PYTHON_BIN" "plot/Fig6/plot_fig6_spatial_realHE.py"

# Fig 7A-B: Authentic R ClusterGVis::visCluster (locked k=4, zero re-clustering)
run_step "Fig7A-B (R: ClusterGVis::visCluster)" \
  "$RSCRIPT_BIN" "plot/Fig7/plot_fig7_clustergvis_classic.R"

echo ""
echo "========================================================================"
if [ "$FAIL_COUNT" -eq 0 ]; then
  echo " ALL STEPS COMPLETED SUCCESSFULLY!"
else
  echo " FINISHED WITH $FAIL_COUNT FAILED STEP(S). Inspect logs above."
fi
echo " Outputs: plot/Fig{2..7}/classic_out/ (and plot/Fig2/)"
echo "========================================================================"
exit "$FAIL_COUNT"
