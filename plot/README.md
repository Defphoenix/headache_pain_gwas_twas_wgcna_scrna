# Publication Figure Plotting Suite (`plot/`)

All scripts in this directory read **strictly from locked repository tables** (`results_tables/` and `plot/data/`) using repository-relative paths only (zero hardcoded machine paths, zero re-clustering of locked clusters, zero synthetic data).

## Canonical Package Architecture (`Fig 2` – `Fig 7`)

| Figure | Script(s) | Canonical Packages | Key Panels & Outputs |
|---|---|---|---|
| **Fig. 2** | `plot/Fig2/plot_fig2.R` | `ggplot2`, `eulerr`, `ggrepel`, `patchwork` | GWAS Manhattan (`n = 589,956`), QQ ($\lambda_{\text{GC}} = 1.158$), 3-method TWAS Euler Venn, 18-tissue TWAS bubble matrix → `plot/Fig2/Figure2_GWAS_TWAS.{pdf,png,svg}` |
| **Fig. 3** | `plot/Fig3/plot_fig3A_sankey_echarts.py`<br>`plot/Fig3/plot_fig3_classic.R` | **Apache ECharts 5**, `forestploter`, `UpSetR` / `ComplexUpset`, `ggplot2` | `3A` causal routing Sankey (`#3B6EB5`/`#C95B5B`/`#62356E` locked theme); `3B` MR & SMR+HEIDI forest; `3C` cross-method UpSet; `3D1–D2` dual-track LocusZoom (`SLC25A38`, `STAT6`) → `plot/Fig3/classic_out/` |
| **Fig. 4** | `plot/Fig4/plot_fig4_classic.R` | `ComplexHeatmap`, `circlize::chordDiagram`, `forestploter`, `ggplot2` | `4A` GTEx v8 54-tissue heatmap (`genes9`, 8/9 present, `ILRUN` NA); `4B1` `genes9` pathway chord (29 links); `4B2` 34-gene FUMA GWAS Catalog (15 traits, `genes9` highlighted); `4C` 8-path brain-IDP mediation forest → `plot/Fig4/classic_out/` |
| **Fig. 5** | `plot/Fig5/plot_fig5_classic.R` | `ggplot2`, `EnhancedVolcano`, `ComplexHeatmap`, `ggalluvial` | `5A` 3-stage PBMC UMAP (`n = 68,990` cells; Leiden → Cell Type → 6 canonical markers); `5B` bulk blood volcano (`Interictal vs Control`, 1,132 DEGs) & 42-sample top-50 + `genes9` heatmap; `5C` dual-platform WGCNA (`3,006` genes / `104` metacells) Sankey; `5D–F` `13.0×` peripheral-to-TG shift → `plot/Fig5/classic_out/` |
| **Fig. 6** | `plot/Fig6/plot_fig6_classic.R`<br>`plot/Fig6/plot_fig6_spatial_realHE.py` | `ggraph` + `igraph`, `ComplexHeatmap` (`anno_lines`), `circlize::chordDiagram`, `ggplot2`, Python `Pillow` (real 10x H&E) | `6D` mouse TG IS/CSD subtype DE; `6E` conserved Reactome dotplot; `6F` dual-hub neuron ego network (**`RAB6B`** sole conserved human–mouse bridge); `6G` 52-gene 100-bin cascade heatmap with top dual-core (bin 77) & bottom 50-gene Mean±SD (bin 92) line annotations; `6H` CellChat global weight (`231.8→182.5→122.1`) + `IS/CSD vs Naive` differential chord diagrams + pathway bubbles; `6I–J` real 10x Visium H&E dark-field + 3× ROI insets (`S1–S4`) + slice-independent Gaussian density contours → `plot/Fig6/classic_out/` |
| **Fig. 7** | `plot/Fig7/plot_fig7_clustergvis_classic.R` | `ClusterGVis::visCluster`, `ComplexHeatmap`, `circlize` | `7A` NP nociceptors (`k = 4`, 2,500 genes × 40 bins; `Slc25a38` & `Stat6` in `C1`, $\rho = 0.895$) & `7B` All sensory neurons (`C3`, $\rho = 0.974$) reconstructed directly from locked cluster memberships with monochrome pseudotime bar, muted CNS palette, and wrapped GO BP annotations → `plot/Fig7/classic_out/` |

## One-Command Execution (Linux Server)

```bash
bash plot/run_all_classic_plots.sh
```

To point to a specific conda R/Python environment (e.g., where `ClusterGVis`, `ComplexHeatmap`, `circlize`, `EnhancedVolcano`, `forestploter`, `ggraph`, `ggalluvial`, and `UpSetR` are installed):

```bash
RSCRIPT_BIN=/path/to/conda/envs/r_plot/bin/Rscript \
PYTHON_BIN=/path/to/conda/envs/py_plot/bin/python \
bash plot/run_all_classic_plots.sh
```

> **Note on `plot/Fig*/plot_fig*.R` vs `plot/Fig*/plot_fig*_classic.R`**:
> The original `plot_fig3.R`–`plot_fig7.R` lightweight `ggplot2` baseline scripts are preserved alongside the upgraded canonical-package `plot_fig*_classic.R` scripts so both versions remain reproducible.
