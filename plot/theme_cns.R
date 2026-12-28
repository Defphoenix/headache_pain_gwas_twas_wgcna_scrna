# ==============================================================================
# Shared CNS Publication Theme & Palette System (Layout 1 + Palette P3)
# ------------------------------------------------------------------------------
# Architecture : Layout 1 — Nature Genetics Modular Multi-Track
#                (theme_classic open axes, outward ticks, sharp tile edges,
#                 aligned marginal tracks, patchwork tags)
# Color System : Palette P3 — Pure R Package Built-in Defaults FIRST
#                * Semantic accents (only where tools cannot auto-infer):
#                    RColorBrewer::brewer.pal(9, "Set1")
#                * Heatmaps (ComplexHeatmap / pheatmap / ClusterGVis):
#                    rev(RColorBrewer::brewer.pal(11, "RdYlBu")) [pheatmap default]
#                * WGCNA modules:
#                    Native WGCNA::labels2colors R standard color names
#                * Manhattan / LocusZoom / Seurat / viridis / enrichplot:
#                    Authentic package/domain canonical defaults
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(RColorBrewer)
  library(viridisLite)
  library(scales)
  library(ragg)
})

# ------------------------------------------------------------------------------
# 1. Minimal Semantic Custom Palette (RColorBrewer::Set1 — zero arbitrary hex)
# ------------------------------------------------------------------------------
.set1 <- RColorBrewer::brewer.pal(9, "Set1")

PAL_SEMANTIC <- list(
  slc        = .set1[1],   # #E41A1C  SLC25A38 / Strict / IS / Primary highlight
  stat6      = .set1[2],   # #377EB8  STAT6 / Suggestive / CSD / Secondary highlight
  protective = .set1[3],   # #4DAF4A  Other protective MR genes / Mitochondrial
  purple     = .set1[4],   # #984EA3  Lead SNP diamond / Golgi-ER / Vascular
  orange     = .set1[5],   # #FF7F00  Soft (PP.H4>=0.45) / Secondary highlight
  brown      = .set1[7],   # #A65628  Auxiliary category
  pink       = .set1[8],   # #F781BF  Auxiliary category
  neutral    = .set1[9],   # #999999  Risk / Reference / Background
  light_bg   = "#D9D9D9",  # Non-significant / Fail subtle fill
  pale_bg    = "#F2F2F2",  # Not tested / Empty matrix tile
  ink        = "#111827",  # Axis lines & primary text
  sub_ink    = "#374151"   # Secondary axis labels
)

# ------------------------------------------------------------------------------
# 2. Tool / Package Native Default Palettes
# ------------------------------------------------------------------------------

# pheatmap / ComplexHeatmap default diverging scale (RdYlBu reversed)
PAL_HEATMAP_DIV <- rev(RColorBrewer::brewer.pal(11, "RdYlBu"))

# Alternative classic RdBu (for enrichment / log2FC when distinct from Z-score)
PAL_HEATMAP_RDBU <- rev(RColorBrewer::brewer.pal(11, "RdBu"))

# Seurat default DotPlot / FeaturePlot continuous scales
PAL_SEURAT_DOT <- c("#E5E7EB", "#377EB8", "#08306B")
PAL_VIRIDIS    <- viridisLite::viridis(100)

# Authentic WGCNA::labels2colors native color names
PAL_WGCNA_RAW <- c(
  turquoise = "turquoise",
  blue      = "blue",
  brown     = "brown",
  yellow    = "yellow",
  green     = "green",
  red       = "red",
  black     = "black",
  pink      = "pink",
  magenta   = "magenta",
  grey      = "grey75"
)

# qqman classic alternating chromosome colors
PAL_MANHATTAN <- c("#2C3E50", "#7F8C8D")

# LocusZoom canonical 5-tier LD r^2 scale (international GWAS consensus)
PAL_LOCUSZOOM_LD <- c(
  "0.8–1.0" = "#D7191C",   # Red
  "0.6–0.8" = "#FDAE61",   # Orange
  "0.4–0.6" = "#4DAF4A",   # Green
  "0.2–0.4" = "#56B4E9",   # Sky blue
  "0.0–0.2" = "#2B5C8F",   # Dark navy
  "Lead"    = "#984EA3",   # Purple diamond
  "NA"      = "#BDBDBD"    # Missing LD
)

# Disease & perturbation groups (Set1-aligned)
PAL_PBMC_GROUP <- c(
  HC    = "#999999",
  MI    = "#FB8072",
  VM    = "#FDB462",
  MI_VM = "#E41A1C",
  MD    = "#377EB8"
)

PAL_MODEL <- c(
  Naive   = "#999999",
  Control = "#BDBDBD",
  IS      = "#E41A1C",
  CSD     = "#377EB8"
)

# ------------------------------------------------------------------------------
# 3. Layout 1 Master ggplot2 Theme (Nature Genetics Modular Multi-Track)
# ------------------------------------------------------------------------------
theme_cns <- function(base_size = 8.0, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.background     = element_rect(fill = "#FFFFFF", color = NA),
      panel.background    = element_rect(fill = "#FFFFFF", color = NA),
      axis.line           = element_line(color = PAL_SEMANTIC$ink, linewidth = 0.42),
      axis.ticks          = element_line(color = PAL_SEMANTIC$ink, linewidth = 0.38),
      axis.ticks.length   = unit(2.2, "pt"),
      axis.text           = element_text(color = "#1F2937", size = base_size * 0.88),
      axis.title          = element_text(color = PAL_SEMANTIC$ink, size = base_size * 0.96, face = "bold"),
      plot.title          = element_text(color = PAL_SEMANTIC$ink, size = base_size * 1.05, face = "bold",
                                         hjust = 0, margin = margin(b = 3)),
      plot.subtitle       = element_text(color = "#4B5563", size = base_size * 0.85, hjust = 0, margin = margin(b = 3)),
      plot.title.position = "plot",
      strip.background    = element_blank(),
      strip.text          = element_text(color = PAL_SEMANTIC$ink, size = base_size * 0.92, face = "bold"),
      legend.background   = element_blank(),
      legend.key          = element_blank(),
      legend.title        = element_text(color = PAL_SEMANTIC$ink, size = base_size * 0.88, face = "bold"),
      legend.text         = element_text(color = "#1F2937", size = base_size * 0.84),
      legend.key.size     = unit(8, "pt"),
      plot.margin         = margin(4, 6, 4, 5)
    )
}

# Helper to finalize a patchwork figure with guaranteed bold uppercase A, B, C tags
finalize_cns_fig <- function(pw, tag_levels = "A") {
  (pw + plot_annotation(
    tag_levels = tag_levels,
    theme = theme(
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      plot.margin     = margin(5, 5, 5, 5)
    )
  )) & theme(plot.tag = element_text(size = 12, face = "bold", color = PAL_SEMANTIC$ink))
}

# ------------------------------------------------------------------------------
# 4. Standard Multi-Format Figure Exporter (PNG 300 DPI + PDF + SVG)
# ------------------------------------------------------------------------------
save_cns_fig <- function(plot_obj, out_prefix, width_mm = 210, height_mm = 180, dpi = 300) {
  dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
  png_path <- paste0(out_prefix, ".png")
  pdf_path <- paste0(out_prefix, ".pdf")
  svg_path <- paste0(out_prefix, ".svg")

  # High-res raster PNG via ragg
  ragg::agg_png(png_path, width = width_mm, height = height_mm, units = "mm", res = dpi, background = "#FFFFFF")
  print(plot_obj)
  dev.off()

  # Publication vector PDF via cairo_pdf (fallback to pdf)
  tryCatch({
    grDevices::cairo_pdf(pdf_path, width = width_mm / 25.4, height = height_mm / 25.4, bg = "#FFFFFF")
    print(plot_obj)
    dev.off()
  }, error = function(e) {
    grDevices::pdf(pdf_path, width = width_mm / 25.4, height = height_mm / 25.4, bg = "#FFFFFF")
    print(plot_obj)
    dev.off()
  })

  # Editable vector SVG via svglite (fallback to base svg)
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(svg_path, width = width_mm / 25.4, height = height_mm / 25.4, bg = "#FFFFFF")
    print(plot_obj)
    dev.off()
  } else {
    grDevices::svg(svg_path, width = width_mm / 25.4, height = height_mm / 25.4, bg = "#FFFFFF")
    print(plot_obj)
    dev.off()
  }

  cat(sprintf("[SAVED] %s (.png %.0f KB | .pdf %.0f KB | .svg %.0f KB)\n",
              basename(out_prefix),
              file.info(png_path)$size / 1024,
              file.info(pdf_path)$size / 1024,
              file.info(svg_path)$size / 1024))
}

# Portable repository root resolver (works from repo root or any plot/ subdir)
find_repo_root <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  cand <- c(".", "..", "../..")
  if (length(file_arg) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
    cand <- c(script_dir, file.path(script_dir, ".."), file.path(script_dir, "../.."), cand)
  }
  for (d in unique(cand)) {
    if (dir.exists(file.path(d, "results_tables")) && dir.exists(file.path(d, "plot"))) {
      return(normalizePath(d, winslash = "/"))
    }
  }
  stop("Cannot locate repository root containing results_tables/ and plot/.")
}
