#!/usr/bin/env Rscript
# ==============================================================================
# Figure 7A–B (Canonical R Package: ClusterGVis::visCluster)
#   Reconstructs the EXACT locked k=4 clusters from archived matrices (ZERO re-clustering!):
#     - plot/data/Fig7/NP_cluster_membership.csv       & NP_GO_BP_top.csv
#     - plot/data/Fig7/sensory_cluster_membership.csv  & sensory_GO_BP_top.csv
#   CNS Publication Upgrade over default visCluster():
#     1. Single-hue blue pseudotime gradient bar (replaces 40-color rainbow strip)
#     2. Suppresses 40-row sample legend & cluttered bin_1..bin_40 x-axis labels
#     3. Muted CNS 4-cluster palette (#3B6EB5, #619C90, #C95B5B, #A3A67D)
#     4. Crisp RdBu Z-score heatmap scale [-2, 0, 2]
#     5. Fixed legible GO BP text (go.size = 8.5, word_wrap = TRUE, slate ink)
#     6. Highlights dual-core Slc25a38 & Stat6 cleanly on left margin
# Compatible with BOTH camelCase & dot.case ClusterGVis versions!
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(grid)
  library(RColorBrewer)
})

if (!requireNamespace("ClusterGVis", quietly = TRUE) ||
    !requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  stop("Please install/load ClusterGVis and ComplexHeatmap in your R environment before running this script.")
}

suppressPackageStartupMessages({
  library(ClusterGVis)
  library(ComplexHeatmap)
  library(circlize)
})

repo_root <- {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  cands <- c(".", "..", "../..")
  if (length(fa) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(sd, "../.."), file.path(sd, ".."), sd, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "plot/data/Fig7/NP_cluster_membership.csv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

dat_dir <- file.path(repo_root, "plot/data/Fig7")
out_dir <- file.path(repo_root, "plot/Fig7/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Build exact locked ClusterGVis object from archived wide.res (ZERO k-means re-clustering!)
build_locked_ck <- function(membership_csv) {
  wide <- fread(membership_csv, data.table = FALSE)
  bin_cols <- grep("^bin_", names(wide), value = TRUE)
  bin_ord  <- bin_cols[order(as.integer(sub("^bin_", "", bin_cols)))]
  wide <- wide[, c(bin_ord, "gene", "cluster"), drop = FALSE]
  wide$gene <- as.character(wide$gene)
  wide$cluster <- as.integer(wide$cluster)

  cl_counts <- table(wide$cluster)
  wide_ord  <- wide[order(wide$cluster), , drop = FALSE]

  long <- wide_ord %>%
    pivot_longer(cols = all_of(bin_ord), names_to = "cell_type", values_to = "norm_value") %>%
    mutate(
      cell_type = factor(cell_type, levels = bin_ord),
      cluster_name = paste0("cluster ", cluster, " (", as.integer(cl_counts[as.character(cluster)]), ")")
    ) %>%
    as.data.frame()

  # Ensure ordered factor for cluster_name
  cl_lvls <- paste0("cluster ", sort(unique(wide_ord$cluster)), " (",
                    as.integer(cl_counts[as.character(sort(unique(wide_ord$cluster)))]), ")")
  long$cluster_name <- factor(long$cluster_name, levels = cl_lvls)

  list(
    wide.res = wide_ord,
    long.res = long,
    type = "kmeans",
    geneMode = "none",
    geneType = "none"
  )
}

# Version-safe argument dispatcher for ClusterGVis::visCluster()
set_if_supported <- function(arg_list, fm_names, keys, val) {
  hit <- intersect(keys, fm_names)
  if (length(hit) > 0) arg_list[[hit[1]]] <- val
  arg_list
}

render_scope <- function(scope_key, out_prefix, title_txt) {
  mem_csv <- file.path(dat_dir, paste0(scope_key, "_cluster_membership.csv"))
  go_csv  <- file.path(dat_dir, paste0(scope_key, "_GO_BP_top.csv"))

  ck  <- build_locked_ck(mem_csv)
  enr <- fread(go_csv, data.table = FALSE)

  # Normalize GO term table to match both older & newer ClusterGVis schemas
  if (!"id" %in% names(enr) && "group" %in% names(enr)) enr$id <- enr$group
  if (!"term" %in% names(enr) && "Description" %in% names(enr)) enr$term <- enr$Description
  if (!"pval" %in% names(enr) && "pvalue" %in% names(enr)) enr$pval <- enr$pvalue
  enr <- enr %>%
    mutate(
      id = as.character(id),
      term = as.character(term),
      pval = as.numeric(pval)
    ) %>%
    group_by(id) %>%
    slice_head(n = 5) %>%
    ungroup() %>%
    as.data.frame()

  n_bins <- length(grep("^bin_", names(ck$wide.res)))
  n_cl   <- length(unique(ck$wide.res$cluster))

  # Harmonized muted CNS colors
  pt_bar_cols <- colorRampPalette(c("#EBF3FA", "#9DC2E4", "#3B6EB5", "#1E3A5F"))(n_bins)
  cl_cols     <- c("#3B6EB5", "#619C90", "#C95B5B", "#A3A67D", "#62356E", "#6888A8")[seq_len(n_cl)]
  go_cols     <- rep(c("#1E3A5F", "#2D5E55", "#882D2D", "#5E633A"), each = 5)[seq_len(nrow(enr))]

  fm <- names(formals(ClusterGVis::visCluster))
  vargs <- list(object = ck)
  vargs <- set_if_supported(vargs, fm, c("plotType", "plot.type"), "both")
  vargs <- set_if_supported(vargs, fm, c("sample.col", "sampleCol"), pt_bar_cols)
  vargs <- set_if_supported(vargs, fm, c("ctAnno.col", "ctAnnoCol"), cl_cols)
  vargs <- set_if_supported(vargs, fm, c("ht.col.list", "htColList"),
                            list(col_range = c(-2, 0, 2), col_color = c("#2C5E9E", "#FFFFFF", "#B83B3B")))
  vargs <- set_if_supported(vargs, fm, c("markGenes"), intersect(c("Slc25a38", "Stat6"), ck$wide.res$gene))
  vargs <- set_if_supported(vargs, fm, c("markGenes.side", "markGenesSide"), "left")
  vargs <- set_if_supported(vargs, fm, c("line.side", "lineSide"), "left")
  vargs <- set_if_supported(vargs, fm, c("show_row_dend"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("show_column_names"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("column_names_rot"), 45)
  vargs <- set_if_supported(vargs, fm, c("annoTerm.data", "annoTermData"),
                            enr[, intersect(c("id", "term", "pval", "group", "Description", "pvalue"), names(enr)), drop = FALSE])
  vargs <- set_if_supported(vargs, fm, c("go.col", "goCol"), go_cols)
  vargs <- set_if_supported(vargs, fm, c("go.size", "goSize"), 8.5)
  vargs <- set_if_supported(vargs, fm, c("word_wrap", "wordWrap"), TRUE)
  vargs <- set_if_supported(vargs, fm, c("add_new_line", "addNewLine"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("column_title"), title_txt)

  # Suppress 40-bin sample legend via ComplexHeatmap top annotation legend override if supported
  vargs <- set_if_supported(vargs, fm, c("show_legend"), FALSE)

  pdf_out <- file.path(out_dir, paste0(out_prefix, ".pdf"))
  png_out <- file.path(out_dir, paste0(out_prefix, ".png"))

  draw_safe <- function() {
    tryCatch(
      do.call(ClusterGVis::visCluster, vargs),
      error = function(e) {
        message("[ClusterGVis] Full CNS args error (", e$message, "); retrying with clean minimal args...")
        vargs_min <- list(object = ck)
        vargs_min <- set_if_supported(vargs_min, fm, c("plotType", "plot.type"), "both")
        vargs_min <- set_if_supported(vargs_min, fm, c("markGenes"), intersect(c("Slc25a38", "Stat6"), ck$wide.res$gene))
        vargs_min <- set_if_supported(vargs_min, fm, c("markGenes.side", "markGenesSide"), "left")
        vargs_min <- set_if_supported(vargs_min, fm, c("line.side", "lineSide"), "left")
        vargs_min <- set_if_supported(vargs_min, fm, c("show_row_dend"), FALSE)
        vargs_min <- set_if_supported(vargs_min, fm, c("annoTerm.data", "annoTermData"),
                                      enr[, intersect(c("id", "term", "pval"), names(enr)), drop = FALSE])
        do.call(ClusterGVis::visCluster, vargs_min)
      }
    )
  }

  cairo_pdf(pdf_out, width = 12.2, height = 8.4, onefile = FALSE)
  draw_safe()
  dev.off()

  png(png_out, width = 12.2, height = 8.4, units = "in", res = 300, type = "cairo")
  draw_safe()
  dev.off()

  message("[SAVED] ", pdf_out, " & ", png_out)
}

render_scope(
  "NP",
  "Fig7A_NP_ClusterGVis_CNS",
  "A  NP Nociceptors (k = 4; 2,500 genes across 40 pseudotime bins; Slc25a38 & Stat6 in C1, rho = 0.895)"
)

render_scope(
  "sensory",
  "Fig7B_Sensory_ClusterGVis_CNS",
  "B  All Sensory Neurons (k = 4; 2,500 genes across 40 pseudotime bins; Slc25a38 & Stat6 in C3, rho = 0.974)"
)

message("[DONE] Figure 7A-B canonical ClusterGVis panels written to: ", out_dir)
