#!/usr/bin/env Rscript
# ==============================================================================
# Figure 7A-B (Canonical R Package: ClusterGVis::visCluster — Polished CNS)
#   Reconstructs EXACT locked k=4 clusters from archived matrices (ZERO re-clustering!):
#     - plot/data/Fig7/NP_cluster_membership.csv       & NP_GO_BP_top.csv
#     - plot/data/Fig7/sensory_cluster_membership.csv  & sensory_GO_BP_top.csv
#   Visual QA fixes applied for ClusterGVis 0.99.12:
#     1. Strictly 3-column annoTerm.data (id, term, pval) -> eliminates "No more than 4 columns"
#     2. word_wrap = FALSE + clean 46-char truncated terms -> each GO BP term on its OWN line!
#     3. add.sampleanno = FALSE -> removes cluttered 40-row bin_1..bin_40 sample legend!
#     4. Muted CNS 4-cluster palette (#3B6EB5, #619C90, #C95B5B, #A3A67D) & RdBu [-2, 0, 2]
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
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
    script_dir <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(script_dir, "../.."), file.path(script_dir, ".."), script_dir, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "plot/data/Fig7/NP_cluster_membership.csv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

dat_dir <- file.path(repo_root, "plot/data/Fig7")
out_dir <- file.path(repo_root, "plot/Fig7/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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

set_if_supported <- function(arg_list, fm_names, keys, val) {
  hit <- intersect(keys, fm_names)
  if (length(hit) > 0) arg_list[[hit[1]]] <- val
  arg_list
}

render_scope <- function(scope_key, out_prefix, title_txt) {
  mem_csv <- file.path(dat_dir, paste0(scope_key, "_cluster_membership.csv"))
  go_csv  <- file.path(dat_dir, paste0(scope_key, "_GO_BP_top.csv"))

  ck  <- build_locked_ck(mem_csv)
  enr_raw <- fread(go_csv, data.table = FALSE)

  # STRICTLY 3-column GO table (id, term, pval) -> eliminates "No more than 4 columns"!
  id_col <- intersect(c("id", "group"), names(enr_raw))[1]
  tm_col <- intersect(c("term", "Description"), names(enr_raw))[1]
  pv_col <- intersect(c("pval", "pvalue"), names(enr_raw))[1]

  enr3 <- tibble(
    id   = as.character(enr_raw[[id_col]]),
    term = str_trunc(as.character(enr_raw[[tm_col]]), 46),
    pval = as.numeric(enr_raw[[pv_col]])
  ) %>%
    group_by(id) %>%
    slice_head(n = 5) %>%
    ungroup() %>%
    as.data.frame()

  n_cl <- length(unique(ck$wide.res$cluster))
  cl_cols <- c("#3B6EB5", "#619C90", "#C95B5B", "#A3A67D", "#62356E", "#6888A8")[seq_len(n_cl)]
  go_cols <- rep(c("#1E3A5F", "#2D5E55", "#882D2D", "#5E633A"), each = 5)[seq_len(nrow(enr3))]

  fm <- names(formals(ClusterGVis::visCluster))
  vargs <- list(object = ck)
  vargs <- set_if_supported(vargs, fm, c("plotType", "plot.type"), "both")
  # Suppress cluttered 40-row bin_1..bin_40 top sample annotation & legend!
  vargs <- set_if_supported(vargs, fm, c("add.sampleanno", "addSampleAnno"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("ctAnno.col", "ctAnnoCol"), cl_cols)
  vargs <- set_if_supported(vargs, fm, c("ht.col.list", "htColList"),
                            list(col_range = c(-2, 0, 2), col_color = c("#2C5E9E", "#FFFFFF", "#B83B3B")))
  vargs <- set_if_supported(vargs, fm, c("markGenes"), intersect(c("Slc25a38", "Stat6"), ck$wide.res$gene))
  vargs <- set_if_supported(vargs, fm, c("markGenes.side", "markGenesSide"), "left")
  vargs <- set_if_supported(vargs, fm, c("line.side", "lineSide"), "left")
  vargs <- set_if_supported(vargs, fm, c("show_row_dend"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("show_column_names"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("annoTerm.data", "annoTermData"), enr3)
  vargs <- set_if_supported(vargs, fm, c("go.col", "goCol"), go_cols)
  vargs <- set_if_supported(vargs, fm, c("go.size", "goSize"), 8.0)
  # word_wrap = FALSE keeps each GO term on its own clean horizontal line in ClusterGVis 0.99.12!
  vargs <- set_if_supported(vargs, fm, c("word_wrap", "wordWrap"), FALSE)
  vargs <- set_if_supported(vargs, fm, c("column_title"), title_txt)

  pdf_out <- file.path(out_dir, paste0(out_prefix, ".pdf"))
  png_out <- file.path(out_dir, paste0(out_prefix, ".png"))

  draw_safe <- function() {
    tryCatch(
      do.call(ClusterGVis::visCluster, vargs),
      error = function(e) {
        message("[ClusterGVis] Full CNS args error (", e$message, "); retrying minimal...")
        vargs_min <- list(object = ck)
        vargs_min <- set_if_supported(vargs_min, fm, c("plotType", "plot.type"), "both")
        vargs_min <- set_if_supported(vargs_min, fm, c("add.sampleanno", "addSampleAnno"), FALSE)
        vargs_min <- set_if_supported(vargs_min, fm, c("markGenes"), intersect(c("Slc25a38", "Stat6"), ck$wide.res$gene))
        vargs_min <- set_if_supported(vargs_min, fm, c("markGenes.side", "markGenesSide"), "left")
        vargs_min <- set_if_supported(vargs_min, fm, c("line.side", "lineSide"), "left")
        vargs_min <- set_if_supported(vargs_min, fm, c("show_row_dend"), FALSE)
        vargs_min <- set_if_supported(vargs_min, fm, c("annoTerm.data", "annoTermData"), enr3)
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
  "A  NP Nociceptors (k = 4; 2,500 genes x 40 pseudotime bins; Slc25a38 & Stat6 in C1, rho = 0.895)"
)

render_scope(
  "sensory",
  "Fig7B_Sensory_ClusterGVis_CNS",
  "B  All Sensory Neurons (k = 4; 2,500 genes x 40 pseudotime bins; Slc25a38 & Stat6 in C3, rho = 0.974)"
)

message("[DONE] Figure 7A-B polished canonical ClusterGVis panels written to: ", out_dir)
