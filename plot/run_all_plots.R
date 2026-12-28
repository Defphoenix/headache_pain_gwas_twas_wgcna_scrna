#!/usr/bin/env Rscript
# ==============================================================================
# Master Reproducible Figure Runner (Figures 2–7)
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + pheatmap RdYlBu + Native WGCNA)
# Usage        : Rscript plot/run_all_plots.R
# ==============================================================================

repo_root <- {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  cand <- c(".", "..")
  if (length(file_arg) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
    cand <- c(file.path(sd, ".."), sd, cand)
  }
  hit <- cand[vapply(cand, function(d) file.exists(file.path(d, "plot/theme_cns.R")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

scripts <- c(
  "plot/Fig2/plot_fig2.R",
  "plot/Fig3/plot_fig3.R",
  "plot/Fig4/plot_fig4.R",
  "plot/Fig5/plot_fig5.R",
  "plot/Fig6/plot_fig6.R",
  "plot/Fig7/plot_fig7.R"
)

t0 <- proc.time()
for (s in scripts) {
  cat("\n============================================================\n")
  cat("Running:", s, "\n")
  cat("============================================================\n")
  full_s <- file.path(repo_root, s)
  status <- system2(file.path(R.home("bin"), "Rscript"), args = shQuote(full_s))
  if (status != 0) stop("Figure script failed with exit code ", status, ": ", s)
}
elapsed <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("\nALL 6 MAIN FIGURES (Fig. 2–Fig. 7) REPRODUCED SUCCESSFULLY IN %.1f s.\n", elapsed))
