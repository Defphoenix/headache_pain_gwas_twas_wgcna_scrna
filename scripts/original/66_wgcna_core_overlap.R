#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Cross-compare bulk WGCNA vs PBMC metacell WGCNA.
# The sc path below is the historical export directory name. The network is
# WGCNA::blockwiseModules on sample x cell-type metacells, not the hdWGCNA R package.
suppressPackageStartupMessages({
  library(WGCNA)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
out_root <- Sys.getenv("MIGRAINE_OUT_ROOT", unset = "")
bulk_env <- Sys.getenv("MIGRAINE_BULK_MODULE_DIR", unset = "")
sc_env <- Sys.getenv("MIGRAINE_PBMC_MODULE_DIR", unset = "")
BULK <- if (nzchar(bulk_env)) bulk_env else file.path(ROOT, "data/08_results/19_bulk_network/02_WGCNA_official")
SC <- if (nzchar(sc_env)) sc_env else file.path(ROOT, "data/08_results/22_scRNA_GSE269117/10_hdWGCNA")
if (nzchar(out_root)) {
  OUT <- file.path(out_root, "fig_exports/Fig5G_wgcna/overlap")
  OUT2 <- file.path(out_root, "wgcna_bulk_sc_overlap")
} else {
  OUT <- file.path(ROOT, "fig_exports/Fig5G_wgcna/overlap")
  OUT2 <- file.path(ROOT, "data/08_results/26_wgcna_bulk_sc_overlap")
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT2, recursive = TRUE, showWarnings = FALSE)

GENES11 <- c(
  "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "LYVE1", "REEP3",
  "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1", "LRP1"
)

bulk_gm <- read.delim(file.path(BULK, "gene_module.tsv"), stringsAsFactors = FALSE)
sc_gm <- read.delim(file.path(SC, "gene_module.tsv"), stringsAsFactors = FALSE)
bulk_core <- read.delim(file.path(BULK, "core_genes_module_membership.tsv"), stringsAsFactors = FALSE)
sc_core <- read.delim(file.path(SC, "core_genes_module_membership.tsv"), stringsAsFactors = FALSE)

# merge core table
m <- merge(bulk_core, sc_core, by = "gene", suffixes = c("_bulk", "_sc"), all = TRUE)
m$same_color_name <- !is.na(m$module_color_bulk) & !is.na(m$module_color_sc) &
  (m$module_color_bulk == m$module_color_sc)
# co-occurrence: genes that share bulk module AND share sc module with another core gene
write.table(m, file.path(OUT, "core_genes_bulk_vs_sc_modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(m, file.path(OUT2, "core_genes_bulk_vs_sc_modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Module overlap among shared genes
common <- intersect(bulk_gm$gene, sc_gm$gene)
message("shared genes in both networks: ", length(common))
b <- bulk_gm[bulk_gm$gene %in% common, ]
s <- sc_gm[sc_gm$gene %in% common, ]
b <- b[match(common, b$gene), ]
s <- s[match(common, s$gene), ]

b_mods <- sort(unique(b$module_color))
s_mods <- sort(unique(s$module_color))
# exclude grey
b_mods <- setdiff(b_mods, "grey")
s_mods <- setdiff(s_mods, "grey")

ov <- matrix(0, nrow = length(b_mods), ncol = length(s_mods), dimnames = list(paste0("bulk_", b_mods), paste0("sc_", s_mods)))
pv <- ov
n_all <- length(common)
for (i in seq_along(b_mods)) {
  for (j in seq_along(s_mods)) {
    gb <- b$gene[b$module_color == b_mods[i]]
    gs <- s$gene[s$module_color == s_mods[j]]
    k <- length(intersect(gb, gs))
    ov[i, j] <- k
    # hypergeometric
    pv[i, j] <- phyper(k - 1, length(gb), n_all - length(gb), length(gs), lower.tail = FALSE)
  }
}
ov_df <- as.data.frame(as.table(ov))
names(ov_df) <- c("bulk_module", "sc_module", "n_overlap")
pv_df <- as.data.frame(as.table(pv))
names(pv_df) <- c("bulk_module", "sc_module", "p_hyper")
ov_df$p_hyper <- pv_df$p_hyper
ov_df$padj_bh <- p.adjust(ov_df$p_hyper, method = "BH")
write.table(ov_df, file.path(OUT, "module_overlap_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ov_df, file.path(OUT2, "module_overlap_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Jaccard
jac <- ov
for (i in seq_along(b_mods)) {
  for (j in seq_along(s_mods)) {
    gb <- b$gene[b$module_color == b_mods[i]]
    gs <- s$gene[s$module_color == s_mods[j]]
    u <- length(union(gb, gs))
    jac[i, j] <- if (u == 0) 0 else length(intersect(gb, gs)) / u
  }
}

png(file.path(OUT, "04_bulk_sc_module_overlap_grid.png"), width = 1200, height = 1000, res = 120)
# scale for viz
M <- log1p(ov)
textMatrix <- matrix(as.character(ov), nrow = nrow(ov), ncol = ncol(ov))
# mark significant
sig <- pv < 0.05
textMatrix[sig] <- paste0(textMatrix[sig], "*")
par(mar = c(10, 12, 4, 2))
labeledHeatmap(
  Matrix = M,
  xLabels = colnames(ov),
  yLabels = rownames(ov),
  colorLabels = FALSE,
  colors = blueWhiteRed(50)[26:50],
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.45,
  main = "Bulk × PBMC module gene overlap (count; * p_hyper<0.05)"
)
dev.off()
file.copy(file.path(OUT, "04_bulk_sc_module_overlap_grid.png"),
          file.path(OUT2, "04_bulk_sc_module_overlap_grid.png"), overwrite = TRUE)

# which core genes co-cluster
core_in <- m[which(m$in_network_bulk %in% TRUE | m$in_network_bulk == TRUE), ]
# pair summary
pairs <- list()
for (col in na.omit(unique(m$module_color_bulk))) {
  gs <- m$gene[!is.na(m$module_color_bulk) & m$module_color_bulk == col & m$in_network_bulk == TRUE]
  if (length(gs) >= 2) {
    pairs[[length(pairs) + 1]] <- data.frame(
      dataset = "bulk", module = col, n_core = length(gs),
      genes = paste(gs, collapse = ","), stringsAsFactors = FALSE
    )
  }
}
for (col in na.omit(unique(m$module_color_sc))) {
  gs <- m$gene[!is.na(m$module_color_sc) & m$module_color_sc == col & m$in_network_sc == TRUE]
  if (length(gs) >= 2) {
    pairs[[length(pairs) + 1]] <- data.frame(
      dataset = "scRNA_PBMC", module = col, n_core = length(gs),
      genes = paste(gs, collapse = ","), stringsAsFactors = FALSE
    )
  }
}
if (length(pairs)) {
  pair_df <- do.call(rbind, pairs)
  write.table(pair_df, file.path(OUT, "core_genes_co_module.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(pair_df, file.path(OUT2, "core_genes_co_module.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

writeLines(c(
  "# Fig5G WGCNA overlap",
  "- bulk: PRJEB40032 official WGCNA",
  "- sc: GSE269117 metacell WGCNA",
  "- core_genes_bulk_vs_sc_modules.tsv",
  "- module_overlap_counts.tsv + 04_*_grid.png",
  "- core_genes_co_module.tsv (≥2 core genes same module)"
), file.path(OUT, "README.md"))

message("DONE overlap → ", OUT)
print(m)
