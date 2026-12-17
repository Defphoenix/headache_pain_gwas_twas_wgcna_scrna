#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Fig7 — ClusterGVis co-trend modules along pseudotime (non-GPU)
# Scopes: NP (high-risk) + sensory (all neurons)
# Output: visCluster "both" (heatmap + line trend) + GO BP terms (功能)

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})

.libPaths(c(Sys.getenv("R_LIBS_USER", file.path(Sys.getenv("MIGRAINE_USER_ROOT"), ".cache/R_libs_fig7")), .libPaths()))
suppressPackageStartupMessages({
  library(ClusterGVis)
  library(ComplexHeatmap)
  library(circlize)
  library(org.Mm.eg.db)
  library(clusterProfiler)
})

set.seed(1)
ROOT  <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
STATS6 <- file.path(ROOT, "figures/fig6_updated_candidates/stats_tables")
MOUSE_RDS  <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
MOUSE_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")
OUT   <- file.path(ROOT, "data/08_results/27_fig7_sc_drug/05_clustergvis_cotrend")
FIG   <- file.path(ROOT, "figures/fig7_candidates/clustergvis")
ORTHO <- file.path(ROOT, "data/08_results/27_fig7_sc_drug/meta/mouse_to_human_symbol.tsv")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "logs"), recursive = TRUE, showWarnings = FALSE)

MARKERS <- c("Stat6", "Slc25a38")
N_BINS <- 40L
MAX_GENES <- 2500L
MIN_DETECT <- 40L
K_TRY <- 4:8
TOP_PER_TARGET <- 50L

message("load counts + meta ...")
mmat  <- readRDS(MOUSE_RDS)
mmeta <- read.csv(MOUSE_META, stringsAsFactors = FALSE)
bc <- as.character(mmeta$V1)
common <- intersect(colnames(mmat), bc)
mmat <- mmat[, common, drop = FALSE]
mmeta <- mmeta[match(common, bc), ]
rownames(mmeta) <- as.character(mmeta$V1)

load_pt <- function(scope) {
  f <- file.path(STATS6, paste0("Fig6C1_mouse_", scope, "_pseudotime.csv"))
  pt <- read.csv(f, stringsAsFactors = FALSE)
  pt$cell <- as.character(pt$cell)
  pt
}

build_bin_matrix <- function(scope, pt_tab) {
  message("==== build bins: ", scope, " ====")
  cells <- intersect(pt_tab$cell, colnames(mmat))
  pt_tab <- pt_tab[match(cells, pt_tab$cell), ]
  ok <- which(is.finite(pt_tab$pseudotime))
  cells <- cells[ok]
  pt <- pt_tab$pseudotime[ok]
  mat <- mmat[, cells, drop = FALSE]

  n_det <- Matrix::rowSums(mat > 0)
  keep <- names(n_det)[n_det >= MIN_DETECT]
  keep <- union(keep, intersect(MARKERS, rownames(mat)))
  mat <- mat[keep, , drop = FALSE]

  # log1p CP10k-ish for ranking
  cs <- Matrix::colSums(mat)
  cs[cs == 0] <- 1
  # Spearman vs PT on sparse-ish subsample for gene ranking
  set.seed(1)
  if (ncol(mat) > 8000) {
    sub <- sample.int(ncol(mat), 8000)
  } else {
    sub <- seq_len(ncol(mat))
  }
  pt_sub <- pt[sub]
  # variance proxy: mean expression across PT quantile bins
  edges <- unique(as.numeric(quantile(pt, probs = seq(0, 1, length.out = N_BINS + 1))))
  edges[length(edges)] <- edges[length(edges)] + 1e-8
  bin_id <- pmin(pmax(findInterval(pt, edges, rightmost.closed = TRUE), 1L), length(edges) - 1L)
  n_bins_eff <- max(bin_id)
  message(" cells=", length(cells), " genes_in=", nrow(mat), " bins=", n_bins_eff)

  # bin means (log1p of mean counts)
  bin_mat <- matrix(NA_real_, nrow = nrow(mat), ncol = n_bins_eff,
                    dimnames = list(rownames(mat), paste0("bin_", seq_len(n_bins_eff))))
  for (b in seq_len(n_bins_eff)) {
    idx <- which(bin_id == b)
    if (!length(idx)) next
    mu <- Matrix::rowMeans(mat[, idx, drop = FALSE])
    bin_mat[, b] <- log1p(as.numeric(mu))
  }
  # drop genes with too many NA / zero variance
  okg <- which(rowSums(is.finite(bin_mat)) >= max(5, floor(0.6 * n_bins_eff)))
  bin_mat <- bin_mat[okg, , drop = FALSE]
  bin_mat[!is.finite(bin_mat)] <- 0
  rv <- apply(bin_mat, 1, sd)
  # rank by PT-bin variance + always keep markers
  ord <- order(rv, decreasing = TRUE)
  take <- unique(c(intersect(MARKERS, rownames(bin_mat)),
                   rownames(bin_mat)[ord][seq_len(min(MAX_GENES, length(ord)))]))
  bin_mat <- bin_mat[take, , drop = FALSE]
  # z-score genes
  bin_z <- t(scale(t(bin_mat)))
  bin_z[!is.finite(bin_z)] <- 0
  message(" final genes=", nrow(bin_z))
  list(bin_z = bin_z, bin_raw = bin_mat[rownames(bin_z), , drop = FALSE],
       n_cells = length(cells), n_bins = n_bins_eff)
}

pick_k <- function(exps, ks = K_TRY) {
  # simple within-SS elbow on scaled matrix
  wss <- sapply(ks, function(k) {
    km <- kmeans(exps, centers = k, nstart = 20, iter.max = 100)
    km$tot.withinss
  })
  # choose k with largest relative drop then flatten
  drop <- -diff(wss) / head(wss, -1)
  k <- ks[which.max(c(drop, 0)[seq_along(ks)])]
  # prefer mid if ambiguous
  if (length(ks) >= 3) {
    # second derivative style: pick ks[which.max(drop)]
    k <- ks[max(1, which.max(drop))]
  }
  list(k = as.integer(k), wss = setNames(as.numeric(wss), ks))
}

run_scope_cgv <- function(scope_label, scope_file) {
  message("######## ClusterGVis scope=", scope_label, " ########")
  pt_tab <- load_pt(scope_file)
  built <- build_bin_matrix(scope_label, pt_tab)
  exps <- built$bin_z

  # getClusters elbow PDF
  pdf(file.path(FIG, paste0("Fig7_", scope_label, "_getClusters_elbow.pdf")),
      width = 5.5, height = 4.2, onefile = FALSE)
  tryCatch(getClusters(obj = exps), error = function(e) {
    message("getClusters failed: ", e$message)
    plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "")
    text(1, 1, paste("getClusters error:\n", e$message))
  })
  dev.off()

  k_info <- pick_k(exps)
  k <- k_info$k
  # clamp to reasonable
  if (is.na(k) || k < 4) k <- 6L
  if (k > 8) k <- 8L
  message(" chosen k=", k, " wss=", paste(names(k_info$wss), round(k_info$wss), collapse = "; "))
  write.csv(data.frame(k = as.integer(names(k_info$wss)), wss = as.numeric(k_info$wss),
                       chosen = as.integer(names(k_info$wss)) == k),
            file.path(OUT, paste0(scope_label, "_k_elbow.csv")), row.names = FALSE)

  ck <- clusterData(exp = exps, clusterMethod = "kmeans", clusterNum = k)
  # membership table
  wide <- ck$wide.res
  write.csv(wide, file.path(OUT, paste0(scope_label, "_cluster_membership.csv")), row.names = FALSE)

  # mark markers
  mark <- intersect(MARKERS, rownames(exps))
  marker_cl <- wide[wide$gene %in% mark, c("gene", "cluster"), drop = FALSE]
  write.csv(marker_cl, file.path(OUT, paste0(scope_label, "_marker_clusters.csv")), row.names = FALSE)
  message(" marker clusters:\n", paste(utils::capture.output(print(marker_cl)), collapse = "\n"))

  # enrichment
  enrich <- tryCatch(
    enrichCluster(object = ck, OrgDb = org.Mm.eg.db, type = "BP",
                  idTrans = TRUE, fromType = "SYMBOL", toType = "ENTREZID",
                  readable = TRUE, pvalueCutoff = 0.05, topn = 5),
    error = function(e) {
      message("enrichCluster failed: ", e$message)
      NULL
    }
  )
  if (!is.null(enrich)) {
    write.csv(enrich, file.path(OUT, paste0(scope_label, "_GO_BP_top.csv")), row.names = FALSE)
  }

  # visCluster both = heatmap + line (时序) + GO terms (功能)
  ht_pdf <- file.path(FIG, paste0("Fig7_", scope_label, "_ClusterGVis_both.pdf"))
  ht_png <- file.path(FIG, paste0("Fig7_", scope_label, "_ClusterGVis_both.png"))
  plot_args <- list(
    object = ck,
    plotType = "both",
    column_names_rot = 45,
    show_row_dend = FALSE,
    markGenes = mark,
    markGenesSide = "left",
    lineSide = "left"
  )
  if (!is.null(enrich) && nrow(enrich) > 0) {
    # normalize enrich columns to ClusterGVis expected names if needed
    enr <- enrich
    if (!"id" %in% names(enr) && "group" %in% names(enr)) enr$id <- enr$group
    if (!"term" %in% names(enr) && "Description" %in% names(enr)) enr$term <- enr$Description
    if (!"pval" %in% names(enr) && "pvalue" %in% names(enr)) enr$pval <- enr$pvalue
    plot_args$annoTermData <- enr[, intersect(c("id", "term", "pval", "group", "Description", "pvalue"), names(enr)), drop = FALSE]
    plot_args$goSize <- "pval"
  }

  cairo_pdf(ht_pdf, width = 12, height = 10, onefile = FALSE)
  tryCatch(do.call(visCluster, plot_args), error = function(e) {
    message("visCluster with GO failed: ", e$message, " — retry without GO")
    plot_args$annoTermData <- NULL
    plot_args$goSize <- NULL
    do.call(visCluster, plot_args)
  })
  dev.off()

  # PNG via magick/pdftools if available, else re-draw
  tryCatch({
    png(ht_png, width = 12, height = 10, units = "in", res = 200, type = "cairo")
    tryCatch(do.call(visCluster, plot_args), error = function(e) {
      plot_args$annoTermData <- NULL
      do.call(visCluster, plot_args)
    })
    dev.off()
  }, error = function(e) message("png draw: ", e$message))

  # also line-only and heatmap-only for report appendix
  pdf(file.path(FIG, paste0("Fig7_", scope_label, "_ClusterGVis_line.pdf")),
      width = 8, height = 6, onefile = FALSE)
  try(visCluster(object = ck, plotType = "line"), silent = TRUE)
  dev.off()
  pdf(file.path(FIG, paste0("Fig7_", scope_label, "_ClusterGVis_heatmap.pdf")),
      width = 8, height = 8, onefile = FALSE)
  try(visCluster(object = ck, plotType = "heatmap", show_row_dend = FALSE,
                 markGenes = mark, markGenesSide = "left"), silent = TRUE)
  dev.off()

  # candidate genes: same cluster as Stat6 / Slc25a38
  cand_list <- list()
  for (g in mark) {
    cl <- wide$cluster[wide$gene == g]
    if (!length(cl)) next
    cl <- cl[1]
    sub <- wide[wide$cluster == cl, , drop = FALSE]
    # correlation of each gene bin curve to marker
    mvec <- as.numeric(exps[g, ])
    cors <- apply(exps[sub$gene, , drop = FALSE], 1, function(x) {
      suppressWarnings(cor(x, mvec, method = "spearman"))
    })
    sub$cor_to_marker <- as.numeric(cors[sub$gene])
    sub <- sub[order(-sub$cor_to_marker), , drop = FALSE]
    # keep top N (always keep marker)
    keep_n <- unique(c(g, head(sub$gene, TOP_PER_TARGET)))
    sub2 <- sub[sub$gene %in% keep_n, , drop = FALSE]
    sub2$marker_anchor <- g
    sub2$scope <- scope_label
    cand_list[[paste(scope_label, g, sep = "__")]] <- sub2
    write.csv(sub2, file.path(OUT, paste0(scope_label, "_cotrend_", g, "_top", TOP_PER_TARGET, ".csv")),
              row.names = FALSE)
  }
  cand <- do.call(rbind, cand_list)
  rownames(cand) <- NULL
  write.csv(cand, file.path(OUT, paste0(scope_label, "_cotrend_candidates_all.csv")), row.names = FALSE)

  # save bin matrix used
  write.csv(cbind(gene = rownames(built$bin_raw), built$bin_raw),
            file.path(OUT, paste0(scope_label, "_bin_matrix_used.csv")), row.names = FALSE)

  list(scope = scope_label, k = k, n_genes = nrow(exps), n_cells = built$n_cells,
       marker_cl = marker_cl, n_cand = nrow(cand), cand = cand,
       has_enrich = !is.null(enrich))
}

# ---- run two branches ----
res_np <- run_scope_cgv("NP", "NP")
gc(verbose = FALSE)
res_neu <- run_scope_cgv("sensory", "sensory")  # all neurons (sensory subtypes)

# merge candidates + human ortholog map
all_cand <- rbind(res_np$cand, res_neu$cand)
write.csv(all_cand, file.path(OUT, "ALL_cotrend_candidates.csv"), row.names = FALSE)

ortho <- NULL
if (file.exists(ORTHO)) {
  ortho <- read.delim(ORTHO, stringsAsFactors = FALSE)
  # expect columns like mouse / human
  cn <- tolower(names(ortho))
  names(ortho) <- cn
  mcol <- intersect(c("gene_mouse", "mouse", "mouse_symbol", "symbol_mouse", "from"), names(ortho))
  hcol <- intersect(c("gene_human", "human", "human_symbol", "symbol_human", "to"), names(ortho))
  if (length(mcol) && length(hcol)) {
    map <- unique(ortho[, c(mcol[1], hcol[1])])
    names(map) <- c("mouse", "human")
    # drop trivial uppercase_fallback noise later if needed; keep 1:1 first hit
    map <- map[!is.na(map$mouse) & !is.na(map$human) & map$mouse != "" & map$human != "", ]
    map <- map[!duplicated(map$mouse), ]
    all_cand$human <- map$human[match(all_cand$gene, map$mouse)]
    write.csv(all_cand, file.path(OUT, "ALL_cotrend_candidates_with_human.csv"), row.names = FALSE)
  }
}

# GMT for drug pipeline skeleton (human symbols when available)
uniq_genes <- unique(na.omit(if ("human" %in% names(all_cand)) all_cand$human else all_cand$gene))
uniq_genes <- uniq_genes[uniq_genes != ""]
# also write mouse GMT
by_mod <- split(all_cand$gene, paste(all_cand$scope, all_cand$marker_anchor, sep = "__"))
gmt_lines <- vapply(names(by_mod), function(nm) {
  gs <- unique(by_mod[[nm]])
  paste(c(nm, "ClusterGVis_cotrend", gs), collapse = "\t")
}, character(1))
writeLines(gmt_lines, file.path(OUT, "cotrend_modules_mouse.gmt"))

if ("human" %in% names(all_cand)) {
  by_mod_h <- split(all_cand$human[!is.na(all_cand$human) & all_cand$human != ""],
                    paste(all_cand$scope[!is.na(all_cand$human) & all_cand$human != ""],
                          all_cand$marker_anchor[!is.na(all_cand$human) & all_cand$human != ""],
                          sep = "__"))
  gmt_h <- vapply(names(by_mod_h), function(nm) {
    gs <- unique(by_mod_h[[nm]])
    paste(c(nm, "ClusterGVis_cotrend_human", gs), collapse = "\t")
  }, character(1))
  writeLines(gmt_h, file.path(OUT, "cotrend_modules_human.gmt"))
  # copy into fig7 signatures for downstream tau skeleton
  sig_dir <- file.path(ROOT, "data/08_results/27_fig7_sc_drug/00_signatures")
  file.copy(file.path(OUT, "cotrend_modules_human.gmt"),
            file.path(sig_dir, "cotrend_ClusterGVis_human.gmt"), overwrite = TRUE)
}

# summary JSON-ish
summ <- data.frame(
  scope = c(res_np$scope, res_neu$scope),
  k = c(res_np$k, res_neu$k),
  n_genes_clustered = c(res_np$n_genes, res_neu$n_genes),
  n_cells = c(res_np$n_cells, res_neu$n_cells),
  n_candidates = c(res_np$n_cand, res_neu$n_cand),
  enrich_ok = c(res_np$has_enrich, res_neu$has_enrich),
  stringsAsFactors = FALSE
)
write.csv(summ, file.path(OUT, "RUN_SUMMARY.csv"), row.names = FALSE)
write.csv(rbind(
  cbind(scope = "NP", res_np$marker_cl),
  cbind(scope = "sensory", res_neu$marker_cl)
), file.path(OUT, "MARKERS_IN_CLUSTERS.csv"), row.names = FALSE)

message("ALL DONE → ", OUT)
print(summ)
