#!/usr/bin/env Rscript
# PBMC metacell WGCNA (WGCNA::blockwiseModules on sample x cell-type metacells).
# Does not load or call the hdWGCNA R package.
#
# Metacells are mean log1p(CP10k) expression within each SampleID x celltype_coarse
# group that has at least pbmc_metacell_min_cells cells, after a seeded cap of
# pbmc_metacell_max_cells_per_group cells per group. The network is signed
# blockwiseModules. Seed, power rule, and module-cutting parameters are read
# from config/params.yaml and match the locked Fig. 5G run (power 20, 3009 genes,
# 104 metacells).
#
# The count matrix stays outside this repository, under MIGRAINE_PROJECT_ROOT.
# The input directory name 10_hdWGCNA is the historical export folder. This
# script only reads the MTX that was exported there.
#
# Writes results_tables/Fig5/pbmc_metacell_wgcna/ and
# env/sessionInfo_pbmc_metacell_wgcna.txt. Does not redraw paper figures and
# does not write a blockwiseModules RDS.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo <- if (length(file_arg)) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), "..", ".."))
} else {
  normalizePath(".")
}

read_params <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^\\s*#", lines)]
  unquote <- function(x) gsub("^['\"]|['\"]$", "", trimws(x))
  grab <- function(key) {
    hit <- grep(paste0("^", key, ":"), lines, value = TRUE)
    if (!length(hit)) stop("missing ", key)
    unquote(sub("^[^:]+:\\s*", "", hit[1]))
  }
  read_list <- function(key) {
    vals <- character(0)
    on <- FALSE
    for (ln in lines) {
      if (grepl(paste0("^", key, ":"), ln)) {
        on <- TRUE
        next
      }
      if (!on) next
      if (grepl("^\\s*-\\s+", ln)) {
        vals <- c(vals, unquote(sub("^\\s*-\\s+", "", ln)))
      } else if (grepl(":", ln)) {
        break
      }
    }
    vals
  }
  list(
    project_root = grab("project_root"),
    seed = as.integer(grab("pbmc_metacell_seed")),
    max_cells = as.integer(grab("pbmc_metacell_max_cells_per_group")),
    min_cells = as.integer(grab("pbmc_metacell_min_cells")),
    n_var = as.integer(grab("pbmc_metacell_n_variable_genes")),
    network_type = grab("pbmc_metacell_network_type"),
    tom_type = grab("pbmc_metacell_tom_type"),
    min_module_size = as.integer(grab("pbmc_metacell_min_module_size")),
    merge_cut = as.numeric(grab("pbmc_metacell_merge_cut_height")),
    pam = tolower(grab("pbmc_metacell_pam_respects_dendro")) %in% c("true", "1", "yes"),
    force_genes = read_list("pbmc_network_force_genes"),
    genes9 = read_list("genes9")
  )
}

params <- read_params(file.path(repo, "config", "params.yaml"))
stopifnot(
  !is.na(params$seed),
  params$network_type == "signed",
  params$tom_type == "signed",
  length(params$force_genes) == 12L,
  length(params$genes9) == 9L
)

project <- normalizePath(file.path(repo, params$project_root), mustWork = TRUE)
seurat_in <- file.path(
  project,
  "data/08_results/22_scRNA_GSE269117/10_hdWGCNA/00_seurat_input"
)
out_env <- Sys.getenv("MIGRAINE_PBMC_OUT", unset = "")
log_env <- Sys.getenv("MIGRAINE_PBMC_LOG", unset = "")
out_dir <- if (nzchar(out_env)) out_env else file.path(repo, "results_tables", "Fig5", "pbmc_metacell_wgcna")
log_path <- if (nzchar(log_env)) log_env else file.path(repo, "verification", "run_logs", "pbmc_metacell_wgcna.log")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)

user_root <- Sys.getenv("MIGRAINE_USER_ROOT", unset = "")
redact <- function(x) {
  x <- as.character(x)
  if (nzchar(user_root)) x <- gsub(user_root, "MIGRAINE_USER_ROOT", x, fixed = TRUE)
  proj <- Sys.getenv("MIGRAINE_PROJECT_ROOT", unset = "")
  if (nzchar(proj)) x <- gsub(proj, "MIGRAINE_PROJECT_ROOT", x, fixed = TRUE)
  who <- Sys.info()[["user"]]
  if (!is.na(who) && nzchar(who)) x <- gsub(who, "USER", x, fixed = TRUE)
  x
}

log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", paste(..., collapse = " "))
  cat(line, "\n")
  cat(line, "\n", file = log_path, append = TRUE)
}

file.create(log_path, showWarnings = FALSE)
on.exit({
  if (file.exists(log_path)) {
    log_lines <- readLines(log_path, warn = FALSE)
    writeLines(redact(log_lines), log_path)
  }
}, add = TRUE)

log_msg("PBMC metacell WGCNA start. Method is WGCNA::blockwiseModules on sample x cell-type means. The hdWGCNA R package is not loaded.")

need <- c("Matrix", "WGCNA")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  log_msg("FAIL missing packages:", paste(missing, collapse = ","))
  quit(status = 1)
}
suppressPackageStartupMessages({
  library(Matrix)
  library(WGCNA)
})
allowWGCNAThreads()
options(stringsAsFactors = FALSE, digits = 15, scipen = 999)

if (!dir.exists(seurat_in)) {
  log_msg("FAIL missing exported count directory under MIGRAINE_PROJECT_ROOT")
  quit(status = 1)
}

log_msg("load MTX (genes x cells) and metadata")
counts <- readMM(file.path(seurat_in, "counts.mtx"))
genes <- read.delim(file.path(seurat_in, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)[, 1]
meta <- read.delim(file.path(seurat_in, "metadata.tsv"), stringsAsFactors = FALSE, row.names = 1)
if (nrow(counts) != length(genes) || ncol(counts) != nrow(meta)) {
  log_msg("FAIL matrix dimensions do not match genes or metadata")
  quit(status = 1)
}
rownames(counts) <- make.unique(genes)
colnames(counts) <- rownames(meta)
meta$celltype_coarse <- as.character(meta$celltype_coarse)
meta$SampleID <- as.character(meta$SampleID)
meta$Contrast <- as.character(meta$Contrast)

log_msg("build metacells: SampleID x celltype_coarse mean log1p")
set.seed(params$seed)
max_per <- params$max_cells
keep_idx <- unlist(lapply(
  split(seq_len(nrow(meta)), paste(meta$SampleID, meta$celltype_coarse, sep = "||")),
  function(ix) if (length(ix) > max_per) sample(ix, max_per) else ix
))
counts <- counts[, keep_idx, drop = FALSE]
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
meta <- meta[keep_idx, , drop = FALSE]

cs <- Matrix::colSums(counts)
cs[cs == 0] <- 1
norm <- counts %*% Matrix::Diagonal(x = 1e4 / as.numeric(cs))
norm@x <- log1p(norm@x)
norm <- as(norm, "CsparseMatrix")

groups <- paste(meta$SampleID, meta$celltype_coarse, sep = "||")
tab <- table(groups)
ug <- names(tab)[tab >= params$min_cells]
log_msg("metacell groups passing min cells:", length(ug))

mc_mat <- sapply(ug, function(g) {
  ix <- which(groups == g)
  Matrix::rowMeans(norm[, ix, drop = FALSE])
})
mc_mat <- as.matrix(mc_mat)
mc_meta <- do.call(rbind, strsplit(ug, "\\|\\|", perl = TRUE))
mc_meta <- data.frame(
  SampleID = mc_meta[, 1],
  celltype_coarse = mc_meta[, 2],
  metacell_id = ug,
  stringsAsFactors = FALSE
)
samp2c <- unique(meta[, c("SampleID", "Contrast")])
if (any(duplicated(samp2c$SampleID))) {
  log_msg("FAIL a SampleID maps to more than one Contrast")
  quit(status = 1)
}
mc_meta <- merge(mc_meta, samp2c, by = "SampleID", all.x = TRUE, sort = FALSE)
rownames(mc_mat) <- rownames(counts)

vars <- apply(mc_mat, 1, var)
n_top <- min(params$n_var, sum(vars > 0))
keep_g <- order(vars, decreasing = TRUE)[seq_len(n_top)]
force_g <- which(rownames(mc_mat) %in% params$force_genes)
keep_g <- unique(c(force_g, keep_g))
datExpr0 <- t(mc_mat[keep_g, , drop = FALSE])
present_force <- intersect(params$force_genes, colnames(datExpr0))
log_msg("forced genes present:", paste(present_force, collapse = ","))
missing_force <- setdiff(params$force_genes, colnames(datExpr0))
if (length(missing_force)) {
  log_msg("forced genes absent from the expression matrix (left out, not imputed):", paste(missing_force, collapse = ","))
}

gsg <- goodSamplesGenes(datExpr0, verbose = 0)
datExpr <- as.data.frame(datExpr0[gsg$goodSamples, gsg$goodGenes, drop = FALSE])
mc_meta <- mc_meta[match(rownames(datExpr), mc_meta$metacell_id), , drop = FALSE]
stopifnot(all(mc_meta$metacell_id == rownames(datExpr)))
log_msg("metacells", nrow(datExpr), "genes", ncol(datExpr))
write.table(mc_meta, file.path(out_dir, "metacell_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ct_counts <- as.data.frame(table(mc_meta$celltype_coarse), stringsAsFactors = FALSE)
names(ct_counts) <- c("celltype_coarse", "n_metacells")
write.table(ct_counts, file.path(out_dir, "metacell_celltype_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
mono_n <- ct_counts$n_metacells[ct_counts$celltype_coarse == "Mono_CD14"]
if (!length(mono_n)) mono_n <- 0L
log_msg("Mono_CD14 metacells", mono_n)

log_msg("soft threshold")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = params$network_type, verbose = 0)
write.csv(sft$fitIndices, file.path(out_dir, "soft_threshold_fit.csv"), row.names = FALSE)
power <- sft$powerEstimate
if (is.na(power)) {
  fit <- sft$fitIndices
  r2 <- -sign(fit[, 3]) * fit[, 2]
  ok <- which(r2 >= 0.8)
  power <- if (length(ok)) fit$Power[ok[1]] else 6
}
log_msg("power", power)
writeLines(as.character(power), file.path(out_dir, "chosen_power.txt"))

log_msg("blockwiseModules")
net <- blockwiseModules(
  datExpr,
  power = power,
  networkType = params$network_type,
  TOMType = params$tom_type,
  minModuleSize = params$min_module_size,
  mergeCutHeight = params$merge_cut,
  numericLabels = TRUE,
  pamRespectsDendro = params$pam,
  saveTOMs = FALSE,
  verbose = 0
)
moduleColors <- labels2colors(net$colors)
names(moduleColors) <- colnames(datExpr)
MEs <- orderMEs(net$MEs)

gene_module <- data.frame(
  gene = colnames(datExpr),
  module_label = net$colors,
  module_color = unname(moduleColors),
  stringsAsFactors = FALSE
)
write.table(gene_module, file.path(out_dir, "gene_module.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

modNames <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
names(geneModuleMembership) <- paste0("kME", modNames)
kme <- data.frame(
  gene = colnames(datExpr),
  module_color = unname(moduleColors),
  geneModuleMembership,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
write.table(kme, file.path(out_dir, "gene_kME.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

abs_k <- abs(as.matrix(kme[, grepl("^kME", names(kme)), drop = FALSE]))
rownames(abs_k) <- kme$gene
core_rows <- lapply(params$force_genes, function(g) {
  if (!g %in% kme$gene) {
    return(data.frame(
      gene = g, in_network = FALSE, module_color = NA, module_label = NA,
      best_kME_module = NA, best_kME = NA, stringsAsFactors = FALSE
    ))
  }
  gm <- gene_module[gene_module$gene == g, , drop = FALSE]
  best <- names(which.max(abs_k[g, ]))
  data.frame(
    gene = g,
    in_network = TRUE,
    module_color = gm$module_color,
    module_label = gm$module_label,
    best_kME_module = sub("^kME", "", best),
    best_kME = abs_k[g, best] * sign(kme[kme$gene == g, best]),
    stringsAsFactors = FALSE
  )
})
core_tab <- do.call(rbind, core_rows)
write.table(core_tab, file.path(out_dir, "core_genes_module_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

genes9_rows <- lapply(params$genes9, function(g) {
  if (!g %in% kme$gene) {
    return(data.frame(
      gene = g, in_network = FALSE, module = NA, color = NA,
      kME_assigned = NA, stringsAsFactors = FALSE
    ))
  }
  gm <- gene_module[gene_module$gene == g, , drop = FALSE]
  col <- paste0("kME", gm$module_label)
  data.frame(
    gene = g,
    in_network = TRUE,
    module = gm$module_label,
    color = gm$module_color,
    kME_assigned = kme[kme$gene == g, col],
    stringsAsFactors = FALSE
  )
})
genes9_tab <- do.call(rbind, genes9_rows)
write.table(genes9_tab, file.path(out_dir, "genes9_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sizes <- as.data.frame(table(moduleColors), stringsAsFactors = FALSE)
names(sizes) <- c("module_color", "n_genes")
write.table(sizes, file.path(out_dir, "module_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

log_msg("overlap with official bulk WGCNA tables already stored in this repository")
bulk_env <- Sys.getenv("MIGRAINE_BULK_MODULE_DIR", unset = "")
bulk_dir <- if (nzchar(bulk_env)) bulk_env else file.path(repo, "results_tables", "Fig5", "bulk_wgcna")
bulk_gm <- read.delim(
  file.path(bulk_dir, "gene_module.tsv"),
  stringsAsFactors = FALSE
)
bulk_core_path <- file.path(bulk_dir, "core_genes_module_membership.tsv")
if (file.exists(bulk_core_path)) {
  bulk_core <- read.delim(bulk_core_path, stringsAsFactors = FALSE)
  m <- merge(bulk_core, core_tab, by = "gene", suffixes = c("_bulk", "_sc"), all = TRUE)
  m$same_color_name <- !is.na(m$module_color_bulk) & !is.na(m$module_color_sc) &
    (m$module_color_bulk == m$module_color_sc)
  write.table(
    m,
    file.path(out_dir, "core_genes_bulk_vs_sc_modules.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

common <- intersect(bulk_gm$gene, gene_module$gene)
b <- bulk_gm[match(common, bulk_gm$gene), , drop = FALSE]
s <- gene_module[match(common, gene_module$gene), , drop = FALSE]
b_mods <- setdiff(sort(unique(b$module_color)), "grey")
s_mods <- setdiff(sort(unique(s$module_color)), "grey")
n_all <- length(common)
ov_rows <- list()
for (bc in b_mods) {
  for (sc in s_mods) {
    gb <- b$gene[b$module_color == bc]
    gs <- s$gene[s$module_color == sc]
    k <- length(intersect(gb, gs))
    p <- phyper(k - 1, length(gb), n_all - length(gb), length(gs), lower.tail = FALSE)
    ov_rows[[length(ov_rows) + 1]] <- data.frame(
      bulk_module = paste0("bulk_", bc),
      sc_module = paste0("sc_", sc),
      n_overlap = k,
      p_hyper = p,
      stringsAsFactors = FALSE
    )
  }
}
ov_df <- do.call(rbind, ov_rows)
ov_df$padj_bh <- p.adjust(ov_df$p_hyper, method = "BH")
write.table(ov_df, file.path(out_dir, "module_overlap_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

n_threads <- tryCatch(WGCNA::WGCNAnThreads(), error = function(e) NA_integer_)
writeLines(c(
  "method: PBMC metacell WGCNA",
  "implementation: SampleID x celltype_coarse mean log1p(CP10k), then WGCNA::blockwiseModules",
  "hdWGCNA_R_package_used: FALSE",
  paste("seed", params$seed),
  paste("max_cells_per_group", params$max_cells),
  paste("min_cells", params$min_cells),
  paste("n_cells_after_cap", nrow(meta)),
  paste("n_metacells", nrow(datExpr)),
  paste("n_genes_network", ncol(datExpr)),
  paste("chosen_power", power),
  paste("networkType", params$network_type),
  paste("TOMType", params$tom_type),
  paste("minModuleSize", params$min_module_size),
  paste("mergeCutHeight", params$merge_cut),
  paste("pamRespectsDendro", params$pam),
  paste("numericLabels", TRUE),
  paste("saveTOMs", FALSE),
  paste("n_threads", n_threads),
  paste("Mono_CD14_metacells", mono_n),
  "RP5-1068E13.7 is not imputed when it is absent from the expression matrix.",
  "MD is Meniere disease and is a disease control. The primary PBMC contrast is MI_VM vs HC.",
  paste("WGCNA", as.character(packageVersion("WGCNA"))),
  paste("Matrix", as.character(packageVersion("Matrix")))
), file.path(out_dir, "run_record.txt"))

si <- capture.output(sessionInfo())
ver_txt <- c(
  "method: PBMC metacell WGCNA (WGCNA::blockwiseModules on sample x cell-type metacells)",
  "hdWGCNA_R_package_used: FALSE",
  paste("WGCNA", as.character(packageVersion("WGCNA"))),
  paste("Matrix", as.character(packageVersion("Matrix"))),
  paste("seed", params$seed),
  paste("networkType", params$network_type)
)
si_env <- Sys.getenv("MIGRAINE_PBMC_SESSION", unset = "")
si_path <- if (nzchar(si_env)) si_env else file.path(repo, "env", "sessionInfo_pbmc_metacell_wgcna.txt")
writeLines(redact(c(ver_txt, "", si)), si_path)
log_msg("DONE wrote tables under results_tables/Fig5/pbmc_metacell_wgcna")
