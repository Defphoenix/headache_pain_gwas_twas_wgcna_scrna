#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Improved NP Slc25a38 stratification (expressors-only + depth match) + 4-panel main figure
# Output under 25/.../mouse_TG_NP_SLC_boost/figures/
suppressPackageStartupMessages({
  library(Matrix)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
MAT  <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")
BASE <- file.path(ROOT, "data/08_results/25_keygene_mechanism/03_independent/mouse_TG_NP_SLC_boost")
OUT  <- file.path(BASE, "improved_vko")
FIG  <- file.path(BASE, "figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

to_m <- function(gs) vapply(gs, function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2))), "")
MET <- list(
  OXPHOS = to_m(c("NDUFA1","NDUFA4","NDUFB3","SDHA","COX4I1","COX5A","ATP5F1A","ATP5F1B","UQCRB")),
  Heme_excl = to_m(c("ALAS1","HMBS","FECH","HMOX1","HMOX2","FTH1","FTL","TFRC","SLC25A37")),
  BCAA = to_m(c("BCAT1","BCAT2","BCKDHA","BCKDHB","IVD","MCCC1","MCCC2","OXCT1")),
  Glycolysis = to_m(c("HK1","GPI","ALDOA","TPI1","GAPDH","PGK1","ENO1","PKM","LDHA","LDHB"))
)
NEG_CTRL <- c("Actb", "Gapdh", "Malat1", "Xist", "Rpl13a")  # housekeeping / unrelated high expr

message("load ...")
mat <- readRDS(MAT)
meta <- read.csv(META, stringsAsFactors = FALSE)
stopifnot(all(colnames(mat) == meta$V1))

# subtype map for panel A
subtypes <- sort(unique(meta$subtype))
pct_by_ct <- sapply(subtypes, function(ct) {
  ii <- meta$subtype == ct
  mean(as.numeric(mat["Slc25a38", ii]) > 0) * 100
})
panelA <- data.frame(subtype = subtypes, pct_expr = as.numeric(pct_by_ct),
                     class = ifelse(meta$class[match(subtypes, meta$subtype)] == "neuron", "neuron", "non-neuron"),
                     stringsAsFactors = FALSE)
# fix class lookup
panelA$class <- vapply(panelA$subtype, function(s) {
  unique(as.character(meta$class[meta$subtype == s]))[1]
}, "")
write.table(panelA, file.path(OUT, "panelA_Slc25a38_pct_by_subtype.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# NP expressors only
np <- meta$subtype == "NP"
idx <- which(np)
g <- as.numeric(mat["Slc25a38", idx])
nc <- meta$nCount_RNA[idx]
md <- as.character(meta$model[idx])
keep0 <- g > 0
message("NP cells=", length(idx), " expressors=", sum(keep0))

# --- panel B: NP sample pb (reuse prior contrasts if present) ---
pb_path <- file.path(BASE, "np_pseudobulk/NP_sample_mean_logcpm.tsv")
pb <- read.delim(pb_path, stringsAsFactors = FALSE)
pb_slc <- pb[pb$gene_mouse == "Slc25a38", ]
pb_slc$model <- factor(pb_slc$model, levels = c("Naive","PBS","Control","IS","CSD"))
write.table(pb_slc, file.path(OUT, "panelB_NP_pseudobulk_Slc25a38.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- panel C: OXPHOS module sample scores ---
mod_path <- file.path(BASE, "modules/NP_module_sample_scores.tsv")
mod <- read.delim(mod_path, stringsAsFactors = FALSE)
mod_ox <- mod[mod$module == "OXPHOS", ]
mod_ox$model <- factor(mod_ox$model, levels = c("Naive","PBS","Control","IS","CSD"))
write.table(mod_ox, file.path(OUT, "panelC_NP_OXPHOS_module_pb.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- panel D: improved stratification ---
# logcpm helper
logcpm <- function(counts, nCount) log1p(1e4 * counts / pmax(nCount, 1))

module_score_cells <- function(gs, cell_idx, nCount) {
  gs <- intersect(gs, rownames(mat))
  if (length(gs) < 2) return(rep(NA_real_, length(cell_idx)))
  M <- as.matrix(mat[gs, cell_idx, drop = FALSE])
  colMeans(log1p(sweep(M, 2, pmax(nCount, 1), "/") * 1e4))
}

# Restrict to expressors; optionally Naive-only for cleaner coexpression
for (scope in c("all_models", "Naive_only")) {
  message("improved vKO scope=", scope)
  if (scope == "Naive_only") {
    use <- keep0 & (md == "Naive")
  } else {
    use <- keep0
  }
  g_u <- g[use]; nc_u <- nc[use]; idx_u <- idx[use]
  # tertiles among expressors
  q <- quantile(g_u, c(1/3, 2/3))
  lo <- g_u <= q[1]; hi <- g_u >= q[2]
  # depth match: keep hi/lo with overlapping nCount via stratified sampling
  # bin nCount into 5 bins on pooled hi+lo; within each bin subsample to min(n_hi,n_lo)
  pool <- hi | lo
  bins <- cut(nc_u[pool], breaks = quantile(nc_u[pool], probs = seq(0, 1, 0.2)), include.lowest = TRUE)
  sel <- rep(FALSE, length(g_u))
  set.seed(1)
  for (b in levels(bins)) {
    inb <- which(pool)[bins == b & !is.na(bins)]
    if (!length(inb)) next
    hi_b <- inb[hi[inb]]; lo_b <- inb[lo[inb]]
    n <- min(length(hi_b), length(lo_b))
    if (n < 5) next
    sel[sample(hi_b, n)] <- TRUE
    sel[sample(lo_b, n)] <- TRUE
  }
  hi_m <- sel & hi; lo_m <- sel & lo
  message("  after depth match: hi=", sum(hi_m), " lo=", sum(lo_m),
          " median_nCount hi/lo=", median(nc_u[hi_m]), "/", median(nc_u[lo_m]))

  # module scores
  scores <- lapply(MET, function(gs) module_score_cells(gs, idx_u, nc_u))
  # also score for negative control genes' "module" = single gene logcpm
  neg_scores <- list()
  for (ng in NEG_CTRL) {
    if (ng %in% rownames(mat)) {
      neg_scores[[ng]] <- logcpm(as.numeric(mat[ng, idx_u]), nc_u)
    }
  }

  # stats: hi vs lo module
  rows <- list()
  for (nm in names(scores)) {
    a <- scores[[nm]][hi_m]; b <- scores[[nm]][lo_m]
    rows[[nm]] <- data.frame(
      scope = scope, feature = nm, type = "MET_module",
      n_hi = sum(hi_m), n_lo = sum(lo_m),
      mean_hi = mean(a), mean_lo = mean(b), delta = mean(a) - mean(b),
      p = wilcox.test(a, b)$p.value,
      median_nCount_hi = median(nc_u[hi_m]), median_nCount_lo = median(nc_u[lo_m]),
      stringsAsFactors = FALSE
    )
  }
  # Slc25a38 itself as sanity
  rows[["Slc25a38"]] <- data.frame(
    scope = scope, feature = "Slc25a38", type = "gene",
    n_hi = sum(hi_m), n_lo = sum(lo_m),
    mean_hi = mean(logcpm(g_u[hi_m], nc_u[hi_m])),
    mean_lo = mean(logcpm(g_u[lo_m], nc_u[lo_m])),
    delta = mean(logcpm(g_u[hi_m], nc_u[hi_m])) - mean(logcpm(g_u[lo_m], nc_u[lo_m])),
    p = wilcox.test(g_u[hi_m], g_u[lo_m])$p.value,
    median_nCount_hi = median(nc_u[hi_m]), median_nCount_lo = median(nc_u[lo_m]),
    stringsAsFactors = FALSE
  )
  for (ng in names(neg_scores)) {
    a <- neg_scores[[ng]][hi_m]; b <- neg_scores[[ng]][lo_m]
    rows[[paste0("neg_", ng)]] <- data.frame(
      scope = scope, feature = ng, type = "neg_control_gene",
      n_hi = sum(hi_m), n_lo = sum(lo_m),
      mean_hi = mean(a), mean_lo = mean(b), delta = mean(a) - mean(b),
      p = wilcox.test(a, b)$p.value,
      median_nCount_hi = median(nc_u[hi_m]), median_nCount_lo = median(nc_u[lo_m]),
      stringsAsFactors = FALSE
    )
  }
  tab <- do.call(rbind, rows)
  tab$padj <- p.adjust(tab$p, "BH")
  write.table(tab, file.path(OUT, paste0("panelD_improved_strat_", scope, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # long scores for plotting (modules only)
  long <- do.call(rbind, lapply(names(scores), function(nm) {
    data.frame(
      scope = scope, module = nm,
      group = c(rep("high_Slc", sum(hi_m)), rep("low_Slc", sum(lo_m))),
      score = c(scores[[nm]][hi_m], scores[[nm]][lo_m]),
      stringsAsFactors = FALSE
    )
  }))
  write.table(long, file.path(OUT, paste0("panelD_module_scores_long_", scope, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Summary claim for improved vKO
allm <- read.delim(file.path(OUT, "panelD_improved_strat_all_models.tsv"), stringsAsFactors = FALSE)
nav <- read.delim(file.path(OUT, "panelD_improved_strat_Naive_only.tsv"), stringsAsFactors = FALSE)
claim <- data.frame(
  method = "expressors_only_tertile_depth_matched",
  all_models_OXPHOS_delta = allm$delta[allm$feature == "OXPHOS"],
  all_models_OXPHOS_padj = allm$padj[allm$feature == "OXPHOS"],
  all_models_Heme_delta = allm$delta[allm$feature == "Heme_excl"],
  all_models_Heme_padj = allm$padj[allm$feature == "Heme_excl"],
  Naive_OXPHOS_delta = nav$delta[nav$feature == "OXPHOS"],
  Naive_OXPHOS_padj = nav$padj[nav$feature == "OXPHOS"],
  Naive_Heme_delta = nav$delta[nav$feature == "Heme_excl"],
  Naive_Heme_padj = nav$padj[nav$feature == "Heme_excl"],
  note = "High vs low Slc25a38 among NP expressors only; nCount-bin matched; MET modules preferred over genome-wide DEG",
  stringsAsFactors = FALSE
)
write.table(claim, file.path(OUT, "improved_vko_claim.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("tables done → ", OUT)
print(claim)
