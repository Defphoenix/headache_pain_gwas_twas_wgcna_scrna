#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# 25 / 03_independent: mouse TG (GSE197289) model contrast for core9 + neighbor genes.
# Primary question: do headache models (IS / CSD) perturb key genes in sensory neurons?
# Human TG has no disease labels — this is the tissue-level validation track.

suppressPackageStartupMessages({
  library(Matrix)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
MAT  <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")
OUT  <- file.path(ROOT, "data/08_results/25_keygene_mechanism/03_independent/mouse_TG_GSE197289_model")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))

# core9 + mechanism neighbors (heme/mito + immune-track cross-ref)
panel <- data.frame(
  gene_human = c(
    "PHACTR1", "LRP1", "CFDP1", "BCAR1", "SOX7",
    "STAT6", "CX3CR1", "SLC25A38", "REEP3",
    "HMOX2", "VDAC1", "SUCLA2", "MTCH1"
  ),
  role = c(
    "vascular_anchor", "vascular_anchor", "vascular_anchor", "vascular_extend", "vascular_support",
    "immune_core", "immune_support", "mito_core", "mito_support",
    "mito_neighbor", "mito_neighbor", "mito_neighbor", "mito_neighbor"
  ),
  validation_tier = c(
    "core9", "core9", "core9", "core9_primary", "core9",
    "core9_primary", "core9", "core9_primary", "core9",
    "neighbor", "neighbor", "neighbor", "neighbor"
  ),
  stringsAsFactors = FALSE
)
panel$gene_mouse <- vapply(panel$gene_human, to_mouse, "")

message("load counts ...")
mat <- readRDS(MAT)
meta <- read.csv(META, stringsAsFactors = FALSE)
stopifnot(ncol(mat) == nrow(meta), all(colnames(mat) == meta$V1))

miss <- setdiff(panel$gene_mouse, rownames(mat))
if (length(miss)) {
  message("missing orthologs: ", paste(miss, collapse = ", "))
  panel <- panel[panel$gene_mouse %in% rownames(mat), ]
}
write.table(panel, file.path(OUT, "validation_gene_panel.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

models <- c("Naive", "PBS", "Control", "IS", "CSD")
meta$model <- factor(meta$model, levels = models)

# ---- helpers ----
cell_summary <- function(g, idx, meta_use) {
  x <- as.numeric(mat[g, idx])
  cpm <- log1p(1e4 * x / pmax(meta_use$nCount_RNA, 1))
  rows <- lapply(models, function(m) {
    i <- meta_use$model == m
    data.frame(
      model = as.character(m),
      n_cells = sum(i),
      pct_expr = mean(x[i] > 0) * 100,
      mean_raw = mean(x[i]),
      mean_logcpm = mean(cpm[i]),
      stringsAsFactors = FALSE
    )
  })
  tab <- do.call(rbind, rows)
  kw <- tryCatch(kruskal.test(cpm ~ meta_use$model)$p.value, error = function(e) NA_real_)
  safe_w <- function(a, b) {
    if (length(a) < 3 || length(b) < 3) return(NA_real_)
    wilcox.test(a, b)$p.value
  }
  p_is  <- safe_w(cpm[meta_use$model == "Naive"], cpm[meta_use$model == "IS"])
  p_csd <- safe_w(cpm[meta_use$model == "Naive"], cpm[meta_use$model == "CSD"])
  chal <- meta_use$model %in% c("IS", "CSD")
  base <- meta_use$model %in% c("Naive", "PBS", "Control")
  p_ch <- safe_w(cpm[chal], cpm[base])
  list(tab = tab, kw_p = kw, p_NvIS = p_is, p_NvCSD = p_csd, p_chal_base = p_ch,
       mean_N = mean(cpm[meta_use$model == "Naive"]),
       mean_IS = mean(cpm[meta_use$model == "IS"]),
       mean_CSD = mean(cpm[meta_use$model == "CSD"]),
       pct_N = mean(x[meta_use$model == "Naive"] > 0) * 100,
       pct_IS = mean(x[meta_use$model == "IS"] > 0) * 100,
       pct_CSD = mean(x[meta_use$model == "CSD"] > 0) * 100)
}

# sample-level pseudobulk within a cell filter
pseudobulk_table <- function(genes, cell_mask, label) {
  mm <- meta[cell_mask, , drop = FALSE]
  idx <- which(cell_mask)
  # drop models with <2 samples after filter
  samples <- unique(mm$sample_name)
  pb_rows <- list()
  for (s in samples) {
    si <- idx[mm$sample_name == s]
    if (length(si) < 20) next
    m0 <- mm$model[mm$sample_name == s][1]
    nCount <- mm$nCount_RNA[mm$sample_name == s]
    for (g in genes) {
      x <- as.numeric(mat[g, si])
      cpm <- log1p(1e4 * x / pmax(nCount, 1))
      pb_rows[[length(pb_rows) + 1]] <- data.frame(
        compartment = label,
        sample_name = s,
        model = as.character(m0),
        gene_mouse = g,
        n_cells = length(si),
        pct_expr = mean(x > 0) * 100,
        mean_logcpm = mean(cpm),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, pb_rows)
}

pb_contrast <- function(pb, gene, compartment) {
  d <- pb[pb$gene_mouse == gene & pb$compartment == compartment, ]
  if (nrow(d) < 4) {
    return(data.frame(
      compartment = compartment, gene_mouse = gene,
      n_Naive = NA, n_IS = NA, n_CSD = NA,
      mean_Naive = NA, mean_IS = NA, mean_CSD = NA,
      p_NvIS = NA, p_NvCSD = NA, p_chal_base = NA,
      stringsAsFactors = FALSE
    ))
  }
  safe_w <- function(a, b) {
    if (length(a) < 2 || length(b) < 2) return(NA_real_)
    # t-test if both sides >=3 else wilcox
    if (length(a) >= 3 && length(b) >= 3) return(t.test(a, b)$p.value)
    wilcox.test(a, b)$p.value
  }
  a <- d$mean_logcpm[d$model == "Naive"]
  b <- d$mean_logcpm[d$model == "IS"]
  c <- d$mean_logcpm[d$model == "CSD"]
  chal <- d$mean_logcpm[d$model %in% c("IS", "CSD")]
  base <- d$mean_logcpm[d$model %in% c("Naive", "PBS", "Control")]
  data.frame(
    compartment = compartment,
    gene_mouse = gene,
    n_Naive = length(a), n_IS = length(b), n_CSD = length(c),
    mean_Naive = mean(a), mean_IS = if (length(b)) mean(b) else NA_real_,
    mean_CSD = if (length(c)) mean(c) else NA_real_,
    p_NvIS = safe_w(a, b), p_NvCSD = safe_w(a, c), p_chal_base = safe_w(chal, base),
    stringsAsFactors = FALSE
  )
}

# ---- 1) cell-level: all neurons ----
message("cell-level neuron contrasts ...")
neu <- meta$class == "neuron"
meta_n <- meta[neu, ]
idx_n <- which(neu)

cell_long <- list()
cell_stats <- list()
for (i in seq_len(nrow(panel))) {
  g <- panel$gene_mouse[i]
  h <- panel$gene_human[i]
  r <- cell_summary(g, idx_n, meta_n)
  tl <- r$tab
  tl$gene_human <- h
  tl$gene_mouse <- g
  tl$compartment <- "neuron"
  tl$role <- panel$role[i]
  tl$validation_tier <- panel$validation_tier[i]
  cell_long[[i]] <- tl
  cell_stats[[i]] <- data.frame(
    gene_human = h, gene_mouse = g, compartment = "neuron",
    role = panel$role[i], validation_tier = panel$validation_tier[i],
    pct_Naive = r$pct_N, pct_IS = r$pct_IS, pct_CSD = r$pct_CSD,
    dPct_IS = r$pct_IS - r$pct_N, dPct_CSD = r$pct_CSD - r$pct_N,
    mean_Naive = r$mean_N, mean_IS = r$mean_IS, mean_CSD = r$mean_CSD,
    p_KW = r$kw_p, p_NvIS = r$p_NvIS, p_NvCSD = r$p_NvCSD, p_chal_base = r$p_chal_base,
    stringsAsFactors = FALSE
  )
}
cell_long_df <- do.call(rbind, cell_long)
cell_stats_df <- do.call(rbind, cell_stats)
cell_stats_df$padj_NvIS <- p.adjust(cell_stats_df$p_NvIS, "BH")
cell_stats_df$padj_NvCSD <- p.adjust(cell_stats_df$p_NvCSD, "BH")
cell_stats_df$padj_chal <- p.adjust(cell_stats_df$p_chal_base, "BH")
# consistent direction both challenges
cell_stats_df$dir_IS <- ifelse(cell_stats_df$dPct_IS > 0, "up", ifelse(cell_stats_df$dPct_IS < 0, "down", "flat"))
cell_stats_df$dir_CSD <- ifelse(cell_stats_df$dPct_CSD > 0, "up", ifelse(cell_stats_df$dPct_CSD < 0, "down", "flat"))
cell_stats_df$both_same_dir <- cell_stats_df$dir_IS == cell_stats_df$dir_CSD & cell_stats_df$dir_IS != "flat"
# require same direction for "both-model" claim (IS↑/CSD↓ is model-dependent)
cell_stats_df$sig_both_models <- (
  cell_stats_df$padj_NvIS < 0.05 & cell_stats_df$padj_NvCSD < 0.05 & cell_stats_df$both_same_dir
)

write.table(cell_long_df, file.path(OUT, "celllevel_by_model_long.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cell_stats_df, file.path(OUT, "celllevel_neuron_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# niche: NP for primary mito/immune; Fibroblast_Mgp for LRP1; Immune for Cx3cr1
niche_specs <- list(
  list(sub = "NP", genes = c("Stat6", "Slc25a38", "Phactr1", "Bcar1", "Reep3", "Vdac1", "Sucla2", "Mtch1", "Hmox2")),
  list(sub = "Fibroblast_Mgp", genes = c("Lrp1")),
  list(sub = "Immune", genes = c("Cx3cr1", "Stat6"))
)
niche_rows <- list()
for (ns in niche_specs) {
  mask <- meta$subtype == ns$sub
  if (sum(mask) < 50) next
  mu <- meta[mask, ]
  ix <- which(mask)
  for (g in intersect(ns$genes, panel$gene_mouse)) {
    r <- cell_summary(g, ix, mu)
    h <- panel$gene_human[panel$gene_mouse == g]
    niche_rows[[length(niche_rows) + 1]] <- data.frame(
      gene_human = h, gene_mouse = g, compartment = ns$sub,
      pct_Naive = r$pct_N, pct_IS = r$pct_IS, pct_CSD = r$pct_CSD,
      dPct_IS = r$pct_IS - r$pct_N, dPct_CSD = r$pct_CSD - r$pct_N,
      mean_Naive = r$mean_N, mean_IS = r$mean_IS, mean_CSD = r$mean_CSD,
      p_KW = r$kw_p, p_NvIS = r$p_NvIS, p_NvCSD = r$p_NvCSD, p_chal_base = r$p_chal_base,
      stringsAsFactors = FALSE
    )
  }
}
niche_df <- do.call(rbind, niche_rows)
if (!is.null(niche_df) && nrow(niche_df)) {
  niche_df$padj_NvIS <- p.adjust(niche_df$p_NvIS, "BH")
  niche_df$padj_NvCSD <- p.adjust(niche_df$p_NvCSD, "BH")
  write.table(niche_df, file.path(OUT, "celllevel_niche_contrasts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- 2) sample pseudobulk ----
message("sample pseudobulk (neuron + NP) ...")
genes <- panel$gene_mouse
pb_neu <- pseudobulk_table(genes, meta$class == "neuron", "neuron")
pb_np  <- pseudobulk_table(intersect(genes, c("Stat6", "Slc25a38", "Phactr1", "Bcar1", "Reep3",
                                              "Vdac1", "Sucla2", "Mtch1", "Hmox2", "Cfdp1", "Lrp1")),
                           meta$subtype == "NP", "NP")
pb_all <- rbind(pb_neu, pb_np)
write.table(pb_all, file.path(OUT, "pseudobulk_sample_mean_logcpm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pb_stats <- do.call(rbind, c(
  lapply(unique(pb_neu$gene_mouse), function(g) pb_contrast(pb_neu, g, "neuron")),
  lapply(unique(pb_np$gene_mouse), function(g) pb_contrast(pb_np, g, "NP"))
))
# BH within compartment
pb_stats$padj_NvIS <- NA_real_
pb_stats$padj_NvCSD <- NA_real_
for (comp in unique(pb_stats$compartment)) {
  ii <- which(pb_stats$compartment == comp)
  pb_stats$padj_NvIS[ii] <- p.adjust(pb_stats$p_NvIS[ii], "BH")
  pb_stats$padj_NvCSD[ii] <- p.adjust(pb_stats$p_NvCSD[ii], "BH")
}
pb_stats$gene_human <- panel$gene_human[match(pb_stats$gene_mouse, panel$gene_mouse)]
pb_stats$delta_IS <- pb_stats$mean_IS - pb_stats$mean_Naive
pb_stats$delta_CSD <- pb_stats$mean_CSD - pb_stats$mean_Naive
write.table(pb_stats, file.path(OUT, "pseudobulk_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 3) master verdict for story card ----
message("write master summary ...")
merge_h <- function(df) {
  df$tier <- panel$validation_tier[match(df$gene_human, panel$gene_human)]
  df
}
cs <- merge_h(cell_stats_df)
pb_n <- pb_stats[pb_stats$compartment == "neuron", ]

master <- data.frame(
  gene_human = cs$gene_human,
  gene_mouse = cs$gene_mouse,
  validation_tier = cs$validation_tier,
  role = cs$role,
  cell_pct_Naive = round(cs$pct_Naive, 1),
  cell_pct_IS = round(cs$pct_IS, 1),
  cell_pct_CSD = round(cs$pct_CSD, 1),
  cell_dPct_IS = round(cs$dPct_IS, 1),
  cell_dPct_CSD = round(cs$dPct_CSD, 1),
  cell_dir = paste0(cs$dir_IS, "/", cs$dir_CSD),
  cell_both_same_dir = cs$both_same_dir,
  cell_padj_NvIS = signif(cs$padj_NvIS, 3),
  cell_padj_NvCSD = signif(cs$padj_NvCSD, 3),
  cell_sig_both = cs$sig_both_models,
  stringsAsFactors = FALSE
)
j <- match(master$gene_mouse, pb_n$gene_mouse)
master$pb_n_Naive <- pb_n$n_Naive[j]
master$pb_n_IS <- pb_n$n_IS[j]
master$pb_n_CSD <- pb_n$n_CSD[j]
master$pb_delta_IS <- signif(pb_n$delta_IS[j], 3)
master$pb_delta_CSD <- signif(pb_n$delta_CSD[j], 3)
master$pb_padj_NvIS <- signif(pb_n$padj_NvIS[j], 3)
master$pb_padj_NvCSD <- signif(pb_n$padj_NvCSD[j], 3)
master$pb_sig_IS <- !is.na(master$pb_padj_NvIS) & master$pb_padj_NvIS < 0.05
master$pb_sig_CSD <- !is.na(master$pb_padj_NvCSD) & master$pb_padj_NvCSD < 0.05

# interpretation flag
master$verdict <- ifelse(
  master$cell_sig_both & master$cell_both_same_dir,
  "consistent_both_models_cell",
  ifelse(master$cell_padj_NvIS < 0.05 | master$cell_padj_NvCSD < 0.05,
         "model_dependent_or_one_sided",
         "weak_or_absent")
)
# upgrade note if pb also supports
master$pb_support <- master$pb_sig_IS | master$pb_sig_CSD

write.table(master, file.path(OUT, "master_validation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# short README
readme <- c(
  "# mouse_TG_GSE197289_model — independent tissue validation (chapter 25)",
  "",
  "Human TG (GSE197289) has **no migraine case/control labels**. Mouse TG carries `model`:",
  "Naive / PBS / Control / IS (inflammatory soup) / CSD.",
  "",
  "## Design",
  "- Panel: core9 + mito neighbors (HMOX2, VDAC1, SUCLA2, MTCH1)",
  "- Primary consistent candidates (expected): STAT6, SLC25A38, BCAR1",
  "- Cell-level: neurons (log1p CP10k); BH across panel",
  "- Pseudobulk: sample × compartment mean logcpm; t-test when n≥3/side",
  "- Caveat: cell-level p-values are inflated by large N; prefer pb_ columns for formal claims",
  "",
  "## Key files",
  "- `validation_gene_panel.tsv`",
  "- `celllevel_neuron_contrasts.tsv` / `celllevel_niche_contrasts.tsv`",
  "- `pseudobulk_sample_mean_logcpm.tsv` / `pseudobulk_contrasts.tsv`",
  "- `master_validation_summary.tsv` ← review this first",
  "",
  paste("Generated:", Sys.time())
)
writeLines(readme, file.path(OUT, "README.md"))

message("done → ", OUT)
print(master[, c("gene_human", "validation_tier", "cell_dPct_IS", "cell_dPct_CSD",
                 "cell_dir", "cell_sig_both", "pb_sig_IS", "pb_sig_CSD", "verdict")])

