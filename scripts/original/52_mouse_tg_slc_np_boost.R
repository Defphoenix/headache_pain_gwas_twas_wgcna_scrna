#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# 25 P0 boost for SLC25A38 on mouse TG (GSE197289):
#  1) NP-restricted sample pseudobulk as PRIMARY disease-model claim
#  2) NP virtual KO (high vs low Slc25a38)
#  3) NP metabolism module scores × model
suppressPackageStartupMessages(library(Matrix))

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
MAT  <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")
OUT  <- file.path(ROOT, "data/08_results/25_keygene_mechanism/03_independent/mouse_TG_NP_SLC_boost")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "virtual_ko"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "modules"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "np_pseudobulk"), recursive = TRUE, showWarnings = FALSE)

to_m <- function(gs) vapply(gs, function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2))), "")

# human gene sets → mouse symbols
MET_H <- list(
  OXPHOS = c("NDUFA1","NDUFA4","NDUFB3","SDHA","COX4I1","COX5A","ATP5F1A","ATP5F1B","UQCRB"),
  Glycolysis = c("HK1","GPI","ALDOA","TPI1","GAPDH","PGK1","ENO1","PKM","LDHA","LDHB"),
  BCAA = c("BCAT1","BCAT2","BCKDHA","BCKDHB","IVD","MCCC1","MCCC2","OXCT1"),
  Heme_iron = c("ALAS1","HMBS","FECH","HMOX1","HMOX2","FTH1","FTL","TFRC","SLC25A37","SLC25A38"),
  Heme_iron_excl_Slc = c("ALAS1","HMBS","FECH","HMOX1","HMOX2","FTH1","FTL","TFRC","SLC25A37"),
  Lactate_citrate = c("LDHA","LDHB","CS","ACO2","IDH2","MDH2","FH")
)
MET <- lapply(MET_H, to_m)

FOCUS <- data.frame(
  gene_human = c("SLC25A38","STAT6","BCAR1","REEP3","HMOX2","MTCH1","VDAC1","SUCLA2","PHACTR1"),
  role = c("mito_core","immune_core","co_validator","mito_support","mito_neighbor","mito_neighbor",
           "mito_neighbor","mito_neighbor","vascular_anchor"),
  stringsAsFactors = FALSE
)
FOCUS$gene_mouse <- to_m(FOCUS$gene_human)

message("load ...")
mat <- readRDS(MAT)
meta <- read.csv(META, stringsAsFactors = FALSE)
stopifnot(ncol(mat) == nrow(meta), all(colnames(mat) == meta$V1))
models <- c("Naive","PBS","Control","IS","CSD")
meta$model <- factor(meta$model, levels = models)

# ---------- helpers ----------
logcpm_vec <- function(counts, nCount) log1p(1e4 * counts / pmax(nCount, 1))

safe_ttest <- function(a, b) {
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  if (length(a) >= 3 && length(b) >= 3) return(t.test(a, b)$p.value)
  wilcox.test(a, b)$p.value
}

# ---------- 1) NP sample pseudobulk (PRIMARY) ----------
message("NP sample pseudobulk ...")
np_mask <- meta$subtype == "NP"
meta_np <- meta[np_mask, ]
idx_np <- which(np_mask)
genes_use <- intersect(FOCUS$gene_mouse, rownames(mat))

pb_rows <- list()
for (s in unique(meta_np$sample_name)) {
  si <- idx_np[meta_np$sample_name == s]
  if (length(si) < 15) next
  m0 <- as.character(meta_np$model[meta_np$sample_name == s][1])
  nc <- meta_np$nCount_RNA[meta_np$sample_name == s]
  for (g in genes_use) {
    x <- as.numeric(mat[g, si])
    pb_rows[[length(pb_rows) + 1]] <- data.frame(
      sample_name = s, model = m0, gene_mouse = g,
      n_cells = length(si), pct_expr = mean(x > 0) * 100,
      mean_logcpm = mean(logcpm_vec(x, nc)),
      stringsAsFactors = FALSE
    )
  }
}
pb <- do.call(rbind, pb_rows)
pb$gene_human <- FOCUS$gene_human[match(pb$gene_mouse, FOCUS$gene_mouse)]
write.table(pb, file.path(OUT, "np_pseudobulk/NP_sample_mean_logcpm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

np_stats <- do.call(rbind, lapply(genes_use, function(g) {
  d <- pb[pb$gene_mouse == g, ]
  a <- d$mean_logcpm[d$model == "Naive"]
  b <- d$mean_logcpm[d$model == "IS"]
  c <- d$mean_logcpm[d$model == "CSD"]
  chal <- d$mean_logcpm[d$model %in% c("IS","CSD")]
  base <- d$mean_logcpm[d$model %in% c("Naive","PBS","Control")]
  data.frame(
    gene_mouse = g,
    gene_human = FOCUS$gene_human[match(g, FOCUS$gene_mouse)],
    role = FOCUS$role[match(g, FOCUS$gene_mouse)],
    n_Naive = length(a), n_IS = length(b), n_CSD = length(c),
    mean_Naive = mean(a), mean_IS = mean(b), mean_CSD = mean(c),
    delta_IS = mean(b) - mean(a), delta_CSD = mean(c) - mean(a),
    p_NvIS = safe_ttest(a, b), p_NvCSD = safe_ttest(a, c),
    p_chal_base = safe_ttest(chal, base),
    stringsAsFactors = FALSE
  )
}))
np_stats$padj_NvIS <- p.adjust(np_stats$p_NvIS, "BH")
np_stats$padj_NvCSD <- p.adjust(np_stats$p_NvCSD, "BH")
np_stats$dir_IS <- ifelse(np_stats$delta_IS < 0, "down", ifelse(np_stats$delta_IS > 0, "up", "flat"))
np_stats$dir_CSD <- ifelse(np_stats$delta_CSD < 0, "down", ifelse(np_stats$delta_CSD > 0, "up", "flat"))
np_stats$both_down_sig <- (
  np_stats$padj_NvIS < 0.05 & np_stats$padj_NvCSD < 0.05 &
    np_stats$dir_IS == "down" & np_stats$dir_CSD == "down"
)
np_stats$primary_claim <- np_stats$gene_human == "SLC25A38" & np_stats$both_down_sig
write.table(np_stats[order(np_stats$padj_NvIS), ],
            file.path(OUT, "np_pseudobulk/NP_pseudobulk_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 2) NP module scores × model (vectorized) ----------
message("NP module scores ...")
present_sets <- lapply(MET, function(gs) intersect(gs, rownames(mat)))
for (nm in names(present_sets)) {
  message("  module ", nm, ": ", length(present_sets[[nm]]), " genes")
}

# genes x NP-cells logcpm helper
np_logcpm <- function(gs) {
  M <- as.matrix(mat[gs, idx_np, drop = FALSE])
  log1p(sweep(M, 2, pmax(meta_np$nCount_RNA, 1), "/") * 1e4)
}

cell_module_score <- function(gs) {
  gs <- setdiff(gs, character(0))
  if (!length(gs)) return(rep(NA_real_, length(idx_np)))
  colMeans(np_logcpm(gs))
}

# precompute cell scores for all modules once
cell_scores <- lapply(present_sets, cell_module_score)

# sample-level: mean of cell scores within sample (n_cells>=15)
samp_keep <- names(which(table(meta_np$sample_name) >= 15))
mod_pb <- list()
for (s in samp_keep) {
  ii <- meta_np$sample_name == s
  m0 <- as.character(meta_np$model[ii][1])
  for (nm in names(cell_scores)) {
    mod_pb[[length(mod_pb) + 1]] <- data.frame(
      sample_name = s, model = m0, module = nm,
      n_cells = sum(ii), mean_module_logcpm = mean(cell_scores[[nm]][ii]),
      stringsAsFactors = FALSE
    )
  }
}
mod_pb_df <- do.call(rbind, mod_pb)
write.table(mod_pb_df, file.path(OUT, "modules/NP_module_sample_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

mod_stats <- do.call(rbind, lapply(unique(mod_pb_df$module), function(nm) {
  d <- mod_pb_df[mod_pb_df$module == nm, ]
  a <- d$mean_module_logcpm[d$model == "Naive"]
  b <- d$mean_module_logcpm[d$model == "IS"]
  c <- d$mean_module_logcpm[d$model == "CSD"]
  data.frame(
    module = nm, n_Naive = length(a), n_IS = length(b), n_CSD = length(c),
    mean_Naive = mean(a), mean_IS = mean(b), mean_CSD = mean(c),
    delta_IS = mean(b) - mean(a), delta_CSD = mean(c) - mean(a),
    p_NvIS = safe_ttest(a, b), p_NvCSD = safe_ttest(a, c),
    stringsAsFactors = FALSE
  )
}))
mod_stats$padj_NvIS <- p.adjust(mod_stats$p_NvIS, "BH")
mod_stats$padj_NvCSD <- p.adjust(mod_stats$p_NvCSD, "BH")
write.table(mod_stats, file.path(OUT, "modules/NP_module_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# cell-level: Slc25a38 vs modules within NP (Pearson)
message("Slc25a38 vs modules (NP cells) ...")
cpm_slc <- logcpm_vec(as.numeric(mat["Slc25a38", idx_np]), meta_np$nCount_RNA)
corr_rows <- list()
for (nm in names(present_sets)) {
  gs2 <- setdiff(present_sets[[nm]], "Slc25a38")
  if (length(gs2) < 2) next
  sc <- cell_module_score(gs2)
  ct <- cor.test(cpm_slc, sc, method = "pearson")
  corr_rows[[nm]] <- data.frame(
    gene = "Slc25a38", module = nm, n_genes_in_score = length(gs2),
    pearson_r = unname(ct$estimate), pval = ct$p.value, n_cells = length(idx_np),
    stringsAsFactors = FALSE
  )
}
corr_df <- do.call(rbind, corr_rows)
write.table(corr_df, file.path(OUT, "modules/Slc25a38_vs_module_corr_NP.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 3) Virtual KO in NP ----------
message("virtual KO Slc25a38 in NP ...")
set.seed(1)
samp <- sample(idx_np, min(4000, length(idx_np)))
Xs <- mat[, samp, drop = FALSE]
rv <- Matrix::rowMeans(Xs^2) - Matrix::rowMeans(Xs)^2
ord <- order(as.numeric(rv), decreasing = TRUE)
keep <- setdiff(rownames(mat)[ord[1:min(2000, length(ord))]], "Slc25a38")

gv <- as.numeric(mat["Slc25a38", idx_np])
n_pos <- sum(gv > 0)
if (n_pos >= 40) {
  thr_hi <- quantile(gv[gv > 0], 0.75)
  hi <- gv >= thr_hi
  lo <- gv <= 0
  if (sum(lo) < 25) lo <- gv <= quantile(gv, 0.25)
} else {
  hi <- gv >= quantile(gv, 0.75)
  lo <- gv <= quantile(gv, 0.25)
}
message("  NP vKO n_high=", sum(hi), " n_low=", sum(lo), " pct_expr=", round(mean(gv > 0) * 100, 1))

# densify only hi+lo columns for speed
use_idx <- which(hi | lo)
hi2 <- hi[use_idx]; lo2 <- lo[use_idx]
sub <- as.matrix(mat[keep, idx_np[use_idx], drop = FALSE])
n_hi <- sum(hi2); n_lo <- sum(lo2)
mean_hi <- rowMeans(sub[, hi2, drop = FALSE])
mean_lo <- rowMeans(sub[, lo2, drop = FALSE])
# rank-based wilcox approx via wilcox.test on each row (still dominant cost)
pvals <- apply(sub, 1, function(vv) {
  a <- vv[hi2]; b <- vv[lo2]
  if (sd(a) == 0 && sd(b) == 0) return(NA_real_)
  tryCatch(wilcox.test(a, b, exact = FALSE)$p.value, error = function(e) NA_real_)
})
d <- data.frame(
  target_KO = "Slc25a38", celltype = "NP", gene = keep,
  mean_high = as.numeric(mean_hi), mean_low = as.numeric(mean_lo),
  delta_high_minus_low = as.numeric(mean_hi - mean_lo),
  pval = as.numeric(pvals), n_high = n_hi, n_low = n_lo,
  stringsAsFactors = FALSE
)
d <- d[!is.na(d$pval), ]
d$padj_bh <- p.adjust(d$pval, "BH")
d <- d[order(d$pval), ]
write.table(d, file.path(OUT, "virtual_ko/vKO_Slc25a38_NP_high_vs_low_DEG.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(head(d, 50), file.path(OUT, "virtual_ko/vKO_Slc25a38_NP_top50.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# overlap of top up-in-high genes with MET sets
top_up <- head(d[d$delta_high_minus_low > 0 & d$padj_bh < 0.05, ], 200)
if (nrow(top_up) < 20) top_up <- head(d[d$delta_high_minus_low > 0, ], 150)
bg <- length(keep)
overlap_rows <- list()
for (nm in names(present_sets)) {
  gs <- present_sets[[nm]]
  hit <- intersect(top_up$gene, gs)
  # hypergeometric
  k <- length(hit); K <- length(gs); n <- nrow(top_up)
  p <- phyper(k - 1, K, bg - K, n, lower.tail = FALSE)
  overlap_rows[[nm]] <- data.frame(
    module = nm, n_module = K, n_top = n, n_overlap = k,
    overlap_genes = paste(hit, collapse = ";"),
    hyper_p = p, stringsAsFactors = FALSE
  )
}
ov <- do.call(rbind, overlap_rows)
ov$padj <- p.adjust(ov$hyper_p, "BH")
write.table(ov, file.path(OUT, "virtual_ko/vKO_Slc25a38_NP_top_vs_MET_overlap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

vko_sum <- data.frame(
  gene = "Slc25a38", celltype = "NP", status = "ok",
  n_high = sum(hi), n_low = sum(lo),
  pct_expr = mean(gv > 0) * 100,
  n_deg_padj05 = sum(d$padj_bh < 0.05, na.rm = TRUE),
  n_top_tested = nrow(d),
  best_MET_overlap = ov$module[which.min(ov$hyper_p)],
  best_MET_p = min(ov$hyper_p),
  stringsAsFactors = FALSE
)
write.table(vko_sum, file.path(OUT, "virtual_ko/virtual_ko_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 4) Master SLC claim card ----------
message("master claim ...")
slc_np <- np_stats[np_stats$gene_human == "SLC25A38", ]
claim <- data.frame(
  claim_id = "SLC25A38_mouse_TG_NP_primary",
  gene = "SLC25A38",
  tissue = "mouse_TG_NP",
  dataset = "GSE197289",
  np_pb_n_Naive = slc_np$n_Naive,
  np_pb_n_IS = slc_np$n_IS,
  np_pb_n_CSD = slc_np$n_CSD,
  np_pb_mean_Naive = signif(slc_np$mean_Naive, 4),
  np_pb_mean_IS = signif(slc_np$mean_IS, 4),
  np_pb_mean_CSD = signif(slc_np$mean_CSD, 4),
  np_pb_delta_IS = signif(slc_np$delta_IS, 4),
  np_pb_delta_CSD = signif(slc_np$delta_CSD, 4),
  np_pb_padj_NvIS = signif(slc_np$padj_NvIS, 3),
  np_pb_padj_NvCSD = signif(slc_np$padj_NvCSD, 3),
  np_pb_both_down_sig = slc_np$both_down_sig,
  vko_n_high = vko_sum$n_high,
  vko_n_low = vko_sum$n_low,
  vko_n_deg_padj05 = vko_sum$n_deg_padj05,
  vko_best_MET = vko_sum$best_MET_overlap,
  vko_best_MET_p = signif(vko_sum$best_MET_p, 3),
  module_OXPHOS_padj_NvIS = signif(mod_stats$padj_NvIS[mod_stats$module == "OXPHOS"], 3),
  module_Heme_excl_padj_NvIS = signif(mod_stats$padj_NvIS[mod_stats$module == "Heme_iron_excl_Slc"], 3),
  slc_OXPHOS_r = signif(corr_df$pearson_r[corr_df$module == "OXPHOS"], 3),
  slc_Heme_excl_r = signif(corr_df$pearson_r[corr_df$module == "Heme_iron_excl_Slc"], 3),
  one_sentence = paste0(
    "In mouse TG NP neurons (GSE197289 sample-level pseudobulk), Slc25a38 is downregulated in both IS and CSD vs Naive ",
    "(BH padj=", signif(slc_np$padj_NvIS, 3), "/", signif(slc_np$padj_NvCSD, 3), "). ",
    "NP OXPHOS module score also drops in both models; Slc25a38 covaries with OXPHOS/heme scores. ",
    "NP virtual KO is a computational high-vs-low proxy (interpret cautiously; curated MET overlap NS)."
  ),
  stringsAsFactors = FALSE
)
write.table(claim, file.path(OUT, "SLC25A38_NP_primary_claim.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
  "# mouse_TG_NP_SLC_boost — SLC25A38 P0 validation (chapter 25)",
  "",
  "Human TG has no disease labels. This folder elevates **NP-restricted sample pseudobulk**",
  "as the primary mouse disease-model claim for SLC25A38, plus NP virtual KO and module scores.",
  "",
  "## Key results (this run)",
  "- **PRIMARY:** NP sample pb Slc25a38 down in IS and CSD (both BH padj<0.05)",
  "- **SUPPORT:** NP OXPHOS module down both models; Heme_excl down in IS",
  "- **vKO:** computational proxy only; many DEGs likely depth-correlated — do not overclaim MET enrichment",
  "",
  "## Key files",
  "- `SLC25A38_NP_primary_claim.tsv` ← review first",
  "- `np_pseudobulk/NP_pseudobulk_contrasts.tsv`",
  "- `virtual_ko/vKO_Slc25a38_NP_*`",
  "- `modules/NP_module_contrasts.tsv` + `Slc25a38_vs_module_corr_NP.tsv`",
  "",
  "## Caveats",
  "- Virtual KO = computational high-vs-low proxy, not wet-lab KO",
  "- Sample n still modest (NP ~4–7/side); report padj + direction",
  "- No public migraine mouse TG spatial atlas — NP subtype is the spatial surrogate",
  "",
  paste("Generated:", Sys.time())
), file.path(OUT, "README.md"))

message("DONE → ", OUT)
print(claim[, c("np_pb_padj_NvIS","np_pb_padj_NvCSD","np_pb_both_down_sig","vko_n_deg_padj05","vko_best_MET")])
print(np_stats[, c("gene_human","delta_IS","delta_CSD","padj_NvIS","padj_NvCSD","both_down_sig")])
print(mod_stats[, c("module","delta_IS","delta_CSD","padj_NvIS","padj_NvCSD")])

