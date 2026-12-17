#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# GSE197289 human TG: cell communication / metabolism / immune / virtual KO (6 genes)
suppressPackageStartupMessages(library(Matrix))

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
IN <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_human")
CONV <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/human_counts.rds")
OUT <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289")
KO <- c("PHACTR1", "LRP1", "CFDP1", "BCAR1", "STAT6", "SLC25A38")

dir.create(file.path(OUT, "02_cellcomm"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "03_metabolism_deep"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "04_immune"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "05_virtual_ko"), recursive = TRUE, showWarnings = FALSE)

LR <- list(
  c("TGFB1","TGFBR1"), c("TNF","TNFRSF1A"), c("IFNG","IFNGR1"), c("IL1B","IL1R1"),
  c("IL6","IL6R"), c("CXCL12","CXCR4"), c("CCL2","CCR2"), c("CX3CL1","CX3CR1"),
  c("ICAM1","ITGAL"), c("VEGFA","FLT1"), c("VEGFA","KDR"), c("PDGFA","PDGFRA"),
  c("JAG1","NOTCH1"), c("APOE","LRP1"), c("APP","LRP1"), c("LPL","LRP1"),
  c("CALR","LRP1"), c("GAS6","AXL"), c("THBS1","CD47"), c("WNT5A","FZD5")
)

MET <- list(
  OXPHOS = c("NDUFA1","NDUFA4","NDUFB3","SDHA","COX4I1","COX5A","ATP5F1A","ATP5F1B","UQCRB"),
  Glycolysis = c("HK1","GPI","ALDOA","TPI1","GAPDH","PGK1","ENO1","PKM","LDHA","LDHB"),
  BCAA = c("BCAT1","BCAT2","BCKDHA","BCKDHB","IVD","MCCC1","MCCC2","OXCT1"),
  Heme_iron = c("ALAS1","HMBS","FECH","HMOX1","FTH1","FTL","TFRC","SLC25A37","SLC25A38"),
  Lactate_citrate = c("LDHA","LDHB","CS","ACO2","IDH2","MDH2","FH")
)

IMM <- list(
  IFN = c("ISG15","IFIT1","IFIT3","MX1","STAT1","IRF7","OAS1"),
  Cytotoxicity = c("GZMB","PRF1","GNLY","NKG7"),
  Inflammation = c("IL1B","TNF","IL6","NLRP3","CCL2","S100A8","S100A9"),
  Antigen = c("HLA-DRA","HLA-DRB1","CD74","HLA-A","HLA-B")
)

message("load matrix...")
mat <- readRDS(CONV)
meta <- read.csv(file.path(IN, "GSE197289_snRNA-seq_human_barcode_meta.csv.gz"), stringsAsFactors = FALSE)
bc <- as.character(meta$V1)
common <- intersect(colnames(mat), bc)
mat <- mat[, common, drop = FALSE]
meta <- meta[match(common, bc), , drop = FALSE]
ct <- as.character(meta$subtype)
if (length(unique(ct)) < 3) ct <- as.character(meta$class)
meta$celltype <- ct
message("cells=", ncol(mat), " types=", length(unique(ct)))

mean_by_ct <- function(gene) {
  if (!(gene %in% rownames(mat))) return(NULL)
  v <- as.numeric(mat[gene, ])
  tapply(v, ct, mean)
}

# ---- cellcomm ----
message("cellcomm...")
rows <- list()
for (pair in LR) {
  lig <- pair[1]; rec <- pair[2]
  ml <- mean_by_ct(lig); mr <- mean_by_ct(rec)
  if (is.null(ml) || is.null(mr)) next
  for (src in names(ml)) for (tgt in names(mr)) {
    rows[[length(rows) + 1]] <- data.frame(
      ligand = lig, receptor = rec, source = src, target = tgt,
      score = as.numeric(ml[src]) * as.numeric(mr[tgt]),
      pair = paste(lig, rec, sep = "|"), stringsAsFactors = FALSE
    )
  }
}
lr <- do.call(rbind, rows)
write.table(lr[order(-lr$score), ], file.path(OUT, "02_cellcomm/lr_scores_all_subtypes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
focus <- lr[lr$receptor %in% c("LRP1", "CX3CR1") | lr$ligand %in% c("APOE", "APP", "CX3CL1"), ]
write.table(focus[order(-focus$score), ], file.path(OUT, "02_cellcomm/lr_focus_LRP1_CX3CR1.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c("# 02_cellcomm", "LR score = mean(L in source)*mean(R in target) on author subtypes."),
           file.path(OUT, "02_cellcomm/README.md"))

score_module <- function(genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 3) return(NULL)
  # mean of z-scored genes approx: rowMeans of scaled
  X <- mat[g, , drop = FALSE]
  # log1p CPM-like: already counts; use log1p
  X <- log1p(X)
  # center each gene
  mu <- Matrix::rowMeans(X)
  Xc <- X - mu
  as.numeric(Matrix::colMeans(Xc))
}

run_modules <- function(sets, subdir, prefix) {
  message(prefix, "...")
  scores <- list()
  for (nm in names(sets)) {
    s <- score_module(sets[[nm]])
    if (is.null(s)) next
    scores[[nm]] <- s
  }
  if (!length(scores)) return(invisible(NULL))
  # summarize by celltype
  rows <- list()
  for (nm in names(scores)) {
    for (u in sort(unique(ct))) {
      idx <- which(ct == u)
      rows[[length(rows) + 1]] <- data.frame(
        module = nm, celltype = u, n = length(idx),
        mean = mean(scores[[nm]][idx]), median = median(scores[[nm]][idx]),
        stringsAsFactors = FALSE
      )
    }
  }
  df <- do.call(rbind, rows)
  write.table(df, file.path(OUT, subdir, paste0(prefix, "_scores_by_celltype.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  # wide heatmap-like table
  wide <- reshape(df[, c("module", "celltype", "mean")], idvar = "module",
                  timevar = "celltype", direction = "wide")
  write.table(wide, file.path(OUT, subdir, paste0(prefix, "_mean_wide.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(scores)
}

met_scores <- run_modules(MET, "03_metabolism_deep", "metabolism")
imm_scores <- run_modules(IMM, "04_immune", "immune")

# correlate SLC25A38 / STAT6 with modules
corr_gene_mod <- function(gene, scores, outfile) {
  if (!(gene %in% rownames(mat))) return()
  v <- as.numeric(mat[gene, ])
  rows <- list()
  for (nm in names(scores)) {
    for (u in sort(unique(ct))) {
      idx <- which(ct == u)
      if (length(idx) < 30) next
      r <- suppressWarnings(cor(v[idx], scores[[nm]][idx]))
      rows[[length(rows) + 1]] <- data.frame(gene = gene, module = nm, celltype = u, pearson_r = r)
    }
  }
  if (length(rows)) write.table(do.call(rbind, rows), outfile, sep = "\t", quote = FALSE, row.names = FALSE)
}
if (!is.null(met_scores)) {
  corr_gene_mod("SLC25A38", met_scores, file.path(OUT, "03_metabolism_deep/corr_SLC25A38_vs_metabolism.tsv"))
  corr_gene_mod("REEP3", met_scores, file.path(OUT, "03_metabolism_deep/corr_REEP3_vs_metabolism.tsv"))
}
if (!is.null(imm_scores)) {
  corr_gene_mod("STAT6", imm_scores, file.path(OUT, "04_immune/corr_STAT6_vs_immune.tsv"))
  corr_gene_mod("CX3CR1", imm_scores, file.path(OUT, "04_immune/corr_CX3CR1_vs_immune.tsv"))
}
writeLines("# 03_metabolism_deep", file.path(OUT, "03_metabolism_deep/README.md"))
writeLines("# 04_immune", file.path(OUT, "04_immune/README.md"))

# ---- virtual KO ----
message("virtual KO...")
# subsample genes: high variance
set.seed(1)
# sparse-friendly variance on random up to 5k cells
samp <- sample(ncol(mat), min(5000, ncol(mat)))
Xs <- mat[, samp, drop = FALSE]
rv <- Matrix::rowMeans(Xs^2) - Matrix::rowMeans(Xs)^2
keep <- names(sort(as.numeric(rv), decreasing = TRUE))[1:min(2500, length(rv))]
keep <- rownames(mat)[order(as.numeric(rv), decreasing = TRUE)[1:min(2500, nrow(mat))]]

vko_sum <- list()
for (gene in KO) {
  message("  ", gene)
  if (!(gene %in% rownames(mat))) {
    vko_sum[[gene]] <- data.frame(gene = gene, status = "absent")
    next
  }
  g <- as.numeric(mat[gene, ])
  pct <- tapply(g > 0, ct, mean)
  best_ct <- names(which.max(pct))
  idx <- which(ct == best_ct)
  gv <- g[idx]
  hi <- gv >= quantile(gv[gv > 0], 0.75, na.rm = TRUE)
  if (sum(gv > 0) < 40) {
    hi <- gv >= quantile(gv, 0.75)
    lo <- gv <= quantile(gv, 0.25)
  } else {
    lo <- gv <= 0
    if (sum(lo) < 20) lo <- gv <= quantile(gv, 0.25)
  }
  if (sum(hi) < 15 || sum(lo) < 15) {
    vko_sum[[gene]] <- data.frame(gene = gene, status = "too_few", celltype = best_ct)
    next
  }
  sub <- mat[intersect(keep, rownames(mat)), idx, drop = FALSE]
  deg <- list()
  for (i in seq_len(nrow(sub))) {
    vv <- as.numeric(sub[i, ])
    a <- vv[hi]; b <- vv[lo]
    if (sd(a) == 0 && sd(b) == 0) next
    p <- tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA)
    deg[[length(deg) + 1]] <- data.frame(
      target_KO = gene, celltype = best_ct, gene = rownames(sub)[i],
      mean_high = mean(a), mean_low = mean(b),
      delta_high_minus_low = mean(a) - mean(b), pval = p,
      n_high = sum(hi), n_low = sum(lo), stringsAsFactors = FALSE
    )
  }
  d <- do.call(rbind, deg)
  d <- d[!is.na(d$pval), ]
  d$padj_bh <- p.adjust(d$pval, method = "BH")
  d <- d[order(d$pval), ]
  write.table(d, file.path(OUT, "05_virtual_ko", paste0("vKO_", gene, "_high_vs_low_DEG.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(head(d, 50), file.path(OUT, "05_virtual_ko", paste0("vKO_", gene, "_top50.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  vko_sum[[gene]] <- data.frame(
    gene = gene, status = "ok", celltype = best_ct,
    n_high = sum(hi), n_low = sum(lo),
    n_deg_padj05 = sum(d$padj_bh < 0.05, na.rm = TRUE),
    pct_expr_in_ct = mean(gv > 0) * 100
  )
}
write.table(do.call(rbind, vko_sum), file.path(OUT, "05_virtual_ko/virtual_ko_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  "# 05_virtual_ko",
  "Computational proxy: high vs low expressors within best subtype (not wet-lab KO).",
  paste("Genes:", paste(KO, collapse = ", "))
), file.path(OUT, "05_virtual_ko/README.md"))

message("OK GSE197289 deep → ", OUT)
