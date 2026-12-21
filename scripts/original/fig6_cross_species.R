#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Figure 6 — GSE197289 human + mouse TG only.
# A1/B1 UMAP (Seurat + Harmony), A2 Seurat::DotPlot,
# B2 sample-pseudobulk log2FC strip by subtype (Naive vs IS / CSD).
# No PBMC, no blood bulk, no snATAC. No simulated numbers.

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(ggrepel)
  library(ggrastr)
  library(patchwork)
  library(Seurat)
  library(harmony)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
if (!nzchar(ROOT)) stop("MIGRAINE_PROJECT_ROOT is required")
FIG <- file.path(ROOT, "figures/fig6_v3")
STATS <- file.path(FIG, "stats_tables")
WORK <- file.path(FIG, "work")
dir.create(STATS, recursive = TRUE, showWarnings = FALSE)
dir.create(WORK, recursive = TRUE, showWarnings = FALSE)

HUMAN_RDS <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/human_counts.rds")
MOUSE_RDS <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
HUMAN_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_human/GSE197289_snRNA-seq_human_barcode_meta.csv.gz")
MOUSE_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")

FORCE <- Sys.getenv("FIG6_FORCE", "0") == "1"
set.seed(1)

GENES12 <- c("STAT6", "SLC25A38", "PHACTR1", "CFDP1", "LYVE1", "REEP3",
             "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1", "LRP1")
to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))
GENES12_M <- to_mouse(GENES12)
names(GENES12_M) <- GENES12

NEURON <- c("cLTMR", "NF1", "NF2", "NF3", "NP", "PEP", "SST", "TRPM8", "Injured")
NONNEURON <- c("Satglia", "Schwann_M", "Schwann_N",
               "Fibroblast_Apod", "Fibroblast_Dcn", "Fibroblast_Mgp",
               "Immune", "Vascular")
CT_LEVELS <- c(NEURON, NONNEURON)

CT_COLS <- c(
  cLTMR = "#7B4173", NF1 = "#9E9AC8", NF2 = "#6A51A3", NF3 = "#3F007D",
  NP = "#CB181D", PEP = "#FB6A4A", SST = "#F16913", TRPM8 = "#FD8D3C",
  Injured = "#BDBDBD",
  Satglia = "#4292C6", Schwann_M = "#2171B5", Schwann_N = "#084594",
  Fibroblast_Apod = "#74C476", Fibroblast_Dcn = "#238B45", Fibroblast_Mgp = "#00441B",
  Immune = "#CE1256", Vascular = "#810F7C"
)

star_from_p <- function(p) {
  ifelse(is.na(p) | p >= 0.05, "ns",
         ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*")))
}

save_ggplot <- function(stem, plot, width, height) {
  png_f <- file.path(FIG, paste0(stem, ".png"))
  pdf_f <- file.path(FIG, paste0(stem, ".pdf"))
  ggsave(png_f, plot, width = width, height = height, dpi = 300, bg = "white")
  ggsave(pdf_f, plot, width = width, height = height, device = cairo_pdf, bg = "white")
  message("wrote ", stem)
}

align_mat_meta <- function(mat, meta) {
  bc <- as.character(meta$V1)
  common <- intersect(colnames(mat), bc)
  mat <- mat[, common, drop = FALSE]
  meta <- meta[match(common, bc), , drop = FALSE]
  stopifnot(ncol(mat) == nrow(meta), all(colnames(mat) == as.character(meta$V1)))
  rownames(meta) <- as.character(meta$V1)
  list(mat = mat, meta = meta)
}

theme_fig <- function(base = 9) {
  theme_classic(base_size = base, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", size = base + 1),
      plot.subtitle = element_text(size = base - 2, color = "grey20"),
      legend.key.size = unit(0.32, "cm"),
      legend.text = element_text(size = base - 2)
    )
}

summarize_genes <- function(mat, meta, genes, species, human_names = NULL) {
  present <- intersect(genes, rownames(mat))
  ct <- as.character(meta$subtype)
  cls <- if ("class" %in% colnames(meta)) as.character(meta$class) else NA_character_
  rows <- list()
  for (g in genes) {
    if (!(g %in% present)) {
      rows[[length(rows) + 1]] <- data.frame(
        species = species, gene_matrix = g,
        gene_human = if (!is.null(human_names)) unname(human_names[g]) else g,
        present = 0, celltype = NA_character_, class = NA_character_,
        n_cells = 0, mean_raw = NA_real_, mean_log1p = NA_real_, pct = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }
    v <- as.numeric(mat[g, ])
    for (u in sort(unique(ct))) {
      idx <- which(ct == u)
      vv <- v[idx]
      rows[[length(rows) + 1]] <- data.frame(
        species = species, gene_matrix = g,
        gene_human = if (!is.null(human_names)) unname(human_names[g]) else g,
        present = 1, celltype = u,
        class = unique(cls[idx])[1],
        n_cells = length(idx),
        mean_raw = mean(vv),
        mean_log1p = mean(log1p(vv)),
        pct = 100 * mean(vv > 0),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

neuron_neighbors <- function(mat, meta, seeds, out_prefix) {
  idx_n <- which(as.character(meta$class) == "neuron")
  message(out_prefix, " neurons ", length(idx_n))
  pct_n <- Matrix::rowMeans(mat[, idx_n, drop = FALSE] > 0)
  keep <- which(pct_n >= 0.05)
  seed_ok <- intersect(seeds, rownames(mat))
  S <- log1p(as.matrix(mat[seed_ok, idx_n, drop = FALSE]))
  Ss <- t(scale(t(S)))
  Ss[is.na(Ss)] <- 0
  keep <- setdiff(keep, match(seed_ok, rownames(mat)))
  nb_rows <- list()
  block <- 400
  for (i in seq(1, length(keep), by = block)) {
    ii <- keep[i:min(i + block - 1, length(keep))]
    X <- log1p(as.matrix(mat[ii, idx_n, drop = FALSE]))
    Xs <- t(scale(t(X)))
    Xs[is.na(Xs)] <- 0
    r <- (Xs %*% t(Ss)) / (length(idx_n) - 1)
    for (si in seq_along(seed_ok)) {
      nb_rows[[length(nb_rows) + 1]] <- data.frame(
        seed = seed_ok[si],
        gene = rownames(mat)[ii],
        pearson_r = as.numeric(r[, si]),
        pct_neuron = 100 * pct_n[ii],
        stringsAsFactors = FALSE
      )
    }
  }
  nb <- do.call(rbind, nb_rows)
  nb <- nb[is.finite(nb$pearson_r), ]
  nb$abs_r <- abs(nb$pearson_r)
  nb <- nb[order(nb$seed, -nb$abs_r), ]
  write.table(nb, file.path(STATS, paste0(out_prefix, "_neuron_all_cor.csv")),
              sep = ",", quote = FALSE, row.names = FALSE)
  top <- do.call(rbind, lapply(seed_ok, function(s) head(nb[nb$seed == s, ], 150)))
  write.table(top, file.path(STATS, paste0(out_prefix, "_neuron_top150_neighbors.csv")),
              sep = ",", quote = FALSE, row.names = FALSE)
  c2_genes <- unique(c(seed_ok, unlist(lapply(seed_ok, function(s) head(nb$gene[nb$seed == s], 20)))))
  c2_genes <- intersect(c2_genes, rownames(mat))
  M2 <- log1p(as.matrix(mat[c2_genes, idx_n, drop = FALSE]))
  corm <- cor(t(M2), use = "pairwise.complete.obs")
  write.table(data.frame(gene = rownames(corm), corm, check.names = FALSE),
              file.path(STATS, paste0(out_prefix, "_neuron_cormat.csv")),
              sep = ",", quote = FALSE, row.names = FALSE)
  invisible(nb)
}

make_seurat_umap <- function(mat, meta, batch_col, cache_rds, label) {
  if (!FORCE && file.exists(cache_rds) && file.info(cache_rds)$size > 1e6) {
    message("reuse UMAP cache ", cache_rds)
    return(readRDS(cache_rds))
  }
  message("Seurat UMAP ", label, " cells=", ncol(mat), " genes=", nrow(mat))
  keep_cols <- intersect(
    c("subtype", "class", "donor", "library", "ganglia", "sample_name", "model", "sex"),
    colnames(meta)
  )
  md <- meta[, keep_cols, drop = FALSE]
  seu <- CreateSeuratObject(counts = mat, meta.data = md, min.cells = 0, min.features = 0)
  seu$subtype <- factor(as.character(seu$subtype),
                        levels = CT_LEVELS[CT_LEVELS %in% unique(as.character(seu$subtype))])
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  seu <- RunPCA(seu, npcs = 30, features = VariableFeatures(seu), verbose = FALSE)
  md0 <- seu[[]]
  red <- "pca"
  if (!is.null(batch_col) && batch_col %in% colnames(md0)) {
    nbat <- length(unique(md0[[batch_col]]))
    message("Harmony by ", batch_col, " n=", nbat)
    seu_h <- tryCatch(
      RunHarmony(seu, group.by.vars = batch_col, verbose = FALSE),
      error = function(e) {
        message("Harmony failed: ", e$message, " — UMAP on PCA")
        NULL
      }
    )
    if (!is.null(seu_h) && "harmony" %in% Reductions(seu_h)) {
      seu <- seu_h
      red <- "harmony"
    }
  }
  seu <- RunUMAP(seu, reduction = red, dims = 1:30, verbose = FALSE)
  emb <- as.data.frame(Embeddings(seu, "umap"))
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  out <- cbind(barcode = colnames(seu), emb, seu[[]])
  saveRDS(out, cache_rds)
  list(emb = out, seu = seu)
}

welch_p <- function(A, B) {
  n1 <- ncol(A); n2 <- ncol(B)
  ma <- rowMeans(A); mb <- rowMeans(B)
  va <- rowSums((A - ma)^2) / pmax(n1 - 1, 1)
  vb <- rowSums((B - mb)^2) / pmax(n2 - 1, 1)
  se <- sqrt(va / n1 + vb / n2)
  tstat <- (mb - ma) / se
  df <- se^4 / ((va / n1)^2 / pmax(n1 - 1, 1) + (vb / n2)^2 / pmax(n2 - 1, 1))
  p <- 2 * pt(-abs(tstat), df)
  p[!is.finite(p)] <- 1
  p
}

plot_umap <- function(emb, color_by, title, subtitle, stem, width, height, legend_ncol = 1) {
  d <- emb
  d$lab <- droplevels(factor(as.character(d[[color_by]]),
                             levels = if (color_by == "subtype") CT_LEVELS else sort(unique(as.character(d[[color_by]])))))
  pal <- if (color_by == "subtype") {
    CT_COLS[names(CT_COLS) %in% levels(d$lab)]
  } else {
    NULL
  }
  p <- ggplot(d, aes(UMAP_1, UMAP_2, color = lab)) +
    rasterise(geom_point(size = 0.18, stroke = 0), dpi = 320) +
    coord_equal() +
    labs(title = title, subtitle = subtitle, color = NULL, x = "UMAP 1", y = "UMAP 2") +
    theme_fig(9) +
    theme(legend.position = "right") +
    guides(color = guide_legend(override.aes = list(size = 2.4, alpha = 1), ncol = legend_ncol))
  if (!is.null(pal) && length(pal)) p <- p + scale_color_manual(values = pal, na.value = "grey70")
  save_ggplot(stem, p, width, height)
  p
}

# ---------------------------------------------------------------------------
# Mouse first: B2 does not need Seurat
# ---------------------------------------------------------------------------
message("load mouse TG ...")
mmat <- readRDS(MOUSE_RDS)
mmeta <- read.csv(MOUSE_META, stringsAsFactors = FALSE)
al <- align_mat_meta(mmat, mmeta)
mmat <- al$mat; mmeta <- al$meta
message("mouse cells ", ncol(mmat), " genes ", nrow(mmat))
mmeta$model <- as.character(mmeta$model)
mmeta$subtype <- as.character(mmeta$subtype)
mmeta$sample_name <- as.character(mmeta$sample_name)

m_sum <- summarize_genes(mmat, mmeta, unname(GENES12_M), "mouse_TG",
                         human_names = setNames(names(GENES12_M), unname(GENES12_M)))
write.table(m_sum, file.path(STATS, "Fig6A_mouseTG_gene_by_celltype.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

# ---- B2 sample pseudobulk per subtype (aggregated CP10k); BH within subtype×contrast ----
b2_cache <- file.path(STATS, "Fig6B2_subtype_gene_contrasts.csv")
if (FORCE || !file.exists(b2_cache)) {
  message("B2 mouse subtype sample pseudobulk ...")
  min_cells <- 15L
  subtypes <- CT_LEVELS[CT_LEVELS %in% unique(mmeta$subtype)]
  contrast_rows <- list()
  for (ct in subtypes) {
    idx_ct <- which(mmeta$subtype == ct)
    samples <- unique(mmeta$sample_name[idx_ct])
    samp_keep <- list()
    for (s in samples) {
      si <- idx_ct[mmeta$sample_name[idx_ct] == s]
      if (length(si) < min_cells) next
      cs <- Matrix::rowSums(mmat[, si, drop = FALSE])
      lib <- sum(mmeta$nCount_RNA[si])
      if (!is.finite(lib) || lib <= 0) next
      samp_keep[[s]] <- list(
        model = mmeta$model[si][1],
        n_cells = length(si),
        cp10k = as.numeric(1e4 * cs / lib)
      )
    }
    if (length(samp_keep) < 4) {
      message("  skip ", ct, " too few samples")
      next
    }
    models <- vapply(samp_keep, `[[`, "", "model")
    naive <- names(samp_keep)[models == "Naive"]
    isv <- names(samp_keep)[models == "IS"]
    csd <- names(samp_keep)[models == "CSD"]
    mat_s <- do.call(cbind, lapply(samp_keep, `[[`, "cp10k"))
    colnames(mat_s) <- names(samp_keep)
    rownames(mat_s) <- rownames(mmat)
    keep_g <- which(rowMeans(mat_s) >= 0.05)
    if (length(keep_g) < 10) next
    one_contrast <- function(a_s, b_s, contrast) {
      if (length(a_s) < 3 || length(b_s) < 3) return(NULL)
      A <- mat_s[keep_g, a_s, drop = FALSE]
      B <- mat_s[keep_g, b_s, drop = FALSE]
      ma <- rowMeans(A)
      mb <- rowMeans(B)
      data.frame(
        subtype = ct,
        contrast = contrast,
        gene_mouse = rownames(A),
        n_ref = length(a_s),
        n_test = length(b_s),
        mean_cp10k_ref = as.numeric(ma),
        mean_cp10k_test = as.numeric(mb),
        log2FC = as.numeric(log2((mb + 1e-3) / (ma + 1e-3))),
        pval = as.numeric(welch_p(A, B)),
        stringsAsFactors = FALSE
      )
    }
    contrast_rows[[length(contrast_rows) + 1]] <- one_contrast(naive, isv, "IS_vs_Naive")
    contrast_rows[[length(contrast_rows) + 1]] <- one_contrast(naive, csd, "CSD_vs_Naive")
    message("  DE ", ct, " Naive=", length(naive), " IS=", length(isv), " CSD=", length(csd),
            " genes=", length(keep_g))
  }
  b2 <- do.call(rbind, contrast_rows)
  b2 <- b2[!is.na(b2$pval), ]
  b2$padj <- NA_real_
  for (k in split(seq_len(nrow(b2)), paste(b2$subtype, b2$contrast))) {
    b2$padj[k] <- p.adjust(b2$pval[k], "BH")
  }
  b2$gene_human <- names(GENES12_M)[match(b2$gene_mouse, GENES12_M)]
  b2$is_core <- b2$gene_mouse %in% c("Slc25a38", "Stat6")
  b2$is_candidate <- b2$gene_mouse %in% unname(GENES12_M)
  b2$star <- star_from_p(b2$padj)
  write.table(b2, b2_cache, sep = ",", quote = FALSE, row.names = FALSE)
  write.table(b2[b2$is_candidate, ], file.path(STATS, "Fig6B2_candidate_contrasts.csv"),
              sep = ",", quote = FALSE, row.names = FALSE)
} else {
  message("reuse B2 cache")
  b2 <- read.csv(b2_cache, stringsAsFactors = FALSE)
}

# plotted subset: FDR hits + high |lfc| + all candidates
plot_b2 <- b2[b2$is_candidate | (!is.na(b2$padj) & b2$padj < 0.05) | abs(b2$log2FC) >= 0.75, ]
write.table(plot_b2, file.path(STATS, "Fig6B2_plotted.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

core_tab <- b2[b2$is_core, ]
write.table(core_tab, file.path(STATS, "Fig6B2_STAT6_SLC_contrasts.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)
print(core_tab[, c("subtype", "contrast", "gene_mouse", "n_ref", "n_test", "log2FC", "padj", "star")])

b2_plot_df <- plot_b2
b2_plot_df$subtype <- factor(b2_plot_df$subtype, levels = CT_LEVELS[CT_LEVELS %in% unique(b2_plot_df$subtype)])
b2_plot_df$contrast <- factor(b2_plot_df$contrast,
                              levels = c("IS_vs_Naive", "CSD_vs_Naive"),
                              labels = c("IS vs Naive", "CSD vs Naive"))
b2_plot_df$pt_class <- ifelse(b2_plot_df$is_core, b2_plot_df$gene_mouse,
                              ifelse(!is.na(b2_plot_df$padj) & b2_plot_df$padj < 0.05 & b2_plot_df$log2FC < 0, "other down FDR<0.05",
                                     ifelse(!is.na(b2_plot_df$padj) & b2_plot_df$padj < 0.05 & b2_plot_df$log2FC > 0, "other up FDR<0.05", "ns / |lfc| filter")))
lab_df <- b2_plot_df[b2_plot_df$is_core, ]
lab_df$lab <- sprintf("%s\nlog2FC=%.2f %s", lab_df$gene_mouse, lab_df$log2FC, lab_df$star)

p_b2 <- ggplot(b2_plot_df, aes(subtype, log2FC)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
  rasterise(geom_jitter(data = subset(b2_plot_df, !is_core),
                        aes(color = pt_class), width = 0.22, height = 0,
                        size = 0.35, alpha = 0.45, stroke = 0), dpi = 280) +
  geom_point(data = subset(b2_plot_df, is_core),
             aes(color = pt_class), size = 2.4, stroke = 0.2) +
  geom_text_repel(
    data = lab_df,
    aes(label = lab, color = pt_class),
    size = 2.1, fontface = "italic", lineheight = 0.9,
    min.segment.length = 0, box.padding = 0.25, max.overlaps = 40,
    show.legend = FALSE
  ) +
  facet_grid(contrast ~ .) +
  scale_color_manual(
    values = c(
      Slc25a38 = "#C44E52", Stat6 = "#4C72B0",
      "other down FDR<0.05" = "#F4A6A6", "other up FDR<0.05" = "#A7C4E5",
      "ns / |lfc| filter" = "grey75"
    ),
    breaks = c("Slc25a38", "Stat6", "other down FDR<0.05", "other up FDR<0.05")
  ) +
  labs(
    x = NULL, y = "log2FC (sample pseudobulk CP10k)",
    color = NULL,
    title = "Mouse TG subtype-stratified DE (GSE197289)",
    subtitle = "Each point is a gene in one subtype. Sample-level t-test, BH within contrast across subtype×gene. Stars on STAT6/SLC25A38 use padj (ns/* /** /***), not a 0.01 cutoff. Naive is the reference. Grey = not FDR-significant (shown if |log2FC|>=0.75)."
  ) +
  theme_fig(9) +
  theme(
    axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 7),
    strip.text = element_text(face = "bold")
  )
save_ggplot("Fig6B2_mouse_subtype_DE", p_b2, 11.2, 7.2)

# mouse neuron neighbors
nb_m_f <- file.path(STATS, "Fig6C_mouseTG_neuron_top150_neighbors.csv")
if (FORCE || !file.exists(nb_m_f)) {
  neuron_neighbors(mmat, mmeta, c("Stat6", "Slc25a38"), "Fig6C_mouseTG")
} else {
  message("reuse mouse neighbors")
}

# mouse UMAP
m_cache <- file.path(WORK, "mouse_umap_emb.rds")
if (FORCE || !file.exists(m_cache) || file.info(m_cache)$size < 1e6) {
  mu <- make_seurat_umap(mmat, mmeta, batch_col = "sample_name",
                         cache_rds = m_cache, label = "mouse")
  memb <- mu$emb
  rm(mu); gc(verbose = FALSE)
} else {
  message("reuse mouse UMAP cache")
  memb <- readRDS(m_cache)
}
write.table(memb, file.path(STATS, "Fig6B1_mouse_umap_embeddings.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)
p_m1 <- plot_umap(
  memb, "subtype",
  "Mouse TG snRNA (GSE197289)",
  sprintf("n=%s nuclei; UMAP after Harmony on sample; labels from Yang/Renthal subtype",
          format(nrow(memb), big.mark = ",")),
  "Fig6B1_mouse_UMAP", 8.4, 5.6, legend_ncol = 1
)
if ("model" %in% colnames(memb)) {
  plot_umap(
    memb, "model",
    "Mouse TG colored by model",
    "Naive / PBS / Control / IS / CSD on the same embedding (not a second clustering)",
    "Fig6B1_mouse_UMAP_model", 7.2, 5.2, legend_ncol = 1
  )
}

rm(mmat, mmeta); gc(verbose = FALSE)

# ---------------------------------------------------------------------------
# Human
# ---------------------------------------------------------------------------
message("load human TG ...")
hmat <- readRDS(HUMAN_RDS)
hmeta <- read.csv(HUMAN_META, stringsAsFactors = FALSE)
al <- align_mat_meta(hmat, hmeta)
hmat <- al$mat; hmeta <- al$meta
message("human cells ", ncol(hmat), " genes ", nrow(hmat))
hmeta$subtype <- as.character(hmeta$subtype)

h_sum <- summarize_genes(hmat, hmeta, GENES12, "human_TG")
write.table(h_sum, file.path(STATS, "Fig6A_humanTG_gene_by_celltype.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

nb_h_f <- file.path(STATS, "Fig6C_humanTG_neuron_top150_neighbors.csv")
if (FORCE || !file.exists(nb_h_f)) {
  neuron_neighbors(hmat, hmeta, c("STAT6", "SLC25A38"), "Fig6C_humanTG")
} else {
  message("reuse human neighbors")
}

h_cache <- file.path(WORK, "human_umap_emb.rds")
need_dot <- FORCE || !file.exists(file.path(FIG, "Fig6A2_human_dotplot.png"))
if (FORCE || !file.exists(h_cache) || file.info(h_cache)$size < 1e6) {
  hu <- make_seurat_umap(hmat, hmeta, batch_col = "donor",
                         cache_rds = h_cache, label = "human")
  hemb <- hu$emb
  hseu <- hu$seu
} else {
  message("reuse human UMAP cache")
  hemb <- readRDS(h_cache)
  hseu <- NULL
}
write.table(hemb, file.path(STATS, "Fig6A1_human_umap_embeddings.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)
plot_umap(
  hemb, "subtype",
  "Human TG snRNA (GSE197289)",
  sprintf("n=%s nuclei from 3 donors (no migraine label); Harmony on donor; Yang/Renthal subtype",
          format(nrow(hemb), big.mark = ",")),
  "Fig6A1_human_UMAP", 8.4, 5.6, legend_ncol = 1
)

# A2 Seurat DotPlot
if (is.null(hseu)) {
  message("rebuild human Seurat for DotPlot only")
  keep_cols <- intersect(c("subtype", "class", "donor", "library", "ganglia"), colnames(hmeta))
  hseu <- CreateSeuratObject(counts = hmat, meta.data = hmeta[, keep_cols, drop = FALSE],
                             min.cells = 0, min.features = 0)
  hseu <- NormalizeData(hseu, verbose = FALSE)
}
genes_present <- intersect(GENES12, rownames(hseu))
hseu$subtype <- factor(as.character(hseu$subtype),
                       levels = rev(CT_LEVELS[CT_LEVELS %in% unique(as.character(hseu$subtype))]))
Idents(hseu) <- "subtype"
p_dot <- DotPlot(hseu, features = genes_present, cols = c("#F0F0F0", "#08306B"),
                 dot.scale = 6.5) +
  labs(
    title = "Human TG candidate genes (Seurat DotPlot)",
    subtitle = "Color = average expression in the assay data slot; size = percent of nuclei with count > 0. No disease contrast (none in the object)."
  ) +
  theme_fig(9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8),
    axis.text.y = element_text(size = 8),
    axis.title = element_blank()
  )
save_ggplot("Fig6A2_human_dotplot", p_dot, 8.8, 5.4)

# SLC pct print
slc <- h_sum[h_sum$gene_human == "SLC25A38" & h_sum$present == 1, ]
slc <- slc[order(-slc$pct), ]
print(slc[, c("celltype", "class", "n_cells", "pct")])

message("R fig6_cross_species done")
