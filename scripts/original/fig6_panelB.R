#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Figure 6B — mouse only, strip volcano (up brick / down steel / ns grey).
# Four plots: author subtype × IS/CSD, merged cell type × IS/CSD.
# Human TG has no disease column. Uses sample-pseudobulk Welch tables, not FindMarkers.

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(ggrepel)
  library(ggrastr)
  library(dplyr)
  library(patchwork)
  library(scales)
})

set.seed(1)
ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
if (!nzchar(ROOT)) stop("MIGRAINE_PROJECT_ROOT is required")
FIG <- file.path(ROOT, "figures/fig6_updated_candidates")
STATS <- file.path(FIG, "stats_tables")
OLD <- file.path(ROOT, "figures/fig6_v3")
MOUSE_RDS <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
MOUSE_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")
dir.create(STATS, recursive = TRUE, showWarnings = FALSE)

# Liberation Sans is metric-compatible with Arial (Arial is not installed here).
FONT_DIR <- file.path(Sys.getenv("MIGRAINE_USER_ROOT"), ".local/share/R/gdtools/liberation-sans/fonts")
if (dir.exists(FONT_DIR) && requireNamespace("systemfonts", quietly = TRUE)) {
  systemfonts::register_font(
    name = "Arial",
    plain = file.path(FONT_DIR, "LiberationSans-Regular.ttf"),
    italic = file.path(FONT_DIR, "LiberationSans-Italic.ttf"),
    bold = file.path(FONT_DIR, "LiberationSans-Bold.ttf"),
    bolditalic = file.path(FONT_DIR, "LiberationSans-BoldItalic.ttf")
  )
}
conf <- file.path(STATS, "fonts.conf")
writeLines(c(
  '<?xml version="1.0"?>',
  '<!DOCTYPE fontconfig SYSTEM "fonts.dtd">',
  '<fontconfig>',
  '  <include ignore_missing="yes">/etc/fonts/fonts.conf</include>',
  paste0('  <dir>', FONT_DIR, '</dir>'),
  '  <alias>',
  '    <family>Arial</family>',
  '    <prefer><family>Liberation Sans</family></prefer>',
  '  </alias>',
  '</fontconfig>'
), conf)
Sys.setenv(FONTCONFIG_FILE = conf)

SUBTYPE_PAL <- c(
  cLTMR = "#8DD3C7", NF1 = "#FFFFB3", NF2 = "#BEBADA", NF3 = "#FB8072",
  NP = "#80B1D3", PEP = "#FDB462", SST = "#B3DE69", TRPM8 = "#FCCDE5",
  Injured = "#D9D9D9", Satglia = "#BC80BD", Schwann_M = "#CCEBC5", Schwann_N = "#FFED6F",
  Fibroblast_Dcn = "#A6CEE3", Fibroblast_Mgp = "#1F78B4", Immune = "#6A3D9A", Vascular = "#33A02C"
)
COARSE_PAL <- c(
  PEP = "#FDB462", SST = "#B3DE69", NP = "#80B1D3", `Other neuron` = "#BEBADA",
  Glial = "#BC80BD", Endo = "#33A02C", Fibroblast = "#A6CEE3", Immune = "#6A3D9A"
)

text_on <- function(hex) {
  rgb <- grDevices::col2rgb(hex) / 255
  y <- 0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  ifelse(y < 0.55, "white", "black")
}

wrap_ct <- function(x) {
  x <- gsub("_", "\n", x, fixed = TRUE)
  x <- gsub("Other neuron", "Other\nneuron", x, fixed = TRUE)
  x
}

GENES12_M <- c("Stat6", "Slc25a38", "Phactr1", "Cfdp1", "Lyve1", "Reep3",
               "Ilrun", "Polr3h", "Sox7", "Dtd1", "Bcar1", "Lrp1")
CORES <- c("Slc25a38", "Stat6")

SUBTYPE_LEVELS <- c("cLTMR", "NF1", "NF2", "NF3", "NP", "PEP", "SST", "TRPM8", "Injured",
                    "Satglia", "Schwann_M", "Schwann_N",
                    "Fibroblast_Dcn", "Fibroblast_Mgp", "Immune", "Vascular")
COARSE_LEVELS <- c("PEP", "SST", "NP", "Other neuron", "Glial", "Endo", "Fibroblast", "Immune")

coarse_of <- function(subtype) {
  ifelse(subtype == "PEP", "PEP",
  ifelse(subtype == "SST", "SST",
  ifelse(subtype == "NP", "NP",
  ifelse(subtype %in% c("cLTMR", "NF1", "NF2", "NF3", "TRPM8", "Injured"), "Other neuron",
  ifelse(subtype %in% c("Satglia", "Schwann_M", "Schwann_N"), "Glial",
  ifelse(subtype == "Vascular", "Endo",
  ifelse(grepl("^Fibroblast", subtype), "Fibroblast",
  ifelse(subtype == "Immune", "Immune", "Other"))))))))
}

star_from_p <- function(p) {
  ifelse(is.na(p) | p >= 0.05, "ns",
         ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*")))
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

save_ggplot <- function(stem, plot, width, height) {
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else NULL
  ggsave(
    file.path(FIG, paste0(stem, ".png")), plot,
    width = width, height = height, dpi = 300, bg = "white",
    device = png_dev
  )
  ggsave(
    file.path(FIG, paste0(stem, ".pdf")), plot,
    width = width, height = height, device = cairo_pdf, bg = "white"
  )
  message("wrote ", stem)
}

# Reference-style strip volcano: grey columns, up brick / down steel, color bars at bottom.
plot_strip_design <- function(df, xcol, xlevels, title, stem, width = 9.2, height = 5.6, pal = SUBTYPE_PAL) {
  keep_lv <- xlevels[xlevels %in% unique(as.character(df[[xcol]]))]
  d <- df
  d$celltype <- factor(as.character(d[[xcol]]), levels = keep_lv)
  d <- d[!is.na(d$celltype) & is.finite(d$log2FC), ]
  d$avg_log2FC <- d$log2FC
  d$p_val_adj <- d$padj
  d$gene <- d$gene_mouse
  d$gene[d$gene_mouse == "Slc25a38"] <- "SLC25A38"
  d$gene[d$gene_mouse == "Stat6"] <- "STAT6"
  if ("gene_human" %in% names(d)) {
    ok <- !is.na(d$gene_human) & d$gene_human != "" & !(d$gene_mouse %in% CORES)
    d$gene[ok] <- d$gene_human[ok]
  }
  d$Change <- "None"
  d$Change[!is.na(d$p_val_adj) & d$p_val_adj < 0.05 & d$avg_log2FC > 0] <- "Up"
  d$Change[!is.na(d$p_val_adj) & d$p_val_adj < 0.05 & d$avg_log2FC < 0] <- "Down"
  d$Change <- factor(d$Change, levels = c("Up", "None", "Down"))
  d$xnum <- as.numeric(d$celltype)

  cloud <- d[!(d$gene_mouse %in% CORES) & abs(d$avg_log2FC) <= 5, ]
  cores <- d[d$gene_mouse %in% CORES, ]
  cores$yplot <- pmin(pmax(cores$avg_log2FC, -4.9), 4.9)

  n_top <- if (length(keep_lv) > 10) 2L else 3L
  top <- d %>%
    filter(Change != "None", abs(avg_log2FC) <= 5) %>%
    group_by(celltype, Change) %>%
    slice_min(order_by = p_val_adj, n = n_top, with_ties = FALSE) %>%
    ungroup()
  label_df <- bind_rows(
    cores %>% mutate(avg_log2FC = yplot, is_force_core = TRUE),
    top %>% mutate(is_force_core = FALSE)
  ) %>%
    distinct(celltype, gene, .keep_all = TRUE)
  label_df$xnum <- as.numeric(label_df$celltype)
  label_df$ff <- ifelse(label_df$is_force_core, "bold.italic", "italic")

  bg <- cloud %>%
    group_by(celltype) %>%
    summarise(
      x_idx = as.numeric(celltype)[1],
      y_min = min(avg_log2FC, na.rm = TRUE) - 0.35,
      y_max = max(avg_log2FC, na.rm = TRUE) + 0.55,
      .groups = "drop"
    )
  missing_ct <- setdiff(keep_lv, as.character(bg$celltype))
  if (length(missing_ct)) {
    extra <- data.frame(
      celltype = factor(missing_ct, levels = keep_lv),
      x_idx = match(missing_ct, keep_lv),
      y_min = -1, y_max = 1, stringsAsFactors = FALSE
    )
    bg <- bind_rows(bg, extra)
  }
  bg$celltype <- factor(as.character(bg$celltype), levels = keep_lv)
  bg <- bg[order(bg$x_idx), ]
  bg$xmin <- bg$x_idx - 0.42
  bg$xmax <- bg$x_idx + 0.42
  bg$fill <- unname(pal[as.character(bg$celltype)])
  bg$fill[is.na(bg$fill)] <- "#BDBDBD"
  bg$lab <- wrap_ct(as.character(bg$celltype))
  bg$lab_col <- text_on(bg$fill)

  y_lo <- min(bg$y_min, na.rm = TRUE)
  y_hi <- max(bg$y_max, cores$yplot, na.rm = TRUE)
  y_lo <- max(y_lo, -5.4)
  y_hi <- min(y_hi, 6.2)
  gap <- 0.22
  bar_h <- 1.85
  y_bar_top <- y_lo - gap
  y_bar_bot <- y_bar_top - bar_h
  bg$y_bar_bot <- y_bar_bot
  bg$y_bar_top <- y_bar_top
  bg$y_bar_mid <- (y_bar_bot + y_bar_top) / 2
  y_breaks <- pretty(c(y_lo, y_hi), 6)
  y_breaks <- y_breaks[y_breaks >= y_lo - 0.05]
  label_df$avg_log2FC <- pmin(pmax(label_df$avg_log2FC, y_lo + 0.15), y_hi - 0.2)

  p <- ggplot() +
    geom_rect(
      data = bg,
      aes(xmin = xmin, xmax = xmax, ymin = y_min, ymax = y_max),
      fill = "#F0F0F0", color = NA, alpha = 0.95
    ) +
    rasterise(
      geom_jitter(
        data = subset(cloud, Change == "None"),
        aes(x = xnum, y = avg_log2FC, color = Change),
        position = position_jitter(width = 0.28, height = 0, seed = 1),
        size = 0.35, alpha = 0.4, stroke = 0
      ),
      dpi = 300
    ) +
    rasterise(
      geom_jitter(
        data = subset(cloud, Change != "None"),
        aes(x = xnum, y = avg_log2FC, color = Change),
        position = position_jitter(width = 0.28, height = 0, seed = 1),
        size = 1.15, alpha = 0.88, stroke = 0
      ),
      dpi = 300
    ) +
    geom_point(
      data = cores,
      aes(x = xnum, y = yplot, color = Change),
      size = 2.3, stroke = 0.25
    ) +
    geom_text_repel(
      data = subset(label_df, !is_force_core),
      aes(x = xnum, y = avg_log2FC, label = gene),
      size = if (length(keep_lv) > 10) 2.1 else 2.45,
      family = "Arial", fontface = "italic",
      segment.size = 0.22, segment.linetype = "dashed", segment.color = "grey35",
      box.padding = 0.16, point.padding = 0.1, min.segment.length = 0,
      max.overlaps = 24, seed = 1, color = "grey10",
      ylim = c(y_lo, y_hi)
    ) +
    geom_text_repel(
      data = subset(label_df, is_force_core),
      aes(x = xnum, y = avg_log2FC, label = gene),
      size = if (length(keep_lv) > 10) 2.25 else 2.6,
      family = "Arial", fontface = "bold.italic",
      segment.size = 0.25, segment.linetype = "dashed", segment.color = "grey20",
      box.padding = 0.22, point.padding = 0.12, min.segment.length = 0,
      max.overlaps = Inf, seed = 1, color = "grey10",
      ylim = c(y_lo, y_hi)
    ) +
    geom_rect(
      data = bg,
      aes(xmin = xmin, xmax = xmax, ymin = y_bar_bot, ymax = y_bar_top),
      fill = bg$fill, color = "white", linewidth = 0.35
    ) +
    geom_text(
      data = bg,
      aes(x = x_idx, y = y_bar_mid, label = lab),
      color = bg$lab_col, family = "Arial", fontface = "bold",
      size = if (length(keep_lv) > 10) 2.15 else 2.7, lineheight = 0.9
    ) +
    scale_color_manual(
      values = c(Up = "#D6604D", None = "#9E9E9E", Down = "#4393C3"),
      breaks = c("Up", "None", "Down"),
      drop = FALSE,
      guide = guide_legend(override.aes = list(size = 2.6, alpha = 1))
    ) +
    scale_x_continuous(
      limits = c(0.4, length(keep_lv) + 0.6),
      expand = c(0, 0)
    ) +
    scale_y_continuous(breaks = y_breaks, expand = c(0, 0)) +
    coord_cartesian(ylim = c(y_bar_bot - 0.08, y_hi + 0.15), clip = "off") +
    labs(
      x = NULL, y = "avg_log2FC", color = "Change",
      title = title,
      subtitle = "Up / Down = BH padj < 0.05. SLC25A38 and STAT6 labeled in every column."
    ) +
    theme_classic(base_family = "Arial", base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 8, color = "grey25"),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      axis.title.y = element_text(size = 11),
      legend.position = c(0.01, 0.99),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = NA, color = NA),
      legend.key = element_rect(fill = NA, color = NA),
      legend.key.size = unit(0.32, "cm"),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      plot.margin = margin(6, 10, 8, 8),
      panel.grid = element_blank()
    )
  write.table(
    label_df[, intersect(c("celltype", "gene", "gene_mouse", "avg_log2FC", "p_val_adj", "Change", "is_force_core"), names(label_df))],
    file.path(STATS, paste0(stem, "_labels.csv")),
    sep = ",", quote = FALSE, row.names = FALSE
  )
  save_ggplot(stem, p, width, height)
}

# ---------------------------------------------------------------------------
# 1–2 author subtype (cached genome-wide BH)
# ---------------------------------------------------------------------------
auth <- read.csv(file.path(OLD, "stats_tables/Fig6B2_subtype_gene_contrasts.csv"), stringsAsFactors = FALSE)
auth$contrast <- as.character(auth$contrast)
auth$contrast[auth$contrast == "IS_vs_Naive"] <- "IS vs Naive"
auth$contrast[auth$contrast == "CSD_vs_Naive"] <- "CSD vs Naive"
auth$is_core <- auth$gene_mouse %in% CORES
if (!("star" %in% names(auth))) auth$star <- star_from_p(auth$padj)
write.table(auth[auth$is_core, ], file.path(STATS, "Fig6B_author_STAT6_SLC.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

plot_strip_design(
  auth[auth$contrast == "IS vs Naive", ],
  "subtype", SUBTYPE_LEVELS,
  "Mouse (IS vs Naive) — author subtype",
  "Fig6B_author_IS", 8.8, 5.4
)
plot_strip_design(
  auth[auth$contrast == "CSD vs Naive", ],
  "subtype", SUBTYPE_LEVELS,
  "Mouse (CSD vs Naive) — author subtype",
  "Fig6B_author_CSD", 8.8, 5.4
)

# ---------------------------------------------------------------------------
# 3–4 merged cell type: recompute sample CP10k Welch + BH within group
# ---------------------------------------------------------------------------
cache <- file.path(STATS, "Fig6B_merged_gene_contrasts.csv")
if (file.exists(cache)) {
  message("reuse merged DE cache")
  mer <- read.csv(cache, stringsAsFactors = FALSE)
} else {
  message("load mouse counts for merged DE ...")
  mmat <- readRDS(MOUSE_RDS)
  mmeta <- read.csv(MOUSE_META, stringsAsFactors = FALSE)
  bc <- as.character(mmeta$V1)
  common <- intersect(colnames(mmat), bc)
  mmat <- mmat[, common, drop = FALSE]
  mmeta <- mmeta[match(common, bc), ]
  mmeta$subtype <- as.character(mmeta$subtype)
  mmeta$model <- as.character(mmeta$model)
  mmeta$sample_name <- as.character(mmeta$sample_name)
  mmeta$celltype <- coarse_of(mmeta$subtype)
  if (!("nCount_RNA" %in% names(mmeta)) || any(!is.finite(mmeta$nCount_RNA))) {
    mmeta$nCount_RNA <- as.numeric(Matrix::colSums(mmat))
  }

  min_cells <- 15L
  contrast_rows <- list()
  for (ct in COARSE_LEVELS) {
    idx_ct <- which(mmeta$celltype == ct)
    if (!length(idx_ct)) next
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
      message("skip ", ct, " too few samples")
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
      ma <- rowMeans(A); mb <- rowMeans(B)
      data.frame(
        celltype = ct, contrast = contrast, gene_mouse = rownames(A),
        n_ref = length(a_s), n_test = length(b_s),
        mean_cp10k_ref = as.numeric(ma), mean_cp10k_test = as.numeric(mb),
        log2FC = as.numeric(log2((mb + 1e-3) / (ma + 1e-3))),
        pval = as.numeric(welch_p(A, B)),
        stringsAsFactors = FALSE
      )
    }
    contrast_rows[[length(contrast_rows) + 1]] <- one_contrast(naive, isv, "IS vs Naive")
    contrast_rows[[length(contrast_rows) + 1]] <- one_contrast(naive, csd, "CSD vs Naive")
    message("DE ", ct, " Naive=", length(naive), " IS=", length(isv), " CSD=", length(csd),
            " genes=", length(keep_g))
  }
  mer <- do.call(rbind, contrast_rows)
  mer <- mer[!is.na(mer$pval), ]
  mer$padj <- NA_real_
  for (k in split(seq_len(nrow(mer)), paste(mer$celltype, mer$contrast))) {
    mer$padj[k] <- p.adjust(mer$pval[k], "BH")
  }
  mer$is_core <- mer$gene_mouse %in% CORES
  mer$is_candidate <- mer$gene_mouse %in% GENES12_M
  mer$star <- star_from_p(mer$padj)
  write.table(mer, cache, sep = ",", quote = FALSE, row.names = FALSE)
  write.table(mer[mer$is_core, ], file.path(STATS, "Fig6B_merged_STAT6_SLC.csv"),
              sep = ",", quote = FALSE, row.names = FALSE)
}
if (!("star" %in% names(mer))) mer$star <- star_from_p(mer$padj)
print(mer[mer$gene_mouse %in% CORES, c("celltype", "contrast", "gene_mouse", "n_ref", "n_test", "log2FC", "padj", "star")])

plot_strip_design(
  mer[mer$contrast == "IS vs Naive", ],
  "celltype", COARSE_LEVELS,
  "Mouse (IS vs Naive) — merged cell type",
  "Fig6B_merged_IS", 8.4, 5.6, pal = COARSE_PAL
)
plot_strip_design(
  mer[mer$contrast == "CSD vs Naive", ],
  "celltype", COARSE_LEVELS,
  "Mouse (CSD vs Naive) — merged cell type",
  "Fig6B_merged_CSD", 8.4, 5.6, pal = COARSE_PAL
)

message("fig6_panelB done")
