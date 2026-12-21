#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Figure 6 updated — GSE197289 human + mouse TG. Real numbers only.
# No human disease DE / trajectory (no disease column).
# SLC25A38 is not a ligand–receptor pair.

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(ggrepel)
  library(ggrastr)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(monocle3)
  library(scales)
})

set.seed(1)
ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
if (!nzchar(ROOT)) stop("MIGRAINE_PROJECT_ROOT is required")
FIG <- file.path(ROOT, "figures/fig6_updated_candidates")
STATS <- file.path(FIG, "stats_tables")
OLD <- file.path(ROOT, "figures/fig6_v3")
dir.create(STATS, recursive = TRUE, showWarnings = FALSE)

HUMAN_RDS <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/human_counts.rds")
MOUSE_RDS <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds")
HUMAN_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_human/GSE197289_snRNA-seq_human_barcode_meta.csv.gz")
MOUSE_META <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")

GENES12 <- c("STAT6", "SLC25A38", "PHACTR1", "CFDP1", "LYVE1", "REEP3",
             "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1", "LRP1")
to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))
GENES12_M <- to_mouse(GENES12)
names(GENES12_M) <- GENES12

NEURON <- c("cLTMR", "NF1", "NF2", "NF3", "NP", "PEP", "SST", "TRPM8")
CT_LEVELS <- c(NEURON, "Injured", "Satglia", "Schwann_M", "Schwann_N",
               "Fibroblast_Apod", "Fibroblast_Dcn", "Fibroblast_Mgp", "Immune", "Vascular")
CT_COLS <- c(
  cLTMR = "#7B4173", NF1 = "#9E9AC8", NF2 = "#6A51A3", NF3 = "#3F007D",
  NP = "#CB181D", PEP = "#FB6A4A", SST = "#F16913", TRPM8 = "#FD8D3C",
  Injured = "#BDBDBD",
  Satglia = "#4292C6", Schwann_M = "#2171B5", Schwann_N = "#084594",
  Fibroblast_Apod = "#74C476", Fibroblast_Dcn = "#238B45", Fibroblast_Mgp = "#00441B",
  Immune = "#CE1256", Vascular = "#810F7C"
)

save_ggplot <- function(stem, plot, width, height) {
  ggsave(file.path(FIG, paste0(stem, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(FIG, paste0(stem, ".pdf")), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  message("wrote ", stem)
}
theme_fig <- function(base = 9) {
  theme_classic(base_size = base, base_family = "Helvetica") +
    theme(plot.title = element_text(face = "bold", size = base + 1),
          plot.subtitle = element_text(size = base - 2),
          legend.key.size = unit(0.32, "cm"))
}

plot_umap <- function(emb, title, subtitle, stem) {
  d <- emb
  d$subtype <- factor(as.character(d$subtype), levels = CT_LEVELS[CT_LEVELS %in% unique(d$subtype)])
  pal <- CT_COLS[names(CT_COLS) %in% levels(d$subtype)]
  p <- ggplot(d, aes(UMAP_1, UMAP_2, color = subtype)) +
    rasterise(geom_point(size = 0.16, stroke = 0), dpi = 300) +
    scale_color_manual(values = pal, na.value = "grey70") +
    coord_equal() +
    labs(title = title, subtitle = subtitle, color = NULL, x = "UMAP 1", y = "UMAP 2") +
    theme_fig(9) +
    guides(color = guide_legend(override.aes = list(size = 2.2), ncol = 1))
  save_ggplot(stem, p, 8.2, 5.5)
}

plot_feature <- function(emb, expr, gene, pct_tbl, title, stem) {
  d <- emb
  d$expr <- expr
  d$det <- d$expr > 0
  p1 <- ggplot(d, aes(UMAP_1, UMAP_2)) +
    rasterise(geom_point(data = subset(d, !det), color = "grey88", size = 0.14, stroke = 0), dpi = 300) +
    rasterise(geom_point(data = subset(d, det), aes(color = expr), size = 0.18, stroke = 0), dpi = 300) +
    scale_color_gradient(low = "#F4C2C2", high = "#800000", name = "log1p") +
    coord_equal() +
    labs(title = paste0(gene, "  FeaturePlot"), subtitle = title, x = "UMAP 1", y = "UMAP 2") +
    theme_fig(9)
  pct_tbl$celltype <- factor(pct_tbl$celltype, levels = CT_LEVELS[CT_LEVELS %in% pct_tbl$celltype])
  pct_tbl$cls <- ifelse(pct_tbl$celltype %in% NEURON, "sensory neuron", "non-neuron")
  p2 <- ggplot(pct_tbl, aes(celltype, pct, fill = cls)) +
    geom_col(width = 0.8) +
    geom_text(aes(label = sprintf("%.1f", pct)), size = 2, vjust = -0.3) +
    scale_fill_manual(values = c("sensory neuron" = "#800000", "non-neuron" = "grey70"), name = NULL) +
    labs(x = NULL, y = "% nuclei detected", title = paste0(gene, " detection (real pct)")) +
    theme_fig(8) +
    theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 6))
  p <- p1 + p2 + plot_layout(widths = c(1.35, 1))
  save_ggplot(stem, p, 12.2, 5.2)
}

plot_dot <- function(sumdf, genes, title, stem) {
  d <- sumdf[sumdf$gene_human %in% genes & sumdf$present == 1, ]
  d$gene_human <- factor(d$gene_human, levels = rev(genes))
  d$celltype <- factor(d$celltype, levels = CT_LEVELS[CT_LEVELS %in% d$celltype])
  p <- ggplot(d, aes(celltype, gene_human)) +
    geom_point(aes(size = pmax(pct, 0), color = mean_log1p)) +
    scale_size_continuous(name = "% detected", range = c(0.3, 6.5), limits = c(0, 100)) +
    scale_color_gradient(name = "mean log1p", low = "#F7F7F7", high = "#08306B") +
    labs(x = NULL, y = NULL, title = title,
         subtitle = "Size = percent nuclei with count > 0; color = mean log1p(raw). Not a disease contrast.") +
    theme_fig(9) +
    theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 7),
          axis.text.y = element_text(face = "italic", size = 8))
  save_ggplot(stem, p, 9.0, 4.8)
}

# ---------------------------------------------------------------------------
# A1 / A2 / A3 human
# ---------------------------------------------------------------------------
hemb <- readRDS(file.path(OLD, "work/human_umap_emb.rds"))
h_sum <- read.csv(file.path(OLD, "stats_tables/Fig6A_humanTG_gene_by_celltype.csv"), stringsAsFactors = FALSE)
plot_umap(hemb, "Human TG (GSE197289)",
          sprintf("n=%s nuclei, 3 donors, no migraine label. Harmony on donor. Yang subtype.",
                  format(nrow(hemb), big.mark = ",")),
          "Fig6A1_human_UMAP")

message("load human counts for FeaturePlot ...")
hmat <- readRDS(HUMAN_RDS)
common <- intersect(as.character(hemb$barcode), colnames(hmat))
hemb <- hemb[match(common, as.character(hemb$barcode)), ]
hexpr <- log1p(as.numeric(hmat["SLC25A38", common]))
slc_h <- h_sum[h_sum$gene_human == "SLC25A38" & h_sum$present == 1, c("celltype", "pct", "n_cells")]
write.table(slc_h, file.path(STATS, "Fig6A2_human_SLC_pct.csv"), sep = ",", quote = FALSE, row.names = FALSE)
plot_feature(hemb, hexpr, "SLC25A38", slc_h,
             "Human TG. Sensory-neuron detection is 28–47%, not >90%.",
             "Fig6A2_human_SLC_feature")
plot_dot(h_sum, GENES12, "Human TG candidate DotPlot (GSE197289)", "Fig6A3_human_dotplot")
write.table(h_sum, file.path(STATS, "Fig6A3_human_gene_by_celltype.csv"), sep = ",", quote = FALSE, row.names = FALSE)
rm(hmat); gc(verbose = FALSE)

# ---------------------------------------------------------------------------
# A1 / A2 / A3 mouse
# ---------------------------------------------------------------------------
memb <- readRDS(file.path(OLD, "work/mouse_umap_emb.rds"))
m_sum <- read.csv(file.path(OLD, "stats_tables/Fig6A_mouseTG_gene_by_celltype.csv"), stringsAsFactors = FALSE)
plot_umap(memb, "Mouse TG (GSE197289)",
          sprintf("n=%s nuclei. Harmony on sample. Same subtype colors as human A1.",
                  format(nrow(memb), big.mark = ",")),
          "Fig6A1_mouse_UMAP")
memb$model <- factor(as.character(memb$model), levels = c("Naive", "PBS", "Control", "IS", "CSD"))
p_mod_umap <- ggplot(memb, aes(UMAP_1, UMAP_2, color = model)) +
  rasterise(geom_point(size = 0.16, stroke = 0), dpi = 300) +
  scale_color_manual(values = c(Naive = "#4C78A8", PBS = "#9ECAE1", Control = "#74C476",
                                IS = "#E45756", CSD = "#F2C14E"), na.value = "grey70") +
  coord_equal() +
  labs(title = "Mouse TG UMAP by model",
       subtitle = "Same embedding as A1. Overlay only — not a new clustering, not a human disease map.",
       color = NULL, x = "UMAP 1", y = "UMAP 2") +
  theme_fig(9) +
  guides(color = guide_legend(override.aes = list(size = 2.2)))
save_ggplot("Fig6A1_mouse_UMAP_model", p_mod_umap, 7.6, 5.4)

message("load mouse counts ...")
mmat <- readRDS(MOUSE_RDS)
mmeta <- read.csv(MOUSE_META, stringsAsFactors = FALSE)
bc <- as.character(mmeta$V1)
common_m <- intersect(colnames(mmat), bc)
mmat <- mmat[, common_m, drop = FALSE]
mmeta <- mmeta[match(common_m, bc), ]
mmeta$subtype <- as.character(mmeta$subtype)
mmeta$model <- as.character(mmeta$model)
mmeta$sample_name <- as.character(mmeta$sample_name)
if (!("nCount_RNA" %in% names(mmeta)) || any(!is.finite(mmeta$nCount_RNA))) {
  mmeta$nCount_RNA <- as.numeric(Matrix::colSums(mmat))
}

emb_bc <- intersect(as.character(memb$barcode), colnames(mmat))
memb2 <- memb[match(emb_bc, as.character(memb$barcode)), ]
mexpr <- log1p(as.numeric(mmat["Slc25a38", emb_bc]))
slc_m <- m_sum[m_sum$gene_human == "SLC25A38" & m_sum$present == 1, c("celltype", "pct", "n_cells")]
write.table(slc_m, file.path(STATS, "Fig6A2_mouse_Slc_pct.csv"), sep = ",", quote = FALSE, row.names = FALSE)
plot_feature(memb2, mexpr, "Slc25a38", slc_m,
             "Mouse TG. Highest neuronal detection is NP 38.5%, not >90%.",
             "Fig6A2_mouse_Slc_feature")
plot_dot(m_sum, GENES12, "Mouse TG candidate DotPlot (GSE197289)", "Fig6A3_mouse_dotplot")
write.table(m_sum, file.path(STATS, "Fig6A3_mouse_gene_by_celltype.csv"), sep = ",", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# B mouse strip only (no human disease DE)
# ---------------------------------------------------------------------------
b2_all <- read.csv(file.path(OLD, "stats_tables/Fig6B2_subtype_gene_contrasts.csv"), stringsAsFactors = FALSE)
b2 <- b2_all[b2_all$is_candidate | (!is.na(b2_all$padj) & b2_all$padj < 0.05) | abs(b2_all$log2FC) >= 0.75, ]
b2 <- b2[!(abs(b2$log2FC) > 4 & !b2$is_core), ]
b2$subtype <- factor(as.character(b2$subtype), levels = CT_LEVELS[CT_LEVELS %in% unique(b2$subtype)])
b2$contrast <- as.character(b2$contrast)
b2$contrast[b2$contrast == "IS_vs_Naive"] <- "IS vs Naive"
b2$contrast[b2$contrast == "CSD_vs_Naive"] <- "CSD vs Naive"
b2$contrast <- factor(b2$contrast, levels = c("IS vs Naive", "CSD vs Naive"))
b2$pt_class <- ifelse(b2$is_core, b2$gene_mouse,
                      ifelse(!is.na(b2$padj) & b2$padj < 0.05 & b2$log2FC < 0, "other down FDR<0.05",
                             ifelse(!is.na(b2$padj) & b2$padj < 0.05 & b2$log2FC > 0, "other up FDR<0.05", "ns")))
lab_df <- b2[b2$is_core & b2$subtype %in% NEURON, ]
lab_df$lab <- paste0(lab_df$gene_mouse, " ", lab_df$star)
nlev <- nlevels(droplevels(b2$subtype))
bg <- data.frame(
  xmin = seq_len(nlev) - 0.5, xmax = seq_len(nlev) + 0.5,
  ymin = -Inf, ymax = Inf,
  band = factor(rep(c("a", "b"), length.out = nlev))
)
p_strip <- ggplot(b2, aes(subtype, log2FC)) +
  geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = band),
            inherit.aes = FALSE, alpha = 0.45) +
  scale_fill_manual(values = c(a = "grey94", b = "grey88"), guide = "none") +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
  rasterise(geom_jitter(data = subset(b2, !is_core),
                        aes(color = pt_class), width = 0.2, height = 0,
                        size = 0.28, alpha = 0.4, stroke = 0), dpi = 280) +
  geom_point(data = subset(b2, is_core), aes(color = pt_class), size = 2.2, stroke = 0.25) +
  geom_text_repel(data = lab_df, aes(label = lab, color = pt_class),
                  size = 2.0, fontface = "italic", min.segment.length = 0,
                  box.padding = 0.15, max.overlaps = 30, show.legend = FALSE, seed = 1) +
  facet_grid(contrast ~ .) +
  coord_cartesian(ylim = c(-3.2, 3.2)) +
  scale_color_manual(values = c(Slc25a38 = "#C44E52", Stat6 = "#4C72B0",
                                "other down FDR<0.05" = "#F4A6A6",
                                "other up FDR<0.05" = "#A7C4E5", ns = "grey78"),
                     breaks = c("Slc25a38", "Stat6", "other down FDR<0.05", "other up FDR<0.05")) +
  labs(x = NULL, y = "log2FC (sample CP10k)", color = NULL) +
  theme_fig(9) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text = element_text(face = "bold"))
heat <- b2[b2$is_core, ]
heat$row <- paste(as.character(heat$contrast), heat$gene_mouse)
heat$row <- factor(heat$row, levels = rev(c(
  "IS vs Naive Slc25a38", "IS vs Naive Stat6",
  "CSD vs Naive Slc25a38", "CSD vs Naive Stat6"
)))
heat$low_expr <- pmax(heat$mean_cp10k_ref, heat$mean_cp10k_test) < 0.15 |
                pmin(heat$mean_cp10k_ref, heat$mean_cp10k_test) < 0.02
heat$txt <- ifelse(heat$low_expr, "low",
                   sprintf("%.2f%s", heat$log2FC, ifelse(heat$star == "ns", "", heat$star)))
heat$fillv <- ifelse(heat$low_expr, NA_real_, pmax(pmin(heat$log2FC, 1.5), -1.5))
p_heat <- ggplot(heat, aes(subtype, row, fill = fillv)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = txt), size = 1.85, family = "Helvetica") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "log2FC", limits = c(-1.5, 1.5),
                       oob = scales::squish, na.value = "grey90") +
  labs(x = NULL, y = NULL) +
  theme_fig(8) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(face = "italic", size = 7),
        legend.key.height = unit(0.35, "cm"))
p_b <- p_strip / p_heat + plot_layout(heights = c(2.6, 1.15), guides = "collect") +
  plot_annotation(
    title = "Mouse TG subtype-stratified DE (Naive reference). Human TG has no disease column.",
    subtitle = "BH within subtype x contrast. Stars are genome-wide BH, not a forced padj<0.01. Slc25a38 IS vs Naive is * in cLTMR and NF1; NP is ns (padj=0.13). y clipped [-3.2, 3.2]; 'low' = both sides CP10k<0.15.",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Helvetica"),
                  plot.subtitle = element_text(size = 7, family = "Helvetica"))
  )
save_ggplot("Fig6B_mouse_strip", p_b, 11.4, 8.4)
write.table(b2, file.path(STATS, "Fig6B_plotted.csv"), sep = ",", quote = FALSE, row.names = FALSE)
write.table(b2[b2$is_core, ], file.path(STATS, "Fig6B_STAT6_SLC_contrasts.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# D1 / D2 communication: mean(L)*mean(R), not CellChat probability
# ---------------------------------------------------------------------------
LR <- list(
  c("APOE", "LRP1"), c("APP", "LRP1"), c("LPL", "LRP1"), c("CALR", "LRP1"),
  c("CX3CL1", "CX3CR1"), c("PDGFA", "PDGFRA"), c("VEGFA", "FLT1"), c("JAG1", "NOTCH1")
)
score_lr <- function(mat, ct, pairs, species) {
  rows <- list()
  for (pair in pairs) {
    lig <- pair[1]; rec <- pair[2]
    if (!(lig %in% rownames(mat)) || !(rec %in% rownames(mat))) next
    ml <- tapply(as.numeric(mat[lig, ]), ct, mean)
    mr <- tapply(as.numeric(mat[rec, ]), ct, mean)
    for (src in names(ml)) for (tgt in names(mr)) {
      rows[[length(rows) + 1]] <- data.frame(
        species = species, ligand = lig, receptor = rec,
        source = src, target = tgt,
        score = as.numeric(ml[src]) * as.numeric(mr[tgt]),
        pair = paste(lig, rec, sep = "|"), stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}
plot_circle <- function(lr, title, stem) {
  agg <- aggregate(score ~ source + target, lr, sum)
  agg <- agg[as.character(agg$source) != as.character(agg$target), ]
  types <- CT_LEVELS[CT_LEVELS %in% unique(c(agg$source, agg$target))]
  n <- length(types)
  ang <- seq(0, 2 * pi, length.out = n + 1)[-1]
  pos <- data.frame(type = types, x = cos(ang), y = sin(ang), stringsAsFactors = FALSE)
  e <- merge(agg, pos, by.x = "source", by.y = "type")
  names(e)[names(e) %in% c("x", "y")] <- c("x1", "y1")
  e <- merge(e, pos, by.x = "target", by.y = "type")
  names(e)[names(e) %in% c("x", "y")] <- c("x2", "y2")
  e <- e[is.finite(e$x1) & is.finite(e$y1) & is.finite(e$x2) & is.finite(e$y2), ]
  e <- e[!(e$x1 == e$x2 & e$y1 == e$y2), ]
  keep <- e$score >= quantile(e$score, 0.75, na.rm = TRUE)
  e <- e[keep, ]
  pal <- CT_COLS[pos$type]
  p <- ggplot() +
    geom_curve(data = e, aes(x = x1, y = y1, xend = x2, yend = y2, linewidth = score),
               color = "grey35", alpha = 0.45, curvature = 0.18) +
    geom_point(data = pos, aes(x, y, color = type), size = 4.2) +
    geom_text(data = pos, aes(x * 1.18, y * 1.18, label = type), size = 2.3, family = "Helvetica") +
    scale_color_manual(values = pal, guide = "none") +
    scale_linewidth(range = c(0.15, 2.4), name = "sum score") +
    coord_equal(xlim = c(-1.45, 1.45), ylim = c(-1.45, 1.45)) +
    labs(title = title,
         subtitle = "Edge weight = sum over pairs of mean(ligand in source) x mean(receptor in target). Not CellChat P. SLC25A38 is not an LR pair.") +
    theme_void(base_size = 9, base_family = "Helvetica") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 7, hjust = 0.5))
  save_ggplot(stem, p, 7.6, 7.2)
}
plot_bubble <- function(lr, title, stem) {
  rec_lrp <- unique(lr$receptor)[tolower(unique(lr$receptor)) == "lrp1"]
  focus <- lr[lr$receptor %in% rec_lrp, ]
  if (!nrow(focus)) {
    message("no LRP1/Lrp1 rows for ", stem)
    return(invisible(NULL))
  }
  focus <- focus[order(-focus$score), ]
  focus <- head(focus, 40)
  focus$axis <- paste(focus$source, "\u2192", focus$target)
  focus$axis <- factor(focus$axis, levels = rev(unique(focus$axis)))
  p <- ggplot(focus, aes(pair, axis)) +
    geom_point(aes(size = score, color = score)) +
    scale_color_gradient(low = "#FEE0D2", high = "#A50F15") +
    scale_size_continuous(range = c(1.2, 7)) +
    labs(title = title, x = NULL, y = NULL,
         subtitle = "Top 40 APOE/APP/LPL/CALR → LRP1 scores. SLC25A38 is not plotted as a ligand.") +
    theme_fig(8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7),
          axis.text.y = element_text(size = 6))
  save_ggplot(stem, p, 7.2, 8.4)
}

h_lr <- read.delim(file.path(ROOT, "data/08_results/23_scRNA_GSE197289/02_cellcomm/lr_scores_all_subtypes.tsv"),
                   stringsAsFactors = FALSE)
h_lr$species <- "human"
h_lr <- h_lr[h_lr$pair %in% vapply(LR, function(z) paste(z, collapse = "|"), ""), ]
plot_circle(h_lr, "Human TG communication (real LR scores)", "Fig6D1_human_comm")
plot_bubble(h_lr, "Human TG LRP1 ligand bubbles", "Fig6D2_human_LR")
write.table(h_lr, file.path(STATS, "Fig6D_human_lr.csv"), sep = ",", quote = FALSE, row.names = FALSE)

message("mouse LR scores ...")
LR_M <- lapply(LR, function(z) c(to_mouse(z[1]), to_mouse(z[2])))
# VEGFA/FLT1/NOTCH1/CX3CL1 mouse
fix <- c(Vegfa = "Vegfa", Flt1 = "Flt1", Notch1 = "Notch1", Cx3cl1 = "Cx3cl1", Cx3cr1 = "Cx3cr1",
         Pdgfa = "Pdgfa", Pdgfra = "Pdgfra", Jag1 = "Jag1", Apoe = "Apoe", App = "App",
         Lpl = "Lpl", Calr = "Calr", Lrp1 = "Lrp1")
LR_M <- list(
  c("Apoe", "Lrp1"), c("App", "Lrp1"), c("Lpl", "Lrp1"), c("Calr", "Lrp1"),
  c("Cx3cl1", "Cx3cr1"), c("Pdgfa", "Pdgfra"), c("Vegfa", "Flt1"), c("Jag1", "Notch1")
)
m_lr <- score_lr(mmat, mmeta$subtype, LR_M, "mouse")
m_lr$pair <- paste(m_lr$ligand, m_lr$receptor, sep = "|")
write.table(m_lr, file.path(STATS, "Fig6D_mouse_lr.csv"), sep = ",", quote = FALSE, row.names = FALSE)
plot_circle(m_lr, "Mouse TG communication (real LR scores)", "Fig6D1_mouse_comm")
plot_bubble(m_lr, "Mouse TG Lrp1 ligand bubbles", "Fig6D2_mouse_LR")

# ---------------------------------------------------------------------------
# C3 scores: NP sample module scores (real direction)
# ---------------------------------------------------------------------------
np_mod <- read.delim(file.path(ROOT, "data/08_results/25_keygene_mechanism/03_independent/mouse_TG_NP_SLC_boost/modules/NP_module_contrasts.tsv"),
                     stringsAsFactors = FALSE)
write.table(np_mod, file.path(STATS, "Fig6C3_NP_module_contrasts.csv"), sep = ",", quote = FALSE, row.names = FALSE)

# inflammation score in NP, sample pb
imm <- c("Il1b", "Tnf", "Ccl2", "Stat1", "Irf7", "Isg15", "Nfkbia")
imm <- intersect(imm, rownames(mmat))
idx_np <- which(mmeta$subtype == "NP")
samp <- unique(mmeta$sample_name[idx_np])
sc_rows <- list()
for (s in samp) {
  si <- idx_np[mmeta$sample_name[idx_np] == s]
  if (length(si) < 15) next
  lib <- sum(mmeta$nCount_RNA[si])
  cs <- Matrix::rowSums(mmat[imm, si, drop = FALSE])
  sc_rows[[length(sc_rows) + 1]] <- data.frame(
    sample_name = s, model = mmeta$model[si][1], n_cells = length(si),
    inflam_cp10k = 1e4 * sum(cs) / lib / length(imm),
    stringsAsFactors = FALSE
  )
}
sc <- do.call(rbind, sc_rows)
write.table(sc, file.path(STATS, "Fig6C3_NP_inflammation_sample.csv"), sep = ",", quote = FALSE, row.names = FALSE)
safe_p <- function(a, b) {
  if (length(a) < 3 || length(b) < 3) return(NA_real_)
  t.test(a, b)$p.value
}
imm_sum <- data.frame(
  module = "Inflammation_NP",
  n_Naive = sum(sc$model == "Naive"), n_IS = sum(sc$model == "IS"), n_CSD = sum(sc$model == "CSD"),
  mean_Naive = mean(sc$inflam_cp10k[sc$model == "Naive"]),
  mean_IS = mean(sc$inflam_cp10k[sc$model == "IS"]),
  mean_CSD = mean(sc$inflam_cp10k[sc$model == "CSD"]),
  p_NvIS = safe_p(sc$inflam_cp10k[sc$model == "Naive"], sc$inflam_cp10k[sc$model == "IS"]),
  p_NvCSD = safe_p(sc$inflam_cp10k[sc$model == "Naive"], sc$inflam_cp10k[sc$model == "CSD"]),
  stringsAsFactors = FALSE
)
write.table(imm_sum, file.path(STATS, "Fig6C3_NP_inflammation_contrast.csv"), sep = ",", quote = FALSE, row.names = FALSE)

score_long <- rbind(
  data.frame(module = "OXPHOS (NP pb)", group = c("Naive", "IS", "CSD"),
             value = c(np_mod$mean_Naive[np_mod$module == "OXPHOS"],
                       np_mod$mean_IS[np_mod$module == "OXPHOS"],
                       np_mod$mean_CSD[np_mod$module == "OXPHOS"]),
             padj_vs_Naive = c(NA, np_mod$padj_NvIS[np_mod$module == "OXPHOS"],
                               np_mod$padj_NvCSD[np_mod$module == "OXPHOS"])),
  data.frame(module = "Inflammation genes (NP pb)", group = c("Naive", "IS", "CSD"),
             value = c(imm_sum$mean_Naive, imm_sum$mean_IS, imm_sum$mean_CSD),
             padj_vs_Naive = c(NA, imm_sum$p_NvIS, imm_sum$p_NvCSD))
)
score_long$group <- factor(score_long$group, levels = c("Naive", "IS", "CSD"))
score_long$lab <- ifelse(is.na(score_long$padj_vs_Naive), "ref",
                         sprintf("p=%.3g", score_long$padj_vs_Naive))
p_sc <- ggplot(score_long, aes(group, value, fill = group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = lab), vjust = -0.35, size = 2.4) +
  facet_wrap(~ module, scales = "free_y") +
  scale_fill_manual(values = c(Naive = "#4C78A8", IS = "#E45756", CSD = "#F2C14E"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "module / gene-set score",
       title = "Mouse NP sample scores (real direction)",
       subtitle = "OXPHOS falls in IS/CSD vs Naive (BH padj). Inflammation p is Welch on sample CP10k, not BH. Human TG has no HC vs migraine.") +
  theme_fig(9)
save_ggplot("Fig6C3_mouse_NP_scores", p_sc, 8.4, 4.2)
write.table(score_long, file.path(STATS, "Fig6C3_score_bars.csv"), sep = ",", quote = FALSE, row.names = FALSE)

enr_f <- file.path(OLD, "stats_tables/Fig6C1_enrichr_plotted.csv")
enr <- read.csv(enr_f, stringsAsFactors = FALSE)
enr$conserved <- tolower(as.character(enr$conserved)) %in% c("true", "1")
write.table(enr, file.path(STATS, "Fig6C3_enrichr_plotted.csv"), sep = ",", quote = FALSE, row.names = FALSE)
shared <- unique(enr$Term_short[enr$conserved])
dd <- enr[enr$Term_short %in% shared, ]
dd$species <- factor(dd$species, levels = c("human", "mouse"))
dd$seed <- factor(dd$seed, levels = c("SLC25A38", "STAT6"))
p_enr <- ggplot(dd, aes(reorder(Term_short, neglog10_padj), neglog10_padj, fill = species)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  facet_wrap(~ seed, scales = "free_y") +
  scale_fill_manual(values = c(human = "#4C78A8", mouse = "#E45756")) +
  labs(x = NULL, y = expression(-log[10]("Enrichr padj")),
       title = "Conserved neuron-neighbor Reactome terms (real Enrichr)",
       subtitle = "Shared = padj<0.05 in both species. Membrane trafficking / vesicle / Golgi-ER, not OXPHOS. Pearson neighbors, not WGCNA/SCENIC.") +
  theme_fig(8)
save_ggplot("Fig6C3_shared_pathways", p_enr, 10.2, 5.6)

# ---------------------------------------------------------------------------
# C1 / C2 mouse NP monocle3
# ---------------------------------------------------------------------------
message("monocle3 mouse NP ...")
np_i <- which(mmeta$subtype == "NP")
np_mat <- mmat[, np_i, drop = FALSE]
np_cd <- mmeta[np_i, ]
rm(mmat); gc(verbose = FALSE)
# keep genes detected in >= 20 NP nuclei
keep <- Matrix::rowSums(np_mat > 0) >= 20
keep[match(c("Slc25a38", "Stat6"), rownames(np_mat))] <- TRUE
np_mat <- np_mat[which(keep), , drop = FALSE]
gd <- data.frame(gene_short_name = rownames(np_mat), row.names = rownames(np_mat))
cd <- np_cd
rownames(cd) <- as.character(cd$V1)
colnames(np_mat) <- rownames(cd)
cd$model <- factor(cd$model, levels = c("Naive", "PBS", "Control", "IS", "CSD"))
tryCatch({
  cds <- new_cell_data_set(np_mat, cell_metadata = cd, gene_metadata = gd)
  cds <- estimate_size_factors(cds)
  cds <- preprocess_cds(cds, num_dim = 20)
  cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = "PCA")
  cds <- cluster_cells(cds, random_seed = 1)
  cds <- learn_graph(cds, use_partition = FALSE)
  close <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  close <- as.matrix(close[colnames(cds), , drop = FALSE])
  naive <- as.character(colData(cds)$model) == "Naive"
  tab <- table(close[naive, 1])
  root_idx <- as.integer(names(tab)[which.max(tab)])
  root_node <- igraph::V(principal_graph(cds)[["UMAP"]])$name[root_idx]
  cds <- order_cells(cds, root_pr_nodes = root_node)
  pt <- pseudotime(cds)
  colData(cds)$pseudotime <- pt
  theme_m3 <- theme_classic(base_size = 8, base_family = "Helvetica") +
    theme(legend.key.size = unit(0.3, "cm"), plot.title = element_text(size = 9, face = "bold"))
  p_mod <- plot_cells(cds, color_cells_by = "model", show_trajectory_graph = TRUE,
                      label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE,
                      cell_size = 0.55, trajectory_graph_segment_size = 0.55) +
    ggtitle("Mouse NP: model") + theme_m3
  p_pt <- plot_cells(cds, color_cells_by = "pseudotime", show_trajectory_graph = TRUE,
                     label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE,
                     cell_size = 0.55, trajectory_graph_segment_size = 0.55) +
    ggtitle("Mouse NP: pseudotime (root = Naive-enriched node)") + theme_m3
  save_ggplot("Fig6C1_mouse_NP_trajectory", p_mod + p_pt, 9.6, 4.4)

  cell_out <- data.frame(
    cell = colnames(cds), model = as.character(colData(cds)$model),
    sample_name = as.character(colData(cds)$sample_name),
    cluster = as.character(clusters(cds)),
    pseudotime = as.numeric(pt),
    umap_1 = reducedDims(cds)$UMAP[, 1],
    umap_2 = reducedDims(cds)$UMAP[, 2],
    stringsAsFactors = FALSE
  )
  write.table(cell_out, file.path(STATS, "Fig6C1_mouse_NP_pseudotime.csv"),
              sep = ",", quote = FALSE, row.names = FALSE)
  write.table(data.frame(root_pr_node = root_node, rule = "principal node with most Naive NP cells",
                         n_NP = ncol(cds), n_finite = sum(is.finite(pt))),
              file.path(STATS, "Fig6C1_mouse_NP_root.csv"), sep = ",", quote = FALSE, row.names = FALSE)

  ok <- which(is.finite(pt))
  pt_ok <- pt[ok]
  n_bins <- 40L
  edges <- unique(as.numeric(quantile(pt_ok, probs = seq(0, 1, length.out = n_bins + 1))))
  edges[length(edges)] <- edges[length(edges)] + 1e-8
  bin_id <- pmin(pmax(findInterval(pt_ok, edges, rightmost.closed = TRUE), 1L), length(edges) - 1L)
  centers <- 0.5 * (edges[-length(edges)] + edges[-1])
  MARKERS <- c("Slc25a38", "Stat6")
  n_det <- Matrix::rowSums(np_mat[, ok, drop = FALSE] > 0)
  keep_genes <- names(n_det)[n_det >= 40]
  keep_genes <- union(keep_genes, intersect(MARKERS, rownames(np_mat)))
  spearman_one <- function(g) {
    x <- as.numeric(np_mat[g, ok])
    if (sd(x) == 0) return(c(rho = NA_real_, p = NA_real_))
    ct <- suppressWarnings(cor.test(pt_ok, x, method = "spearman", exact = FALSE))
    c(rho = unname(ct$estimate), p = ct$p.value)
  }
  if (length(keep_genes) > 2500) {
    mu <- Matrix::rowMeans(np_mat[keep_genes, ok, drop = FALSE])
    keep_genes <- unique(c(MARKERS, names(sort(mu, decreasing = TRUE)[seq_len(2000)])))
  }
  message("cascade genes ", length(keep_genes))
  st <- lapply(keep_genes, spearman_one)
  gs <- data.frame(
    gene = keep_genes,
    spearman_r = vapply(st, function(z) z["rho"], numeric(1)),
    spearman_p = vapply(st, function(z) z["p"], numeric(1)),
    n_detected = as.integer(n_det[keep_genes]),
    stringsAsFactors = FALSE
  )
  gs$abs_r <- abs(gs$spearman_r); gs$abs_r[is.na(gs$abs_r)] <- 0
  gs$marker <- gs$gene %in% MARKERS
  ord <- gs[order(gs$marker, gs$abs_r, decreasing = TRUE), ]
  heat_genes <- unique(c(MARKERS, head(ord$gene[!ord$marker], 50)))
  bin_mean <- function(g) {
    x <- as.numeric(np_mat[g, ok])
    vapply(seq_along(centers), function(b) mean(x[bin_id == b]), numeric(1))
  }
  hm <- do.call(rbind, lapply(heat_genes, bin_mean))
  rownames(hm) <- heat_genes
  com <- apply(hm, 1, function(v) {
    w <- pmax(v, 0)
    if (sum(w) == 0) return(mean(centers))
    sum(w * centers) / sum(w)
  })
  hm <- hm[order(com), , drop = FALSE]
  row_scaled <- t(apply(hm, 1, function(v) {
    rng <- max(v) - min(v)
    if (rng == 0) return(rep(0.5, length(v)))
    (v - min(v)) / rng
  }))
  mark_idx <- match(MARKERS, rownames(hm))
  mark_idx <- mark_idx[!is.na(mark_idx)]
  ha <- rowAnnotation(
    gene = anno_mark(at = mark_idx, labels = rownames(hm)[mark_idx],
                     labels_gp = gpar(fontface = "italic", fontsize = 8))
  )
  col_fun <- colorRamp2(c(0, 0.5, 1), c("#2166AC", "white", "#B2182B"))
  ht <- Heatmap(row_scaled, name = "row min-max", col = col_fun,
                cluster_rows = FALSE, cluster_columns = FALSE,
                show_column_names = FALSE, show_row_names = FALSE,
                right_annotation = ha,
                column_title = "Mouse NP cascade along monocle3 pseudotime (early → late)",
                row_title = "genes ordered by expression center of mass")
  png(file.path(FIG, "Fig6C2_mouse_NP_cascade.png"), width = 8.6, height = 6.4, units = "in", res = 300, type = "cairo")
  draw(ht)
  dev.off()
  cairo_pdf(file.path(FIG, "Fig6C2_mouse_NP_cascade.pdf"), width = 8.6, height = 6.4)
  draw(ht)
  dev.off()
  gene_order <- data.frame(
    gene = rownames(hm),
    center_of_mass = as.numeric(com[rownames(hm)]),
    spearman_r = gs$spearman_r[match(rownames(hm), gs$gene)],
    spearman_p = gs$spearman_p[match(rownames(hm), gs$gene)],
    rank_early_to_late = seq_len(nrow(hm)),
    marker = rownames(hm) %in% MARKERS,
    stringsAsFactors = FALSE
  )
  write.table(gene_order, file.path(STATS, "Fig6C2_mouse_NP_gene_order.csv"),
              sep = ",", quote = FALSE, row.names = FALSE)
  message("wrote Fig6C2_mouse_NP_cascade")
  print(gene_order[gene_order$marker, ])
}, error = function(e) {
  message("monocle3 failed: ", conditionMessage(e))
  writeLines(conditionMessage(e), file.path(STATS, "Fig6C1_monocle3_error.txt"))
})

message("R fig6_updated done")
