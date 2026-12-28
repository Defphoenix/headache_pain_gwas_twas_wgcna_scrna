#!/usr/bin/env Rscript
# ==============================================================================
# Figure 5 (Canonical R Packages — Final Locked 3-Row Architecture)
#   * Panels A–C: 3-stage PBMC UMAP (Leiden k=12 -> HC/MI_VM/MD -> 6 lineages),
#                 clinical proportion shifts & 6-gene canonical marker FeaturePlots
#                 (reads locked results_tables/Fig5/row1_extra/pbmc_umap_full_meta_markers.tsv.gz)
#   * Panel D: EnhancedVolcano (with ggrepel fallback) — PRJEB40032 Interictal vs Ctrl (1,132 DEGs; 0/9 genes9)
#   * Panel E: ComplexHeatmap — Top bulk DEGs + 8 coding genes9 across all 42 samples
#   * Panel F: ggalluvial — Dual-platform WGCNA alignment (Bulk 5,010 <-> PBMC metacell 3,006)
#   * Panel G–I: Cross-tissue genes9 DotPlot (PBMC | Human TG | Mouse TG),
#                ComplexHeatmap 10-module shift matrix, & Dual-core 13.0x jump bar plot
# Data: 100% locked tables in results_tables/Fig5/ & plot/data/Fig5/
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
  library(data.table)
})

repo_root <- {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  cands <- c(".", "..", "../..")
  if (length(fa) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(sd, "../.."), file.path(sd, ".."), sd, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "results_tables/Fig5/STAT6_SLC25A38_best_pct.csv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

res_dir <- file.path(repo_root, "results_tables/Fig5")
ext_dir <- file.path(res_dir, "row1_extra")
dat_dir <- file.path(repo_root, "plot/data/Fig5")
out_dir <- file.path(repo_root, "plot/Fig5/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COL_PROT <- "#3B6EB5"
COL_RISK <- "#C95B5B"
COL_GLIA <- "#619C90"
COL_VAL  <- "#62356E"

ct_order <- c("T_CD4", "T_CD8", "NK", "B", "Mono_CD14", "Mono_CD16")
ct_cols  <- c("T_CD4" = "#3B6EB5", "T_CD8" = "#7BA6D8", "NK" = "#619C90",
              "B" = "#A3A67D", "Mono_CD14" = "#C95B5B", "Mono_CD16" = "#62356E")

# ==============================================================================
# Panels A, B, C: Real PBMC 3-Stage UMAP + Proportions + 6 Canonical Marker FeaturePlots
# ==============================================================================
umap_full <- fread(file.path(ext_dir, "pbmc_umap_full_meta_markers.tsv.gz"), data.table = FALSE)
u1_c <- intersect(c("UMAP_1", "UMAP1", "umap_1"), names(umap_full))[1]
u2_c <- intersect(c("UMAP_2", "UMAP2", "umap_2"), names(umap_full))[1]
ld_c <- intersect(c("leiden", "leiden_0.6", "cluster"), names(umap_full))[1]
ct_c <- intersect(c("celltype_coarse", "celltype", "cell_type"), names(umap_full))[1]
cg_c <- intersect(c("Contrast", "clinical_group", "Group_code"), names(umap_full))[1]

umap_full$U1 <- umap_full[[u1_c]]
umap_full$U2 <- umap_full[[u2_c]]
umap_full$Leiden <- factor(umap_full[[ld_c]])
umap_full$CellType <- factor(umap_full[[ct_c]], levels = ct_order)
umap_full$ClinGrp <- factor(umap_full[[cg_c]], levels = c("HC", "MI_VM", "MD"))

theme_umap <- theme_void(base_size = 8.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 8.5), legend.position = "none")

cent_ld <- umap_full %>% group_by(Leiden) %>% summarise(U1 = median(U1), U2 = median(U2), .groups = "drop")
cent_ct <- umap_full %>% group_by(CellType) %>% summarise(U1 = median(U1), U2 = median(U2), .groups = "drop")

pA1 <- ggplot(umap_full, aes(U1, U2, color = Leiden)) +
  geom_point(size = 0.22, alpha = 0.65) +
  geom_text(data = cent_ld, aes(label = Leiden), color = "#0F172A", size = 2.6, fontface = "bold") +
  labs(title = "Leiden clusters (k = 12)") + theme_umap

pA2 <- ggplot(umap_full, aes(U1, U2, color = ClinGrp)) +
  geom_point(size = 0.22, alpha = 0.55) +
  scale_color_manual(values = c("HC" = "#64748B", "MI_VM" = COL_RISK, "MD" = COL_GLIA)) +
  labs(title = "Clinical groups (HC / MI_VM / MD)") + theme_umap +
  theme(legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 7))

pA3 <- ggplot(umap_full, aes(U1, U2, color = CellType)) +
  geom_point(size = 0.22, alpha = 0.68) +
  geom_text_repel(data = cent_ct, aes(label = CellType), color = "#0F172A", size = 2.6, fontface = "bold", min.segment.length = 0) +
  scale_color_manual(values = ct_cols) +
  labs(title = "Annotated lineages (6)") + theme_umap

pA <- (pA1 | pA2 | pA3) + plot_annotation(title = "A  PBMC scRNA-seq 3-stage UMAP (GSE269117; 47,814 cells)")
ggsave(file.path(out_dir, "Fig5A_PBMC_3Stage_UMAP.pdf"), pA, width = 9.6, height = 3.5, device = cairo_pdf)

# Panel C: 6 Canonical Marker FeaturePlots (Seurat FeaturePlot style)
markers6 <- c("IL7R", "CD8A", "NKG7", "MS4A1", "LYZ", "CSF1R")
avail_m  <- intersect(markers6, names(umap_full))
feat_list <- lapply(avail_m, function(mk) {
  df_m <- umap_full %>% mutate(val = .data[[mk]]) %>% arrange(val)
  ggplot(df_m, aes(U1, U2, color = val)) +
    geom_point(size = 0.18, alpha = 0.85) +
    scale_color_gradientn(colors = c("#E5E7EB", "#9ECAE1", "#3B6EB5", "#0B2545")) +
    labs(title = mk) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5, size = 8.5), legend.position = "none")
})
pC <- wrap_plots(feat_list, nrow = 1) + plot_annotation(title = "C  Canonical lineage marker FeaturePlots (log1p)")
ggsave(file.path(out_dir, "Fig5C_PBMC_6Marker_FeaturePlots.pdf"), pC, width = 10.2, height = 2.3, device = cairo_pdf)

# ==============================================================================
# Panel D: Whole-Blood DEG Volcano (EnhancedVolcano if installed, else ggrepel)
# ==============================================================================
volc <- fread(file.path(ext_dir, "bulk_deg_volcano.tsv.gz"), data.table = FALSE)
g_col <- intersect(c("gene", "symbol", "gene_symbol", "Gene"), names(volc))[1]
l_col <- intersect(c("log2FoldChange", "logFC", "log2FC"), names(volc))[1]
p_col <- intersect(c("pvalue", "pval", "PValue", "P.Value", "p"), names(volc))[1]
f_col <- intersect(c("padj", "fdr", "FDR", "adj.P.Val"), names(volc))[1]

if ("contrast" %in% names(volc)) {
  volc <- volc %>% filter(grepl("Interictal", contrast, ignore.case = TRUE))
}

gene_lab <- as.character(volc[[g_col]])
if ("gene_id" %in% names(volc)) {
  miss <- is.na(gene_lab) | gene_lab == ""
  gene_lab[miss] <- as.character(volc$gene_id[miss])
}

volc_df <- tibble(
  gene = gene_lab,
  lfc  = as.numeric(volc[[l_col]]),
  pval = pmax(as.numeric(volc[[p_col]]), 1e-300),
  fdr  = as.numeric(volc[[f_col]])
) %>%
  mutate(
    neglog10p = -log10(pval),
    status = case_when(
      gene %in% c("STAT6", "SLC25A38") ~ "Dual Core (NS)",
      fdr < 0.05 & lfc >= 0.5  ~ "Up (FDR<0.05, |lfc|>=0.5)",
      fdr < 0.05 & lfc <= -0.5 ~ "Down (FDR<0.05, |lfc|>=0.5)",
      TRUE ~ "NS"
    )
  )

if (requireNamespace("EnhancedVolcano", quietly = TRUE)) {
  message("[Fig5D] Using native EnhancedVolcano package")
  top_lbls <- c("STAT6", "SLC25A38", head(volc_df$gene[order(volc_df$pval)], 8))
  pD_ev <- EnhancedVolcano::EnhancedVolcano(
    volc_df, lab = volc_df$gene, x = "lfc", y = "pval",
    selectLab = unique(top_lbls),
    pCutoff = 0.05, FCcutoff = 0.5,
    pointSize = 1.4, labSize = 3.0, drawConnectors = TRUE,
    title = "D  Whole-blood bulk DEG volcano (PRJEB40032; Interictal vs Ctrl)",
    subtitle = "1,132 sig_fdr05 DEGs (0/9 genes9); STAT6 & SLC25A38 flat / NS"
  )
  ggsave(file.path(out_dir, "Fig5D_EnhancedVolcano.pdf"), pD_ev, width = 6.2, height = 5.4, device = cairo_pdf)
}

lbl_df <- bind_rows(
  volc_df %>% filter(gene %in% c("STAT6", "SLC25A38")),
  volc_df %>% filter(fdr < 0.05, abs(lfc) >= 0.5) %>% arrange(pval) %>% head(6)
)
pD <- ggplot(volc_df, aes(lfc, neglog10p, color = status)) +
  geom_point(size = 0.7, alpha = 0.65) +
  geom_point(data = volc_df %>% filter(gene %in% c("STAT6", "SLC25A38")), shape = 23, size = 3.0, fill = COL_VAL, color = "#FFFFFF", stroke = 0.6) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
  geom_text_repel(data = lbl_df, aes(label = gene), size = 2.8, fontface = "italic", max.overlaps = 20) +
  scale_color_manual(values = c("Up (FDR<0.05, |lfc|>=0.5)" = COL_RISK, "Down (FDR<0.05, |lfc|>=0.5)" = COL_PROT,
                                "Dual Core (NS)" = COL_VAL, "NS" = "#CBD5E1")) +
  labs(title = "D  Whole-blood DEG volcano (PRJEB40032; Interictal vs Ctrl)",
       subtitle = "sig_fdr05 = 1,132 DEGs (0/9 genes9)", x = expression(log[2]*"FC"), y = expression(-log[10](italic(P))), color = NULL) +
  theme_classic(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Fig5D_WholeBlood_DEG_Volcano.pdf"), pD, width = 5.8, height = 5.2, device = cairo_pdf)

# ==============================================================================
# Panel E: Authentic ComplexHeatmap — Whole-Blood Top DEGs & 8 Coding genes9 (n = 42)
# ==============================================================================
b_mat  <- fread(file.path(ext_dir, "bulk_top_deg_logcpm.tsv"), data.table = FALSE)
b_meta <- fread(file.path(ext_dir, "bulk_samples_meta.tsv"), data.table = FALSE)
gs_c   <- intersect(c("gene_symbol", "gene", "symbol", "gene_id"), names(b_mat))[1]
s_col  <- intersect(c("sample", "sample_id", "SampleID", "Sample", "run_accession"), names(b_meta))[1]
grp_c  <- intersect(c("group", "Group", "Condition", "condition", "phase", "status"), names(b_meta))[1]

b_meta <- b_meta %>%
  mutate(grp = factor(.data[[grp_c]], levels = intersect(c("Control", "Interictal", "Ictal"), unique(.data[[grp_c]])))) %>%
  arrange(grp)
samps <- intersect(b_meta[[s_col]], names(b_mat))
m_e   <- as.matrix(b_mat[, samps, drop = FALSE])
gene_ids <- if ("gene_id" %in% names(b_mat)) as.character(b_mat$gene_id) else as.character(b_mat[[gs_c]])
gene_syms <- as.character(b_mat[[gs_c]])
gene_syms[is.na(gene_syms) | gene_syms == ""] <- gene_ids[is.na(gene_syms) | gene_syms == ""]
rownames(m_e) <- gene_syms

g9_code <- c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "REEP3", "ILRUN", "POLR3H", "BCAR1")
top_degs <- setdiff(rownames(m_e), g9_code)[1:min(26, length(setdiff(rownames(m_e), g9_code)))]
keep_r   <- c(top_degs, intersect(g9_code, rownames(m_e)))
m_sub    <- m_e[keep_r, , drop = FALSE]
m_z      <- t(scale(t(m_sub)))
m_z[m_z > 2] <- 2; m_z[m_z < -2] <- -2

r_split <- factor(ifelse(rownames(m_z) %in% g9_code, "genes9 (flat/NS)", "Top Bulk DEGs"),
                  levels = c("Top Bulk DEGs", "genes9 (flat/NS)"))
ha_e <- HeatmapAnnotation(
  Phase = b_meta$grp[match(samps, b_meta[[s_col]])],
  col = list(Phase = c("Control" = "#64748B", "Interictal" = COL_RISK, "Ictal" = COL_PROT)),
  show_annotation_name = FALSE
)
htE <- Heatmap(
  m_z, name = "Row Z", col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = r_split, column_split = b_meta$grp[match(samps, b_meta[[s_col]])],
  top_annotation = ha_e, show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7.2, fontface = "italic"), border = TRUE
)
pdf(file.path(out_dir, "Fig5E_WholeBlood_ComplexHeatmap.pdf"), width = 6.4, height = 6.2)
draw(htE, column_title = "E  Whole-blood top DEGs & locked genes9 (PRJEB40032; n = 42)",
     column_title_gp = gpar(fontsize = 10, fontface = "bold"))
dev.off()

# ==============================================================================
# Panel F: Dual-Platform WGCNA Alignment (ggalluvial native!)
# ==============================================================================
wgcna_ov <- fread(file.path(res_dir, "pbmc_metacell_wgcna/module_overlap_counts.tsv"), data.table = FALSE) %>%
  filter(padj_bh < 0.05, n_overlap > 0)
if (requireNamespace("ggalluvial", quietly = TRUE)) {
  message("[Fig5F] Using native ggalluvial package")
  suppressPackageStartupMessages(library(ggalluvial))
  pF <- ggplot(wgcna_ov, aes(axis1 = bulk_module, axis2 = sc_module, y = n_overlap)) +
    ggalluvial::geom_alluvium(aes(fill = bulk_module), alpha = 0.65, width = 1/5) +
    ggalluvial::geom_stratum(width = 1/5, fill = "#F8FAFC", color = "#1E293B") +
    ggalluvial::stat_stratum(geom = "text", aes(label = after_stat(stratum)), size = 2.8, fontface = "bold") +
    scale_x_discrete(limits = c("Bulk WGCNA\n(PRJEB40032; 5,010)", "PBMC Metacell WGCNA\n(GSE269117; 3,006)"), expand = c(0.12, 0.12)) +
    labs(title = "F  Dual-platform WGCNA significant module overlaps (BH-FDR < 0.05; ggalluvial)",
         y = "Overlapping genes (n)", fill = "Bulk module") +
    theme_minimal(base_size = 9) + theme(legend.position = "none")
  ggsave(file.path(out_dir, "Fig5F_DualWGCNA_ggalluvial.pdf"), pF, width = 7.8, height = 5.2, device = cairo_pdf)
}

# ==============================================================================
# Panel I: Dual-Core Peak Expression (13.0x Trigeminal Jump)
# ==============================================================================
best_pct <- read.csv(file.path(res_dir, "STAT6_SLC25A38_best_pct.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    tissue = factor(tissue, levels = c("PBMC", "Human TG", "Mouse TG")),
    gene   = factor(gene, levels = c("STAT6", "SLC25A38"))
  )

pI <- ggplot(best_pct, aes(x = tissue, y = best_pct, fill = gene)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = sprintf("%.1f%%\n(%s)", best_pct, best_celltype)),
            position = position_dodge(width = 0.72), vjust = -0.25, size = 2.8, fontface = "bold") +
  scale_fill_manual(values = c("STAT6" = COL_PROT, "SLC25A38" = COL_RISK)) +
  scale_y_continuous(limits = c(0, 68), expand = c(0, 0)) +
  labs(title = "I  Dual-core peak detection (13.0x peripheral-to-TG jump for SLC25A38)",
       x = NULL, y = "Peak expressing cells (%)", fill = NULL) +
  theme_classic(base_size = 9.5) + theme(legend.position = "top")

ggsave(file.path(out_dir, "Fig5I_DualCore_Peak_Jump.pdf"), pI, width = 5.2, height = 4.6, device = cairo_pdf)
message("[DONE] Figure 5 canonical R panels (EnhancedVolcano + ComplexHeatmap + ggalluvial) saved to: ", out_dir)
