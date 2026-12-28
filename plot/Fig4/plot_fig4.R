#!/usr/bin/env Rscript
# ==============================================================================
# Figure 4 — genes9 Multi-Tissue GTEx Atlas, FUMA Enrichment & Mediation
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (ComplexHeatmap pheatmap RdYlBu + circlize + Set1)
# Data Sources : 100% locked genes9 tables in results_tables/Fig4/
#                * ILRUN absent from FUMA GTEx -> shown honestly as NA ('×')
#                * RP5-1068E13.7 present in 34-gene FUMA GTEx -> shown accurately
#                * GWAS Catalog & Pathways: 34-gene FUMA adjP with genes9 highlight
#                * Mediation: 8 locked genes9 paths (5 Strict + 3 Joint; SOX7 removed)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggplotify)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
  library(RColorBrewer)
  library(data.table)
})

repo_root <- {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  cand <- c(".", "..", "../..")
  if (length(file_arg) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
    cand <- c(file.path(sd, "../.."), file.path(sd, ".."), sd, cand)
  }
  hit <- cand[vapply(cand, function(d) file.exists(file.path(d, "plot/theme_cns.R")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}
source(file.path(repo_root, "plot/theme_cns.R"))

res_dir <- file.path(repo_root, "results_tables/Fig4")
out_dir <- file.path(repo_root, "plot/Fig4")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gtex_df  <- read.csv(file.path(res_dir, "gtex_log2TPM_genes9.csv"), check.names = FALSE, stringsAsFactors = FALSE)
gwas_cat <- fread(file.path(res_dir, "gwas_catalog_top12.tsv"), data.table = FALSE)
path_g9  <- fread(file.path(res_dir, "pathway_hits_genes9.tsv"), data.table = FALSE)
med_g9   <- fread(file.path(res_dir, "mediation_forest_genes9.tsv"), data.table = FALSE)

# ==============================================================================
# Panel A: Authentic ComplexHeatmap across ALL 54 GTEx v8 Tissues (genes9)
# ==============================================================================
tissues_all <- setdiff(colnames(gtex_df), "symbol")

classify_tissue <- function(t) {
  case_when(
    grepl("^Brain_", t) ~ "Brain (13)",
    grepl("^Artery_|^Nerve_", t) ~ "Vasc./PNS",
    t %in% c("Whole_Blood", "Spleen", "Cells_EBV-transformed_lymphocytes") ~ "Blood/Imm.",
    grepl("^Heart_|^Liver|^Lung|^Kidney|^Pancreas|^Muscle|^Adipose|^Thyroid|^Adrenal|^Pituitary", t) ~ "Metab./Organ (14)",
    TRUE ~ "Other somatic (20)"
  )
}
t_meta <- tibble(raw = tissues_all) %>%
  mutate(
    sys = factor(classify_tissue(raw),
                 levels = c("Brain (13)", "Vasc./PNS", "Blood/Imm.", "Metab./Organ (14)", "Other somatic (20)")),
    short = raw %>%
      str_replace("^Brain_", "") %>%
      str_replace("_basal_ganglia", " (BG)") %>%
      str_replace("Anterior_cingulate_cortex_BA24", "ACC BA24") %>%
      str_replace("Frontal_Cortex_BA9", "Frontal BA9") %>%
      str_replace("Spinal_cord_cervical_c-1", "Spinal cord") %>%
      str_replace("Cerebellar_Hemisphere", "Cereb. Hem.") %>%
      str_replace("Cells_EBV-transformed_lymphocytes", "EBV lymph.") %>%
      str_replace("Cells_Cultured_fibroblasts", "Fibroblasts") %>%
      str_replace("Esophagus_Gastroesophageal_Junction", "Esoph. GEJ") %>%
      str_replace("Skin_Not_Sun_Exposed_Suprapubic", "Skin (unexp.)") %>%
      str_replace("Skin_Sun_Exposed_Lower_leg", "Skin (sun)") %>%
      str_replace("Small_Intestine_Terminal_Ileum", "Small intest.") %>%
      str_replace_all("_", " ") %>%
      str_trunc(16)
  ) %>%
  arrange(sys, short)

genes9_ord <- c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "REEP3", "POLR3H", "BCAR1", "RP5-1068E13.7", "ILRUN")

mat_raw <- matrix(NA_real_, nrow = length(genes9_ord), ncol = nrow(t_meta),
                  dimnames = list(genes9_ord, t_meta$short))
for (g in gtex_df$symbol) {
  if (g %in% genes9_ord) {
    mat_raw[g, ] <- as.numeric(gtex_df[gtex_df$symbol == g, t_meta$raw])
  }
}

mat_z <- t(apply(mat_raw, 1, function(v) {
  if (all(is.na(v))) return(rep(NA_real_, length(v)))
  z <- (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
  pmax(-2.2, pmin(2.2, z))
}))
rownames(mat_z) <- genes9_ord
colnames(mat_z) <- t_meta$short

brain_cols <- t_meta$short[t_meta$sys == "Brain (13)"]
blood_vals <- mat_raw[, "Whole Blood"]
brain_vals <- apply(mat_raw[, brain_cols, drop = FALSE], 1, function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
blood_vals_plot <- ifelse(is.na(blood_vals), 0, blood_vals)
brain_vals_plot <- ifelse(is.na(brain_vals), 0, brain_vals)

col_fun_hm <- circlize::colorRamp2(seq(-2.2, 2.2, length.out = 11), PAL_HEATMAP_DIV)
sys_cols   <- setNames(RColorBrewer::brewer.pal(5, "Set2"), levels(t_meta$sys))

top_ha <- HeatmapAnnotation(
  System = t_meta$sys,
  col = list(System = sys_cols),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  simple_anno_size = unit(2.4, "mm")
)

right_ha <- rowAnnotation(
  `Brain vs Blood\nlog2(TPM+1)` = anno_barplot(
    cbind(Brain = brain_vals_plot, Blood = blood_vals_plot),
    beside = TRUE, attach = TRUE,
    gp = gpar(fill = c(PAL_SEMANTIC$stat6, PAL_SEMANTIC$slc), col = NA),
    axis_param = list(gp = gpar(fontsize = 6.0), at = c(0, 3, 6)),
    ylim = c(0, 6.2),
    border = FALSE
  ),
  width = unit(24, "mm"),
  annotation_name_gp = gpar(fontsize = 6.4, fontface = "bold")
)

ht <- Heatmap(
  mat_z,
  name = "Row Z",
  col = col_fun_hm,
  na_col = "#ECEFF4",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_split = t_meta$sys,
  column_gap = unit(2.2, "mm"),
  column_title_gp = gpar(fontsize = 6.8, fontface = "bold", col = PAL_SEMANTIC$ink),
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 7.4,
    fontface = ifelse(genes9_ord %in% c("SLC25A38", "STAT6"), "bold.italic", "italic"),
    col = ifelse(genes9_ord == "SLC25A38", PAL_SEMANTIC$slc,
          ifelse(genes9_ord == "STAT6", PAL_SEMANTIC$stat6,
          ifelse(genes9_ord == "ILRUN", "#6B7280", PAL_SEMANTIC$ink)))
  ),
  column_names_gp = gpar(fontsize = 5.4, col = "#1F2937"),
  column_names_rot = 58,
  rect_gp = gpar(col = "#FFFFFF", lwd = 0.45),
  top_annotation = top_ha,
  right_annotation = right_ha,
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (is.na(mat_z[i, j]) && j %% 3 == 2) {
      grid.text("×", x, y, gp = gpar(fontsize = 5.2, col = "#9CA3AF"))
    }
  },
  heatmap_legend_param = list(
    title = "Row Z\n(RdYlBu)",
    title_gp = gpar(fontsize = 6.5, fontface = "bold"),
    labels_gp = gpar(fontsize = 6.2),
    legend_height = unit(20, "mm"),
    grid_width = unit(3.0, "mm")
  )
)

lgd_bar <- Legend(
  labels = c("Brain mean", "Whole Blood"),
  title = "log2(TPM+1)",
  legend_gp = gpar(fill = c(PAL_SEMANTIC$stat6, PAL_SEMANTIC$slc)),
  title_gp = gpar(fontsize = 6.5, fontface = "bold"),
  labels_gp = gpar(fontsize = 6.2),
  grid_height = unit(3.0, "mm"),
  grid_width = unit(3.0, "mm")
)

# ==============================================================================
# Panel B: GWAS Catalog Enrichment Lollipop (34-gene FUMA adjP, genes9 count)
# ==============================================================================
cat_df <- gwas_cat %>%
  mutate(
    trait = GeneSet %>%
      str_replace("Chronic obstructive pulmonary disease or coronary artery disease.*", "COPD / CAD pleiotropy") %>%
      str_replace("Medication use \\(antimigraine preparations\\)", "Antimigraine medication") %>%
      str_replace("Alcohol consumption \\(drinks per week\\)", "Alcohol consumption") %>%
      str_replace("Spontaneous coronary artery dissection", "Spontaneous CAD (SCAD)") %>%
      str_replace("Cervical artery dissection", "Cervical artery dissec."),
    trait = factor(trait, levels = rev(trait)),
    cat_grp = case_when(
      grepl("Headache|Migraine|antimigraine", GeneSet, ignore.case = TRUE) ~ "Migraine / Headache",
      grepl("artery|Carotid|coronary", GeneSet, ignore.case = TRUE) ~ "Vascular / Dissection",
      TRUE ~ "Other trait"
    ),
    g9_lbl = str_replace_all(genes9_overlap, ";", ", ")
  )

pB <- ggplot(cat_df, aes(x = neglog10_adjP, y = trait, color = cat_grp)) +
  geom_segment(aes(x = 0, xend = neglog10_adjP, yend = trait), linewidth = 0.65, alpha = 0.78) +
  geom_point(aes(size = n_genes9_overlap), fill = "#FFFFFF", shape = 21, stroke = 1.15) +
  geom_text(aes(label = n_genes9_overlap), size = 2.05, fontface = "bold", show.legend = FALSE) +
  geom_text(aes(x = neglog10_adjP + 0.55, label = g9_lbl), hjust = 0, size = 1.95, fontface = "italic",
            color = "#374151", show.legend = FALSE) +
  scale_color_manual(
    values = c("Migraine / Headache" = PAL_SEMANTIC$slc,
               "Vascular / Dissection" = PAL_SEMANTIC$stat6,
               "Other trait" = PAL_SEMANTIC$neutral), name = NULL
  ) +
  scale_size_continuous(range = c(3.1, 4.7), guide = "none") +
  scale_x_continuous(limits = c(0, 17.5), breaks = c(0, 3, 6, 9), expand = c(0, 0)) +
  labs(title = "GWAS Catalog (34-gene FUMA; genes9 hits)",
       x = expression(-log[10](adjP)), y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(
    axis.text.y = element_text(size = 6.5),
    plot.title  = element_text(size = 7.9, margin = margin(l = 12, b = 3)),
    legend.position = "bottom",
    legend.margin = margin(t = -3),
    legend.text = element_text(size = 6.2)
  ) +
  guides(color = guide_legend(nrow = 2))

# ==============================================================================
# Panel C: Authentic circlize::chordDiagram (genes9 <-> Reactome/KEGG/DisGeNET)
# ==============================================================================
ch_edges <- path_g9 %>%
  transmute(
    from = gene,
    to = recode(term,
      `Cytosolic sensors of pathogen-associated DNA`     = "Cytosolic DNA",
      `STING mediated induction of host immune responses` = "STING immune",
      `Downstream signal transduction`                   = "Signal transd.",
      `Efferocytosis`                                    = "Efferocytosis",
      `Carotid Atherosclerosis`                          = "Carotid athero.",
      `Moyamoya disease 1`                               = "Moyamoya 1",
      `Moyamoya Disease`                                 = "Moyamoya dis."
    ),
    value = -log10(p_adjust),
    lib = library
  )

gene_secs <- unique(ch_edges$from)
term_secs <- unique(ch_edges$to)
sec_cols <- c(
  STAT6   = PAL_SEMANTIC$stat6,
  POLR3H  = PAL_SEMANTIC$protective,
  BCAR1   = PAL_SEMANTIC$purple,
  PHACTR1 = PAL_SEMANTIC$slc,
  CFDP1   = PAL_SEMANTIC$orange,
  setNames(
    ifelse(ch_edges$lib[match(term_secs, ch_edges$to)] == "Reactome", "#6BAED6",
    ifelse(ch_edges$lib[match(term_secs, ch_edges$to)] == "KEGG", "#74C476", "#FB6A4A")),
    term_secs
  )
)

pC_fun <- function() {
  par(mar = c(0.2, 0.2, 0.2, 0.2), bg = "#FFFFFF")
  circlize::circos.clear()
  circlize::circos.par(
    start.degree = 90,
    canvas.xlim = c(-1.65, 1.65),
    canvas.ylim = c(-1.65, 1.65),
    gap.after = c(rep(4, length(gene_secs) - 1), 14, rep(4, length(term_secs) - 1), 14)
  )
  circlize::chordDiagram(
    x = ch_edges[, c("from", "to", "value")],
    grid.col = sec_cols,
    transparency = 0.32,
    annotationTrack = "grid",
    annotationTrackHeight = 0.08,
    preAllocateTracks = list(track.height = 0.02)
  )
  circlize::circos.trackPlotRegion(
    track.index = 1, bg.border = NA,
    panel.fun = function(x, y) {
      sn <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      ylim <- circlize::get.cell.meta.data("ylim")
      is_g <- sn %in% gene_secs
      circlize::circos.text(
        mean(xlim), ylim[2] + 0.55, sn,
        facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5),
        cex = ifelse(is_g, 0.58, 0.52),
        font = ifelse(is_g, 4, 1),
        col = PAL_SEMANTIC$ink
      )
    }
  )
  circlize::circos.clear()
}
pC <- ggplotify::as.ggplot(pC_fun) +
  labs(title = "genes9 pathway chord (circlize)",
       subtitle = "Reactome (blue) | KEGG (green) | DisGeNET (red)") +
  theme(
    plot.title    = element_text(size = 7.9, face = "bold", color = PAL_SEMANTIC$ink, margin = margin(l = 12, b = 1)),
    plot.subtitle = element_text(size = 6.2, color = "#4B5563", margin = margin(l = 12, b = 1)),
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    plot.margin = margin(4, 2, 4, 2)
  )

# ==============================================================================
# Panel D: genes9 Mediation Forest (5 Strict + 3 Joint) + Aligned -log10(P_med) Bar
# ==============================================================================
med_p <- med_g9 %>%
  mutate(
    med_short = recode(mediator,
      `met-d-Total_BCAA` = "Total BCAA",
      `met-d-Leu` = "Leucine",
      `met-d-Val` = "Valine",
      `BIG40_0177_aseg_global_volume_Brain-Stem`     = "Brain-stem vol.",
      `BIG40_0216_aseg_rh_volume_Hippocampus`        = "R. hippo. vol.",
      `BIG40_1087_aparc-Desikan_rh_thickness_insula` = "R. insula thick.",
      `BIG40_0199_aseg_lh_volume_Hippocampus`        = "L. hippo. vol."
    ),
    path_lbl = paste0(gene, " → ", med_short),
    path_lbl = factor(path_lbl, levels = rev(path_lbl)),
    nlp_med  = -log10(p_med),
    col_tier = ifelse(gene == "SLC25A38", "SLC25A38 (Joint)", tier)
  )

pD_left <- ggplot(med_p, aes(x = beta, y = path_lbl, color = col_tier)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = PAL_SEMANTIC$neutral, linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.26, linewidth = 0.6) +
  geom_point(size = 2.15) +
  scale_color_manual(values = c("SLC25A38 (Joint)" = PAL_SEMANTIC$slc, Strict = PAL_SEMANTIC$stat6, Joint = PAL_SEMANTIC$neutral), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.01, 0.02)) +
  labs(title = "genes9 two-step MR mediation (5 Strict + 3 Joint)",
       x = expression("Indirect " * beta[ind] * " (95% CI)"), y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(
    axis.text.y = element_text(size = 6.5),
    plot.title  = element_text(size = 7.8, margin = margin(l = 10, b = 3)),
    plot.margin = margin(4, 8, 4, 4)
  ) +
  guides(color = guide_legend(nrow = 1))

pD_right <- ggplot(med_p, aes(x = nlp_med, y = path_lbl, fill = col_tier)) +
  geom_col(width = 0.58) +
  geom_vline(xintercept = -log10(0.05), linetype = "dotted", color = PAL_SEMANTIC$slc, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", p_med)), hjust = -0.12, size = 1.95, color = PAL_SEMANTIC$ink) +
  scale_fill_manual(values = c("SLC25A38 (Joint)" = PAL_SEMANTIC$slc, Strict = PAL_SEMANTIC$stat6, Joint = PAL_SEMANTIC$neutral), guide = "none") +
  scale_x_continuous(limits = c(0, 3.55), breaks = c(0, 1.3, 2.5), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(title = " ", x = expression(-log[10](italic(P)[med])), y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 14, 4, 4))

pD <- (pD_left | pD_right) +
  plot_layout(widths = c(1.65, 1.0), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(t = -3), legend.text = element_text(size = 6.2))

# ==============================================================================
# Composite Rendering via Official ComplexHeatmap + Grid Viewport Architecture
# ==============================================================================
draw_fig4 <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))

  # Top panel A: ComplexHeatmap (y = 0.50 to 0.96) + Title + Tag A
  grid.text("A", x = unit(4, "mm"), y = unit(0.985, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 12, fontface = "bold", col = PAL_SEMANTIC$ink))
  grid.text("genes9 GTEx v8 54-tissue expression atlas (ComplexHeatmap; ILRUN absent in FUMA GTEx marked ×)",
            x = unit(10.5, "mm"), y = unit(0.982, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 8.4, fontface = "bold", col = PAL_SEMANTIC$ink))

  pushViewport(viewport(x = 0.5, y = 0.725, width = 0.98, height = 0.46))
  ComplexHeatmap::draw(ht, annotation_legend_list = list(lgd_bar),
                       heatmap_legend_side = "right", merge_legend = TRUE,
                       newpage = FALSE, padding = unit(c(2, 2, 2, 2), "mm"))
  popViewport()

  # Bottom panels B, C, D (y = 0.01 to 0.48)
  pushViewport(viewport(x = 0.195, y = 0.24, width = 0.37, height = 0.46))
  print(pB, newpage = FALSE)
  popViewport()
  grid.text("B", x = unit(4, "mm"), y = unit(0.478, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 12, fontface = "bold", col = PAL_SEMANTIC$ink))

  pushViewport(viewport(x = 0.525, y = 0.24, width = 0.29, height = 0.46))
  print(pC, newpage = FALSE)
  popViewport()
  grid.text("C", x = unit(0.382, "npc"), y = unit(0.478, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 12, fontface = "bold", col = PAL_SEMANTIC$ink))

  pushViewport(viewport(x = 0.835, y = 0.24, width = 0.32, height = 0.46))
  print(pD, newpage = FALSE)
  popViewport()
  grid.text("D", x = unit(0.675, "npc"), y = unit(0.478, "npc"), just = c("left", "top"),
            gp = gpar(fontsize = 12, fontface = "bold", col = PAL_SEMANTIC$ink))
}

# Export PNG (300 DPI), PDF, SVG identically
w_mm <- 246; h_mm <- 215
out_prefix <- file.path(out_dir, "Figure4_GTEx_FUMA_Mediation")

ragg::agg_png(paste0(out_prefix, ".png"), width = w_mm, height = h_mm, units = "mm", res = 300, background = "#FFFFFF")
draw_fig4()
dev.off()

grDevices::cairo_pdf(paste0(out_prefix, ".pdf"), width = w_mm / 25.4, height = h_mm / 25.4, bg = "#FFFFFF")
draw_fig4()
dev.off()

svglite::svglite(paste0(out_prefix, ".svg"), width = w_mm / 25.4, height = h_mm / 25.4, bg = "#FFFFFF")
draw_fig4()
dev.off()

cat(sprintf("[SAVED] Figure4_GTEx_FUMA_Mediation (.png %.0f KB | .pdf %.0f KB | .svg %.0f KB)\n",
            file.info(paste0(out_prefix, ".png"))$size / 1024,
            file.info(paste0(out_prefix, ".pdf"))$size / 1024,
            file.info(paste0(out_prefix, ".svg"))$size / 1024))
