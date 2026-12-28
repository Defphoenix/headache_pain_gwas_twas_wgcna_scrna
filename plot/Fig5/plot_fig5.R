#!/usr/bin/env Rscript
# ==============================================================================
# Figure 5 — Peripheral PBMC Landscape, Blood Blind Spot vs. TG & WGCNA Alignment
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + Seurat/Set2 + pheatmap RdYlBu
#                + Authentic Native WGCNA::labels2colors module palette)
# Data Sources : 100% locked genes9 tables in results_tables/Fig5/ & plot/data/Fig5/
#                * RP5-1068E13.7 absent in scRNA/WGCNA -> marked '×' (NEVER imputed)
#                * PBMC metacell WGCNA: locked 3,006-gene genes9 network (power=20)
#                * MD (Ménière's disease) included strictly as disease control
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggforce)
  library(ggrepel)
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

res_dir <- file.path(repo_root, "results_tables/Fig5")
dat_dir <- file.path(repo_root, "plot/data/Fig5")
out_dir <- file.path(repo_root, "plot/Fig5")

# Load locked real data
umap_df  <- fread(file.path(dat_dir, "pbmc_umap_subsample.tsv"), data.table = FALSE)
comp_df  <- read.csv(file.path(dat_dir, "Fig5B_composition_real.csv"), stringsAsFactors = FALSE)
grp_dc   <- read.csv(file.path(res_dir, "pbmc_disease_group_dual_core.csv"), stringsAsFactors = FALSE)
pbmc_pct <- read.csv(file.path(res_dir, "pbmc_pct.csv"), stringsAsFactors = FALSE)
htg_pct  <- read.csv(file.path(res_dir, "human_tg_pct.csv"), stringsAsFactors = FALSE)
mtg_pct  <- read.csv(file.path(res_dir, "mouse_tg_pct.csv"), stringsAsFactors = FALSE)
pbmc_mn  <- read.csv(file.path(dat_dir, "Fig5C_pbmc_mean.csv"), stringsAsFactors = FALSE)
htg_mn   <- read.csv(file.path(dat_dir, "Fig5D_human_mean.csv"), stringsAsFactors = FALSE)
mtg_mn   <- read.csv(file.path(dat_dir, "Fig5D_mouse_mean.csv"), stringsAsFactors = FALSE)
imm_d    <- read.csv(file.path(dat_dir, "Fig5E_immune_delta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
met_d    <- read.csv(file.path(dat_dir, "Fig5E_metabolic_delta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
wgcna_ov <- fread(file.path(res_dir, "pbmc_metacell_wgcna/module_overlap_counts.tsv"), data.table = FALSE)
g9_sc    <- fread(file.path(res_dir, "pbmc_metacell_wgcna/genes9_membership.tsv"), data.table = FALSE)
g9_bulk  <- fread(file.path(res_dir, "bulk_wgcna/core_genes_module_membership.tsv"), data.table = FALSE)

# Seurat / RColorBrewer Set2 cell-type native categorical palette
ct_order <- c("T_CD4", "T_CD8", "NK", "B", "Mono_CD14", "Mono_CD16")
ct_cols  <- setNames(RColorBrewer::brewer.pal(6, "Set2"), ct_order)

# ==============================================================================
# Panel A: Real PBMC scRNA-seq UMAP (GSE269117, 47,814 cells subsampled)
# ==============================================================================
umap_df <- umap_df %>%
  mutate(celltype_coarse = factor(celltype_coarse, levels = ct_order))
umap_cent <- umap_df %>%
  group_by(celltype_coarse) %>%
  summarise(u1 = median(UMAP1), u2 = median(UMAP2), .groups = "drop")

# Minimalist UMAP corner axes
xr <- range(umap_df$UMAP1); yr <- range(umap_df$UMAP2)
ax_x0 <- xr[1] - 0.5; ax_y0 <- yr[1] - 0.5
ax_dx <- diff(xr) * 0.22; ax_dy <- diff(yr) * 0.22

pA <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = celltype_coarse)) +
  geom_point(size = 0.28, alpha = 0.65, stroke = 0) +
  geom_text_repel(
    data = umap_cent, aes(x = u1, y = u2, label = celltype_coarse),
    inherit.aes = FALSE, size = 2.35, fontface = "bold", color = PAL_SEMANTIC$ink,
    bg.color = "#FFFFFF", bg.r = 0.14, box.padding = 0.2, min.segment.length = 0.2
  ) +
  annotate("segment", x = ax_x0, xend = ax_x0 + ax_dx, y = ax_y0, yend = ax_y0,
           arrow = arrow(length = unit(1.5, "mm"), type = "closed"), linewidth = 0.45, color = PAL_SEMANTIC$ink) +
  annotate("segment", x = ax_x0, xend = ax_x0, y = ax_y0, yend = ax_y0 + ax_dy,
           arrow = arrow(length = unit(1.5, "mm"), type = "closed"), linewidth = 0.45, color = PAL_SEMANTIC$ink) +
  annotate("text", x = ax_x0 + ax_dx / 2, y = ax_y0 - 0.9, label = "UMAP1", size = 2.0, fontface = "bold") +
  annotate("text", x = ax_x0 - 0.9, y = ax_y0 + ax_dy / 2, label = "UMAP2", size = 2.0, fontface = "bold", angle = 90) +
  scale_color_manual(values = ct_cols, guide = "none") +
  labs(title = "Human PBMC scRNA-seq (GSE269117)", subtitle = "24 samples (HC 6, MI 5, VM 5, MD 8; 47,814 cells)") +
  theme_void(base_size = 7.8) +
  theme(
    plot.title    = element_text(size = 8.1, face = "bold", color = PAL_SEMANTIC$ink, margin = margin(b = 1)),
    plot.subtitle = element_text(size = 6.5, color = "#4B5563", margin = margin(b = 2)),
    plot.margin   = margin(4, 4, 4, 4)
  )

# ==============================================================================
# Panel B: PBMC Composition (HC vs MI_VM) + Disease-Group Dual-Core Control Strip
# ==============================================================================
comp_long <- comp_df %>%
  pivot_longer(-celltype_coarse, names_to = "group", values_to = "pct") %>%
  mutate(
    celltype_coarse = factor(celltype_coarse, levels = ct_order),
    group = factor(group, levels = c("HC", "MI_VM"))
  )

pB_top <- ggplot(comp_long, aes(x = group, y = pct, fill = celltype_coarse)) +
  geom_col(width = 0.56, color = "#FFFFFF", linewidth = 0.25) +
  scale_fill_manual(values = ct_cols, name = NULL) +
  scale_y_continuous(limits = c(0, 102), breaks = c(0, 50, 100), expand = c(0, 0)) +
  coord_flip() +
  labs(title = "PBMC composition & disease groups", x = NULL, y = "Cells (%)") +
  theme_cns(base_size = 7.8) +
  theme(
    plot.title = element_text(margin = margin(l = 12, b = 2)),
    legend.position = "bottom",
    legend.key.size = unit(6, "pt"),
    legend.text = element_text(size = 6.0),
    legend.margin = margin(t = -3),
    plot.margin = margin(4, 5, 2, 5)
  ) +
  guides(fill = guide_legend(nrow = 2))

grp_plt <- grp_dc %>%
  mutate(
    group = factor(group, levels = c("HC", "MI", "VM", "MI_VM", "MD")),
    gene  = factor(gene, levels = c("STAT6", "SLC25A38"))
  )
pB_bot <- ggplot(grp_plt, aes(x = group, y = pct_detected, fill = gene)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.1f", pct_detected)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 1.9, color = PAL_SEMANTIC$ink) +
  scale_fill_manual(values = c(SLC25A38 = PAL_SEMANTIC$slc, STAT6 = PAL_SEMANTIC$stat6), name = NULL) +
  scale_y_continuous(limits = c(0, 23), breaks = c(0, 10, 20), expand = c(0, 0)) +
  labs(subtitle = "Dual-core PBMC detection (MD = Ménière's control)", x = NULL, y = "Detected (%)") +
  theme_cns(base_size = 7.8) +
  theme(
    plot.subtitle = element_text(size = 6.5),
    legend.position = "bottom",
    legend.margin = margin(t = -4),
    legend.text = element_text(face = "italic", size = 6.6),
    plot.margin = margin(2, 5, 4, 5)
  )

pB <- wrap_elements(full = (pB_top / pB_bot) + plot_layout(heights = c(0.88, 1.15)))

# ==============================================================================
# Panel C: 3-Atlas Peak Expression Slopegraph (PBMC -> Human TG -> Mouse TG)
# ==============================================================================
pbmc_max <- pbmc_pct %>% filter(gene != "RP5-1068E13.7") %>%
  rowwise() %>% mutate(PBMC = max(c_across(-gene), na.rm = TRUE)) %>% ungroup() %>% select(gene, PBMC)
htg_max  <- htg_pct  %>% filter(gene != "RP5-1068E13.7") %>%
  rowwise() %>% mutate(HumanTG = max(c_across(-gene), na.rm = TRUE)) %>% ungroup() %>% select(gene, HumanTG)
mtg_max  <- mtg_pct  %>% filter(gene_human != "RP5-1068E13.7") %>%
  rowwise() %>% mutate(MouseTG = max(c_across(-gene_human), na.rm = TRUE)) %>% ungroup() %>% select(gene = gene_human, MouseTG)

slope_df <- pbmc_max %>%
  inner_join(htg_max, by = "gene") %>%
  inner_join(mtg_max, by = "gene") %>%
  pivot_longer(-gene, names_to = "atlas", values_to = "pct") %>%
  mutate(
    atlas = factor(atlas, levels = c("PBMC", "HumanTG", "MouseTG"), labels = c("PBMC", "Human TG", "Mouse TG")),
    grp = case_when(gene == "SLC25A38" ~ "SLC25A38", gene == "STAT6" ~ "STAT6", TRUE ~ "Other")
  )

pC <- ggplot(slope_df, aes(x = atlas, y = pct, group = gene, color = grp)) +
  geom_line(aes(linewidth = grp != "Other", alpha = grp != "Other")) +
  geom_point(aes(size = grp != "Other"), fill = "#FFFFFF", shape = 21, stroke = 0.9) +
  geom_text_repel(
    data = filter(slope_df, atlas == "Mouse TG"),
    aes(label = gene, fontface = ifelse(grp != "Other", "bold.italic", "italic")),
    nudge_x = 0.14, direction = "y", hjust = 0, size = 2.15, segment.size = 0.25, show.legend = FALSE
  ) +
  annotate("text", x = 1.92, y = 10.5, label = "SLC25A38\n3.6% → 46.7% (+43.1 pp)",
           size = 2.05, fontface = "bold", color = PAL_SEMANTIC$slc, lineheight = 0.95, hjust = 0.5) +
  annotate("segment", x = 1.72, xend = 1.52, y = 16.5, yend = 23.5,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed"), color = PAL_SEMANTIC$slc, linewidth = 0.45) +
  scale_color_manual(values = c(SLC25A38 = PAL_SEMANTIC$slc, STAT6 = PAL_SEMANTIC$stat6, Other = PAL_SEMANTIC$neutral), guide = "none") +
  scale_linewidth_manual(values = c("TRUE" = 1.15, "FALSE" = 0.45), guide = "none") +
  scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.55), guide = "none") +
  scale_size_manual(values = c("TRUE" = 2.4, "FALSE" = 1.4), guide = "none") +
  scale_x_discrete(expand = expansion(mult = c(0.10, 0.48))) +
  scale_y_continuous(limits = c(0, 88), breaks = seq(0, 80, 20)) +
  labs(title = "Blood blind spot vs. TG enrichment", x = NULL, y = "Peak expressing cells (%)") +
  theme_cns(base_size = 7.8)

# ==============================================================================
# Panel D: 3-Atlas Seurat-Style DotPlot (PBMC | Human TG | Mouse TG; RP5 marked ×)
# ==============================================================================
genes9_ord <- c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "REEP3", "ILRUN", "POLR3H", "BCAR1", "RP5-1068E13.7")

prep_dot <- function(pct_df, mn_df, atlas_nm, gene_col = "gene") {
  p_l <- pct_df %>% rename(gene_sym = all_of(gene_col)) %>%
    pivot_longer(-gene_sym, names_to = "ct", values_to = "pct")
  m_l <- mn_df  %>% rename(gene_sym = all_of(gene_col)) %>%
    pivot_longer(-gene_sym, names_to = "ct", values_to = "mean_expr")
  inner_join(p_l, m_l, by = c("gene_sym", "ct")) %>%
    group_by(gene_sym) %>%
    mutate(
      # Within-atlas scaled mean expression (Seurat-style 0-1 relative intensity)
      mx = suppressWarnings(max(mean_expr, na.rm = TRUE)),
      expr_rel = ifelse(is.na(mean_expr) | !is.finite(mx) | mx == 0, NA_real_, mean_expr / mx)
    ) %>%
    ungroup() %>%
    mutate(atlas = atlas_nm)
}

dot_all <- bind_rows(
  prep_dot(pbmc_pct, pbmc_mn, "Human PBMC (GSE269117)", "gene"),
  prep_dot(htg_pct,  htg_mn,  "Human TG (GSE197289)", "gene"),
  prep_dot(mtg_pct,  mtg_mn,  "Mouse TG (GSE197289)", "gene_human")
) %>%
  mutate(
    atlas = factor(atlas, levels = c("Human PBMC (GSE269117)", "Human TG (GSE197289)", "Mouse TG (GSE197289)")),
    gene_f = factor(gene_sym, levels = rev(genes9_ord)),
    ct_lbl = recode(ct, Fibroblast_Mgp = "Fibro_Mgp"),
    is_na  = is.na(pct)
  )

pD <- ggplot(dot_all, aes(x = ct_lbl, y = gene_f)) +
  geom_point(data = filter(dot_all, !is_na), aes(size = pct, fill = expr_rel),
             shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.25) +
  geom_text(data = filter(dot_all, is_na), label = "×", size = 2.6, color = PAL_SEMANTIC$neutral) +
  facet_grid(. ~ atlas, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colors = PAL_SEURAT_DOT, limits = c(0, 1), name = "Rel. expr.\n(Seurat scale)") +
  scale_size_continuous(range = c(0.6, 5.2), limits = c(0, 85), breaks = c(10, 30, 50, 75), name = "Expressing (%)") +
  scale_y_discrete(limits = rev(genes9_ord), drop = FALSE) +
  labs(title = "genes9 single-cell localization across PBMC, human TG, and mouse TG (RP5-1068E13.7 absent = ×)",
       x = NULL, y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(
    axis.text.x = element_text(angle = 32, hjust = 1, size = 6.7),
    axis.text.y = element_text(face = "italic", size = 7.0),
    strip.background = element_rect(fill = "#F3F4F6", color = PAL_SEMANTIC$ink, linewidth = 0.35),
    strip.text = element_text(size = 7.2, face = "bold"),
    legend.position = "right",
    panel.spacing = unit(6, "pt")
  )

# ==============================================================================
# Panel E: Peripheral PBMC Immune & Metabolic Shifts (MI_VM vs HC, pheatmap RdYlBu)
# ==============================================================================
colnames(imm_d)[1] <- "pathway"
colnames(met_d)[1] <- "pathway"
imm_d$pathway <- str_replace(imm_d$pathway, "Inflammation.*", "TNF/NF-κB inflamm.")
imm_d$axis <- "Immune"
met_d$axis <- "Metabolic"

delta_df <- bind_rows(imm_d, met_d) %>%
  pivot_longer(all_of(ct_order), names_to = "ct", values_to = "delta") %>%
  mutate(
    ct = factor(ct, levels = ct_order),
    axis = factor(axis, levels = c("Immune", "Metabolic")),
    delta_cap = pmax(-0.12, pmin(0.12, delta))
  )

pE <- ggplot(delta_df, aes(x = ct, y = pathway, fill = delta_cap)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.45) +
  facet_grid(axis ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradientn(colors = PAL_HEATMAP_DIV, limits = c(-0.12, 0.12),
                       breaks = c(-0.1, 0, 0.1), name = "Δ score\n(MI_VM−HC)") +
  labs(title = "PBMC immune & metabolic shifts", x = NULL, y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, size = 6.5),
    axis.text.y = element_text(size = 6.3),
    strip.background = element_rect(fill = "#F3F4F6", color = PAL_SEMANTIC$ink, linewidth = 0.3),
    strip.text = element_text(size = 6.7, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(16, "pt"),
    legend.key.height = unit(5, "pt"),
    legend.margin = margin(t = -3)
  )

# ==============================================================================
# Panel F: Authentic ggforce Alluvial Bulk <-> PBMC WGCNA (Raw WGCNA Colors!)
# ==============================================================================
wgcna_raw_axis <- c(
  Bulk_turquoise = "turquoise", PBMC_turquoise = "turquoise",
  Bulk_blue      = "blue",      PBMC_blue      = "blue",
  Bulk_brown     = "brown",     PBMC_brown     = "brown",
  Bulk_yellow    = "yellow",    PBMC_yellow    = "yellow",
  Bulk_green     = "green",     PBMC_green     = "green",
  Bulk_red       = "red",       PBMC_red       = "red",
  Bulk_black     = "black",     PBMC_black     = "black",
  Bulk_pink      = "pink",      PBMC_pink      = "pink"
)

ov_top <- wgcna_ov %>%
  filter(padj_bh < 0.05 | n_overlap >= 35) %>%
  mutate(
    Bulk = str_replace(bulk_module, "bulk_", "Bulk_"),
    PBMC = str_replace(sc_module, "sc_", "PBMC_"),
    sig  = ifelse(padj_bh < 0.05, "BH padj < 0.05 (8 pairs)", "Major overlap (≥35)")
  )
ov_ps <- gather_set_data(ov_top, c("Bulk", "PBMC")) %>%
  mutate(x = factor(x, levels = c("Bulk", "PBMC")))

pF <- ggplot(ov_ps, aes(x = x, id = id, split = y, value = n_overlap)) +
  geom_parallel_sets(aes(fill = sig), alpha = 0.48, axis.width = 0.14) +
  geom_parallel_sets_axes(aes(fill = after_stat(label)), axis.width = 0.14,
                          color = PAL_SEMANTIC$ink, linewidth = 0.3, show.legend = FALSE) +
  scale_fill_manual(
    values = c("BH padj < 0.05 (8 pairs)" = PAL_SEMANTIC$stat6,
               "Major overlap (≥35)" = "#CBD5E1",
               wgcna_raw_axis),
    breaks = c("BH padj < 0.05 (8 pairs)", "Major overlap (≥35)"),
    name = NULL
  ) +
  geom_parallel_sets_labels(
    aes(label = after_stat(ifelse(x == 1, as.character(label), ""))),
    colour = PAL_SEMANTIC$ink, angle = 0, size = 2.05, fontface = "bold", hjust = 1, nudge_x = -0.10
  ) +
  geom_parallel_sets_labels(
    aes(label = after_stat(ifelse(x == 2, as.character(label), ""))),
    colour = PAL_SEMANTIC$ink, angle = 0, size = 2.05, fontface = "bold", hjust = 0, nudge_x = 0.10
  ) +
  scale_x_discrete(expand = c(0.48, 0.48)) +
  labs(title = "Bulk ↔ PBMC WGCNA (3,006 genes)",
       subtitle = "Native WGCNA colors | power=20, 104 metacells") +
  theme_void(base_size = 7.8) +
  theme(
    plot.title    = element_text(size = 7.7, face = "bold", color = PAL_SEMANTIC$ink, margin = margin(b = 1)),
    plot.subtitle = element_text(size = 6.3, color = "#4B5563", margin = margin(b = 2)),
    legend.position = "bottom",
    legend.key.size = unit(6.5, "pt"),
    legend.text = element_text(size = 6.2),
    plot.margin = margin(4, 4, 4, 4)
  ) +
  guides(fill = guide_legend(nrow = 2))

# ==============================================================================
# Panel G: genes9 Module Membership & PBMC kME Multi-Track (Bulk vs PBMC)
# ==============================================================================
g9_wgcna <- tibble(gene = genes9_ord) %>%
  left_join(g9_bulk %>% select(gene, bulk_col = module_color), by = "gene") %>%
  left_join(g9_sc %>% select(gene, sc_col = color, sc_kME = kME_assigned), by = "gene") %>%
  mutate(
    gene_f = factor(gene, levels = rev(genes9_ord)),
    bulk_col = ifelse(is.na(bulk_col), "absent", bulk_col),
    sc_col   = ifelse(is.na(sc_col),   "absent", sc_col)
  )

mod_tiles <- g9_wgcna %>%
  select(gene_f, Bulk = bulk_col, PBMC = sc_col) %>%
  pivot_longer(-gene_f, names_to = "net", values_to = "mcol") %>%
  mutate(net = factor(net, levels = c("Bulk", "PBMC")))

pG_left <- ggplot(mod_tiles, aes(x = net, y = gene_f)) +
  geom_tile(data = filter(mod_tiles, mcol != "absent"), aes(fill = mcol),
            color = PAL_SEMANTIC$ink, linewidth = 0.35, width = 0.78, height = 0.68) +
  geom_text(data = filter(mod_tiles, mcol == "absent"), label = "×", size = 2.6, color = PAL_SEMANTIC$neutral) +
  scale_fill_manual(values = PAL_WGCNA_RAW, guide = "none") +
  scale_y_discrete(limits = rev(genes9_ord), drop = FALSE) +
  labs(title = "genes9 modules & PBMC kME", x = NULL, y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(
    axis.text.y = element_text(face = "italic", size = 6.9),
    axis.text.x = element_text(size = 6.6, face = "bold"),
    plot.title  = element_text(margin = margin(l = 12, b = 3)),
    plot.margin = margin(4, 2, 4, 4)
  )

pG_right <- ggplot(g9_wgcna, aes(x = sc_kME, y = gene_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = PAL_SEMANTIC$neutral, linewidth = 0.35) +
  geom_col(data = filter(g9_wgcna, !is.na(sc_kME)), aes(fill = sc_col),
           width = 0.56, color = PAL_SEMANTIC$ink, linewidth = 0.25) +
  geom_text(data = filter(g9_wgcna, !is.na(sc_kME)),
            aes(label = sprintf("%.2f", sc_kME), hjust = ifelse(sc_kME >= 0, -0.15, 1.15)),
            size = 2.0, color = PAL_SEMANTIC$ink) +
  geom_text(data = filter(g9_wgcna, is.na(sc_kME)), aes(x = 0.05, label = "Not in net"),
            hjust = 0, size = 2.0, color = PAL_SEMANTIC$neutral) +
  scale_fill_manual(values = PAL_WGCNA_RAW, guide = "none") +
  scale_x_continuous(limits = c(-0.18, 1.12), breaks = c(0, 0.4, 0.8)) +
  scale_y_discrete(limits = rev(genes9_ord), drop = FALSE) +
  coord_cartesian(clip = "off") +
  labs(title = " ", x = "PBMC module kME", y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 10, 4, 2))

pG <- wrap_elements(full = (pG_left | pG_right) + plot_layout(widths = c(0.95, 1.45)))

# ==============================================================================
# Assemble Master Figure 5 (Flat patchwork design for crisp A–G tags)
# ==============================================================================
design5 <- "
AAAABBBBCCCC
DDDDDDDDDDDD
EEEEFFFFGGGG
"
fig5 <- finalize_cns_fig(
  wrap_plots(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF, G = pG,
             design = design5, heights = c(1.08, 1.08, 1.18)),
  tag_levels = "A"
)

save_cns_fig(fig5, file.path(out_dir, "Figure5_PBMC_TG_WGCNA"), width_mm = 248, height_mm = 258, dpi = 300)
