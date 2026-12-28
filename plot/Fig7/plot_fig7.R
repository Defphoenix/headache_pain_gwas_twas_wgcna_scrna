#!/usr/bin/env Rscript
# ==============================================================================
# Figure 7 — Dual-Core ClusterGVis Co-Trend Synchronization, Cross-Species
#            Ortholog Conservation & In Vivo TG Validation Framework
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + pheatmap RdYlBu + viridis)
# Data Sources : 100% locked ClusterGVis & ortholog tables in results_tables/Fig7/
#                & plot/data/Fig7/
# STRICT INTEGRITY GUARD:
#   Panels E & F (Mouse + Rhesus Macaque TG DAPI/NeuN/SLC25A38 immunofluorescence)
#   are formatted as CLEAN EXPERIMENTAL PLACEHOLDERS pending wet-lab imaging &
#   n = 3 counting — ZERO fabricated values or borrowed microscopy images!
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
  library(RColorBrewer)
  library(viridisLite)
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

res_dir <- file.path(repo_root, "results_tables/Fig7")
dat_dir <- file.path(repo_root, "plot/data/Fig7")
out_dir <- file.path(repo_root, "plot/Fig7")

# Load locked real data
np_slc   <- read.csv(file.path(res_dir, "NP_cotrend_Slc25a38_top50.csv"), stringsAsFactors = FALSE)
np_st6   <- read.csv(file.path(res_dir, "NP_cotrend_Stat6_top50.csv"), stringsAsFactors = FALSE)
sn_slc   <- read.csv(file.path(res_dir, "sensory_cotrend_Slc25a38_top50.csv"), stringsAsFactors = FALSE)
sn_st6   <- read.csv(file.path(res_dir, "sensory_cotrend_Stat6_top50.csv"), stringsAsFactors = FALSE)
ct_stats <- fread(file.path(res_dir, "ClusterGVis_dual_core_cotrend_stats.tsv"), data.table = FALSE)
np_go    <- read.csv(file.path(dat_dir, "NP_GO_BP_top.csv"), stringsAsFactors = FALSE)
sn_go    <- read.csv(file.path(dat_dir, "sensory_GO_BP_top.csv"), stringsAsFactors = FALSE)

bin_cols <- paste0("bin_", 1:40)

# Helper to build an authentic 3-track ClusterGVis panel:
#   Top: IQR + 10-90% ribbon envelope + dual-core curve
#   Bottom-left: 40-bin pheatmap RdYlBu expression heatmap (Slc25a38 + Stat6 + shared key genes)
#   Bottom-right: Real ClusterGVis GO BP enrichment bars for that cluster
build_clustergvis_block <- function(slc_df, st6_df, go_df, cluster_id, shared_genes, title_txt, r_txt) {
  # Ribbon envelope across Top50 Slc25a38 co-trend cluster
  env_df <- slc_df %>%
    select(gene, all_of(bin_cols)) %>%
    pivot_longer(-gene, names_to = "bin", values_to = "z") %>%
    mutate(bin_num = as.integer(sub("bin_", "", bin))) %>%
    group_by(bin_num) %>%
    summarise(q10 = quantile(z, 0.10), q25 = quantile(z, 0.25),
              q75 = quantile(z, 0.75), q90 = quantile(z, 0.90), .groups = "drop")

  core_df <- bind_rows(
    slc_df %>% filter(gene == "Slc25a38") %>% select(gene, all_of(bin_cols)),
    st6_df %>% filter(gene == "Stat6")    %>% select(gene, all_of(bin_cols))
  ) %>%
    pivot_longer(-gene, names_to = "bin", values_to = "z") %>%
    mutate(bin_num = as.integer(sub("bin_", "", bin)),
           gene = factor(gene, levels = c("Slc25a38", "Stat6")))

  p_top <- ggplot() +
    geom_ribbon(data = env_df, aes(x = bin_num, ymin = q10, ymax = q90), fill = "#E5E7EB", alpha = 0.75) +
    geom_ribbon(data = env_df, aes(x = bin_num, ymin = q25, ymax = q75), fill = "#BDBDBD", alpha = 0.55) +
    geom_line(data = core_df, aes(x = bin_num, y = z, color = gene), linewidth = 0.88) +
    scale_color_manual(values = c(Slc25a38 = PAL_SEMANTIC$slc, Stat6 = PAL_SEMANTIC$stat6), name = NULL) +
    annotate("text", x = 1.5, y = max(core_df$z) + 0.55, label = r_txt, hjust = 0, size = 2.15, fontface = "bold", color = PAL_SEMANTIC$ink) +
    scale_x_continuous(breaks = c(1, 20, 40), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(min(core_df$z) - 0.35, max(core_df$z) + 0.85)) +
    labs(title = title_txt, x = NULL, y = "Z-score") +
    theme_cns(base_size = 7.6) +
    theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      plot.title = element_text(size = 7.5, margin = margin(l = 12, b = 2)),
      legend.position = c(0.76, 0.90), legend.direction = "horizontal",
      legend.text = element_text(face = "italic", size = 6.2),
      legend.key.width = unit(9, "pt"),
      plot.margin = margin(4, 3, 1, 5)
    )

  # 40-bin heatmap (dual core + shared key genes)
  hm_genes <- c("Slc25a38", "Stat6", shared_genes)
  hm_df <- bind_rows(slc_df, st6_df) %>%
    distinct(gene, .keep_all = TRUE) %>%
    filter(gene %in% hm_genes) %>%
    select(gene, all_of(bin_cols)) %>%
    pivot_longer(-gene, names_to = "bin", values_to = "z") %>%
    mutate(
      bin_num = as.integer(sub("bin_", "", bin)),
      z_cap   = pmax(-2.2, pmin(2.2, z)),
      gene    = factor(gene, levels = rev(hm_genes))
    )

  p_hm <- ggplot(hm_df, aes(x = bin_num, y = gene, fill = z_cap)) +
    geom_tile() +
    scale_fill_gradientn(colors = PAL_HEATMAP_DIV, limits = c(-2.2, 2.2), name = "Z") +
    scale_x_continuous(breaks = c(1, 10, 20, 30, 40), expand = c(0, 0)) +
    labs(x = "Pseudotime bins (1 → 40)", y = NULL) +
    theme_cns(base_size = 7.6) +
    theme(
      axis.text.y = element_text(face = "italic", size = 6.6),
      legend.position = "bottom",
      legend.key.width = unit(16, "pt"),
      legend.key.height = unit(4.5, "pt"),
      legend.margin = margin(t = -3),
      plot.margin = margin(1, 3, 4, 5)
    )

  # Right ClusterGVis GO BP bar track (clean 2-line wrapped y-axis labels, zero overflow!)
  go_sub <- go_df %>%
    filter(group == cluster_id) %>%
    slice_head(n = 5) %>%
    mutate(
      nlp = -log10(pvalue),
      desc = Description %>%
        str_replace("vesicle-mediated transport in synapse", "synaptic vesicle transport") %>%
        str_replace("establishment of organelle localization", "organelle localization") %>%
        str_replace("cytoskeleton-dependent intracellular transport", "cytoskeleton transport") %>%
        str_replace("transport along microtubule", "microtubule transport") %>%
        str_wrap(width = 16),
      desc = factor(desc, levels = rev(desc))
    )

  p_go <- ggplot(go_sub, aes(x = nlp, y = desc)) +
    geom_col(fill = PAL_SEMANTIC$stat6, width = 0.54, alpha = 0.88) +
    geom_text(aes(label = sprintf("%.0f", nlp)), hjust = -0.18, size = 1.95, fontface = "bold", color = PAL_SEMANTIC$ink) +
    scale_x_continuous(limits = c(0, max(go_sub$nlp) * 1.28), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = paste0(cluster_id, " GO BP"), x = expression(-log[10](italic(P))), y = NULL) +
    theme_cns(base_size = 7.4) +
    theme(
      axis.text.y = element_text(size = 5.8, lineheight = 0.92),
      plot.title = element_text(size = 7.3),
      plot.margin = margin(4, 8, 4, 2)
    )

  left_col <- (p_top / p_hm) + plot_layout(heights = c(1.0, 1.55))
  wrap_elements(full = (left_col | p_go) + plot_layout(widths = c(1.75, 1.25)))
}

# Compute exact bin-by-bin SPEARMAN rho (matching ClusterGVis_dual_core_cotrend_stats & manuscript!)
np_v_slc <- as.numeric(np_slc[np_slc$gene == "Slc25a38", bin_cols])
np_v_st6 <- as.numeric(np_st6[np_st6$gene == "Stat6", bin_cols])
sn_v_slc <- as.numeric(sn_slc[sn_slc$gene == "Slc25a38", bin_cols])
sn_v_st6 <- as.numeric(sn_st6[sn_st6$gene == "Stat6", bin_cols])

r_np <- cor(np_v_slc, np_v_st6, method = "spearman")
r_sn <- cor(sn_v_slc, sn_v_st6, method = "spearman")

# Shared NP & Sensory genes directly computed from Top50 tables
shared_np_all <- intersect(np_slc$gene, np_st6$gene)
shared_sn_all <- intersect(sn_slc$gene, sn_st6$gene)

np_show <- intersect(c("Atp5b", "Cox6a1", "Mtch1", "Arf5", "Rabac1", "Mgat4b", "Vamp2", "Ndufb9"),
                     union(np_slc$gene, np_st6$gene))[1:6]
sn_show <- intersect(c("Avil", "Cyb5b", "Rab7", "Ap3d1", "Gnb1", "Rab6b", "Vamp2", "Atp6v0c"),
                     union(sn_slc$gene, sn_st6$gene))[1:6]

# ==============================================================================
# Panel A & B: Authentic ClusterGVis NP (C1) & Sensory (C3) 3-Track Blocks
# ==============================================================================
pA <- build_clustergvis_block(
  np_slc, np_st6, np_go, "C1", np_show,
  sprintf("NP ClusterGVis C1 (%d/50 shared)", length(shared_np_all)),
  sprintf("Spearman ρ = %.3f", r_np)
)

pB <- build_clustergvis_block(
  sn_slc, sn_st6, sn_go, "C3", sn_show,
  sprintf("Sensory ClusterGVis C3 (%d/50 shared)", length(shared_sn_all)),
  sprintf("Spearman ρ = %.3f", r_sn)
)

# ==============================================================================
# Panel C: Direct 40-Bin Dual-Core Synchronization Scatter (NP & Sensory)
# ==============================================================================
sync_df <- bind_rows(
  tibble(scope = sprintf("NP C1 (Spearman ρ = %.3f)", r_np),      bin = 1:40, Slc25a38 = np_v_slc, Stat6 = np_v_st6),
  tibble(scope = sprintf("Sensory C3 (Spearman ρ = %.3f)", r_sn), bin = 1:40, Slc25a38 = sn_v_slc, Stat6 = sn_v_st6)
) %>%
  mutate(scope = factor(scope, levels = unique(scope)))

pC <- ggplot(sync_df, aes(x = Slc25a38, y = Stat6, color = bin)) +
  geom_smooth(method = "lm", se = TRUE, color = PAL_SEMANTIC$ink, fill = "#E5E7EB", linewidth = 0.6, alpha = 0.5) +
  geom_point(size = 1.7, alpha = 0.92) +
  facet_wrap(~ scope, nrow = 1, scales = "free") +
  scale_color_gradientn(colors = PAL_VIRIDIS, breaks = c(1, 20, 40), name = "Bin") +
  labs(title = "Bin-wise dual-core co-trend synchronization",
       x = expression(italic(Slc25a38) ~ "Z-score"), y = expression(italic(Stat6) ~ "Z-score")) +
  theme_cns(base_size = 7.6) +
  theme(
    strip.text = element_text(size = 7.0, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(18, "pt"),
    legend.key.height = unit(4.5, "pt"),
    legend.margin = margin(t = -3)
  )

# ==============================================================================
# Panel D: Shared Co-Trend Partner Concordance (1:1 Mouse-Human Orthologs)
# ==============================================================================
sh_df <- ct_stats %>%
  filter(scope == "sensory", marker_anchor %in% c("Slc25a38", "Stat6")) %>%
  select(marker_anchor, gene_mouse, gene_human, cor_to_marker) %>%
  distinct() %>%
  pivot_wider(names_from = marker_anchor, values_from = cor_to_marker) %>%
  filter(!is.na(Slc25a38) & !is.na(Stat6) & !(gene_mouse %in% c("Slc25a38", "Stat6"))) %>%
  mutate(
    mean_r = (Slc25a38 + Stat6) / 2,
    is_key = gene_mouse %in% c("Avil", "Cyb5b", "Rab7", "Ap3d1", "Gnb1", "Atp5b", "Cox6a1", "Mtch1"),
    lbl    = ifelse(is_key | rank(-mean_r) <= 8, paste0(gene_mouse, " (", gene_human, ")"), "")
  )

pD <- ggplot(sh_df, aes(x = Slc25a38, y = Stat6)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = PAL_SEMANTIC$neutral, linewidth = 0.4) +
  geom_point(aes(fill = is_key), shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.35, size = 2.3) +
  geom_text_repel(aes(label = lbl), size = 1.95, fontface = "italic", max.overlaps = 16,
                  box.padding = 0.22, min.segment.length = 0.1, segment.size = 0.22) +
  scale_fill_manual(values = c("TRUE" = PAL_SEMANTIC$slc, "FALSE" = PAL_SEMANTIC$stat6),
                    labels = c("TRUE" = "Mito / Golgi-ER highlight", "FALSE" = "Shared Top-50 ortholog"), name = NULL) +
  labs(title = sprintf("Sensory C3 shared partners (%d partners + 2 anchors = 30/50)", nrow(sh_df)),
       x = expression("Spearman " * rho * " to " * italic(Slc25a38)),
       y = expression("Spearman " * rho * " to " * italic(Stat6))) +
  theme_cns(base_size = 7.6) +
  theme(legend.position = "bottom", legend.margin = margin(t = -3), legend.text = element_text(size = 6.2))

# ==============================================================================
# Panel E: In Vivo Cross-Species TG Immunofluorescence Layout (PENDING — NO FAKE IMAGES)
# ==============================================================================
ihc_grid <- expand.grid(
  channel = factor(c("DAPI (Nuclei)", "NeuN (Neurons)", "SLC25A38", "Merge"),
                   levels = c("DAPI (Nuclei)", "NeuN (Neurons)", "SLC25A38", "Merge")),
  species = factor(c("Rhesus macaque TG\n(Macaca mulatta)", "Mouse TG\n(Mus musculus)"),
                   levels = c("Rhesus macaque TG\n(Macaca mulatta)", "Mouse TG\n(Mus musculus)"))
) %>%
  mutate(
    ch_col = recode(as.character(channel),
      `DAPI (Nuclei)`  = "#1D4ED8",
      `NeuN (Neurons)` = "#15803D",
      `SLC25A38`       = "#DC2626",
      `Merge`          = "#B45309"
    ),
    scale_bar = ifelse(grepl("Mouse", species), "50 μm", "100 μm")
  )

pE <- ggplot(ihc_grid, aes(x = channel, y = species)) +
  geom_tile(fill = "#F8FAFC", color = "#94A3B8", linetype = "dashed", linewidth = 0.55, width = 0.92, height = 0.86) +
  geom_point(aes(color = ch_col), shape = 15, size = 2.4, position = position_nudge(y = 0.24)) +
  geom_text(aes(label = paste0("[Pending confocal TIFF]\n", channel, "\nScale: ", scale_bar)),
            size = 2.0, color = "#64748B", lineheight = 1.05, vjust = 0.65) +
  scale_color_identity() +
  labs(title = "In vivo cross-species TG immunofluorescence (Mouse & Rhesus macaque — awaiting wet-lab TIFFs)",
       subtitle = "Planned protocol: DAPI / NeuN / anti-SLC25A38 triple staining (n = 3 animals/species; zero borrowed/fabricated images)",
       x = NULL, y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(size = 6.9, face = "bold", color = PAL_SEMANTIC$ink),
    axis.text.y = element_text(size = 6.8, face = "bold", color = PAL_SEMANTIC$ink),
    plot.subtitle = element_text(size = 6.3, color = "#B91C1C")
  )

# ==============================================================================
# Panel F: Quantitative NeuN+ SLC25A38+ Co-Localization Axis (PENDING — ZERO FAKE NUMBERS)
# ==============================================================================
quant_ph <- tibble(
  species = factor(c("Mouse TG\n(n = 3)", "Macaque TG\n(n = 3)"),
                   levels = c("Mouse TG\n(n = 3)", "Macaque TG\n(n = 3)"))
)
pF <- ggplot(quant_ph, aes(x = species, y = 0)) +
  geom_blank() +
  annotate("rect", xmin = 0.55, xmax = 2.45, ymin = 20, ymax = 82,
           fill = "#F8FAFC", color = "#94A3B8", linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = 1.5, y = 51,
           label = "Quantitative count pending\n\n% NeuN+ SLC25A38+\ndouble-positive neurons\n(Mean ± SD, n = 3/species;\nMann–Whitney U test)\n\n[No simulated values]",
           size = 2.15, color = "#475569", lineheight = 1.1) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(title = "TG neuronal co-localization", x = NULL, y = "% NeuN+ neurons expressing SLC25A38") +
  theme_cns(base_size = 7.6)

# ==============================================================================
# Assemble Master Figure 7 (Flat patchwork design for crisp A–F tags)
# ==============================================================================
design7 <- "
AAAAAABBBBBB
CCCCCCDDDDDD
EEEEEEEEFFFF
"
fig7 <- finalize_cns_fig(
  wrap_plots(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF,
             design = design7, heights = c(1.25, 0.92, 0.92)),
  tag_levels = "A"
)

save_cns_fig(fig7, file.path(out_dir, "Figure7_ClusterGVis_InVivoTG"), width_mm = 248, height_mm = 248, dpi = 300)
