#!/usr/bin/env Rscript
# ==============================================================================
# Figure 6 — Trigeminal Ganglion Perturbation, Conserved Network, CellChat & Visium
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + Paired + YlOrRd + viridis)
# Packages     : ggplot2 + patchwork + ggraph + tidygraph + igraph + ggrepel
# Data Sources : 100% locked tables in results_tables/Fig6/ & plot/data/Fig6/
#                * Mouse TG DE: 4 padj<0.05 hits all in IS vs Naive; CSD = 0
#                * NP modules: OXPHOS drops in IS & CSD; Heme IS-only; Inflam. null
#                * Visium: normal mouse brain anatomical reference (no human GBM)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggraph)
  library(tidygraph)
  library(igraph)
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

res_dir <- file.path(repo_root, "results_tables/Fig6")
dat_dir <- file.path(repo_root, "plot/data/Fig6")
out_dir <- file.path(repo_root, "plot/Fig6")

# Load locked real data
tg_de    <- read.csv(file.path(res_dir, "Fig6B_author_STAT6_SLC.csv"), stringsAsFactors = FALSE)
np_mod   <- read.csv(file.path(res_dir, "Fig6C3_NP_module_contrasts.csv"), stringsAsFactors = FALSE)
np_inf   <- read.csv(file.path(res_dir, "Fig6C3_NP_inflammation_contrast.csv"), stringsAsFactors = FALSE)
edges_df <- read.csv(file.path(dat_dir, "Fig6C2_edges.csv"), stringsAsFactors = FALSE)
# Safeguard against unquoted comma inside Reactome term "Rho GTPases, Miro GTPases"
enr_lines <- readLines(file.path(dat_dir, "Fig6C3_enrichr_plotted.csv"), warn = FALSE)
enr_lines <- gsub("Rho GTPases, Miro GTPases", "Rho GTPases / Miro GTPases", enr_lines, fixed = TRUE)
enr_df    <- read.csv(text = paste(enr_lines, collapse = "\n"), stringsAsFactors = FALSE) %>%
  mutate(
    Odds.Ratio    = as.numeric(Odds.Ratio),
    neglog10_padj = as.numeric(neglog10_padj)
  )
cc_df    <- read.csv(file.path(dat_dir, "Fig6D_CellChat_mouse_pathway_summary.csv"), stringsAsFactors = FALSE)
sp_spots <- fread(file.path(dat_dir, "Sagittal_Posterior_spagcn_domains.csv"), data.table = FALSE)
sp_dom   <- read.csv(file.path(res_dir, "domain_annotations_posterior.csv"), stringsAsFactors = FALSE)

# ==============================================================================
# Panel A: Mouse TG Sensory Neuron Butterfly DE Plot (IS left vs CSD right)
# ==============================================================================
sens_types <- c("cLTMR", "NF1", "NP", "PEP", "TRPM8", "NF2", "SST")
bf_df <- tg_de %>%
  filter(subtype %in% sens_types) %>%
  mutate(
    val = ifelse(contrast == "IS vs Naive", log2FC, -log2FC),
    sig = ifelse(padj < 0.05, "*", ifelse(pval < 0.01, "·", "")),
    subtype = factor(subtype, levels = rev(sens_types)),
    grp_dod = paste(contrast, gene_human)
  )

pA <- ggplot(bf_df, aes(x = val, y = subtype, color = gene_human, group = grp_dod)) +
  geom_vline(xintercept = 0, color = PAL_SEMANTIC$ink, linewidth = 0.5) +
  geom_linerange(aes(xmin = pmin(0, val), xmax = pmax(0, val)),
                 position = position_dodge(width = 0.54), linewidth = 0.72, alpha = 0.85) +
  geom_point(aes(shape = contrast), position = position_dodge(width = 0.54), size = 2.1) +
  geom_text(aes(label = sig, x = val + ifelse(val < 0, -0.09, 0.09)),
            position = position_dodge(width = 0.54), size = 3.0, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = -0.66, y = 7.65, label = "← IS (4 padj<0.05)", size = 2.0, fontface = "bold", color = PAL_SEMANTIC$slc) +
  annotate("text", x =  0.66, y = 7.65, label = "CSD (0 FDR) →", size = 2.0, fontface = "bold", color = PAL_SEMANTIC$stat6) +
  scale_color_manual(values = c(SLC25A38 = PAL_SEMANTIC$slc, STAT6 = PAL_SEMANTIC$stat6), name = NULL) +
  scale_shape_manual(values = c("IS vs Naive" = 16, "CSD vs Naive" = 17), guide = "none") +
  scale_x_continuous(limits = c(-1.25, 1.25), labels = function(x) sprintf("%.1f", abs(x))) +
  scale_y_discrete(expand = expansion(add = c(0.55, 1.1))) +
  labs(title = "Mouse TG sensory DE: IS vs. CSD", x = expression("|" * log[2] * "FC| (* padj<0.05, · P<0.01)"), y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(legend.position = "bottom", legend.margin = margin(t = -3), legend.text = element_text(face = "italic"))

# ==============================================================================
# Panel B: Mouse TG NP Metabolic vs. Inflammatory Module Shifts
# ==============================================================================
inf_row <- tibble(
  module = "Inflammation (NP)",
  delta_IS  = np_inf$mean_IS - np_inf$mean_Naive,
  delta_CSD = np_inf$mean_CSD - np_inf$mean_Naive,
  padj_NvIS = np_inf$p_NvIS,
  padj_NvCSD = np_inf$p_NvCSD
)
mod_all <- np_mod %>%
  transmute(
    module = recode(module,
      OXPHOS = "OXPHOS",
      Heme_iron = "Heme / iron",
      Heme_iron_excl_Slc = "Heme (excl. Slc)",
      Lactate_citrate = "Lactate / citrate",
      Glycolysis = "Glycolysis",
      BCAA = "BCAA metabolism"
    ),
    delta_IS, delta_CSD, padj_NvIS, padj_NvCSD
  ) %>%
  bind_rows(inf_row)

mod_ord <- c("OXPHOS", "Heme / iron", "Heme (excl. Slc)", "Lactate / citrate", "Glycolysis", "BCAA metabolism", "Inflammation (NP)")
mod_long <- mod_all %>%
  pivot_longer(c(delta_IS, delta_CSD), names_to = "cmp", values_to = "delta") %>%
  mutate(
    p_use = ifelse(cmp == "delta_IS", padj_NvIS, padj_NvCSD),
    cmp_lbl = ifelse(cmp == "delta_IS", "IS vs Naive", "CSD vs Naive"),
    cmp_lbl = factor(cmp_lbl, levels = c("IS vs Naive", "CSD vs Naive")),
    module = factor(module, levels = rev(mod_ord)),
    sig_lbl = case_when(
      module == "Inflammation (NP)" ~ sprintf("P=%.2f", p_use),
      p_use < 0.005 ~ "**",
      p_use < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

pB <- ggplot(mod_long, aes(x = delta, y = module, fill = cmp_lbl)) +
  geom_vline(xintercept = 0, color = PAL_SEMANTIC$ink, linewidth = 0.45) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(
    aes(label = sig_lbl, hjust = ifelse(delta < 0, 1.15, -0.15)),
    position = position_dodge(width = 0.72), size = 2.0, fontface = "bold", color = PAL_SEMANTIC$ink
  ) +
  scale_fill_manual(values = c("IS vs Naive" = PAL_SEMANTIC$slc, "CSD vs Naive" = PAL_SEMANTIC$stat6), name = NULL) +
  scale_x_continuous(limits = c(-0.44, 0.14), breaks = c(-0.4, -0.2, 0.0, 0.1)) +
  labs(title = "NP neuron metabolic vs. inflam. modules",
       subtitle = "OXPHOS drops in IS & CSD; Heme IS-only; Inflam. null",
       x = "Δ module score vs. Naive", y = NULL) +
  theme_cns(base_size = 7.8) +
  theme(
    axis.text.y = element_text(size = 6.7),
    plot.subtitle = element_text(size = 6.3),
    legend.position = "bottom",
    legend.margin = margin(t = -3)
  )

# ==============================================================================
# Panel C: Authentic ggraph + tidygraph Human-Mouse TG Co-Expression Network
# ==============================================================================
# Keep top 12 neighbors per hub plus ALL conserved edges cleanly
ed_sub <- edges_df %>%
  group_by(source) %>%
  arrange(desc(conserved == "True"), desc(pearson_r)) %>%
  slice_head(n = 12) %>%
  ungroup() %>%
  mutate(is_cons = conserved == "True")

nd_names <- unique(c(ed_sub$source, ed_sub$target))
nd_df <- tibble(name = nd_names) %>%
  mutate(
    node_type = case_when(
      name == "SLC25A38" ~ "SLC25A38 hub",
      name == "STAT6"    ~ "STAT6 hub",
      name %in% ed_sub$target[ed_sub$is_cons] ~ "Conserved (Human+Mouse)",
      TRUE ~ "TG neuron neighbor"
    ),
    node_type = factor(node_type, levels = c("SLC25A38 hub", "STAT6 hub", "Conserved (Human+Mouse)", "TG neuron neighbor")),
    is_hub = name %in% c("SLC25A38", "STAT6", "RAB6B", "GNB1")
  )

tg_net <- tidygraph::tbl_graph(nodes = nd_df, edges = ed_sub %>% select(from = source, to = target, pearson_r, is_cons), directed = FALSE)

set.seed(42)
pC <- ggraph(tg_net, layout = "stress") +
  geom_edge_link(aes(color = is_cons, width = pearson_r, alpha = is_cons)) +
  scale_edge_color_manual(values = c("TRUE" = PAL_SEMANTIC$purple, "FALSE" = "#CBD5E1"), guide = "none") +
  scale_edge_width(range = c(0.45, 1.35), guide = "none") +
  scale_edge_alpha_manual(values = c("TRUE" = 0.95, "FALSE" = 0.72), guide = "none") +
  geom_node_point(aes(fill = node_type, size = node_type), shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.4) +
  geom_node_text(
    aes(label = name, fontface = ifelse(is_hub, "bold.italic", "italic")),
    size = 1.95, repel = TRUE, max.overlaps = 35, box.padding = 0.28, point.padding = 0.18,
    segment.size = 0.2, segment.color = "#9CA3AF", color = PAL_SEMANTIC$ink, show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "SLC25A38 hub"            = PAL_SEMANTIC$slc,
      "STAT6 hub"               = PAL_SEMANTIC$stat6,
      "Conserved (Human+Mouse)" = PAL_SEMANTIC$purple,
      "TG neuron neighbor"      = "#E5E7EB"
    ), name = NULL
  ) +
  scale_size_manual(
    values = c("SLC25A38 hub" = 5.0, "STAT6 hub" = 5.0, "Conserved (Human+Mouse)" = 3.6, "TG neuron neighbor" = 2.3),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = 0.16)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(title = "TG neuron co-expression (ggraph)",
       subtitle = "Conserved SLC25A38 partner: RAB6B (r=0.65)") +
  theme_void(base_size = 7.8) +
  theme(
    plot.title    = element_text(size = 8.0, face = "bold", color = PAL_SEMANTIC$ink, margin = margin(b = 1)),
    plot.subtitle = element_text(size = 6.3, color = "#4B5563", margin = margin(b = 2)),
    legend.position = "bottom",
    legend.key.size = unit(6.5, "pt"),
    legend.text = element_text(size = 6.0),
    plot.margin = margin(4, 4, 4, 4)
  ) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 3.0)))

# ==============================================================================
# Panel D: enrichplot-Style Cross-Species Pathway DotPlot (Human vs Mouse TG)
# ==============================================================================
enr_plt <- enr_df %>%
  filter(conserved == TRUE | conserved == "TRUE") %>%
  mutate(
    term_clean = Term_short %>%
      str_replace("Signaling By Rho GTPases.*", "Rho / Miro GTPase signal.") %>%
      str_replace("COPI-independent Golgi-to-ER Retrograde Traffic", "COPI-indep. Golgi-to-ER") %>%
      str_replace("Intra-Golgi And Retrograde Golgi-to-ER Traffic", "Intra-Golgi & Retrograde ER") %>%
      str_replace("Thrombin Signaling Thru Proteinase Activated Receptors.*", "PAR thrombin signaling") %>%
      str_replace("MHC Class II Antigen Presentation", "MHC-II antigen pres.") %>%
      str_replace("Integration Of Energy Metabolism", "Energy metab. integration"),
    seed_s  = ifelse(seed == "SLC25A38", "SLC", "STAT6"),
    col_grp = paste0(seed_s, "\n(", str_to_title(species), ")"),
    col_grp = factor(col_grp, levels = c("SLC\n(Human)", "SLC\n(Mouse)", "STAT6\n(Human)", "STAT6\n(Mouse)")),
    or_cap = pmin(Odds.Ratio, 35)
  )

term_ord_d <- enr_plt %>%
  group_by(term_clean) %>%
  summarise(mx = max(neglog10_padj), is_slc = any(seed == "SLC25A38"), .groups = "drop") %>%
  arrange(desc(is_slc), desc(mx)) %>%
  pull(term_clean)
enr_plt <- enr_plt %>% mutate(term_clean = factor(term_clean, levels = rev(term_ord_d)))

pD <- ggplot(enr_plt, aes(x = col_grp, y = term_clean)) +
  geom_point(aes(size = or_cap, fill = neglog10_padj), shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.3) +
  scale_fill_gradientn(colors = RColorBrewer::brewer.pal(9, "YlOrRd"), name = expression(-log[10](padj))) +
  scale_size_continuous(range = c(2.0, 5.2), breaks = c(5, 15, 30), name = "Odds ratio") +
  labs(title = "Conserved TG pathway enrichment (Reactome)", x = NULL, y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(
    axis.text.y = element_text(size = 6.3),
    axis.text.x = element_text(size = 6.4, face = "bold"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.key.width = unit(12, "pt"),
    legend.key.height = unit(5, "pt"),
    legend.margin = margin(t = -3),
    legend.text = element_text(size = 6.0),
    legend.title = element_text(size = 6.3, face = "bold")
  ) +
  guides(size = guide_legend(nrow = 1))

# ==============================================================================
# Panel E: Authentic CellChat Multi-Condition Pathway Matrix (Naive / IS / CSD)
# ==============================================================================
top_cc_paths <- cc_df %>%
  group_by(pathway_name) %>%
  summarise(tot = sum(max_prob), n_g = n_distinct(group), .groups = "drop") %>%
  filter(n_g >= 2) %>%
  arrange(desc(tot)) %>%
  slice_head(n = 12) %>%
  pull(pathway_name)

cc_plt <- cc_df %>%
  filter(pathway_name %in% top_cc_paths) %>%
  mutate(
    group = factor(group, levels = c("Naive", "IS", "CSD")),
    pathway_name = factor(pathway_name, levels = rev(top_cc_paths))
  )

pE <- ggplot(cc_plt, aes(x = group, y = pathway_name)) +
  geom_point(aes(size = n_lr, fill = max_prob), shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.3) +
  scale_fill_gradientn(colors = PAL_VIRIDIS, name = "Max prob.") +
  scale_size_continuous(range = c(1.6, 4.6), breaks = c(50, 150, 300), name = "L–R") +
  labs(title = "CellChat mouse TG", subtitle = "Top 12 pathways", x = NULL, y = NULL) +
  theme_cns(base_size = 7.6) +
  theme(
    axis.text.y = element_text(size = 6.5, face = "bold"),
    axis.text.x = element_text(size = 6.8, face = "bold"),
    plot.subtitle = element_text(size = 6.3),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.width = unit(14, "pt"),
    legend.key.height = unit(4.5, "pt"),
    legend.margin = margin(t = -3),
    legend.spacing.y = unit(1, "pt"),
    legend.text = element_text(size = 6.0),
    legend.title = element_text(size = 6.2, face = "bold")
  ) +
  guides(size = guide_legend(nrow = 1))

# ==============================================================================
# Panel F: Mouse Brain Sagittal Posterior Visium (12 SpaGCN Domains) + Quadrant
# ==============================================================================
dom_cols <- setNames(RColorBrewer::brewer.pal(12, "Paired"), as.character(0:11))
sp_spots <- sp_spots %>% mutate(dom_f = factor(as.character(spagcn_domain), levels = as.character(0:11)))

# Centroids for key annotated domains (D9 Thalamus, D1 Meningeal, D7 Hypothal.)
dom_cent <- sp_spots %>%
  filter(spagcn_domain %in% c(9, 1, 7)) %>%
  group_by(spagcn_domain) %>%
  summarise(cx = median(x_img), cy = median(-y_img), .groups = "drop") %>%
  mutate(lbl = recode(as.character(spagcn_domain),
                      `9` = "D9: Thalamus\n(Stat6 1.54×)",
                      `1` = "D1: Meningeal\n(Stat6 1.31×)",
                      `7` = "D7: Hypothal.\n(Slc 1.15×)"))

pF_map <- ggplot(sp_spots, aes(x = x_img, y = -y_img, color = dom_f)) +
  geom_point(size = 0.55, stroke = 0, alpha = 0.92) +
  geom_label_repel(
    data = dom_cent, aes(x = cx, y = cy, label = lbl),
    inherit.aes = FALSE, size = 1.9, fontface = "bold", color = PAL_SEMANTIC$ink,
    fill = alpha("#FFFFFF", 0.86), label.size = 0.2, box.padding = 0.25,
    min.segment.length = 0, segment.size = 0.25, segment.color = PAL_SEMANTIC$ink
  ) +
  scale_color_manual(values = dom_cols, guide = "none") +
  coord_fixed() +
  labs(title = "Posterior Visium (12 dom.)",
       subtitle = "Normal brain ref. (3,355 spots)") +
  theme_void(base_size = 7.6) +
  theme(
    plot.title    = element_text(size = 7.4, face = "bold", color = PAL_SEMANTIC$ink, margin = margin(l = 12, b = 1)),
    plot.subtitle = element_text(size = 6.0, color = "#4B5563", margin = margin(l = 12, b = 2)),
    plot.margin   = margin(4, 6, 4, 2)
  )

sp_q <- sp_dom %>%
  mutate(
    lbl = case_when(
      domain == 9  ~ "D9: Thalamus",
      domain == 1  ~ "D1: Meningeal",
      domain == 7  ~ "D7: Hypothal.",
      domain == 10 ~ "D10: CA hippo.",
      domain == 6  ~ "D6: Cereb. gran.",
      TRUE ~ ""
    ),
    pref = case_when(
      domain %in% c(9, 1) ~ "Stat6-enriched",
      domain == 7         ~ "Slc25a38-enriched",
      TRUE                ~ "Other domain"
    )
  )

pF_quad <- ggplot(sp_q, aes(x = Slc25a38_enrich, y = Stat6_enrich, size = n_spots, color = pref)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
  geom_point(alpha = 0.86) +
  geom_text_repel(aes(label = lbl), size = 1.9, max.overlaps = 15, box.padding = 0.25,
                  min.segment.length = 0.1, show.legend = FALSE) +
  scale_color_manual(
    values = c("Stat6-enriched" = PAL_SEMANTIC$stat6, "Slc25a38-enriched" = PAL_SEMANTIC$slc, "Other domain" = PAL_SEMANTIC$neutral),
    name = NULL
  ) +
  scale_size_area(max_size = 4.6, guide = "none") +
  scale_x_continuous(limits = c(0.58, 1.25)) +
  scale_y_continuous(limits = c(0.54, 1.72)) +
  annotate("text", x = 0.60, y = 1.69, label = "ρ = −0.315 (P = 0.32, offset)",
           hjust = 0, vjust = 1, size = 1.95, fontface = "bold", color = "#374151") +
  labs(title = "Enrichment quadrant", subtitle = "GSE147747 −0.15; GSE201610 +0.19",
       x = "Slc25a38 fold-enrich", y = "Stat6 fold-enrich") +
  theme_cns(base_size = 7.6) +
  theme(
    plot.title = element_text(size = 7.4),
    plot.subtitle = element_text(size = 5.8, color = "#4B5563"),
    legend.position = "bottom",
    legend.margin = margin(t = -3),
    legend.text = element_text(size = 5.9),
    plot.margin = margin(4, 4, 4, 6)
  ) +
  guides(color = guide_legend(nrow = 2))

pF <- wrap_elements(full = (pF_map | pF_quad) + plot_layout(widths = c(1.08, 1.0)))

# ==============================================================================
# Assemble Master Figure 6 (Flat patchwork design for crisp A–F tags)
# ==============================================================================
design6 <- "
AAAAABBBBBCCCCC
DDDDDEEEFFFFFFF
"
fig6 <- finalize_cns_fig(
  wrap_plots(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF,
             design = design6, heights = c(1.0, 1.15)),
  tag_levels = "A"
)

save_cns_fig(fig6, file.path(out_dir, "Figure6_TG_Perturbation_Network_Visium"), width_mm = 256, height_mm = 212, dpi = 300)
