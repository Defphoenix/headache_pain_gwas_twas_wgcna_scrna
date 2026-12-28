#!/usr/bin/env Rscript
# ==============================================================================
# Figure 3 — Brain-Cell 4-Method Causal Prioritization & Dual-Core LocusZoom
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + Canonical LocusZoom LD r^2)
# Data Sources : 100% locked tables in results_tables/Fig3/ & plot/data/Fig3/
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
  library(data.table)
  library(grid)
  library(png)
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

res_dir <- file.path(repo_root, "results_tables/Fig3")
dat_dir <- file.path(repo_root, "plot/data/Fig3")
out_dir <- file.path(repo_root, "plot/Fig3")

# Load locked tables
layers   <- fread(file.path(res_dir, "layer_counts.tsv"), data.table = FALSE)
b_genes  <- fread(file.path(res_dir, "bubble_genes.tsv"), data.table = FALSE)
b_long   <- fread(file.path(res_dir, "bubble_long.tsv"), data.table = FALSE)
mr_df    <- fread(file.path(res_dir, "MR_forest.tsv"), data.table = FALSE)
smr_df   <- fread(file.path(res_dir, "SMR_forest.tsv"), data.table = FALSE)
dual_df  <- fread(file.path(res_dir, "dual_core.tsv"), data.table = FALSE)
lmeta    <- fread(file.path(dat_dir, "locus_meta.tsv"), data.table = FALSE)

# Locked Figure 3 harmonious palette (synced with Fig 3A ECharts Sankey)
COL_F3 <- list(
  slc  = "#3B6EB5",   # Protective deep cobalt (SLC25A38)
  st6  = "#7BA6D8",   # Protective sky blue (STAT6)
  prot = "#619C90",   # Other protective / sage teal
  risk = "#C95B5B",   # Risk-increasing soft coral
  val  = "#62356E",   # Strict validation plum
  neu  = "#6888A8",   # Neuronal steel blue
  mute = "#94A3B8"    # Reference / input
)

# ==============================================================================
# Panel A: Apache ECharts 5 JS 3-Stage Causal Routing Sankey + Nature Tables
# ==============================================================================
sankey_embed_png <- file.path(out_dir, "Fig3A_Sankey_embed.png")
if (!file.exists(sankey_embed_png)) {
  sankey_embed_png <- file.path(out_dir, "Fig3A_Sankey_echarts.png")
}
img_a <- png::readPNG(sankey_embed_png)
grob_a <- grid::rasterGrob(img_a, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE)
pA <- wrap_elements(full = grob_a) +
  theme(plot.margin = margin(0, 0, 2, 0))

# ==============================================================================
# Panel C: L0–L6 Brain-Cell Causal Filtering Funnel Bar Chart
# ==============================================================================
fun_df <- layers %>%
  mutate(
    step_lbl = case_when(
      layer == "L0" ~ "L0: 3×13 TWAS",
      layer == "L1" ~ "L1: sc-eQTL usable",
      layer == "L5" ~ "L5: MR P<0.05 (genes9)",
      layer == "L2" ~ "L2: Coloc ≥0.5",
      layer == "L6" ~ "L6: Multi-IV (≥2)",
      layer == "L3" ~ "L3: Strict Coloc ≥0.8",
      layer == "L4" ~ "L4: SuSiE CS"
    ),
    ord = match(layer, c("L0", "L1", "L5", "L2", "L6", "L3", "L4")),
    tier_col = case_when(
      layer %in% c("L3", "L4") ~ "Strict",
      layer %in% c("L5", "L2", "L6") ~ "Causal",
      TRUE ~ "Input"
    )
  ) %>%
  arrange(ord) %>%
  mutate(step_lbl = factor(step_lbl, levels = rev(step_lbl)))

pC_fun <- ggplot(fun_df, aes(x = count, y = step_lbl, fill = tier_col)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = count), hjust = -0.25, size = 2.45, fontface = "bold", color = PAL_SEMANTIC$ink) +
  scale_fill_manual(
    values = c(Input = COL_F3$mute, Causal = COL_F3$slc, Strict = COL_F3$val),
    guide = "none"
  ) +
  scale_x_continuous(limits = c(0, 41), breaks = c(0, 10, 20, 30, 40), expand = c(0, 0)) +
  labs(title = "Causal filtering funnel (L0–L6)", x = "Number of genes", y = NULL) +
  theme_cns(base_size = 7.9) +
  theme(axis.text.y = element_text(size = 6.9),
        plot.title = element_text(margin = margin(l = 10, b = 3)))

# ==============================================================================
# Panel B: Twin Authentic LocusZoom Mirror Plots (SLC25A38 & STAT6, Exc neurons)
# ==============================================================================
build_locuszoom <- function(gene_sym, chr_num, lead_snp, lead_bp, subtitle_txt, half_win_kb = 400, show_ld_legend = TRUE) {
  gwas_d <- fread(file.path(dat_dir, paste0(gene_sym, "_Exc_gwas.tsv")), data.table = FALSE)
  eqtl_d <- fread(file.path(dat_dir, paste0(gene_sym, "_Exc_eqtl.tsv")), data.table = FALSE)
  ld_d   <- fread(file.path(dat_dir, paste0(gene_sym, "_Exc_ld_to_lead.tsv")), data.table = FALSE)

  lo_bp <- lead_bp - half_win_kb * 1000
  hi_bp <- lead_bp + half_win_kb * 1000

  prep_track <- function(df, track_nm) {
    df %>%
      filter(BP >= lo_bp, BP <= hi_bp) %>%
      left_join(ld_d %>% rename(r2_ld = r2), by = c("SNP" = "rsid")) %>%
      mutate(
        r2_use = coalesce(as.numeric(r2), as.numeric(r2_ld)),
        is_ld  = (SNP == lead_snp) | (as.character(is_lead) %in% c("True", "TRUE", "1")),
        ld_bin = case_when(
          is_ld ~ "Lead",
          is.na(r2_use) ~ "NA",
          r2_use >= 0.8 ~ "0.8–1.0",
          r2_use >= 0.6 ~ "0.6–0.8",
          r2_use >= 0.4 ~ "0.4–0.6",
          r2_use >= 0.2 ~ "0.2–0.4",
          TRUE ~ "0.0–0.2"
        ),
        ld_bin = factor(ld_bin, levels = c("NA", "0.0–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1.0", "Lead")),
        bp_mb  = BP / 1e6,
        track  = track_nm
      ) %>%
      arrange(ld_bin)
  }

  g_df <- prep_track(gwas_d, "GWAS")
  e_df <- prep_track(eqtl_d, "eQTL")

  # Thin background NA/low points slightly if >1200 to keep vector SVG compact
  thin_lz <- function(d) {
    hi <- filter(d, nlp >= 2.0 | ld_bin %in% c("0.4–0.6", "0.6–0.8", "0.8–1.0", "Lead"))
    lo <- filter(d, !(nlp >= 2.0 | ld_bin %in% c("0.4–0.6", "0.6–0.8", "0.8–1.0", "Lead")))
    if (nrow(lo) > 600) {
      set.seed(123)
      lo <- lo[sort(sample.int(nrow(lo), 600)), ]
    }
    bind_rows(lo, hi) %>% arrange(ld_bin)
  }
  g_df <- thin_lz(g_df)
  e_df <- thin_lz(e_df)

  lead_g <- filter(g_df, ld_bin == "Lead") %>% slice(1)
  lead_e <- filter(e_df, ld_bin == "Lead") %>% slice(1)

  max_g <- max(g_df$nlp, na.rm = TRUE)
  max_e <- max(e_df$nlp, na.rm = TRUE)

  p_top <- ggplot(g_df, aes(x = bp_mb, y = nlp)) +
    geom_point(data = filter(g_df, ld_bin != "Lead"), aes(fill = ld_bin), shape = 21, color = "#374151", stroke = 0.15, size = 1.45, alpha = 0.9, show.legend = show_ld_legend) +
    geom_point(data = lead_g, fill = PAL_LOCUSZOOM_LD["Lead"], shape = 23, color = PAL_SEMANTIC$ink, stroke = 0.45, size = 2.8, show.legend = FALSE) +
    geom_text_repel(data = lead_g, aes(label = SNP), size = 2.15, fontface = "bold", color = PAL_LOCUSZOOM_LD["Lead"],
                    nudge_x = 0.09, nudge_y = 0.6, segment.size = 0.25, min.segment.length = 0) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = PAL_SEMANTIC$neutral, linewidth = 0.35) +
    scale_fill_manual(values = PAL_LOCUSZOOM_LD, name = expression(LD ~ r^2), drop = FALSE,
                      breaks = c("0.8–1.0", "0.6–0.8", "0.4–0.6", "0.2–0.4", "0.0–0.2", "NA")) +
    scale_x_continuous(limits = c(lo_bp / 1e6, hi_bp / 1e6)) +
    scale_y_continuous(limits = c(0, max_g * 1.24), expand = c(0, 0)) +
    labs(title = paste0(gene_sym, " locus (chr", chr_num, ") — ", subtitle_txt),
         x = NULL, y = expression("GWAS " - log[10](italic(P)))) +
    theme_cns(base_size = 7.8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(size = 7.9, margin = margin(l = 12, b = 2)),
          plot.margin = margin(3, 5, 1, 5))

  p_bot <- ggplot(e_df, aes(x = bp_mb, y = nlp)) +
    geom_point(data = filter(e_df, ld_bin != "Lead"), aes(fill = ld_bin), shape = 21, color = "#374151", stroke = 0.15, size = 1.45, alpha = 0.9, show.legend = FALSE) +
    geom_point(data = lead_e, fill = PAL_LOCUSZOOM_LD["Lead"], shape = 23, color = PAL_SEMANTIC$ink, stroke = 0.45, size = 2.8, show.legend = FALSE) +
    geom_text_repel(data = lead_e, aes(label = SNP), size = 2.15, fontface = "bold", color = PAL_LOCUSZOOM_LD["Lead"],
                    nudge_x = 0.09, nudge_y = 0.6, segment.size = 0.25, min.segment.length = 0) +
    scale_fill_manual(values = PAL_LOCUSZOOM_LD, guide = "none") +
    scale_x_continuous(limits = c(lo_bp / 1e6, hi_bp / 1e6), labels = label_number(accuracy = 0.1)) +
    scale_y_reverse(limits = c(max_e * 1.24, 0), breaks = function(x) { b <- pretty(x, 3); b[b > 0] }, expand = c(0, 0)) +
    labs(x = paste0("Chromosome ", chr_num, " position (Mb)"), y = expression("Exc eQTL " - log[10](italic(P)))) +
    theme_cns(base_size = 7.8) +
    theme(plot.margin = margin(1, 5, 3, 5))

  (p_top / p_bot) + plot_layout(heights = c(1, 1))
}

m_slc <- filter(lmeta, gene == "SLC25A38")
m_st6 <- filter(lmeta, gene == "STAT6")

pC1 <- build_locuszoom("SLC25A38", m_slc$chr, m_slc$lead_SNP, m_slc$lead_bp,
                       sprintf("MIG PP.H4 = %.3f, HEIDI P = %.3f", m_slc$PP.H4.abf, m_slc$HEIDI_p), half_win_kb = 350, show_ld_legend = TRUE)
pC2 <- build_locuszoom("STAT6", m_st6$chr, m_st6$lead_SNP, m_st6$lead_bp,
                       sprintf("MIG PP.H4 = %.3f (MO = 0.902), HEIDI P = %.3f", m_st6$PP.H4.abf, m_st6$HEIDI_p), half_win_kb = 350, show_ld_legend = FALSE)

pC_pair <- (pC1 | pC2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(t = -3),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.8, face = "bold")) &
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 2.8)))
pC <- wrap_elements(full = pC_pair)

# ==============================================================================
# Panel D: Multi-Track Aligned Forest (Brain-Cell MR + SMR + HEIDI P)
# ==============================================================================
mr_ord <- c("SLC25A38", "STAT6", "PHACTR1", "REEP3", "POLR3H", "CFDP1", "BCAR1", "ILRUN")
cell_abbr <- c(
  Excitatory_neurons = "Exc", Inhibitory_neurons = "Inh",
  Oligodendrocytes = "Oligo", OPC = "OPC"
)

mr_p <- mr_df %>%
  mutate(
    gene_f = factor(gene, levels = rev(mr_ord)),
    cell_s = recode(cell, !!!cell_abbr),
    ylbl   = paste0(gene, " (", cell_s, ")"),
    role   = case_when(gene == "SLC25A38" ~ "SLC", gene == "STAT6" ~ "ST6", beta < 0 ~ "Prot", TRUE ~ "Risk")
  )
smr_p <- tibble(gene = mr_ord) %>%
  left_join(smr_df, by = "gene") %>%
  mutate(
    gene_f = factor(gene, levels = rev(mr_ord)),
    role   = case_when(gene == "SLC25A38" ~ "SLC", gene == "STAT6" ~ "ST6", beta < 0 ~ "Prot", TRUE ~ "Risk")
  )

pD_mr <- ggplot(mr_p, aes(x = beta, y = gene_f, color = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_F3$mute, linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.25, linewidth = 0.6) +
  geom_point(size = 2.2) +
  scale_color_manual(values = c(SLC = COL_F3$slc, ST6 = COL_F3$st6, Prot = COL_F3$prot, Risk = COL_F3$risk), guide = "none") +
  scale_x_continuous(breaks = c(-0.25, 0, 0.25)) +
  labs(title = "Aligned brain-cell MR, SMR & HEIDI verification", x = expression("MR " * beta * " (95% CI)"), y = NULL) +
  theme_cns(base_size = 7.9) +
  theme(axis.text.y = element_text(face = "italic", size = 7.0),
        plot.title = element_text(margin = margin(l = 10, b = 3)),
        plot.margin = margin(4, 3, 4, 5))

pD_smr <- ggplot(smr_p, aes(x = beta, y = gene_f, color = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = COL_F3$mute, linewidth = 0.4) +
  geom_errorbar(data = filter(smr_p, !is.na(beta)), aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.25, linewidth = 0.6) +
  geom_point(data = filter(smr_p, !is.na(beta)), size = 2.2, shape = 15) +
  geom_label(data = filter(smr_p, is.na(beta)), aes(x = 0, label = "N/T"), size = 1.95, color = COL_F3$mute, fill = "#FFFFFF", linewidth = 0) +
  scale_color_manual(values = c(SLC = COL_F3$slc, ST6 = COL_F3$st6, Prot = COL_F3$prot, Risk = COL_F3$risk), guide = "none") +
  scale_x_continuous(breaks = c(-0.2, 0, 0.2)) +
  scale_y_discrete(limits = rev(mr_ord), drop = FALSE) +
  labs(title = " ", x = expression("SMR " * beta * " (95% CI)"), y = NULL) +
  theme_cns(base_size = 7.9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 3, 4, 3))

pD_heidi <- ggplot(smr_p, aes(x = p_HEIDI, y = gene_f, fill = role)) +
  geom_col(data = filter(smr_p, !is.na(p_HEIDI)), width = 0.56) +
  geom_vline(xintercept = 0.05, linetype = "dotted", color = COL_F3$val, linewidth = 0.45) +
  geom_text(data = filter(smr_p, !is.na(p_HEIDI)), aes(label = sprintf("%.2f", p_HEIDI)), hjust = -0.14, size = 2.05, color = PAL_SEMANTIC$ink) +
  geom_text(data = filter(smr_p, is.na(p_HEIDI)), aes(x = 0.08, label = "N/T"), hjust = 0, size = 2.05, color = COL_F3$mute) +
  scale_fill_manual(values = c(SLC = COL_F3$slc, ST6 = COL_F3$st6, Prot = COL_F3$prot, Risk = COL_F3$risk), guide = "none") +
  scale_x_continuous(limits = c(0, 0.98), breaks = c(0, 0.4, 0.8), expand = c(0, 0)) +
  scale_y_discrete(limits = rev(mr_ord), drop = FALSE) +
  coord_cartesian(clip = "off") +
  labs(title = " ", x = expression("HEIDI " * italic(P)), y = NULL) +
  theme_cns(base_size = 7.9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 10, 4, 3))

pD <- wrap_elements(full = (pD_mr | pD_smr | pD_heidi) + plot_layout(widths = c(1.5, 1.25, 0.95)))

# ==============================================================================
# Panel E: Subtype Colocalization Profile (MIG / MO / MA) for Dual Core
# ==============================================================================
sub_df <- dual_df %>%
  select(gene, MIG = MIG_PPH4, MO = MO_PPH4, MA = MA_PPH4) %>%
  pivot_longer(-gene, names_to = "subtype", values_to = "pph4") %>%
  mutate(
    subtype = factor(subtype, levels = c("MIG", "MO", "MA")),
    gene    = factor(gene, levels = c("SLC25A38", "STAT6"))
  )

pE <- ggplot(sub_df, aes(x = subtype, y = pph4, fill = gene)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = COL_F3$val, linewidth = 0.45) +
  geom_hline(yintercept = 0.45, linetype = "dotted", color = COL_F3$risk, linewidth = 0.42) +
  geom_col(position = position_dodge(width = 0.68), width = 0.58) +
  geom_text(aes(label = sprintf("%.2f", pph4)), position = position_dodge(width = 0.68),
            vjust = -0.35, size = 2.25, fontface = "bold", color = PAL_SEMANTIC$ink) +
  annotate("text", x = 3.45, y = 0.84, label = "Strict (0.80)", hjust = 1, size = 1.95, color = COL_F3$val) +
  annotate("text", x = 3.45, y = 0.49, label = "Soft (0.45)",   hjust = 1, size = 1.95, color = COL_F3$risk) +
  scale_fill_manual(values = c(SLC25A38 = COL_F3$slc, STAT6 = COL_F3$st6), name = NULL) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  labs(title = "Subtype coloc (Exc)", x = "Phenotype", y = "Coloc PP.H4") +
  theme_cns(base_size = 7.9) +
  theme(legend.position = "bottom", legend.margin = margin(t = -3),
        legend.text = element_text(face = "italic", size = 7.0),
        plot.title = element_text(margin = margin(l = 10, b = 3)))

# ==============================================================================
# Assemble Master Figure 3 (Flat patchwork design for crisp A–E tags)
# ==============================================================================
design3 <- "
AAAAAAAAAAAA
BBBBBBBBBBBB
CCCDDDDDDEEE
"
fig3 <- finalize_cns_fig(
  wrap_plots(A = pA, B = pC, C = pC_fun, D = pD, E = pE,
             design = design3, heights = c(1.36, 1.00, 0.86)),
  tag_levels = "A"
)

save_cns_fig(fig3, file.path(out_dir, "Figure3_BrainCell_Causal_LocusZoom"), width_mm = 242, height_mm = 280, dpi = 300)
