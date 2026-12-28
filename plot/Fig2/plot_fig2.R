#!/usr/bin/env Rscript
# ==============================================================================
# Figure 2 — FinnGen R13 Migraine GWAS, External Validation, & 3×13 TWAS
# Architecture : Layout 1 (Nature Genetics Modular Multi-Track)
# Palette      : Palette P3 (RColorBrewer::Set1 + qqman + YlOrRd + eulerr)
# Data Sources : 100% locked tables in results_tables/Fig2/ & plot/data/Fig2/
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
  library(data.table)
  library(eulerr)
  library(ggplotify)
})

# Source shared CNS Layout 1 + Palette P3 theme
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

res_dir  <- file.path(repo_root, "results_tables/Fig2")
dat_dir  <- file.path(repo_root, "plot/data/Fig2")
out_dir  <- file.path(repo_root, "plot/Fig2")

# ------------------------------------------------------------------------------
# Load real locked tables
# ------------------------------------------------------------------------------
snps_raw <- fread(file.path(dat_dir, "Fig2A_v2_gwas_display_snps.tsv"), data.table = FALSE)
loci_lbl <- fread(file.path(dat_dir, "Fig2A_v2_locus_gene_labels.tsv"), data.table = FALSE)
qq_raw   <- fread(file.path(dat_dir, "Fig2A_v2_qq_points.tsv"), data.table = FALSE)
beta_b   <- fread(file.path(res_dir, "panel_b_aligned.tsv"), data.table = FALSE)
beta_c   <- fread(file.path(res_dir, "panel_c_aligned.tsv"), data.table = FALSE)
beta_d   <- fread(file.path(res_dir, "panel_d_aligned.tsv"), data.table = FALSE)
loci_rep <- fread(file.path(res_dir, "Fig2E_pheno_locus_support_metrics.tsv"), data.table = FALSE)
twas34   <- fread(file.path(res_dir, "MIGRAINE.nbonf2_review_slim.tsv"), data.table = FALSE)
bub_df   <- fread(file.path(dat_dir, "Fig2D_gene_tissue_bubbles.tsv"), data.table = FALSE)
mem_df   <- fread(file.path(dat_dir, "Fig2C_method_membership.tsv"), data.table = FALSE)

# ==============================================================================
# Panel A: FinnGen R13 Migraine GWAS Manhattan Plot (qqman classic palette)
# ==============================================================================
gws_thr <- -log10(5e-8)
sug_thr <- -log10(1e-5)

# Keep 100% of SNPs with nlp >= 4.0; deterministic thinning of dense floor <4.0
set.seed(42)
snps_hi <- snps_raw %>% filter(nlp >= 4.0)
snps_lo <- snps_raw %>% filter(nlp < 4.0)
if (nrow(snps_lo) > 14000) {
  snps_lo <- snps_lo[sort(sample.int(nrow(snps_lo), 14000)), ]
}
snps_plt <- bind_rows(snps_lo, snps_hi) %>%
  mutate(
    chr_col = case_when(
      nlp >= gws_thr ~ "GWS",
      chr_n %% 2 == 1 ~ "Odd",
      TRUE ~ "Even"
    )
  )

chr_axis <- snps_raw %>%
  group_by(chr_n) %>%
  summarise(mid_x = (min(x) + max(x)) / 2, .groups = "drop") %>%
  mutate(lbl = ifelse(chr_n %in% c(1:18, 20, 22), as.character(chr_n), ""))

# Highlight classic/top annotated loci cleanly without clutter
loci_show <- loci_lbl %>%
  filter(!grepl("^AC0|^AC1", gene)) %>%
  mutate(
    is_canonical = gene %in% c("PHACTR1", "LRP1", "FHL5", "PRDM16", "CACNA1A")
  )

pA <- ggplot(snps_plt, aes(x = x, y = nlp, color = chr_col)) +
  geom_point(size = 0.55, alpha = 0.85, stroke = 0) +
  geom_point(data = filter(snps_plt, chr_col == "GWS"), size = 0.85, alpha = 0.95) +
  geom_hline(yintercept = gws_thr, linetype = "dashed", color = PAL_SEMANTIC$slc, linewidth = 0.42) +
  geom_hline(yintercept = sug_thr, linetype = "dotted", color = PAL_SEMANTIC$neutral, linewidth = 0.35) +
  geom_text_repel(
    data = loci_show,
    aes(x = x, y = nlp, label = gene, fontface = ifelse(is_canonical, "bold.italic", "italic")),
    inherit.aes = FALSE,
    size = 2.1, color = PAL_SEMANTIC$ink,
    min.segment.length = 0.05, segment.size = 0.25, segment.color = "#6B7280",
    box.padding = 0.34, point.padding = 0.22, max.overlaps = 25, nudge_y = 0.85
  ) +
  scale_color_manual(
    values = c(Odd = PAL_MANHATTAN[1], Even = PAL_MANHATTAN[2], GWS = PAL_SEMANTIC$slc),
    guide = "none"
  ) +
  scale_x_continuous(breaks = chr_axis$mid_x, labels = chr_axis$lbl, expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(min(snps_plt$nlp) - 0.1, 15.8), breaks = seq(4, 14, 2), expand = c(0, 0)) +
  annotate("text", x = max(snps_raw$x) * 0.99, y = 15.2,
           label = "FinnGen R13 MIG (28,504 cases / 366,556 controls) | 23 GWS loci",
           hjust = 1, size = 2.25, fontface = "bold", color = PAL_SEMANTIC$ink) +
  labs(title = "FinnGen R13 migraine GWAS Manhattan plot", x = "Chromosome", y = expression(-log[10](italic(P)))) +
  theme_cns(base_size = 8.0) +
  theme(axis.text.x = element_text(size = 6.5))

# ==============================================================================
# Panel B: GWAS QQ Plot (real QQ points + analytical 95% CI band)
# ==============================================================================
qq_hi <- qq_raw %>% filter(expected_nlp >= 2.0)
qq_lo <- qq_raw %>% filter(expected_nlp < 2.0)
if (nrow(qq_lo) > 1500) {
  idx <- unique(round(seq(1, nrow(qq_lo), length.out = 1500)))
  qq_lo <- qq_lo[idx, ]
}
qq_plt <- bind_rows(qq_lo, qq_hi) %>% arrange(expected_nlp)

# 95% pointwise CI envelope under null uniform P (N = 100,000 display grid)
n_qq <- nrow(qq_raw)
ci_df <- tibble(
  rank_i = unique(round(10^seq(0, log10(n_qq), length.out = 250))),
  exp_nlp = -log10((rank_i - 0.5) / n_qq),
  lo_nlp  = -log10(qbeta(0.975, rank_i, n_qq - rank_i + 1)),
  hi_nlp  = -log10(qbeta(0.025, rank_i, n_qq - rank_i + 1))
)

pB <- ggplot() +
  geom_ribbon(data = ci_df, aes(x = exp_nlp, ymin = lo_nlp, ymax = hi_nlp), fill = "#E5E7EB", alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = PAL_SEMANTIC$slc, linewidth = 0.45) +
  geom_point(data = qq_plt, aes(x = expected_nlp, y = observed_nlp),
             color = PAL_SEMANTIC$stat6, size = 0.75, alpha = 0.85) +
  annotate("text", x = 0.15, y = max(qq_plt$observed_nlp) * 0.96,
           label = sprintf("Tail enrichment\nMax -log10(P) = %.2f\n23 GWS loci", max(qq_plt$observed_nlp)),
           hjust = 0, vjust = 1, size = 2.15, color = PAL_SEMANTIC$ink) +
  scale_x_continuous(limits = c(0, max(qq_plt$expected_nlp) * 1.03), expand = c(0.02, 0)) +
  scale_y_continuous(limits = c(0, max(qq_plt$observed_nlp) * 1.06), expand = c(0.02, 0)) +
  labs(title = "GWAS QQ calibration", x = expression("Expected " - log[10](italic(P))), y = expression("Observed " - log[10](italic(P)))) +
  theme_cns(base_size = 8.0)

# ==============================================================================
# Panel C: 3-Panel Beta-Beta Concordance (Pearson r directly from aligned tables)
# ==============================================================================
mk_beta <- function(df, lbl) {
  r_val <- cor(df$beta_x, df$beta_y, method = "pearson")
  fit   <- lm(beta_y ~ beta_x, data = df)
  df %>% mutate(
    panel = lbl,
    stat_txt = sprintf("Pearson r = %.3f\nslope = %.2f (n = %d)", r_val, coef(fit)[2], nrow(df))
  )
}
beta_all <- bind_rows(
  mk_beta(beta_b, "MIG vs. Hautakangas 2022"),
  mk_beta(beta_c, "MIG vs. Gormley 2016"),
  mk_beta(beta_d, "FinnGen MIG vs. MA")
) %>%
  mutate(
    panel = factor(panel, levels = c("MIG vs. Hautakangas 2022", "MIG vs. Gormley 2016", "FinnGen MIG vs. MA")),
    align_lbl = ifelse(align_status == "flip", "Allele flipped", "Same EA")
  )
beta_stats <- beta_all %>%
  group_by(panel, stat_txt) %>%
  summarise(
    tx = min(beta_x) + 0.03 * diff(range(beta_x)),
    ty = max(beta_y) - 0.02 * diff(range(beta_y)),
    .groups = "drop"
  )

pC <- ggplot(beta_all, aes(x = beta_x, y = beta_y)) +
  geom_hline(yintercept = 0, color = "#E5E7EB", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#E5E7EB", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = PAL_SEMANTIC$neutral, linewidth = 0.42) +
  geom_smooth(method = "lm", se = TRUE, color = PAL_SEMANTIC$ink, fill = "#CBD5E1", alpha = 0.35, linewidth = 0.55) +
  geom_point(aes(color = align_lbl), size = 1.25, alpha = 0.85) +
  geom_text(data = beta_stats, aes(x = tx, y = ty, label = stat_txt),
            hjust = 0, vjust = 1, size = 2.05, fontface = "bold", color = PAL_SEMANTIC$ink, inherit.aes = FALSE) +
  facet_wrap(~ panel, nrow = 1, scales = "free") +
  scale_color_manual(values = c("Same EA" = PAL_SEMANTIC$stat6, "Allele flipped" = PAL_SEMANTIC$orange), name = NULL) +
  labs(title = "External & cross-subtype SNP effect-size alignment (Pearson r)",
       x = expression("FinnGen R13 MIG " * beta), y = expression("Comparator cohort " * beta)) +
  theme_cns(base_size = 8.0) +
  theme(
    strip.text = element_text(size = 7.2, face = "bold"),
    legend.position = "bottom",
    legend.margin = margin(t = -4),
    panel.spacing = unit(6, "pt")
  )

# ==============================================================================
# Panel D: Locus Replication Summary across MIG / MA / MO
# ==============================================================================
rep_long <- loci_rep %>%
  transmute(
    pheno = factor(recode(phenotype, MIGRAINE = "MIG (23)", MA = "MA (11)", MO = "MO (6)"),
                   levels = c("MIG (23)", "MA (11)", "MO (6)")),
    total = n_finngen_loci,
    `Hautakangas 2022 (GWS)` = frac_loci_replicated_hautakangas_gws * 100,
    `Gormley 2016 (P<1e-5)`  = frac_loci_replicated_gormley_any_p1e5 * 100,
    n_haut = n_loci_replicated_hautakangas_gws,
    n_gorm = n_loci_replicated_gormley_any_p1e5
  ) %>%
  pivot_longer(c(`Hautakangas 2022 (GWS)`, `Gormley 2016 (P<1e-5)`), names_to = "ref", values_to = "pct") %>%
  mutate(
    cnt_lbl = ifelse(grepl("Haut", ref), sprintf("%d/%d", n_haut, total), sprintf("%d/%d", n_gorm, total)),
    ref = factor(ref, levels = c("Hautakangas 2022 (GWS)", "Gormley 2016 (P<1e-5)"))
  )

pD <- ggplot(rep_long, aes(x = pheno, y = pct, fill = ref)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.58) +
  geom_text(aes(label = cnt_lbl), position = position_dodge(width = 0.68),
            vjust = -0.35, size = 2.25, fontface = "bold", color = PAL_SEMANTIC$ink) +
  scale_fill_manual(values = c("Hautakangas 2022 (GWS)" = PAL_SEMANTIC$stat6,
                               "Gormley 2016 (P<1e-5)"  = PAL_SEMANTIC$protective), name = NULL) +
  scale_y_continuous(limits = c(0, 82), breaks = seq(0, 80, 20), expand = c(0, 0)) +
  labs(title = "Locus replication in external GWAS", x = "FinnGen R13 phenotype (GWS loci)", y = "Replicated loci (%)") +
  theme_cns(base_size = 8.0) +
  theme(legend.position = "bottom", legend.margin = margin(t = -4), legend.text = element_text(size = 6.5)) +
  guides(fill = guide_legend(nrow = 2))

# ==============================================================================
# Panel E: Layout-1 UpSet Intersection + Proportional eulerr Inset (34 genes)
# ==============================================================================
upset_cnt <- twas34 %>%
  count(MIG_methods_bonf, name = "n") %>%
  arrange(desc(n)) %>%
  mutate(
    cid = row_number(),
    is_all3 = grepl("FUSION", MIG_methods_bonf) & grepl("JTI", MIG_methods_bonf) & grepl("SPrediXcan", MIG_methods_bonf)
  )
upset_mat <- upset_cnt %>%
  rowwise() %>%
  reframe(
    cid = cid,
    method = c("FUSION", "JTI", "S-PrediXcan"),
    present = c(grepl("FUSION", MIG_methods_bonf), grepl("JTI", MIG_methods_bonf), grepl("SPrediXcan", MIG_methods_bonf))
  ) %>%
  mutate(method = factor(method, levels = c("S-PrediXcan", "JTI", "FUSION")))
upset_seg <- upset_mat %>%
  filter(present) %>%
  group_by(cid) %>%
  summarise(ymin = min(as.numeric(method)), ymax = max(as.numeric(method)), .groups = "drop")

# True eulerr proportional Euler diagram for the 34 consensus genes
eul_fit <- eulerr::euler(c(
  "FUSION&JTI" = 13,
  "FUSION&SPred" = 6,
  "JTI&SPred" = 6,
  "FUSION&JTI&SPred" = 9
))
pE_euler <- as.ggplot(plot(
  eul_fit,
  fills = list(fill = c(PAL_SEMANTIC$stat6, PAL_SEMANTIC$protective, PAL_SEMANTIC$orange), alpha = 0.28),
  edges = list(col = PAL_SEMANTIC$ink, lwd = 0.65),
  labels = FALSE,
  legend = list(side = "right", fontsize = 5.4, fontface = "bold"),
  quantities = list(labels = c("", "", "", "13", "6", "6", "9"), fontsize = 5.6, fontface = "bold")
))

pE_top <- ggplot(upset_cnt, aes(x = cid, y = n, fill = is_all3)) +
  geom_col(width = 0.54) +
  geom_text(aes(label = n), vjust = -0.35, size = 2.55, fontface = "bold", color = PAL_SEMANTIC$ink) +
  scale_fill_manual(values = c("TRUE" = PAL_SEMANTIC$slc, "FALSE" = PAL_SEMANTIC$stat6), guide = "none") +
  scale_x_continuous(breaks = upset_cnt$cid, expand = expansion(mult = 0.18)) +
  scale_y_continuous(limits = c(0, 17.8), expand = c(0, 0)) +
  labs(title = "3-method TWAS consensus (34 genes)", y = "Discovery genes", x = NULL) +
  theme_cns(base_size = 8.0) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.title = element_text(margin = margin(l = 12, b = 3)),
        plot.margin = margin(4, 6, 0, 5)) +
  inset_element(pE_euler, left = 0.36, bottom = 0.44, right = 0.99, top = 0.99)

pE_bot <- ggplot(upset_mat, aes(x = cid, y = method)) +
  geom_point(color = "#E5E7EB", size = 3.0) +
  geom_segment(data = upset_seg, aes(x = cid, xend = cid, y = ymin, yend = ymax),
               inherit.aes = FALSE, color = PAL_SEMANTIC$ink, linewidth = 0.85) +
  geom_point(data = filter(upset_mat, present), color = PAL_SEMANTIC$ink, size = 3.1) +
  scale_x_continuous(breaks = upset_cnt$cid, expand = expansion(mult = 0.18)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8.0) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(color = PAL_SEMANTIC$ink, size = 7.0, face = "bold"),
        plot.margin = margin(0, 6, 4, 5))

pE_comb <- (pE_top / pE_bot) + plot_layout(heights = c(2.0, 1.0))
pE <- wrap_elements(full = pE_comb)

# ==============================================================================
# Panel F: 15 Priority Genes × 13 GTEx Tissues Bubble Matrix + Best -log10(P) Track
# ==============================================================================
tissue_order <- c(
  "Brain_Cortex", "Brain_Frontal_Cortex_BA9", "Brain_Anterior_cingulate_cortex_BA24",
  "Brain_Hypothalamus", "Brain_Hippocampus", "Brain_Amygdala",
  "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere",
  "Nerve_Tibial",
  "Artery_Coronary", "Artery_Aorta", "Artery_Tibial",
  "Whole_Blood"
)
tissue_short <- c(
  "Cortex", "Frontal BA9", "ACC BA24", "Hypothal.", "Hippo.", "Amygdala",
  "Cerebellum", "Cereb. Hem.", "Tibial nerve",
  "Coronary", "Aorta", "Tibial art.", "Whole blood"
)
genes9_set <- c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "REEP3", "POLR3H", "BCAR1", "ILRUN", "RP5-1068E13.7")

gene_ord_f <- c(
  "SLC25A38", "STAT6",
  "PHACTR1", "CFDP1", "REEP3", "BCAR1", "ILRUN",
  "LRP1",
  "ANKK1", "DESI1", "CCDC134", "TMEM170A", "CX3CR1", "SOX7", "LINC00652"
)

bub_plt <- bub_df %>%
  mutate(
    tissue_f = factor(tissue, levels = tissue_order, labels = tissue_short),
    gene_f   = factor(gene_symbol, levels = rev(gene_ord_f)),
    n_bonf_f = factor(as.character(n_bonf), levels = c("0", "1", "2", "3")),
    nlp_cap  = pmin(nlp, 16)
  )

# Right marginal track: best -log10(P) from twas34
marg_f <- twas34 %>%
  filter(gene_symbol %in% gene_ord_f) %>%
  mutate(
    gene_f = factor(gene_symbol, levels = rev(gene_ord_f)),
    best_nlp = -log10(MIG_best_p),
    role = case_when(
      gene_symbol == "SLC25A38" ~ "SLC25A38 (Dual core)",
      gene_symbol == "STAT6"    ~ "STAT6 (Dual core)",
      gene_symbol %in% genes9_set ~ "Other genes9 (Brain MR)",
      gene_symbol == "LRP1"     ~ "Canonical control (Artery)",
      TRUE                      ~ "3×13 TWAS discovery"
    )
  )

ylorrd4 <- c("0" = "#E5E7EB", "1" = "#FED976", "2" = "#FD8D3C", "3" = PAL_SEMANTIC$slc)

pF_main <- ggplot(bub_plt, aes(x = tissue_f, y = gene_f)) +
  geom_vline(xintercept = c(8.5, 9.5, 12.5), linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
  geom_point(aes(size = nlp_cap, fill = n_bonf_f), shape = 21, color = PAL_SEMANTIC$ink, stroke = 0.3) +
  scale_fill_manual(values = ylorrd4, name = "Bonf. methods") +
  scale_size_continuous(range = c(1.2, 4.4), breaks = c(4, 8, 12, 16), name = expression(-log[10](italic(P)))) +
  annotate("text", x = 4.5,  y = 16.1, label = "Brain (8)",  size = 2.15, fontface = "bold", color = PAL_SEMANTIC$sub_ink) +
  annotate("text", x = 9.0,  y = 16.1, label = "PNS",        size = 2.15, fontface = "bold", color = PAL_SEMANTIC$sub_ink) +
  annotate("text", x = 11.0, y = 16.1, label = "Artery (3)", size = 2.15, fontface = "bold", color = PAL_SEMANTIC$sub_ink) +
  annotate("text", x = 13.0, y = 16.1, label = "Blood",      size = 2.15, fontface = "bold", color = PAL_SEMANTIC$sub_ink) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.55))) +
  labs(title = "Multi-tissue TWAS profile across 13 GTEx v8 tissues (15 priority genes)", x = NULL, y = NULL) +
  theme_cns(base_size = 8.0) +
  theme(
    axis.text.x = element_text(angle = 38, hjust = 1, size = 6.7),
    axis.text.y = element_text(face = "italic", size = 7.0),
    plot.title  = element_text(margin = margin(l = 10, b = 3)),
    plot.margin = margin(4, 2, 4, 5)
  ) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 3.0), order = 1),
         size = guide_legend(nrow = 1, order = 2))

pF_bar <- ggplot(marg_f, aes(x = best_nlp, y = gene_f, fill = role)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.1f", best_nlp)), hjust = -0.14, size = 2.0, color = PAL_SEMANTIC$ink) +
  scale_fill_manual(
    values = c(
      "SLC25A38 (Dual core)"       = PAL_SEMANTIC$slc,
      "STAT6 (Dual core)"          = PAL_SEMANTIC$stat6,
      "Other genes9 (Brain MR)"    = PAL_SEMANTIC$protective,
      "Canonical control (Artery)" = PAL_SEMANTIC$purple,
      "3×13 TWAS discovery"        = PAL_SEMANTIC$neutral
    ), name = NULL
  ) +
  scale_x_continuous(limits = c(0, 19.5), breaks = c(0, 8, 16), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.55))) +
  coord_cartesian(clip = "off") +
  labs(title = " ", x = expression("Best " - log[10](italic(P))), y = NULL) +
  theme_cns(base_size = 8.0) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(4, 10, 4, 2)
  ) +
  guides(fill = guide_legend(nrow = 2, order = 3))

pF_pair <- (pF_main | pF_bar) +
  plot_layout(widths = c(2.65, 1.0), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.margin = margin(t = -2, b = 0), legend.spacing.y = unit(1, "pt"),
        legend.text = element_text(size = 6.3), legend.title = element_text(size = 6.5, face = "bold"))
pF <- wrap_elements(full = pF_pair)

# ==============================================================================
# Assemble Master Figure 2 (Flat patchwork design so A-F tags always render!)
# ==============================================================================
design2 <- "
AAAAAAAAABBB
CCCCCCCCCDDD
EEEEFFFFFFFF
"
fig2 <- finalize_cns_fig(
  wrap_plots(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF,
             design = design2, heights = c(1.05, 0.95, 1.48)),
  tag_levels = "A"
)

save_cns_fig(fig2, file.path(out_dir, "Figure2_GWAS_TWAS"), width_mm = 238, height_mm = 242, dpi = 300)
