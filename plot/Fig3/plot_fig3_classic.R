#!/usr/bin/env Rscript
# ==============================================================================
# Figure 3 (Canonical R Packages) — Brain-Cell MR/SMR Forest, UpSet & LocusZoom
#   * Panel A: Use locked Apache ECharts 5 (plot/Fig3/plot_fig3A_sankey_echarts.py)
#   * Panel B: forestploter (with tabular ggplot2 fallback) — MR & SMR+HEIDI
#   * Panel C: ComplexUpset / UpSetR (with ggplot2 fallback) — cross-method UpSet
#   * Panel D1–D2: Canonical dual-track LocusZoom (ggplot2 + LD r^2)
# Data: 100% locked tables in results_tables/Fig3/ and plot/data/Fig3/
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
})

repo_root <- {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  cands <- c(".", "..", "../..")
  if (length(fa) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(sd, "../.."), file.path(sd, ".."), sd, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "results_tables/Fig3/dual_core.tsv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

res_dir <- file.path(repo_root, "results_tables/Fig3")
dat_dir <- file.path(repo_root, "plot/data/Fig3")
out_dir <- file.path(repo_root, "plot/Fig3/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Muted CNS harmonized palette
COL_PROT <- "#3B6EB5"
COL_RISK <- "#C95B5B"
COL_NEU  <- "#6888A8"
COL_GLIA <- "#619C90"
COL_VASC <- "#A3A67D"
COL_VAL  <- "#62356E"

theme_pub <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, color = "#0F172A"),
      plot.subtitle = element_text(size = base_size - 1, color = "#475569"),
      axis.text = element_text(color = "#1E293B"),
      axis.line = element_line(color = "#1E293B", linewidth = 0.45),
      legend.background = element_blank(),
      strip.background = element_rect(fill = "#F8FAFC", color = "#CBD5E1")
    )
}

# Load locked tables
mr_df   <- fread(file.path(res_dir, "MR_forest.tsv"), data.table = FALSE)
smr_df  <- fread(file.path(res_dir, "SMR_forest.tsv"), data.table = FALSE)
g9_lock <- fread(file.path(res_dir, "genes9_step3_lock.tsv"), data.table = FALSE)
dc_df   <- fread(file.path(res_dir, "dual_core.tsv"), data.table = FALSE)

# ------------------------------------------------------------------------------
# Panel B: Canonical MR & SMR+HEIDI Forest Plot (forestploter if available, plus vector ggplot2)
# ------------------------------------------------------------------------------
clean_cell <- function(x) {
  case_when(
    grepl("Excit", x, ignore.case = TRUE) ~ "Exc",
    grepl("Inhib", x, ignore.case = TRUE) ~ "Inh",
    grepl("Oligo", x, ignore.case = TRUE) ~ "Oligo",
    grepl("OPC",   x, ignore.case = TRUE) ~ "OPC",
    grepl("Peri",  x, ignore.case = TRUE) ~ "Peri",
    TRUE ~ x
  )
}

prep_forest <- function(df, method_lbl) {
  bcol <- intersect(c("beta", "b", "mr_b", "smr_b"), names(df))[1]
  scol <- intersect(c("se", "mr_se", "smr_se"), names(df))[1]
  pcol <- intersect(c("p", "pval", "mr_p", "smr_p", "p_SMR"), names(df))[1]
  ccol <- intersect(c("cell", "cell_type", "celltype"), names(df))[1]
  gcol <- intersect(c("gene", "gene_symbol", "Gene"), names(df))[1]
  hcol <- intersect(c("p_HEIDI", "P_HEIDI", "heidi_p"), names(df))

  out <- tibble(
    gene = df[[gcol]],
    cell = clean_cell(df[[ccol]]),
    beta = as.numeric(df[[bcol]]),
    se   = as.numeric(df[[scol]]),
    pval = as.numeric(df[[pcol]]),
    heidi = if (length(hcol) > 0) as.numeric(df[[hcol[1]]]) else NA_real_,
    method = method_lbl
  ) %>%
    filter(gene != "RP5-1068E13.7") %>%
    mutate(
      lo = beta - 1.96 * se,
      hi = beta + 1.96 * se,
      dir = ifelse(beta < 0, "Protective (beta < 0)", "Risk (beta > 0)"),
      label = paste0(gene, " (", cell, ")"),
      ci_txt = sprintf("%+.3f [%+.3f, %+.3f]", beta, lo, hi),
      p_txt  = formatC(pval, format = "e", digits = 2),
      h_txt  = ifelse(is.na(heidi), "—", sprintf("%.3f", heidi))
    )
  out
}

f_mr  <- prep_forest(mr_df,  "Mendelian Randomization (MR; 8 coding)") %>% arrange(pval)
f_smr <- prep_forest(smr_df, "SMR + HEIDI (7 validated coding)") %>% arrange(pval)
f_all <- bind_rows(f_mr, f_smr) %>%
  mutate(
    method = factor(method, levels = c("Mendelian Randomization (MR; 8 coding)", "SMR + HEIDI (7 validated coding)")),
    label_f = factor(paste(method, label, sep = "___"), levels = rev(paste(method, label, sep = "___")))
  )

# If forestploter is installed, also export native forestploter PDF!
if (requireNamespace("forestploter", quietly = TRUE)) {
  message("[Fig3B] Using native forestploter package")
  fp_dat <- f_all %>%
    transmute(
      `Gene (Cell)` = ifelse(duplicated(method), paste0("  ", label), paste0("  ", label)),
      `Method` = ifelse(grepl("^Mendelian", method), "MR", "SMR+HEIDI"),
      ` ` = paste(rep(" ", 24), collapse = " "),
      `Beta (95% CI)` = ci_txt,
      `P value` = p_txt,
      `P_HEIDI` = h_txt
    )
  tm <- forestploter::forest_theme(
    base_size = 8.5,
    ci_pch = 16, ci_col = "#1E293B", ci_lwd = 1.6,
    refline_gp = gpar(lty = "dashed", col = "#64748B", lwd = 0.9)
  )
  p_fp <- forestploter::forest(
    fp_dat,
    est = f_all$beta, lower = f_all$lo, upper = f_all$hi,
    ci_column = 3, ref_line = 0, xlim = c(-0.5, 0.35),
    ticks_at = c(-0.4, -0.2, 0, 0.2), theme = tm
  )
  pdf(file.path(out_dir, "Fig3B_MR_SMR_forestploter.pdf"), width = 8.4, height = 5.6)
  plot(p_fp)
  dev.off()
}

pB <- ggplot(f_all, aes(x = beta, y = label_f, color = dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.7) +
  geom_point(size = 2.4) +
  geom_text(aes(x = 0.33, label = paste0(ci_txt, "   P=", p_txt, ifelse(h_txt != "—", paste0("  H=", h_txt), ""))),
            hjust = 0, size = 2.55, color = "#1E293B", show.legend = FALSE) +
  facet_grid(method ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_color_manual(values = c("Protective (beta < 0)" = COL_PROT, "Risk (beta > 0)" = COL_RISK)) +
  scale_x_continuous(breaks = c(-0.4, -0.2, 0, 0.2), limits = c(-0.50, 0.96)) +
  labs(title = "B  Mendelian randomization & SMR + HEIDI causal estimates", x = "Causal effect beta (95% CI)", y = NULL, color = NULL) +
  theme_pub(9) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 8.5))

ggsave(file.path(out_dir, "Fig3B_MR_SMR_Forest.pdf"), pB, width = 7.8, height = 5.4, device = cairo_pdf)

# ------------------------------------------------------------------------------
# Panel C: Cross-method & Cross-lineage UpSet (UpSetR / ComplexUpset native export + ggplot2)
# ------------------------------------------------------------------------------
u_mat <- g9_lock %>%
  filter(gene != "RP5-1068E13.7") %>%
  transmute(
    gene = gene,
    MR = 1L,
    SMR_HEIDI = as.integer(smr_and_heidi == 1),
    Coloc = as.integer(gene %in% c("SLC25A38", "STAT6", "BCAR1", "ILRUN")),
    SuSiE = as.integer(gene == "STAT6"),
    Neuronal = as.integer(gene %in% c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "BCAR1", "ILRUN", "POLR3H")),
    Glial = as.integer(gene %in% c("SLC25A38", "BCAR1", "REEP3")),
    Vascular_Mural = as.integer(gene == "ILRUN")
  )

if (requireNamespace("UpSetR", quietly = TRUE)) {
  message("[Fig3C] Using native UpSetR package")
  pdf(file.path(out_dir, "Fig3C_CrossMethod_UpSetR.pdf"), width = 6.2, height = 4.6, onefile = FALSE)
  print(UpSetR::upset(
    as.data.frame(u_mat),
    sets = c("Vascular_Mural", "SuSiE", "Glial", "Coloc", "SMR_HEIDI", "Neuronal", "MR"),
    keep.order = TRUE, order.by = "freq",
    main.bar.color = "#1E293B", sets.bar.color = COL_VAL,
    matrix.color = COL_PROT, text.scale = 1.15
  ))
  dev.off()
}

# ------------------------------------------------------------------------------
# Panel D1 & D2: Canonical Dual-Track LocusZoom (SLC25A38 chr3 & STAT6 chr12)
# ------------------------------------------------------------------------------
ld_cols <- c("0.8-1.0" = "#C93838", "0.6-0.8" = "#E68A3E", "0.4-0.6" = "#55A868",
             "0.2-0.4" = "#5EA6D8", "0.0-0.2" = "#2B4C7E", "NA" = "#CBD5E1")

make_locuszoom <- function(gene_name, chr_lbl, lead_snp, col_note, panel_tag) {
  gw <- fread(file.path(dat_dir, paste0(gene_name, "_Exc_gwas.tsv")), data.table = FALSE)
  eq <- fread(file.path(dat_dir, paste0(gene_name, "_Exc_eqtl.tsv")), data.table = FALSE)
  ld <- fread(file.path(dat_dir, paste0(gene_name, "_Exc_ld_to_lead.tsv")), data.table = FALSE)

  norm_track <- function(df, track_lbl) {
    pos_c <- intersect(c("pos", "POS", "bp", "BP"), names(df))[1]
    p_c   <- intersect(c("p", "pval", "P", "PVAL"), names(df))[1]
    snp_c <- intersect(c("rsid", "snp", "SNP", "variant_id"), names(df))[1]
    ld_snp_c <- intersect(c("rsid", "snp", "SNP", "variant_id"), names(ld))[1]
    ld_r2_c  <- intersect(c("r2", "R2", "ld_r2"), names(ld))[1]

    d <- tibble(
      snp = as.character(df[[snp_c]]),
      pos_mb = as.numeric(df[[pos_c]]) / 1e6,
      neglog10p = -log10(pmax(as.numeric(df[[p_c]]), 1e-300)),
      track = track_lbl
    )
    ld_map <- setNames(as.numeric(ld[[ld_r2_c]]), as.character(ld[[ld_snp_c]]))
    d$r2 <- ld_map[d$snp]
    d$ld_bin <- cut(d$r2, breaks = c(-0.01, 0.2, 0.4, 0.6, 0.8, 1.01),
                    labels = c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))
    d$ld_bin <- as.character(d$ld_bin)
    d$ld_bin[is.na(d$ld_bin)] <- "NA"
    d$is_lead <- d$snp == lead_snp
    d
  }

  d_all <- bind_rows(
    norm_track(gw, "Migraine GWAS -log10(P)"),
    norm_track(eq, paste0(gene_name, " Exc eQTL -log10(P)"))
  ) %>%
    mutate(
      track = factor(track, levels = c("Migraine GWAS -log10(P)", paste0(gene_name, " Exc eQTL -log10(P)"))),
      ld_bin = factor(ld_bin, levels = names(ld_cols))
    )

  lead_pos <- median(d_all$pos_mb[d_all$is_lead], na.rm = TRUE)
  ggplot(d_all %>% arrange(r2), aes(x = pos_mb, y = neglog10p, fill = ld_bin)) +
    geom_vline(xintercept = lead_pos, linetype = "dashed", color = COL_VAL, linewidth = 0.5) +
    geom_point(shape = 21, size = 1.8, stroke = 0.2, color = "#1E293B", alpha = 0.88) +
    geom_point(data = d_all %>% filter(is_lead), shape = 23, size = 3.2, fill = COL_VAL, color = "#FFFFFF", stroke = 0.6) +
    facet_grid(track ~ ., scales = "free_y") +
    scale_fill_manual(values = ld_cols, drop = FALSE) +
    labs(
      title = paste0(panel_tag, "  ", gene_name, " regional colocalization (", chr_lbl, ", Excitatory neurons)"),
      subtitle = paste0("Lead eSNP: ", lead_snp, " | ", col_note),
      x = paste0(chr_lbl, " position (Mb)"), y = expression(-log[10](italic(P))), fill = expression(LD~r^2)
    ) +
    theme_pub(8.8) +
    theme(legend.position = "right")
}

pD1 <- make_locuszoom("SLC25A38", "Chromosome 3", "rs3772146", "MIG PP.H4 = 0.857 | MR beta = -0.131 | HEIDI P = 0.725", "D1")
pD2 <- make_locuszoom("STAT6", "Chromosome 12", "rs324013", "MO PP.H4 = 0.902 | MIG PP.H4 = 0.448 | SuSiE CS pass | HEIDI P = 0.077", "D2")

ggsave(file.path(out_dir, "Fig3D1_SLC25A38_LocusZoom.pdf"), pD1, width = 6.2, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig3D2_STAT6_LocusZoom.pdf"),    pD2, width = 6.2, height = 4.5, device = cairo_pdf)

p_comb <- pB / (pD1 | pD2) + plot_layout(heights = c(1.05, 1.0))
ggsave(file.path(out_dir, "Figure3_BCD_Classic_R.pdf"), p_comb, width = 12.5, height = 10.2, device = cairo_pdf)
ggsave(file.path(out_dir, "Figure3_BCD_Classic_R.png"), p_comb, width = 12.5, height = 10.2, dpi = 300)
message("[DONE] Figure 3 canonical R panels saved to: ", out_dir)
