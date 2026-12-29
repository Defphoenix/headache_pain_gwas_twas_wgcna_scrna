#!/usr/bin/env Rscript
# ==============================================================================
# Figure 4 (Canonical R Packages — Polished CNS Release, PDF + 300 DPI PNG)
#   * Panel A: ComplexHeatmap (54 GTEx v8 tissues, locked genes9; ILRUN NA marked)
#   * Panel B: circlize::chordDiagram (29 locked genes9 pleiotropy links; expanded margins)
#   * Panel C: ggplot2 (FUMA GWAS Catalog top-12 enrichment + genes9 overlap labels)
#   * Panel D: forestploter (wide layout, zero clipping) + ggplot2 (8 locked genes9 paths)
# Data: 100% locked tables in results_tables/Fig4/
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
  library(data.table)
})

repo_root <- {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  cands <- c(".", "..", "../..")
  if (length(fa) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(script_dir, "../.."), file.path(script_dir, ".."), script_dir, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "results_tables/Fig4/mediation_forest_genes9.tsv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

res_dir <- file.path(repo_root, "results_tables/Fig4")
out_dir <- file.path(repo_root, "plot/Fig4/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COL_PROT <- "#3B6EB5"
COL_RISK <- "#C95B5B"
COL_GLIA <- "#619C90"
COL_VAL  <- "#62356E"

gtex_df  <- read.csv(file.path(res_dir, "gtex_log2TPM_genes9.csv"), check.names = FALSE, stringsAsFactors = FALSE)
chord_df <- fread(file.path(res_dir, "chord_links_genes9.tsv"), data.table = FALSE)
gwas_cat <- fread(file.path(res_dir, "gwas_catalog_top12.tsv"), data.table = FALSE)
med_g9   <- fread(file.path(res_dir, "mediation_forest_genes9.tsv"), data.table = FALSE)

# ==============================================================================
# Panel A: Authentic ComplexHeatmap — 54 GTEx v8 Tissues (locked genes9)
# ==============================================================================
gene_ord <- c("SLC25A38", "STAT6", "PHACTR1", "CFDP1", "REEP3", "POLR3H", "BCAR1", "RP5-1068E13.7", "ILRUN")
sym_col  <- intersect(c("symbol", "gene", "gene_symbol"), names(gtex_df))[1]
tissues  <- setdiff(colnames(gtex_df), sym_col)

classify_t <- function(t) {
  case_when(
    grepl("^Brain_|^Nerve_", t) ~ "Brain & Nerve (14)",
    grepl("^Artery_|^Heart_", t) ~ "Vasc. (5)",
    t %in% c("Whole_Blood", "Spleen", "Cells_EBV-transformed_lymphocytes") ~ "Blood (3)",
    TRUE ~ "Other Organs (32)"
  )
}

t_meta <- tibble(raw = tissues) %>%
  mutate(
    grp = factor(classify_t(raw), levels = c("Brain & Nerve (14)", "Vasc. (5)", "Blood (3)", "Other Organs (32)")),
    short = raw %>%
      str_replace("^Brain_", "") %>%
      str_replace("_basal_ganglia", " (BG)") %>%
      str_replace("Anterior_cingulate_cortex_BA24", "ACC BA24") %>%
      str_replace("Frontal_Cortex_BA9", "Frontal BA9") %>%
      str_replace("Cells_EBV-transformed_lymphocytes", "EBV Lymph.") %>%
      str_replace_all("_", " ")
  ) %>%
  arrange(grp, raw)

mat_raw <- matrix(NA_real_, nrow = length(gene_ord), ncol = nrow(t_meta),
                  dimnames = list(gene_ord, t_meta$short))
for (g in gene_ord) {
  idx <- which(gtex_df[[sym_col]] == g)
  if (length(idx) == 1) {
    mat_raw[g, ] <- as.numeric(gtex_df[idx, t_meta$raw])
  }
}

mat_z <- t(apply(mat_raw, 1, function(r) {
  if (all(is.na(r))) return(r)
  s <- stats::sd(r, na.rm = TRUE)
  if (is.na(s) || s < 1e-8) return(rep(0, length(r)))
  pmax(-2.2, pmin(2.2, (r - mean(r, na.rm = TRUE)) / s))
}))
rownames(mat_z) <- ifelse(rownames(mat_z) == "ILRUN", "ILRUN*", rownames(mat_z))

col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B"))
top_ha <- HeatmapAnnotation(
  System = t_meta$grp,
  col = list(System = c("Brain & Nerve (14)" = COL_PROT, "Vasc. (5)" = COL_RISK,
                        "Blood (3)" = COL_VAL, "Other Organs (32)" = "#94A3B8")),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3.2, "mm")
)

htA <- Heatmap(
  mat_z, name = "Row Z", col = col_fun, na_col = "#F1F5F9",
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = t_meta$grp, column_gap = unit(1.5, "mm"),
  top_annotation = top_ha,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 8.5, fontface = "italic"),
  column_names_gp = gpar(fontsize = 6.2),
  column_names_rot = 55,
  column_title_gp = gpar(fontsize = 8.2, fontface = "bold"),
  border = TRUE, rect_gp = gpar(col = "#FFFFFF", lwd = 0.35),
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (is.na(mat_z[i, j]) && j == ceiling(ncol(mat_z) / 2)) {
      grid.text("Absent in FUMA GTEx v8 (Ensembl = NA; zero imputation)", x, y,
                gp = gpar(fontsize = 7.2, fontface = "italic", col = "#475569"))
    }
  }
)

draw_htA <- function() {
  draw(htA,
       merge_legend = TRUE,
       column_title = "A  Multi-tissue expression across 54 GTEx v8 tissues (locked genes9; ComplexHeatmap)",
       column_title_gp = gpar(fontsize = 10.5, fontface = "bold"))
}
cairo_pdf(file.path(out_dir, "Fig4A_GTEx54_ComplexHeatmap.pdf"), width = 10.4, height = 4.4)
draw_htA()
dev.off()
png(file.path(out_dir, "Fig4A_GTEx54_ComplexHeatmap.png"), width = 10.4, height = 4.4, units = "in", res = 300, type = "cairo")
draw_htA()
dev.off()

# ==============================================================================
# Panel B: Authentic circlize::chordDiagram — 29 Locked genes9 Pleiotropy Links
#   Expanded canvas.xlim / ylim so ZERO outer trait labels clip!
# ==============================================================================
ch_clean <- chord_df %>%
  transmute(
    from = as.character(gene),
    to   = str_trunc(as.character(geneset), 28),
    value = 1,
    cat = case_when(
      grepl("Migraine|Headache|antimigraine", geneset, ignore.case = TRUE) ~ "Headache",
      grepl("artery|coronary|Carotid|Pulse", geneset, ignore.case = TRUE) ~ "Vascular",
      grepl("^chr", geneset) ~ "Positional",
      TRUE ~ "Other"
    )
  )

cat_cols <- c("Headache" = COL_RISK, "Vascular" = COL_PROT, "Positional" = COL_VAL, "Other" = COL_GLIA)
gene_cols <- setNames(rep("#334155", length(unique(ch_clean$from))), unique(ch_clean$from))
gene_cols["SLC25A38"] <- COL_PROT
gene_cols["STAT6"]    <- "#1E3A5F"
trait_cols <- setNames(cat_cols[ch_clean$cat[!duplicated(ch_clean$to)]], ch_clean$to[!duplicated(ch_clean$to)])
grid_cols  <- c(gene_cols, trait_cols)

draw_chordB <- function() {
  par(mar = c(0.6, 0.8, 2.4, 0.8))
  circos.clear()
  circos.par(
    start.degree = 90,
    canvas.xlim = c(-1.42, 1.42),
    canvas.ylim = c(-1.42, 1.42),
    gap.after = c(rep(2, length(gene_cols) - 1), 10, rep(2, length(trait_cols) - 1), 10)
  )
  chordDiagram(
    ch_clean[, c("from", "to", "value")],
    grid.col = grid_cols,
    col = adjustcolor(cat_cols[ch_clean$cat], alpha.f = 0.55),
    transparency = 0.25,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.25)
  )
  circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
    sn <- get.cell.meta.data("sector.index")
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    is_g <- sn %in% names(gene_cols)
    circos.text(mean(xlim), ylim[1] + 0.12, sn, facing = "clockwise", niceFacing = TRUE,
                adj = c(0, 0.5), cex = ifelse(is_g, 0.82, 0.68),
                font = ifelse(is_g, 4, 1), col = "#0F172A")
  }, bg.border = NA)
  title("B  Genetic pleiotropy in GWAS Catalog & positional loci (29 genes9 links; circlize)", cex.main = 0.96, font.main = 2)
  circos.clear()
}

cairo_pdf(file.path(out_dir, "Fig4B_Pleiotropy_circlize.pdf"), width = 8.4, height = 8.0)
draw_chordB()
dev.off()
png(file.path(out_dir, "Fig4B_Pleiotropy_circlize.png"), width = 8.4, height = 8.0, units = "in", res = 300, type = "cairo")
draw_chordB()
dev.off()

# ==============================================================================
# Panel C: FUMA GWAS Catalog Top-12 Enrichment (34-gene adjP + genes9 overlap)
# ==============================================================================
gc_df <- gwas_cat %>%
  mutate(
    trait = str_trunc(GeneSet, 44),
    trait = factor(trait, levels = rev(unique(trait))),
    is_mig = grepl("Headache|Migraine|antimigraine", GeneSet, ignore.case = TRUE),
    ov_lbl = gsub(";", ", ", genes9_overlap)
  )

pC <- ggplot(gc_df, aes(x = neglog10_adjP, y = trait, fill = is_mig)) +
  geom_col(width = 0.68, alpha = 0.92) +
  geom_text(aes(label = paste0("  ", ov_lbl)), hjust = 0, size = 2.65, fontface = "italic", color = "#1E293B") +
  scale_fill_manual(values = c("TRUE" = COL_RISK, "FALSE" = "#6888A8"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.52))) +
  labs(title = "C  FUMA GWAS Catalog enrichment (34-gene adjP; genes9 overlaps)",
       x = expression(-log[10](italic(P)[adj])), y = NULL) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 9.5),
    plot.title.position = "plot",
    axis.text = element_text(color = "#1E293B")
  )

ggsave(file.path(out_dir, "Fig4C_GWAS_Catalog_Enrichment.pdf"), pC, width = 8.2, height = 4.6, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig4C_GWAS_Catalog_Enrichment.png"), pC, width = 8.2, height = 4.6, dpi = 300)

# ==============================================================================
# Panel D: Two-Step MR Mediation Forest (wide forestploter + ggplot2)
# ==============================================================================
pretty_med <- function(m) {
  m %>%
    str_replace("met-d-Total_BCAA", "Total BCAA") %>%
    str_replace("met-d-Leu", "Leucine (Leu)") %>%
    str_replace("met-d-Val", "Valine (Val)") %>%
    str_replace("BIG40_0177_aseg_global_volume_Brain-Stem", "Brainstem global volume") %>%
    str_replace("BIG40_0216_aseg_rh_volume_Hippocampus", "Right hippocampus volume") %>%
    str_replace("BIG40_0199_aseg_lh_volume_Hippocampus", "Left hippocampus volume") %>%
    str_replace("BIG40_1087_aparc-Desikan_rh_thickness_insula", "Right insula cortical thickness")
}

md <- med_g9 %>%
  mutate(
    med_lbl = pretty_med(mediator),
    row_lbl = paste0(gene, " -> ", med_lbl),
    tier_f  = factor(tier, levels = c("Strict", "Joint")),
    dir     = ifelse(beta < 0, "Protective (-)", "Risk (+)"),
    ci_txt  = sprintf("%+.4f [%+.4f, %+.4f]", beta, ci_low, ci_high),
    p_txt   = sprintf("%.4f", p_med)
  ) %>%
  arrange(tier_f, p_med) %>%
  mutate(row_lbl = factor(row_lbl, levels = rev(row_lbl)))

if (requireNamespace("forestploter", quietly = TRUE)) {
  message("[Fig4D] Using native forestploter package (wide zero-clip layout)")
  fp4 <- md %>% transmute(
    `Gene -> Mediator` = as.character(row_lbl),
    Tier = as.character(tier),
    ` ` = paste(rep(" ", 24), collapse = " "),
    `Indirect beta (95% CI)` = ci_txt,
    `P_med` = p_txt
  )
  tm4 <- forestploter::forest_theme(base_size = 9.5)
  p_fp4 <- forestploter::forest(
    fp4, est = md$beta, lower = md$ci_low, upper = md$ci_high,
    ci_column = 3, ref_line = 0, xlim = c(-0.012, 0.032),
    ticks_at = c(-0.01, 0, 0.01, 0.02, 0.03),
    theme = tm4
  )
  cairo_pdf(file.path(out_dir, "Fig4D_Mediation_forestploter.pdf"), width = 11.4, height = 4.4)
  plot(p_fp4)
  dev.off()
  png(file.path(out_dir, "Fig4D_Mediation_forestploter.png"), width = 11.4, height = 4.4, units = "in", res = 300, type = "cairo")
  plot(p_fp4)
  dev.off()
}

pD <- ggplot(md, aes(x = beta, y = row_lbl, color = dir, shape = tier_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.22, linewidth = 0.72) +
  geom_point(size = 2.6, fill = "#FFFFFF", stroke = 1.0) +
  geom_text(aes(x = 0.031, label = paste0(ci_txt, "   P=", p_txt)), hjust = 0, size = 2.6, color = "#1E293B", show.legend = FALSE) +
  scale_color_manual(values = c("Protective (-)" = COL_PROT, "Risk (+)" = COL_RISK)) +
  scale_shape_manual(values = c("Strict" = 16, "Joint" = 21)) +
  scale_x_continuous(limits = c(-0.012, 0.075), breaks = c(-0.01, 0, 0.01, 0.02, 0.03)) +
  labs(title = "D  Two-step MR mediation forest plot (locked genes9; 5 Strict + 3 Joint)",
       x = "Indirect mediation effect beta_ind (Delta 95% CI)", y = NULL, color = NULL, shape = NULL) +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9.5), plot.title.position = "plot", legend.position = "bottom")

ggsave(file.path(out_dir, "Fig4D_TwoStep_MR_Mediation_Forest.pdf"), pD, width = 8.6, height = 4.4, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig4D_TwoStep_MR_Mediation_Forest.png"), pD, width = 8.6, height = 4.4, dpi = 300)

p_cd <- (pC | pD) + plot_layout(widths = c(1.0, 1.15))
ggsave(file.path(out_dir, "Fig4CD_Enrichment_Mediation_Classic.pdf"), p_cd, width = 15.2, height = 5.0, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig4CD_Enrichment_Mediation_Classic.png"), p_cd, width = 15.2, height = 5.0, dpi = 300)
message("[DONE] Figure 4 polished canonical panels (PDF + PNG) saved to: ", out_dir)
