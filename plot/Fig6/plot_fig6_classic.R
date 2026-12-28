#!/usr/bin/env Rscript
# ==============================================================================
# Figure 6 (Canonical R Packages) — TG Perturbation, Conserved Network,
#   100-Bin Cascade ComplexHeatmap & CellChat Differential Communication
#   * Panel D: ggplot2 butterfly / tile heatmap of mouse TG IS & CSD subtype DE
#   * Panel E: ggplot2 conserved Reactome enrichment dotplot (unquoted-comma safe)
#   * Panel F: ggraph + igraph dual-hub neuron ego network (RAB6B conserved only)
#   * Panel G: ComplexHeatmap 52-gene 100-bin cascade WITH top/bottom anno_lines
#              (Slc25a38 & Stat6 peaking at bin 77; 50-gene Mean +/- SD at bin 92)
#   * Panel H: ggplot2 global CellChat weight bar (231.8 -> 182.5 -> 122.1) +
#              circlize::chordDiagram() IS vs Naive & CSD vs Naive diff circles +
#              N / I / C ligand-receptor bubble matrix
#   * Panels I-J: Real 10x Visium H&E spatial script -> plot_fig6_spatial_realHE.py
# Data: 100% locked tables in results_tables/Fig6/ and plot/data/Fig6/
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
  library(RColorBrewer)
})

has_pkg <- function(p) requireNamespace(p, quietly = TRUE)

repo_root <- {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  cands <- c(".", "..", "../..")
  if (length(fa) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/", mustWork = FALSE))
    cands <- c(file.path(script_dir, "../.."), file.path(script_dir, ".."), script_dir, cands)
  }
  hit <- cands[vapply(cands, function(d) file.exists(file.path(d, "results_tables/Fig6/Fig6B_author_STAT6_SLC.csv")), logical(1))]
  normalizePath(hit[1], winslash = "/")
}

res_dir <- file.path(repo_root, "results_tables/Fig6")
dat_dir <- file.path(repo_root, "plot/data/Fig6")
out_dir <- file.path(repo_root, "plot/Fig6/classic_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Harmonized muted CNS palette
COL_SLC  <- "#3B6EB5"
COL_ST6  <- "#C95B5B"
COL_TEAL <- "#619C90"
COL_PLUM <- "#62356E"
COL_SAGE <- "#A3A67D"
COL_NAVY <- "#1E3A5F"

theme_pub <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.background  = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      plot.title       = element_text(face = "bold", size = base_size + 1, color = "#0F172A"),
      plot.subtitle    = element_text(size = base_size - 1, color = "#475569"),
      axis.text        = element_text(color = "#1E293B"),
      axis.line        = element_line(color = "#1E293B", linewidth = 0.45),
      legend.background = element_blank(),
      strip.background = element_rect(fill = "#F8FAFC", color = "#CBD5E1")
    )
}

# ==============================================================================
# Panel D: Mouse TG IS & CSD Subtype Differential Expression (Slc25a38 & Stat6)
# ==============================================================================
de_df <- fread(file.path(res_dir, "Fig6B_author_STAT6_SLC.csv"), data.table = FALSE)
sub_order <- c("NP", "PEP", "cLTMR", "TRPM8", "NF1", "NF2", "NF3", "SST")
de_plot <- de_df %>%
  filter(gene_mouse %in% c("Slc25a38", "Stat6"),
         contrast %in% c("IS vs Naive", "CSD vs Naive")) %>%
  mutate(
    subtype = factor(subtype, levels = rev(intersect(sub_order, unique(subtype)))),
    gene_mouse = factor(gene_mouse, levels = c("Slc25a38", "Stat6")),
    contrast = factor(contrast, levels = c("IS vs Naive", "CSD vs Naive")),
    sig_lbl = case_when(
      !is.na(padj) & padj < 0.05 ~ "*",
      !is.na(pval) & pval < 0.05 ~ "+",
      TRUE ~ ""
    ),
    val_lbl = sprintf("%+.2f%s", log2FC, sig_lbl)
  )

p_D <- ggplot(de_plot, aes(x = interaction(gene_mouse, contrast, sep = "\n"), y = subtype, fill = log2FC)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.8) +
  geom_text(aes(label = val_lbl,
                fontface = ifelse(sig_lbl == "*", "bold", "plain")),
            size = 2.6, color = "#0F172A") +
  scale_fill_gradient2(
    low = COL_SLC, mid = "#F8FAFC", high = COL_ST6, midpoint = 0,
    limits = c(-1.1, 1.1), oob = scales::squish,
    name = expression(log[2]*"FC")
  ) +
  labs(
    title = "D  Mouse TG perturbation DE (IS & CSD vs Naive)",
    subtitle = "* FDR < 0.05; + nominal P < 0.05 (GSE197289 sensory subtypes)",
    x = NULL, y = NULL
  ) +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(size = 7.6, face = "bold"),
    axis.text.y = element_text(size = 8.0, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "Fig6D_TG_Perturbation_DE.pdf"), p_D, width = 5.4, height = 4.2, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig6D_TG_Perturbation_DE.png"), p_D, width = 5.4, height = 4.2, dpi = 300)

# ==============================================================================
# Panel E: Conserved Reactome Pathway Enrichment Dotplot (unquoted-comma safe)
# ==============================================================================
parse_enrichr_safe <- function(path) {
  lines <- readLines(path, warn = FALSE)
  hdr <- strsplit(lines[1], ",")[[1]]
  out <- vector("list", length(lines) - 1L)
  for (i in seq_along(out)) {
    ln <- lines[i + 1L]
    # Split cleanly while repairing the known unquoted comma in "Rho GTPases, Miro GTPases"
    ln <- sub("Rho GTPases, Miro GTPases", "Rho GTPases / Miro GTPases", ln, fixed = TRUE)
    parts <- strsplit(ln, ",")[[1]]
    if (length(parts) > length(hdr)) {
      # Collapse extra commas inside Term (column 2)
      n_extra <- length(parts) - length(hdr)
      parts <- c(parts[1], paste(parts[2:(2 + n_extra)], collapse = "; "), parts[(3 + n_extra):length(parts)])
    }
    if (length(parts) == length(hdr)) {
      out[[i]] <- as.data.frame(as.list(parts), stringsAsFactors = FALSE)
      names(out[[i]]) <- hdr
    }
  }
  bind_rows(out)
}

enr_df <- parse_enrichr_safe(file.path(dat_dir, "Fig6C3_enrichr_plotted.csv")) %>%
  mutate(
    padj_num = as.numeric(padj),
    odds_num = as.numeric(Odds.Ratio),
    neg_log10_fdr = -log10(pmax(padj_num, 1e-30)),
    term_clean = str_remove(Term_short, "\\s*R-HSA-\\d+.*$"),
    panel_grp = paste0(str_to_title(species), " (", seed, ")")
  ) %>%
  filter(is.finite(neg_log10_fdr)) %>%
  group_by(panel_grp) %>%
  slice_max(neg_log10_fdr, n = 6, with_ties = FALSE) %>%
  ungroup()

p_E <- ggplot(enr_df, aes(x = neg_log10_fdr, y = reorder(term_clean, neg_log10_fdr))) +
  geom_segment(aes(x = 0, xend = neg_log10_fdr, yend = reorder(term_clean, neg_log10_fdr)),
               color = "#CBD5E1", linewidth = 0.65) +
  geom_point(aes(size = pmin(odds_num, 25), color = panel_grp), alpha = 0.92) +
  scale_color_manual(values = c(
    "Human (SLC25A38)" = COL_SLC,
    "Human (STAT6)"    = COL_ST6,
    "Mouse (mouse)"    = COL_TEAL
  ), name = "Co-expression seed") +
  scale_size_continuous(range = c(2.4, 5.8), name = "Odds ratio") +
  labs(
    title = "E  Conserved Reactome pathway enrichment",
    subtitle = "Vesicle trafficking & mitochondrial respiration across human/mouse TG",
    x = expression(-log[10]*"(FDR)"), y = NULL
  ) +
  theme_pub(8.5) +
  theme(axis.text.y = element_text(size = 7.4))

ggsave(file.path(out_dir, "Fig6E_Reactome_Dotplot.pdf"), p_E, width = 6.2, height = 4.6, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig6E_Reactome_Dotplot.png"), p_E, width = 6.2, height = 4.6, dpi = 300)

# ==============================================================================
# Panel F: Dual-Hub Neuron Co-Expression Ego Network (ggraph + igraph)
#   Audit lock: ONLY RAB6B is human-mouse conserved (1/20 top neighbors)
# ==============================================================================
edges_df <- fread(file.path(dat_dir, "Fig6C2_edges.csv"), data.table = FALSE) %>%
  mutate(
    source = as.character(source),
    target = as.character(target),
    pearson_r = as.numeric(pearson_r),
    # Verified audit lock: RAB6B is the sole conserved top-20 human-mouse bridge
    is_conserved = toupper(target) == "RAB6B" | toupper(source) == "RAB6B"
  )

if (has_pkg("igraph") && has_pkg("ggraph")) {
  suppressPackageStartupMessages({
    library(igraph)
    library(ggraph)
  })
  g <- graph_from_data_frame(edges_df, directed = FALSE)
  v_names <- V(g)$name
  V(g)$role <- case_when(
    v_names == "SLC25A38" ~ "Dual-core: SLC25A38",
    v_names == "STAT6"    ~ "Dual-core: STAT6",
    toupper(v_names) == "RAB6B" ~ "Conserved neighbor (RAB6B)",
    TRUE ~ "Human TG neighbor"
  )
  V(g)$deg <- igraph::degree(g)

  set.seed(42)
  p_F <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = pearson_r, color = is_conserved), alpha = 0.72, show.legend = TRUE) +
    scale_edge_width(range = c(0.45, 2.2), name = "Pearson r") +
    scale_edge_color_manual(values = c("FALSE" = "#94A3B8", "TRUE" = COL_PLUM),
                            labels = c("Human-only", "Human-mouse conserved"),
                            name = "Conservation") +
    geom_node_point(aes(fill = role, size = ifelse(role == "Human TG neighbor", 3.6, 7.5)),
                    shape = 21, color = "#0F172A", stroke = 0.55) +
    scale_size_identity() +
    scale_fill_manual(values = c(
      "Dual-core: SLC25A38"        = COL_SLC,
      "Dual-core: STAT6"           = COL_ST6,
      "Conserved neighbor (RAB6B)" = COL_PLUM,
      "Human TG neighbor"          = "#CBD5E1"
    ), name = "Node type") +
    geom_node_text(aes(label = name,
                       fontface = ifelse(role == "Human TG neighbor", "plain", "bold.italic"),
                       size = ifelse(role == "Human TG neighbor", 2.5, 3.3)),
                   repel = TRUE, max.overlaps = 40, color = "#0F172A", show.legend = FALSE) +
    labs(
      title = "F  Dual-hub TG neuronal co-expression ego network",
      subtitle = "SLC25A38 & STAT6 top co-expressed partners; RAB6B is the sole conserved human-mouse neighbor"
    ) +
    theme_void(base_size = 9) +
    theme(
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      plot.title = element_text(face = "bold", size = 10, color = "#0F172A", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8, color = "#475569", margin = margin(b = 6)),
      legend.position = "right"
    )
  ggsave(file.path(out_dir, "Fig6F_DualHub_EgoNetwork_ggraph.pdf"), p_F, width = 6.8, height = 5.0, device = cairo_pdf)
  ggsave(file.path(out_dir, "Fig6F_DualHub_EgoNetwork_ggraph.png"), p_F, width = 6.8, height = 5.0, dpi = 300)
} else {
  message("[Fig6F] igraph/ggraph not installed; skipping ggraph network.")
}

# ==============================================================================
# Panel G: Canonical ComplexHeatmap 52-Gene 100-Bin Cascade + Top/Bottom Curves
# ==============================================================================
bin_df <- fread(file.path(dat_dir, "Fig6C2_mouse_sensory_bin_matrix.csv"), data.table = FALSE)
genes_g <- bin_df[[1]]
mat_g   <- as.matrix(bin_df[, -1, drop = FALSE])
rownames(mat_g) <- genes_g
n_bins  <- ncol(mat_g)

# Order: dual core on top, then 50 downstream cascade genes ordered by peak bin
core_idx <- match(c("Slc25a38", "Stat6"), rownames(mat_g))
core_idx <- core_idx[!is.na(core_idx)]
rest_idx <- setdiff(seq_len(nrow(mat_g)), core_idx)
peak_rest <- apply(mat_g[rest_idx, , drop = FALSE], 1, which.max)
rest_idx <- rest_idx[order(peak_rest)]

mat_ord <- mat_g[c(core_idx, rest_idx), , drop = FALSE]
row_grp <- factor(c(rep("Dual-core", length(core_idx)), rep("Downstream cascade (n=50)", length(rest_idx))),
                  levels = c("Dual-core", "Downstream cascade (n=50)"))

core_slc <- as.numeric(mat_g["Slc25a38", ])
core_st6 <- as.numeric(mat_g["Stat6", ])
rest_mat <- mat_g[rest_idx, , drop = FALSE]
rest_mu  <- colMeans(rest_mat, na.rm = TRUE)
rest_sd  <- apply(rest_mat, 2, sd, na.rm = TRUE)
rest_lo  <- pmax(0, rest_mu - rest_sd)
rest_hi  <- pmin(1, rest_mu + rest_sd)

if (has_pkg("ComplexHeatmap") && has_pkg("circlize")) {
  suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
  })
  col_fun_g <- colorRamp2(c(0, 0.25, 0.55, 0.80, 1.0),
                          c("#F8FAFC", "#CBDCEB", "#6F9AC7", "#2F5B97", "#142B52"))

  # Top annotation: Slc25a38 & Stat6 dual-core synchronized trajectory (co-peak bin 77/100)
  top_ha <- HeatmapAnnotation(
    `Dual-core\n(Slc25a38 & Stat6)` = anno_lines(
      cbind(Slc25a38 = core_slc, Stat6 = core_st6),
      gp = gpar(col = c(COL_SLC, COL_ST6), lwd = 2.0),
      add_points = FALSE, smooth = FALSE, ylim = c(0, 1.05),
      axis_param = list(at = c(0, 0.5, 1), gp = gpar(fontsize = 7))
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 7.5, fontface = "bold", col = "#0F172A"),
    height = unit(2.2, "cm")
  )

  # Bottom annotation: 50-gene downstream cascade Mean +/- 1 SD (peak bin 92/100)
  bot_ha <- HeatmapAnnotation(
    `50-gene wave\n(Mean +/- 1 SD)` = anno_lines(
      cbind(Mean = rest_mu, Upper = rest_hi, Lower = rest_lo),
      gp = gpar(col = c(COL_NAVY, "#94A3B8", "#94A3B8"),
                lwd = c(2.0, 0.9, 0.9), lty = c(1, 2, 2)),
      add_points = FALSE, smooth = FALSE, ylim = c(0, 1.05),
      axis_param = list(at = c(0, 0.5, 1), gp = gpar(fontsize = 7))
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 7.5, fontface = "bold", col = "#0F172A"),
    height = unit(2.2, "cm")
  )

  ht_g <- Heatmap(
    mat_ord,
    name = "Scaled expr\n(0-1)",
    col = col_fun_g,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = row_grp,
    row_gap = unit(2.2, "mm"),
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_side = "left",
    row_names_gp = gpar(
      fontsize = ifelse(rownames(mat_ord) %in% c("Slc25a38", "Stat6"), 7.8, 5.2),
      fontface = ifelse(rownames(mat_ord) %in% c("Slc25a38", "Stat6"), "bold.italic", "italic"),
      col = ifelse(rownames(mat_ord) == "Slc25a38", COL_SLC,
                   ifelse(rownames(mat_ord) == "Stat6", COL_ST6, "#334155"))
    ),
    row_title_gp = gpar(fontsize = 8, fontface = "bold", col = "#0F172A"),
    top_annotation = top_ha,
    bottom_annotation = bot_ha,
    column_title = "G  Sensory neuron pseudotime cascade (100 bins: Dual-core peak bin 77 -> 50-gene peak bin 92)",
    column_title_gp = gpar(fontsize = 9.5, fontface = "bold", col = "#0F172A"),
    border = TRUE,
    heatmap_legend_param = list(at = c(0, 0.5, 1), title_gp = gpar(fontsize = 8, fontface = "bold"))
  )

  cairo_pdf(file.path(out_dir, "Fig6G_Cascade_ComplexHeatmap.pdf"), width = 7.4, height = 8.4)
  draw(ht_g, heatmap_legend_side = "right")
  dev.off()
  png(file.path(out_dir, "Fig6G_Cascade_ComplexHeatmap.png"), width = 7.4, height = 8.4, units = "in", res = 300, type = "cairo")
  draw(ht_g, heatmap_legend_side = "right")
  dev.off()
} else {
  message("[Fig6G] ComplexHeatmap/circlize not installed; skipping ComplexHeatmap cascade.")
}

# ==============================================================================
# Panel H: CellChat 2.x Global Weight Bar + Differential Chord Diagrams + L-R Bubbles
# ==============================================================================
cc_df <- fread(file.path(dat_dir, "Fig6D_CellChat_mouse_all.csv"), data.table = FALSE)
cc_df$prob <- as.numeric(cc_df$prob)

# 1) Global CellChat communication weight bar chart (Naive 231.8 -> IS 182.5 -> CSD 122.1)
wt_sum <- cc_df %>%
  group_by(group) %>%
  summarise(total_weight = sum(prob, na.rm = TRUE), n_lr = n(), .groups = "drop") %>%
  mutate(
    group = factor(group, levels = c("Naive", "IS", "CSD")),
    naive_wt = total_weight[group == "Naive"][1],
    pct_delta = ifelse(group == "Naive", "Ref", sprintf("%+.1f%%", 100 * (total_weight - naive_wt) / naive_wt)),
    lbl = sprintf("%.1f\n(%s; n=%s)", total_weight, pct_delta, scales::comma(n_lr))
  )

p_H_bar <- ggplot(wt_sum, aes(x = group, y = total_weight, fill = group)) +
  geom_col(width = 0.58, color = "#0F172A", linewidth = 0.45) +
  geom_text(aes(label = lbl), vjust = -0.25, size = 2.6, fontface = "bold", color = "#0F172A") +
  scale_fill_manual(values = c("Naive" = "#64748B", "IS" = COL_ST6, "CSD" = COL_SLC)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(
    title = "H1  Global CellChat weight",
    subtitle = "Progressive TG signaling attenuation",
    x = NULL, y = "Sum of L-R interaction prob."
  ) +
  theme_pub(8.5) +
  theme(legend.position = "none")

ggsave(file.path(out_dir, "Fig6H1_CellChat_GlobalWeight.pdf"), p_H_bar, width = 3.8, height = 3.8, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig6H1_CellChat_GlobalWeight.png"), p_H_bar, width = 3.8, height = 3.8, dpi = 300)

# 2) Differential CellChat Chord Diagrams via circlize::chordDiagram (IS vs Naive & CSD vs Naive)
if (has_pkg("circlize")) {
  suppressPackageStartupMessages(library(circlize))

  # Aggregate source -> target total weight per group
  agg_st <- cc_df %>%
    group_by(group, source, target) %>%
    summarise(w = sum(prob, na.rm = TRUE), .groups = "drop")

  # Keep top 10 most active cell types for crisp legibility
  top_cells <- agg_st %>%
    group_by(source) %>% summarise(tw = sum(w), .groups = "drop") %>%
    slice_max(tw, n = 10) %>% pull(source)

  draw_diff_chord <- function(cond_name, out_base) {
    df_ref <- agg_st %>% filter(group == "Naive", source %in% top_cells, target %in% top_cells)
    df_tst <- agg_st %>% filter(group == cond_name, source %in% top_cells, target %in% top_cells)
    diff_df <- full_join(df_ref, df_tst, by = c("source", "target"), suffix = c("_ref", "_tst")) %>%
      mutate(
        w_ref = replace_na(w_ref, 0),
        w_tst = replace_na(w_tst, 0),
        delta = w_tst - w_ref,
        abs_d = abs(delta)
      ) %>%
      filter(abs_d > quantile(abs_d, 0.55, na.rm = TRUE)) %>%
      mutate(link_col = ifelse(delta >= 0, scales::alpha(COL_ST6, 0.72), scales::alpha(COL_SLC, 0.72)))

    cell_cols <- setNames(
      colorRampPalette(c("#3B6EB5", "#619C90", "#A3A67D", "#C95B5B", "#62356E", "#6888A8"))(length(top_cells)),
      top_cells
    )

    render_one <- function() {
      circos.clear()
      circos.par(gap.after = 3, start.degree = 90)
      chordDiagram(
        x = diff_df[, c("source", "target", "abs_d")],
        grid.col = cell_cols,
        col = diff_df$link_col,
        directional = 1,
        direction.type = "arrows",
        link.arr.type = "big.arrow",
        link.arr.length = 0.08,
        annotationTrack = "grid",
        preAllocateTracks = list(track.height = 0.18)
      )
      circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
        sn <- get.cell.meta.data("sector.index")
        xlim <- get.cell.meta.data("xlim")
        ylim <- get.cell.meta.data("ylim")
        circos.text(mean(xlim), ylim[1] + 0.15, sn, facing = "clockwise",
                    niceFacing = TRUE, adj = c(0, 0.5), cex = 0.72, font = 2)
      }, bg.border = NA)
      title(main = sprintf("H  CellChat Differential Signaling (%s vs Naive)\nRed = Increased | Blue = Decreased", cond_name),
            cex.main = 0.95, font.main = 2)
      circos.clear()
    }

    cairo_pdf(file.path(out_dir, paste0(out_base, ".pdf")), width = 5.4, height = 5.4)
    render_one()
    dev.off()
    png(file.path(out_dir, paste0(out_base, ".png")), width = 5.4, height = 5.4, units = "in", res = 300, type = "cairo")
    render_one()
    dev.off()
  }

  draw_diff_chord("IS",  "Fig6H2_CellChat_DiffChord_IS_vs_Naive")
  draw_diff_chord("CSD", "Fig6H3_CellChat_DiffChord_CSD_vs_Naive")
} else {
  message("[Fig6H] circlize not installed; skipping differential CellChat chord diagrams.")
}

# 3) Top NP/PEP-linked Pathway Summary Bubble Plot across Naive / IS / CSD
pw_df <- fread(file.path(dat_dir, "Fig6D_CellChat_mouse_pathway_summary.csv"), data.table = FALSE)
top_pws <- pw_df %>%
  group_by(pathway_name) %>%
  summarise(tot_lr = sum(n_lr), .groups = "drop") %>%
  slice_max(tot_lr, n = 14) %>%
  pull(pathway_name)

pw_plot <- pw_df %>%
  filter(pathway_name %in% top_pws) %>%
  mutate(
    group = factor(group, levels = c("Naive", "IS", "CSD")),
    pathway_name = factor(pathway_name, levels = rev(top_pws))
  )

p_H_bub <- ggplot(pw_plot, aes(x = group, y = pathway_name)) +
  geom_point(aes(size = n_lr, fill = mean_prob), shape = 21, color = "#0F172A", stroke = 0.4) +
  scale_fill_gradient(low = "#E2ECF7", high = COL_NAVY, name = "Mean prob.") +
  scale_size_continuous(range = c(2.0, 6.2), name = "L-R pairs") +
  labs(
    title = "H4  Top TG CellChat signaling pathways (N / I / C)",
    subtitle = "Pathway L-R count & mean communication probability",
    x = NULL, y = NULL
  ) +
  theme_pub(8.5) +
  theme(axis.text.y = element_text(size = 7.6, face = "bold"))

ggsave(file.path(out_dir, "Fig6H4_CellChat_PathwayBubbles.pdf"), p_H_bub, width = 4.6, height = 5.0, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig6H4_CellChat_PathwayBubbles.png"), p_H_bub, width = 4.6, height = 5.0, dpi = 300)

message("[DONE] Figure 6 canonical R panels written to: ", out_dir)
