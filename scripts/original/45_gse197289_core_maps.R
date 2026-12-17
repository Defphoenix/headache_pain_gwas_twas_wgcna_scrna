#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Convert GSE197289 snRNA (human, optional mouse) RDS → sparse MTX + run core-gene maps.
# RDS files are double-gzipped in GEO download; decompress twice then readRDS.

suppressPackageStartupMessages({
  library(Matrix)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
IN_H <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_human")
IN_M <- file.path(ROOT, "data/09_scRNA/GSE197289/snRNA_mouse")
OUT <- file.path(ROOT, "data/08_results/23_scRNA_GSE197289")
PANEL <- file.path(ROOT, "data/08_results/21_core_story_MR/core_panel.tsv")
CAND <- file.path(ROOT, "data/08_results/07_candidates/MIGRAINE.candidates.tsv")

dir.create(file.path(OUT, "00_converted"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "01_core_maps"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "objects"), recursive = TRUE, showWarnings = FALSE)

core <- read.delim(PANEL, stringsAsFactors = FALSE)
genes9 <- core$gene_symbol
genes34 <- read.delim(CAND, stringsAsFactors = FALSE)$gene_symbol

decompress_rds <- function(gz_path, out_rds) {
  if (file.exists(out_rds) && file.info(out_rds)$size > 1e6) {
    message("reuse ", out_rds)
    return(out_rds)
  }
  # double gzip → plain RDS
  cmd <- sprintf("gunzip -c %s | gunzip -c > %s", shQuote(gz_path), shQuote(out_rds))
  message("decompress: ", cmd)
  system(cmd)
  stopifnot(file.exists(out_rds))
  out_rds
}

summarize_expr <- function(mat, meta, genes, label) {
  present <- intersect(genes, rownames(mat))
  missing <- setdiff(genes, rownames(mat))
  message(label, ": present ", length(present), "/", length(genes),
          if (length(missing)) paste0(" missing=", paste(missing, collapse = ", ")) else "")

  # cell type column
  ct_col <- NULL
  for (c in c("subtype", "class", "celltype", "cell_type")) {
    if (c %in% colnames(meta)) { ct_col <- c; break }
  }
  if (is.null(ct_col)) stop("no celltype column in meta")

  # align barcodes
  # meta V1 often = barcode
  bc <- if ("V1" %in% colnames(meta)) as.character(meta$V1) else rownames(meta)
  if (is.null(colnames(mat))) stop("matrix has no colnames")
  common <- intersect(colnames(mat), bc)
  message(label, ": shared barcodes ", length(common))
  mat <- mat[, common, drop = FALSE]
  meta <- meta[match(common, bc), , drop = FALSE]
  ct <- as.character(meta[[ct_col]])

  rows <- list()
  for (g in genes) {
    if (!(g %in% rownames(mat))) {
      rows[[length(rows) + 1]] <- data.frame(
        gene = g, present = 0, celltype = NA, mean_expr = NA, pct_expr = NA, n_cells = 0,
        stringsAsFactors = FALSE
      )
      next
    }
    v <- as.numeric(mat[g, ])
    for (u in sort(unique(ct))) {
      idx <- which(ct == u)
      vv <- v[idx]
      rows[[length(rows) + 1]] <- data.frame(
        gene = g, present = 1, celltype = u,
        mean_expr = mean(vv), pct_expr = mean(vv > 0) * 100, n_cells = length(vv),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  attr(out, "ct_col") <- ct_col
  out
}

run_species <- function(species, indir, gene_map = NULL) {
  message("==== ", species, " ====")
  rds_gz <- list.files(indir, pattern = "raw_counts\\.RDS\\.gz$", full.names = TRUE)[1]
  meta_gz <- list.files(indir, pattern = "barcode_meta\\.csv\\.gz$", full.names = TRUE)[1]
  stopifnot(file.exists(rds_gz), file.exists(meta_gz))

  plain <- file.path(OUT, "00_converted", paste0(species, "_counts.rds"))
  decompress_rds(rds_gz, plain)
  message("readRDS ...")
  mat <- readRDS(plain)
  message("class=", paste(class(mat), collapse = "/"), " dim=", paste(dim(mat), collapse = "x"))

  meta <- read.csv(meta_gz, stringsAsFactors = FALSE)
  message("meta rows=", nrow(meta), " cols=", paste(colnames(meta), collapse = ","))

  genes <- genes9
  genes34_use <- genes34
  if (!is.null(gene_map)) {
    # mouse: map human→mouse symbols if provided; else simple lowercase first capital
    genes <- ifelse(genes9 %in% names(gene_map), unname(gene_map[genes9]),
                    paste0(substr(tolower(genes9), 1, 1), substring(genes9, 2)))
    names(genes) <- genes9
    genes34_use <- paste0(substr(tolower(genes34), 1, 1), substring(genes34, 2))
  }

  gct <- summarize_expr(mat, meta, unique(as.character(genes)), species)
  write.table(gct, file.path(OUT, "01_core_maps", paste0(species, "_core9_gene_by_celltype.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # heatmap pct
  if (any(gct$present == 1)) {
    wide <- reshape(gct[gct$present == 1, c("gene", "celltype", "pct_expr")],
                    idvar = "gene", timevar = "celltype", direction = "wide")
    write.table(wide, file.path(OUT, "01_core_maps", paste0(species, "_core9_pct_wide.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }

  # best celltype per gene
  best <- do.call(rbind, lapply(split(gct, gct$gene), function(d) {
    d2 <- d[!is.na(d$pct_expr), ]
    if (!nrow(d2) || max(d2$present) == 0) {
      return(data.frame(gene = d$gene[1], present = 0, best_pct = NA, best_celltype = NA))
    }
    i <- which.max(d2$pct_expr)
    data.frame(gene = d2$gene[i], present = 1, best_pct = d2$pct_expr[i],
               best_celltype = d2$celltype[i], stringsAsFactors = FALSE)
  }))
  write.table(best, file.path(OUT, "01_core_maps", paste0(species, "_core9_best_celltype.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # 34-gene supplement (best only to save time)
  g34 <- summarize_expr(mat, meta, unique(as.character(genes34_use)), paste0(species, "_34"))
  best34 <- do.call(rbind, lapply(split(g34, g34$gene), function(d) {
    d2 <- d[!is.na(d$pct_expr), ]
    if (!nrow(d2) || max(d2$present) == 0) {
      return(data.frame(gene = d$gene[1], present = 0, best_pct = NA, best_celltype = NA))
    }
    i <- which.max(d2$pct_expr)
    data.frame(gene = d2$gene[i], present = 1, best_pct = d2$pct_expr[i],
               best_celltype = d2$celltype[i], stringsAsFactors = FALSE)
  }))
  write.table(best34, file.path(OUT, "01_core_maps", paste0(species, "_panel34_best_celltype.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # class-level composition
  if ("class" %in% colnames(meta)) {
    tab <- as.data.frame(table(class = meta$class), stringsAsFactors = FALSE)
    write.table(tab, file.path(OUT, "01_core_maps", paste0(species, "_class_counts.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
  invisible(list(mat = mat, meta = meta, best = best))
}

# human first
h <- run_species("human", IN_H)

# mouse: Title-case ortholog symbols (Phactr1, Slc25a38, ...)
to_mouse <- function(g) paste0(toupper(substr(g, 1, 1)), tolower(substring(g, 2)))
mouse_map <- setNames(to_mouse(genes9), genes9)
m <- tryCatch(run_species("mouse", IN_M, gene_map = mouse_map), error = function(e) {
  message("mouse failed: ", e$message)
  NULL
})

writeLines(c(
  "# 23_scRNA_GSE197289",
  "",
  "Trigeminal ganglion snRNA (Yang/Renthal 2022).",
  "Inputs from `data/09_scRNA/GSE197289/` only.",
  "",
  "## Outputs",
  "- `01_core_maps/human_core9_*`",
  "- `01_core_maps/mouse_core9_*` (ortholog symbol heuristic)",
  "- `00_converted/*_counts.rds` (decompressed once)"
), file.path(OUT, "README.md"))

message("OK GSE197289 core maps → ", OUT)
