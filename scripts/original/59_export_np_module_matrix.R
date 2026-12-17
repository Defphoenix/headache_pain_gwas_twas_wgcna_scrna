#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Read-only counts. Writes the NP sample matrix used by scripts 60 and 61.
suppressPackageStartupMessages(library(Matrix))

root <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
mat <- readRDS(file.path(root, "data/08_results/23_scRNA_GSE197289/00_converted/mouse_counts.rds"))
meta <- read.csv(gzfile(file.path(root, "data/09_scRNA/GSE197289/snRNA_mouse/GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz")))
out_dir <- file.path(root, "data/08_results/25_keygene_mechanism/07_prespecified_modules/inputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- file.path(out_dir, "np_logcpm.tsv")

bc <- meta$V1
stopifnot(all(bc %in% colnames(mat)))
meta <- meta[match(colnames(mat), meta$V1), ]
np <- meta$subtype == "NP" & meta$model %in% c("Naive", "IS", "CSD")
sub <- mat[, np, drop = FALSE]
md <- meta[np, ]
samples <- unique(md$sample_name)
message("NP cells ", ncol(sub), " samples ", length(samples))

genes <- rownames(sub)
lib <- Matrix::colSums(sub)
keep_g <- Matrix::rowSums(sub) > 0
sub <- sub[keep_g, , drop = FALSE]
genes <- rownames(sub)

agg <- sapply(samples, function(s) {
  ix <- which(md$sample_name == s)
  Matrix::rowSums(sub[, ix, drop = FALSE])
})
colnames(agg) <- samples
# logCPM
lib <- colSums(agg)
logcpm <- log2(sweep(agg, 2, lib, "/") * 1e6 + 1)
models <- sapply(samples, function(s) unique(md$model[md$sample_name == s])[1])
meta_out <- data.frame(sample_name = samples, model = models)
write.table(meta_out, file.path(out_dir, "np_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = rownames(logcpm), logcpm, check.names = FALSE),
            out, sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", out, " genes ", nrow(logcpm))
