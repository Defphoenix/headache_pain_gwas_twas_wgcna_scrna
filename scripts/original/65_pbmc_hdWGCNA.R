#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Historical filename only. This is PBMC metacell WGCNA:
# SampleID x celltype_coarse mean log1p, then WGCNA::blockwiseModules.
# It does not call the hdWGCNA R package. The live script is
# scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R.
# The input folder name 10_hdWGCNA is the historical export directory.
suppressPackageStartupMessages({
  library(Matrix)
  library(WGCNA)
  library(ggplot2)
})
allowWGCNAThreads()
options(stringsAsFactors = FALSE)

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
out_root <- Sys.getenv("MIGRAINE_OUT_ROOT", unset = "")
IN <- file.path(ROOT, "data/08_results/22_scRNA_GSE269117/10_hdWGCNA/00_seurat_input")
if (nzchar(out_root)) {
  OUT <- file.path(out_root, "pbmc_metacell_wgcna_archived")
  FIG5 <- file.path(out_root, "fig_exports/Fig5G_wgcna/scRNA")
} else {
  OUT <- file.path(ROOT, "data/08_results/22_scRNA_GSE269117/10_hdWGCNA")
  FIG5 <- file.path(ROOT, "fig_exports/Fig5G_wgcna/scRNA")
}
dir.create(file.path(OUT, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(FIG5, recursive = TRUE, showWarnings = FALSE)

GENES11 <- c(
  "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "LYVE1", "REEP3",
  "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1", "LRP1"
)

has_hd <- requireNamespace("hdWGCNA", quietly = TRUE)
has_seurat <- requireNamespace("Seurat", quietly = TRUE)
message("PBMC metacell WGCNA. hdWGCNA R package is not called. namespace present=", has_hd, " Seurat=", has_seurat)

message("[1] load MTX")
counts <- readMM(file.path(IN, "counts.mtx"))
genes <- read.delim(file.path(IN, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)[, 1]
meta <- read.delim(file.path(IN, "metadata.tsv"), stringsAsFactors = FALSE, row.names = 1)
stopifnot(nrow(counts) == length(genes), ncol(counts) == nrow(meta))
rownames(counts) <- make.unique(genes)
colnames(counts) <- rownames(meta)
meta$celltype_coarse <- as.character(meta$celltype_coarse)
meta$SampleID <- as.character(meta$SampleID)
meta$Contrast <- as.character(meta$Contrast)

# Keep primary contrast cells for trait clarity (still build metacells on all with SampleID)
message("[2] build metacells: SampleID × celltype_coarse (mean log1p)")
# subsample per group for speed/memory
set.seed(1)
max_per <- 800L
keep_idx <- unlist(lapply(split(seq_len(nrow(meta)), paste(meta$SampleID, meta$celltype_coarse, sep = "||")), function(ix) {
  if (length(ix) > max_per) sample(ix, max_per) else ix
}))
counts <- as(counts[, keep_idx], "dgCMatrix")
meta <- meta[keep_idx, , drop = FALSE]

# log1p normalize per cell (library size)
cs <- Matrix::colSums(counts)
cs[cs == 0] <- 1
# scale columns then log1p
norm <- counts %*% Matrix::Diagonal(x = 1e4 / as.numeric(cs))
norm@x <- log1p(norm@x)
norm <- as(norm, "dgCMatrix")

groups <- paste(meta$SampleID, meta$celltype_coarse, sep = "||")
ug <- unique(groups)
# require >= 20 cells
tab <- table(groups)
ug <- names(tab)[tab >= 20]
message("  metacell groups=", length(ug))

mc_mat <- sapply(ug, function(g) {
  ix <- which(groups == g)
  Matrix::rowMeans(norm[, ix, drop = FALSE])
})
# genes × metacells
mc_mat <- as.matrix(mc_mat)
mc_meta <- do.call(rbind, strsplit(ug, "\\|\\|", perl = TRUE))
mc_meta <- data.frame(SampleID = mc_meta[, 1], celltype_coarse = mc_meta[, 2],
                      metacell_id = ug, stringsAsFactors = FALSE)
# attach Contrast from any cell of that sample
samp2c <- unique(meta[, c("SampleID", "Contrast")])
mc_meta <- merge(mc_meta, samp2c, by = "SampleID", all.x = TRUE, sort = FALSE)
rownames(mc_mat) <- rownames(counts)

# variable genes across metacells + force-include core genes
vars <- apply(mc_mat, 1, var)
n_top <- min(3000L, sum(vars > 0))
keep_g <- order(vars, decreasing = TRUE)[seq_len(n_top)]
force_g <- which(rownames(mc_mat) %in% GENES11)
keep_g <- unique(c(force_g, keep_g))
datExpr0 <- t(mc_mat[keep_g, , drop = FALSE]) # metacells × genes
message("  forced core genes present: ",
        paste(intersect(GENES11, colnames(datExpr0)), collapse = ","))
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
datExpr <- as.data.frame(datExpr0[gsg$goodSamples, gsg$goodGenes])
mc_meta <- mc_meta[match(rownames(datExpr), mc_meta$metacell_id), ]
stopifnot(all(mc_meta$metacell_id == rownames(datExpr)))
message("  metacells=", nrow(datExpr), " genes=", ncol(datExpr))
write.table(mc_meta, file.path(OUT, "metacell_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("[3] soft threshold")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 5)
write.csv(sft$fitIndices, file.path(OUT, "soft_threshold_fit.csv"), row.names = FALSE)
png(file.path(OUT, "plots/01_soft_threshold.png"), width = 1100, height = 500, res = 120)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free R^2", type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2], labels = powers, col = "red")
abline(h = 0.8, col = "blue")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5], xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")
dev.off()
file.copy(file.path(OUT, "plots/01_soft_threshold.png"), file.path(FIG5, "01_soft_threshold.png"), overwrite = TRUE)

power <- sft$powerEstimate
if (is.na(power)) {
  fit <- sft$fitIndices
  r2 <- -sign(fit[, 3]) * fit[, 2]
  ok <- which(r2 >= 0.8)
  power <- if (length(ok)) fit$Power[ok[1]] else 6
}
message("  power=", power)
writeLines(as.character(power), file.path(OUT, "chosen_power.txt"))

message("[4] blockwiseModules on metacells")
net <- blockwiseModules(
  datExpr, power = power, networkType = "signed", TOMType = "signed",
  minModuleSize = 20, mergeCutHeight = 0.25, numericLabels = TRUE,
  pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 3
)
saveRDS(net, file.path(OUT, "net_blockwise.rds"))
moduleColors <- labels2colors(net$colors)
names(moduleColors) <- colnames(datExpr)
MEs <- orderMEs(net$MEs)

gene_module <- data.frame(gene = colnames(datExpr), module_label = net$colors,
                          module_color = moduleColors, stringsAsFactors = FALSE)
write.table(gene_module, file.path(OUT, "gene_module.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

png(file.path(OUT, "plots/02_dendrogram_modules.png"), width = 1400, height = 700, res = 120)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "PBMC metacell WGCNA dendrogram and modules")
dev.off()
file.copy(file.path(OUT, "plots/02_dendrogram_modules.png"), file.path(FIG5, "02_dendrogram_modules.png"), overwrite = TRUE)

message("[5] module–trait: Contrast + celltype fractions proxy")
# Contrast dummy on metacells
mc_meta$Contrast <- factor(mc_meta$Contrast, levels = c("HC", "MI_VM", "MD"))
# focus HC vs MI_VM
keep_t <- mc_meta$Contrast %in% c("HC", "MI_VM")
trait <- model.matrix(~ 0 + Contrast, data = mc_meta)
colnames(trait) <- gsub("^Contrast", "", colnames(trait))
# also one-hot top cell types
ct <- model.matrix(~ 0 + celltype_coarse, data = mc_meta)
colnames(ct) <- gsub("^celltype_coarse", "ct_", colnames(ct))
trait2 <- cbind(trait, ct)

nSamples <- nrow(datExpr)
moduleTraitCor <- cor(MEs, trait2, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
write.table(cbind(module = rownames(moduleTraitCor), as.data.frame(moduleTraitCor)),
            file.path(OUT, "module_trait_cor.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(module = rownames(moduleTraitPvalue), as.data.frame(moduleTraitPvalue)),
            file.path(OUT, "module_trait_pval.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# grid heatmap for Contrast columns only (cleaner)
trait_c <- trait2[, colnames(trait), drop = FALSE]
cor_c <- cor(MEs, trait_c, use = "p")
pval_c <- corPvalueStudent(cor_c, nSamples)
textMatrix <- paste(signif(cor_c, 2), "\n(", signif(pval_c, 1), ")", sep = "")
dim(textMatrix) <- dim(cor_c)
png(file.path(OUT, "plots/03_module_trait_heatmap.png"), width = 800, height = 1100, res = 120)
par(mar = c(8, 10, 3, 3))
labeledHeatmap(Matrix = cor_c, xLabels = colnames(trait_c), yLabels = names(MEs),
               ySymbols = names(MEs), colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textMatrix, setStdMargins = FALSE, cex.text = 0.55,
               zlim = c(-1, 1), main = "Module–Contrast (PBMC metacell WGCNA)")
dev.off()
file.copy(file.path(OUT, "plots/03_module_trait_heatmap.png"),
          file.path(FIG5, "03_module_trait_heatmap.png"), overwrite = TRUE)

# full trait grid (contrast + celltype) — the "格子" overview
png(file.path(OUT, "plots/03b_module_trait_full_grid.png"), width = 1400, height = 1100, res = 120)
par(mar = c(10, 10, 3, 2))
textFull <- paste(signif(moduleTraitCor, 1))
dim(textFull) <- dim(moduleTraitCor)
labeledHeatmap(Matrix = moduleTraitCor, xLabels = colnames(trait2), yLabels = names(MEs),
               ySymbols = names(MEs), colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textFull, setStdMargins = FALSE, cex.text = 0.35,
               zlim = c(-1, 1), main = "Module–trait grid (Contrast + cell type)")
dev.off()
file.copy(file.path(OUT, "plots/03b_module_trait_full_grid.png"),
          file.path(FIG5, "03b_module_trait_full_grid.png"), overwrite = TRUE)

me_df <- data.frame(metacell_id = rownames(datExpr), mc_meta, MEs, check.names = FALSE)
write.table(me_df, file.path(OUT, "module_eigengenes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("[6] kME + core genes")
modNames <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
names(geneModuleMembership) <- paste0("kME", modNames)
kme <- data.frame(gene = colnames(datExpr), module_color = moduleColors, geneModuleMembership, check.names = FALSE)
write.table(kme, file.path(OUT, "gene_kME.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

abs_k <- abs(as.matrix(kme[, grepl("^kME", names(kme))]))
rownames(abs_k) <- kme$gene
core_rows <- lapply(GENES11, function(g) {
  if (!g %in% kme$gene) {
    return(data.frame(gene = g, in_network = FALSE, module_color = NA, module_label = NA,
                      best_kME_module = NA, best_kME = NA, stringsAsFactors = FALSE))
  }
  gm <- gene_module[gene_module$gene == g, ]
  best <- names(which.max(abs_k[g, ]))
  data.frame(gene = g, in_network = TRUE, module_color = gm$module_color,
             module_label = gm$module_label, best_kME_module = sub("^kME", "", best),
             best_kME = abs_k[g, best] * sign(kme[kme$gene == g, best]),
             stringsAsFactors = FALSE)
})
core_tab <- do.call(rbind, core_rows)
write.table(core_tab, file.path(OUT, "core_genes_module_membership.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(core_tab, file.path(FIG5, "core_genes_module_membership.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sizes <- as.data.frame(table(moduleColors))
names(sizes) <- c("module_color", "n_genes")
write.table(sizes, file.path(OUT, "module_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
  "# PBMC metacell WGCNA",
  "- method: SampleID x celltype metacell means, then WGCNA::blockwiseModules",
  "- The hdWGCNA R package is not called.",
  paste0("- hdWGCNA namespace present but unused: ", has_hd),
  paste0("- power=", power, " genes=", ncol(datExpr), " metacells=", nrow(datExpr)),
  "- traits: Contrast (HC/MI_VM/MD) + celltype"
), file.path(OUT, "README.md"))

message("DONE PBMC WGCNA → ", OUT)
