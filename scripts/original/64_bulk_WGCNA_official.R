#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Official R WGCNA for PRJEB40032 PBMC (Control / Interictal / Ictal).
# Outputs → 08_results/19_bulk_network/02_WGCNA_official/ + Fig5G_wgcna/
suppressPackageStartupMessages({
  library(WGCNA)
  library(matrixStats)
})
allowWGCNAThreads()
options(stringsAsFactors = FALSE)

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
out_root <- Sys.getenv("MIGRAINE_OUT_ROOT", unset = "")
IN <- file.path(ROOT, "data/07_WGCNA/PRJEB40032")
if (nzchar(out_root)) {
  OUT <- file.path(out_root, "bulk_wgcna")
  FIG5 <- file.path(out_root, "fig_exports/Fig5G_wgcna/bulk")
} else {
  OUT <- file.path(ROOT, "data/08_results/19_bulk_network/02_WGCNA_official")
  FIG5 <- file.path(ROOT, "fig_exports/Fig5G_wgcna/bulk")
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG5, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "plots"), recursive = TRUE, showWarnings = FALSE)

GENES11 <- c(
  "PHACTR1", "CFDP1", "STAT6", "SLC25A38", "LYVE1", "REEP3",
  "ILRUN", "POLR3H", "SOX7", "DTD1", "BCAR1", "LRP1"
)

message("[1] load counts + clinical")
clin <- read.delim(file.path(IN, "clinical.corrected.tsv"), stringsAsFactors = FALSE)
counts <- read.delim(file.path(IN, "counts.raw.tsv.gz"), check.names = FALSE, row.names = 1)
# samples as columns
stopifnot(all(clin$SampleID %in% colnames(counts)))
counts <- counts[, clin$SampleID]
clin$Condition <- factor(clin$Condition, levels = c("Control", "Interictal", "Ictal"))

# gene id → symbol if ensembl
gene_ids <- rownames(counts)
is_ens <- grepl("^ENSG", gene_ids[1])
symbols <- gene_ids
if (is_ens) {
  map_f <- file.path(ROOT, "data/08_results/19_bulk_network/03_pathway/ensembl_to_symbol.tsv")
  if (file.exists(map_f)) {
    mp <- read.delim(map_f, stringsAsFactors = FALSE)
    # expect columns like gene_id / symbol
    idcol <- intersect(c("gene_id", "ensembl_id", "ENSEMBL"), names(mp))[1]
    sycol <- intersect(c("symbol", "gene_symbol", "SYMBOL", "external_gene_name"), names(mp))[1]
    if (!is.na(idcol) && !is.na(sycol)) {
      m <- setNames(mp[[sycol]], mp[[idcol]])
      symbols <- ifelse(!is.na(m[gene_ids]) & m[gene_ids] != "", m[gene_ids], gene_ids)
    }
  }
}

message("[2] filter + log2(CPM+1)")
keep <- rowSums(counts >= 1) >= 5 & rowSums(counts) >= 10
counts <- counts[keep, ]
symbols <- symbols[keep]
lib <- colSums(counts)
lcpm <- log2(sweep(as.matrix(counts), 2, lib, "/") * 1e6 + 1)

# top variable genes + force-include core symbols
vars <- rowVars(lcpm)
n_top <- min(5000L, nrow(lcpm))
ord <- order(vars, decreasing = TRUE)[seq_len(n_top)]
sym_all <- as.character(symbols)
force_idx <- which(sym_all %in% GENES11)
ord <- unique(c(force_idx, ord))
datExpr0 <- t(lcpm[ord, , drop = FALSE]) # samples × genes
colnames(datExpr0) <- make.unique(as.character(symbols[ord]))
message("  forced core genes present: ",
        paste(intersect(GENES11, colnames(datExpr0)), collapse = ","))
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
}
datExpr <- as.data.frame(datExpr0)
sample_ids <- rownames(datExpr)
clin <- clin[match(sample_ids, clin$SampleID), ]
stopifnot(all(clin$SampleID == sample_ids))
message("  samples=", nrow(datExpr), " genes=", ncol(datExpr))

message("[3] soft threshold")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 5)
saveRDS(sft, file.path(OUT, "soft_threshold.rds"))
write.csv(sft$fitIndices, file.path(OUT, "soft_threshold_fit.csv"), row.names = FALSE)

png(file.path(OUT, "plots/01_soft_threshold.png"), width = 1100, height = 500, res = 120)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.9, col = "red")
abline(h = 0.8, col = "blue")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = 0.9, col = "red")
dev.off()
file.copy(file.path(OUT, "plots/01_soft_threshold.png"),
          file.path(FIG5, "01_soft_threshold.png"), overwrite = TRUE)

power <- sft$powerEstimate
if (is.na(power)) {
  # fallback: first power with R2>=0.8 else 6
  fit <- sft$fitIndices
  r2 <- -sign(fit[, 3]) * fit[, 2]
  ok <- which(r2 >= 0.8)
  power <- if (length(ok)) fit$Power[ok[1]] else 6
}
message("  power=", power)
writeLines(as.character(power), file.path(OUT, "chosen_power.txt"))

message("[4] blockwiseModules")
net <- blockwiseModules(
  datExpr,
  power = power,
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)
saveRDS(net, file.path(OUT, "net_blockwise.rds"))
moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
names(moduleColors) <- colnames(datExpr)
MEs <- orderMEs(net$MEs)

gene_module <- data.frame(
  gene = colnames(datExpr),
  module_label = moduleLabels,
  module_color = moduleColors,
  stringsAsFactors = FALSE
)
write.table(gene_module, file.path(OUT, "gene_module.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

png(file.path(OUT, "plots/02_dendrogram_modules.png"), width = 1400, height = 700, res = 120)
plotDendroAndColors(
  net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
  main = "PRJEB40032 gene dendrogram and module colors"
)
dev.off()
file.copy(file.path(OUT, "plots/02_dendrogram_modules.png"),
          file.path(FIG5, "02_dendrogram_modules.png"), overwrite = TRUE)

message("[5] module–trait (Condition dummies)")
trait <- model.matrix(~ 0 + Condition, data = clin)
colnames(trait) <- gsub("^Condition", "", colnames(trait))
nSamples <- nrow(datExpr)
moduleTraitCor <- cor(MEs, trait, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)

write.table(cbind(module = rownames(moduleTraitCor), as.data.frame(moduleTraitCor)),
            file.path(OUT, "module_trait_cor.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(module = rownames(moduleTraitPvalue), as.data.frame(moduleTraitPvalue)),
            file.path(OUT, "module_trait_pval.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)
png(file.path(OUT, "plots/03_module_trait_heatmap.png"), width = 900, height = 1100, res = 120)
par(mar = c(6, 10, 3, 3))
labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(trait),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.55,
  zlim = c(-1, 1),
  main = "Module–trait relationships (bulk PBMC)"
)
dev.off()
file.copy(file.path(OUT, "plots/03_module_trait_heatmap.png"),
          file.path(FIG5, "03_module_trait_heatmap.png"), overwrite = TRUE)

# ME matrix
me_df <- data.frame(SampleID = sample_ids, Condition = clin$Condition, MEs, check.names = FALSE)
write.table(me_df, file.path(OUT, "module_eigengenes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("[6] kME + core gene overlay")
modNames <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
names(geneModuleMembership) <- paste0("kME", modNames)
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(MMPvalue) <- paste0("p.kME", modNames)
kme <- data.frame(gene = colnames(datExpr), module_color = moduleColors, geneModuleMembership, check.names = FALSE)
write.table(kme, file.path(OUT, "gene_kME.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

core_hit <- gene_module[gene_module$gene %in% GENES11, ]
# add max |kME| in own module
core_hit$kME_own <- NA_real_
for (i in seq_len(nrow(core_hit))) {
  col <- paste0("kME", core_hit$module_label[i])
  # numeric labels may map via color name in MEs as MEturquoise etc — use color
  col_color <- paste0("kME", gsub("^ME", "", names(MEs)[match(paste0("ME", labels2colors(core_hit$module_label[i])), names(MEs))]))
  # simpler: kME column by module color
  cn <- paste0("kME", gsub("^ME", "", names(MEs)[match(paste0("ME", core_hit$module_color[i]), names(MEs))]))
  if (cn %in% names(kme)) core_hit$kME_own[i] <- kme[kme$gene == core_hit$gene[i], cn]
}
# fallback: absolute max kME
abs_k <- abs(as.matrix(kme[, grepl("^kME", names(kme))]))
rownames(abs_k) <- kme$gene
core_rows <- lapply(GENES11, function(g) {
  if (!g %in% kme$gene) {
    return(data.frame(gene = g, in_network = FALSE, module_color = NA, module_label = NA,
                      best_kME_module = NA, best_kME = NA, stringsAsFactors = FALSE))
  }
  gm <- gene_module[gene_module$gene == g, ]
  best <- names(which.max(abs_k[g, ]))
  data.frame(
    gene = g, in_network = TRUE,
    module_color = gm$module_color, module_label = gm$module_label,
    best_kME_module = sub("^kME", "", best),
    best_kME = abs_k[g, best] * sign(kme[kme$gene == g, best]),
    stringsAsFactors = FALSE
  )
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
  "# 02_WGCNA_official — R WGCNA (PRJEB40032)",
  paste0("- power=", power),
  paste0("- genes=", ncol(datExpr), " samples=", nrow(datExpr)),
  "- traits: Control / Interictal / Ictal",
  "- plots/: soft threshold, dendrogram, module–trait heatmap",
  "- core_genes_module_membership.tsv"
), file.path(OUT, "README.md"))

message("DONE bulk WGCNA → ", OUT)
message("Fig5 copy → ", FIG5)
