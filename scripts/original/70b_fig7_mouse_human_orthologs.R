#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Build mouse → human 1:1 symbol map via biomaRt for Fig7 dual-core orthologs.
suppressPackageStartupMessages({
  library(biomaRt)
})

ROOT <- Sys.getenv("MIGRAINE_PROJECT_ROOT")
DE <- file.path(ROOT, "figures/fig6_v3/stats_tables/Fig6B2_subtype_gene_contrasts.csv")
OUT <- file.path(ROOT, "data/08_results/27_fig7_sc_drug/meta/mouse_to_human_symbol.tsv")
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)

genes <- unique(read.csv(DE, stringsAsFactors = FALSE)$gene_mouse)
message("query biomaRt for ", length(genes), " mouse genes ...")

mouse <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl", mirror = "useast")
# try mirrors if needed
attrs <- c("mgi_symbol", "hsapiens_homolog_associated_gene_name",
           "hsapiens_homolog_orthology_type", "hsapiens_homolog_perc_id")
res <- getBM(
  attributes = attrs,
  filters = "mgi_symbol",
  values = genes,
  mart = mouse
)
res <- res[res$hsapiens_homolog_associated_gene_name != "" &
             !is.na(res$hsapiens_homolog_associated_gene_name), ]
# prefer one2one
oo <- res[res$hsapiens_homolog_orthology_type == "ortholog_one2one", ]
# if multiple, take highest perc_id
oo <- oo[order(oo$mgi_symbol, -oo$hsapiens_homolog_perc_id), ]
oo <- oo[!duplicated(oo$mgi_symbol), ]
# fill remaining with best available homolog
rest_genes <- setdiff(genes, oo$mgi_symbol)
rest <- res[res$mgi_symbol %in% rest_genes, ]
rest <- rest[order(rest$mgi_symbol, -rest$hsapiens_homolog_perc_id), ]
rest <- rest[!duplicated(rest$mgi_symbol), ]
map <- rbind(
  data.frame(gene_mouse = oo$mgi_symbol, gene_human = oo$hsapiens_homolog_associated_gene_name,
             orthology_type = oo$hsapiens_homolog_orthology_type, stringsAsFactors = FALSE),
  data.frame(gene_mouse = rest$mgi_symbol, gene_human = rest$hsapiens_homolog_associated_gene_name,
             orthology_type = rest$hsapiens_homolog_orthology_type, stringsAsFactors = FALSE)
)
# uppercase fallback for unmapped
miss <- setdiff(genes, map$gene_mouse)
if (length(miss)) {
  map <- rbind(map, data.frame(
    gene_mouse = miss, gene_human = toupper(miss), orthology_type = "uppercase_fallback",
    stringsAsFactors = FALSE
  ))
}
write.table(map, OUT, sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", OUT, " n=", nrow(map),
        " one2one=", sum(map$orthology_type == "ortholog_one2one"),
        " fallback=", sum(map$orthology_type == "uppercase_fallback"))
