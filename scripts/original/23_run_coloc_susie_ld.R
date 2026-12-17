#!/usr/bin/env Rscript
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Supplement B: full-LD coloc.susie for Bryois gene×cell pairs.
# Requires: coloc, susieR. LD from 1000G EUR plink LDREF.

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  args[i + 1]
}

ROOT <- get_arg("--root", Sys.getenv("MIGRAINE_PROJECT_ROOT"))
CAND <- get_arg("--candidates", file.path(ROOT, "data/08_results/07_candidates/MIGRAINE.candidates.tsv"))
LONG <- get_arg("--long", file.path(ROOT, "data/08_results/08_Bryois_eQTL/MIGRAINE.gene_cell_long.tsv"))
PAIR <- get_arg("--pair-dir", file.path(ROOT, "data/08_results/08_Bryois_eQTL/by_pair"))
GWAS <- get_arg("--gwas", file.path(ROOT, "data/08_results/00_GWAS_QC/MIGRAINE.standard.tsv.gz"))
LDREF <- get_arg("--ldref", file.path(ROOT, "data/04_FUSION/LDREF/LDREF"))
PLINK <- get_arg("--plink", Sys.which("plink"))
OUT <- get_arg("--out-dir", file.path(ROOT, "data/08_results/15_coloc_susie_ld"))
MAX_PAIRS <- as.integer(get_arg("--max-pairs", "0"))  # 0 = all usable
N_GWAS <- as.numeric(get_arg("--n-gwas", "301084"))   # FinnGen R13 MIG approx
N_EQTL <- as.numeric(get_arg("--n-eqtl", "192"))

if (!requireNamespace("coloc", quietly = TRUE) || !requireNamespace("susieR", quietly = TRUE)) {
  stop("Need R packages coloc and susieR. Install first.")
}
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})

if (!nzchar(PLINK) || !file.exists(PLINK)) {
  # common fallbacks
  cands <- c(
    file.path(Sys.getenv("MIGRAINE_USER_ROOT"), "miniconda3/envs/gfh01/bin/plink"),
    file.path(Sys.getenv("MIGRAINE_USER_ROOT"), "miniconda3/bin/plink"),
    "/usr/bin/plink",
    file.path(ROOT, "software/plink/plink")
  )
  PLINK <- cands[file.exists(cands)][1]
}
if (is.na(PLINK) || !nzchar(PLINK)) stop("plink not found")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "by_pair"), showWarnings = FALSE)
dir.create(file.path(OUT, "tmp_ld"), showWarnings = FALSE)

cands <- fread(CAND)
long <- fread(LONG)
usable <- long[has_usable_eqtl == 1]
if (MAX_PAIRS > 0) usable <- head(usable, MAX_PAIRS)
message("Usable pairs: ", nrow(usable))

# allele helpers
alleles_sign <- function(gea, gnea, ea, oa) {
  gea <- toupper(gea); gnea <- toupper(gnea); ea <- toupper(ea); oa <- toupper(oa)
  if (gea == ea && gnea == oa) return(1L)
  if (gea == oa && gnea == ea) return(-1L)
  comp <- c(A = "T", T = "A", C = "G", G = "C")
  if (all(c(gea, gnea, ea, oa) %in% names(comp))) {
    if (comp[[gea]] == ea && comp[[gnea]] == oa) return(1L)
    if (comp[[gea]] == oa && comp[[gnea]] == ea) return(-1L)
  }
  return(NA_integer_)
}

load_ld <- function(chrom, snps, tmp_prefix) {
  bfile <- file.path(LDREF, paste0("1000G.EUR.", chrom))
  snpfile <- paste0(tmp_prefix, ".snps")
  writeLines(snps, snpfile)
  # extract + r square
  cmd1 <- sprintf(
    "%s --bfile %s --extract %s --make-bed --keep-allele-order --out %s.sub --allow-no-sex >/dev/null 2>&1",
    PLINK, bfile, snpfile, tmp_prefix
  )
  system(cmd1)
  if (!file.exists(paste0(tmp_prefix, ".sub.bed"))) return(NULL)
  cmd2 <- sprintf(
    "%s --bfile %s.sub --r square --keep-allele-order --out %s.ld --allow-no-sex >/dev/null 2>&1",
    PLINK, tmp_prefix, tmp_prefix
  )
  system(cmd2)
  ld_path <- paste0(tmp_prefix, ".ld.ld")
  bim <- fread(paste0(tmp_prefix, ".sub.bim"), header = FALSE)
  if (!file.exists(ld_path)) return(NULL)
  R <- as.matrix(fread(ld_path, header = FALSE))
  rownames(R) <- colnames(R) <- bim$V2
  # fix non-finite
  R[!is.finite(R)] <- 0
  diag(R) <- 1
  list(R = R, snps = bim$V2, a1 = bim$V5, a2 = bim$V6)
}

# cache GWAS by chrom windows — load full needed SNPs once per pair is heavy;
# instead scan GWAS once into data.table keyed by SNP for all eQTL SNPs.
message("Collecting eQTL SNPs …")
all_snps <- character()
eq_cache <- list()
for (i in seq_len(nrow(usable))) {
  sym <- usable$gene_symbol[i]
  cell <- usable$cell_type[i]
  fp <- file.path(PAIR, paste0(sym, "__", cell), "eqtl.cis.tsv.gz")
  if (!file.exists(fp)) next
  eq <- fread(fp)
  eq_cache[[paste(sym, cell, sep = "__")]] <- eq
  all_snps <- unique(c(all_snps, eq$snp))
}
message("Unique eQTL SNPs: ", length(all_snps))

message("Loading GWAS subset (stream filter) …")
snp_list <- file.path(OUT, "tmp_ld", "_needed_snps.txt")
dir.create(dirname(snp_list), recursive = TRUE, showWarnings = FALSE)
writeLines(all_snps, snp_list)
gwas_tmp <- file.path(OUT, "tmp_ld", "_gwas_subset.tsv")
py <- file.path(Sys.getenv("MIGRAINE_USER_ROOT"), "miniconda3/envs/gfh01/bin/python")
helper <- file.path(ROOT, "scripts/23b_gwas_subset.py")
sys_status <- system2(
  py,
  c(
    helper,
    "--gwas", GWAS,
    "--snps", snp_list,
    "--out", gwas_tmp
  ),
  stdout = TRUE,
  stderr = TRUE
)
if (!file.exists(gwas_tmp)) {
  stop("GWAS subset failed: ", paste(sys_status, collapse = " | "))
}
message("GWAS matched rows: ", paste(sys_status, collapse = " "))
gwas_all <- fread(gwas_tmp, select = c("CHR", "BP", "SNP", "EA", "NEA", "BETA", "SE", "P", "N", "EAF"))
setkey(gwas_all, SNP)
message("GWAS matched: ", nrow(gwas_all))
layer_pp4 <- function(pp4) {
  if (is.na(pp4)) return("not_tested")
  if (pp4 >= 0.8) return("pass_strict")
  if (pp4 >= 0.5) return("pass_suggestive")
  "fail"
}

results <- list()
for (i in seq_len(nrow(usable))) {
  sym <- usable$gene_symbol[i]
  gid <- usable$gene_id[i]
  cell <- usable$cell_type[i]
  tag <- paste(sym, cell, sep = "__")
  crow <- cands[gene_symbol == sym][1]
  chrom <- as.character(crow$chr)
  message(sprintf("[%d/%d] %s", i, nrow(usable), tag))

  base <- data.table(
    gene_symbol = sym, gene_id = gid, cell_type = cell, chr = chrom,
    status = "", nsnps = 0L, n_cs_gwas = NA_integer_, n_cs_eqtl = NA_integer_,
    PP.H4.abf = NA_real_, PP.H3.abf = NA_real_, max_PPH4_hit = NA_real_,
    coloc_susie_layer = "not_tested", note = ""
  )

  eq <- eq_cache[[tag]]
  if (is.null(eq) || nrow(eq) < 5) {
    base$status <- "too_few_eqtl"
    results[[tag]] <- base
    next
  }

  shared <- intersect(eq$snp, gwas_all$SNP)
  if (length(shared) < 20) {
    base$status <- "too_few_shared"
    base$nsnps <- length(shared)
    results[[tag]] <- base
    next
  }

  tmp <- file.path(OUT, "tmp_ld", tag)
  ld <- load_ld(chrom, shared, tmp)
  if (is.null(ld)) {
    base$status <- "ld_fail"
    base$nsnps <- length(shared)
    results[[tag]] <- base
    next
  }

  keep <- ld$snps
  eq2 <- eq[match(keep, eq$snp)]
  gw2 <- gwas_all[match(keep, SNP)]
  # align eQTL beta to GWAS EA
  sign <- mapply(alleles_sign, gw2$EA, gw2$NEA, eq2$effect_allele, eq2$other_allele)
  ok <- !is.na(sign) & is.finite(eq2$beta) & is.finite(eq2$se) & eq2$se > 0 &
    is.finite(gw2$BETA) & is.finite(gw2$SE) & gw2$SE > 0
  if (sum(ok) < 20) {
    base$status <- "allele_filter_too_few"
    base$nsnps <- sum(ok)
    results[[tag]] <- base
    next
  }
  keep <- keep[ok]
  eq2 <- eq2[ok]
  gw2 <- gw2[ok]
  sign <- sign[ok]
  beta_e <- eq2$beta * sign
  R <- ld$R[keep, keep, drop = FALSE]

  # type datasets for coloc.susie
  D1 <- list(
    beta = gw2$BETA, varbeta = gw2$SE^2, snp = keep, position = gw2$BP,
    type = "cc", s = 0.15, N = if ("N" %in% names(gw2)) median(gw2$N, na.rm = TRUE) else N_GWAS,
    LD = R
  )
  D2 <- list(
    beta = beta_e, varbeta = eq2$se^2, snp = keep, position = gw2$BP,
    type = "quant", N = N_EQTL, LD = R, sdY = 1
  )

  # check LD / dataset
  chk1 <- tryCatch(coloc:::check_dataset(D1, 1, req = "LD"), error = function(e) e)
  chk2 <- tryCatch(coloc:::check_dataset(D2, 2, req = "LD"), error = function(e) e)
  if (inherits(chk1, "error") || inherits(chk2, "error")) {
    base$status <- "dataset_check_fail"
    base$note <- paste(if (inherits(chk1, "error")) chk1$message else "",
                       if (inherits(chk2, "error")) chk2$message else "")
    base$nsnps <- length(keep)
    results[[tag]] <- base
    next
  }

  res <- tryCatch(
    coloc.susie(D1, D2),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    base$status <- "coloc_susie_error"
    base$note <- res$message
    base$nsnps <- length(keep)
    results[[tag]] <- base
    next
  }

  sumdf <- as.data.table(res$summary)
  if (nrow(sumdf) == 0) {
    base$status <- "no_cs_overlap"
    base$nsnps <- length(keep)
    base$coloc_susie_layer <- "fail"
    results[[tag]] <- base
    next
  }
  max_pp4 <- max(sumdf$PP.H4.abf, na.rm = TRUE)
  max_pp3 <- max(sumdf$PP.H3.abf, na.rm = TRUE)
  base$status <- "ok"
  base$nsnps <- length(keep)
  base$n_cs_gwas <- length(unique(sumdf$idx1))
  base$n_cs_eqtl <- length(unique(sumdf$idx2))
  base$PP.H4.abf <- max_pp4
  base$PP.H3.abf <- max_pp3
  base$max_PPH4_hit <- max_pp4
  base$coloc_susie_layer <- layer_pp4(max_pp4)
  results[[tag]] <- base

  fwrite(sumdf, file.path(OUT, "by_pair", paste0(tag, ".coloc_susie_hits.tsv")), sep = "\t")
  fwrite(base, file.path(OUT, "by_pair", paste0(tag, ".summary.tsv")), sep = "\t")

  # cleanup tmp
  unlink(list.files(dirname(tmp), pattern = paste0("^", basename(tmp)), full.names = TRUE))
}

full <- rbindlist(results, fill = TRUE)
fwrite(full, file.path(OUT, "MIGRAINE.coloc_susie_ld_full.tsv"), sep = "\t")

# by gene
by_gene <- full[, {
  ok <- status == "ok"
  .(
    gene_id = gene_id[1],
    n_pairs_tested = sum(ok),
    n_pass_strict = sum(ok & coloc_susie_layer == "pass_strict"),
    n_pass_suggestive = sum(ok & coloc_susie_layer %in% c("pass_strict", "pass_suggestive")),
    max_PPH4 = if (any(ok)) max(PP.H4.abf[ok], na.rm = TRUE) else NA_real_,
    best_cell = if (any(ok)) cell_type[ok][which.max(PP.H4.abf[ok])] else "",
    best_layer = if (any(ok)) coloc_susie_layer[ok][which.max(PP.H4.abf[ok])] else "not_tested"
  )
}, by = gene_symbol]
fwrite(by_gene, file.path(OUT, "MIGRAINE.coloc_susie_ld_by_gene.tsv"), sep = "\t")

# ensure all 34 genes present
all_genes <- cands[, .(gene_symbol, gene_id)]
merged <- merge(all_genes, by_gene, by = c("gene_symbol", "gene_id"), all.x = TRUE)
merged[is.na(n_pairs_tested), `:=`(n_pairs_tested = 0L, n_pass_strict = 0L, n_pass_suggestive = 0L, best_layer = "not_tested")]
fwrite(merged, file.path(OUT, "MIGRAINE.coloc_susie_ld_by_gene.tsv"), sep = "\t")

writeLines(c(
  "# 15_coloc_susie_ld — full LD coloc.susie (Supplement B)",
  paste0("- Pairs usable run: ", nrow(usable)),
  paste0("- ok: ", sum(full$status == "ok")),
  paste0("- strict PP.H4>=0.8: ", sum(full$coloc_susie_layer == "pass_strict", na.rm = TRUE)),
  "- LD: 1000G EUR FUSION LDREF via plink --r square",
  "- Rows retained for all tested pairs; genes without usable Bryois → absent from pair table but in by_gene"
), file.path(OUT, "README.md"))

message("Done. Wrote ", file.path(OUT, "MIGRAINE.coloc_susie_ld_full.tsv"))
