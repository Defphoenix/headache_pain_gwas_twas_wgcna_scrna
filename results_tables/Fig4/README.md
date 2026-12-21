# Fig. 4 locked tables

Layering:

- **Strict genes9 lock**: `genes9_fuma.tsv`, `gtex_log2TPM_genes9.csv`, `mediation_forest.tsv` / `mediation_forest_genes9.tsv`.
  - GTEx panel keeps every genes9 symbol with a FUMA GTEx value, including `RP5-1068E13.7`. `ILRUN` is absent from that FUMA GTEx export and is left missing.
  - Mediation forest is the 8 same-sign paths inside genes9 (5 Strict + 3 Joint). `SOX7` is not included.
- **Upstream 34-gene TWAS discovery FUMA panorama**: `gwas_catalog_top12.tsv`, `pathway_hits.tsv`, `chord_links.tsv`.
  - These enrichments were computed on the 34-gene input and are not re-run or re-thresholded for genes9.
  - `genes9_overlap` / `is_genes9` columns mark which locked genes9 symbols appear in each enrichment row.
  - Helper filters `pathway_hits_genes9.tsv` and `chord_links_genes9.tsv` keep only rows whose left-side gene is in genes9; enrichment statistics remain those of the 34-gene FUMA job.

Historical `genes11.tsv` and `gtex_log2TPM.csv` remain for provenance only.
