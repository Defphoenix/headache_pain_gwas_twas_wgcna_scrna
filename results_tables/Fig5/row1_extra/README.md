# Fig. 5 row-1 extra plotting tables

These tables were copied or summarized from stored analysis outputs. Marker ranks, bulk QC, bulk log2(CPM+1), and bulk DEG statistics were not recomputed.

## PBMC GSE269117

- `pbmc_classical_markers_dotplot.csv` — gene, celltype, mean_expr, pct_expr.
  - Genes are the 28 markers in the stored `C2e_unique_classical_markers` panel.
  - Cell types: B, Mono_CD14, Mono_CD16, T_CD4, NK, T_CD8.
  - `mean_expr` is the mean of the annotated object's log1p-normalized matrix.
  - `pct_expr` is the percentage of cells with expression greater than 0. The B-cell BANK1 rate matches the stored C2e detection fraction.
- `pbmc_qc_summary.csv` — cell count and the median and quartiles of `n_genes_by_counts`, `total_counts`, and `pct_counts_mt` for the same six cell types.
- `pbmc_umap_full_meta_markers.tsv.gz` — 14,000-cell plotting sample from the annotated object. UMAP coordinates, leiden, celltype_coarse, Contrast, and Group_code are copied from that object. All 264 Mono_CD14 cells are kept. The other five cell types are sampled with seed 1, stratified by celltype_coarse and Group_code. Expression columns are the object's log1p-normalized values rounded to 3 decimals: IL7R, CD8A, NKG7, MS4A1, LYZ, CSF1R, FCGR3A, STAT6, SLC25A38.
- `pbmc_leiden_to_celltype.tsv` — full-object leiden to celltype_coarse map. There are 12 leiden clusters, and each cluster has one annotation.

## Bulk PRJEB40032

- `bulk_deg_volcano.tsv.gz` — Interictal_vs_Control and Ictal_vs_Control.
  - Columns: gene_id, gene_symbol, contrast, log2FC, pval, fdr, sig_fdr05, sig_fdr10.
  - Statistics and significance flags are the stored Welch tests on log2(CPM+1).
  - Stored flags are `sig_fdr05` = FDR < 0.05 and |log2FC| >= 0.5, and `sig_fdr10` = FDR < 0.10 and |log2FC| >= 0.25.
  - `gene_symbol` comes from the bulk Ensembl-to-symbol map. Unmapped IDs are left blank.
  - log2FC, pval, and fdr are written to 8 significant figures so this directory stays under 2 MB. Flags are unchanged.
- `bulk_samples_meta.tsv` — SampleID and Condition (Control, Interictal, Ictal) from the stored sample QC table. Control = 12, Interictal = 20, Ictal = 10.
- `bulk_top_deg_logcpm.tsv` — stored log2(CPM+1) for the first 50 Interictal_vs_Control rows with `sig_fdr05` true, plus genes9 genes detected in the filtered matrix.

Interictal_vs_Control has the larger stored significant set: `sig_fdr05` 1132 and `sig_fdr10` 5337, versus 489 and 3161 for Ictal_vs_Control.
