# Migraine multi-omics reproducibility

Public repository: `headache_pain_gwas_twas_wgcna_scrna`.

This tree archives the analysis scripts for the migraine multi-omics manuscript, checks the locked numbers, and reproduces Figures 2–7 directly from locked tables via canonical R/Python packages (`plot/`).

## Layout

- `config/params.yaml` — seeds and locked thresholds. `project_root: ".."` is the analysis project next to this repository.
- `scripts/original/` — archived analysis scripts with machine paths removed.
- `scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R` — the live PBMC network.
- `scripts/run_all.sh` — default verification entry. The full-from-scratch entry is documented there and is not run by default.
- `results_tables/` — small tables used to check Fig. 2–Fig. 7, including the Fig. 3, Fig. 4, and Fig. 7 plotting sources. Fig. 6 does not include human GBM slices.
- `results_tables/Fig5/pbmc_metacell_wgcna/` — output of PBMC metacell WGCNA with the genes9 force-gene set.
- `results_tables/Fig5/row1_extra/` — PBMC classical-marker and QC summaries, plus PRJEB40032 bulk volcano, sample, and top-DEG log2(CPM+1) tables for Fig. 5 plotting.
- `verification/locked_fig5g_reference/` — expected Fig. 5G metrics and the bulk-overlap counts.
- `verification/VERIFICATION_REPORT.md` — one status label per step.
- `plot/` — reproducible canonical-package figure-generation suite (`plot/run_all_classic_plots.sh`, `plot/Fig2/`–`plot/Fig7/`, plus compact plot-ready coordinates in `plot/data/`). Run `bash plot/run_all_classic_plots.sh` to regenerate Figures 2–7 with `ComplexHeatmap`, `circlize`, `forestploter`, `UpSetR`, `EnhancedVolcano`, `ggalluvial`, `ggraph`, `ClusterGVis`, Apache ECharts 5, and real 10x Visium H&E. See [`plot/README.md`](plot/README.md).

## Environment variables

`scripts/run_all.sh` sets both from its own location:

- `MIGRAINE_PROJECT_ROOT` — analysis project (parent of this repository).
- `MIGRAINE_USER_ROOT` — directory that contains the conda environments used by the archived scripts.

Archived scripts read those variables. They do not contain a machine path.

## What the default entry runs

1. Recompute GWAS locus counts, TWAS gene counts, and beta concordance from the stored summary tables.
2. Recompute genes9, dual-core, mediation, and Fig. 7 ClusterGVis locks from the stored tables.
3. Run PBMC metacell WGCNA (`WGCNA::blockwiseModules` on sample × cell-type metacells) from the exported count matrix with the genes9 force-gene set.
4. Write `verification/VERIFICATION_REPORT.md`.

## What it does not run

3×13 TWAS training, SpaGCN fitting, and Monocle3 fitting stay archived. Their status is **脚本归档未重训**. See the commented block at the bottom of `scripts/run_all.sh`.

## PBMC network

The PBMC coexpression result is **PBMC metacell WGCNA** (`WGCNA::blockwiseModules` on sample × cell-type metacells). Each metacell is the mean log1p(CP10k) of one SampleID × celltype_coarse group with at least 20 cells, after a seeded cap of 800 cells per group (`pbmc_metacell_seed: 1`). The network is signed, `minModuleSize` 20, `mergeCutHeight` 0.25, `pamRespectsDendro` false. Soft power is `pickSoftThreshold` `powerEstimate` (locked run: 20). Force genes are the eight genes9 coding symbols present in the matrix. `RP5-1068E13.7` is absent and is not imputed.

MD in the PBMC cohort is Meniere disease and is only a disease control. The primary contrast is MI_VM versus HC. `results_tables/Fig5/pbmc_disease_group_dual_core.csv` reports STAT6 and SLC25A38 detection rates and means in HC, MI, VM, MD, and MI_VM.

## Fig. 4

Fig. 4A GTEx and Fig. 4D mediation are locked to genes9 (`genes9_fuma.tsv`, `gtex_log2TPM_genes9.csv`, `mediation_forest_genes9.tsv`). Fig. 4B–C keep the upstream 34-gene TWAS discovery FUMA panorama (`gwas_catalog_top12.tsv`, `pathway_hits.tsv`, `chord_links.tsv`) and annotate genes9 overlaps without recomputing or refiltering `adjP`. See `results_tables/Fig4/README.md`.

## Fig. 6

Spatial checks keep the normal mouse 10x sagittal-posterior section and the GSE147747 / GSE201610 backups. Human GBM tumor slices are not copied into `results_tables/Fig6`. Author table writers for Fig. 6B and the NP inflammation contrast are archived under `scripts/original/fig6_*.R`. Official 10x hires H&E images, scalefactors, and coronal SpaGCN domain markers are in `results_tables/Fig6/visium_hires/`.

## Fig. 7

Fig. 7 is trigeminal-ganglion pseudotime dual-core (`Slc25a38` / `Stat6`) ClusterGVis co-trend clustering, plus mouse–human orthology for those genes. Wet-lab trigeminal staining images are supplied outside this repository. Connectivity screens, docking, and molecular-dynamics tables are not part of this repository.
