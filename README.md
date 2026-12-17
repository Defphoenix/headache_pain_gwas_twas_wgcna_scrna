# Migraine multi-omics reproducibility

Public repository: `headache_pain_gwas_twas_wgcna_scrna`.

This tree archives the analysis scripts for the migraine multi-omics manuscript and checks the locked numbers. It does not redraw the paper figures.

## Layout

- `config/params.yaml` — seeds and locked thresholds. `project_root: ".."` is the analysis project next to this repository.
- `scripts/original/` — archived scripts `01`–`77` and `73b_md_pipeline_gpu.sh`, with machine paths removed.
- `scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R` — the live PBMC network.
- `scripts/run_all.sh` — default verification entry. The full-from-scratch entry is documented there and is not run by default.
- `results_tables/` — small tables used to check Fig. 2–Fig. 7, including the Fig. 3, Fig. 4, and Fig. 7 plotting sources. Fig. 6 does not include human GBM slices.
- `results_tables/Fig5/pbmc_metacell_wgcna/` — output of PBMC metacell WGCNA.
- `verification/locked_fig5g_reference/` — expected Fig. 5G metrics and the bulk-overlap counts.
- `verification/VERIFICATION_REPORT.md` — one status label per step.

## Environment variables

`scripts/run_all.sh` sets both from its own location:

- `MIGRAINE_PROJECT_ROOT` — analysis project (parent of this repository).
- `MIGRAINE_USER_ROOT` — directory that contains the conda environments used by the archived scripts.

Archived scripts read those variables. They do not contain a machine path.

## What the default entry runs

1. Recompute GWAS locus counts, TWAS gene counts, and beta concordance from the stored summary tables.
2. Recompute genes9, dual-core, and mediation counts from the stored tables.
3. Run PBMC metacell WGCNA (`WGCNA::blockwiseModules` on sample × cell-type metacells) from the exported count matrix.
4. Recompute Fig. 7 ligand and Cα RMSD from the existing trajectories when those files are present under `MIGRAINE_PROJECT_ROOT`. This does not start a new GPU simulation.
5. Write `verification/VERIFICATION_REPORT.md`.

## What it does not run

3×13 TWAS training, 100 ns GPU MD, SpaGCN fitting, and Monocle3 fitting stay archived. Their status is **脚本归档未重训**. See the commented block at the bottom of `scripts/run_all.sh`.

## PBMC network

The PBMC coexpression result is **PBMC metacell WGCNA** (`WGCNA::blockwiseModules` on sample × cell-type metacells). Each metacell is the mean log1p(CP10k) of one SampleID × celltype_coarse group with at least 20 cells, after a seeded cap of 800 cells per group (`pbmc_metacell_seed: 1`). The network is signed, `minModuleSize` 20, `mergeCutHeight` 0.25, `pamRespectsDendro` false. Soft power is `pickSoftThreshold` `powerEstimate` (locked run: 20).

MD in the PBMC cohort is Meniere disease and is only a disease control. The primary contrast is MI_VM versus HC.

## Fig. 6

Spatial checks keep the normal mouse 10x sagittal-posterior section and the GSE147747 / GSE201610 backups. Human GBM tumor slices are not copied into `results_tables/Fig6`.
