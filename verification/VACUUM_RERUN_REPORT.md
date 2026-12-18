# Clean-room vacuum rerun

Outputs were written only under a new empty directory outside this repository and outside the existing analysis result tree. No file in `results_tables/` was replaced. Comparisons below are against those locked tables, or against the previous full result file when the locked table is a summary of it.

Not rerun, by request: FinnGen standardization (`01`), TWAS model training (`02` / `06` / `07`), the 100 ns GPU trajectories (`73b_md_pipeline_gpu.sh`), SpaGCN fitting, and Monocle3 fitting. Their scripts stay in `scripts/original/`.

`temp/paper_fig_an` is no longer an output path for scripts `42`, `49`, `64`, `65`, `66`, or `67`. A vacuum run sets `MIGRAINE_OUT_ROOT`. The PBMC metacell script accepts `MIGRAINE_PBMC_OUT` and `MIGRAINE_BULK_MODULE_DIR`. The MD geometry script accepts `MIGRAINE_MD_OUT`.

## Core comparison

| Block | What was executed | Exit | Seconds | Comparison | Verdict |
|---|---|---:|---:|---|---|
| Fig. 2 loci | `04_locus_overlap_ihgc_public.py` on the standardized FinnGen files and the public hit tables | 0 | 475 | `Fig2E` numeric columns, max abs diff 0. MIG 302 rows / 23 loci; Hautakangas 94 SNPs and 5/23 loci; Gormley 95 SNPs and 7/23. MA 153/11, Hautakangas 2/11, Gormley any 3/11, Gormley MA 1/11. MO 173/6, Hautakangas 4/6, Gormley any 4/6, Gormley MO 3/6 | MATCH |
| Fig. 2 beta | palindrome-aware alignment, then `scipy.stats.pearsonr` and `linregress` | 0 | 153 | b n=89 r=0.9689475034557151; c n=92 r=0.95728415393586; d n=293 r=0.9842888231630482. Aligned `beta_x` max abs diff 0 on all three panels. The stored key `rho` is this Pearson r | MATCH |
| Fig. 2 freeze | `08_twas_evidence_matrix.py` from the existing S-PrediXcan, FUSION, and JTI tables; `09_freeze_candidates.py` | 0 | 510 and 1 | Genes with `n_methods_bonf >= 2`: 34 Ensembl IDs, symmetric difference versus the candidate `gene_id` set is 0. `09` rewrote 34 candidate rows from the review table. `ENSG00000241370` still has no FUSION TSS | MATCH |
| Fig. 3 coloc | `11_run_coloc.py` | 0 | 165 | 272 pairs. PP.H4 max abs diff 0. STAT6 excitatory 0.448262. SLC25A38 excitatory 0.857028 | MATCH |
| Fig. 3 SuSiE | `12_run_coloc_susie.py` | 0 | 4 | Numeric columns max abs diff 0. STAT6 excitatory `pass_suggestive`. SLC25A38 `not_tested` | MATCH |
| Fig. 3 MR | `13_run_multiSNP_MR.py` and `13b_run_twosample_MR.py` | 0 | 129 and 125 | Both full tables max abs diff 0. STAT6 beta -0.200394, P=0.000183973. SLC25A38 beta -0.130952, P=0.000308363 | MATCH |
| Fig. 3 subtype | `24_run_subtype_coloc_smr.py` for MO and MA, SMR prep skipped | 0 | 286 | MO and MA PP.H4 max abs diff 0. MO STAT6 0.901832. MA STAT6 0.0522775. MO SLC25A38 0.165189. MA SLC25A38 0.0798671 | MATCH |
| Fig. 3 layers | `14_step3_layered_summary.py` on the new coloc, SuSiE, and MR tables | 0 | <1 | Counts 34, 26, 4, 1, 1, 9, 3 for L0 through L6, same as `layer_counts.tsv` | MATCH |
| Fig. 3 SMR | `16_run_smr_heidi.sh`, 128 ready pairs | 0 | 104 | Excitatory STAT6 and SLC25A38 match the historical `.smr` files exactly, including HEIDI 0.07712669 and 0.7249253 and top SNPs rs324013 and rs3772146. `SLC25A38__OPC` came back header-only; the historical file has beta -0.0618361 and P=0.01737797. Five other historical core-gene files were not regenerated | DIFF |
| Fig. 4 mediation | `34_mediation_metabolite.py` for the forest genes, including Leu and Val | 0 | 52 | Every OpenGWAS call returned HTTP 401. Both result tables are empty. The 9 same-sign paths were not recomputed. `36` and `37` were not started | FAIL |
| Fig. 5 bulk | `64_bulk_WGCNA_official.R` from `counts.raw.tsv.gz` and `clinical.corrected.tsv` | 0 | 168 | 5010/5010 module colors match. kME max abs diff 0. Power 7. RP5-1068E13.7 is absent | MATCH |
| Fig. 5 PBMC | `pbmc_metacell_wgcna.R` from the exported count matrix, overlap against the new bulk modules | 0 | 159 | `gene_module.tsv` and `gene_kME.tsv` MD5 match. Power 20, 104 metacells. The 72-row overlap file MD5-matches the locked overlap | MATCH |
| Fig. 5 rates | annotated PBMC object, positive counts, no imputation | 0 | 32 | STAT6 Mono_CD16 38.149431%. SLC25A38 B 3.607003%. RP5-1068E13.7 is absent. Composition MI_VM vs HC: T_CD4 37.467 vs 28.993, B 15.499 vs 10.311, NK 32.320 vs 44.570 | MATCH |
| Fig. 6 modules | `60_score_prespecified_modules.py` | 0 | 35 | Hallmark OXPHOS on the exported NP matrix is not the Fig. 6C3 gene set (178 genes; sample counts differ). It does not reproduce padj 0.010178 / 0.001309 | DIFF |
| Fig. 6 modules | `52_mouse_tg_slc_np_boost.R` from the mouse count matrix | 0 | 114 | All 6 rows of `Fig6C3_NP_module_contrasts.csv`, max abs diff 0. OXPHOS padj 0.0101784046834515 / 0.00130913500302006. Heme_iron 0.0374569187377795 / 0.491882726416145 | MATCH |
| Fig. 6 DE | `51_mouse_tg_model_validate.R` from the mouse count matrix | 0 | 268 | This script's NP pseudobulk is not the cell-type log2FC table in `Fig6B_author_STAT6_SLC.csv`. Those four IS-only rows were not recomputed | NOT RERUN |
| Fig. 6 inflammation | no script emitted `Inflammation_NP` | — | — | Locked p=0.856876 and 0.446309 were not regenerated | NOT RERUN |
| Fig. 6 TG rates | detection by `subtype` on the human and mouse count matrices | 0 | — | Human SST matches: STAT6 40.875912% (n=137), SLC25A38 46.715328% (n=137). RP5 absent in both species. Mouse NP: STAT6 54.867849% vs locked 55.223881 (abs diff 0.356); SLC25A38 38.206758% vs 38.493579 (abs diff 0.287). All cells labeled NP were used | DIFF on mouse only |
| Fig. 6 spatial | domain means and Spearman on the existing posterior object, 3355 spots, 12 stored domains. SpaGCN was not refit | 0 | 32 | rho=-0.314685, p=0.319139. Locked text is rho=-0.3147, p=3.1914e-01. Max enrichment Stat6 1.538, Slc25a38 1.153 | MATCH |
| Fig. 7 MD | `06_fig7_recompute_md.py` from the existing trajectories | 0 | 150 | Same frames, dt, RMSD, H-bonds, and contacts as `Fig7D_MD_recomputed.tsv`. STAT6 ligand vs first 9.9106 Å and vs input 11.3550 Å, dt 0.004 ps. SLC vs first 3.7859 Å and vs input 5.3649 Å, dt 0.002 ps. MM-GBSA was not computed | MATCH |
| Fig. 7 Vina | stored ligand PDBQT for LY-83583 and LDN-193189, script-77 box, exhaustiveness 16, seeds from the original logs | 0 | — | STAT6–LY -6.7, SLC–LY -7.3, STAT6–LDN -6.4, SLC–LDN -8.7. The other ligands in the score table were not redocked | MATCH for these four |
| Fig. 7 tau | `71_fig7_cmap_tau.py` submitted four CLUE queries | running | — | The first query reached `completed` and the tarball was still downloading. No new tau matrix was compared with `Fig7B_tau_4query_matrix.tsv` | INCOMPLETE |
| Fig. 7 filter | `71b_fig7_drug2cell_cns_filter.py` on the stored tau table | 0 | <1 | Wrote a 120-row shortlist. Drug2cell is not installed. This does not recompute tau | stored-table refilter |
| Fig. 7 co-trend | `74_fig7_clustergvis_cotrend.R` | — | — | `ClusterGVis` is not installed, so the 40-bin co-trend was not recomputed | FAIL |

## Notes that should not be smoothed over

The SMR script writes `eqtl.qfile` beside each existing eQTL text file. This run rewrote 90 of those query files. BESD files were not rewritten. The excitatory dual-core numbers still matched the historical `.smr` files.

`34_mediation_metabolite.py` exiting 0 is not a successful mediation rerun. The JWT was rejected and the output tables are empty. The locked 5 Strict + 4 Joint paths, including the BIG40 brainstem, hippocampus, and insula rows, stay unverified by this vacuum run. Leu and Val are not in the script default list; adding them on the command line did not change the 401 response.

Script 60 and script 52 answer different module questions. Only script 52 reproduces `Fig6C3_NP_module_contrasts.csv`.

The mouse NP detection rates differ in the third digit from the locked best-percentage table. Human SST rates match. RP5-1068E13.7 was absent from PBMC, human TG, and mouse TG and was left blank.

PBMC metacell overlap in this run used the newly fit bulk modules. Because those modules matched the locked bulk colors gene by gene, the 72 overlap rows also matched.
