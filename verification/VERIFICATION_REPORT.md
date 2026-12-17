# Verification report

Labels: **[全量重跑通过]** the step was run again in this repository; **[原始轨迹复算通过]** existing trajectories were reread; **[汇总表复算通过]** counts and correlations were recomputed from the stored analysis tables; **[脚本归档未重训]** the original script and parameters are archived and the model was not retrained.

| Step | Level | Result |
| --- | --- | --- |
| Fig2 independent GWS loci | [汇总表复算通过] | loci MIG/MA/MO=23/11/6; SNP rows 302/153/173 |
| Fig2 locus overlap (summary table) | [汇总表复算通过] | MIG Hautakangas 5/23; Gormley 7/23. Hit tables were not regenerated. |
| Fig2 beta concordance | [汇总表复算通过] | b n=89 rho=0.96895 slope=1.0986; c n=92 rho=0.95728 slope=0.9980; d n=293 rho=0.98429 slope=1.0980. Stored key rho is Pearson r from scipy.stats.pearsonr in plot_beta_scatter, not Spearman. Rounded values are 0.969, 0.957, and 0.984. Palindromic alleles were already dropped. |
| Fig2 TWAS 34-gene freeze | [汇总表复算通过] | genes with MIG n_methods_bonf>=2: 34. PHACTR1 Artery_Coronary P=8.52236e-17; LRP1 Artery_Aorta P=7.48566e-15; STAT6 JTI+SPrediXcan; SLC25A38 FUSION+JTI. |
| Fig2 3×13 TWAS model training | [脚本归档未重训] | S-PrediXcan, FUSION, and JTI weights were not retrained. Scripts 01–09 are in scripts/original/. |
| Fig3 genes9 lock | [汇总表复算通过] | 9 genes; RP5 noise_flag=True Endo MR P=0.042907. |
| Fig3 dual-core coloc / MR / SMR | [汇总表复算通过] | STAT6 MO PP.H4=0.901832 (strict), MIG PP.H4=0.448262 (soft); SLC25A38 MIG PP.H4=0.857028. |
| Fig4 mediation paths | [汇总表复算通过] | 5 Strict and 4 Joint. STAT6 is not in the 9 same-sign paths. SOX7 is Joint and is not in genes9. ILRUN has no GTEx expression row in the FUMA export used for Fig. 4. |
| Fig4 FUMA / mediation model fitting | [脚本归档未重训] | FUMA and two-step mediation were not rerun. ILRUN stays missing from the GTEx panel. |
| Fig5 expression percentages | [汇总表复算通过] | STAT6 PBMC Mono_CD16 38.15%; SLC25A38 PBMC B 3.61%; human TG SST 40.88% / 46.72%; mouse TG NP 55.22% / 38.49%. RP5-1068E13.7 is present only as a blank row (no zero imputation). |
| Fig5 PBMC contrast | [汇总表复算通过] | Primary contrast is MI_VM vs HC. MD is Meniere disease and is a disease control only. |
| Fig6 mouse TG differential expression | [汇总表复算通过] | IS vs Naive padj<0.05: NF1 Slc25a38, PEP Stat6, TRPM8 Stat6, cLTMR Slc25a38. CSD vs Naive padj<0.05 count=0. |
| Fig6 NP module scores | [汇总表复算通过] | OXPHOS padj IS=0.0101784046834515 CSD=0.00130913500302006; Heme_iron padj IS=0.0374569187377795 CSD=0.491882726416145; Inflammation_NP p IS=0.856876362848462 CSD=0.446308834996578 (no padj column). |
| Fig6 sagittal-posterior domain enrichment | [汇总表复算通过] | k=12 spots=3355 Spearman(Slc,Stat6)=-0.3147. domain 9 Stat6 enrich=1.538; domain 7 Slc enrich=1.153. |
| Fig6 GSE147747 / GSE201610 backup | [汇总表复算通过] | GSE201610 Spearman=0.189 p=0.5567; GSE147747 Spearman=-0.147 p=0.6488. |
| Fig6 human GBM exclusion | [汇总表复算通过] | No GBM tumor-slice table is stored under results_tables/Fig6. |
| Fig6 SpaGCN and Monocle3 training | [脚本归档未重训] | Domain labels and mouse TG trajectories were not refit. Scripts are in scripts/original/. |
| Fig7 Vina scores | [汇总表复算通过] | LY–STAT6 -6.7, LY–SLC -7.3, LDN–SLC -8.7. LDN minimization failed; no production trajectory. |
| Fig7 archived MD summary | [汇总表复算通过] | Archived summary kept for comparison. STAT6 dt=0.004 ps from the log; ligand median RMSD vs first frame 9.91 Å. SLC25A38 ligand median RMSD vs first frame 3.79 Å. MM-GBSA is absent. |
| Fig7 trajectory geometry | [原始轨迹复算通过] | Existing DCD files were reread. STAT6_SH2__LY-83583 lig_vs_first_median_A recomputed=9.9106 archived=9.9106; STAT6_SH2__LY-83583 lig_vs_input_median_A recomputed=11.3550 archived=11.3550; STAT6_SH2__LY-83583 dt_ps_from_log recomputed=0.0040 archived=0.0040; STAT6_SH2__LY-83583 hbond_mean recomputed=1.7211 archived=1.7211; STAT6_SH2__LY-83583 contact_4A_mean recomputed=60.8773 archived=60.8773; SLC25A38__LY-83583 lig_vs_first_median_A recomputed=3.7859 archived=3.7859; SLC25A38__LY-83583 lig_vs_input_median_A recomputed=5.3649 archived=5.3649; SLC25A38__LY-83583 dt_ps_from_log recomputed=0.0020 archived=0.0020; SLC25A38__LY-83583 hbond_mean recomputed=2.1047 archived=2.1047; SLC25A38__LY-83583 contact_4A_mean recomputed=48.3914 archived=48.3914. GPU MD was not restarted. |
| Fig7 100 ns GPU MD | [脚本归档未重训] | 73b_md_pipeline_gpu.sh is archived and was not executed. |
| Fig5 PBMC metacell WGCNA | [全量重跑通过] | WGCNA::blockwiseModules on sample x cell-type metacells; hdWGCNA R package not used. power=20 metacells=104 genes=3009 Mono_CD14 metacells=4 gene_module md5 match=True gene_kME md5 match=True. PHACTR1 green/M5 kME=0.737; CFDP1 turquoise/M1 kME=0.755; STAT6 green/M5 kME=0.836; SLC25A38 yellow/M4 kME=0.323; REEP3 turquoise/M1 kME=0.877; ILRUN turquoise/M1 kME=0.852; POLR3H grey/M0 kME=0.005; BCAR1 grey/M0 kME=-0.035. RP5 left missing=True. overlap rows 72 match locked counts and hypergeometric p=True. |
| Fig5 bulk WGCNA PRJEB40032 | [脚本归档未重训] | Official bulk modules were copied for the overlap table. blockwiseModules was not refit. |
| Repository hygiene | [汇总表复算通过] | files >50 MB: none; discarded names: none; path or username leftovers: none. |

Pending or failed steps: none.
