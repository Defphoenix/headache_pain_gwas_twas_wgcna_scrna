# Data availability

This repository stores scripts, locked parameters, and small result tables. Count matrices, Seurat/AnnData objects, genotypes, and MD trajectories are not included. Set `MIGRAINE_PROJECT_ROOT` to the analysis project that already holds those files (the parent of this repository when the tree is kept together). `config/params.yaml` records that location as `project_root: ".."`.

Public data used in the paper:

| Resource | Role |
| --- | --- |
| FinnGen R13 | MIG, MA, and MO GWAS |
| Hautakangas 2022 | External migraine hit table and beta concordance |
| Gormley 2016 | External migraine hit table and beta concordance |
| GTEx v8, 13 tissues | S-PrediXcan, FUSION, and JTI weights |
| Bryois brain-cell sc-eQTL | Coloc, SuSiE, two-sample MR, and SMR+HEIDI |
| FUMA GTEx v8 | Fig. 4 tissue-expression panel. ILRUN is absent from that table |
| Nightingale NMR metabolites | Circulating metabolite mediators in the two-step mediation screen |
| UKB BIG40 | Brain imaging mediators (brainstem, hippocampus, insula) |
| GSE269117 | PBMC scRNA. Primary contrast MI_VM vs HC. Coexpression is PBMC metacell WGCNA |
| GSE269114 | Paired PBMC scATAC. Not ingested |
| PRJEB40032 | Blood bulk RNA-seq and bulk WGCNA |
| GSE197289 | Human trigeminal ganglion expression. No migraine case labels |
| 10x Mouse Brain Sagittal Posterior | Main Visium section. SpaGCN k=12 |
| GSE147747 | Spatial backup, same k |
| GSE201610 | Spatial backup, same k |
| CMap / LINCS | Fig. 7 connectivity (tau) screen |
| PDB 4Y5U | STAT6 SH2 structure used for docking and MD |
| AlphaFold Q96DW6 | SLC25A38 structure used for docking and MD |

Mouse TG counts used for Fig. 6 are the in-house processed IS and CSD experiment. They are not a public GEO series in this table.

Human glioblastoma Visium slices were inspected during exploration and are excluded from Fig. 6 in this repository.

`RP5-1068E13.7` (ENSG00000273148) is absent from the PBMC, human TG, mouse TG, and WGCNA expression matrices. It is left missing. No imputed value is written.

MD used the finished OpenMM GBSA-OBC2 trajectories. MM-GBSA was not computed. SLC25A38–LDN-193189 minimization failed, so that complex has no production trajectory.
