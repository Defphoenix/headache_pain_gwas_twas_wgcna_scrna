# Data availability

This repository stores scripts, locked parameters, and small result tables. Count matrices, Seurat/AnnData objects, and genotypes are not included. Set `MIGRAINE_PROJECT_ROOT` to the analysis project that already holds those files (the parent of this repository when the tree is kept together). `config/params.yaml` records that location as `project_root: ".."`.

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
| UKB BIG40 | Brain imaging mediators (brainstem, hippocampus, and insula) |
| GSE269117 | PBMC scRNA. Primary contrast MI_VM vs HC. Coexpression is PBMC metacell WGCNA |
| GSE269114 | Paired PBMC scATAC. Not ingested |
| PRJEB40032 | Blood bulk RNA-seq and bulk WGCNA |
| GSE197289 | Human and mouse (Naive/Control/PBS/IS/CSD) trigeminal ganglion snRNA-seq; human has no migraine case labels |
| 10x Mouse Brain Sagittal Posterior | Main Visium section. SpaGCN k=12 |
| GSE147747 | Spatial backup, same k |
| GSE201610 | Spatial backup, same k |

Human glioblastoma Visium slices were inspected during exploration and are excluded from Fig. 6 in this repository.

`RP5-1068E13.7` (ENSG00000273148) is absent from the PBMC, human TG, mouse TG, and WGCNA expression matrices. It is left missing. No imputed value is written.

Fig. 7 uses ClusterGVis co-trend clustering of `Slc25a38` and `Stat6` along mouse trigeminal-ganglion pseudotime, with mouse–human ortholog mapping for those genes. Trigeminal staining validation images are wet-lab products outside this repository.

OpenGWAS access for `scripts/original/34_mediation_metabolite.py` requires a valid personal JWT. Provide it through `OPENGWAS_JWT`, `OPENGWAS_JWT_FILE`, or a project-root `.opengwas_jwt` file. Do not commit the token.
