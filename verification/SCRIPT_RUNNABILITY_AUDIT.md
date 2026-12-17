# Script runnability audit

Date of this run: 2026-12-17. The PBMC network in this repository is **PBMC metacell WGCNA** (`WGCNA::blockwiseModules` on sample × cell-type metacells). Expected Fig. 5G metrics are in `verification/locked_fig5g_reference/pbmc_expected_metrics.tsv`.

## 1. Clean-room run of `bash scripts/run_all.sh`

`results_tables/Fig5/pbmc_metacell_wgcna/` did not exist before this command. `scripts/run_all.sh` created that directory and filled it from the exported count matrix (the same MTX the original metacell script reads). The shell process exited 0. Wall clock was 337 seconds.

Input is the already exported genes × cells matrix. This run did not download GSE269117 again and did not repeat cell QC or cell-type annotation. It did rebuild metacells and `blockwiseModules` from that matrix.

| Step | Exit | Elapsed |
| --- | ---: | ---: |
| `check_before` (`check_reproducibility.py --skip-pbmc-wait`) | 0 | <1 s |
| `pbmc_metacell_wgcna` | 0 | 141 s |
| `fig7_trajectory` (existing DCD only) | 0 | 189 s |
| `check_after` | 0 | <1 s |

`check_before` marks PBMC metacell WGCNA as PENDING and still exits 0. `check_after` reports pending or failed steps: none. Full text is `verification/VERIFICATION_REPORT.md`. Step lines are in `verification/run_logs/run_all.log`.

### Re-run versus the locked Fig. 5G baseline

The lock used by `check_reproducibility.py` is `verification/locked_fig5g_reference/pbmc_expected_metrics.tsv` (MD5 of `gene_module.tsv` and `gene_kME.tsv`, module sizes, metacell count, and the four `Mono_CD14` ids) plus `module_overlap_counts.tsv`. Duplicate baseline copies are not kept in this repository.

| Check | Result |
| --- | --- |
| Soft power | 20 (`pickSoftThreshold` `powerEstimate`; signed R² at power 20 = 0.866) |
| Metacells / network genes | 104 / 3009 |
| `Mono_CD14` | 4 metacells kept: `HC6\|\|Mono_CD14` (HC), `MD12\|\|Mono_CD14` (MD), `MD15\|\|Mono_CD14` (MD), `VM3\|\|Mono_CD14` (MI_VM). Groups below 20 cells are dropped by the locked rule. |
| `gene_module.tsv` | MD5 matches `pbmc_expected_metrics.tsv` |
| `gene_kME.tsv` | MD5 matches `pbmc_expected_metrics.tsv` |
| Bulk overlap | 72 bulk × PBMC module pairs. Overlap counts and hypergeometric p match the locked table |
| Core-gene bulk vs PBMC table | 12 genes, module colors, labels, and kME match the locked Fig. 5G table |
| `RP5-1068E13.7` | Absent. `in_network=FALSE`. Not imputed |
| Package flag in `run_record.txt` | `hdWGCNA_R_package_used: FALSE` |

genes9 from this re-run:

| Gene | Module | Color | kME to assigned module |
| --- | ---: | --- | ---: |
| STAT6 | 5 | green | 0.83599065674686 |
| PHACTR1 | 5 | green | 0.737422803512987 |
| ILRUN | 1 | turquoise | 0.851986332350354 |
| REEP3 | 1 | turquoise | 0.877121720123538 |
| CFDP1 | 1 | turquoise | 0.754894595329474 |
| SLC25A38 | 4 | yellow | 0.322621633751948 |
| POLR3H | 0 | grey | 0.005415306287363 |
| BCAR1 | 0 | grey | -0.0352059782770113 |
| RP5-1068E13.7 |  |  | not in the network |

WGCNA 1.74, Matrix 1.7.6, R 4.4.3. Seed 1. Signed network, `minModuleSize` 20, `mergeCutHeight` 0.25, `pamRespectsDendro` false, 40 threads (same `allowWGCNAThreads()` call as the original script). Bulk WGCNA was not refit.

### Files written by this run

| File | Bytes |
| --- | ---: |
| `results_tables/Fig5/pbmc_metacell_wgcna/chosen_power.txt` | 3 |
| `results_tables/Fig5/pbmc_metacell_wgcna/soft_threshold_fit.csv` | 1669 |
| `results_tables/Fig5/pbmc_metacell_wgcna/metacell_metadata.tsv` | 2567 |
| `results_tables/Fig5/pbmc_metacell_wgcna/metacell_celltype_counts.tsv` | 81 |
| `results_tables/Fig5/pbmc_metacell_wgcna/gene_module.tsv` | 48274 |
| `results_tables/Fig5/pbmc_metacell_wgcna/gene_kME.tsv` | 544750 |
| `results_tables/Fig5/pbmc_metacell_wgcna/genes9_membership.tsv` | 385 |
| `results_tables/Fig5/pbmc_metacell_wgcna/core_genes_module_membership.tsv` | 549 |
| `results_tables/Fig5/pbmc_metacell_wgcna/core_genes_bulk_vs_sc_modules.tsv` | 1152 |
| `results_tables/Fig5/pbmc_metacell_wgcna/module_overlap_counts.tsv` | 3064 |
| `results_tables/Fig5/pbmc_metacell_wgcna/module_sizes.tsv` | 109 |
| `results_tables/Fig5/pbmc_metacell_wgcna/run_record.txt` | 623 |
| `env/sessionInfo_pbmc_metacell_wgcna.txt` | 2473 |

`scripts/06_fig7_recompute_md.py` rewrote `results_tables/Fig7/Fig7D_MD_recomputed.tsv` from the existing trajectories. GPU MD was not restarted.

## 2. Syntax, path, and size audit

Final tree, after the one-line fix below:

| Kind | Files | Failures |
| --- | ---: | ---: |
| `Rscript -e "parse(file=...)"` | 13 | 0 |
| `python -m py_compile` | 71 | 0 |
| `bash -n` | 10 | 0 |

`scripts/original/53_slc_mainfig_improved_vko.R` had one unmatched `)` after `print(claim)`. That character was removed so the file parses. The statements above it were not changed. Bytecode was written outside this tree; the repository contains no `__pycache__` or `.pyc`.

Repository scan after the run:

- Files larger than 50 MB: none
- Names containing `_old` or `_discarded`: none
- Machine-absolute project path or username left in text files: none

## 3. Fig. 2 beta concordance: Pearson, not Spearman

`results_tables/Fig2/beta_alignment_report.txt` stores 0.9689475034557151, 0.95728415393586, and 0.9842888231630482 under the key `rho`. Rounded to three decimals those are 0.969, 0.957, and 0.984.

They are Pearson correlations. The function is `plot_beta_scatter` in `temp/paper_fig_an/Fig2/Fig2_beta_concordance/src/scatter_panels.py` (under `MIGRAINE_PROJECT_ROOT`). It imports `scipy.stats` and calls `stats.pearsonr`. There is no `spearmanr` in that function. The return dict saves that Pearson r as `rho`, which is what the report prints.

```python
from scipy import stats

def plot_beta_scatter(
    df: pd.DataFrame,
    ...
    # Pearson
    if len(x) >= 3:
        rho, p_rho = stats.pearsonr(x, y)
    else:
        rho, p_rho = np.nan, np.nan
```

The slope next to each rho is a separate OLS fit, `stats.linregress(x, y)`.

Recomputing Pearson r inside `verification/check_reproducibility.py` (`pearson`) reproduces the stored values: panel b n=89 r=0.96895, panel c n=92 r=0.95728, panel d n=293 r=0.98429.

## 4. Fig. 6 mouse TG pseudobulk DE

Source table: `results_tables/Fig6/Fig6B_author_STAT6_SLC.csv` (54 rows). This audit reads that stored author table. It does not refit the pseudobulk model.

`padj < 0.05` occurs in exactly four rows. All four are `IS vs Naive`. `CSD vs Naive` with `padj < 0.05` has count 0.

| Subtype | Contrast | Gene | log2FC | P | padj |
| --- | --- | --- | ---: | ---: | ---: |
| cLTMR | IS vs Naive | Slc25a38 | -0.995158336578062 | 0.000349035039989989 | 0.044737363323368 |
| NF1 | IS vs Naive | Slc25a38 | -0.863667458406203 | 0.000375319080217613 | 0.0289835668908921 |
| PEP | IS vs Naive | Stat6 | -0.874962536767836 | 0.000405683432491585 | 0.0407320400727954 |
| TRPM8 | IS vs Naive | Stat6 | -0.861759233535751 | 0.000182713669399132 | 0.0160256044725127 |

The same four subtype–gene tests under `CSD vs Naive` are not significant:

| Subtype | Contrast | Gene | log2FC | P | padj |
| --- | --- | --- | ---: | ---: | ---: |
| cLTMR | CSD vs Naive | Slc25a38 | -0.56863521448882 | 0.00313677311996414 | 0.166052083661438 |
| NF1 | CSD vs Naive | Slc25a38 | -0.411423033784344 | 0.097720072057131 | 0.527215916421667 |
| PEP | CSD vs Naive | Stat6 | -0.895450201443994 | 0.00289792417545681 | 0.146768319080879 |
| TRPM8 | CSD vs Naive | Stat6 | -0.705267254571596 | 0.0326101171578109 | 0.216664788824552 |
