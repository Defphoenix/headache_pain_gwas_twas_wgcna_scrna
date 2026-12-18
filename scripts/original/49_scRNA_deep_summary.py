#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
import os
"""Summarize PBMC+TG deep modules into 24_scRNA_core_overlay add-on tables."""
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
_out_root = os.environ.get("MIGRAINE_OUT_ROOT")
OUT = Path(_out_root) / "24_scRNA_core_overlay" if _out_root else ROOT / "data/08_results/24_scRNA_core_overlay"
PBMC = ROOT / "data/08_results/22_scRNA_GSE269117"
TG = ROOT / "data/08_results/23_scRNA_GSE197289"
KO = ["PHACTR1", "LRP1", "CFDP1", "BCAR1", "STAT6", "SLC25A38"]

OUT.mkdir(parents=True, exist_ok=True)

pbmc_v = pd.read_csv(PBMC / "08_virtual_ko/virtual_ko_summary.tsv", sep="\t")
tg_v = pd.read_csv(TG / "05_virtual_ko/virtual_ko_summary.tsv", sep="\t")
m = pbmc_v.merge(tg_v, on="gene", how="outer", suffixes=("_pbmc", "_tg"))
m.to_csv(OUT / "virtual_ko_pbmc_tg_summary.tsv", sep="\t", index=False)

# top immune / met deltas
imm = pd.read_csv(PBMC / "07_immune/immune_MI_VM_vs_HC.tsv", sep="\t")
imm_sig = imm[imm["padj_bh"] < 0.05].sort_values("pval_mw")
imm_sig.head(40).to_csv(OUT / "pbmc_immune_sig_top40.tsv", sep="\t", index=False)

met = pd.read_csv(PBMC / "06_metabolism_deep/metabolism_MI_VM_vs_HC.tsv", sep="\t")
met_sig = met[met["padj_bh"] < 0.05].sort_values("pval_mw")
met_sig.head(40).to_csv(OUT / "pbmc_metabolism_sig_top40.tsv", sep="\t", index=False)

# top LR deltas
lr = PBMC / "05_cellcomm/lr_delta_MI_VM_vs_HC.tsv"
if lr.is_file():
    d = pd.read_csv(lr, sep="\t")
    d.head(40).to_csv(OUT / "pbmc_lr_delta_top40.tsv", sep="\t", index=False)

(OUT / "DEEP_MODULES_README.md").write_text(
    """# Deep modules summary (post 22/23)

Added after user approval: cell communication, metabolism, immune, virtual KO (6 genes).

| Dataset | Paths |
|---------|-------|
| PBMC | `22_scRNA_GSE269117/{05_cellcomm,06_metabolism_deep,07_immune,08_virtual_ko}` |
| TG human | `23_scRNA_GSE197289/{02_cellcomm,03_metabolism_deep,04_immune,05_virtual_ko}` |

Virtual KO is a **computational proxy** (high vs low expressors), not experimental knockout.
TG SST-based KOs have small n_high — interpret cautiously; LRP1 in Fibroblast_Mgp is stronger.

Animal GSE213105 + CRA029421: not present under data/ — awaiting download.
Drug prediction: deferred.
"""
)
print(m.to_string(index=False))
print("OK deep summary →", OUT)
