#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Export GSE269117 annotated h5ad to MTX + metadata for PBMC metacell WGCNA.

The output folder name 10_hdWGCNA is historical. This export does not run the hdWGCNA R package.
"""
from __future__ import annotations
import os

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmwrite

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
H5AD = ROOT / "data/08_results/22_scRNA_GSE269117/objects/GSE269117.annotated.h5ad"
OUT = ROOT / "data/08_results/22_scRNA_GSE269117/10_hdWGCNA/00_seurat_input"
OUT.mkdir(parents=True, exist_ok=True)

print("load", H5AD)
adata = sc.read_h5ad(H5AD)
# prefer raw full genes if present
if adata.raw is not None:
    print("use adata.raw")
    ad = adata.raw.to_adata()
    ad.obs = adata.obs.copy()
    ad.obsm = adata.obsm.copy()
else:
    ad = adata

# keep useful obs
cols = [c for c in ["celltype_coarse", "Contrast", "Group_code", "SampleID", "leiden"] if c in ad.obs.columns]
meta = ad.obs[cols].copy()
meta.index.name = "barcode"
meta.to_csv(OUT / "metadata.tsv", sep="\t")

# gene names
genes = pd.DataFrame({"gene": ad.var_names.astype(str)})
genes.to_csv(OUT / "genes.tsv", sep="\t", index=False, header=False)

# counts matrix: genes × cells for MTX (Matrix Market), Seurat expects features×cells
X = ad.X
if not sparse.issparse(X):
    X = sparse.csr_matrix(X)
else:
    X = X.tocsr()
# ensure genes × cells
# AnnData X is cells × genes → transpose
Xt = X.T.tocsr()
mmwrite(OUT / "counts.mtx", Xt)

# UMAP
if "X_umap" in ad.obsm:
    umap = pd.DataFrame(ad.obsm["X_umap"], index=ad.obs_names, columns=["UMAP_1", "UMAP_2"])
    umap.to_csv(OUT / "umap.tsv", sep="\t")

print("cells", ad.n_obs, "genes", ad.n_vars)
print("wrote", OUT)
