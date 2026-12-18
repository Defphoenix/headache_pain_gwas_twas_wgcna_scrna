#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Ingest GSE269117 + GSE197289 into data/09_scRNA/.

Source directory is --src or MIGRAINE_INGEST_SRC (default: data/09_scRNA_staging).
Downstream analysis must read data/ only.
"""
from __future__ import annotations
import os

import argparse
import hashlib
import re
import shutil
import tarfile
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DEFAULT_SRC = Path(os.environ.get("MIGRAINE_INGEST_SRC", ROOT / "data/09_scRNA_staging"))
DEFAULT_OUT = Path(os.environ.get("MIGRAINE_OUT_ROOT", ROOT / "data/09_scRNA"))

# GSM8306593_VM1_filtered_feature_bc_matrix.h5  (or _copy_.h5)
H5_RE = re.compile(
    r"^(GSM\d+)_(HC|MI|VM|MD)(\d+)_filtered_feature_bc_matrix(?:_copy_)?\.h5$",
    re.I,
)
GROUP_MAP = {
    "HC": "Healthy_control",
    "MI": "Migraine",
    "VM": "Vestibular_migraine",
    "MD": "Meniere_disease",
}


def _sha256(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def ingest_gse269117(src: Path, out_root: Path, force: bool = False) -> Path:
    dest = out_root / "GSE269117"
    raw = dest / "RAW"
    tar_path = src / "GSE269117_RAW.tar"
    if not tar_path.is_file():
        raise FileNotFoundError(f"Missing {tar_path}")

    if dest.exists() and not force:
        h5s = list(raw.glob("*.h5"))
        if len(h5s) >= 24 and (dest / "clinical.tsv").is_file():
            print(f"[GSE269117] skip (exists, {len(h5s)} h5); use --force to redo")
            return dest

    dest.mkdir(parents=True, exist_ok=True)
    if raw.exists():
        shutil.rmtree(raw)
    raw.mkdir(parents=True)

    print(f"[GSE269117] extracting {tar_path} → {raw}")
    with tarfile.open(tar_path, "r") as tf:
        # filter='data' avoids Python 3.14 DeprecationWarning on extractall
        try:
            tf.extractall(raw, filter="data")
        except TypeError:
            tf.extractall(raw)

    rows = []
    for h5 in sorted(raw.glob("*.h5")):
        m = H5_RE.match(h5.name)
        if not m:
            print(f"  WARN: unparsed filename {h5.name}")
            continue
        gsm, grp, num = m.group(1), m.group(2).upper(), m.group(3)
        sample_id = f"{grp}{num}"
        rows.append(
            {
                "SampleID": sample_id,
                "GSM": gsm,
                "Group_code": grp,
                "Group": GROUP_MAP.get(grp, grp),
                "h5_file": h5.name,
                "n_bytes": h5.stat().st_size,
            }
        )
    clin = pd.DataFrame(rows).sort_values(["Group_code", "SampleID"])
    clin.to_csv(dest / "clinical.tsv", sep="\t", index=False)

    counts = clin["Group_code"].value_counts().to_dict()
    manifest = pd.DataFrame(
        [
            {
                "source_tar": str(tar_path),
                "source_sha256": _sha256(tar_path),
                "n_h5": len(clin),
                "n_HC": counts.get("HC", 0),
                "n_MI": counts.get("MI", 0),
                "n_VM": counts.get("VM", 0),
                "n_MD": counts.get("MD", 0),
            }
        ]
    )
    manifest.to_csv(dest / "ingest_manifest.tsv", sep="\t", index=False)

    readme = f"""# GSE269117 — PBMC scRNA-seq (migraine / VM / MD)

Source: GEO [GSE269117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269117)
(López-Escámez et al., *Immunology* 2024; Multiome PBMC).
Ingested from the staging directory passed as --src (do **not** analyze from a staging folder).

Paired scATAC: GEO GSE269114 (not ingested in this step).

## Samples (n={len(clin)})
| Group_code | Group | n |
|------------|-------|---|
| HC | Healthy_control | {counts.get("HC", 0)} |
| MI | Migraine | {counts.get("MI", 0)} |
| VM | Vestibular_migraine | {counts.get("VM", 0)} |
| MD | Meniere_disease | {counts.get("MD", 0)} |

## Files
- `RAW/*.h5` — 10x `filtered_feature_bc_matrix.h5` (Gene Expression)
- `clinical.tsv` — SampleID, GSM, Group_code, Group, h5_file
- `ingest_manifest.tsv` — tar checksum + sample counts

## Label rule
Parsed from filename: `GSM*_{{HC|MI|VM|MD}}{{n}}_filtered_feature_bc_matrix*.h5`.
"""
    (dest / "README.md").write_text(readme)
    print(f"[GSE269117] done: {len(clin)} samples → {dest}")
    return dest


def ingest_gse197289(src: Path, out_root: Path, force: bool = False) -> Path:
    dest = out_root / "GSE197289"
    files = {
        "snRNA_human": [
            "GSE197289_snRNA-seq_human_raw_counts.RDS.gz",
            "GSE197289_snRNA-seq_human_barcode_meta.csv.gz",
        ],
        "snRNA_mouse": [
            "GSE197289_snRNA-seq_mouse_raw_counts.RDS.gz",
            "GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz",
        ],
        "snATAC_human": [
            "GSE197289_snATAC-seq_human_raw_counts.RDS.gz",
            "GSE197289_snATAC-seq_human_barcode_meta.csv.gz",
        ],
        "snATAC_mouse": [
            "GSE197289_snATAC-seq_mouse_raw_counts.RDS.gz",
            "GSE197289_snATAC-seq_mouse_barcode_meta.csv.gz",
        ],
    }
    for name in files["snRNA_human"]:
        if not (src / name).is_file():
            raise FileNotFoundError(f"Missing {src / name}")

    if dest.exists() and not force:
        ok = all((dest / sub / Path(f).name).is_file() for sub, fl in files.items() for f in fl)
        if ok and (dest / "README.md").is_file():
            print(f"[GSE197289] skip (exists); use --force to redo")
            return dest

    if dest.exists() and force:
        shutil.rmtree(dest)
    dest.mkdir(parents=True, exist_ok=True)

    man_rows = []
    for sub, flist in files.items():
        subdir = dest / sub
        subdir.mkdir(parents=True, exist_ok=True)
        for fname in flist:
            sp = src / fname
            if not sp.is_file():
                print(f"  WARN: missing {sp}")
                continue
            dp = subdir / fname
            print(f"[GSE197289] copy {fname} → {sub}/")
            shutil.copy2(sp, dp)
            man_rows.append(
                {
                    "subset": sub,
                    "file": fname,
                    "n_bytes": dp.stat().st_size,
                    "source_sha256": _sha256(sp),
                }
            )

    # Human barcode meta summary (columns + n nuclei)
    hmeta = dest / "snRNA_human" / "GSE197289_snRNA-seq_human_barcode_meta.csv.gz"
    if hmeta.is_file():
        meta = pd.read_csv(hmeta, compression="gzip")
        meta.head(0).to_csv(dest / "snRNA_human_meta_columns.tsv", sep="\t", index=False)
        summary = {
            "n_nuclei_human_snRNA": len(meta),
            "n_columns": meta.shape[1],
            "columns": ",".join(meta.columns.astype(str).tolist()),
        }
        # common annotation fields if present
        for col in ("celltype", "cell_type", "CellType", "cluster", "seurat_clusters", "donor", "sample", "species"):
            if col in meta.columns:
                summary[f"n_unique_{col}"] = meta[col].nunique(dropna=True)
        pd.DataFrame([summary]).to_csv(dest / "snRNA_human_meta_summary.tsv", sep="\t", index=False)
        # keep a slim clinical-like table if donor/sample columns exist
        keep = [c for c in meta.columns if c.lower() in {
            "barcode", "cell", "celltype", "cell_type", "cluster", "donor", "sample",
            "sex", "age", "species", "ncount_rna", "nfeature_rna",
        } or "type" in c.lower() or "donor" in c.lower() or "sample" in c.lower()]
        if keep:
            # only write unique sample-level if possible
            sample_cols = [c for c in keep if any(x in c.lower() for x in ("donor", "sample"))]
            if sample_cols:
                samp = meta[sample_cols].drop_duplicates()
                samp.to_csv(dest / "snRNA_human_samples.tsv", sep="\t", index=False)

    mmeta = dest / "snRNA_mouse" / "GSE197289_snRNA-seq_mouse_barcode_meta.csv.gz"
    if mmeta.is_file():
        meta_m = pd.read_csv(mmeta, compression="gzip")
        pd.DataFrame(
            [
                {
                    "n_nuclei_mouse_snRNA": len(meta_m),
                    "n_columns": meta_m.shape[1],
                    "columns": ",".join(meta_m.columns.astype(str).tolist()),
                }
            ]
        ).to_csv(dest / "snRNA_mouse_meta_summary.tsv", sep="\t", index=False)

    pd.DataFrame(man_rows).to_csv(dest / "ingest_manifest.tsv", sep="\t", index=False)

    n_h = ""
    n_m = ""
    if (dest / "snRNA_human_meta_summary.tsv").is_file():
        n_h = pd.read_csv(dest / "snRNA_human_meta_summary.tsv", sep="\t").iloc[0].get(
            "n_nuclei_human_snRNA", ""
        )
    if (dest / "snRNA_mouse_meta_summary.tsv").is_file():
        n_m = pd.read_csv(dest / "snRNA_mouse_meta_summary.tsv", sep="\t").iloc[0].get(
            "n_nuclei_mouse_snRNA", ""
        )

    readme = f"""# GSE197289 — Human & mouse trigeminal ganglion snRNA / snATAC

Source: GEO [GSE197289](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197289)
(Yang / Renthal et al., *Neuron* 2022; TG cell atlas for migraine / headache).
Browser: https://tg.painseq.com  
Ingested from the staging directory passed as --src (do **not** analyze from a staging folder).

## Contents
| Subdir | Assay | Notes |
|--------|-------|-------|
| `snRNA_human/` | snRNA-seq | raw counts RDS.gz + barcode meta (~{n_h} nuclei) |
| `snRNA_mouse/` | snRNA-seq | raw counts RDS.gz + barcode meta (~{n_m} nuclei) |
| `snATAC_human/` | snATAC-seq | optional for later |
| `snATAC_mouse/` | snATAC-seq | optional for later |

## Files
- `*/GSE197289_*.RDS.gz` — count matrices (R/Seurat-oriented)
- `*/GSE197289_*_barcode_meta.csv.gz` — per-nucleus annotations
- `snRNA_human_meta_summary.tsv` / `snRNA_mouse_meta_summary.tsv`
- `ingest_manifest.tsv` — per-file sha256

## Analysis note
Prefer **human snRNA** first for PHACTR1 / LRP1 / BCAR1 / SLC25A38 cell-type maps;
mouse for ortholog mechanism. Load RDS with R or convert via reticulate/anndata later.
"""
    (dest / "README.md").write_text(readme)
    print(f"[GSE197289] done → {dest}")
    return dest


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=DEFAULT_SRC)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--force", action="store_true")
    ap.add_argument(
        "--only",
        choices=["all", "GSE269117", "GSE197289"],
        default="all",
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    top = args.out / "README.md"
    top.write_text(
        """# 09_scRNA — single-cell / single-nucleus resources

Ingested copies for pipeline use. **Analysis scripts read this data directory.**

| Dataset | Role | Path |
|---------|------|------|
| GSE269117 | Human PBMC Multiome scRNA (MI/VM/MD/HC) | `GSE269117/` |
| GSE197289 | Human + mouse TG snRNA/snATAC (migraine atlas) | `GSE197289/` |

Bulk PBMC remains at `data/07_WGCNA/PRJEB40032/`.
"""
    )

    if args.only in ("all", "GSE269117"):
        ingest_gse269117(args.src, args.out, force=args.force)
    if args.only in ("all", "GSE197289"):
        ingest_gse197289(args.src, args.out, force=args.force)
    print("OK ingest complete:", args.out)


if __name__ == "__main__":
    main()
