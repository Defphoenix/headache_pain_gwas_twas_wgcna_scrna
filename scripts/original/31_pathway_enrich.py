#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 bulk: pathway enrichment via Enrichr API (GO/KEGG/Reactome).

Enriches:
- DEG sets (sig_fdr10) per contrast
- WGCNA modules (non-grey)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DEG = ROOT / "data/08_results/19_bulk_network/01_DEG/all_contrasts.deg.tsv.gz"
DEFAULT_MOD = ROOT / "data/08_results/19_bulk_network/02_WGCNA/gene_module.tsv"
DEFAULT_OUT = ROOT / "data/08_results/19_bulk_network/03_pathway"
DEFAULT_MAP = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"

LIBRARIES = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
]
ENRICHR = "https://maayanlab.cloud/Enrichr"


def ensembl_to_symbol_map(candidates: Path, deg: pd.DataFrame, mod: pd.DataFrame) -> dict[str, str]:
    m = {}
    if candidates.is_file():
        c = pd.read_csv(candidates, sep="\t")
        for r in c.itertuples(index=False):
            m[str(r.gene_id)] = str(r.gene_symbol)
    # mygene-less fallback: keep Ensembl if unknown; Enrichr prefers symbols.
    # Use biomart-free: map via mygene API in batch for module/DEG genes.
    needed = set(deg["gene_id"].astype(str)) | set(mod["gene_id"].astype(str))
    missing = [g for g in needed if g not in m]
    if missing:
        print(f"Mapping {len(missing)} Ensembl IDs via mygene.info …")
        for i in range(0, len(missing), 1000):
            batch = missing[i : i + 1000]
            r = requests.post(
                "https://mygene.info/v3/query",
                json={"q": batch, "scopes": "ensembl.gene", "fields": "symbol", "species": "human"},
                timeout=120,
            )
            r.raise_for_status()
            for hit in r.json():
                q = str(hit.get("query", ""))
                sym = hit.get("symbol")
                if q and sym:
                    m[q] = sym
            time.sleep(0.2)
    return m


def enrichr_genes(gene_symbols: list[str], description: str) -> list[dict]:
    genes = sorted({g for g in gene_symbols if g and isinstance(g, str)})
    if len(genes) < 5:
        return []
    payload = {"list": (None, "\n".join(genes)), "description": (None, description)}
    r = requests.post(f"{ENRICHR}/addList", files=payload, timeout=120)
    r.raise_for_status()
    user_list_id = r.json()["userListId"]
    rows = []
    for lib in LIBRARIES:
        rr = requests.get(
            f"{ENRICHR}/enrich",
            params={"userListId": user_list_id, "backgroundType": lib},
            timeout=120,
        )
        rr.raise_for_status()
        data = rr.json().get(lib, [])
        for item in data[:50]:
            # Enrichr: [rank, term, pval, zscore, combined, genes, adj_p, ...]
            rows.append(
                {
                    "set_name": description,
                    "library": lib,
                    "rank": item[0],
                    "term": item[1],
                    "pval": item[2],
                    "odds_ratio": item[3] if len(item) > 3 else None,
                    "combined_score": item[4] if len(item) > 4 else None,
                    "genes": item[5] if len(item) > 5 else None,
                    "adj_pval": item[6] if len(item) > 6 else None,
                }
            )
        time.sleep(0.3)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--deg", type=Path, default=DEFAULT_DEG)
    ap.add_argument("--modules", type=Path, default=DEFAULT_MOD)
    ap.add_argument("--candidates", type=Path, default=DEFAULT_MAP)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    deg = pd.read_csv(args.deg, sep="\t", compression="gzip")
    mod = pd.read_csv(args.modules, sep="\t")
    id2sym = ensembl_to_symbol_map(args.candidates, deg, mod)
    map_df = pd.DataFrame([{"gene_id": k, "gene_symbol": v} for k, v in id2sym.items()])
    map_df.to_csv(args.outdir / "ensembl_to_symbol.tsv", sep="\t", index=False)

    all_rows = []
    # DEG sets
    for contrast, sub in deg.groupby("contrast"):
        genes = sub.loc[sub["sig_fdr10"], "gene_id"].map(lambda x: id2sym.get(str(x), ""))
        genes = [g for g in genes if g]
        print(f"Enrich DEG {contrast}: {len(genes)} symbols")
        all_rows.extend(enrichr_genes(genes, f"DEG::{contrast}::fdr10"))

    # modules
    for mname, sub in mod.groupby("module"):
        if mname == "grey":
            continue
        genes = [id2sym.get(str(g), "") for g in sub["gene_id"]]
        genes = [g for g in genes if g]
        # cap large modules to top? use all if <=500 else random sample of 500 for API
        if len(genes) > 500:
            genes = sorted(genes)[:500]
        print(f"Enrich module {mname}: {len(genes)} symbols")
        all_rows.extend(enrichr_genes(genes, f"WGCNA::{mname}"))

    out = pd.DataFrame(all_rows)
    out.to_csv(args.outdir / "enrichr_results.tsv.gz", sep="\t", index=False, compression="gzip")
    if len(out):
        top = out.sort_values(["set_name", "adj_pval", "pval"]).groupby("set_name", as_index=False).head(15)
        top.to_csv(args.outdir / "enrichr_top15_per_set.tsv", sep="\t", index=False)
    print("Wrote", args.outdir, "rows", len(out))


if __name__ == "__main__":
    main()
