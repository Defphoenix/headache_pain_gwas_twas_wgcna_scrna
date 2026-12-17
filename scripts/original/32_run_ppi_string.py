#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 bulk: PPI / interaction neighborhood for panel genes.

Primary: STRING API (if reachable).
Fallback: high co-expression edges among panel+hubs+DEG from filtered logCPM
(labeled as coexpression_network when STRING unavailable).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_HUB = ROOT / "data/08_results/19_bulk_network/02_WGCNA/module_hubs_top20.tsv"
DEFAULT_DEG = ROOT / "data/08_results/19_bulk_network/01_DEG/all_contrasts.deg.tsv.gz"
DEFAULT_SYM = ROOT / "data/08_results/19_bulk_network/03_pathway/ensembl_to_symbol.tsv"
DEFAULT_LCPM = ROOT / "data/08_results/19_bulk_network/00_qc/logcpm.filtered.tsv.gz"
DEFAULT_OUT = ROOT / "data/08_results/19_bulk_network/04_PPI"
STRING = "https://string-db.org/api"


def try_string(symbols: list[str], timeout: int = 45) -> pd.DataFrame | None:
    genes = sorted({s for s in symbols if s})
    if len(genes) < 2:
        return None
    try:
        r = requests.post(
            f"{STRING}/json/get_string_ids",
            data={"identifiers": "\r".join(genes[:200]), "species": 9606, "limit": 1, "echo_query": 1},
            timeout=timeout,
        )
        r.raise_for_status()
        mapped = r.json()
        ids = [m["stringId"] for m in mapped if "stringId" in m]
        if len(ids) < 2:
            return None
        rr = requests.post(
            f"{STRING}/json/network",
            data={"identifiers": "%0d".join(ids), "species": 9606, "caller_identity": "newheadache_step5"},
            timeout=timeout,
        )
        rr.raise_for_status()
        return pd.DataFrame(rr.json())
    except Exception as e:
        print(f"STRING unavailable: {e}")
        return None


def coexpression_network(lcpm: pd.DataFrame, id2sym: dict, seed_ids: list[str], min_abs_cor: float = 0.7) -> pd.DataFrame:
    ids = [g for g in seed_ids if g in lcpm.index]
    if len(ids) < 2:
        return pd.DataFrame()
    sub = lcpm.loc[ids]
    c = np.corrcoef(sub.to_numpy())
    rows = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            r = float(c[i, j])
            if abs(r) >= min_abs_cor:
                a = id2sym.get(ids[i], ids[i])
                b = id2sym.get(ids[j], ids[j])
                rows.append(
                    {
                        "preferredName_A": a,
                        "preferredName_B": b,
                        "gene_id_A": ids[i],
                        "gene_id_B": ids[j],
                        "score": abs(r),
                        "cor": r,
                        "source": "coexpression_logcpm",
                    }
                )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", type=Path, default=DEFAULT_CAND)
    ap.add_argument("--hubs", type=Path, default=DEFAULT_HUB)
    ap.add_argument("--deg", type=Path, default=DEFAULT_DEG)
    ap.add_argument("--symbol_map", type=Path, default=DEFAULT_SYM)
    ap.add_argument("--lcpm", type=Path, default=DEFAULT_LCPM)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--use_string", action="store_true", help="try STRING API (may hang offline)")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    cand = pd.read_csv(args.candidates, sep="\t")
    panel_sym = cand["gene_symbol"].astype(str).tolist()
    panel_ids = cand["gene_id"].astype(str).tolist()
    id2sym = dict(zip(panel_ids, panel_sym))
    if args.symbol_map.is_file():
        sm = pd.read_csv(args.symbol_map, sep="\t")
        id2sym.update(dict(zip(sm["gene_id"].astype(str), sm["gene_symbol"].astype(str))))

    hubs = pd.read_csv(args.hubs, sep="\t") if args.hubs.is_file() else pd.DataFrame()
    deg = pd.read_csv(args.deg, sep="\t", compression="gzip")
    deg_ids = deg.loc[deg["sig_fdr10"], "gene_id"].astype(str).head(150).tolist()
    hub_ids = hubs["gene_id"].astype(str).head(60).tolist() if len(hubs) else []
    seed_ids = sorted(set(panel_ids) | set(hub_ids) | set(deg_ids))
    seed_sym = [id2sym.get(g, "") for g in seed_ids]
    seed_sym = [s for s in seed_sym if s]
    pd.DataFrame({"gene_id": seed_ids}).to_csv(args.outdir / "ppi_seed_gene_ids.tsv", sep="\t", index=False)
    pd.DataFrame({"gene_symbol": sorted(set(seed_sym))}).to_csv(args.outdir / "ppi_seed_genes.tsv", sep="\t", index=False)

    edges = None
    source = "coexpression_fallback"
    if args.use_string:
        edges = try_string(sorted(set(panel_sym + seed_sym[:80])))
        if edges is not None and not edges.empty:
            source = "STRING"
    if edges is None or edges.empty:
        print("Building coexpression network (STRING skipped or empty)")
        lcpm = pd.read_csv(args.lcpm, sep="\t", compression="gzip", index_col=0)
        edges = coexpression_network(lcpm, id2sym, seed_ids, min_abs_cor=0.75)
        source = "coexpression_fallback"

    if edges.empty:
        (args.outdir / "README.md").write_text("No edges from STRING or coexpression fallback.\n")
        print("Empty network")
        return

    edges.to_csv(args.outdir / "string_edges.tsv.gz", sep="\t", index=False, compression="gzip")
    a_col = "preferredName_A" if "preferredName_A" in edges.columns else "gene_id_A"
    b_col = "preferredName_B" if "preferredName_B" in edges.columns else "gene_id_B"
    nodes = pd.concat([edges[a_col], edges[b_col]]).value_counts()
    node_df = nodes.rename_axis("gene_symbol").reset_index(name="degree")
    node_df["in_34panel"] = node_df["gene_symbol"].isin(panel_sym)
    node_df.to_csv(args.outdir / "node_degree.tsv", sep="\t", index=False)

    panel_edges = edges[edges[a_col].isin(panel_sym) | edges[b_col].isin(panel_sym)]
    panel_edges.to_csv(args.outdir / "string_edges_touching_panel.tsv", sep="\t", index=False)

    cores = ["PHACTR1", "LRP1", "STAT6", "SLC25A38", "BCAR1", "CX3CR1"]
    neigh_rows = []
    for g in cores:
        sub = edges[(edges[a_col] == g) | (edges[b_col] == g)]
        for r in sub.itertuples(index=False):
            other = getattr(r, b_col) if getattr(r, a_col) == g else getattr(r, a_col)
            neigh_rows.append(
                {
                    "core_gene": g,
                    "neighbor": other,
                    "score": getattr(r, "score", None),
                    "in_34panel": other in panel_sym,
                }
            )
    pd.DataFrame(neigh_rows).to_csv(args.outdir / "core_gene_neighbors.tsv", sep="\t", index=False)
    (args.outdir / "README.md").write_text(
        f"# 04_PPI\n\nSource: **{source}**\nEdges: {len(edges)}\n"
        "Main: `string_edges.tsv.gz`, `node_degree.tsv`, `core_gene_neighbors.tsv`\n"
    )
    print(f"Wrote {args.outdir} source={source} edges={len(edges)}")


if __name__ == "__main__":
    main()
