#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Build mouse→human symbol map from NCBI gene_info (+ optional gene_orthologs).

Fallback chain:
  1) gene_orthologs.gz taxid 10090↔9606 via GeneID
  2) case-insensitive Symbol match mouse↔human
  3) uppercase mouse symbol
"""
from __future__ import annotations
import os

import gzip
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
META = ROOT / "data/08_results/27_fig7_sc_drug/meta"
DE = ROOT / "figures/fig6_v3/stats_tables/Fig6B2_subtype_gene_contrasts.csv"
OUT = META / "mouse_to_human_symbol.tsv"

MOUSE_GI = META / "Mus_musculus.gene_info.gz"
HUMAN_GI = META / "Homo_sapiens.gene_info.gz"
ORTH = META / "gene_orthologs.gz"


def read_gene_info(path: Path) -> pd.DataFrame:
    cols = [
        "tax_id", "GeneID", "Symbol", "LocusTag", "Synonyms", "dbXrefs",
        "chromosome", "map_location", "description", "type_of_gene",
        "Symbol_from_nomenclature_authority", "Full_name_from_nomenclature_authority",
        "Nomenclature_status", "Other_designations", "Modification_date",
        "Feature_type",
    ]
    df = pd.read_csv(path, sep="\t", comment="#", header=None, names=cols, dtype=str)
    return df[["GeneID", "Symbol", "Synonyms", "type_of_gene"]]


def main() -> None:
    genes = pd.read_csv(DE, usecols=["gene_mouse"])["gene_mouse"].astype(str).unique().tolist()
    if not MOUSE_GI.exists():
        raise SystemExit(f"missing {MOUSE_GI}")
    if not HUMAN_GI.exists():
        raise SystemExit(f"missing {HUMAN_GI} — download NCBI Homo_sapiens.gene_info.gz first")

    mm = read_gene_info(MOUSE_GI)
    hs = read_gene_info(HUMAN_GI)
    mm_sym2id = dict(zip(mm["Symbol"], mm["GeneID"]))
    # also synonyms for mouse
    for _, r in mm.iterrows():
        for s in str(r["Synonyms"]).split("|"):
            if s and s != "-" and s not in mm_sym2id:
                mm_sym2id[s] = r["GeneID"]
    hs_id2sym = dict(zip(hs["GeneID"], hs["Symbol"]))
    hs_sym_upper = {str(s).upper(): str(s) for s in hs["Symbol"].dropna()}

    # ortholog GeneID map
    id_mm2hs: dict[str, str] = {}
    if ORTH.exists():
        try:
            with gzip.open(ORTH, "rt") as f:
                header = f.readline()
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 5:
                        continue
                    tax, gid, rel, otax, ogid = parts[:5]
                    if tax == "10090" and otax == "9606" and rel == "Ortholog":
                        id_mm2hs[gid] = ogid
                    elif tax == "9606" and otax == "10090" and rel == "Ortholog":
                        id_mm2hs[ogid] = gid
        except EOFError:
            print("gene_orthologs.gz truncated — skipping ID orthologs")

    rows = []
    for g in genes:
        method = None
        human = None
        mid = mm_sym2id.get(g)
        if mid and mid in id_mm2hs:
            hid = id_mm2hs[mid]
            human = hs_id2sym.get(hid)
            if human:
                method = "ncbi_ortholog"
        if human is None:
            # symbol match
            if g.upper() in hs_sym_upper:
                human = hs_sym_upper[g.upper()]
                method = "symbol_casefold"
        if human is None:
            human = g.upper()
            method = "uppercase_fallback"
        rows.append({"gene_mouse": g, "gene_human": human, "orthology_type": method})

    out = pd.DataFrame(rows)
    out.to_csv(OUT, sep="\t", index=False)
    print(out["orthology_type"].value_counts().to_string())
    print(f"wrote {OUT} n={len(out)}")


if __name__ == "__main__":
    main()
