#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 drug screen on ClusterGVis co-trend genes (old docking discarded).

Method: Open Targets known drugs for each human co-trend gene.
Formal CMap τ is NOT computed here (still needs CLUE key or Level5 gctx).
"""
from __future__ import annotations
import os

import json
import re
import shutil
import time
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
BASE = ROOT / "data/08_results/27_fig7_sc_drug"
CO = BASE / "05_clustergvis_cotrend"
OUT = BASE / "06_cotrend_drug_screen"
FIG = ROOT / "figures/fig7_candidates"
OUT.mkdir(parents=True, exist_ok=True)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
STAGE_TO_PHASE = {
    "APPROVAL": 4, "PHASE_IV": 4, "PHASE_III": 3, "PHASE_II": 2,
    "PHASE_I": 1, "PHASE_0": 0, "EARLY": 0, "UNKNOWN": 0,
}
CORE = {"STAT6", "SLC25A38"}
HUMAN_OK = re.compile(r"^[A-Z][A-Z0-9-]{1,14}$")


def archive_old_drug_results() -> None:
    arch = BASE / "99_DISCARDED_pre_clustergvis_drugs"
    arch.mkdir(parents=True, exist_ok=True)
    note = (
        "Discarded. These used the old interim ligand set "
        "(tofacitinib/metoprolol/ruxolitinib/valproic acid), not ClusterGVis co-trend genes.\n"
    )
    (arch / "WHY_DISCARDED.txt").write_text(note)
    for rel in [
        "03_docking/docking_scores.tsv",
        "02_drug2cell_cns/Fig7_interim_dock_drugs_cns.tsv",
    ]:
        src = BASE / rel
        if src.exists():
            dest = arch / src.name
            shutil.copy2(src, dest)
    for name in [
        "Fig7C_docking_scores_draft.png",
        "Fig7C_docking_scores_draft.pdf",
        "Fig7C_docking_scores.tsv",
        "Fig7B_interim_cns_filter.png",
        "Fig7B_interim_cns_filter.pdf",
        "Fig7C_ligand_2d.png",
        "Fig7C_pose_sanity.png",
        "Fig7C_pose_sanity.pdf",
        "Fig7C_pose_min_distance.tsv",
        "Fig7_ALL_RESULTS_OVERVIEW.png",
        "Fig7_ALL_RESULTS_OVERVIEW.pdf",
        "Fig7_FULL_RESULTS_ONEPAGE.png",
        "Fig7_FULL_RESULTS_ONEPAGE.pdf",
    ]:
        src = FIG / name
        if src.exists():
            shutil.move(str(src), str(arch / name))


def ot_graphql(query: str, variables: dict) -> dict:
    payload = json.dumps({"query": query, "variables": variables}).encode()
    req = urllib.request.Request(
        OT_URL, data=payload, headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        return json.loads(resp.read().decode())


def fetch_drugs(symbol: str) -> list[dict]:
    q_id = """
    query ($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits { id name }
      }
    }
    """
    d = ot_graphql(q_id, {"q": symbol})
    hits = (((d or {}).get("data") or {}).get("search") or {}).get("hits") or []
    if not hits:
        return []
    ens = hits[0]["id"]
    q_drugs = """
    query ($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        approvedSymbol
        drugAndClinicalCandidates {
          rows {
            maxClinicalStage
            drug { name drugType maximumClinicalStage }
          }
        }
      }
    }
    """
    d2 = ot_graphql(q_drugs, {"ensemblId": ens})
    tgt = (((d2 or {}).get("data") or {}).get("target")) or {}
    rows = ((tgt.get("drugAndClinicalCandidates") or {}).get("rows")) or []
    out = []
    seen = set()
    for r in rows:
        drug = r.get("drug") or {}
        name = (drug.get("name") or "").strip()
        stage = r.get("maxClinicalStage") or drug.get("maximumClinicalStage") or ""
        key = name.lower()
        if not name or key in seen:
            continue
        seen.add(key)
        out.append({
            "gene": tgt.get("approvedSymbol") or symbol,
            "query_symbol": symbol,
            "drug_name": name,
            "phase": stage,
            "phase_num": STAGE_TO_PHASE.get(str(stage).upper(), 0),
            "drug_type": drug.get("drugType") or "",
        })
    return out


def load_genes() -> pd.DataFrame:
    df = pd.read_csv(CO / "ALL_cotrend_candidates_with_human.csv")
    df["human"] = df["human"].astype(str)
    df = df[df.human.map(lambda g: bool(HUMAN_OK.match(g)) and not g.endswith("RIK"))]
    return df


def main() -> None:
    archive_old_drug_results()
    genes = load_genes()
    genes.to_csv(OUT / "cotrend_genes_used.tsv", sep="\t", index=False)
    symbols = sorted(genes.human.unique())
    print(f"query Open Targets for {len(symbols)} human genes", flush=True)

    cache = OUT / "ot_raw_rows.tsv"
    rows: list[dict] = []
    done = set()
    if cache.exists():
        prev = pd.read_csv(cache, sep="\t")
        rows = prev.to_dict("records")
        done = set(prev.query_symbol.astype(str)) if "query_symbol" in prev.columns else set()
        print(f"  resume {len(done)} genes", flush=True)

    for i, sym in enumerate(symbols, 1):
        if sym in done:
            continue
        print(f"  [{i}/{len(symbols)}] {sym}", flush=True)
        try:
            got = fetch_drugs(sym)
        except Exception as e:
            print(f"    fail {e}", flush=True)
            got = []
        if not got:
            got = [{"query_symbol": sym, "gene": sym, "drug_name": "", "phase": "",
                    "phase_num": 0, "drug_type": "", "status": "none"}]
        else:
            for g in got:
                g["status"] = "hit"
        rows.extend(got)
        pd.DataFrame(rows).to_csv(cache, sep="\t", index=False)
        time.sleep(0.25)

    raw = pd.DataFrame(rows)
    hits = raw[raw.drug_name.fillna("").str.len() > 0].copy()
    hits.to_csv(OUT / "gene_drug_hits.tsv", sep="\t", index=False)

    # gene membership across scopes
    mem = (
        genes.groupby("human")
        .apply(lambda s: ";".join(sorted(set(s.scope + ":" + s.marker_anchor))), include_groups=False)
        .rename("modules")
        .reset_index()
        .rename(columns={"human": "gene"})
    )
    hits = hits.merge(mem, on="gene", how="left")

    # rank drugs
    def agg(g: pd.DataFrame) -> pd.Series:
        genes_hit = sorted(set(g.gene))
        return pd.Series({
            "n_genes": len(genes_hit),
            "genes": ";".join(genes_hit),
            "max_phase": int(g.phase_num.max()),
            "hits_STAT6": "STAT6" in genes_hit,
            "hits_SLC25A38": "SLC25A38" in genes_hit,
            "drug_type": g.drug_type.mode().iloc[0] if len(g.drug_type.dropna()) else "",
            "modules": ";".join(sorted(set(";".join(g.modules.dropna()).split(";")))),
        })

    rank = hits.groupby("drug_name", as_index=False).apply(agg, include_groups=False)
    # groupby apply may drop drug_name depending on pandas
    if "drug_name" not in rank.columns:
        rank = hits.groupby("drug_name").apply(agg, include_groups=False).reset_index()
    rank["core_hit"] = rank.hits_STAT6 | rank.hits_SLC25A38
    rank["score"] = rank.n_genes * 10 + rank.max_phase * 3 + rank.core_hit.astype(int) * 20
    rank = rank.sort_values(["score", "max_phase", "n_genes"], ascending=False)
    rank.to_csv(OUT / "drug_rank.tsv", sep="\t", index=False)

    gene_sum = (
        hits.groupby("gene")
        .agg(n_drugs=("drug_name", "nunique"), max_phase=("phase_num", "max"))
        .reset_index()
        .sort_values(["n_drugs", "max_phase"], ascending=False)
    )
    gene_sum.to_csv(OUT / "gene_druggability.tsv", sep="\t", index=False)

    # figure
    top = rank.head(20).iloc[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 6.2), gridspec_kw={"width_ratios": [1.35, 1]})
    colors = ["#E76F51" if c else "#2A9D8F" for c in top.core_hit]
    axes[0].barh(top.drug_name, top.n_genes, color=colors)
    axes[0].set_xlabel("Co-trend genes targeted")
    axes[0].set_title("Top drugs on ClusterGVis co-trend genes")
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    gs = gene_sum.head(15).iloc[::-1]
    bar_c = ["#E76F51" if g in CORE else "#264653" for g in gs.gene]
    axes[1].barh(gs.gene, gs.n_drugs, color=bar_c)
    axes[1].set_xlabel("Known drugs (Open Targets)")
    axes[1].set_title("Most druggable co-trend genes")
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)
    fig.suptitle("Fig7 drug screen — ClusterGVis co-trend (old ligands discarded)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG / "Fig7_cotrend_drug_screen.png", dpi=200)
    fig.savefig(FIG / "Fig7_cotrend_drug_screen.pdf")
    print(f"hits genes={hits.gene.nunique()} drugs={hits.drug_name.nunique()}", flush=True)
    print(rank.head(12).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
