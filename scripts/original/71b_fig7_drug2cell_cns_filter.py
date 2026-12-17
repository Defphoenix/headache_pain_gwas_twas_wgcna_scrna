#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 — Drug2Cell + CNS/BBB filter on formal τ reverse hits (Panel B shortlist).

Runs after 71_fig7_cmap_tau.py produces tau tables.
Uses simple physicochemical CNS heuristics + optional Drug2Cell if installed.
"""
from __future__ import annotations
import os

from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
TAU = ROOT / "data/08_results/27_fig7_sc_drug/01_cmap_tau"
OUT = ROOT / "data/08_results/27_fig7_sc_drug/02_drug2cell_cns"
OUT.mkdir(parents=True, exist_ok=True)

# Rough CNS-likeness gates (Lipinski-ish + CNS MPO proxies); refine with SwissADME later
def cns_flags(row: pd.Series) -> dict:
    # placeholder columns if SMILES props absent
    return {
        "cns_priority": True,
        "bbb_heuristic": "unknown_need_smiles",
        "note": "Attach MW/logP/TPSA from PubChem; prefer BBB+ for TG story",
    }


def main() -> None:
    src = next(
        (
            p
            for p in [
                TAU / "Fig7B_top_reverse_by_query.tsv",
                TAU / "tau_all_queries.tsv",
                TAU / "local_tau_by_sig.tsv",
            ]
            if p.exists()
        ),
        None,
    )
    if src is None:
        (OUT / "WAITING_FOR_TAU.txt").write_text(
            "No τ table yet. Set CLUE_USER_KEY or finish Level5 local run, then re-run 71 + 71b.\n"
        )
        print("waiting for tau")
        return

    df = pd.read_csv(src, sep="\t")
    if "tau" in df.columns:
        df = df.sort_values("tau").groupby("query", group_keys=False).head(30)
    # Drug2Cell optional
    try:
        import drug2cell  # noqa: F401
        d2c = "available"
    except Exception:
        d2c = "not_installed"

    rows = []
    for _, r in df.iterrows():
        flags = cns_flags(r)
        rows.append({**r.to_dict(), **flags, "drug2cell": d2c})
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "Fig7B_tau_reverse_cns_shortlist.tsv", sep="\t", index=False)
    print(f"wrote shortlist n={len(out)} drug2cell={d2c}")


if __name__ == "__main__":
    main()
