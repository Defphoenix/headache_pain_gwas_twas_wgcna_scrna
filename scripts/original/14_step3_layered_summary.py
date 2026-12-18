#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Merge Step3a–c into gene-level accept/reject layers (no row drops)."""
from __future__ import annotations

import argparse
import os
import csv
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_CAND = ROOT / "data/08_results/07_candidates/MIGRAINE.candidates.tsv"
DEFAULT_BRYOIS = ROOT / "data/08_results/08_Bryois_eQTL/MIGRAINE.bryois_hits.tsv"
DEFAULT_COLOC = ROOT / "data/08_results/09_coloc/MIGRAINE.coloc_by_gene.tsv"
DEFAULT_SUSIE = ROOT / "data/08_results/10_coloc_susie/MIGRAINE.susie_by_gene.tsv"
DEFAULT_MR = ROOT / "data/08_results/11_multiSNP_MR/MIGRAINE.mr_by_gene.tsv"
DEFAULT_COLOC_FULL = ROOT / "data/08_results/09_coloc/MIGRAINE.coloc_full.tsv"
DEFAULT_OUT = ROOT / "data/08_results/12_step3_integration"


def load_tsv(path: Path) -> dict[str, dict]:
    if not path.is_file():
        return {}
    with path.open() as f:
        return {r["gene_symbol"]: r for r in csv.DictReader(f, delimiter="\t")}


def yn(x: bool) -> str:
    return "1" if x else "0"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cands = list(csv.DictReader(DEFAULT_CAND.open(), delimiter="\t"))
    bry = load_tsv(DEFAULT_BRYOIS)
    coloc = load_tsv(DEFAULT_COLOC)
    susie = load_tsv(DEFAULT_SUSIE)
    mr = load_tsv(DEFAULT_MR)

    # gene×cell full merge if coloc full exists
    if DEFAULT_COLOC_FULL.is_file():
        coloc_full = list(csv.DictReader(DEFAULT_COLOC_FULL.open(), delimiter="\t"))
        susie_full = (
            list(csv.DictReader((ROOT / "data/08_results/10_coloc_susie/MIGRAINE.susie_coloc_full.tsv").open(), delimiter="\t"))
            if (ROOT / "data/08_results/10_coloc_susie/MIGRAINE.susie_coloc_full.tsv").is_file()
            else []
        )
        mr_full = (
            list(csv.DictReader((ROOT / "data/08_results/11_multiSNP_MR/MIGRAINE.mr_full.tsv").open(), delimiter="\t"))
            if (ROOT / "data/08_results/11_multiSNP_MR/MIGRAINE.mr_full.tsv").is_file()
            else []
        )
        s_idx = {(r["gene_symbol"], r["cell_type"]): r for r in susie_full}
        m_idx = {(r["gene_symbol"], r["cell_type"]): r for r in mr_full}
        gc_rows = []
        for r in coloc_full:
            key = (r["gene_symbol"], r["cell_type"])
            s = s_idx.get(key, {})
            m = m_idx.get(key, {})
            gc_rows.append(
                {
                    "gene_symbol": r["gene_symbol"],
                    "gene_id": r["gene_id"],
                    "cell_type": r["cell_type"],
                    "coloc_status": r.get("status", ""),
                    "PP.H4.abf": r.get("PP.H4.abf", ""),
                    "coloc_layer": r.get("coloc_layer", ""),
                    "susie_status": s.get("status", ""),
                    "min_eqtl_p_in_cs": s.get("min_eqtl_p_in_cs", ""),
                    "susie_layer": s.get("susie_layer", ""),
                    "mr_status": m.get("status", ""),
                    "mr_primary_p": m.get("primary_p", ""),
                    "mr_primary_b": m.get("primary_b", ""),
                    "mr_n_iv": m.get("primary_n_iv", ""),
                    "mr_layer": m.get("mr_layer", ""),
                }
            )
        with (args.out_dir / "MIGRAINE.step3_gene_cell_full.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(gc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(gc_rows)

    summary_rows = []
    accept_rows = []
    for c in cands:
        sym = c["gene_symbol"]
        b = bry.get(sym, {})
        co = coloc.get(sym, {})
        su = susie.get(sym, {})
        m = mr.get(sym, {})

        n_cells = int(b.get("n_cells_usable") or 0)
        max_pp = co.get("max_PPH4") or ""
        try:
            max_pp_f = float(max_pp) if max_pp != "" else float("nan")
        except ValueError:
            max_pp_f = float("nan")

        L0 = True
        L1 = n_cells >= 1
        L2soft = max_pp_f == max_pp_f and max_pp_f >= 0.4  # extra-lenient layer
        L2 = (co.get("n_pass_suggestive") and int(co["n_pass_suggestive"]) >= 1) or (
            max_pp_f == max_pp_f and max_pp_f >= 0.5
        )
        L3 = (co.get("n_pass_strict") and int(co["n_pass_strict"]) >= 1) or (
            max_pp_f == max_pp_f and max_pp_f >= 0.8
        )
        L4 = int(su.get("n_pass_suggestive") or 0) >= 1
        L4s = int(su.get("n_pass_strict") or 0) >= 1
        L5 = int(m.get("n_pass_suggestive") or 0) >= 1
        L6 = int(m.get("n_pass_strict") or 0) >= 1

        # narrative noise flag (not used to drop)
        is_noise = c.get("screen_priority") == "deprioritize"

        # overall accept tiers for reading
        if L3 and (L5 or L4):
            overall = "high_confidence"
        elif L3 or (L2 and L5):
            overall = "moderate"
        elif L2 or L5 or L4 or L2soft:
            overall = "suggestive"
        elif L1:
            overall = "bryosis_only"
        else:
            overall = "no_brain_eqtl"

        if is_noise:
            overall = overall + "|noise_flag"

        summary_rows.append(
            {
                "rank_mig": c.get("rank_mig", ""),
                "gene_symbol": sym,
                "gene_id": c["gene_id"],
                "module": c.get("module", ""),
                "screen_priority": c.get("screen_priority", ""),
                "n_cells_Bryois": n_cells,
                "coloc_max_PPH4": max_pp,
                "coloc_best_cell": co.get("best_cell", ""),
                "coloc_best_layer": co.get("best_layer", ""),
                "susie_best_cell": su.get("best_cell", ""),
                "susie_best_layer": su.get("best_layer", ""),
                "susie_best_min_eqtl_p_in_cs": su.get("best_min_eqtl_p_in_cs", ""),
                "mr_best_cell": m.get("best_cell", ""),
                "mr_best_p": m.get("best_p", ""),
                "mr_best_b": m.get("best_b", ""),
                "mr_best_layer": m.get("best_layer", ""),
                "overall_tier": overall,
                "L0_in_panel": yn(L0),
                "L1_has_Bryois": yn(L1),
                "L2soft_coloc_PPH4ge0.4": yn(L2soft),
                "L2_coloc_sug": yn(L2),
                "L3_coloc_strict": yn(L3),
                "L4_susie_sug": yn(L4),
                "L4s_susie_strict": yn(L4s),
                "L5_MR_nominal": yn(L5),
                "L6_MR_multiIV": yn(L6),
            }
        )
        accept_rows.append(
            {
                "gene_symbol": sym,
                "gene_id": c["gene_id"],
                "screen_priority": c.get("screen_priority", ""),
                "overall_tier": overall,
                "L0_in_panel": yn(L0),
                "L1_has_Bryois": yn(L1),
                "L2soft_coloc_PPH4ge0.4": yn(L2soft),
                "L2_coloc_sug_PPH4ge0.5": yn(L2),
                "L3_coloc_strict_PPH4ge0.8": yn(L3),
                "L4_susie_sug": yn(L4),
                "L4s_susie_strict": yn(L4s),
                "L5_MR_p_lt0.05": yn(L5),
                "L6_MR_multiIV": yn(L6),
            }
        )

    with (args.out_dir / "MIGRAINE.step3_gene_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    with (args.out_dir / "MIGRAINE.step3_accept_matrix.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(accept_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(accept_rows)

    # counts
    from collections import Counter

    tiers = Counter(r["overall_tier"] for r in summary_rows)
    readme = args.out_dir / "README.md"
    readme.write_text(
        f"""# 12_step3_integration — layered accept/reject

## Primary tables
- `MIGRAINE.step3_gene_summary.tsv` — per gene, all metrics + layers
- `MIGRAINE.step3_accept_matrix.tsv` — gene × layer 0/1 (easy Excel filter)
- `MIGRAINE.step3_gene_cell_full.tsv` — gene×cell coloc/susie/MR

## Layers
| Layer | Meaning |
|-------|---------|
| L0 | In 34-gene panel |
| L1 | ≥1 Bryois cell with cis eQTL |
| L2 | coloc PP.H4 ≥ 0.5 in any cell |
| L3 | coloc PP.H4 ≥ 0.8 in any cell |
| L4 / L4s | SuSiE CS–eQTL suggestive / strict |
| L5 | MR p<0.05 (≥1 IV) |
| L6 | MR p<0.05 and ≥2 IV |

`screen_priority=deprioritize` only adds `noise_flag` to overall_tier; genes are **not removed**.

## Tier counts
{chr(10).join(f'- {k}: {v}' for k,v in sorted(tiers.items()))}
""",
        encoding="utf-8",
    )
    print("Wrote integration tables:")
    for k, v in sorted(tiers.items()):
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
