#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Step5 extra: gene → vascular/BP → migraine mediation (reuse metabolite runner)."""
from __future__ import annotations

import argparse
import os
import importlib.util
import sys
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"]) if os.environ.get("MIGRAINE_PROJECT_ROOT") else Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "data/08_results/18_mediation_MR/C_vascular"

# Prefer well-known OpenGWAS IDs; script skips empty tophits gracefully.
VASC_IDS = [
    "ieu-b-38",  # SBP Evangelou
    "ieu-b-39",  # DBP Evangelou
    "ebi-a-GCST005195",  # CAD (NOT ieu-b-2, which is Alzheimer)
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--ids", nargs="*", default=VASC_IDS)
    ap.add_argument("--genes", nargs="*", default=None)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    path = Path(__file__).resolve().parent / "34_mediation_metabolite.py"
    spec = importlib.util.spec_from_file_location("med_met", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)

    argv = ["34_mediation_metabolite.py", "--outdir", str(args.outdir), "--met_ids", *args.ids]
    if args.genes:
        argv += ["--genes", *args.genes]
    sys.argv = argv
    mod.main()
    (args.outdir / "README.md").write_text(
        "# C_vascular — gene → BP/CAD → FinnGen MIGRAINE\n\n"
        f"Mediators: {', '.join(args.ids)}\n"
        "Same two-step framework as A_metabolite.\n"
        "Main: `twostep_indirect.tsv`\n"
    )


if __name__ == "__main__":
    main()
