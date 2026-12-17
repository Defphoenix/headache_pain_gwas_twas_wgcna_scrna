#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 non-GPU continuation after formal τ:
  1) Map reverse BRD perts → drug name + SMILES (CLUE /perts + siginfo)
  2) CNS/BBB heuristics (RDKit)
  3) Dock top compounds into STAT6 SH2 + SLC25A38
  4) Emit Fig7C formal tables/figures

Genetic knockdowns (CGS*) and ORF (ccsbBroad*) are ranked for Panel B biology
but NOT docked.
"""
from __future__ import annotations
import os

import json
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
BASE = ROOT / "data/08_results/27_fig7_sc_drug"
TAU = BASE / "01_cmap_tau"
META = BASE / "meta"
OUT = BASE / "02_drug2cell_cns"
DOCK = BASE / "03_docking_tau_reverse"
REC = BASE / "03_docking/receptors"
FIG = ROOT / "figures/fig7_candidates"
for p in (OUT, DOCK, FIG, DOCK / "ligands", DOCK / "poses", DOCK / "logs"):
    p.mkdir(parents=True, exist_ok=True)

VINA = str(Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin/vina")))
ENVBIN = Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin"))
KEY = (META / "clue_user_key.txt").read_text().strip()

# dock budget: top consensus compounds
N_DOCK = 10
TAU_CUT = -80.0
MIN_QUERIES = 2


def clue_pert(pert_id: str) -> dict | None:
    filt = urllib.parse.quote(json.dumps({"where": {"pert_id": pert_id}, "limit": 1}))
    url = f"https://api.clue.io/api/perts?filter={filt}"
    req = urllib.request.Request(url, headers={"user_key": KEY, "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            data = json.loads(r.read().decode())
    except urllib.error.HTTPError:
        # try iname-style / id field
        filt = urllib.parse.quote(json.dumps({"where": {"id": pert_id}, "limit": 1}))
        url = f"https://api.clue.io/api/perts?filter={filt}"
        req = urllib.request.Request(url, headers={"user_key": KEY, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as r:
            data = json.loads(r.read().decode())
    if isinstance(data, list) and data:
        return data[0]
    return None


def cns_props(smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {"MW": np.nan, "logP": np.nan, "TPSA": np.nan, "HBD": np.nan, "HBA": np.nan,
                "bbb_heuristic": "fail", "cns_priority": False, "rdkit_ok": False}
    mw = Descriptors.MolWt(m)
    logp = Crippen.MolLogP(m)
    tpsa = rdMolDescriptors.CalcTPSA(m)
    hbd = Lipinski.NumHDonors(m)
    hba = Lipinski.NumHAcceptors(m)
    bbb_ok = (mw <= 450) and (tpsa <= 90) and (hbd <= 2) and (-0.5 <= logp <= 5)
    return {
        "MW": round(mw, 1), "logP": round(logp, 2), "TPSA": round(tpsa, 1),
        "HBD": int(hbd), "HBA": int(hba),
        "bbb_heuristic": "pass" if bbb_ok else "fail",
        "cns_priority": bool(bbb_ok),
        "rdkit_ok": True,
    }


def load_centers():
    j = json.loads((REC / "STAT6_SH2_pocket_center.json").read_text())
    c = j["center"]
    # SLC geometric CA center
    coords = []
    with open(REC / "SLC25A38_AF-Q96DW6-F1.clean.pdb") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    slc = np.mean(np.asarray(coords), axis=0)
    return {
        "STAT6_SH2": (float(c[0]), float(c[1]), float(c[2]), 22, 22, 22),
        "SLC25A38": (float(slc[0]), float(slc[1]), float(slc[2]), 24, 24, 24),
    }


def prepare_ligand(drug: str, smiles: str) -> Path:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in drug)[:80]
    sdf = DOCK / "ligands" / f"{safe}.sdf"
    pdbqt = DOCK / "ligands" / f"{safe}.pdbqt"
    if pdbqt.exists() and pdbqt.stat().st_size > 100:
        return pdbqt
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"bad smiles {drug}")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.UFFOptimizeMolecule(mol, maxIters=200)
    w = Chem.SDWriter(str(sdf))
    w.write(mol)
    w.close()
    meeko = ENVBIN / "mk_prepare_ligand.py"
    subprocess.run([str(ENVBIN / "python"), str(meeko), "-i", str(sdf), "-o", str(pdbqt)],
                   check=True, capture_output=True, text=True)
    return pdbqt


def run_vina(rec, lig, box, out_pose, log) -> float | None:
    cx, cy, cz, sx, sy, sz = box
    cmd = [
        VINA, "--receptor", str(rec), "--ligand", str(lig),
        "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
        "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
        "--exhaustiveness", "16", "--num_modes", "9", "--out", str(out_pose),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    log.write_text(p.stdout + "\n" + p.stderr)
    score = None
    if out_pose.exists():
        for line in out_pose.read_text().splitlines():
            if "VINA RESULT" in line:
                try:
                    score = float(line.split()[3])
                except Exception:
                    pass
                break
    return score


def build_shortlist() -> pd.DataFrame:
    tau = pd.read_csv(TAU / "tau_all_queries.tsv", sep="\t")
    rev = tau[tau["tau"] <= TAU_CUT].copy()
    rev["pert"] = rev["pert"].astype(str)
    rev["class"] = np.where(
        rev["pert"].str.startswith("BRD"), "compound",
        np.where(rev["pert"].str.startswith("CGS"), "knockdown",
                 np.where(rev["pert"].str.startswith("ccsb"), "orf", "other")),
    )
    # consensus compound ranking
    brd = rev[rev["class"] == "compound"]
    agg = (
        brd.groupby("pert")
        .agg(tau_mean=("tau", "mean"), tau_min=("tau", "min"), n_queries=("query", "nunique"),
             queries=("query", lambda s: ",".join(sorted(set(s)))))
        .reset_index()
        .sort_values(["n_queries", "tau_mean"], ascending=[False, True])
    )
    agg.to_csv(OUT / "Fig7B_reverse_BRD_ranked.tsv", sep="\t", index=False)
    # also save class summary for report
    summary = rev.groupby("class").size().rename("n").reset_index()
    summary.to_csv(OUT / "Fig7B_reverse_class_counts.tsv", sep="\t", index=False)

    # cmap_name from siginfo (fast local)
    print("loading siginfo cmap_name map ...", flush=True)
    si = pd.read_csv(
        META / "siginfo_beta.txt", sep="\t", usecols=["pert_id", "cmap_name", "pert_type"],
        low_memory=False,
    )
    si = si[si["pert_type"] == "trt_cp"].drop_duplicates("pert_id")
    name_map = dict(zip(si["pert_id"].astype(str), si["cmap_name"].astype(str)))

    # annotate top BRD (consensus first, then strongest singles to fill)
    cand = agg[agg["n_queries"] >= MIN_QUERIES].head(40)
    if len(cand) < N_DOCK:
        extra = agg[~agg["pert"].isin(cand["pert"])].head(N_DOCK * 2)
        cand = pd.concat([cand, extra], ignore_index=True).drop_duplicates("pert")
    cand = cand.head(30)

    rows = []
    cache_path = OUT / "clue_pert_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    for i, r in cand.iterrows():
        pid = r["pert"]
        print(f"annotate {pid}", flush=True)
        if pid in cache:
            info = cache[pid]
        else:
            try:
                info = clue_pert(pid) or {}
            except Exception as e:
                info = {"_error": str(e)}
            cache[pid] = info
            cache_path.write_text(json.dumps(cache))
            time.sleep(0.2)
        smiles = info.get("canonical_smiles") or info.get("smiles") or ""
        iname = (
            info.get("pert_iname")
            or info.get("iname")
            or (info.get("alt_name") or [None])[0]
            or name_map.get(pid, pid)
        )
        moa = info.get("moa") or info.get("target_name") or ""
        if isinstance(moa, list):
            moa = ";".join(map(str, moa))
        props = cns_props(smiles) if smiles else {
            "MW": np.nan, "logP": np.nan, "TPSA": np.nan, "HBD": np.nan, "HBA": np.nan,
            "bbb_heuristic": "fail", "cns_priority": False, "rdkit_ok": False,
        }
        rows.append({
            "pert_id": pid,
            "drug": str(iname).replace(" ", "_"),
            "cmap_name": name_map.get(pid, ""),
            "moa": moa,
            "smiles": smiles,
            "tau_mean": r["tau_mean"],
            "tau_min": r["tau_min"],
            "n_queries": int(r["n_queries"]),
            "queries": r["queries"],
            **props,
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "Fig7B_tau_reverse_compound_annotated.tsv", sep="\t", index=False)
    return df


def pick_dock_list(ann: pd.DataFrame) -> pd.DataFrame:
    ok = ann[ann["rdkit_ok"] & ann["smiles"].astype(str).str.len().gt(0)].copy()
    # prefer CNS pass, but fill with strongest reverse if few
    cns = ok[ok["cns_priority"]].sort_values(["n_queries", "tau_mean"], ascending=[False, True])
    rest = ok[~ok["cns_priority"]].sort_values(["n_queries", "tau_mean"], ascending=[False, True])
    pick = pd.concat([cns, rest], ignore_index=True).drop_duplicates("pert_id").head(N_DOCK)
    pick.to_csv(OUT / "Fig7C_tau_dock_shortlist.tsv", sep="\t", index=False)
    pick.to_csv(FIG / "Fig7C_tau_dock_shortlist.tsv", sep="\t", index=False)
    return pick


def dock(pick: pd.DataFrame) -> pd.DataFrame:
    centers = load_centers()
    recs = {
        "STAT6_SH2": REC / "STAT6_SH2_4Y5U.pdbqt",
        "SLC25A38": REC / "SLC25A38_AF.pdbqt",
    }
    rows = []
    for _, r in pick.iterrows():
        drug = str(r["drug"])
        print(f"ligand {drug} ({r['pert_id']})", flush=True)
        try:
            lig = prepare_ligand(drug, r["smiles"])
        except Exception as e:
            print(f"  ligand fail: {e}", flush=True)
            continue
        for rname, rpath in recs.items():
            pose = DOCK / "poses" / f"{drug}__{rname}.pdbqt"
            log = DOCK / "logs" / f"{drug}__{rname}.log"
            print(f"  dock {rname}", flush=True)
            sc = run_vina(rpath, lig, centers[rname], pose, log)
            rows.append({
                "drug": drug, "pert_id": r["pert_id"], "receptor": rname,
                "vina_kcal_mol": sc,
                "status": "ok" if sc is not None else "no_score",
                "smiles": r["smiles"],
                "tau_mean": r["tau_mean"], "n_queries": r["n_queries"],
                "cns_priority": r["cns_priority"], "bbb_heuristic": r["bbb_heuristic"],
                "pose": pose.name if pose.exists() else "",
                "note": "formal_tau_reverse_dock",
            })
    df = pd.DataFrame(rows)
    df.to_csv(DOCK / "docking_scores.tsv", sep="\t", index=False)
    df.to_csv(FIG / "Fig7C_tau_reverse_docking.tsv", sep="\t", index=False)

    ok = df[df.status == "ok"]
    if len(ok):
        drugs = list(ok.drug.unique())
        receptors = sorted(ok.receptor.unique())
        x = np.arange(len(drugs))
        width = 0.35
        fig, ax = plt.subplots(figsize=(max(8, 0.7 * len(drugs) + 2), 4.5))
        colors = {"STAT6_SH2": "#E76F51", "SLC25A38": "#2A9D8F"}
        for i, rec in enumerate(receptors):
            sub = ok[ok.receptor == rec].set_index("drug")
            vals = [float(sub.loc[d, "vina_kcal_mol"]) if d in sub.index else np.nan for d in drugs]
            ax.bar(x + (i - 0.5) * width, vals, width, label=rec, color=colors.get(rec, "#555"))
        ax.set_xticks(x)
        ax.set_xticklabels(drugs, rotation=30, ha="right", fontsize=8)
        ax.set_ylabel("Vina (kcal/mol)")
        ax.set_title("Fig7C — τ reverse compounds → STAT6 SH2 / SLC25A38")
        ax.legend(frameon=False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(FIG / "Fig7C_tau_reverse_docking.png", dpi=200)
        fig.savefig(FIG / "Fig7C_tau_reverse_docking.pdf")
        plt.close()
    return df


def main():
    print("=== 1) annotate τ reverse compounds ===", flush=True)
    ann = build_shortlist()
    print(ann[["pert_id", "drug", "tau_mean", "n_queries", "bbb_heuristic", "cns_priority"]].to_string(index=False), flush=True)

    print("=== 2) pick dock shortlist ===", flush=True)
    pick = pick_dock_list(ann)
    print(pick[["pert_id", "drug", "tau_mean", "n_queries", "cns_priority"]].to_string(index=False), flush=True)

    print("=== 3) dock ===", flush=True)
    dock_df = dock(pick)
    print(dock_df.to_string(index=False), flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
