#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 S2 — dock Top reverse drugs into STAT6 SH2 (PDB 4Y5U) and SLC25A38 (AF).

Locks:
  - STAT6 receptor = SH2 / pTyr pocket from phosphorylated STAT6 CF (4Y5U), NOT JAK.
  - Pocket center = partner-chain PTR641 (phosphotyrosine that engages SH2).
  - Ligands = Top τ reverse hits from 01_cmap_tau/ (fallback: curated interim set).

Requires: vina, rdkit, preferably meeko/obabel in gaipu_pipeline env.
"""
from __future__ import annotations
import os

import json
import subprocess
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
OUT = ROOT / "data/08_results/27_fig7_sc_drug/03_docking"
TAU = ROOT / "data/08_results/27_fig7_sc_drug/01_cmap_tau"
FIG = ROOT / "figures/fig7_candidates"
CH26_LIG = ROOT / "data/08_results/26_drug_prediction/05_docking/ligands"
for s in ["receptors", "ligands", "poses", "figures", "logs"]:
    (OUT / s).mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

VINA = os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin/vina")
ENVBIN = Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin"))

# Interim ligands until formal τ ranking is available (will be replaced by τ tops)
INTERIM_LIGANDS = [
    {"drug": "valproic acid", "cid": 3121, "smiles": "CCCC(C(=O)O)CCC", "target": "both"},
    {"drug": "metoprolol", "cid": 4171, "smiles": "COCCc1ccc(OCC(O)CNC(C)C)cc1", "target": "SLC25A38"},
    {"drug": "ruxolitinib", "cid": 25126798, "smiles": "N#CCC1(n2cc(-c3ncnc4[nH]ccc34)cn2)CCCC1", "target": "STAT6_SH2"},
    {"drug": "tofacitinib", "cid": 9926791, "smiles": "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12", "target": "STAT6_SH2"},
]


def fetch(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        f.write(r.read())
    return dest


def ptr_center(pdb_path: Path, chain: str = "B") -> tuple[float, float, float]:
    """Centroid of PTR641 (phosphotyrosine) on partner chain — SH2 engagement site."""
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if not (line.startswith("HETATM") or line.startswith("ATOM")):
                continue
            if line[17:20].strip() != "PTR":
                continue
            if line[21] != chain:
                continue
            if line[22:26].strip() != "641":
                continue
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if not coords:
        raise RuntimeError(f"PTR641 chain {chain} not found in {pdb_path}")
    c = np.mean(np.array(coords), axis=0)
    return float(c[0]), float(c[1]), float(c[2])


def extract_stat6_sh2_receptor(full_pdb: Path, out_pdb: Path) -> Path:
    """Keep chain A protein atoms (receptor SH2-containing protomer); drop waters/ions.

    SH2 domain ~ aa 517–632 in STAT6; keep full chain A for context but note SH2 focus.
    Partner PTR B 641 defines the pocket center separately.
    """
    lines = []
    with open(full_pdb) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == "A":
                res = int(line[22:26])
                # keep SH2-proximal + linker for pocket integrity (480–640)
                if 480 <= res <= 640:
                    lines.append(line)
            elif line.startswith("TER") and lines:
                break
    lines.append("END\n")
    out_pdb.write_text("".join(lines))
    return out_pdb


def slc_cavity_center(pdb_path: Path) -> tuple[float, float, float]:
    """Geometric center of AF model as coarse cavity seed (same strategy as ch26)."""
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    c = np.mean(np.array(coords), axis=0)
    return float(c[0]), float(c[1]), float(c[2])


def pdb_to_pdbqt_receptor(pdb: Path, pdbqt: Path) -> None:
    """meeko -o is a basename; it appends .pdbqt itself."""
    if pdbqt.exists() and pdbqt.stat().st_size > 100:
        return
    mk = ENVBIN / "mk_prepare_receptor.py"
    if mk.exists():
        stem = pdbqt.with_suffix("") if pdbqt.suffix == ".pdbqt" else pdbqt
        subprocess.run(
            [str(mk), "-i", str(pdb), "-o", str(stem), "-p"],
            check=False,
            capture_output=True,
            text=True,
        )
        # meeko may write stem.pdbqt
        produced = Path(str(stem) + ".pdbqt") if not str(stem).endswith(".pdbqt") else stem
        if produced.exists() and produced != pdbqt:
            produced.replace(pdbqt)
        if pdbqt.exists() and pdbqt.stat().st_size > 100:
            return
    ob = ENVBIN / "obabel"
    if ob.exists():
        subprocess.run([str(ob), str(pdb), "-O", str(pdbqt)], check=True)
        return
    raise RuntimeError("Need meeko mk_prepare_receptor.py or obabel for receptor PDBQT")


def smiles_to_pdbqt(smiles: str, drug: str) -> Path:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    out = OUT / "ligands" / f"{drug.replace(' ', '_')}.pdbqt"
    sdf = OUT / "ligands" / f"{drug.replace(' ', '_')}.sdf"
    # reuse ch26 ligand if present
    legacy = CH26_LIG / f"{drug.replace(' ', '_')}.pdbqt"
    if legacy.exists():
        out.write_bytes(legacy.read_bytes())
        return out
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(smiles)
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.MMFFOptimizeMolecule(mol)
    Chem.MolToMolFile(mol, str(sdf))
    mk = ENVBIN / "mk_prepare_ligand.py"
    if mk.exists():
        subprocess.run([str(mk), "-i", str(sdf), "-o", str(out)], check=True)
    else:
        subprocess.run([str(ENVBIN / "obabel"), str(sdf), "-O", str(out)], check=True)
    return out


def run_vina(receptor: Path, ligand: Path, center, size, out_pose: Path, log: Path) -> float | None:
    cmd = [
        VINA,
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(size[0]),
        "--size_y", str(size[1]),
        "--size_z", str(size[2]),
        "--out", str(out_pose),
        "--exhaustiveness", "16",
        "--num_modes", "9",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    log.write_text(r.stdout + "\n" + r.stderr)
    # parse best affinity
    best = None
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0].isdigit():
            try:
                best = float(parts[1])
                break
            except ValueError:
                continue
    return best


def ligands_from_tau(n: int = 8) -> list[dict]:
    """Prefer formal τ reverse ranking when present."""
    cands = [
        TAU / "Fig7B_top_reverse_by_query.tsv",
        TAU / "tau_all_queries.tsv",
        TAU / "local_tau_by_sig.tsv",
    ]
    path = next((p for p in cands if p.exists()), None)
    if path is None:
        return []
    df = pd.read_csv(path, sep="\t")
    if "tau" not in df.columns:
        return []
    # most negative τ
    df = df.sort_values("tau").drop_duplicates("pert").head(n)
    rows = []
    for _, r in df.iterrows():
        rows.append({"drug": str(r["pert"]), "cid": None, "smiles": None, "target": "both", "tau": float(r["tau"])})
    return rows


def main() -> None:
    full = OUT / "receptors" / "STAT6_CF_4Y5U.pdb"
    if not full.exists():
        fetch("https://files.rcsb.org/download/4Y5U.pdb", full)

    sh2 = OUT / "receptors" / "STAT6_SH2_4Y5U_A480-640.pdb"
    extract_stat6_sh2_receptor(full, sh2)
    center_sh2 = ptr_center(full, chain="B")
    (OUT / "receptors" / "STAT6_SH2_pocket_center.json").write_text(
        json.dumps({"pdb": "4Y5U", "center_from": "PTR_B_641", "center": center_sh2,
                    "note": "NOT JAK; SH2 pTyr engagement site on STAT6 CF"}, indent=2)
    )

    slc = OUT / "receptors" / "SLC25A38_AF-Q96DW6-F1.clean.pdb"
    if not slc.exists():
        raise SystemExit(f"missing {slc}")
    center_slc = slc_cavity_center(slc)

    # prepare receptors pdbqt
    sh2_qt = OUT / "receptors" / "STAT6_SH2_4Y5U.pdbqt"
    slc_qt = OUT / "receptors" / "SLC25A38_AF.pdbqt"
    try:
        pdb_to_pdbqt_receptor(sh2, sh2_qt)
        pdb_to_pdbqt_receptor(slc, slc_qt)
    except Exception as e:
        print(f"receptor pdbqt prep failed: {e}")
        (OUT / "RECEPTOR_PREP_FAILED.txt").write_text(str(e))
        # continue to write pocket meta even if vina prep fails

    ligs = ligands_from_tau()
    source = "tau_reverse"
    if not ligs:
        ligs = INTERIM_LIGANDS
        source = "interim_until_tau"
        print("No τ ranking yet — docking interim ligands; re-run after S1 τ")

    scores = []
    for L in ligs:
        drug = L["drug"]
        if not L.get("smiles"):
            # try to resolve via pubchem name later; skip nameless pert ids for now
            if L.get("cid") is None and L.get("smiles") is None:
                scores.append({"drug": drug, "status": "need_smiles_from_tau_pert", "source": source})
                continue
        try:
            lig_qt = smiles_to_pdbqt(L["smiles"], drug)
        except Exception as e:
            scores.append({"drug": drug, "status": f"ligand_fail:{e}", "source": source})
            continue

        targets = []
        if L.get("target") in ("STAT6_SH2", "both"):
            targets.append(("STAT6_SH2", sh2_qt, center_sh2, (22, 22, 22)))
        if L.get("target") in ("SLC25A38", "both"):
            targets.append(("SLC25A38", slc_qt, center_slc, (24, 24, 24)))

        for tname, rec, cen, size in targets:
            if not rec.exists():
                scores.append({"drug": drug, "receptor": tname, "status": "no_receptor_pdbqt", "source": source})
                continue
            pose = OUT / "poses" / f"{drug.replace(' ', '_')}__{tname}.pdbqt"
            log = OUT / "logs" / f"{drug.replace(' ', '_')}__{tname}.log"
            aff = run_vina(rec, lig_qt, cen, size, pose, log)
            scores.append({
                "drug": drug, "receptor": tname, "vina_kcal_mol": aff,
                "center": cen, "status": "ok" if aff is not None else "vina_no_score",
                "source": source, "pose": str(pose.name),
            })
            print(drug, tname, aff)

    df = pd.DataFrame(scores)
    df.to_csv(OUT / "docking_scores.tsv", sep="\t", index=False)
    df.to_csv(FIG / "Fig7C_docking_scores.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    print("STAT6 receptor locked to 4Y5U SH2/pTyr pocket (not JAK).")


if __name__ == "__main__":
    main()
