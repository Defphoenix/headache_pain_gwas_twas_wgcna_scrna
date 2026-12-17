#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 Panel C provisional: dock pain-evidence co-trend pathway small molecules
into STAT6 SH2 + SLC25A38. Final Panel C will replace with τ-selected ligands.
Antibodies (CALCB mAbs) skipped — not suitable for small-molecule Vina.
"""
from __future__ import annotations
import os

import json
import subprocess
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
OUT = ROOT / "data/08_results/27_fig7_sc_drug/03_docking_cotrend_evidence"
FIG = ROOT / "figures/fig7_candidates"
REC = ROOT / "data/08_results/27_fig7_sc_drug/03_docking/receptors"
for s in ["ligands", "poses", "logs"]:
    (OUT / s).mkdir(parents=True, exist_ok=True)

VINA = os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin/vina")
ENVBIN = Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin"))

# Small molecules only from high-confidence pain-linked co-trend genes
DRUGS = [
    {"drug": "midostaurin", "gene": "PRKCD", "cid": 9829523},
    {"drug": "sotrastaurin", "gene": "PRKCD", "cid": 10297020},
    {"drug": "entinostat", "gene": "HDAC4", "cid": 4261},
    {"drug": "belinostat", "gene": "HDAC4", "cid": 6918638},
    {"drug": "panobinostat", "gene": "HDAC4", "cid": 6918837},
    {"drug": "ulixertinib", "gene": "MAPK1", "cid": 11719003},
    {"drug": "ravoxertinib", "gene": "MAPK1", "cid": 71727581},
]


def pubchem_smiles(cid: int) -> str:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/CanonicalSMILES/TXT"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode().strip()


def prepare_ligand(drug: str, smiles: str) -> Path:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    sdf = OUT / "ligands" / f"{drug}.sdf"
    pdbqt = OUT / "ligands" / f"{drug}.pdbqt"
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.UFFOptimizeMolecule(mol, maxIters=200)
    w = Chem.SDWriter(str(sdf))
    w.write(mol)
    w.close()
    # meeko or obabel
    meeko = ENVBIN / "mk_prepare_ligand.py"
    if meeko.exists():
        subprocess.run(
            [str(ENVBIN / "python"), str(meeko), "-i", str(sdf), "-o", str(pdbqt)],
            check=True, capture_output=True, text=True,
        )
    else:
        obabel = ENVBIN / "obabel"
        subprocess.run([str(obabel), str(sdf), "-O", str(pdbqt)], check=True, capture_output=True, text=True)
    return pdbqt


def receptor_pdbqt(prefer: Path, fallback_copy: Path) -> Path:
    """Reuse already-prepared receptor PDBQTs from prior Fig7 docking."""
    if prefer.exists() and prefer.stat().st_size > 1000:
        if not fallback_copy.exists() or fallback_copy.stat().st_size < 1000:
            fallback_copy.write_bytes(prefer.read_bytes())
        return prefer
    if fallback_copy.exists() and fallback_copy.stat().st_size > 1000:
        return fallback_copy
    raise FileNotFoundError(f"Missing receptor PDBQT: {prefer}")


def slc_cavity_center(pdb_path: Path) -> tuple[float, float, float]:
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    c = np.mean(np.asarray(coords), axis=0)
    return float(c[0]), float(c[1]), float(c[2])


def load_center(name: str) -> tuple[float, float, float]:
    if name == "STAT6_SH2":
        j = REC / "STAT6_SH2_pocket_center.json"
        if j.exists():
            d = json.loads(j.read_text())
            if "center" in d and isinstance(d["center"], (list, tuple)):
                return float(d["center"][0]), float(d["center"][1]), float(d["center"][2])
            return float(d["x"]), float(d["y"]), float(d["z"])
        return (-18.44, 2.70, 16.17)
    return slc_cavity_center(REC / "SLC25A38_AF-Q96DW6-F1.clean.pdb")


def run_vina(rec_pdbqt: Path, lig_pdbqt: Path, center, size, out_pdbqt: Path, log: Path) -> float | None:
    cx, cy, cz = center
    sx, sy, sz = size
    cmd = [
        VINA, "--receptor", str(rec_pdbqt), "--ligand", str(lig_pdbqt),
        "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
        "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
        "--exhaustiveness", "16", "--num_modes", "9",
        "--out", str(out_pdbqt),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    log.write_text(p.stdout + "\n" + p.stderr)
    score = None
    for line in p.stdout.splitlines():
        line = line.strip()
        if line.startswith("1 ") or (line[:1].isdigit() and "  " in line):
            parts = line.split()
            if len(parts) >= 2:
                try:
                    score = float(parts[1])
                    break
                except ValueError:
                    pass
    # parse REMARK VINA RESULT from out
    if out_pdbqt.exists():
        for line in out_pdbqt.read_text().splitlines():
            if "VINA RESULT" in line:
                try:
                    score = float(line.split()[3])
                except Exception:
                    pass
                break
    return score


def cns_props(smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {"MW": np.nan, "logP": np.nan, "TPSA": np.nan, "HBD": np.nan, "HBA": np.nan,
                "bbb_heuristic": "fail", "cns_priority": False}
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
    }


def main() -> None:
    sh2_q = receptor_pdbqt(REC / "STAT6_SH2_4Y5U.pdbqt", OUT / "STAT6_SH2.pdbqt")
    slc_q = receptor_pdbqt(REC / "SLC25A38_AF.pdbqt", OUT / "SLC25A38.pdbqt")
    centers = {"STAT6_SH2": load_center("STAT6_SH2"), "SLC25A38": load_center("SLC25A38")}
    sizes = {"STAT6_SH2": (22, 22, 22), "SLC25A38": (24, 24, 24)}
    recs = {"STAT6_SH2": sh2_q, "SLC25A38": slc_q}
    (OUT / "pocket_centers.json").write_text(json.dumps(
        {k: {"center": list(v), "size": list(sizes[k])} for k, v in centers.items()}, indent=2
    ))

    rows = []
    for d in DRUGS:
        print(f"ligand {d['drug']} ({d['gene']})", flush=True)
        try:
            smi = pubchem_smiles(d["cid"])
            lig = prepare_ligand(d["drug"], smi)
            props = cns_props(smi)
        except Exception as e:
            print(f"  ligand fail: {e}", flush=True)
            continue
        for rname, rpath in recs.items():
            pose = OUT / "poses" / f"{d['drug']}__{rname}.pdbqt"
            log = OUT / "logs" / f"{d['drug']}__{rname}.log"
            print(f"  dock {rname} @ {centers[rname]}", flush=True)
            try:
                sc = run_vina(rpath, lig, centers[rname], sizes[rname], pose, log)
                status = "ok" if sc is not None else "no_score"
            except Exception as e:
                sc = None
                status = f"fail:{e}"
                log.write_text(str(e))
            rows.append({
                "drug": d["drug"], "source_gene": d["gene"], "receptor": rname,
                "vina_kcal_mol": sc, "status": status, "smiles": smi,
                "pose": pose.name if pose.exists() else "",
                **props,
                "note": "provisional_pre_tau_evidence_drugs",
            })

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "docking_scores.tsv", sep="\t", index=False)
    df.to_csv(FIG / "Fig7C_cotrend_evidence_docking.tsv", sep="\t", index=False)

    # CNS shortlist table (Panel B placeholder until formal τ)
    cns_out = ROOT / "data/08_results/27_fig7_sc_drug/02_drug2cell_cns"
    cns_out.mkdir(parents=True, exist_ok=True)
    uniq = df.drop_duplicates("drug")[
        ["drug", "source_gene", "smiles", "MW", "logP", "TPSA", "HBD", "HBA", "bbb_heuristic", "cns_priority"]
    ]
    uniq.to_csv(cns_out / "Fig7_evidence_drugs_cns.tsv", sep="\t", index=False)

    ok = df[df.status == "ok"].copy()
    if len(ok):
        drugs = list(ok.drug.unique())
        receptors = sorted(ok.receptor.unique())
        x = np.arange(len(drugs))
        width = 0.35
        fig, ax = plt.subplots(figsize=(9.0, 4.4))
        colors = {"STAT6_SH2": "#E76F51", "SLC25A38": "#2A9D8F"}
        for i, rec in enumerate(receptors):
            sub = ok[ok.receptor == rec].set_index("drug")
            vals = [float(sub.loc[d, "vina_kcal_mol"]) if d in sub.index else np.nan for d in drugs]
            ax.bar(x + (i - 0.5) * width, vals, width, label=rec, color=colors.get(rec, "#555"))
        ax.set_xticks(x)
        ax.set_xticklabels(drugs, rotation=25, ha="right")
        ax.set_ylabel("Vina (kcal/mol)")
        ax.set_title("Fig7C provisional — evidence co-trend drugs → STAT6 SH2 / SLC25A38\n(replace with τ-selected ligands)")
        ax.legend(frameon=False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(FIG / "Fig7C_cotrend_evidence_docking.png", dpi=200)
        fig.savefig(FIG / "Fig7C_cotrend_evidence_docking.pdf")
        plt.close()
    print(df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
