#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Ch26 follow-up: drug source/rationale master table + docking + 3D figures.

Creates:
  05_docking/drug_source_rationale_master.tsv
  05_docking/poses/*.pdbqt / *.sdf
  05_docking/docking_scores.tsv
  05_docking/figures/*_3d.png + overview
"""
from __future__ import annotations
import os

import json
import re
import subprocess
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Draw
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
CH26 = ROOT / "data/08_results/26_drug_prediction"
OUT = CH26 / "05_docking"
for s in ["receptors", "ligands", "poses", "figures", "logs", "bin"]:
    (OUT / s).mkdir(parents=True, exist_ok=True)

# Priority docking jobs: literature-supported pairs
# JAK PDB with ATP/inhibitor site known; SLC25A38 via AlphaFold
# Hardcoded SMILES (PubChem REST can be flaky); CIDs kept for provenance
DOCK_JOBS = [
    {
        "drug": "ruxolitinib",
        "cid": 25126798,
        "smiles": "N#CCC1(n2cc(-c3ncnc4[nH]ccc34)cn2)CCCC1",
        "track": "STAT6_pathway_target",
        "receptor": "JAK2",
        "pdb": "6VGL",
        "center": None,
        "size": (22, 22, 22),
        "rationale_short": "JAK1/2 inhibitor; on-pathway pharmacology for STAT6 axis",
    },
    {
        "drug": "tofacitinib",
        "cid": 9926791,
        "smiles": "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12",
        "track": "STAT6_pathway_target",
        "receptor": "JAK1",
        "pdb": "6DBN",
        "center": None,
        "size": (22, 22, 22),
        "rationale_short": "Pan-JAK inhibitor clinically approved; STAT6 pathway node",
    },
    {
        "drug": "rimegepant",
        "cid": 51049968,
        "smiles": "O=C(N[C@H]1CC[C@H](NC(=O)c2cc(F)cc(F)c2)CC1)c1ccc2c(c1)NC(=O)C2(C)C",
        "track": "migraine_ref_target",
        "receptor": "CALCRL_RAMP1",
        "pdb": "6S0Q",
        "center": None,
        "size": (24, 24, 24),
        "rationale_short": "Approved gepant; CGRP receptor positive-control docking",
    },
    {
        "drug": "valproic acid",
        "cid": 3121,
        "smiles": "CCCC(C(=O)O)CCC",
        "track": "SLC_mito_signature_reverse",
        "receptor": "SLC25A38",
        "pdb": "AF-Q96DW6-F1",  # UniProt Q96DW6 = human SLC25A38
        "center": None,
        "size": (24, 24, 24),
        "rationale_short": "Top Enrichr reverse hit on OXPHOS/heme signature; known migraine preventive",
    },
    {
        "drug": "metoprolol",
        "cid": 4171,
        "smiles": "COCCc1ccc(OCC(O)CNC(C)C)cc1",
        "track": "SLC_mito_signature_reverse",
        "receptor": "SLC25A38",
        "pdb": "AF-Q96DW6-F1",
        "center": None,
        "size": (24, 24, 24),
        "rationale_short": "Migraine preventive appearing in mito signature reverse overlap",
    },
    {
        "drug": "ubiquinol",
        "cid": 5280347,
        "smiles": "COc1c(O)c(C)c(C/C=C(\\C)CC/C=C(\\C)CCC=C(C)C)c(O)c1OC",
        "track": "SLC_mito_signature_reverse",
        "receptor": "SLC25A38",
        "pdb": "AF-Q96DW6-F1",
        "center": None,
        "size": (24, 24, 24),
        "rationale_short": "Mito electron-transport cofactor hit in signature reverse; mechanistic neighbor",
    },
]


def fetch(url: str, dest: Path, timeout: int = 120, force: bool = False):
    if (not force) and dest.exists() and dest.stat().st_size > 1000 and (
        not dest.suffix == ".pdb" or b"ATOM" in dest.read_bytes()[:8000] or b"HEADER" in dest.read_bytes()[:8000]
    ):
        # skip cached HTML/error XML
        head = dest.read_bytes()[:200]
        if b"NoSuchKey" in head or b"<Error>" in head or b"<!DOCTYPE" in head:
            pass
        else:
            return dest
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(dest, "wb") as f:
        f.write(r.read())
    return dest


def build_rationale_table() -> pd.DataFrame:
    rows = []
    # Open Targets hits
    ot = pd.read_csv(CH26 / "01_target_db/opentargets_known_drugs_hits.tsv", sep="\t")
    for _, r in ot.iterrows():
        sym = str(r.query_symbol)
        if sym in {"STAT6", "JAK1", "JAK2", "JAK3", "TYK2", "IL4R", "IL4", "IL13", "IL13RA1"}:
            track = "STAT6_pathway_target"
            why = (
                f"Open Targets clinical/approved drug annotated to {sym}. "
                f"STAT6 itself is poorly directly liganded; JAK/IL4R nodes are on-pathway pharmacology "
                f"for the STAT6 immune core."
            )
        elif sym in {"CALCA", "CALCB", "CALCRL", "RAMP1", "HTR1B", "HTR1D"}:
            track = "migraine_ref_target"
            why = (
                f"Open Targets drug on established migraine pharmacology target {sym} "
                f"(CGRP or 5-HT1B/1D). Used as positive-control / reference class."
            )
        elif sym == "SLC25A38":
            track = "SLC_direct_target"
            why = "Direct Open Targets annotation to SLC25A38 (expected rare)."
        else:
            track = "other_target"
            why = f"Open Targets annotation to {sym}."
        rows.append({
            "drug": str(r.drug_name),
            "track": track,
            "source_database": "OpenTargets_drugAndClinicalCandidates",
            "source_url": "https://platform.opentargets.org/",
            "mapped_targets": sym,
            "clinical_stage": r.get("phase", ""),
            "is_approved": r.get("is_approved", ""),
            "connectivity_score": "",
            "migraine_class": "",
            "disease_annotations": str(r.get("disease", ""))[:200],
            "rationale": why,
            "evidence_level": "target_annotation",
            "use_in_docking": "yes" if str(r.drug_name).lower().split()[0] in {
                "ruxolitinib", "tofacitinib", "rimegepant", "filgotinib", "upadacitinib"
            } or "ruxolitinib" in str(r.drug_name).lower() or "tofacitinib" in str(r.drug_name).lower()
            or "rimegepant" in str(r.drug_name).lower() else "priority_if_top",
        })

    # Enrichr reverse
    conn = CH26 / "02_connectivity/connectivity_by_drug_cleaned.tsv"
    if conn.exists():
        c = pd.read_csv(conn, sep="\t")
        mito = c[c.signature.str.contains("OXPHOS|heme|both_down", regex=True, na=False)]
        for _, r in mito.sort_values("best_combined", ascending=False).head(40).iterrows():
            mig = r.get("migraine_class", "")
            why = (
                f"Enrichr drug-perturbation library hit against disease-down signature "
                f"'{r.signature}' (combined_score={r.best_combined:.1f}). "
                f"Interpreted as candidate to reverse NP OXPHOS/heme program — NOT a direct SLC25A38 binder. "
            )
            if isinstance(mig, str) and mig:
                why += f"Also in curated migraine reference class ({mig})."
            rows.append({
                "drug": r.drug_clean,
                "track": "SLC_mito_signature_reverse",
                "source_database": f"Enrichr:{r.get('n_libs', '')} libs; see connectivity_by_drug_cleaned.tsv",
                "source_url": "https://maayanlab.cloud/Enrichr/",
                "mapped_targets": "OXPHOS/heme signature (indirect)",
                "clinical_stage": "",
                "is_approved": "",
                "connectivity_score": r.best_combined,
                "migraine_class": mig,
                "disease_annotations": str(r.get("example_term", ""))[:200],
                "rationale": why,
                "evidence_level": "transcriptomic_connectivity",
                "use_in_docking": "yes" if r.drug_clean in {"valproic acid", "metoprolol", "ubiquinol", "rosiglitazone"} else "no",
            })

    # curated docking set explicit rows
    for j in DOCK_JOBS:
        rows.append({
            "drug": j["drug"],
            "track": j["track"],
            "source_database": "curated_docking_panel",
            "source_url": "",
            "mapped_targets": j["receptor"],
            "clinical_stage": "",
            "is_approved": "",
            "connectivity_score": "",
            "migraine_class": "",
            "disease_annotations": f"dock→{j['pdb']}",
            "rationale": j["rationale_short"] + " Selected for structure-based docking illustration.",
            "evidence_level": "docking_panel",
            "use_in_docking": "yes",
        })

    df = pd.DataFrame(rows)
    # collapse duplicates preferring richer rationale
    df["drug_key"] = df.drug.str.lower().str.strip()
    df = df.sort_values(["drug_key", "evidence_level"]).drop_duplicates(
        ["drug_key", "track", "mapped_targets", "source_database"], keep="first"
    )
    df.to_csv(OUT / "drug_source_rationale_master.tsv", sep="\t", index=False)

    # short pretty table for paper
    pretty = df[df.use_in_docking.isin(["yes", "priority_if_top"]) | df.track.isin([
        "STAT6_pathway_target", "SLC_mito_signature_reverse", "migraine_ref_target"
    ])].copy()
    # keep top unique drugs per track
    keep = []
    for tr, n in [("STAT6_pathway_target", 15), ("migraine_ref_target", 12), ("SLC_mito_signature_reverse", 15)]:
        sub = pretty[pretty.track == tr].drop_duplicates("drug_key").head(n)
        keep.append(sub)
    paper = pd.concat(keep, ignore_index=True)
    paper_cols = [
        "drug", "track", "source_database", "mapped_targets", "clinical_stage",
        "migraine_class", "connectivity_score", "rationale", "evidence_level", "use_in_docking",
    ]
    paper[paper_cols].to_csv(OUT / "drug_source_rationale_paper.tsv", sep="\t", index=False)
    return df


def pubchem_sdf(cid: int, dest: Path) -> Path:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
    try:
        fetch(url, dest)
        # validate
        if dest.stat().st_size < 50:
            raise RuntimeError("tiny")
        return dest
    except Exception:
        # 2D fallback then embed
        url2 = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF"
        fetch(url2, dest)
        return dest


def pubchem_smiles(cid: int) -> str:
    for prop in ("ConnectivitySMILES", "CanonicalSMILES", "IsomericSMILES"):
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{prop}/JSON"
        try:
            with urllib.request.urlopen(
                urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=60
            ) as r:
                d = json.loads(r.read().decode())
            props = d.get("PropertyTable", {}).get("Properties", [{}])[0]
            for k in ("ConnectivitySMILES", "CanonicalSMILES", "IsomericSMILES", "SMILES"):
                if props.get(k):
                    return props[k]
        except Exception:
            continue
    raise KeyError(f"No SMILES for CID {cid}")


def download_receptor(tag: str, pdb: str) -> Path:
    dest = OUT / "receptors" / f"{tag}_{pdb}.pdb"
    if dest.exists() and dest.stat().st_size > 5000 and b"ATOM" in dest.read_bytes()[:5000]:
        return dest
    if pdb.startswith("AF-"):
        last_err = None
        for ver in (6, 5, 4, 3):
            url = f"https://alphafold.ebi.ac.uk/files/{pdb}-model_v{ver}.pdb"
            try:
                fetch(url, dest)
                if dest.exists() and b"ATOM" in dest.read_bytes()[:8000]:
                    return dest
            except Exception as e:
                last_err = e
                continue
        raise RuntimeError(f"AlphaFold download failed for {pdb}: {last_err}")
    url = f"https://files.rcsb.org/download/{pdb}.pdb"
    fetch(url, dest)
    return dest


def _env_bin(name: str) -> str | None:
    p = Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin")) / name
    return str(p) if p.exists() else None


def pdb_to_pdbqt_receptor(pdb_path: Path, pdbqt_path: Path):
    """Prepare receptor PDBQT via meeko mk_prepare_receptor.py (preferred)."""
    clean = pdb_path.with_suffix(".clean.pdb")
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                if line[17:20].strip() in {"HOH", "WAT"}:
                    continue
                atoms.append(line)
            elif line.startswith("TER"):
                atoms.append(line)
    clean.write_text("".join(atoms))

    mk = _env_bin("mk_prepare_receptor.py")
    out_prefix = pdbqt_path.with_suffix("")
    if mk:
        for extra in (
            ["--default_altloc", "A", "-a"],
            ["--default_altloc", "A"],
            [],
        ):
            cmd = [mk, "-i", str(clean), "-o", str(out_prefix), "-p", *extra]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            (OUT / "logs" / f"{pdbqt_path.stem}_mk_receptor.log").write_text(proc.stdout + "\n" + proc.stderr)
            candidates = [
                pdbqt_path,
                Path(str(out_prefix) + ".pdbqt"),
                Path(str(out_prefix) + "_receptor.pdbqt"),
            ]
            # meeko may write basename.pdbqt next to -o
            candidates += list(out_prefix.parent.glob(out_prefix.name + "*.pdbqt"))
            for c in candidates:
                if c.exists() and c.stat().st_size > 1000:
                    txt = c.read_text(errors="ignore")
                    if "ATOM" in txt and "PDBQT parsing error" not in txt:
                        if c.resolve() != pdbqt_path.resolve():
                            pdbqt_path.write_text(txt)
                        return pdbqt_path

    # Fallback: AutoDock-style fixed-column PDBQT (charge cols 71-76, type 78+)
    out_lines = []
    serial = 0
    for line in atoms:
        if not line.startswith("ATOM"):
            continue
        serial += 1
        name = line[12:16]
        resn = line[17:20]
        chain = line[21] if len(line) > 21 else "A"
        resi = line[22:26]
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        el = "".join([c for c in name.strip() if c.isalpha()])[:1] or "C"
        at = {"C": "C", "N": "N", "O": "OA", "S": "SA", "H": "HD", "P": "P"}.get(el.upper(), "C")
        # Build PDBQT line with exact spacing for partial charge
        atom_line = (
            f"ATOM  {serial:5d} {name:<4s} {resn:3s} {chain:1s}{resi:>4s}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {at}"
        )
        out_lines.append(atom_line)
    pdbqt_path.write_text("\n".join(out_lines) + "\n")
    return pdbqt_path


def ligand_to_pdbqt(smiles: str, out_pdbqt: Path, out_sdf: Path) -> Path:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"bad smiles {smiles}")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    except Exception:
        pass
    Chem.MolToMolFile(mol, str(out_sdf))

    # Preferred: meeko CLI
    mk = _env_bin("mk_prepare_ligand.py")
    if mk:
        proc = subprocess.run(
            [mk, "-i", str(out_sdf), "-o", str(out_pdbqt)],
            capture_output=True, text=True, timeout=120,
        )
        (OUT / "logs" / f"{out_pdbqt.stem}_mk_ligand.log").write_text(proc.stdout + "\n" + proc.stderr)
        if out_pdbqt.exists() and out_pdbqt.stat().st_size > 50:
            return out_pdbqt

    try:
        from meeko import MoleculePreparation, PDBQTWriterLegacy
        prep = MoleculePreparation()
        setup = prep.prepare(mol)
        try:
            pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
            if not is_ok:
                raise RuntimeError(error_msg)
        except TypeError:
            pdbqt_string = PDBQTWriterLegacy.write_string(setup[0] if isinstance(setup, list) else setup)
            if isinstance(pdbqt_string, tuple):
                pdbqt_string = pdbqt_string[0]
        out_pdbqt.write_text(pdbqt_string if isinstance(pdbqt_string, str) else str(pdbqt_string))
        return out_pdbqt
    except Exception as e:
        conf = mol.GetConformer()
        lines = ["REMARK RDKit fallback ligand"]
        for i, atom in enumerate(mol.GetAtoms(), 1):
            p = conf.GetAtomPosition(i - 1)
            el = atom.GetSymbol()
            at = {"C": "C", "N": "N", "O": "OA", "S": "SA", "H": "HD", "F": "F", "Cl": "Cl", "Br": "Br", "P": "P", "I": "I"}.get(el, "C")
            lines.append(
                f"ATOM  {i:5d} {el:<2s}   LIG     1    {p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  0.00  0.00    0.000 {at}"
            )
        lines.append("TORSDOF 0")
        out_pdbqt.write_text("\n".join(lines) + "\n")
        with (OUT / "logs" / "ligand_prep_warnings.txt").open("a") as fh:
            fh.write(f"{out_pdbqt.name}: {e}\n")
        return out_pdbqt


def find_pocket_center(pdb_path: Path, af: bool = False):
    coords = []
    lig_coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM") and line[17:20].strip() not in {"HOH", "WAT", "SO4", "GOL", "EDO", "NA", "CL"}:
                try:
                    lig_coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                except Exception:
                    pass
            if line.startswith("ATOM"):
                try:
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                except Exception:
                    pass
    if lig_coords:
        c = np.mean(lig_coords, axis=0)
        return tuple(map(float, c))
    if not coords:
        return (0.0, 0.0, 0.0)
    arr = np.array(coords)
    # for AF transporters: use geometric center of structure (substrate cavity approx)
    c = arr.mean(axis=0)
    return tuple(map(float, c))


def find_vina() -> str:
    candidates = [
        str(OUT / "bin" / "vina"),
        os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin/vina"),
        "vina",
    ]
    for c in candidates:
        p = Path(c) if c != "vina" else None
        if c == "vina" or (p and p.exists()):
            try:
                subprocess.run([c, "--version"], capture_output=True, check=True, timeout=10)
                return c
            except Exception:
                continue
    raise FileNotFoundError("vina not found")


def run_vina(vina: str, receptor: Path, ligand: Path, center, size, out_path: Path, log_path: Path):
    cmd = [
        vina,
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(size[0]),
        "--size_y", str(size[1]),
        "--size_z", str(size[2]),
        "--exhaustiveness", "8",
        "--num_modes", "5",
        "--out", str(out_path),
    ]
    with open(log_path, "w") as lf:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        lf.write(proc.stdout + "\n" + proc.stderr)
    # parse best score
    score = np.nan
    text = Path(log_path).read_text() if log_path.exists() else ""
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", text, re.M)
    if m:
        score = float(m.group(1))
    else:
        m = re.search(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", (out_path.read_text() if out_path.exists() else ""))
        if m:
            score = float(m.group(1))
    return score, text


def parse_pdbqt_coords(path: Path):
    xs, ys, zs, els = [], [], [], []
    if not path.exists():
        return xs, ys, zs, els
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            try:
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
                el = line[77:].strip() if len(line) > 77 else line[12:16].strip()[0]
                els.append(el)
            except Exception:
                pass
    return xs, ys, zs, els


def plot_3d_complex(rec_pdb: Path, lig_pdbqt: Path, title: str, out_png: Path, score=None):
    # receptor CA trace subsampled + ligand balls
    rx, ry, rz = [], [], []
    with open(rec_pdb) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                rx.append(float(line[30:38]))
                ry.append(float(line[38:46]))
                rz.append(float(line[46:54]))
    # subsample
    step = max(1, len(rx) // 400)
    rx, ry, rz = rx[::step], ry[::step], rz[::step]
    lx, ly, lz, le = parse_pdbqt_coords(lig_pdbqt)

    fig = plt.figure(figsize=(7.2, 6.2))
    ax = fig.add_subplot(111, projection="3d")
    if rx:
        ax.scatter(rx, ry, rz, s=2, c="#b0b0b0", alpha=0.35, label="receptor CA")
    if lx:
        colors = []
        for e in le:
            e0 = (e or "C")[0].upper()
            colors.append({"C": "#333333", "N": "#3050F8", "O": "#FF0D0D", "S": "#FFFF30", "H": "#EEEEEE", "F": "#90E050", "P": "#FF8000"}.get(e0, "#FF69B4"))
        ax.scatter(lx, ly, lz, s=40, c=colors, depthshade=True, label="ligand pose")
        ax.plot(lx, ly, lz, color="#d73027", lw=0.6, alpha=0.5)
    ax.set_title(title + (f"\nVina score: {score:.2f} kcal/mol" if score == score else ""), fontsize=10)
    ax.legend(loc="upper left", fontsize=7)
    ax.set_xlabel("X"); ax.set_ylabel("Y"); ax.set_zlabel("Z")
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
    fig.tight_layout()
    fig.savefig(out_png, dpi=170)
    fig.savefig(out_png.with_suffix(".pdf"))
    fig.savefig(out_png.with_suffix(".svg"))
    plt.close()


def plot_ligand_2d(smiles: str, drug: str, out_png: Path):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return
    AllChem.Compute2DCoords(mol)
    img = Draw.MolToImage(mol, size=(400, 300), legend=drug)
    img.save(str(out_png))


def main():
    print("[1] rationale table")
    build_rationale_table()

    print("[2] prepare ligands/receptors + dock")
    vina = None
    try:
        vina = find_vina()
        print("  vina:", vina)
    except FileNotFoundError:
        print("  WARNING: vina missing — will still prep structures and 2D/3D ligand figs")

    scores = []
    for job in DOCK_JOBS:
        drug = job["drug"]
        tag = f"{drug}__{job['receptor']}__{job['pdb']}"
        print(f"  job {tag}")
        smi = job.get("smiles")
        if not smi:
            try:
                smi = pubchem_smiles(job["cid"])
            except Exception as e:
                print("   smiles fail", e)
                continue
        lig_sdf = OUT / "ligands" / f"{drug}.sdf"
        lig_pdbqt = OUT / "ligands" / f"{drug}.pdbqt"
        try:
            ligand_to_pdbqt(smi, lig_pdbqt, lig_sdf)
            plot_ligand_2d(smi, drug, OUT / "figures" / f"ligand2d_{drug}.png")
        except Exception as e:
            print("   ligand prep fail", e)
            continue

        try:
            rec_pdb = download_receptor(job["receptor"], job["pdb"])
        except Exception as e:
            print("   receptor download fail", e)
            continue
        rec_pdbqt = OUT / "receptors" / f"{job['receptor']}_{job['pdb']}.pdbqt"
        try:
            pdb_to_pdbqt_receptor(rec_pdb, rec_pdbqt)
        except Exception as e:
            print("   receptor prep fail", e)
            continue

        center = job["center"] or find_pocket_center(rec_pdb, af=str(job["pdb"]).startswith("AF"))
        # write center
        (OUT / "logs" / f"{tag}_box.txt").write_text(f"center={center}\nsize={job['size']}\n")

        pose = OUT / "poses" / f"{tag}_out.pdbqt"
        logp = OUT / "logs" / f"{tag}_vina.log"
        score = np.nan
        if vina and rec_pdbqt.exists() and lig_pdbqt.exists():
            try:
                score, _ = run_vina(vina, rec_pdbqt, lig_pdbqt, center, job["size"], pose, logp)
            except Exception as e:
                logp.write_text(str(e))
                print("   vina fail", e)
        # 3D figure (use pose if exists else ligand alone near center)
        lig_for_plot = pose if pose.exists() else lig_pdbqt
        plot_3d_complex(
            rec_pdb,
            lig_for_plot,
            f"{drug} ↔ {job['receptor']} ({job['pdb']})",
            OUT / "figures" / f"dock3d_{tag}.png",
            score=score,
        )
        scores.append({
            "drug": drug,
            "track": job["track"],
            "receptor": job["receptor"],
            "structure": job["pdb"],
            "pubchem_cid": job["cid"],
            "smiles": smi,
            "center_x": center[0],
            "center_y": center[1],
            "center_z": center[2],
            "vina_score_kcal_mol": score,
            "pose_file": str(pose.relative_to(CH26)) if pose.exists() else "",
            "figure_3d": f"figures/dock3d_{tag}.png",
            "rationale": job["rationale_short"],
            "note": "AlphaFold pocket is approximate for SLC25A38; interpret cautiously."
            if str(job["pdb"]).startswith("AF") else "Crystal/complex pocket; re-dock illustration.",
        })

    sc = pd.DataFrame(scores)
    sc.to_csv(OUT / "docking_scores.tsv", sep="\t", index=False)

    # overview figure: scores bar + table snippet
    if len(sc):
        fig, ax = plt.subplots(figsize=(8.5, 4.5))
        s2 = sc.copy()
        s2["label"] = s2.drug + " / " + s2.receptor
        s2 = s2.sort_values("vina_score_kcal_mol")
        colors = s2.track.map({
            "STAT6_pathway_target": "#4575b4",
            "migraine_ref_target": "#1a9850",
            "SLC_mito_signature_reverse": "#d73027",
        }).fillna("gray")
        vals = s2.vina_score_kcal_mol.fillna(0)
        ax.barh(s2.label, vals, color=colors)
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel("AutoDock Vina score (kcal/mol; more negative = better)")
        ax.set_title("Ch26 docking panel (illustration)", loc="left", fontweight="bold")
        fig.tight_layout()
        fig.savefig(OUT / "figures/Fig_ch26_docking_scores.png", dpi=180)
        fig.savefig(OUT / "figures/Fig_ch26_docking_scores.pdf")
        fig.savefig(OUT / "figures/Fig_ch26_docking_scores.svg")
        plt.close()

    readme = f"""# 05_docking — sources/rationale + docking/3D

## Tables
- `drug_source_rationale_master.tsv` — full drug × source × rationale
- `drug_source_rationale_paper.tsv` — shorter paper-facing table
- `docking_scores.tsv` — Vina scores for priority pairs

## Figures
- `figures/ligand2d_*.png` — 2D structures
- `figures/dock3d_*.png` — 3D receptor CA + ligand pose
- `figures/Fig_ch26_docking_scores.png` — score overview

## Docking panel
| Drug | Receptor | Structure | Why |
|------|----------|-----------|-----|
| ruxolitinib | JAK2 | 6VGL | STAT6-pathway pharmacology |
| tofacitinib | JAK1 | 6DBN | Pan-JAK approved |
| rimegepant | CALCRL complex | 6S0Q | Migraine positive control |
| valproic acid | SLC25A38 | AlphaFold | Signature-reverse top hit |
| metoprolol | SLC25A38 | AlphaFold | Migraine preventive in reverse overlap |
| ubiquinol | SLC25A38 | AlphaFold | Mito cofactor connectivity hit |

## Caveats
- SLC25A38 docking uses AlphaFold model + geometric box — **hypothesis illustration**, not clinical binding proof.
- Connectivity-derived ligands are **not** claimed as SLC25A38-targeted drugs.
- Scores are computational estimates (Vina).

Generated by `scripts/56_drug_rationale_and_docking.py`.
"""
    (OUT / "README.md").write_text(readme)
    # pointer from ch26 README
    r26 = CH26 / "README.md"
    if r26.exists() and "05_docking" not in r26.read_text():
        r26.write_text(r26.read_text().rstrip() + "\n\n## Docking / rationale follow-up\nSee `05_docking/` for source-rationale table, Vina docking, and 3D figures.\n")
    print("DONE", OUT)
    print(sc[["drug", "receptor", "vina_score_kcal_mol"]] if len(sc) else "no scores")


if __name__ == "__main__":
    main()
