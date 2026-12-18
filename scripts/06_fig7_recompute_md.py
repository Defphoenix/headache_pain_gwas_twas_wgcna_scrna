#!/usr/bin/env python
"""Recompute Fig. 7D geometry from existing trajectories.

Does not start a new simulation and does not compute MM-GBSA.
Trajectories are read from MIGRAINE_PROJECT_ROOT and are not copied here.
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import mdtraj as md
import numpy as np

REPO = Path(__file__).resolve().parents[1]
PROJECT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
MD_ROOT = PROJECT / "data/08_results/27_fig7_sc_drug/04_md"
REC = PROJECT / "data/08_results/27_fig7_sc_drug/03_docking/receptors"
OUT = Path(os.environ["MIGRAINE_MD_OUT"]) if os.environ.get("MIGRAINE_MD_OUT") else REPO / "results_tables" / "Fig7"
OUT.mkdir(parents=True, exist_ok=True)

SYSTEMS = [
    {
        "tag": "STAT6_SH2__LY-83583",
        "ref_pdb": REC / "STAT6_SH2_4Y5U_A480-640.pdb",
        "ref_note": "4Y5U residues 480-640",
    },
    {
        "tag": "SLC25A38__LY-83583",
        "ref_pdb": REC / "SLC25A38_AF-Q96DW6-F1.clean.pdb",
        "ref_note": "AlphaFold Q96DW6",
    },
]


def elem_of(atom) -> str:
    if atom.element is None:
        return ""
    return atom.element.symbol


def read_log(path: Path):
    steps, energy, ns = [], [], []
    lines = path.read_text().splitlines()
    if not lines or "Step" not in lines[0]:
        raise RuntimeError("unexpected MD log header")
    for line in lines[1:]:
        if not line.strip():
            continue
        step, pot, _speed, done = line.split(",")
        steps.append(int(step))
        energy.append(float(pot))
        ns.append(float(done))
    return np.asarray(steps), np.asarray(energy, float), np.asarray(ns, float)


def protein_ligand(top):
    protein = [a for a in top.atoms if a.residue.is_protein and a.residue.name != "UNK"]
    ligand = [a for a in top.atoms if a.residue.name == "UNK"]
    if not ligand:
        raise RuntimeError("no UNK ligand in topology")
    ca = [a.index for a in protein if a.name == "CA"]
    prot_h = [a.index for a in protein if elem_of(a) != "H"]
    lig_h = [a.index for a in ligand if elem_of(a) != "H"]
    if not ca or not prot_h or not lig_h:
        raise RuntimeError("missing CA, protein heavy atoms, or ligand heavy atoms")
    return np.asarray(ca), np.asarray(prot_h), np.asarray(lig_h)


def nofit_rmsd(mobile: np.ndarray, target: np.ndarray) -> np.ndarray:
    if target.ndim == 2:
        diff = mobile - target[None, :, :]
    else:
        diff = mobile - target
    return np.sqrt((diff ** 2).sum(axis=(1, 2)) / mobile.shape[1]) * 10.0


def bond_map(top):
    bonds = [[] for _ in range(top.n_atoms)]
    for a, b in top.bonds:
        bonds[a.index].append(b.index)
        bonds[b.index].append(a.index)
    return bonds


def cross_hb_pairs(top, prot_idx, lig_idx, bonds):
    prot = set(int(i) for i in prot_idx)
    lig = set(int(i) for i in lig_idx)

    def no_pairs(donors, acceptors):
        out = []
        for d in donors:
            if elem_of(top.atom(d)) not in ("N", "O"):
                continue
            hydrogens = [h for h in bonds[d] if elem_of(top.atom(h)) == "H"]
            for h in hydrogens:
                for a in acceptors:
                    if elem_of(top.atom(a)) not in ("N", "O"):
                        continue
                    if a == d or a in bonds[h]:
                        continue
                    out.append((d, h, a))
        return out

    pairs = no_pairs(prot, lig) + no_pairs(lig, prot)
    if not pairs:
        return np.zeros((0, 3), dtype=int)
    return np.asarray(pairs, dtype=int)


def hbond_counts(xyz, pairs, chunk: int = 400) -> np.ndarray:
    n = xyz.shape[0]
    counts = np.zeros(n, dtype=np.int32)
    if len(pairs) == 0:
        return counts
    d_idx, h_idx, a_idx = pairs[:, 0], pairs[:, 1], pairs[:, 2]
    for start in range(0, n, chunk):
        sl = xyz[start : start + chunk]
        h = sl[:, h_idx, :]
        v1 = sl[:, d_idx, :] - h
        v2 = sl[:, a_idx, :] - h
        dist = np.linalg.norm(v2, axis=-1)
        denom = np.linalg.norm(v1, axis=-1) * np.linalg.norm(v2, axis=-1)
        cos = np.clip(np.sum(v1 * v2, axis=-1) / np.maximum(denom, 1e-12), -1, 1)
        ang = np.degrees(np.arccos(cos))
        counts[start : start + sl.shape[0]] = ((dist < 0.25) & (ang > 120.0)).sum(axis=1)
    return counts


def contact_mean(xyz, prot_h, lig_h, chunk=40) -> float:
    total = 0
    n = xyz.shape[0]
    for start in range(0, n, chunk):
        sl = xyz[start : start + chunk]
        dist = np.linalg.norm(sl[:, prot_h, None, :] - sl[:, None, lig_h, :], axis=-1)
        total += int((dist < 0.40).sum())
    return total / n


def residue_offset(top, ref_pdb: Path):
    md_res = [(r.name, int(r.resSeq)) for r in top.residues if r.is_protein and r.name != "UNK" and r.chain.chain_id == "A"]
    ref = md.load_pdb(str(ref_pdb))
    ref_res = [(r.name, int(r.resSeq)) for r in ref.top.residues if r.is_protein and r.name != "UNK" and r.chain.chain_id == "A"]
    if len(md_res) == len(ref_res) and [a for a, _ in md_res] == [a for a, _ in ref_res]:
        return ref_res[0][1] - md_res[0][1]
    return None


def stat(x):
    return {
        "median": float(np.median(x)),
        "final": float(x[-1]),
        "frac_lt_2A": float(np.mean(x < 2.0)),
        "frac_lt_5A": float(np.mean(x < 5.0)),
    }


def analyze(spec: dict) -> dict:
    work = MD_ROOT / spec["tag"]
    print(spec["tag"], flush=True)
    steps, energy, ns = read_log(work / "md.log")
    top = md.load_pdb(str(work / "complex_sol.pdb"))
    ca, prot_h, lig_h = protein_ligand(top.topology)
    traj = md.load(str(work / "traj.dcd"), top=top)
    if traj.n_frames != len(ns):
        raise RuntimeError(f"frame count {traj.n_frames} != log rows {len(ns)}")
    bonds = bond_map(top.topology)
    pairs = cross_hb_pairs(top.topology, prot_h, lig_h, bonds)
    hbonds = hbond_counts(traj.xyz, pairs)
    contacts = contact_mean(traj.xyz, prot_h, lig_h)
    aligned = traj.superpose(traj, 0, atom_indices=ca)
    ca_vs_first = nofit_rmsd(aligned.xyz[:, ca, :], aligned.xyz[0, ca, :])
    lig_vs_first = nofit_rmsd(aligned.xyz[:, lig_h, :], aligned.xyz[0, lig_h, :])
    del aligned, traj
    traj = md.load(str(work / "traj.dcd"), top=top)
    traj.superpose(top, 0, atom_indices=ca)
    ca_vs_input = nofit_rmsd(traj.xyz[:, ca, :], top.xyz[0, ca, :])
    lig_vs_input = nofit_rmsd(traj.xyz[:, lig_h, :], top.xyz[0, lig_h, :])
    del traj
    dt_ps = float(ns[-1] / steps[-1] * 1000.0)
    return {
        "system": spec["tag"],
        "n_frames": int(len(ns)),
        "time_start_ns": float(ns[0]),
        "time_end_ns": float(ns[-1]),
        "dt_ps_from_log": dt_ps,
        "residue_offset_ref_minus_md": residue_offset(top.topology, spec["ref_pdb"]),
        "ca_vs_first": stat(ca_vs_first),
        "lig_vs_first": stat(lig_vs_first),
        "lig_vs_input": stat(lig_vs_input),
        "hbond_mean": float(hbonds.mean()),
        "contact_4A_mean": float(contacts),
        "potential_first_kJ_mol": float(energy[0]),
        "potential_last_kJ_mol": float(energy[-1]),
        "potential_median_kJ_mol": float(np.median(energy)),
        "mmgbsa": "not_computed",
        "ref_note": spec["ref_note"],
    }


def main():
    rows = [analyze(spec) for spec in SYSTEMS]
    fields = [
        "system", "n_frames", "time_start_ns", "time_end_ns", "dt_ps_from_log",
        "residue_offset_ref_minus_md", "ca_vs_first_median_A", "lig_vs_first_median_A",
        "lig_vs_first_frac_lt_5A", "lig_vs_input_median_A", "hbond_mean",
        "contact_4A_mean", "potential_median_kJ_mol", "mmgbsa", "ref_note",
    ]
    out = OUT / "Fig7D_MD_recomputed.tsv"
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "system": row["system"],
                "n_frames": row["n_frames"],
                "time_start_ns": f"{row['time_start_ns']:.5f}",
                "time_end_ns": f"{row['time_end_ns']:.5f}",
                "dt_ps_from_log": f"{row['dt_ps_from_log']:.6f}",
                "residue_offset_ref_minus_md": "" if row["residue_offset_ref_minus_md"] is None else row["residue_offset_ref_minus_md"],
                "ca_vs_first_median_A": f"{row['ca_vs_first']['median']:.4f}",
                "lig_vs_first_median_A": f"{row['lig_vs_first']['median']:.4f}",
                "lig_vs_first_frac_lt_5A": f"{row['lig_vs_first']['frac_lt_5A']:.4f}",
                "lig_vs_input_median_A": f"{row['lig_vs_input']['median']:.4f}",
                "hbond_mean": f"{row['hbond_mean']:.4f}",
                "contact_4A_mean": f"{row['contact_4A_mean']:.4f}",
                "potential_median_kJ_mol": f"{row['potential_median_kJ_mol']:.4f}",
                "mmgbsa": row["mmgbsa"],
                "ref_note": row["ref_note"],
            })
            print(
                row["system"],
                "lig_vs_first", f"{row['lig_vs_first']['median']:.4f}",
                "lig_vs_input", f"{row['lig_vs_input']['median']:.4f}",
                "dt_ps", f"{row['dt_ps_from_log']:.6f}",
                flush=True,
            )
    note = OUT / "MD_limits.txt"
    note.write_text(
        "\n".join([
            "Geometry was recomputed from the existing production trajectories.",
            "MM-GBSA was not computed.",
            "SLC25A38–LDN-193189 has no production trajectory: minimization failed.",
            "STAT6 SH2–LY-83583 ligand leaves the dock; use dt from md.log, not a conflicting DONE.json.",
            "Ligand RMSD is after C-alpha alignment, without a second fit on the ligand.",
            "Ligand residue name UNK is excluded from the protein selection.",
            ""
        ])
    )
    print("wrote", out.name, flush=True)


if __name__ == "__main__":
    main()
