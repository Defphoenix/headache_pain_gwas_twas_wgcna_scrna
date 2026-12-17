#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 non-GPU deliverables: interim CNS filter on docked drugs + signature overview + Panel C polish.

Formal Panel A/B τ still requires CLUE key / Level5 — this does NOT invent τ.
"""
from __future__ import annotations
import os

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
BASE = ROOT / "data/08_results/27_fig7_sc_drug"
SIG = BASE / "00_signatures"
DOCK = BASE / "03_docking"
OUT_CNS = BASE / "02_drug2cell_cns"
FIG = ROOT / "figures/fig7_candidates"
for p in (OUT_CNS, FIG):
    p.mkdir(parents=True, exist_ok=True)

SMILES = {
    "tofacitinib": "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12",
    "metoprolol": "COCCc1ccc(OCC(O)CNC(C)C)cc1",
    "valproic acid": "CCCC(C(=O)O)CCC",
    "ruxolitinib": "N#CCC1(n2cc(-c3ncnc4[nH]ccc34)cn2)CCCC1",
}


def rdkit_props(smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {"ok": False}
    mw = Descriptors.MolWt(m)
    logp = Crippen.MolLogP(m)
    tpsa = rdMolDescriptors.CalcTPSA(m)
    hbd = Lipinski.NumHDonors(m)
    hba = Lipinski.NumHAcceptors(m)
    # simple CNS MPO-ish gates (Wager-like proxies)
    bbb_ok = (mw <= 450) and (tpsa <= 90) and (hbd <= 2) and (-0.5 <= logp <= 5)
    return {
        "ok": True,
        "MW": round(mw, 1),
        "logP": round(logp, 2),
        "TPSA": round(tpsa, 1),
        "HBD": int(hbd),
        "HBA": int(hba),
        "bbb_heuristic": "pass" if bbb_ok else "fail",
        "cns_priority": bool(bbb_ok),
    }


def panel_signature_overview() -> Path:
    rows = []
    for gmt in sorted(SIG.glob("*.gmt")):
        for line in gmt.read_text().splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            name, genes = parts[0], [g for g in parts[2:] if g]
            rows.append({"signature": name, "n_genes": len(genes), "file": gmt.name})
    # also gene txt pairs
    for up in sorted(SIG.glob("*__UP.genes.txt")):
        dn = Path(str(up).replace("__UP.genes.txt", "__DN.genes.txt"))
        cell = up.name.replace("__UP.genes.txt", "")
        n_up = len([x for x in up.read_text().splitlines() if x.strip()])
        n_dn = len([x for x in dn.read_text().splitlines() if x.strip()]) if dn.exists() else 0
        rows.append({"signature": f"{cell}__UP", "n_genes": n_up, "file": up.name})
        rows.append({"signature": f"{cell}__DN", "n_genes": n_dn, "file": dn.name if dn.exists() else ""})
    df = pd.DataFrame(rows).drop_duplicates(subset=["signature"])
    df.to_csv(FIG / "Fig7_S1_signature_sizes.tsv", sep="\t", index=False)

    plot_df = df[df.signature.str.contains("__UP|__DN|UP|DN", regex=True)].copy()
    if plot_df.empty:
        plot_df = df
    plot_df = plot_df.sort_values("n_genes", ascending=True)
    fig, ax = plt.subplots(figsize=(8, max(3.5, 0.28 * len(plot_df))))
    ax.barh(plot_df["signature"], plot_df["n_genes"], color="#3D5A80")
    ax.set_xlabel("Gene count (human symbols)")
    ax.set_title("Fig7 S1 — cell-type DEG signature sizes (pre-τ)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = FIG / "Fig7A_signature_sizes_pre_tau.png"
    fig.savefig(out, dpi=200)
    fig.savefig(out.with_suffix(".pdf"))
    plt.close()
    return out


def panel_c_docking() -> Path:
    df = pd.read_csv(DOCK / "docking_scores.tsv", sep="\t")
    df = df[df.status == "ok"].copy()
    df["drug_l"] = df["drug"].str.lower()
    props = []
    for _, r in df.iterrows():
        smi = SMILES.get(r["drug"], SMILES.get(r["drug_l"]))
        p = rdkit_props(smi) if smi else {"ok": False}
        props.append(p)
    prop_df = pd.DataFrame(props)
    out_df = pd.concat([df.reset_index(drop=True), prop_df], axis=1)
    out_df.to_csv(OUT_CNS / "Fig7_interim_dock_drugs_cns.tsv", sep="\t", index=False)
    out_df.to_csv(FIG / "Fig7C_docking_scores.tsv", sep="\t", index=False)

    # grouped bar: vina by receptor
    receptors = sorted(out_df["receptor"].unique())
    drugs = sorted(out_df["drug"].unique())
    x = np.arange(len(drugs))
    width = 0.35 if len(receptors) <= 2 else 0.8 / len(receptors)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    colors = {"STAT6_SH2": "#E76F51", "SLC25A38": "#2A9D8F"}
    for i, rec in enumerate(receptors):
        sub = out_df[out_df.receptor == rec].set_index("drug")
        vals = [sub.loc[d, "vina_kcal_mol"] if d in sub.index else np.nan for d in drugs]
        ax.bar(x + (i - (len(receptors) - 1) / 2) * width, vals, width, label=rec, color=colors.get(rec, "#555"))
    ax.set_xticks(x)
    ax.set_xticklabels(drugs, rotation=15, ha="right")
    ax.set_ylabel("Vina score (kcal/mol)")
    ax.set_title("Fig7C — interim docking (await formal τ tops)")
    ax.axhline(0, color="#ccc", lw=0.8)
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = FIG / "Fig7C_docking_scores_draft.png"
    fig.savefig(out, dpi=220)
    fig.savefig(out.with_suffix(".pdf"))
    plt.close()

    # CNS traffic-light table figure
    show = out_df[["drug", "receptor", "vina_kcal_mol", "MW", "logP", "TPSA", "HBD", "bbb_heuristic", "cns_priority"]].copy()
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(show) + 1.5))
    ax.axis("off")
    tbl = ax.table(
        cellText=show.round(2).values,
        colLabels=list(show.columns),
        loc="center",
        cellLoc="center",
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8)
    tbl.scale(1, 1.35)
    for (r, c), cell in tbl.get_celld().items():
        if r == 0:
            cell.set_facecolor("#264653")
            cell.set_text_props(color="white", weight="bold")
        elif c == list(show.columns).index("bbb_heuristic"):
            val = show.iloc[r - 1]["bbb_heuristic"]
            cell.set_facecolor("#B7E4C7" if val == "pass" else "#F8AD9D")
    ax.set_title("Fig7B interim — CNS heuristic on docked candidates (not τ-ranked)", pad=12)
    fig.tight_layout()
    out2 = FIG / "Fig7B_interim_cns_filter.png"
    fig.savefig(out2, dpi=200)
    fig.savefig(out2.with_suffix(".pdf"))
    plt.close()
    return out


def ligand_2d_grid() -> Path:
    from rdkit import Chem
    from rdkit.Chem import Draw

    mols, legends = [], []
    for name, smi in SMILES.items():
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        mols.append(m)
        legends.append(name)
    img = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(320, 240), legends=legends)
    out = FIG / "Fig7C_ligand_2d.png"
    img.save(str(out))
    return out


def pose_contact_summary() -> Path:
    """Heavy-atom min distances from pdbqt pose to receptor PDB (quick sanity)."""
    rows = []
    pose_dir = DOCK / "poses"
    rec_map = {
        "STAT6_SH2": DOCK / "receptors" / "STAT6_SH2_4Y5U_A480-640.pdb",
        "SLC25A38": DOCK / "receptors" / "SLC25A38_AF-Q96DW6-F1.clean.pdb",
    }
    scores = pd.read_csv(DOCK / "docking_scores.tsv", sep="\t")
    for _, r in scores[scores.status == "ok"].iterrows():
        pose = pose_dir / r.pose
        rec = rec_map.get(r.receptor)
        if not pose.exists() or rec is None or not rec.exists():
            continue
        lig = []
        with open(pose) as f:
            for line in f:
                if line.startswith("ENDMDL"):
                    break
                if line.startswith(("ATOM", "HETATM")):
                    name = line[12:16].strip()
                    if name.startswith("H"):
                        continue
                    lig.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        prot = []
        with open(rec) as f:
            for line in f:
                if line.startswith("ATOM"):
                    prot.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if not lig or not prot:
            continue
        L = np.asarray(lig)
        P = np.asarray(prot)
        # subsample protein for speed
        if len(P) > 4000:
            P = P[:: max(1, len(P) // 4000)]
        dmin = min(np.linalg.norm(P - L[i], axis=1).min() for i in range(len(L)))
        rows.append(
            {
                "drug": r.drug,
                "receptor": r.receptor,
                "vina_kcal_mol": r.vina_kcal_mol,
                "min_heavy_dist_A": round(float(dmin), 3),
                "n_lig_heavy": len(L),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(FIG / "Fig7C_pose_min_distance.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for rec, g in df.groupby("receptor"):
        ax.scatter(g["vina_kcal_mol"], g["min_heavy_dist_A"], s=70, label=rec)
        for _, row in g.iterrows():
            ax.annotate(row["drug"], (row["vina_kcal_mol"], row["min_heavy_dist_A"]), fontsize=8, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("Vina (kcal/mol)")
    ax.set_ylabel("Min ligand–protein heavy distance (Å)")
    ax.set_title("Fig7C — pose placement sanity")
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = FIG / "Fig7C_pose_sanity.png"
    fig.savefig(out, dpi=200)
    fig.savefig(out.with_suffix(".pdf"))
    plt.close()
    return out


def write_index() -> Path:
    md_root = BASE / "04_md"
    lines = [
        "# Fig7 local deliverables (non-GPU complete + GPU handoff)",
        "",
        "## Look here first",
        f"- Figures: `{FIG}`",
        f"- Results: `{BASE}`",
        "",
        "## Ready to view now",
        "| Panel | File | Note |",
        "|-------|------|------|",
        "| S1 sizes | `figures/fig7_candidates/Fig7A_signature_sizes_pre_tau.png` | gene counts; not τ |",
        "| B interim CNS | `figures/fig7_candidates/Fig7B_interim_cns_filter.png` | on docked drugs |",
        "| C scores | `figures/fig7_candidates/Fig7C_docking_scores_draft.png` | Vina bars |",
        "| C ligands | `figures/fig7_candidates/Fig7C_ligand_2d.png` | 2D structures |",
        "| C pose sanity | `figures/fig7_candidates/Fig7C_pose_sanity.png` | min distance |",
        "",
        "## GPU handoff (MD systems)",
        f"- STAT6: `{md_root / 'STAT6_SH2__tofacitinib'}`",
        f"- SLC: `{md_root / 'SLC25A38__metoprolol'}`",
        f"- Runbook: `{md_root / 'GPU_RUN.md'}`",
        f"- Launcher: `{ROOT / 'scripts/73b_md_pipeline_gpu.sh'}`",
        "",
        "## Still blocked (need external)",
        "1. Formal CMap τ → Panels A/B: `meta/clue_user_key.txt` or Level5 `.gctx`",
        "2. 100 ns MD + MM/GBSA → Panel D: CUDA node",
        "",
    ]
    # attach prep meta if present
    for tag in ("STAT6_SH2__tofacitinib", "SLC25A38__metoprolol"):
        meta = md_root / tag / "prep_meta.json"
        if meta.exists():
            lines.append(f"- `{tag}` prep: `{meta.read_text().strip()}`")
    out = BASE / "LOCAL_DELIVERABLES.md"
    out.write_text("\n".join(lines) + "\n")
    (FIG / "README_fig7_candidates.md").write_text("\n".join(lines) + "\n")
    return out


def main() -> None:
    a = panel_signature_overview()
    b = panel_c_docking()
    c = ligand_2d_grid()
    d = pose_contact_summary()
    idx = write_index()
    print(json.dumps({"sig": str(a), "dock": str(b), "lig2d": str(c), "pose": str(d), "index": str(idx)}, indent=2))


if __name__ == "__main__":
    main()
