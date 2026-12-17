#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 S3 — configure / run 100 ns MD + MM/GBSA for Top STAT6–drug and SLC–drug poses.

Lock: full 100 ns (not ≤20 ns). Prefers OpenMM if installed; else writes GROMACS inputs.
Does not claim completion until trajectories + MM/GBSA tables exist under 04_md/.
"""
from __future__ import annotations
import os

import json
import shutil
import subprocess
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DOCK = ROOT / "data/08_results/27_fig7_sc_drug/03_docking"
MD = ROOT / "data/08_results/27_fig7_sc_drug/04_md"
FIG = ROOT / "figures/fig7_candidates"
MD.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

NS = 100
DT_PS = 0.002
NSTEPS = int(NS * 1000 / DT_PS)  # 50_000_000 for 100 ns @ 2 fs


def have_openmm() -> bool:
    try:
        import openmm  # noqa: F401
        return True
    except Exception:
        return False


def have_gmx() -> str | None:
    for p in [
        shutil.which("gmx"),
        os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline/bin/gmx"),
    ]:
        if p and Path(p).exists():
            return p
    return None


def write_gromacs_mdp(path: Path) -> None:
    path.write_text(
        f"""; Fig7 production MD — {NS} ns
integrator  = md
dt          = {DT_PS}
nsteps      = {NSTEPS}
nstxout-compressed = 5000
nstvout     = 0
nstfout     = 0
nstenergy   = 5000
nstlog      = 5000
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
tcoupl      = V-rescale
tc-grps     = Protein Non-Protein
tau_t       = 0.1 0.1
ref_t       = 310 310
pcoupl      = Parrinello-Rahman
pcoupltype  = isotropic
tau_p       = 2.0
ref_p       = 1.0
compressibility = 4.5e-5
pbc         = xyz
constraints = h-bonds
constraint_algorithm = lincs
"""
    )


def write_openmm_runner(complex_dir: Path, tag: str) -> Path:
    script = complex_dir / "run_openmm_100ns.py"
    script.write_text(
        f'''#!/usr/bin/env python3
"""OpenMM 100 ns production for {tag}. Requires parameterized system (prmtop/inpcrd or XML)."""
from pathlib import Path
import json

try:
    from openmm import app, unit, LangevinMiddleIntegrator, Platform
    from openmm.app import Simulation, PDBFile, StateDataReporter, DCDReporter
except ImportError as e:
    raise SystemExit(f"OpenMM not installed: {{e}}")

HERE = Path(__file__).resolve().parent
pdb = HERE / "complex_sol.pdb"
if not pdb.exists():
    raise SystemExit("Prepare solvated complex_sol.pdb first (see README_MD.md)")

pdbf = PDBFile(str(pdb))
forcefield = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
system = forcefield.createSystem(
    pdbf.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0*unit.nanometer,
    constraints=app.HBonds,
)
integrator = LangevinMiddleIntegrator(310*unit.kelvin, 1/unit.picosecond, 0.002*unit.picoseconds)
platform = Platform.getPlatformByName("CUDA") if any(
    Platform.getPlatform(i).getName()=="CUDA" for i in range(Platform.getNumPlatforms())
) else Platform.getPlatformByName("CPU")
sim = Simulation(pdbf.topology, system, integrator, platform)
sim.context.setPositions(pdbf.positions)
sim.minimizeEnergy()
sim.reporters.append(DCDReporter(str(HERE / "prod_100ns.dcd"), 5000))
sim.reporters.append(StateDataReporter(
    str(HERE / "prod_100ns.log"), 5000, step=True, potentialEnergy=True,
    temperature=True, speed=True, remainingTime=True, totalSteps={NSTEPS},
))
sim.step({NSTEPS})
(HERE / "DONE.json").write_text(json.dumps({{"ns": {NS}, "nsteps": {NSTEPS}, "tag": "{tag}"}}))
print("finished 100 ns", "{tag}")
'''
    )
    script.chmod(0o755)
    return script


def write_mmgbsa_stub(complex_dir: Path) -> None:
    (complex_dir / "mmgbsa_note.md").write_text(
        """# MM/GBSA after 100 ns

Recommended (Amber):
```
MMPBSA.py -O -i mmgbsa.in -sp solvated.prmtop -cp complex.prmtop -rp receptor.prmtop -lp ligand.prmtop -y prod_100ns.nc
```

Or gmx_MMPBSA on the GROMACS trajectory. Write binding-energy table to
`mmgbsa_summary.tsv` for Fig7D.
"""
    )


def main() -> None:
    status = {
        "target_ns": NS,
        "nsteps_2fs": NSTEPS,
        "openmm": have_openmm(),
        "gmx": have_gmx(),
        "complexes": [],
    }
    # pick best docking poses when available
    scores = DOCK / "docking_scores.tsv"
    pairs = []
    if scores.exists():
        df = __import__("pandas").read_csv(scores, sep="\t")
        ok = df[df.get("status") == "ok"] if "status" in df.columns else df
        if "vina_kcal_mol" in ok.columns:
            for rec, sub in ok.groupby("receptor"):
                best = sub.sort_values("vina_kcal_mol").head(1)
                for _, r in best.iterrows():
                    pairs.append((str(r["receptor"]), str(r["drug"]), str(r.get("pose", ""))))
    if not pairs:
        pairs = [("STAT6_SH2", "TOPDRUG", ""), ("SLC25A38", "TOPDRUG", "")]

    readme = MD / "README_MD.md"
    readme.write_text(
        f"""# Fig7 Panel D — 100 ns MD (locked)

## Rule
Production MD must be **{NS} ns** per complex. Short MD (10–20 ns) is rejected for the main figure.

## Complexes
STAT6_SH2–TopDrug and SLC25A38–TopDrug (from docking scores / τ tops).

## Engine
- Prefer **OpenMM** (CUDA) via `run_openmm_100ns.py` in each complex folder.
- Else **GROMACS** with `md_100ns.mdp` (nsteps={NSTEPS} @ dt=2 fs).

## Outputs expected for Fig7D
- `prod_100ns.dcd` / `.xtc`
- RMSD / RMSF / H-bond occupancy plots
- `mmgbsa_summary.tsv`

## Status
See `md_status.json`. Re-run this script after docking poses exist; install OpenMM/GROMACS if missing.
"""
    )

    for receptor, drug, pose in pairs:
        tag = f"{receptor}__{drug.replace(' ', '_')}"
        cdir = MD / tag
        cdir.mkdir(parents=True, exist_ok=True)
        write_gromacs_mdp(cdir / "md_100ns.mdp")
        write_openmm_runner(cdir, tag)
        write_mmgbsa_stub(cdir)
        if pose:
            src = DOCK / "poses" / pose
            if src.exists():
                shutil.copy(src, cdir / "docked_pose.pdbqt")
        status["complexes"].append({"tag": tag, "pose": pose, "ready_to_run": have_openmm() or bool(have_gmx())})

    (MD / "md_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(json.dumps(status, indent=2))
    if not status["openmm"] and not status["gmx"]:
        print("MD engines missing — install openmm (conda) or gromacs, then launch run_openmm_100ns.py / gmx mdrun.")


if __name__ == "__main__":
    main()
