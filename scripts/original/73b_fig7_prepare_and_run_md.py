#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 S3 — OpenMM MD for Top docked complexes.

Default: GBSA-OBC implicit solvent (CPU-feasible 100 ns without GPU).
--explicit: TIP3P box (needs GPU for practical 100 ns).
--smoke: 0.2 ns; --full100ns: 100 ns @ 4 fs (HMR).
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
DOCK = ROOT / "data/08_results/27_fig7_sc_drug/03_docking"
MD = ROOT / "data/08_results/27_fig7_sc_drug/04_md"
ENV = Path(os.path.join(os.environ["MIGRAINE_USER_ROOT"], "miniforge3/envs/gaipu_pipeline"))

os.environ["PATH"] = str(ENV / "bin") + os.pathsep + os.environ.get("PATH", "")
os.environ.setdefault("AMBERHOME", str(ENV))

SMILES = {
    "tofacitinib": "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12",
    "metoprolol": "COCCc1ccc(OCC(O)CNC(C)C)cc1",
    "valproic_acid": "CCCC(C(=O)O)CCC",
    "ruxolitinib": "N#CCC1(n2cc(-c3ncnc4[nH]ccc34)cn2)CCCC1",
}


def pdbqt_coords(pdbqt: Path):
    coords = []
    with open(pdbqt) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")):
                name = line[12:16].strip()
                el = line[77:79].strip() if len(line) > 77 else ""
                if el == "H" or name.startswith("H"):
                    continue
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return coords


def prepare_complex(work: Path, rec_pdb: Path, pose_pdbqt: Path, drug: str, explicit: bool) -> None:
    import numpy as np
    from openmm import app, unit
    from openmm.app import Modeller, PDBFile
    from openmmforcefields.generators import SystemGenerator
    from openff.toolkit import Molecule
    from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper, RDKitToolkitWrapper, ToolkitRegistry
    from openff.units import unit as offunit
    from pdbfixer import PDBFixer

    print(f"  ligand charges ({drug}) ...", flush=True)
    reg = ToolkitRegistry([RDKitToolkitWrapper(), AmberToolsToolkitWrapper()])
    # SMILES may be injected via prepare_complex kwargs or global lookup in main
    smi = SMILES.get(drug) or SMILES.get(drug.replace(" ", "_"))
    if not smi:
        raise KeyError(f"SMILES missing for {drug}; pass via SMILES dict before prepare")
    lig = Molecule.from_smiles(smi, allow_undefined_stereo=True)
    lig.generate_conformers(n_conformers=1, toolkit_registry=reg)
    lig.assign_partial_charges("am1bcc", toolkit_registry=reg)

    docked = pdbqt_coords(pose_pdbqt)
    xyz = np.asarray(lig.conformers[0].to(offunit.angstrom).magnitude, dtype=float)
    heavy = [i for i, a in enumerate(lig.atoms) if a.atomic_number > 1]
    if docked:
        d = np.asarray(docked, dtype=float)
        # always centroid-align to docked pose (atom order rarely matches OpenFF)
        xyz = xyz + (d.mean(0) - xyz[heavy].mean(0))
    lig.conformers[0] = xyz * offunit.angstrom

    print("  pdbfixer receptor ...", flush=True)
    fixer = PDBFixer(filename=str(rec_pdb))
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    fixed = work / "receptor_fixed.pdb"
    with open(fixed, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)

    common = {"constraints": app.HBonds, "hydrogenMass": 4 * unit.amu}
    if explicit:
        ffs = ["amber14-all.xml", "amber14/tip3pfb.xml"]
        sysgen = SystemGenerator(
            forcefields=ffs,
            small_molecule_forcefield="gaff-2.11",
            molecules=[lig],
            forcefield_kwargs={**common, "rigidWater": True, "removeCMMotion": False},
            periodic_forcefield_kwargs={"nonbondedMethod": app.PME},
        )
    else:
        # Implicit GBSA — CPU-tractable for 100 ns
        ffs = ["amber14-all.xml", "implicit/obc2.xml"]
        sysgen = SystemGenerator(
            forcefields=ffs,
            small_molecule_forcefield="gaff-2.11",
            molecules=[lig],
            forcefield_kwargs=common,
            nonperiodic_forcefield_kwargs={
                "nonbondedMethod": app.CutoffNonPeriodic,
                "nonbondedCutoff": 2.0 * unit.nanometer,
            },
        )

    pdb = PDBFile(str(fixed))
    # resolve ligand–protein clashes before building system
    prot_xyz = np.array([[p.x, p.y, p.z] for p in pdb.positions])  # nm already in OpenMM Quantity
    prot_xyz = np.array([[float(p.x), float(p.y), float(p.z)] for p in pdb.positions])
    lig_xyz = np.asarray(lig.conformers[0].to(offunit.nanometer).magnitude, dtype=float)

    def min_dist(L, P):
        return min(np.linalg.norm(P - L[i], axis=1).min() for i in range(len(L)))

    d0 = min_dist(lig_xyz, prot_xyz)
    print(f"  initial min lig-prot dist = {d0:.3f} nm", flush=True)
    # Push clashing ligand atoms along local normals until min dist >= 0.22 nm
    for _ in range(200):
        dmin = min_dist(lig_xyz, prot_xyz)
        if dmin >= 0.22:
            break
        # per-atom push for any lig atom closer than 0.22 nm
        moved = False
        for i in range(len(lig_xyz)):
            dvec = prot_xyz - lig_xyz[i]
            d = np.linalg.norm(dvec, axis=1)
            j = int(d.argmin())
            if d[j] >= 0.22:
                continue
            direction = lig_xyz[i] - prot_xyz[j]
            n = np.linalg.norm(direction)
            if n < 1e-8:
                direction = np.array([1.0, 0.0, 0.0])
                n = 1.0
            lig_xyz[i] = lig_xyz[i] + (0.22 - d[j] + 0.02) * (direction / n)
            moved = True
        if not moved:
            # rigid translate along COM–nearest
            com = lig_xyz.mean(0)
            dvec = prot_xyz - com
            d = np.linalg.norm(dvec, axis=1)
            j = int(d.argmin())
            direction = com - prot_xyz[j]
            n = np.linalg.norm(direction) or 1.0
            lig_xyz = lig_xyz + 0.05 * (direction / n)
    print(f"  resolved min lig-prot dist = {min_dist(lig_xyz, prot_xyz):.3f} nm", flush=True)
    lig.conformers[0] = lig_xyz * offunit.nanometer

    modeller = Modeller(pdb.topology, pdb.positions)
    off_top = lig.to_topology()
    modeller.add(off_top.to_openmm(), off_top.get_positions().to_openmm())

    if explicit:
        print("  add solvent ...", flush=True)
        modeller.addSolvent(sysgen.forcefield, padding=0.8 * unit.nanometer, ionicStrength=0.15 * unit.molar)

    print(f"  create system n_atoms={modeller.topology.getNumAtoms()} explicit={explicit}", flush=True)
    system = sysgen.create_system(modeller.topology)
    with open(work / "complex_sol.pdb", "w") as f:
        PDBFile.writeFile(modeller.topology, modeller.positions, f)
    from openmm import XmlSerializer

    with open(work / "system.xml", "w") as f:
        f.write(XmlSerializer.serialize(system))
    (work / "prep_meta.json").write_text(
        json.dumps(
            {
                "drug": drug,
                "receptor": rec_pdb.name,
                "n_atoms": modeller.topology.getNumAtoms(),
                "explicit": explicit,
                "solvent": "TIP3P" if explicit else "GBSA-OBC2",
            },
            indent=2,
        )
        + "\n"
    )


def _cpu_threads() -> int:
    # High thread counts deadlock on this host (futex + NFS reporters). Cap at 4.
    env = os.environ.get("OPENMM_CPU_THREADS")
    if env:
        try:
            return max(1, min(4, int(env)))
        except ValueError:
            pass
    return min(4, os.cpu_count() or 2)


def _scratch_dir(work: Path) -> Path:
    """Local scratch for DCD/log during a chunk (avoid NFS reporter stalls)."""
    base = Path(os.environ.get("FIG7_MD_SCRATCH", "/dev/shm"))
    d = base / f"fig7_md_{work.name}_{os.getpid()}"
    d.mkdir(parents=True, exist_ok=True)
    return d


def run_md(work: Path, nsteps: int, report_every: int = 1000, chunk_steps: int = 2_000) -> None:
    """Minimize → heat → production in chunks with checkpoints (resume-safe).

    Note: OpenMM DCDReporter/StateDataReporter mid-run hang on this host (futex).
    Trajectories are written only at chunk boundaries via mdtraj.
    """
    import shutil
    import time as _time

    from openmm import CustomExternalForce, LangevinMiddleIntegrator, Platform, XmlSerializer, unit
    from openmm.app import PDBFile, Simulation

    pdb = PDBFile(str(work / "complex_sol.pdb"))
    with open(work / "system.xml") as f:
        system = XmlSerializer.deserialize(f.read())

    # soft CA restraints during warmup (non-periodic — works for GB)
    restraint = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", 400.0 * unit.kilojoules_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for atom, xyz in zip(pdb.topology.atoms(), pdb.positions):
        if atom.name == "CA":
            restraint.addParticle(atom.index, xyz)
    restraint_idx = system.addForce(restraint) if restraint.getNumParticles() else None

    require_gpu = os.environ.get("FIG7_REQUIRE_GPU", "").strip() in ("1", "true", "TRUE", "yes")
    platform = None
    props = {}
    preferred = ("CUDA", "OpenCL") if require_gpu else ("CUDA", "OpenCL", "CPU")
    for name in preferred:
        try:
            platform = Platform.getPlatformByName(name)
            if name == "CUDA":
                props = {
                    "Precision": os.environ.get("OPENMM_CUDA_PRECISION", "mixed"),
                    "DeviceIndex": os.environ.get("CUDA_VISIBLE_DEVICES", "0").split(",")[0].strip() or "0",
                }
                # DeviceIndex should be local index within visible devices → usually 0
                props["DeviceIndex"] = "0"
                print(f"[{work.name}] platform=CUDA props={props}", flush=True)
            elif name == "OpenCL":
                props = {"Precision": "mixed"}
                print(f"[{work.name}] platform=OpenCL", flush=True)
            elif name == "CPU":
                nthr = _cpu_threads()
                props = {"Threads": str(nthr)}
                print(f"[{work.name}] platform=CPU threads={nthr}", flush=True)
            break
        except Exception:
            continue
    if platform is None:
        raise RuntimeError("No OpenMM platform available")
    if require_gpu and platform.getName() == "CPU":
        raise RuntimeError("FIG7_REQUIRE_GPU=1 but only CPU platform found — install openmm with CUDA on the GPU node")
    if require_gpu and platform.getName() not in ("CUDA", "OpenCL"):
        raise RuntimeError(f"FIG7_REQUIRE_GPU=1 but got platform={platform.getName()}")

    ckpt = work / "checkpoint.xml"
    dt_ps = float(os.environ.get("FIG7_DT_PS", "0.002"))
    done_ns = nsteps * dt_ps / 1000.0
    print(f"[{work.name}] dt={dt_ps} ps  target_ns={done_ns:.3f}  nsteps={nsteps}", flush=True)
    is_smoke = nsteps <= 200_000
    traj_name = "smoke_0p2ns.dcd" if is_smoke else "traj.dcd"
    log_name = "smoke.log" if is_smoke else "md.log"
    done_name = "SMOKE_DONE.json" if is_smoke else "DONE.json"
    progress_path = work / ("progress_smoke.json" if is_smoke else "progress_full.json")

    # Skip if already finished at requested length
    if (work / done_name).exists():
        try:
            prev = json.loads((work / done_name).read_text())
            if float(prev.get("ns", 0)) + 1e-9 >= done_ns and int(prev.get("nsteps", 0)) >= nsteps:
                print(f"[{work.name}] skip — {done_name} already complete", flush=True)
                return
        except Exception:
            pass

    steps_done = 0
    if progress_path.exists():
        try:
            steps_done = int(json.loads(progress_path.read_text()).get("steps_done", 0))
        except Exception:
            steps_done = 0

    # Warmup only when no checkpoint yet (eq checkpoint + steps_done=0 → start production)
    need_warmup = not ckpt.exists()
    if (not is_smoke) and ckpt.exists() and steps_done <= 0 and (work / "SMOKE_DONE.json").exists() and not (work / traj_name).exists():
        print(f"[{work.name}] full100 start from smoke/eq checkpoint", flush=True)
        append_dcd = False
        positions = None
        velocities = None
    elif need_warmup:
        # Gentle heat: 0.5 fs, reseed velocities each stage (avoids NaN on GB+HMR)
        integ1 = LangevinMiddleIntegrator(5 * unit.kelvin, 1.0 / unit.picosecond, 0.0005 * unit.picoseconds)
        sim = Simulation(pdb.topology, system, integ1, platform, props)
        sim.context.setPositions(pdb.positions)
        print(f"[{work.name}] minimize ({platform.getName()})", flush=True)
        def _check_e(label: str) -> None:
            e = sim.context.getState(getEnergy=True).getPotentialEnergy()
            val = e.value_in_unit(unit.kilojoules_per_mole)
            print(f"  {label} E={val:.2f} kJ/mol", flush=True)
            if val != val or abs(val) > 1e9:
                raise RuntimeError(f"bad energy at {label}: {val}")

        # Keep minimize short on CPU; heat protocol (not min depth) was the NaN fix
        for niter in (100, 400):
            sim.minimizeEnergy(maxIterations=niter)
            _check_e(f"min/{niter}")
        print(f"[{work.name}] heat+restrain", flush=True)
        sim.context.setParameter("k", 200.0)
        for T, nstep in ((10, 1000), (50, 2000), (100, 2000), (200, 3000), (310, 4000)):
            integ1.setTemperature(T * unit.kelvin)
            sim.context.setVelocitiesToTemperature(T * unit.kelvin)
            sim.step(nstep)
            _check_e(f"T={T}K")
        if restraint_idx is not None:
            for k in (100.0, 20.0, 0.0):
                sim.context.setParameter("k", k)
                sim.step(2000)
                _check_e(f"release_k={k}")
        print(f"[{work.name}] unrestrained eq @310K", flush=True)
        integ1.setTemperature(310 * unit.kelvin)
        sim.context.setVelocitiesToTemperature(310 * unit.kelvin)
        sim.step(10_000)
        _check_e("eq")
        with open(ckpt, "w") as f:
            f.write(XmlSerializer.serialize(sim.context.getState(getPositions=True, getVelocities=True)))
        steps_done = 0
        progress_path.write_text(json.dumps({"steps_done": 0, "nsteps_target": nsteps}) + "\n")
        append_dcd = False
        positions = None
        velocities = None
        del sim
    else:
        print(f"[{work.name}] resume from checkpoint steps_done={steps_done}/{nsteps}", flush=True)
        positions = None
        velocities = None
        append_dcd = (work / traj_name).exists() and steps_done > 0

    scratch = _scratch_dir(work)
    print(f"[{work.name}] scratch={scratch}", flush=True)

    while steps_done < nsteps:
        with open(work / "system.xml") as f:
            system_i = XmlSerializer.deserialize(f.read())
        rest = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        rest.addGlobalParameter("k", 0.0 * unit.kilojoules_per_mole / unit.nanometer**2)
        rest.addPerParticleParameter("x0")
        rest.addPerParticleParameter("y0")
        rest.addPerParticleParameter("z0")
        for atom, xyz in zip(pdb.topology.atoms(), pdb.positions):
            if atom.name == "CA":
                rest.addParticle(atom.index, xyz)
        if rest.getNumParticles():
            system_i.addForce(rest)

        integ4 = LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, dt_ps * unit.picoseconds)
        sim2 = Simulation(pdb.topology, system_i, integ4, platform, props)
        if ckpt.exists():
            with open(ckpt) as f:
                sim2.context.setState(XmlSerializer.deserialize(f.read()))
            # reseed only at production start (not every chunk — keeps continuous dynamics)
            if steps_done == 0:
                sim2.context.setVelocitiesToTemperature(310 * unit.kelvin)
        else:
            sim2.context.setPositions(positions)
            sim2.context.setVelocities(velocities)
        try:
            sim2.context.setParameter("k", 0.0)
        except Exception:
            pass
        sim2.currentStep = 0  # avoid reporter/step quirks from eq step count
        e0 = sim2.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        print(f"  pre-chunk E={e0:.2f}", flush=True)
        if e0 != e0 or abs(e0) > 1e9:
            raise RuntimeError(f"bad pre-chunk energy {e0}")

        remaining = nsteps - steps_done
        this_chunk = min(chunk_steps, remaining)
        print(
            f"[{work.name}] production chunk steps {steps_done}->{steps_done + this_chunk} / {nsteps} dt={dt_ps}ps",
            flush=True,
        )
        t0 = _time.time()
        # No OpenMM reporters — they hang after first flush on this host.
        # Step in mini-blocks so Ctrl-C / logs stay responsive.
        left = this_chunk
        while left > 0:
            block = min(200, left)
            sim2.step(block)
            left -= block
            if left and left % 1000 < 200:
                print(f"  ... {this_chunk - left}/{this_chunk} chunk steps", flush=True)
        wall = _time.time() - t0
        state = sim2.context.getState(getPositions=True, getVelocities=True, getEnergy=True)
        e1 = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        temp = sim2.context.getState(getEnergy=True).getKineticEnergy()
        # approximate T from KE: (2/3) KE / (N_dof kB) — use OpenMM reporter-less estimate via integrator
        ns_chunk = this_chunk * dt_ps / 1000.0
        speed = (ns_chunk / wall) * 86400 if wall > 0 else 0.0
        steps_done += this_chunk
        with open(ckpt, "w") as f:
            f.write(XmlSerializer.serialize(state))
        progress_path.write_text(
            json.dumps({"steps_done": steps_done, "nsteps_target": nsteps, "ns_done": steps_done * dt_ps / 1000})
            + "\n"
        )
        dest_log = work / log_name
        if not dest_log.exists():
            dest_log.write_text("#Step,Potential Energy (kJ/mole),Speed (ns/day),ns_done\n")
        with open(dest_log, "a") as out:
            out.write(f"{steps_done},{e1:.4f},{speed:.3f},{steps_done * dt_ps / 1000:.5f}\n")
        # append one frame to DCD via mdtraj
        dest_dcd = work / traj_name
        try:
            import mdtraj as md
            import numpy as np

            top = md.load_pdb(str(work / "complex_sol.pdb"))
            xyz = np.array([[p.x, p.y, p.z] for p in state.getPositions().value_in_unit(unit.nanometer)])
            frame = md.Trajectory(xyz=xyz[None, :, :], topology=top.topology)
            frame.unitcell_vectors = None
            tmp = scratch / "frame.dcd"
            frame.save_dcd(str(tmp))
            if dest_dcd.exists() and append_dcd:
                old = md.load(str(dest_dcd), top=top)
                md.join([old, frame]).save_dcd(str(dest_dcd))
            else:
                frame.save_dcd(str(dest_dcd))
        except Exception as exc:
            # fallback: write PDB snapshot
            from openmm.app import PDBFile as _PDB

            snap = work / f"snap_{steps_done}.pdb"
            with open(snap, "w") as fh:
                _PDB.writeFile(pdb.topology, state.getPositions(), fh)
            print(f"  frame fallback pdb ({exc})", flush=True)
        append_dcd = True
        print(
            f"[{work.name}] checkpoint @ {steps_done} steps ({steps_done * dt_ps / 1000:.3f} ns) "
            f"E={e1:.1f} speed≈{speed:.2f} ns/day",
            flush=True,
        )
        del sim2
    shutil.rmtree(scratch, ignore_errors=True)

    with open(ckpt) as f:
        st = XmlSerializer.deserialize(f.read())
    with open(work / "system.xml") as f:
        system_f = XmlSerializer.deserialize(f.read())
    sim_f = Simulation(
        pdb.topology,
        system_f,
        LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds),
        platform,
        props,
    )
    sim_f.context.setState(st)
    state = sim_f.context.getState(getPositions=True)
    with open(work / "final.pdb", "w") as f:
        PDBFile.writeFile(pdb.topology, state.getPositions(), f)
    (work / done_name).write_text(
        json.dumps(
            {
                "nsteps": nsteps,
                "dt_fs": 2,
                "ns": done_ns,
                "tag": work.name,
                "solvent": json.loads((work / "prep_meta.json").read_text()).get("solvent"),
                "platform": platform.getName(),
                "threads": props.get("Threads"),
            }
        )
        + "\n"
    )
    print(f"[{work.name}] DONE {done_name}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--full100ns", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--explicit", action="store_true", help="TIP3P box (needs GPU for 100 ns)")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--reuse", action="store_true", help="Reuse existing system.xml if present")
    ap.add_argument("--require-gpu", action="store_true", help="Fail unless CUDA/OpenCL available")
    ap.add_argument("--prep-only", action="store_true", help="Build system.xml only (no MD; OK on CPU)")
    ap.add_argument(
        "--dock-dir",
        default=None,
        help="Docking output dir (default: 03_docking). Use 03_docking_cotrend_evidence for provisional Fig7C.",
    )
    args = ap.parse_args()
    if args.require_gpu:
        os.environ["FIG7_REQUIRE_GPU"] = "1"
    # Production dt: 2 fs (safe). On GPU can raise via FIG7_DT_PS=0.004
    dt_ps = float(os.environ.get("FIG7_DT_PS", "0.002"))
    # 0.2 ns smoke / 100 ns full
    nsteps = int(round((100.0 if args.full100ns else 0.2) / (dt_ps / 1000.0)))
    if not args.prep_only and not args.smoke and not args.full100ns:
        ap.error("Specify --prep-only, --smoke, or --full100ns")

    import pandas as pd

    dock_dir = Path(args.dock_dir) if args.dock_dir else DOCK
    if not dock_dir.is_absolute():
        dock_dir = ROOT / "data/08_results/27_fig7_sc_drug" / dock_dir
    rec_dir = DOCK / "receptors"  # receptors always live in original docking tree
    pose_dir = dock_dir / "poses"
    score_path = dock_dir / "docking_scores.tsv"

    df = pd.read_csv(score_path, sep="\t")
    # hydrate SMILES dict from docking table when present
    if "smiles" in df.columns:
        for _, row in df.drop_duplicates("drug").iterrows():
            k = str(row.drug).replace(" ", "_")
            if pd.notna(row.smiles):
                SMILES[k] = str(row.smiles)
    df = df[df.status == "ok"].sort_values("vina_kcal_mol")
    if args.tag:
        rec_name, _, drug_name = args.tag.partition("__")
        if not rec_name or not drug_name:
            ap.error(f"--tag must look like RECEPTOR__drug, got {args.tag!r}")
        hit = df[
            (df["receptor"].astype(str) == rec_name)
            & (df["drug"].astype(str).str.replace(" ", "_") == drug_name)
        ]
        if hit.empty:
            ap.error(f"No docking row for --tag {args.tag} in {score_path}")
        picks = hit.head(1)
    else:
        picks = df.groupby("receptor", as_index=False).first()

    for _, r in picks.iterrows():
        drug = str(r.drug).replace(" ", "_")
        tag = f"{r.receptor}__{drug}"
        if args.tag and args.tag != tag:
            continue
        work = MD / tag
        work.mkdir(parents=True, exist_ok=True)
        # SH2 fragment matches docking receptor (pose coords); full chainA too large for CPU GBSA
        if r.receptor == "STAT6_SH2":
            sh2 = rec_dir / "STAT6_SH2_4Y5U_A480-640.pdb"
            rec = sh2 if sh2.exists() else rec_dir / "STAT6_CF_4Y5U_chainA.pdb"
        else:
            rec = rec_dir / "SLC25A38_AF-Q96DW6-F1.clean.pdb"
        pose_name = r.pose if "pose" in r.index and pd.notna(r.pose) and r.pose else f"{drug}__{r.receptor}.pdbqt"
        pose = pose_dir / pose_name
        print(f"prepare {tag} from {dock_dir.name}", flush=True)
        try:
            if args.reuse and (work / "system.xml").exists() and (work / "complex_sol.pdb").exists():
                meta = json.loads((work / "prep_meta.json").read_text()) if (work / "prep_meta.json").exists() else {}
                if bool(meta.get("explicit")) == args.explicit:
                    print("  reuse existing system", flush=True)
                else:
                    prepare_complex(work, rec, pose, drug, explicit=args.explicit)
            else:
                prepare_complex(work, rec, pose, drug, explicit=args.explicit)
        except Exception:
            import traceback

            (work / "PREP_FAILED.txt").write_text(traceback.format_exc())
            print(f"prep failed {tag}", flush=True)
            traceback.print_exc()
            continue
        if args.prep_only:
            print(f"[{tag}] PREP_ONLY done → {work / 'system.xml'}", flush=True)
            continue
        run_md(work, nsteps=nsteps)


if __name__ == "__main__":
    main()
