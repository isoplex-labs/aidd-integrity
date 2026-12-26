#!/usr/bin/env python3
"""Prepare public 1UBQ and 3HTB systems on CPU, then run on one assigned CUDA device.

prepare INPUT_DIR WORK_DIR uses PDBFixer, RDKit, openmmforcefields and AmberTools.
run WORK_DIR OUT_DIR only requires OpenMM and NumPy. Set CUDA_VISIBLE_DEVICES first.
analyze WORK_DIR OUT_DIR uses MDTraj and SciPy on CPU.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import random
import runpy
import time
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit as u

PDB_HASH = {
    "1UBQ": "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161",
    "3HTB": "69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7",
}
FF = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
SEED = 73491
KJ = u.kilojoules_per_mole
DT = 0.001  # ps
TOL = 1e-6


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def fingerprint(data):
    return hashlib.sha256(data).hexdigest()


def ligand(pdb, model, ff):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from openff.toolkit import Molecule
    from openff.units import unit
    from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper
    from openmmforcefields.generators import GAFFTemplateGenerator

    het = [line for line in pdb.splitlines() if line.startswith("HETATM") and line[17:20] == "JZ4"]
    serials = {int(line[6:11]) for line in het}
    connect = [line for line in pdb.splitlines() if line.startswith("CONECT") and int(line[6:11]) in serials]
    src = Chem.MolFromPDBBlock("\n".join(het + connect + ["END", ""]), proximityBonding=False)
    assert src.GetNumHeavyAtoms() == 10 and src.GetNumBonds() == 10
    tmpl = Chem.MolFromSmiles("CCCc1ccccc1O")
    mol = AllChem.AssignBondOrdersFromTemplate(tmpl, src)
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(tmpl)
    mol = Chem.AddHs(mol, addCoords=True)
    pos = mol.GetConformer().GetPositions()
    assert np.array_equal(pos[:10], src.GetConformer().GetPositions())
    off = Molecule.from_rdkit(mol, hydrogens_are_explicit=True)
    off.assign_partial_charges("am1bcc", use_conformers=off.conformers,
                               toolkit_registry=AmberToolsToolkitWrapper())
    charges = off.partial_charges.m_as(unit.elementary_charge)
    assert abs(sum(charges)) < 1e-6
    gaff = GAFFTemplateGenerator(molecules=off, forcefield="gaff-2.2.20")
    ff.registerTemplateGenerator(gaff.generator)
    top = app.Topology()
    res = top.addResidue("JZ4", top.addChain("B"), "167")
    atoms = [top.addAtom(het[i][12:16].strip() if i < 10 else f"H{i-9}",
                         app.Element.getByAtomicNumber(atom.GetAtomicNum()), res)
             for i, atom in enumerate(mol.GetAtoms())]
    for bond in mol.GetBonds():
        top.addBond(atoms[bond.GetBeginAtomIdx()], atoms[bond.GetEndAtomIdx()])
    model.add(top, [mm.Vec3(*v) for v in pos * 0.1] * u.nanometer)
    return {"component": "JZ4", "SMILES": Chem.MolToSmiles(tmpl),
            "parameters": "GAFF 2.2.20, AM1-BCC using native conformer with RDKit hydrogen placement",
            "partial_charges_e": charges.tolist(), "atom_names": [a.name for a in atoms]}


def prepare(source, work, name):
    from pdbfixer import PDBFixer

    random.seed(SEED)
    np.random.seed(SEED)
    path = source / f"{name}.pdb"
    assert fingerprint(path.read_bytes()) == PDB_HASH[name]
    raw = path.read_text()
    cpu = mm.Platform.getPlatformByName("CPU")
    protein = "\n".join(line for line in raw.splitlines() if line.startswith(("SEQRES", "ATOM  ", "TER ")))
    fix = PDBFixer(pdbfile=io.StringIO(protein + "\nEND\n"), platform=cpu)
    fix.findMissingResidues()
    missing = list(fix.missingResidues.values())
    assert missing == ([["LEU"]] if name == "3HTB" else []), missing
    fix.findMissingAtoms()
    fix.addMissingAtoms(seed=SEED)
    ff = app.ForceField(*FF)
    model = app.Modeller(fix.topology, fix.positions)
    variants = model.addHydrogens(ff, pH=7.0, platform=cpu)
    protein_atoms = list(model.topology.atoms())
    assert len(variants) == (164 if name == "3HTB" else 76)
    metadata = {"pdb": name, "pdb_sha256": PDB_HASH[name], "random_seed": SEED, "force_field": FF,
                "protein_residues": len(variants), "rebuilt_residues": missing,
                "hydrogen_assignment_pH": 7, "protein_atoms": len(protein_atoms),
                "histidines": {str(i + 1): v for i, v in enumerate(variants) if v and v.startswith("HI")},
                "solvent": "Explicit TIP3P, 1.0 nm padding, cubic, neutralized, no added salt",
                "nonbonded": "PME, 1.0 nm cutoff, Ewald error tolerance 0.0005",
                "constraints": "HBonds, rigid water", "HMR": False, "remove_COM_motion": False,
                "preparation_versions": {k: version(k) for k in ("OpenMM", "pdbfixer", "rdkit",
                                                                 "openff-toolkit", "openmmforcefields", "omsf-ambertools")}}
    if name == "3HTB":
        metadata["ligand"] = ligand(raw, model, ff)
    model.addSolvent(ff, model="tip3p", padding=1.0 * u.nanometer, neutralize=True)
    system = ff.createSystem(model.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * u.nanometer,
                             ewaldErrorTolerance=0.0005, constraints=app.HBonds, rigidWater=True,
                             removeCMMotion=False)
    assert not any(isinstance(f, (mm.CMMotionRemover, mm.MonteCarloBarostat)) for f in system.getForces())
    nb, = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    charge = sum(nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
                 for i in range(system.getNumParticles()))
    assert abs(charge) < 1e-5
    residues = Counter(r.name for r in model.topology.residues())
    box = np.array([v.value_in_unit(u.nanometer) for v in system.getDefaultPeriodicBoxVectors()])
    assert np.allclose(box, np.identity(3) * box[0, 0])
    xyz = np.array(model.positions.value_in_unit(u.nanometer))
    records = [(a.index, a.name, a.element.symbol, a.residue.name, int(a.residue.index) + 1)
               for a in model.topology.atoms() if a.index < len(protein_atoms) or a.residue.name == "JZ4"]
    xml = mm.XmlSerializer.serialize(system)
    metadata.update(particles=system.getNumParticles(), water=residues["HOH"], constraints_count=system.getNumConstraints(),
                    counterions={k: n for k, n in residues.items() if k in ("NA", "CL")},
                    box_nm=box.diagonal().tolist(), system_xml_sha256=fingerprint(xml.encode()),
                    initial_positions_sha256=fingerprint(xyz.tobytes()), total_charge_e=round(charge, 7))
    (work / f"{name}.xml").write_text(xml)
    np.save(work / f"{name}.npy", xyz)
    write(work / f"{name}_atoms.json", records)
    write(work / f"{name}_system.json", metadata)
    print(name, metadata, flush=True)


def read_system(work, name):
    meta = json.loads((work / f"{name}_system.json").read_text())
    xml = (work / f"{name}.xml").read_text()
    xyz = np.load(work / f"{name}.npy")
    assert fingerprint(xml.encode()) == meta["system_xml_sha256"]
    assert fingerprint(xyz.tobytes()) == meta["initial_positions_sha256"]
    return mm.XmlSerializer.deserialize(xml), xyz, meta


def context(system, integrator, precision, work):
    integrator.setConstraintTolerance(TOL)
    plat = mm.Platform.getPlatformByName("CUDA")
    ctx = mm.Context(system, integrator, plat, {"Precision": precision, "DeterministicForces": "true",
                                               "UseCpuPme": "false", "TempDirectory": str(work.resolve())})
    assert plat.getPropertyValue(ctx, "Precision") == precision
    return ctx


def nvt(seed):
    integ = mm.LangevinMiddleIntegrator(300 * u.kelvin, 1 / u.picosecond, DT * u.picoseconds)
    integ.setRandomNumberSeed(seed)
    return integ


def snapshot(ctx):
    state = ctx.getState(getPositions=True, getVelocities=True)
    return (state.getPositions(asNumpy=True).value_in_unit(u.nanometer),
            state.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond))


def energy(ctx):
    state = ctx.getState(getEnergy=True)
    pot, kin = (value.value_in_unit(KJ) for value in (state.getPotentialEnergy(), state.getKineticEnergy()))
    assert np.isfinite(pot + kin)
    return pot, kin, pot + kin


def pme(ctx, system):
    nb, = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    alpha, nx, ny, nz = nb.getPMEParametersInContext(ctx)
    return {"alpha_per_nm": float(alpha), "grid": [nx, ny, nz]}


def matched_starts(work, system, coords, repeats):
    states, equilibration = [], []
    for rep in range(repeats):
        seed = SEED + 100 * (rep + 1)
        integ = nvt(seed)
        ctx = context(system, integ, "mixed", work)
        if not rep:
            ctx.setPositions(coords)
            mm.LocalEnergyMinimizer.minimize(ctx, tolerance=10, maxIterations=1000)
            minimized = snapshot(ctx)[0]
        ctx.setPositions(minimized)
        ctx.setVelocitiesToTemperature(300 * u.kelvin, seed + 1)
        integ.step(20000)
        pot, kin, _ = energy(ctx)
        positions, velocities = snapshot(ctx)
        states.append((positions, velocities))
        np.savez(work / f"start_{rep+1}.npz", positions=positions, velocities=velocities)
        dof = 3 * system.getNumParticles() - system.getNumConstraints()
        equilibration.append({"rep": rep + 1, "thermostat_seed": seed, "velocity_seed": seed + 1,
                              "temperature_K": 2 * kin / (0.00831446261815324 * dof),
                              "potential_kJ_mol": pot,
                              "positions_sha256": fingerprint(positions.tobytes()),
                              "velocities_sha256": fingerprint(velocities.tobytes())})
        print("1UBQ NVT complete", rep + 1, equilibration[-1]["temperature_K"], flush=True)
        del ctx, integ
    return states, equilibration


def production(work, system, positions, velocities, mode, rep, steps, stride, writer):
    integ = mm.VerletIntegrator(DT * u.picoseconds)
    ctx = context(system, integ, mode, work)
    ctx.setPositions(positions)
    ctx.setVelocities(velocities)
    integ.step(500)
    energy(ctx)  # synchronize warm-up before restoring the common starting arrays
    ctx.setPositions(positions)
    ctx.setVelocities(velocities)
    ctx.setTime(0)
    ctx.setStepCount(0)
    x, v = snapshot(ctx)
    assert np.max(np.abs(x - positions)) < 1e-5 and np.max(np.abs(v - velocities)) < 1e-5
    info = {"rep": rep, "precision": mode, "PME": pme(ctx, system),
            "device": ctx.getPlatform().getPropertyValue(ctx, "DeviceName"),
            "max_storage_error_nm": float(np.abs(x - positions).max()),
            "max_storage_error_nm_ps": float(np.abs(v - velocities).max()),
            "input_x_sha256": fingerprint(positions.tobytes()), "input_v_sha256": fingerprint(velocities.tobytes())}
    samples = [(0, 0., *energy(ctx))]
    begin = time.perf_counter()
    for i in range(stride, steps + 1, stride):
        integ.step(stride)
        samples.append((i, i * DT, *energy(ctx)))
    elapsed = time.perf_counter() - begin
    assert ctx.getStepCount() == steps
    for row in samples:
        writer.writerow((rep, mode, *row))
    info.update(wall_s=elapsed, throughput_ns_day=(steps * DT / 1000) * 86400 / elapsed)
    print("1UBQ NVE complete", rep, mode, f"{elapsed:.2f} s", f"{info['throughput_ns_day']:.1f} ns/day", flush=True)
    return info


def pbc_run(work):
    """Integrate first. Then apply one common origin and ask OpenMM to wrap whole molecules."""
    system, xyz, meta = read_system(work, "3HTB")
    integ = nvt(SEED + 9)
    ctx = context(system, integ, "mixed", work)
    ctx.setPositions(xyz)
    mm.LocalEnergyMinimizer.minimize(ctx, tolerance=10, maxIterations=1000)
    ctx.setVelocitiesToTemperature(300 * u.kelvin, SEED + 10)
    frames, energies = [], []
    for i in range(51):
        if i:
            integ.step(500)
        frames.append(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer))
        energies.append(energy(ctx))
    frames = np.asarray(frames)
    prot = meta["protein_atoms"]
    size = prot + len(meta["ligand"]["atom_names"])
    box = np.array(meta["box_nm"])
    protein_center = frames[:, :prot].mean(axis=1)
    ligand_center = frames[:, prot:size].mean(axis=1)
    # Post-hoc imaging stress test. A fixed cell face bisects the observed ligand
    # center range, far from the protein center. No forces or dynamics are changed.
    gap = np.abs(protein_center.mean(0) - ligand_center.mean(0))
    axis = int(np.argmax(gap))
    origin = protein_center.mean(0) - box / 2
    origin[axis] = (ligand_center[:, axis].min() + ligand_center[:, axis].max()) / 2
    wrapped = []
    for frame in frames:
        ctx.setPositions(frame - origin)
        state = ctx.getState(getPositions=True, enforcePeriodicBox=True)
        wrapped.append(state.getPositions(asNumpy=True).value_in_unit(u.nanometer)[:size])
    wrapped = np.asarray(wrapped)
    shifts = (wrapped - (frames[:, :size] - origin)) / box
    assert np.max(np.abs(shifts - np.rint(shifts))) < 1e-6
    shifts = np.rint(shifts).astype(int)
    assert (shifts[:, :prot] == shifts[:, :1]).all()
    assert (shifts[:, prot:] == shifts[:, prot:prot+1]).all()
    delta = shifts[:, prot] - shifts[:, 0]
    assert len(np.unique(delta, axis=0)) > 1
    np.savez(work / "3HTB_frames.npz", original=frames[:, :size], wrapped=wrapped,
             reference=xyz[:size], box=box, origin=origin, relative_images=delta,
             time_ps=np.arange(51) * DT * 500, energies=np.asarray(energies))
    meta.update(steps=25000, duration_ps=25, sampling_ps=0.5, ensemble="NVT", precision="mixed",
                temperature_K=300, integrator="LangevinMiddle", friction_per_ps=1, dt_ps=DT,
                restraint="none", minimization_max_iterations=1000, minimization_tolerance_kJ_mol_nm=10,
                thermostat_seed=SEED + 9, velocity_seed=SEED + 10, PME=pme(ctx, system),
                origin_nm=origin.tolist(), wrapping_axis="xyz"[axis],
                relative_image_changes=int(np.any(np.diff(delta, axis=0) != 0, axis=1).sum()))
    print("3HTB trajectory and imaging complete", meta["relative_image_changes"], flush=True)
    return meta


def run_cuda(work, out):
    assert len(os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",")) == 1 and os.environ.get("CUDA_VISIBLE_DEVICES")
    assert version("OpenMM") == "8.4.0.post2"
    steps, stride, repeats = 50000, 100, 3
    modes = ["single", "mixed", "double"]
    system, coords, meta = read_system(work, "1UBQ")
    starts, equil = matched_starts(work, system, coords, repeats)
    meta.update(equilibration=equil, equilibration_ps=20, equilibration_precision="mixed",
                thermostat="LangevinMiddle at 300 K, 1/ps friction, 1 fs step", integrator="VerletIntegrator",
                steps=steps, dt_ps=DT, stride=stride, tolerance=TOL, deterministic_forces=True,
                system_minimization="mixed, 10 kJ/mol/nm, 1000 iterations maximum",
                NVE_warmup_steps_reset=500, runtime=version("OpenMM"), runtime_build=mm.version.full_version,
                clock="host monotonic with synchronous energies every 100 steps, excludes compilation, warmup and CSV",
                runs=[])
    with (out / "w4_openmm_nve_trace.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("rep", "precision", "step", "time_ps", "potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol"))
        for i, (x, v) in enumerate(starts):
            for mode in modes[i:] + modes[:i]:
                rec = production(work, system, x, v, mode, i + 1, steps, stride, writer)
                meta["runs"].append(rec)
                f.flush()
                write(work / "nve_metrics.json", meta)
    write(work / "pbc_run.json", pbc_run(work))


def save_starts(work, out, info):
    """Deposit round-trip decimal coordinates and velocities for each paired initial condition."""
    path = out / "w4_1ubq_matched_starts.csv"
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["rep", "particle", "x_nm", "y_nm", "z_nm", "vx_nm_ps", "vy_nm_ps", "vz_nm_ps"])
        for start in info["equilibration"]:
            rep = start["rep"]
            with np.load(work / f"start_{rep}.npz") as z:
                x, v = z["positions"], z["velocities"]
                assert x.shape == v.shape == (info["particles"], 3)
                assert fingerprint(x.tobytes()) == start["positions_sha256"]
                assert fingerprint(v.tobytes()) == start["velocities_sha256"]
                for i, (pos, vel) in enumerate(zip(x, v)):
                    writer.writerow([rep, i, *map(float, pos), *map(float, vel)])
    info["starts_csv_sha256"] = fingerprint(path.read_bytes())


def restore(source, out, work):
    """Recover the exact 1UBQ System and paired arrays without replaying stochastic equilibration."""
    meta = json.loads((out / "w4_md_precision_pbc_pme.json").read_text())["openmm_nve"]
    assert version("OpenMM") == meta["runtime"] and not meta["counterions"]
    assert not meta["HMR"] and not meta["remove_COM_motion"]
    path = source / "1UBQ.pdb"
    assert fingerprint(path.read_bytes()) == meta["pdb_sha256"]
    protein = "\n".join(line for line in path.read_text().splitlines() if line.startswith(("ATOM  ", "TER ")))
    pdb = app.PDBFile(io.StringIO(protein + "\nEND\n"))
    ff = app.ForceField(*meta["force_field"])
    model = app.Modeller(pdb.topology, pdb.positions)
    variants = [meta["histidines"].get(str(j + 1)) for j in range(meta["protein_residues"])]
    random.seed(meta["random_seed"])
    model.addHydrogens(ff, pH=meta["hydrogen_assignment_pH"], variants=variants,
                       platform=mm.Platform.getPlatformByName("CPU"))
    model.addSolvent(ff, model="tip3p", numAdded=meta["water"], neutralize=True)
    vectors = tuple(mm.Vec3(*v) for v in np.diag(meta["box_nm"])) * u.nanometer
    model.topology.setPeriodicBoxVectors(vectors)
    system = ff.createSystem(model.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * u.nanometer,
                             ewaldErrorTolerance=0.0005, constraints=app.HBonds, rigidWater=True,
                             removeCMMotion=False)
    xml = mm.XmlSerializer.serialize(system)
    assert fingerprint(xml.encode()) == meta["system_xml_sha256"]
    work.mkdir(parents=True, exist_ok=True)
    (work / "1UBQ.xml").write_text(xml)
    path = out / "w4_1ubq_matched_starts.csv"
    assert fingerprint(path.read_bytes()) == meta["starts_csv_sha256"]
    data = np.loadtxt(path, delimiter=",", skiprows=1, dtype="<f8")
    for rec in meta["equilibration"]:
        rep = rec["rep"]
        subset = data[data[:, 0] == rep]
        assert np.array_equal(subset[:, 1], np.arange(system.getNumParticles()))
        x, v = subset[:, 2:5], subset[:, 5:]
        assert fingerprint(x.tobytes()) == rec["positions_sha256"]
        assert fingerprint(v.tobytes()) == rec["velocities_sha256"]
        np.savez(work / f"start_{rep}.npz", positions=x, velocities=v)
    print("Restored exact 1UBQ System and all position and velocity arrays.")

def analyze(work, out):
    import mdtraj as md

    audit = runpy.run_path(str(Path(__file__).with_name("MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py")))
    data = np.load(work / "3HTB_frames.npz")
    atoms = json.loads((work / "3HTB_atoms.json").read_text())
    heavy = [i for i, name, e, r, j in atoms if e != "H" and r != "JZ4"]
    lig = [i for i, name, e, r, j in atoms if e != "H" and r == "JZ4"]
    ca = [k for k, i in enumerate(heavy) if atoms[i][1] == "CA" and atoms[i][4] <= 163]
    assert len(ca) == 163 and len(lig) == 10
    labels = np.array([atoms[i][3] + str(atoms[i][4]) for i in heavy])
    box = 10 * data["box"]
    ref = 10 * data["reference"]
    first = audit["distances"](ref[heavy], ref[lig], box)
    core_idx = np.flatnonzero(np.isin(labels, labels[first <= 4.5]))
    pocket = np.array(heavy)[core_idx]
    payload = {"pdb": "3HTB", "unit": "angstrom", "box_A": box.tolist(),
               "native_heavy_A": ref[heavy].round(7).tolist(), "native_JZ4_heavy_A": ref[lig].round(7).tolist(),
               "observed_CA_indices": ca, "protein_residue": labels.tolist(), "pocket_indices": core_idx.tolist(),
               "protein_atom_name": [atoms[i][1] for i in heavy], "JZ4_atom_name": [atoms[i][1] for i in lig],
               "control_translation_A": [-11.223681659183672, -3.0048479027538715, -12.40966796875],
               "control_selection": "Fixed using only crystal coordinates. Fibonacci sphere, 6144 directions, radii 9 to 24 A by 0.5. Direction 5314 at 17 A gives a single contact with the native pocket and no other protein residue at 4.5 A.",
               "frames": []}
    for t, frame, shift in zip(data["time_ps"], 10 * data["wrapped"], data["relative_images"]):
        payload["frames"].append({"time_ps": float(t), "relative_image": shift.tolist(),
                                  "CA": frame[np.array(heavy)[ca]].round(7).tolist(),
                                  "pocket": frame[pocket].round(7).tolist(), "ligand": frame[lig].round(7).tolist()})
    target = out / "w4_3htb_frames.json"
    target.write_text(json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n")
    replay = audit["pbc_metrics"](payload)
    # Verify directly against continuous unwrapped coordinates from the original dynamics.
    rmsds = [audit["fit_rmsd"](x[np.array(heavy)[ca]], x[lig], ref[np.array(heavy)[ca]], ref[lig])
             for x in 10 * data["original"]]
    errors = np.abs(np.array(rmsds) - [r["imaged_ligRMSD_A"] for r in replay["measurements"]])
    assert errors.max() < 1e-5
    # MDTraj periodic=True concerns pair distances. It is not a ligand RMSD keyword.
    n = len(data["wrapped"])
    tr = md.Trajectory(data["wrapped"], topology=None, unitcell_lengths=np.tile(data["box"], (n, 1)),
                       unitcell_angles=np.full((n, 3), 90.0))
    pairs = [(i, j) for i in pocket for j in lig]
    d = md.compute_distances(tr, pairs, periodic=True).reshape(n, len(pocket), len(lig)) * 10
    worst = 0.0
    for key in replay["native_contacts_A"]:
        minima = d[:, labels[core_idx] == key].min(axis=(1, 2))
        reference = [r["periodic_min_A"][key] for r in replay["measurements"]]
        worst = max(worst, float(np.abs(minima - reference).max()))
    assert worst < 1e-4
    replay["checks"] = {"mdtraj": version("mdtraj"), "periodic_max_abs_distance_error_A": worst,
                        "continuous_max_abs_RMSD_error_A": float(errors.max()),
                        "coordinate_subset_sha256": fingerprint(target.read_bytes())}
    with (out / "w4_3htb_pbc_trace.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        residues = list(replay["native_contacts_A"])
        w.writerow(["time_ps", "image_x", "image_y", "image_z", "raw_ligRMSD_A", "imaged_ligRMSD_A",
                    "continuous_ligRMSD_A", "potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol",
                    *[k + "_periodic_A" for k in residues], *[k + "_raw_A" for k in residues]])
        for r, e, rmsd in zip(replay.pop("measurements"), data["energies"], rmsds):
            w.writerow([r["time_ps"], *r["relative_image"], r["raw_ligRMSD_A"], r["imaged_ligRMSD_A"], rmsd, *e,
                        *[r["periodic_min_A"][k] for k in residues], *[r["raw_min_A"][k] for k in residues]])
    meta = json.loads((work / "pbc_run.json").read_text())
    meta["imaging"] = ("Observed NVT coordinates were replayed at a single post-hoc cell origin chosen to cross "
                       "the JZ4 centroid range along the axis of greatest protein-ligand center separation. "
                       "OpenMM enforcePeriodicBox=True wraps whole molecules. No force, restraint or coordinate "
                       "perturbation was applied during dynamics. This does not measure spontaneous unbinding.")
    nve = json.loads((work / "nve_metrics.json").read_text())
    save_starts(work, out, nve)
    write(out / "w4_md_precision_pbc_pme.json", {"openmm_nve": nve,
                                                "pbc": {"trajectory": meta, "analysis": replay}})
    print("PBC check", replay["max_raw_rmsd_A"], replay["max_imaged_rmsd_A"], replay["checks"])


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_subparsers(required=True, dest="mode")
    prep = modes.add_parser("prepare")
    prep.add_argument("source", type=Path)
    prep.add_argument("work", type=Path)
    prep.add_argument("--pdb", nargs="+", default=list(PDB_HASH), choices=list(PDB_HASH))
    recovery = modes.add_parser("restore")
    recovery.add_argument("source", type=Path)
    recovery.add_argument("out", type=Path)
    recovery.add_argument("work", type=Path)
    for option in ("run", "analyze"):
        q = modes.add_parser(option)
        q.add_argument("work", type=Path)
        q.add_argument("out", type=Path)
    a = p.parse_args()
    if a.mode == "prepare":
        a.work.mkdir(parents=True, exist_ok=True)
        for name in a.pdb:
            prepare(a.source, a.work, name)
    elif a.mode == "restore":
        restore(a.source, a.out, a.work)
    else:
        a.out.mkdir(parents=True, exist_ok=True)
        if a.mode == "run":
            run_cuda(a.work, a.out)
        else:
            analyze(a.work, a.out)


if __name__ == "__main__":
    main()

