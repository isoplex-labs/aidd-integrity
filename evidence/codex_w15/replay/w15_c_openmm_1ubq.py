#!/usr/bin/env python3
"""W15-C1: Cross-architecture OpenMM 1UBQ matched-start NVE precision & throughput audit."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import time
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit as u

PDB_HASH = "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161"
FF = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
SEED = 73491
KJ = u.kilojoules_per_mole
DT = 0.001  # ps
TOL = 1e-6


def fingerprint(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def energy(ctx):
    st = ctx.getState(getEnergy=True)
    p = st.getPotentialEnergy().value_in_unit(KJ)
    k = st.getKineticEnergy().value_in_unit(KJ)
    return float(p), float(k), float(p + k)


def snapshot(ctx):
    st = ctx.getState(getPositions=True, getVelocities=True)
    return (
        st.getPositions(asNumpy=True).value_in_unit(u.nanometer),
        st.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond),
    )


def build_1ubq_system(pdb_path: Path, meta: dict):
    import random

    raw = pdb_path.read_text()
    assert fingerprint(pdb_path.read_bytes()) == meta["pdb_sha256"], "1UBQ.pdb SHA mismatch"
    protein = "\n".join(line for line in raw.splitlines() if line.startswith(("ATOM  ", "TER ")))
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
    system = ff.createSystem(
        model.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * u.nanometer,
        ewaldErrorTolerance=0.0005,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=False,
    )
    xml = mm.XmlSerializer.serialize(system)
    assert fingerprint(xml.encode()) == meta["system_xml_sha256"], (
        f"system XML SHA mismatch: {fingerprint(xml.encode())[:12]} != {meta['system_xml_sha256'][:12]}"
    )
    return system


def slope_stats(samples):
    t_ns = np.array([r[1] / 1000.0 for r in samples], dtype=np.float64)
    tot = np.array([r[4] for r in samples], dtype=np.float64)
    slope = float(np.polyfit(t_ns, tot, 1)[0])
    fit = slope * t_ns + float(np.polyfit(t_ns, tot, 1)[1])
    return dict(
        slope_kJ_mol_ns=slope,
        rms_about_mean_kJ_mol=float(np.std(tot)),
        rms_detrended_kJ_mol=float(np.std(tot - fit)),
        e0_kJ_mol=float(tot[0]),
        e_end_kJ_mol=float(tot[-1]),
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--pdb", type=Path, required=True)
    ap.add_argument("--meta-json", type=Path, required=True)
    ap.add_argument("--starts-gz", type=Path, required=True)
    ap.add_argument("--steps-single", type=int, default=50000)
    ap.add_argument("--steps-mixed", type=int, default=50000)
    ap.add_argument("--steps-double", type=int, default=10000)
    ap.add_argument("--stride", type=int, default=100)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--trace-csv", type=Path, required=True)
    args = ap.parse_args()

    meta = json.loads(args.meta_json.read_text())
    system = build_1ubq_system(args.pdb, meta)
    n_particles = system.getNumParticles()
    with gzip.open(args.starts_gz, "rt") as f:
        data = np.loadtxt(f, delimiter=",", skiprows=1, dtype="<f8")

    starts = {}
    for rep in range(1, args.reps + 1):
        sub = data[data[:, 0] == rep]
        assert len(sub) == n_particles, (rep, len(sub), n_particles)
        assert np.array_equal(sub[:, 1], np.arange(n_particles))
        x, v = sub[:, 2:5].copy(), sub[:, 5:].copy()
        eq = next(e for e in meta["equilibration"] if e["rep"] == rep)
        assert fingerprint(x.tobytes()) == eq["positions_sha256"]
        assert fingerprint(v.tobytes()) == eq["velocities_sha256"]
        starts[rep] = (x, v)

    step_map = {"single": args.steps_single, "mixed": args.steps_mixed, "double": args.steps_double}
    plat = mm.Platform.getPlatformByName("CUDA")
    res = dict(
        arch=args.arch,
        label=args.label or args.arch,
        created_utc=datetime.now(timezone.utc).isoformat(),
        openmm=version("OpenMM"),
        openmm_build=mm.version.full_version,
        n_particles=int(n_particles),
        n_constraints=int(system.getNumConstraints()),
        dt_ps=DT,
        stride=args.stride,
        tolerance=TOL,
        deterministic_forces=True,
        runs=[],
    )
    args.trace_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.trace_csv.open("w", newline="") as cf:
        w = csv.writer(cf)
        w.writerow(("arch", "rep", "precision", "step", "time_ps", "potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol"))
        for mode in ("single", "mixed", "double"):
            steps = step_map[mode]
            for rep in range(1, args.reps + 1):
                pos, vel = starts[rep]
                integ = mm.VerletIntegrator(DT * u.picoseconds)
                integ.setConstraintTolerance(TOL)
                props = {"Precision": mode, "DeterministicForces": "true", "DeviceIndex": "0"}
                ctx = mm.Context(system, integ, plat, props)
                ctx.setPositions(pos)
                ctx.setVelocities(vel)
                integ.step(500)
                energy(ctx)
                ctx.setPositions(pos)
                ctx.setVelocities(vel)
                ctx.setTime(0)
                ctx.setStepCount(0)
                x, v = snapshot(ctx)
                assert np.max(np.abs(x - pos)) < 1e-5 and np.max(np.abs(v - vel)) < 1e-5
                dev = plat.getPropertyValue(ctx, "DeviceName")
                samples = [(0, 0.0, *energy(ctx))]
                t0 = time.perf_counter()
                for i in range(args.stride, steps + 1, args.stride):
                    integ.step(args.stride)
                    samples.append((i, i * DT, *energy(ctx)))
                elapsed = time.perf_counter() - t0
                for row in samples:
                    w.writerow((args.arch, rep, mode, *row))
                tp = (steps * DT / 1000.0) * 86400.0 / elapsed
                st = slope_stats(samples)
                rec = dict(
                    rep=rep,
                    precision=mode,
                    steps=steps,
                    duration_ps=steps * DT,
                    device=dev,
                    input_x_sha256=fingerprint(pos.tobytes()),
                    input_v_sha256=fingerprint(vel.tobytes()),
                    wall_s=elapsed,
                    throughput_ns_day=tp,
                    **st,
                )
                res["runs"].append(rec)
                print(
                    f"[openmm {dev}] {mode} rep={rep} steps={steps} "
                    f"slope={st['slope_kJ_mol_ns']:+.2f} kJ/mol/ns rms_dt={st['rms_detrended_kJ_mol']:.3f} "
                    f"speed={tp:.1f} ns/day ({elapsed:.1f}s)",
                    flush=True,
                )
                del ctx, integ

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2) + "\n")


if __name__ == "__main__":
    main()
