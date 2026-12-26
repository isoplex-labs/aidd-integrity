"""Independent CPU checks of the XTC coordinates and assigned pre-constraint velocities.

Run after production, in the OpenFF environment with MDTraj.  The 3N kinetic
diagnostic is computed on unprojected velocities from gmx dump (printed
precision).  The measured t=0 value for all decisions comes from the EDR.
"""

from pathlib import Path as P
import os
import hashlib
import re
import subprocess
import mdtraj as md
import numpy as np
from mdprep import read, dump, digest

R = 0.00831446261815324
TYPES = ("system1", "LIG", "SOL", "NA", "CL")


def table(p):
    raw = [s for s in p.read_text().splitlines() if s.startswith("ATOM")]
    assert len(raw) == 16034
    res = np.array([int(x[22:26]) - 1 for x in raw])
    isheavy = np.array([x[76:78].strip() != "H" for x in raw])
    assert set(res) == set(range(1036)) and isheavy.sum() > 6000
    return res, np.flatnonzero(isheavy)


def kinetic(d, wet, setup, dest):
    path = d / "md.tpr"
    assert digest(path) == setup["md_tpr_sha256"]
    assert digest(d / "tpr_masses.json") == setup["mass_sha256"]
    # Only the velocity block is retained in memory. No run header is copied.
    report = subprocess.run(
        [os.environ["GMX"], "dump", "-s", str(path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=True,
    ).stdout
    n = wet["n_atoms"]
    block = report.split(f"\nv ({n}x3):\n".encode())[-1]
    assert block.startswith(b"   v[")
    indices, values = zip(*re.findall(rb"^\s*v\[\s*(\d+)\]=\{([^}]+)\}", block, re.M))
    assert len(indices) == n and all(int(k) == i for i, k in enumerate(indices))
    v = np.fromstring(b",".join(values), dtype="<f8", sep=",").reshape(n, 3)
    assert np.isfinite(v).all()
    norm = np.sum(v * v, axis=1)
    mass = read(d / "tpr_masses.json")
    start = 0
    parts = []
    counts = []
    for name, sites in zip(TYPES, mass, strict=True):
        count = wet["molecules"][name]
        counts.append(count)
        end = start + count * len(sites)
        parts.append(norm[start:end].reshape(count, len(sites)).sum(0))
        start = end
    assert start == n
    reduced = np.concatenate(parts).astype("<f8")
    np.save(dest, reduced, allow_pickle=False)
    m = np.concatenate(mass)
    kelvin = float(np.dot(m, reduced) / (3 * n * R))
    wh = float(np.dot(mass[2][1:], parts[2][1:]) / (6 * counts[2] * R))
    wo = float(mass[2][0] * parts[2][0] / (3 * counts[2] * R))
    return dict(
        tpr_sha256=setup["md_tpr_sha256"],
        mass_sha256=setup["mass_sha256"],
        velocity_sha256=hashlib.sha256(v.tobytes()).hexdigest(),
        sum_v2_sha256=digest(dest),
        unprojected_3N_K=kelvin,
        water_H_3N_K=wh,
        water_O_3N_K=wo,
        n_atoms=n,
    )


def trajectory(d, wet, observed, residues, heavy, name="md"):
    xtc = d / (name + ".xtc")
    assert digest(xtc) == observed["thermo"]["xtc_sha256"]
    npz = d / (name + "_pocket.npz")
    assert digest(npz) == observed["pocket_sha256"]
    with md.formats.XTCTrajectoryFile(str(xtc)) as fh:
        xyz, t, steps, box = fh.read()
    assert xyz.shape == (len(observed["frames"]), wet["n_solute"], 3)
    assert np.array_equal(steps, np.arange(len(t)) * 1000)
    with np.load(npz, allow_pickle=False) as p:
        assert np.array_equal(p["times_ps"], t)
        idx = p["indices"]
        raw = p["raw"].astype(float)
        fixed = p["imaged"].astype(float)
        lig = p["heavy_ligand"]
        core = p["backbone"]
        assert np.array_equal(10 * xyz[:, idx], raw)
        assert all(p["elements"][lig] != "H")
        assert idx[-1] + 1 == wet["n_solute"]
        assert np.array_equal(np.flatnonzero((idx >= len(residues)) & (p["elements"] != "H")), lig)
    tr = md.Trajectory(xyz, None, time=t)
    tr.unitcell_vectors = box
    # Per-frame periodic search over every protein heavy atom, independently
    # of the residue subset stored in the analysis bundle.
    neighbors = md.compute_neighbors(
        tr, 0.5, query_indices=idx[lig], haystack_indices=heavy, periodic=True
    )
    chosen = np.unique(residues[neighbors[0]])
    selected = np.flatnonzero(np.isin(residues, chosen))
    assert np.array_equal(selected, idx[idx < len(residues)])
    test_pairs = np.array(np.meshgrid(lig, core, indexing="ij")).reshape(2, -1).T
    nearest = 10 * md.compute_distances(tr, idx[test_pairs], periodic=True).min(1)
    imaged = np.array(
        [np.linalg.norm(frame[lig, None, :] - frame[None, core, :], axis=2).min() for frame in fixed]
    )
    err = abs(imaged - nearest)
    assert np.max(err) < 0.002
    cells = (fixed - raw) @ np.linalg.inv(10 * box.astype(float))
    reconstruction = np.rint(cells) @ (10 * box.astype(float))
    lattice = float(np.max(np.abs(fixed - raw - reconstruction)))
    assert lattice < 0.001
    return dict(
        xtc_sha256=observed["thermo"]["xtc_sha256"],
        pocket_sha256=observed["pocket_sha256"],
        n_frames=len(t),
        solute_atoms=xyz.shape[1],
        selected_atom_count=len(idx),
        pocket_resindices=chosen.tolist(),
        n_pairs=len(test_pairs),
        exact_raw_extraction=True,
        max_nearest_backbone_error_A=float(err.max()),
        max_lattice_error_A=lattice,
        frame_minima_A=nearest.tolist(),
        n_residues_within_5A=[int(len(np.unique(residues[v]))) for v in neighbors],
    )


def main():
    assert (
        os.environ.get("CUDA_VISIBLE_DEVICES", "") == ""
        and os.environ.get("GMX_DISABLE_GPU_DETECTION") == "1"
    )
    res, heavy = table(P("work/receptor/protonated.pdb"))
    result = dict(
        mdtraj=md.__version__,
        R_kJ_per_mol_K=R,
        velocity_group_order=TYPES,
        description="Sums of squared gmx dump velocities by atom in each molecule type, in (nm/ps)^2. No constraint projection. EDR is authoritative for t=0. XTC time and frame indices, raw extraction and initial 5 A pocket verified with MDTraj.",
        runs={},
    )
    for file in sorted(P("out").glob("w12_s5_*.json")):
        data = read(file)
        job = data["job"]
        cases = {}
        for r in data["rows"]:
            k = r["id"]
            d = P("work/s5") / job / k
            dest = P("work/verification") / job / (k + ".npy")
            dest.parent.mkdir(exist_ok=True, parents=True)
            kin = kinetic(d, r["wet"], r["setup"], dest)
            geo = trajectory(d, r["wet"], r["trajectory"], res, heavy)
            cases[k] = dict(velocities=kin, trajectory=geo)
            print(job, k, "unprojected", round(kin["unprojected_3N_K"], 4), geo["n_frames"], flush=True)
        result["runs"][job] = cases
    assert sorted(result["runs"]) == ["A", "A_on_B", "B", "C", "C_on_B"]
    dump("out/w12_trajectory_audit.json", result)


if __name__ == "__main__":
    main()
