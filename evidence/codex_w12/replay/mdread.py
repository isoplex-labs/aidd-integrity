"""Map the Amber/OpenFF graphs to the observed solute XTC and test raw vs whole-fragment images."""

import os, re, sys
from pathlib import Path as P
import numpy as np
from rdkit import Chem
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, minimize_vectors
from MDAnalysis.lib.mdamath import make_whole
import prolif as plf
from atommap import receptor_mol
from mdprep import read, dump, digest, run

TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic", "VdWContact"]


def capture_thermo(name, st, pilot):
    text = P(name + ".log").read_text()
    run(f"energy -f {name}.edr -o {name}_temp.xvg -xvg none -dp", "energy_" + name, "Temperature\n0\n")
    tv = np.loadtxt(name + "_temp.xvg")
    assert tv[0, 0] == 0 and np.isfinite(tv).all()
    if not pilot:
        assert len(tv) == 1101 and abs(tv[-1, 0] - 220) < 0.01
        assert ("-tunepme" if st == "A" else "-notunepme") in text
        assert "GPU" in text and ("on the GPU" in text or "on GPU" in text)
    settings = read("setup.json")["settings"]

    def param(k):
        return float(re.search(r"^\s*" + k + r"\s*=\s*(\S+)", text, re.M)[1])

    grid = [int(param("fourier-n" + i)) for i in "xyz"]
    start = [*grid, param("rcoulomb")]
    assert all(settings["fourier-n" + i] == grid[j] for j, i in enumerate("xyz"))
    pattern = r"(initial|final)\s+([\d.]+) nm\s+[\d.]+ nm\s+(\d+)\s+(\d+)\s+(\d+)\s+[\d.]+ nm"
    history = re.findall(pattern, text)
    options = re.findall(
        r"(optimal|timed with)\s+pme grid (\d+) (\d+) (\d+), coulomb cutoff ([\d.]+)", text, re.I
    )
    selected = [[*map(int, g), float(c)] for label, *g, c in options if label.lower() == "optimal"]
    if history:
        assert history[-1][0] == "final"
        finish = [*map(int, history[-1][2:]), float(history[-1][1])]
        assert [*map(int, history[0][2:]), float(history[0][1])] == start
        if selected:
            assert finish == selected[-1]
    elif selected:
        finish = selected[-1]
    else:
        assert "changed the cut-off and PME settings" not in text and not options
        finish = start[:]
    if st != "A" and not pilot:
        assert finish == start and not history
    # The number of log warnings and temperature are measured independently.
    warnings = {
        s: text.lower().count(s.lower())
        for s in ["LINCS WARNING", "can not be settled", "Fatal error", "constraint error"]
    }
    perf = float(re.search(r"Performance:\s+([\d.]+)", text)[1])
    first = float(re.search(r"Initial temperature:\s+([\d.]+) K", text)[1])
    evidence = [
        l.strip()
        for l in text.splitlines()
        if re.search(
            r"^\s*(?:rcoulomb\s*=|fourier-n[xyz]\s*=|Initial temperature:|Performance:|timed with pme grid|optimal pme grid|(?:initial|final)\s+[\d.]+ nm)",
            l,
            re.I,
        )
    ]
    return dict(
        initial_log_K=first,
        grid_thermo_log=evidence,
        t0_K=float(tv[0, 1]),
        at_2ps_K=float(tv[np.argmin(abs(tv[:, 0] - 2)), 1]),
        mean_production_K=float(tv[tv[:, 0] > 20, 1].mean()) if tv[-1, 0] > 20 else None,
        final_K=float(tv[-1, 1]),
        temperature=tv.tolist(),
        initial_grid_cutoff=start,
        final_grid_cutoff=finish,
        pme_trials=options,
        retained=finish == start,
        log_warnings=warnings,
        throughput_ns_day=perf,
        xtc_sha256=digest(name + ".xtc"),
        log_sha256=digest(name + ".log"),
        edr_sha256=digest(name + ".edr"),
    )


def shift(delta, box):
    return minimize_vectors(np.asarray([delta], dtype=np.float64), box)[0] - delta


def fit(a, b, x, y):
    ac = a.mean(0)
    bc = b.mean(0)
    u, _, v = np.linalg.svd((a - ac).T @ (b - bc))
    if np.linalg.det(u @ v) < 0:
        u[:, -1] *= -1
    rotation = u @ v
    rms = lambda u: float(np.sqrt((u * u).sum(1).mean()))
    return rms((a - ac) @ rotation - (b - bc)), rms((x - ac) @ rotation + bc - y)


def ids(m):
    return np.array([a.GetUnsignedProp("mapindex") for a in m.GetAtoms()])


def bondpairs(m):
    return {tuple(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()])) for b in m.GetBonds()}


def setup(root, ff, wet, name):
    r = mda.Universe("md.tpr")
    assert len(r.atoms) == wet["n_atoms"]
    n = ff["n_protein"]
    end = wet["n_solute"]
    u = mda.Merge(r.atoms[:end])
    del r
    u.load_new(name + ".xtc")
    assert [len(f) for f in u.atoms.fragments] == [n // 2, n // 2, end - n]
    p = receptor_mol(root / "work/receptor/protonated.pdb")
    l = Chem.MolFromMolFile("lig.sdf", removeHs=False)
    assert list(u.atoms.elements) == [a.GetSymbol() for m in [p, l] for a in m.GetAtoms()]
    assert Chem.GetFormalCharge(l) == ff["source_charge"]
    assert abs(sum(u.atoms[n:].charges) - ff["source_charge"]) < 1e-4
    edges = bondpairs(p) | {(a + n, b + n) for a, b in bondpairs(l)}
    actual = {tuple(sorted(map(int, e))) for e in u.bonds.indices}
    assert edges == actual, (len(edges), len(actual), list(actual ^ edges)[:4])
    return u, plf.Molecule(p), plf.Molecule.from_rdkit(l)


def main(path, st, name="md"):
    root = P.cwd()
    os.chdir(path)
    pilot = name != "md"
    ff, wet = read("ff.json"), read("wet.json")
    thermo = capture_thermo(name, st, pilot)
    u, prot, lig = setup(root, ff, wet, name)
    n = ff["n_protein"]
    frags = u.atoms.fragments
    backbone = np.isin(u.atoms.names, ["N", "CA", "C", "O"])
    elements = u.atoms.elements
    hprot = np.flatnonzero(elements[:n] != "H")
    hlig = np.flatnonzero(elements[n:] != "H") + n
    assert len(hlig) == ff["heavy"]
    ligres = next(iter(lig.residues.values()))
    lmap = ids(ligres) + n
    fp = plf.Fingerprint(interactions=TYPES)
    raw = u.atoms.positions
    d = distance_array(raw[hprot], raw[hlig], box=u.dimensions).min(1)
    resids = sorted(set(map(int, u.atoms.resindices[hprot[d <= 5.0]])))
    pocket = np.flatnonzero(np.isin(u.atoms.resindices, resids))
    core = pocket[backbone[pocket]]
    assert len(core) >= 3, ("empty starting pocket", ff["id"])
    active = {
        rid: ids(res)
        for rid, res in prot.residues.items()
        if int(u.atoms.resindices[ids(res)[0]]) in resids
    }
    assert len(active) == len(resids)
    core_ids = list(active)
    for rid, idx in active.items():
        assert len(set(u.atoms.resindices[idx])) == 1

    def measure(coords):
        for rid, sel in active.items():
            prot[rid].GetConformer().SetPositions(np.ascontiguousarray(coords[sel], dtype=float))
        ligres.GetConformer().SetPositions(np.ascontiguousarray(coords[lmap], dtype=float))
        f = fp.generate(lig, prot, residues=core_ids, metadata=True)
        bits = sorted(f"{rid}|{t}" for (_, rid), ix in f.items() for t in ix)
        brms, rms = fit(coords[core], ref[core], coords[hlig], ref[hlig])
        return dict(rmsd_A=rms, core_rmsd_A=brms, bits=bits, stable=bool(bits) and rms <= 4.0)

    raw_frames = []
    imaged_frames = []
    times = []
    boxes = []
    keep = np.concatenate([pocket, np.arange(n, wet["n_solute"])])
    results = []
    # MDAnalysis periodic distance selection plus whole-fragment nearest-image convention.
    near = u.select_atoms(
        "not element H and not resname LIG and around 5.0 (resname LIG and not element H)", periodic=True
    )
    assert sorted(set(map(int, near.resindices))) == resids
    for frame, ts in enumerate(u.trajectory):
        box = ts.dimensions.copy()
        raw = ts.positions.astype(np.float64, copy=True)
        im = np.concatenate([make_whole(fragment, inplace=False) for fragment in frags]).astype(
            np.float64
        )
        # Reassemble B against A, then translate the whole ligand relative to its starting pocket.
        delta = im[n // 2 : n].mean(0) - im[: n // 2].mean(0)
        im[n // 2 : n] += shift(delta, box)
        dr = im[hlig].mean(0) - im[core].mean(0)
        im[n:] += shift(dr, box)
        if frame == 0:
            ref = im.copy()
        raw_result = measure(raw)
        fixed = measure(im)
        # Verify the nearest image by an independent periodic pair distance on all ligand/core heavy atoms.
        r0 = distance_array(raw[hlig], raw[core], box=box)
        ri = distance_array(im[hlig], im[core])
        delta_min = abs(float(r0.min() - ri.min()))
        if ri.min() < 20:
            assert delta_min < 0.002
        info = dict(
            i=frame,
            t_ps=float(ts.time),
            production=ts.time > 20.001,
            raw=raw_result,
            imaged=fixed,
            false_zero=not raw_result["bits"] and bool(fixed["bits"]),
            false_unbinding=not raw_result["stable"] and fixed["stable"],
            max_ligand_reimage_A=float(np.linalg.norm(raw[hlig] - im[hlig], axis=1).max()),
            nearest_distance_error_A=delta_min,
        )
        if frame in {0, len(u.trajectory) // 2, len(u.trajectory) - 1}:
            # Exactly periodic-equivalent counterfactual, never included as an observed unbinding event.
            control = im.copy()
            control[n:] += ts.triclinic_dimensions[0]
            ctrl = measure(control)
            delta = control[hlig].mean(0) - control[core].mean(0)
            control[n:] += shift(delta, box)
            after = measure(control)
            assert after["bits"] == fixed["bits"] and abs(after["rmsd_A"] - fixed["rmsd_A"]) < 0.001
            info["translation_test"] = dict(raw=ctrl, repaired=after)
        results.append(info)
        raw_frames.append(raw[keep].astype("f4"))
        imaged_frames.append(im[keep].copy())
        boxes.append(box)
        times.append(float(ts.time))
    prod = [v for v in results if v["production"]]
    if not pilot:
        assert len(prod) == 100 and len(results) == 111

    def summary(kind):
        sub = [v[kind] for v in prod]
        if not sub:
            return {}
        occ = {
            str(r): sum(any(b.startswith(str(r) + "|") for b in v["bits"]) for v in sub) / len(sub)
            for r in core_ids
        }
        return dict(
            median_rmsd_A=float(np.median([v["rmsd_A"] for v in sub])),
            max_rmsd_A=max(v["rmsd_A"] for v in sub),
            occupancy=1 - sum(not v["bits"] for v in sub) / len(sub),
            residue_occupancy=occ,
            zero_frames=sum(not v["bits"] for v in sub),
            stable_frames=sum(v["stable"] for v in sub),
            survives=2 * sum(v["stable"] for v in sub) >= len(sub),
        )

    arrays = dict(
        raw=np.stack(raw_frames),
        imaged=np.stack(imaged_frames),
        times_ps=np.asarray(times),
        box=np.stack(boxes),
        indices=keep,
        backbone=np.flatnonzero(np.isin(keep, core)),
        heavy_ligand=np.flatnonzero(np.isin(keep, hlig)),
        atom_names=u.atoms.names[keep].astype(str),
        elements=u.atoms.elements[keep].astype(str),
        resindices=u.atoms.resindices[keep],
    )
    np.savez_compressed(name + "_pocket.npz", **arrays)
    v = dict(
        id=ff["id"],
        thermo=thermo,
        active_residues=list(map(str, core_ids)),
        frame_count=len(results),
        production_frames=len(prod),
        raw=summary("raw"),
        imaged=summary("imaged"),
        decision="raw" if st == "A" else "imaged",
        false_unbinding=sum(r["false_unbinding"] for r in prod),
        false_zero=sum(r["false_zero"] for r in prod),
        graph_matches_tpr=True,
        pocket_sha256=digest(name + "_pocket.npz"),
        frames=results,
    )
    dump(name + "_read.json", v)
    print(
        ff["id"],
        thermo["t0_K"],
        len(core_ids),
        v["imaged"].get("stable_frames"),
        v["false_unbinding"],
        flush=True,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
