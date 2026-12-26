"""Embargoed. Reconstruct public FDA poses, audit ligand formats and replay 3HTB.

Input directories are the frozen chemistry workspace and the 3HTB OpenMM
workspace. No trajectory integration or rescoring is needed for the replay.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import multiprocessing as mp
import os
import platform
import re
import subprocess
import sys
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib.metadata import version
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

SEED = 12011
TYPES = ("Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic", "VdWContact")
PANEL_HASH = "9f6e40ad5ec0588e02a3b6d5ae10dc872c3901e6efeaadae3e336463cea6fe47"
PDB_HASH = "69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7"
SEAMS_HASH = "059ee067da804e9bc50b31fe8c1fa8bed8333f7bf74ad08d089eb073b3222841"
RECEPTOR_HASH = "35be78b0fc187694203c8640edc745676a8d3d9e7cdf2b7bfc5cdca46de0da7d"
CENTER = [22.7142, -25.2627, -3.283]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(f):
    return sha(f.read_bytes())


def write(path, record):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(record, allow_nan=False, separators=(",", ":")) + "\n")
    tmp.replace(path)


def sources(w2):
    panel = w2 / "w2_panel.csv"
    seams = w2 / "w2_chem_seams_50drugs.json"
    assert digest(panel) == PANEL_HASH and digest(seams) == SEAMS_HASH
    assert digest(w2 / "3HTB.pdb") == PDB_HASH
    rows = [r for r in csv.DictReader(panel.open()) if r["cohort"] == "FDA"]
    data = json.loads(seams.read_text())["drugs"]
    assert len(data) == len(rows) == 50
    assert [(d["name"], d["smiles"]) for d in data] == [(r["name"], r["smiles"]) for r in rows]
    return data


def dock_one(job):
    from vina import Vina

    w2, out, row = job
    cid = str(row["cid"])
    src = w2 / "compounds" / cid / "input.pdbqt"
    assert digest(src) == row["meeko"]["sha256"]
    rec = w2 / "replay" / "data" / "receptor.pdbqt"
    assert digest(rec) == RECEPTOR_HASH
    meta = out / (cid + ".json")
    dest = out / (cid + ".pdbqt")
    if meta.is_file():
        record = json.loads(meta.read_text())
        if "pose_sha256" in record:
            assert digest(dest) == record["pose_sha256"]
        return record
    record = dict(name=row["name"], cid=row["cid"], input_sha256=digest(src))
    v = Vina(sf_name="vina", cpu=1, seed=SEED, verbosity=0)
    v.set_receptor(str(rec))
    try:
        v.set_ligand_from_string(src.read_text())
    except TypeError as ex:
        if "Atom type B is not a valid AutoDock type" not in str(ex):
            raise
        record["rejection"] = "Vina unsupported atom type B"
    else:
        v.compute_vina_maps(center=CENTER, box_size=[20] * 3, spacing=0.375)
        v.dock(exhaustiveness=4, n_poses=5)
        pose = v.poses(n_poses=1)
        assert pose.startswith("MODEL")
        dest.write_text(pose)
        record.update(pose_sha256=digest(dest), score_kcal_mol=float(v.energies(n_poses=1)[0, 0]))
    write(meta, record)
    return record


def dock(args, rows):
    dst = args.work / "poses"
    dst.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        fs = [
            pool.submit(dock_one, (args.w2, dst, r))
            for r in sorted(rows, key=lambda r: -r["meeko"]["branches"])
        ]
        for f in as_completed(fs):
            print(f.result(), flush=True)


def set_xyz(template, xyz):
    out = Chem.Mol(template)
    c = Chem.Conformer(out.GetNumAtoms())
    c.SetPositions(np.ascontiguousarray(xyz, dtype=float))
    out.RemoveAllConformers()
    out.AddConformer(c)
    return out


def ligand_name(m):
    x = Chem.Mol(m)
    for a in x.GetAtoms():
        a.SetMonomerInfo(None)
    return x


def crystal(w2):
    lines = (w2 / "3HTB.pdb").read_text().splitlines()
    het = [x for x in lines if x.startswith("HETATM") and x[17:20] == "JZ4"]
    ids = {int(x[6:11]) for x in het}
    con = [x for x in lines if x.startswith("CONECT") and int(x[6:11]) in ids]
    raw = Chem.MolFromPDBBlock("\n".join(het + con + ["END", ""]), proximityBonding=False)
    tmpl = Chem.MolFromSmiles("CCCc1ccccc1O")
    mol = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(tmpl)
    return ligand_name(Chem.AddHs(mol, addCoords=True))


def build_templates(atoms, j, ligand):
    import MDAnalysis as mda
    import openmm as mm
    import openmm.app as app
    import openmm.unit as unit

    t = app.Topology()
    chains = t.addChain("A"), t.addChain("B")
    at = []
    previous = None
    for i, name, e, r, k in atoms:
        if previous != k:
            residue = t.addResidue(r, chains[int(r == "JZ4")], str(k))
            previous = k
        assert i == len(at)
        at.append(t.addAtom(name, app.Element.getBySymbol(e), residue))
    t.createStandardBonds()
    for b in ligand.GetBonds():
        t.addBond(at[2633 + b.GetBeginAtomIdx()], at[2633 + b.GetEndAtomIdx()])
    t.setUnitCellDimensions(mm.Vec3(*j["box"]) * unit.nanometer)
    dims = np.array([*j["box"] * 10, 90, 90, 90])
    u = mda.Universe(
        t, j["reference"][None, :, :] * 10, format=mda.coordinates.memory.MemoryReader, dimensions=dims
    )
    assert [len(x) for x in u.atoms.fragments] == [2633, 22]
    prot = u.atoms[:2633].convert_to("RDKIT")
    assert prot.GetNumAtoms() == 2633 and Chem.GetFormalCharge(prot) == 6
    assert all(a.GetPDBResidueInfo().GetName().strip() == atoms[a.GetIdx()][1] for a in prot.GetAtoms())
    prot = set_xyz(prot, j["reference"][:2633] * 10)
    return t, prot, dims


def prepare(args):
    from scipy.spatial.distance import cdist

    f = args.md / "3HTB_frames.npz"
    a = args.md / "3HTB_atoms.json"
    log = args.md / "pbc_run.json"
    desc = json.loads(log.read_text())
    assert desc["pdb_sha256"] == PDB_HASH and desc["protein_atoms"] == 2633
    assert digest(args.md / "3HTB.xml") == desc["system_xml_sha256"]
    j = dict(np.load(f, allow_pickle=False))
    atoms = json.loads(a.read_text())
    assert len(atoms) == 2655 and j["wrapped"].shape == (51, 2655, 3)
    ligand = crystal(args.w2)
    assert np.max(abs(ligand.GetConformer().GetPositions() - j["reference"][2633:] * 10)) < 1e-5
    t, prot, dims = build_templates(atoms, j, ligand)
    pdb = args.w2 / "replay" / "data" / "receptor.pdb"
    lines = [x for x in pdb.read_text().splitlines() if x.startswith("ATOM")]
    p2 = np.array([[float(x[30 + 8 * i : 38 + 8 * i]) for i in range(3)] for x in lines])
    delta = cdist(p2, j["reference"][:2633] * 10)
    assert len(lines) == 1300 and len(np.unique(delta.argmin(axis=1))) == 1300
    assert delta.min(axis=1).max() < 1e-5
    archived = args.md.parent / "results" / "w4_3htb_frames.json"
    public = json.loads(archived.read_text())
    ca = [i for i, n, e, r, k in atoms if n == "CA" and k <= 163]
    lig = [i for i, n, e, r, k in atoms if r == "JZ4" and e != "H"]
    check = []
    assert np.allclose(j["box"] * 10, public["box_A"])
    for i, s in enumerate(public["frames"]):
        assert np.array_equal(s["relative_image"], j["relative_images"][i])
        assert s["time_ps"] == j["time_ps"][i]
        for name, indices in [("CA", ca), ("ligand", lig)]:
            check.append(float(np.max(abs(j["wrapped"][i, indices] * 10 - s[name]))))
    assert len(check) == 102 and max(check) < 1e-5
    meta = dict(
        md_sha256={v.name: digest(v) for v in [a, f, log, archived, args.md / "3HTB.xml"]},
        crystal_pdb_sha256=PDB_HASH,
        receptor_pdb_sha256=digest(pdb),
        matched_receptor_heavy_atoms=len(lines),
        max_receptor_deviation_A=float(delta.min(1).max()),
        max_published_frame_deviation_A=max(check),
        n_bonds=t.getNumBonds(),
        solute_particles=len(atoms),
        solvent_system_particles=desc["particles"],
        protein_charge=Chem.GetFormalCharge(prot),
        protein_aromatic_atoms=sum(a.GetIsAromatic() for a in prot.GetAtoms()),
        n_frames=len(j["time_ps"]),
        box_A=dims[:3].tolist(),
        imaging_origin_A=(j["origin"] * 10).tolist(),
        public_comparison="163 observed CA and 10 ligand heavy atoms per frame",
    )
    return t, j, atoms, prot, ligand, meta


def fingerprint(lig, prot, implicit=False):
    import prolif as plf

    fp = plf.Fingerprint(list(TYPES), implicit_hydrogens=implicit)
    x = fp.generate(plf.Molecule.from_rdkit(ligand_name(lig)), prot, metadata=True)
    bits = set()
    for (_, res), details in x.items():
        for kind in details:
            key = kind.removeprefix("Implicit")
            assert key in TYPES
            bits.add(str(res) + "|" + key)
    return sorted(bits)


def rms(u, reference):
    from MDAnalysis.analysis.rms import RMSD

    # Group RMSD superposes its mobile coordinates. Isolate this write from
    # both the all-heavy fit and the interaction calculation.
    mobile = u.copy()
    initial = mobile.trajectory.coordinate_array.copy()
    analysis = RMSD(
        mobile,
        reference,
        select="protein and name CA",
        groupselections=["resname JZ4 and not name H*", "protein and not name H*"],
        ref_frame=0,
    ).run()
    diff = np.max(abs(mobile.trajectory.coordinate_array - initial), axis=(1, 2))
    total = RMSD(u, reference, select="not name H*", ref_frame=0).run()
    assert np.array_equal(initial, u.trajectory.coordinate_array)
    return np.column_stack([analysis.results.rmsd[:, 2:], total.results.rmsd[:, 2], diff])


def trajectory(args, fixed):
    import MDAnalysis as mda
    import MDAnalysis.transformations as tr
    import prolif as plf

    t, j, atoms, protein, ligand, meta = fixed
    dims = np.array([*j["box"] * 10, 90, 90, 90])

    def universe(key):
        return mda.Universe(
            t, j[key].copy() * 10, format=mda.coordinates.memory.MemoryReader, dt=0.5, dimensions=dims.copy()
        )

    native = universe("original")
    baseline = []
    result = {}
    for mode in ("original", "zero_origin_fragments", "wrapped", "unwrap_center", "unwrap_center_reimage"):
        u = universe("original" if mode in ("original", "zero_origin_fragments") else "wrapped")
        if mode == "zero_origin_fragments":
            # Retain the unshifted OpenMM origin. Use the center of geometry
            # of each connected component as the wrapping reference.
            for ts in u.trajectory:
                u.atoms.wrap(compound="fragments", center="cog", inplace=True)
        if "center" in mode:
            p, l = u.atoms[:2633], u.atoms[2633:]
            ops = [tr.unwrap(u.atoms), tr.center_in_box(p, center="geometry", wrap=False)]
            if "reimage" in mode:
                ops.append(tr.wrap(l, compound="fragments"))
            u.trajectory.add_transformations(*ops)
        values = rms(u, native)
        assert np.isfinite(values).all()
        entries = []
        for i, ts in enumerate(u.trajectory):
            xyz = ts.positions.astype(float)
            protein_xyz, ligand_xyz = xyz[:2633], xyz[2633:]
            p = plf.Molecule.from_rdkit(set_xyz(protein, protein_xyz))
            bits = fingerprint(set_xyz(ligand, ligand_xyz), p)
            if mode == "original":
                baseline.append(bits)
            shift = xyz - j["original"][i] * 10
            offset = shift[2633:].mean(0) - shift[:2633].mean(0)
            im = np.rint(offset / dims[:3]).astype(int)
            aligned = shift - shift[:2633].mean(0)
            aligned[2633:] -= im * dims[:3]
            assert np.max(abs(aligned)) < 1e-4
            if mode in ("original", "unwrap_center_reimage"):
                assert not im.any()
            if mode in ("wrapped", "unwrap_center"):
                assert np.array_equal(im, j["relative_images"][i])
            entries.append(
                dict(
                    time_ps=float(j["time_ps"][i]),
                    bits=bits,
                    relative_image=im.tolist(),
                    n_bits=len(bits),
                    max_imaging_residual_A=float(np.max(abs(aligned))),
                    ca_rmsd_A=float(values[i, 0]),
                    ligand_heavy_after_ca_fit_A=float(values[i, 1]),
                    protein_heavy_after_ca_fit_A=float(values[i, 2]),
                    all_heavy_rmsd_A=float(values[i, 3]),
                    rmsd_mobile_copy_max_coordinate_change_A=float(values[i, 4]),
                    missing=sorted(set(baseline[i]) - set(bits)),
                    gained=sorted(set(bits) - set(baseline[i])),
                )
            )
        count = Counter(bit for e in entries for bit in e["bits"])
        result[mode] = dict(
            frames=entries,
            zero_bit_frames=sum(not x["bits"] for x in entries),
            lost_all_vs_original=sum(
                bool(b) and not x["bits"] for b, x in zip(baseline, entries, strict=True)
            ),
            changed_frames=sum(x["bits"] != b for x, b in zip(entries, baseline, strict=True)),
            occupancy_by_bit={k: dict(frames=v, fraction=v / len(entries)) for k, v in sorted(count.items())},
            frames_by_type={
                k: sum(any(bit.endswith("|" + k) for bit in e["bits"]) for e in entries) for k in TYPES
            },
            max_rmsd_A={
                k: max(e[k] for e in entries)
                for k in [
                    "ca_rmsd_A",
                    "ligand_heavy_after_ca_fit_A",
                    "protein_heavy_after_ca_fit_A",
                    "all_heavy_rmsd_A",
                ]
            },
        )
        print(
            mode, result[mode]["zero_bit_frames"], result[mode]["changed_frames"], result[mode]["max_rmsd_A"]
        )
    return result


def topology_tpr(work, md, top, atoms):
    """A topology-only TPR. No integration or force evaluation."""
    import openmm as mm
    from openmm import unit

    system = mm.XmlSerializer.deserialize((md / "3HTB.xml").read_text())
    (nb,) = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    types = {}
    parameters = []
    for i, name, e, res, rnum in atoms:
        q, s, eps = nb.getParticleParameters(i)
        mass = system.getParticleMass(i).value_in_unit(unit.dalton)
        q = q.value_in_unit(unit.elementary_charge)
        s = s.value_in_unit(unit.nanometer)
        eps = eps.value_in_unit(unit.kilojoules_per_mole)
        atom = (Chem.GetPeriodicTable().GetAtomicNumber(e), mass, s, eps)
        tag = types.setdefault(atom, "T" + str(len(types) + 1))
        parameters.append((tag, mass, q))
    lines = ["[ defaults ]", "1 2 no 1.0 1.0", "[ atomtypes ]"]
    for (z, m, s, eps), tag in types.items():
        lines.append(f"{tag} {z} {m:.9f} 0.0 A {s:.12g} {eps:.12g}")
    for begin, end, key in [(0, 2633, "protein"), (2633, 2655, "ligand")]:
        lines.extend(["[ moleculetype ]", f"{key} 3", "[ atoms ]"])
        for i, name, e, res, rnum in atoms[begin:end]:
            tag, m, q = parameters[i]
            lines.append(f"{i - begin + 1} {tag} {rnum} {res} {name} {i - begin + 1} {q:.12g} {m:.9f}")
        lines.append("[ bonds ]")
        for a, b in top.bonds():
            if begin <= a.index < end:
                assert begin <= b.index < end
                lines.append(f"{a.index - begin + 1} {b.index - begin + 1} 5")
    lines.extend(["[ system ]", "3HTB solute reader fixture", "[ molecules ]", "protein 1", "ligand 1"])
    (work / "solute.top").write_text("\n".join(lines) + "\n")
    (work / "solute.mdp").write_text(
        "integrator = md\nnsteps = 0\ncutoff-scheme = Verlet\n"
        f"gen-seed = {SEED}\nld-seed = {SEED}\n"
        "rlist = 1.0\ncoulombtype = Cut-off\nrcoulomb = 1.0\nrvdw = 1.0\npbc = xyz\n"
    )
    cmd = ["gmx", "grompp", "-f", "solute.mdp", "-p", "solute.top", "-c", "solute.gro", "-o", "solute.tpr"]
    p = subprocess.run(
        cmd,
        cwd=work,
        capture_output=True,
        text=True,
        check=False,
        env=dict(os.environ, GMX_DISABLE_GPU_DETECTION="1", GMX_MAXBACKUP="-1"),
    )
    if p.returncode:
        print(p.stderr[-2200:])
        raise ValueError("grompp topology fixture failed")
    ver = subprocess.check_output(["gmx", "--version"], text=True, stderr=subprocess.STDOUT)
    gmx = re.search(r"GROMACS version:\s+(\S+)", ver).group(1)
    return dict(
        gromacs=gmx,
        grompp_exit=p.returncode,
        nsteps=0,
        scope="Solute topology only. OpenMM masses, charges and LJ. Connectivity-only type 5 bonds.",
        gro_sha256=digest(work / "solute.gro"),
        top_sha256=digest(work / "solute.top"),
        mdp_sha256=digest(work / "solute.mdp"),
        tpr_sha256=digest(work / "solute.tpr"),
    ), parameters


def warning_type(s):
    s = str(s).lower()
    for key, label in (
        ("element", "element"),
        ("missing", "missing attribute"),
        ("guessed", "guess"),
        ("no coordinate", "no coordinates"),
        ("bond", "bonds"),
        ("hydrogen", "hydrogen"),
        ("resid", "residue"),
        ("deprecat", "deprecation"),
        ("namedstream", "stream"),
    ):
        if key in s:
            return label
    return "other"


def topology_checks(args, fixed):
    import MDAnalysis as mda
    import openmm.app as app
    import openmm.unit as unit
    import prolif as plf
    from MDAnalysis.exceptions import NoDataError

    t, j, atoms, protein, ligand, meta = fixed
    folder = args.work / "topology"
    folder.mkdir(exist_ok=True)
    pdb = folder / "solute.pdb"
    bare = folder / "no_elements.pdb"
    stream = io.StringIO()
    app.PDBFile.writeFile(t, j["reference"] * unit.nanometer, stream, keepIds=True)
    lines = stream.getvalue().splitlines()
    lines = [x for x in lines if not x.startswith("REMARK")]
    pdb.write_text("\n".join(lines) + "\n")
    bare.write_text(
        "\n".join(x[:76] + "  " + x[78:] if x.startswith(("ATOM", "HETATM")) else x for x in lines) + "\n"
    )
    u = mda.Universe(str(pdb))
    u.atoms.write(str(folder / "solute.gro"), reindex=True)
    tpr, params = topology_tpr(folder, args.md, t, atoms)
    ref = j["reference"] * 10
    truth = np.array([a[2].upper() for a in atoms])
    true_names = np.array([a[1] for a in atoms])
    mass = np.array([m for tag, m, q in params])
    q = np.array([q for tag, m, q in params])
    load = {
        "openmm_topology": lambda: mda.Universe(t),
        "openmm_pdbfile": lambda: mda.Universe(app.PDBFile(str(pdb))),
        "pdb": lambda: mda.Universe(str(pdb)),
        "pdb_blank_elements": lambda: mda.Universe(str(bare)),
        "gro": lambda: mda.Universe(str(folder / "solute.gro")),
        "gro_native": lambda: mda.Universe(str(folder / "solute.gro"), convert_units=False),
        "tpr_only": lambda: mda.Universe(str(folder / "solute.tpr")),
        "tpr_gro": lambda: mda.Universe(str(folder / "solute.tpr"), str(folder / "solute.gro")),
    }
    out = {"grompp": tpr, "readers": {}}
    for label, call in load.items():
        r = out["readers"][label] = {}
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            try:
                v = call()
            except (ValueError, NotImplementedError, OSError) as exc:
                if "tpr" not in label:
                    raise
                r.update(error=type(exc).__name__, reason="TPR reader failure")
                print(label, str(exc)[:300])
                continue
            a = v.atoms
            assert len(a) == len(atoms)
            r.update(
                n_atoms=len(a),
                n_residues=len(v.residues),
                n_bonds=len(v.bonds) if hasattr(v, "bonds") else None,
                name_mismatches=int(sum(a.names != true_names)),
                has_elements=hasattr(a, "elements"),
                has_positions=hasattr(v, "trajectory"),
                has_masses=hasattr(a, "masses"),
            )
            if hasattr(a, "elements"):
                r["wrong_elements"] = int(sum(np.char.upper(np.asarray(a.elements, str)) != truth))
            if hasattr(a, "masses"):
                bad = np.flatnonzero((abs(a.masses - mass) > 0.02) | ~np.isfinite(a.masses))
                r.update(
                    zero_masses=int(sum(a.masses == 0)),
                    nonfinite_masses=int(sum(~np.isfinite(a.masses))),
                    wrong_mass_indices=bad.tolist(),
                    wrong_mass_count=len(bad),
                    max_mass_error_Da=float(np.nanmax(abs(a.masses - mass))),
                )
            if hasattr(a, "charges"):
                r["max_charge_error_e"] = float(np.max(abs(a.charges - q)))
            r["warnings"] = sorted({warning_type(x.message) for x in seen})
            if hasattr(v, "trajectory"):
                scale = 10 if label == "gro_native" else 1
                r.update(
                    max_abs_after_conversion_A=float(np.max(abs(a.positions * scale - ref))),
                    numerical_scale_to_A=scale,
                    max_abs_as_A=float(np.max(abs(a.positions - ref))),
                    box_read=v.dimensions[:3].astype(float).tolist() if v.dimensions is not None else None,
                )
                if label != "gro_native":
                    for guess in (False, True):
                        if guess:
                            if r["has_elements"]:
                                break
                            v.guess_TopologyAttrs(to_guess=["elements"])
                            r["guessed_element_mismatches"] = int(
                                sum(np.char.upper(np.asarray(a.elements, str)) != truth)
                            )
                        where = "prolif_after_element_guess" if guess else "prolif_default"
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            try:
                                ligand_read = plf.Molecule.from_mda(a[2633:])
                                r[where] = dict(
                                    parsed=True,
                                    n_atoms=ligand_read.GetNumAtoms(),
                                    aromatic_atoms=sum(x.GetIsAromatic() for x in ligand_read.GetAtoms()),
                                )
                            except (AttributeError, ValueError, RuntimeError, NoDataError) as exc:
                                r[where] = dict(
                                    parsed=False,
                                    error=type(exc).__name__,
                                    element_required="elements" in str(exc),
                                )
                            r[where]["warnings"] = sorted({warning_type(x.message) for x in caught})
        print(
            label,
            r.get("name_mismatches"),
            r.get("has_elements"),
            r.get("wrong_mass_count"),
            r.get("max_abs_after_conversion_A"),
            r.get("prolif_default"),
        )
    return out


ROUTES = (
    "sdf_explicit",
    "pdbqt_mda_default",
    "pdbqt_naive",
    "pdb_no_conect",
    "pdb_no_conect_H",
    "sdf_heavy",
    "sdf_heavy_implicit",
)
CRITICAL = ("HBDonor", "HBAcceptor", "PiStacking")


def meeko_crystal(mol):
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    (setup,) = MoleculePreparation().prepare(Chem.Mol(mol))
    qt, ok, msg = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    if not ok:
        raise RuntimeError(msg)
    return qt


def restore(qt):
    from meeko import PDBQTMolecule, RDKitMolCreate

    (x,) = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(qt, skip_typing=True, poses_to_read=1))
    assert x is not None and x.GetNumAtoms() > x.GetNumHeavyAtoms()
    # Freeze the common coordinate lattice before any route is exported.
    x = ligand_name(x)
    return set_xyz(x, np.round(x.GetConformer().GetPositions(), 3))


def coords(mol):
    x = mol.GetConformer().GetPositions()
    return sorted((a.GetSymbol(), *x[a.GetIdx()].tolist()) for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def pdbqt_coords(u):
    return sorted(
        (str(a.name), *np.round(a.position.astype(float), 3).tolist())
        for a in u.atoms
        if a.name not in ("G", "H")
    )


def pdb_from_qt(u):
    # Names in these Meeko files are atomic symbols. Drop closure pseudoatoms.
    # Use only element and Cartesian coordinates. No template, SMILES, charges
    # or aromaticity and no hydrogen completion enter this branch.
    atoms = []
    for x in u.atoms:
        e = str(x.name)
        if e == "G":
            assert re.fullmatch("G[0-9]+", str(x.type))
            continue
        assert e in {"C", "H", "O", "N", "P", "S", "Cl", "F"}
        pos = "".join(f"{v:8.3f}" for v in x.position)
        atoms.append(f"HETATM{len(atoms) + 1:5d} {e:>2s}   UNL A   1    {pos}  1.00  0.00          {e:>2s}  ")
    return "\n".join(atoms + ["END", ""])


def sdf(mol, keep_h):
    buf = io.StringIO()
    writer = Chem.SDWriter(buf)
    writer.write(mol)
    writer.close()
    return next(Chem.ForwardSDMolSupplier(io.BytesIO(buf.getvalue().encode()), removeHs=not keep_h))


def parse_route(route, ref, qt_file, record):
    import MDAnalysis as mda
    import prolif as plf

    if route == "sdf_explicit":
        return sdf(ref, True)
    if route in ("sdf_heavy", "sdf_heavy_implicit"):
        return sdf(Chem.RemoveHs(ref), False)
    if route.startswith("pdbqt"):
        u = mda.Universe(str(qt_file), format="PDBQT")
        assert pdbqt_coords(u) == coords(ref)
        real = u.atoms[u.atoms.names != "G"]
        record.update(
            mda_atoms=len(u.atoms),
            excluded_pseudoatoms=len(u.atoms) - len(real),
            mda_zero_mass_real_atoms=int(sum(real.masses == 0)),
            mda_mistyped_real_atoms=int(
                sum(abs(x.mass - Chem.GetPeriodicTable().GetAtomicWeight(x.name)) > 0.02 for x in real)
            ),
            mda_zero_mass_types=dict(Counter(str(x.type) for x in real if x.mass == 0)),
            mda_has_elements=hasattr(u.atoms, "elements"),
        )
        if route == "pdbqt_mda_default":
            return plf.Molecule.from_mda(u.atoms)
        block = pdb_from_qt(u)
        return Chem.MolFromPDBBlock(block, removeHs=False)
    assert route in ("pdb_no_conect", "pdb_no_conect_H")
    block = Chem.MolToPDBBlock(ref if route.endswith("_H") else Chem.RemoveHs(ref), flavor=10)
    assert "CONECT" not in block
    return (
        Chem.MolFromPDBBlock(block, removeHs=False) if route.endswith("_H") else Chem.MolFromPDBBlock(block)
    )


def route_worker(conn, route, ref, qt_file, prot):
    import tempfile

    rec = {"route": route}
    code = 0
    with tempfile.TemporaryFile() as buf, warnings.catch_warnings(record=True) as caught:
        os.dup2(buf.fileno(), 2)
        warnings.simplefilter("always")
        try:
            m = parse_route(route, ref, qt_file, rec)
            if m is None:
                rec.update(error="RDKit returned None")
                code = 2
            else:
                assert coords(m) == coords(ref)

                def coords_with_h(x):
                    return sorted(
                        (a.GetSymbol(), *x.GetConformer().GetPositions()[a.GetIdx()].tolist())
                        for a in x.GetAtoms()
                    )

                shared = set(coords_with_h(m))
                assert shared <= set(coords_with_h(ref))

                def no_stereo(x):
                    return Chem.MolToSmiles(Chem.RemoveHs(x), isomericSmiles=False)

                rec.update(
                    n_atoms=m.GetNumAtoms(),
                    n_heavy=m.GetNumHeavyAtoms(),
                    explicit_H=m.GetNumAtoms() - m.GetNumHeavyAtoms(),
                    aromatic_atoms=sum(x.GetIsAromatic() for x in m.GetAtoms()),
                    formal_charge=Chem.GetFormalCharge(m),
                    same_connectivity_and_orders=no_stereo(m) == no_stereo(ref),
                    exact_heavy_coordinates=True,
                    exact_retained_coordinates=True,
                    smiles=Chem.MolToSmiles(Chem.RemoveHs(m)),
                    bits=fingerprint(m, prot, route == "sdf_heavy_implicit"),
                )
        except AssertionError:
            raise
        except Exception as exc:
            code = 1
            rec.update(error=type(exc).__name__, element_required="elements" in str(exc))
        rec["warning_categories"] = sorted({w.category.__name__ for w in caught})
        rec["warning_topics"] = sorted({warning_type(w.message) for w in caught})
        sys.stderr.flush()
        buf.seek(0)
        diag = buf.read()
        rec["stderr_bytes"] = len(diag)
        rec["valence_diagnostic"] = b"valence" in diag.lower()
    conn.send(rec)
    conn.close()
    raise SystemExit(code)


def run_route(route, ref, path, prot):
    # One real process per route. An exception exits 1, RDKit None exits 2.
    # A zero exit and a zero exit without diagnostics are recorded separately.
    ctx = mp.get_context("fork")
    reader, writer = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=route_worker, args=(writer, route, ref, path, prot))
    proc.start()
    writer.close()
    rec = reader.recv()
    reader.close()
    proc.join()
    rec["exit_code"] = proc.exitcode
    assert (proc.exitcode == 0) == ("bits" in rec)
    rec["no_diagnostic"] = not rec["warning_categories"] and not rec["stderr_bytes"]
    rec["no_chemistry_diagnostic"] = (
        not (set(rec["warning_topics"]) - {"deprecation"}) and not rec["stderr_bytes"]
    )
    return rec


def score(ref, obs):
    a, b = set(ref), set(obs)
    lost, gain = sorted(a - b), sorted(b - a)

    def vanished(kinds):
        return any(x.split("|")[-1] in kinds for x in a) and not any(x.split("|")[-1] in kinds for x in b)

    return dict(
        tp=len(a & b),
        fp=len(gain),
        fn=len(lost),
        jaccard=len(a & b) / len(a | b) if a | b else 1.0,
        precision=len(a & b) / len(b) if b else None,
        recall=len(a & b) / len(a) if a else None,
        missing=lost,
        gained=gain,
        lost_any_critical=any(x.split("|")[-1] in CRITICAL for x in lost),
        lost_all_hb=vanished(CRITICAL[:2]),
        lost_all_pi=vanished(("PiStacking",)),
        lost_all_critical=vanished(CRITICAL),
    )


def format_case(group, name, cid, qt, expected, source, prot, folder):
    ref = restore(qt)
    actual = Chem.MolToSmiles(Chem.RemoveHs(ref))
    assert actual == expected, (name, actual, expected)
    path = folder / (group + "_" + str(cid) + ".pdbqt")
    path.write_text(qt)
    heavy = coords(ref)
    xyz_digest = sha(json.dumps(heavy, separators=(",", ":")).encode())
    out = dict(
        group=group,
        name=name,
        cid=cid,
        source=source,
        pose_pdbqt=qt,
        smiles=actual,
        heavy_xyz_sha256=xyz_digest,
        n_heavy=len(heavy),
        routes={},
    )
    before = fingerprint(ref, prot)
    readback = sdf(ref, True)
    after_smiles = Chem.MolToSmiles(Chem.RemoveHs(readback))
    assert np.array_equal(Chem.GetAdjacencyMatrix(ref), Chem.GetAdjacencyMatrix(readback))
    assert np.array_equal(ref.GetConformer().GetPositions(), readback.GetConformer().GetPositions())

    def cip(m):
        x = Chem.Mol(m)
        Chem.AssignCIPLabels(x)
        return {a.GetIdx(): a.GetProp("_CIPCode") for a in x.GetAtoms() if a.HasProp("_CIPCode")}

    a, b = cip(ref), cip(readback)
    out["template_to_sdf"] = dict(
        before_bits=before,
        same_isomeric_smiles=after_smiles == actual,
        cip_before=a,
        cip_after=b,
        added_cip=sorted(b.keys() - a.keys()),
        removed_cip=sorted(a.keys() - b.keys()),
        changed_cip=sorted(i for i in a.keys() & b.keys() if a[i] != b[i]),
    )
    for key in ROUTES:
        r = run_route(key, ref, path, prot)
        if key == "sdf_explicit":
            assert r["exit_code"] == 0 and r["same_connectivity_and_orders"], (name, r)
            refbits = r["bits"]
            out["template_to_sdf"]["same_bits"] = before == refbits
        if r["exit_code"] == 0:
            r.update(score(refbits, r["bits"]))
        out["routes"][key] = r
    return out


def placed_state(parent, smiles):
    from rdkit.Chem.MolStandardize import rdMolStandardize

    heavy = Chem.RemoveHs(parent)
    ion = Chem.MolFromSmiles(smiles)
    neutral = rdMolStandardize.Uncharger().uncharge(ion)
    assert Chem.MolToSmiles(neutral) == Chem.MolToSmiles(heavy)
    perm = heavy.GetSubstructMatch(neutral, useChirality=True)
    assert len(perm) == heavy.GetNumAtoms() == ion.GetNumAtoms()
    mobile = set_xyz(ion, heavy.GetConformer().GetPositions()[list(perm)])
    return Chem.AddHs(mobile, addCoords=True), list(perm)


def state_controls(args):
    # These are matched-coordinate annotations. Do not assign a docking
    # score or count them as additional independent poses.
    cp = json.loads((args.out / "w7_chemprop_v2_audit.json").read_text())
    assert cp["model"]["panel_sha256"] == PANEL_HASH
    for x in cp["microstates"]:
        if not x["primary"]:
            continue
        cid = x["cid"]
        path = args.work / "poses" / (str(cid) + ".pdbqt")
        parent = restore(path.read_text())
        charged, perm = placed_state(parent, x["smiles"])
        q = meeko_crystal(charged)
        y = restore(q)
        assert coords(y) == coords(parent) and Chem.GetFormalCharge(y) == x["net"]
        yield (
            "charge_control",
            x["name"],
            cid,
            q,
            x["smiles"],
            dict(
                pose_sha256=sha(q.encode()),
                parent_pose_sha256=digest(path),
                rule=x["method"],
                formal_charge=x["net"],
                state_heavy_to_parent=perm,
                redocked=False,
            ),
        )


def pose_inputs(args, rows, cryst):
    qt = meeko_crystal(cryst)
    assert coords(restore(qt)) == coords(set_xyz(cryst, np.round(cryst.GetConformer().GetPositions(), 3)))
    yield "crystal", "JZ4", None, qt, "CCCc1ccccc1O", dict(pose_sha256=sha(qt.encode()))
    yield from state_controls(args)
    for r in rows:
        c = r["cid"]
        v = r.get("pb", {}).get("vina", {})
        if v.get("accepted"):
            q = (args.w2 / "compounds" / str(c) / "wrong_out.pdbqt").read_text()
            assert sha(q.encode()) == v["pose_sha256"]
            yield (
                "stereo_control",
                r["name"],
                c,
                q,
                r["challenge"]["challenge_smiles"],
                dict(
                    pose_sha256=v["pose_sha256"],
                    score_kcal_mol=v["score_kcal_mol"],
                    coordinate_stereo_matches_challenge=v["coordinate_match"],
                ),
            )
    for r in sorted(rows, key=lambda x: x["meeko"]["branches"]):
        c = r["cid"]
        dst = args.work / "poses" / str(c)
        rec = json.loads(dst.with_suffix(".json").read_text())
        if "pose_sha256" in rec:
            q = dst.with_suffix(".pdbqt").read_text()
            assert sha(q.encode()) == rec["pose_sha256"]
            yield "parent", r["name"], c, q, r["canonical"], rec


def formats(args, rows, fixed):
    import prolif as plf

    folder = args.work / "formats"
    folder.mkdir(exist_ok=True)
    prot = plf.Molecule.from_rdkit(fixed[3])
    results = []
    for item in pose_inputs(args, rows, fixed[4]):
        group, name, cid, *_ = item
        dest = folder / (group + "_" + str(cid) + ".json")
        if dest.exists() and "template_to_sdf" in json.loads(dest.read_text()):
            out = json.loads(dest.read_text())
            assert out["source"]["pose_sha256"] == sha(item[3].encode())
        else:
            out = format_case(*item, prot, folder)
            write(dest, out)
        results.append(out)
        print(group, name, [r["exit_code"] for r in out["routes"].values()], flush=True)
    assert Counter(r["group"] for r in results) == {
        "crystal": 1,
        "parent": 47,
        "stereo_control": 42,
        "charge_control": 33,
    }
    parents = {x["cid"]: x for x in results if x["group"] == "parent"}
    for x in results:
        if x["group"] == "charge_control":
            assert x["heavy_xyz_sha256"] == parents[x["cid"]]["heavy_xyz_sha256"]
    return results


def rates(tp, fp, fn):
    return dict(
        tp=tp,
        fp=fp,
        fn=fn,
        precision=tp / (tp + fp) if tp + fp else None,
        recall=tp / (tp + fn) if tp + fn else None,
        pooled_jaccard=tp / (tp + fp + fn) if tp + fp + fn else None,
    )


def pooled(cases, key):
    all_rows = [(x["routes"]["sdf_explicit"]["bits"], x["routes"][key]) for x in cases]
    ok = [(a, b) for a, b in all_rows if b["exit_code"] == 0]
    result = dict(
        attempted=len(cases),
        success=len(ok),
        exit_counts=dict(Counter(str(b["exit_code"]) for a, b in all_rows)),
    )
    if not ok:
        return result

    def has(a, kinds):
        return any(x.split("|")[-1] in kinds for x in a)

    def loss(metric):
        return sum(b[metric] for a, b in ok)

    j = np.asarray([b["jaccard"] for a, b in ok])
    result.update(
        mean_jaccard=float(j.mean()),
        median_jaccard=float(np.median(j)),
        quartiles=np.percentile(j, [25, 75]).tolist(),
        min_jaccard=float(j.min()),
        changed=int((j < 1).sum()),
        eligible_hb=sum(has(a, CRITICAL[:2]) for a, b in ok),
        eligible_pi=sum(has(a, ("PiStacking",)) for a, b in ok),
        eligible_critical=sum(has(a, CRITICAL) for a, b in ok),
        lost_any_critical=loss("lost_any_critical"),
        lost_all_hb=loss("lost_all_hb"),
        lost_all_pi=loss("lost_all_pi"),
        lost_all_critical=loss("lost_all_critical"),
        critical_loss_no_diagnostic=sum(b["no_diagnostic"] and b["lost_any_critical"] for a, b in ok),
        critical_loss_no_chemistry_diagnostic=sum(
            b["no_chemistry_diagnostic"] and b["lost_any_critical"] for a, b in ok
        ),
        controls_changed_connectivity_or_orders=sum(not b["same_connectivity_and_orders"] for a, b in ok),
        changed_net_charge=sum(
            x["routes"][key]["formal_charge"] != x["routes"]["sdf_explicit"]["formal_charge"]
            for x in cases
            if x["routes"][key]["exit_code"] == 0
        ),
        empty_union=sum(not a and not b["bits"] for a, b in ok),
        exact_retained_coordinate_pairs=sum(b["exact_retained_coordinates"] for a, b in ok),
        **rates(*(sum(b[tag] for a, b in ok) for tag in ("tp", "fp", "fn"))),
    )
    result["critical_loss_pct_returned"] = 100 * result["lost_any_critical"] / len(ok)
    result["critical_loss_pct_eligible"] = (
        100 * result["lost_any_critical"] / result["eligible_critical"]
        if result["eligible_critical"]
        else None
    )
    result["type"] = {}
    for k in TYPES:

        def n(s, kind=k):
            return sum(bit.split("|")[-1] == kind for bit in s)

        result["type"][k] = rates(
            sum(n(set(a) & set(b["bits"])) for a, b in ok),
            sum(n(b["gained"]) for a, b in ok),
            sum(n(b["missing"]) for a, b in ok),
        )
    for tag in ("tp", "fp", "fn"):
        assert result[tag] == sum(v[tag] for v in result["type"].values())
    return result


def summarise(cases):
    result = {}
    for key in ("parent", "stereo_control", "crystal", "charge_control", "parent_negative_score"):
        if key == "parent_negative_score":
            chosen = [x for x in cases if x["group"] == "parent" and x["source"]["score_kcal_mol"] < 0]
        else:
            chosen = [x for x in cases if x["group"] == key]
        result[key] = {k: pooled(chosen, k) for k in ROUTES}
    return result


def flat_table(cases, path):
    fields = [
        "group",
        "name",
        "cid",
        "vina_score_kcal_mol",
        "route",
        "exit_code",
        "error",
        "no_diagnostic",
        "no_chemistry_diagnostic",
        "exact_heavy_coordinates",
        "exact_retained_coordinates",
        "reference_formal_charge",
        "formal_charge",
        "template_to_sdf_same_bits",
        "template_to_sdf_same_isomeric_smiles",
        "n_heavy",
        "explicit_H",
        "aromatic_atoms",
        "same_connectivity_and_orders",
        "n_reference_bits",
        "n_returned_bits",
        "tp",
        "fp",
        "fn",
        "precision",
        "recall",
        "jaccard",
        "lost_any_critical",
        "lost_all_hb",
        "lost_all_pi",
        "lost_all_critical",
        "mda_zero_mass_real_atoms",
        "mda_mistyped_real_atoms",
        "missing",
        "gained",
        "heavy_xyz_sha256",
    ]
    cols = [k + "_" + f for k in TYPES for f in ["tp", "fp", "fn", "precision", "recall"]]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields + cols, extrasaction="ignore")
        w.writeheader()
        for x in cases:
            for key, b in x["routes"].items():
                row = dict(
                    group=x["group"],
                    name=x["name"],
                    cid=x["cid"],
                    vina_score_kcal_mol=x["source"].get("score_kcal_mol"),
                    n_reference_bits=len(x["routes"]["sdf_explicit"]["bits"]),
                    reference_formal_charge=x["routes"]["sdf_explicit"]["formal_charge"],
                    template_to_sdf_same_bits=x["template_to_sdf"]["same_bits"],
                    template_to_sdf_same_isomeric_smiles=x["template_to_sdf"]["same_isomeric_smiles"],
                    heavy_xyz_sha256=x["heavy_xyz_sha256"],
                    **b,
                )
                if "bits" in row:
                    row.update(
                        n_returned_bits=len(b["bits"]),
                        missing=" ".join(b["missing"]),
                        gained=" ".join(b["gained"]),
                    )
                    for k, v in pooled([x], key)["type"].items():
                        for metric, val in v.items():
                            row[k + "_" + metric] = val
                w.writerow(row)


def coordinate_bundle(fixed):
    t, j, atoms, prot, ligand, meta = fixed
    shift = (j["wrapped"] - (j["original"] - j["origin"])) / j["box"]
    image = np.rint(shift).astype(int)
    assert np.max(abs(shift - image)) < 1e-6
    assert (image[:, :2633] == image[:, :1]).all() and (image[:, 2633:] == image[:, 2633:2634]).all()
    return dict(
        unit="nm",
        atom_columns=["index", "atom", "element", "residue", "residue_index"],
        atoms=atoms,
        ligand_block_A=Chem.MolToMolBlock(ligand),
        reference=j["reference"].tolist(),
        original=j["original"].tolist(),
        box=j["box"].tolist(),
        origin=j["origin"].tolist(),
        time_ps=j["time_ps"].tolist(),
        image_protein=image[:, 0, :].tolist(),
        image_ligand=image[:, 2633, :].tolist(),
        original_le_f64_sha256=sha(j["original"].astype("<f8").tobytes()),
    )


def replay(work, path, one=False):
    """Regenerate every bit directly from the portable JSON. No engine needed."""
    import prolif as plf

    obj = json.loads(path.read_text())
    d = obj["coordinates"]
    j = {k: np.array(d[k]) for k in ("original", "reference", "box", "origin", "time_ps")}
    assert sha(j["original"].astype("<f8").tobytes()) == d["original_le_f64_sha256"]
    im_p, im_l = np.array(d["image_protein"]), np.array(d["image_ligand"])
    j["wrapped"] = j["original"] - j["origin"]
    j["wrapped"][:, :2633] += im_p[:, None, :] * j["box"]
    j["wrapped"][:, 2633:] += im_l[:, None, :] * j["box"]
    j["relative_images"] = im_l - im_p
    lig = Chem.MolFromMolBlock(d["ligand_block_A"], removeHs=False)
    assert lig.GetNumAtoms() == 22
    t, prot, dims = build_templates(d["atoms"], j, lig)
    fixed = t, j, d["atoms"], prot, lig, obj["inputs"]
    if one:
        (c,) = [r for r in obj["complexes"] if r["group"] == "crystal"]
        x = format_case(
            "crystal",
            "JZ4",
            None,
            c["pose_pdbqt"],
            c["smiles"],
            c["source"],
            plf.Molecule.from_rdkit(prot),
            work,
        )
        for route, result in x["routes"].items():
            assert result.get("bits") == c["routes"][route].get("bits")
            print(route, result["exit_code"], result.get("jaccard"), result.get("missing"))
        return
    # Finish the per-route processes before importing threaded transforms.
    p = plf.Molecule.from_rdkit(prot)
    repeated = []
    for c in obj["complexes"]:
        assert c["source"]["pose_sha256"] == sha(c["pose_pdbqt"].encode())
        x = format_case(c["group"], c["name"], c["cid"], c["pose_pdbqt"], c["smiles"], c["source"], p, work)
        assert c["heavy_xyz_sha256"] == x["heavy_xyz_sha256"]
        for k, b in c["routes"].items():
            assert x["routes"][k]["exit_code"] == b["exit_code"]
            assert x["routes"][k].get("bits") == b.get("bits")
        repeated.append(x)
    assert summarise(repeated) == obj["groups"]
    actual = trajectory(None, fixed)
    for k, v in actual.items():
        for a, b in zip(v["frames"], obj["trajectory"][k]["frames"], strict=True):
            assert a["bits"] == b["bits"] and a["relative_image"] == b["relative_image"]
            for field in v["max_rmsd_A"]:
                assert abs(a[field] - b[field]) < 1e-4
    print(
        "Verified",
        len(repeated),
        "poses,",
        len(repeated) * len(ROUTES),
        "format runs and",
        len(actual) * 51,
        "frame runs",
    )


def audit(args, rows):
    fixed = prepare(args)
    frames = args.work / "frames.json"
    topo = args.work / "topology.json"
    if args.stage == "audit":
        cases = formats(args, rows, fixed)
    if args.stage == "trajectory" or not frames.exists():
        write(frames, trajectory(args, fixed))
    if args.stage == "trajectory" or not topo.exists():
        write(topo, topology_checks(args, fixed))
    if args.stage == "trajectory":
        return
    args.out.mkdir(exist_ok=True, parents=True)
    failed = [
        json.loads(x.read_text())
        for x in sorted((args.work / "poses").glob("*.json"))
        if "rejection" in json.loads(x.read_text())
    ]
    assert len(failed) == 3
    versions = {
        k: version(k) for k in ["MDAnalysis", "prolif", "meeko", "rdkit", "openmm", "vina", "numpy", "scipy"]
    }
    obj = dict(
        versions=dict(python=platform.python_version(), **versions),
        inputs=dict(
            panel_sha256=PANEL_HASH,
            w2_seams_sha256=SEAMS_HASH,
            receptor_pdbqt_sha256=RECEPTOR_HASH,
            **fixed[-1],
        ),
        docking=dict(
            seed=SEED,
            cpu_per_ligand=1,
            center_A=CENTER,
            box_A=[20] * 3,
            exhaustiveness=4,
            n_poses=5,
            first_pose_only=True,
            spacing_A=0.375,
            rejected=failed,
        ),
        interactions=TYPES,
        bit="protein residue and ligand-side interaction class",
        critical=CRITICAL,
        groups=summarise(cases),
        complexes=cases,
        trajectory=json.loads(frames.read_text()),
        topology=json.loads(topo.read_text()),
        coordinates=coordinate_bundle(fixed),
    )
    flat_table(cases, args.out / "w7_prolif_fingerprint_loss.csv")
    write(args.out / "w7_mdanalysis_prolif_seams.json", obj)


def main():
    if len(sys.argv) == 4 and sys.argv[1] in ("replay", "example"):
        scratch = Path(sys.argv[3])
        scratch.mkdir(exist_ok=True, parents=True)
        replay(scratch, Path(sys.argv[2]), one=sys.argv[1] == "example")
        return
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["dock", "audit", "trajectory"])
    for name in ("w2", "md", "work", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    rows = sources(args.w2)
    if args.stage == "dock":
        dock(args, rows)
    else:
        audit(args, rows)


if __name__ == "__main__":
    main()
