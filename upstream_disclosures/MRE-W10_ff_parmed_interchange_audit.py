#!/usr/bin/env python3
"""Local embargo. CPU parity of public AMBER, OpenFF, Open Babel and GAFF2 conversions."""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import urllib.request
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORT = "w10_ff_conversion_audit.json"
TABLE = "w10_ff_conversion_table.csv"
VECTORS = "w10_force_vectors.csv"
GMX = os.environ.get("GMXBIN", "gmx_d")
PROTEINS = ("1UBQ", "1CRN", "3HTB", "3HTB_obs")
PDB_SHA = dict(
    zip(
        PROTEINS,
        [
            "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161",
            "42199a30a0701864a2a5cc76cd7f35cc544cd0e65fbcf63e03c166543249b811",
            "69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7",
        ],
    )
)
PUBLIC = {
    "JZ4.cif": (
        "https://files.rcsb.org/ligands/download/JZ4.cif",
        "adea84e7352ad38e5210cb555e62b100d692323739f709cfb4901fc7d6620e82",
    ),
    "w2_panel.csv": (
        "evidence/codex_w2/w2_panel.csv",
        "9f6e40ad5ec0588e02a3b6d5ae10dc872c3901e6efeaadae3e336463cea6fe47",
    ),
    "w7_chemprop_v2_audit.json": (
        "evidence/codex_w7/w7_chemprop_v2_audit.json",
        "8dca4a226cc0acc633ac62704f6476d559d2599dab160b93295bd83f831ad7a5",
    ),
}
for code, checksum in PDB_SHA.items():
    PUBLIC[code + ".pdb"] = (f"https://files.rcsb.org/download/{code}.pdb", checksum)
TERMS = ["bond", "angle", "proper", "improper", "cmap", "lj14", "elec14", "lj", "coulomb", "total"]


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def hashfile(f):
    return sha(Path(f).read_bytes())


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def dump(file, x):
    Path(file).write_bytes(canonical(x) + b"\n")


def read(file):
    return json.loads(Path(file).read_text())


def table(file, rows):
    with Path(file).open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def get_sources(only=None):
    for filename, (location, expected) in PUBLIC.items():
        if only is not None and filename not in only:
            continue
        f = Path("raw") / filename
        if not f.exists():
            if location.startswith("https"):
                urllib.request.urlretrieve(location, f)
            else:
                shutil.copyfile(ROOT / location, f)
        assert hashfile(f) == expected, filename


@contextmanager
def at(folder):
    here = Path.cwd()
    Path(folder).mkdir(exist_ok=True, parents=True)
    os.chdir(folder)
    try:
        yield
    finally:
        os.chdir(here)


def command(args, tag, stdin="", required=True, timeout=900):
    try:
        p = subprocess.run(
            args,
            input=stdin,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            errors="replace",
            timeout=timeout,
        )
        output = p.stdout
        code = p.returncode
    except subprocess.TimeoutExpired as e:
        code = None
        output = (e.stdout or b"").decode(errors="replace") + "\nTimeout"
    Path(tag + ".log").write_text(output)
    if required and code != 0:
        raise RuntimeError(f"{tag} exit {code}: {output[-1500:]}")
    return code, output


def simulation():
    global mm, app, u, np, prm
    import numpy as np
    import openmm as mm
    import openmm.app as app
    import openmm.unit as u
    import parmed as prm


def prepare_protein(code):
    simulation()
    source = Path("raw") / (code[:4] + ".pdb")
    assert hashfile(source) == PDB_SHA[code[:4]]
    original = source.read_text()
    atoms = [l[:16] + " " + l[17:] for l in original.splitlines() if l.startswith("ATOM  ") and l[16] in " A"]
    assert len(set((l[12:16], l[22:26]) for l in atoms)) == len(atoms)
    with at("work/protein/" + code):
        template = None
        if code == "3HTB":
            # The final Leu is absent. Graft an observed Leu from the same structure by
            # matching the preceding peptide plane, then maximize steric clearance.
            assert "REMARK 465     LEU A   164" in original
            coords = defaultdict(dict)
            for l in atoms:
                coords[int(l[22:26])][l[12:16].strip()] = np.array(
                    [float(l[k : k + 8]) for k in [30, 38, 46]]
                )

            def basis(r):
                c = coords[r]["C"]
                v = coords[r]["CA"] - c
                v = v / np.linalg.norm(v)
                w = np.cross(v, coords[r]["O"] - c)
                w = w / np.linalg.norm(w)
                return c, np.array([v, np.cross(w, v), w])

            end, rot = basis(163)
            other = np.asarray(
                [
                    xyz
                    for r, items in coords.items()
                    for a, xyz in items.items()
                    if r != 163 or a not in ["C", "CA", "O"]
                ]
            )
            candidates = []
            for r in sorted({int(l[22:26]) for l in atoms if l[17:20] == "LEU"}):
                start, base = basis(r - 1)
                xyz = {name: (x - start) @ base.T @ rot + end for name, x in coords[r].items()}
                dist = np.linalg.norm(np.array(list(xyz.values()))[:, None, :] - other[None, :, :], axis=-1)
                candidates.append((float(dist.min()), r, xyz))
            clearance, template, xyz = max(candidates)
            assert clearance > 2.5
            new = []
            for i, l in enumerate([l for l in atoms if int(l[22:26]) == template]):
                xx = xyz[l[12:16].strip()]
                new.append(
                    f"ATOM  {1400 + i:5d} "
                    + l[12:22]
                    + " 164    "
                    + "".join(f"{v:8.3f}" for v in xx)
                    + l[54:]
                )
            atoms.extend(new)
        Path("clean.pdb").write_text("\n".join(atoms) + "\nTER\nEND\n")
        disulfides = [(int(l[17:21]), int(l[31:35])) for l in original.splitlines() if l.startswith("SSBOND")]
        cyx = {i for bond in disulfides for i in bond}

        def residue(l):
            if int(l[22:26]) in cyx:
                return "CYX"
            if l[17:20] == "HIS":
                return "HIE"
            return l[17:20]

        lines = [l[:17] + residue(l) + l[20:] for l in atoms]
        Path("amber.pdb").write_text("\n".join(lines) + "\nTER\nEND\n")
        info = dict(
            pdb=code[:4],
            raw_sha256=PDB_SHA[code[:4]],
            clean_sha256=hashfile("clean.pdb"),
            altloc="blank or A",
            ss=disulfides,
            leu_template=template,
            amber_sha256=hashfile("amber.pdb"),
            modelled_residue=164 if code == "3HTB" else None,
            residue_count=len(set(l[22:26] for l in atoms)),
        )
        dump("source.json", info)
        for ff in ["ff14SB", "ff19SB"]:
            with at(ff):
                shutil.copyfile("../amber.pdb", "amber.pdb")
                bonds = "".join(f"bond p.{i}.SG p.{j}.SG\n" for i, j in disulfides)
                txt = (
                    f"source leaprc.protein.{ff}\np = loadpdb amber.pdb\n"
                    + bonds
                    + "check p\nsaveamberparm p sys.prmtop sys.inpcrd\nsavepdb p sys.pdb\nquit\n"
                )
                Path("build.in").write_text(txt)
                rc, o = command(["tleap", "-f", "build.in"], "tleap")
                assert "Errors = 0" in o
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    p = prm.load_file("sys.prmtop", "sys.inpcrd")
                    p.save("parmed.top", overwrite=True)
                    p.save("parmed.gro", precision=10, overwrite=True)
                assert len(p.residues) == info["residue_count"]
                assert len(
                    [a for a in p.atoms if a.name == "SG" and any(b.name == "SG" for b in a.bond_partners)]
                ) == len(cyx)
                d = dict(
                    source=info,
                    ff=ff,
                    atoms=len(p.atoms),
                    residues=len(p.residues),
                    tleap_exit=rc,
                    tleap_summary=next(l.strip() for l in o.splitlines() if "Errors =" in l),
                    warnings=dict(Counter(str(x.message) for x in w)),
                    amber_maps=len(p.cmap_types),
                    amber_cmaps=len(p.cmaps),
                    parm_body_sha256=sha(Path("sys.prmtop").read_bytes().split(b"\n", 1)[1]),
                    sha256={
                        f: hashfile(f)
                        for f in [
                            "build.in",
                            "sys.prmtop",
                            "sys.inpcrd",
                            "parmed.top",
                            "parmed.gro",
                            "sys.pdb",
                        ]
                    },
                )
                if ff == "ff19SB":
                    shutil.copyfile("../clean.pdb", "clean.pdb")
                    ret, _ = command(
                        [
                            GMX,
                            "pdb2gmx",
                            "-ff",
                            "amber19sb",
                            "-water",
                            "none",
                            "-f",
                            "clean.pdb",
                            "-ignh",
                            "-his",
                            "-o",
                            "native.gro",
                            "-p",
                            "native.top",
                        ],
                        "pdb2gmx",
                        "1\n" * 8,
                        required=False,
                    )
                    d["pdb2gmx_exit"] = ret
                    for f in ("native.gro", "native.top"):
                        if Path(f).exists():
                            d["sha256"][f] = hashfile(f)
                dump("inputs.json", d)
                print(
                    code,
                    ff,
                    len(p.atoms),
                    len(p.cmap_types),
                    len(p.cmaps),
                    d["warnings"],
                    d.get("pdb2gmx_exit"),
                    flush=True,
                )


def ndarray_hash(x):
    return sha(np.ascontiguousarray(x, dtype="<f8").tobytes())


def write_trr(file, frames, side):
    with open(file, "wb") as f:
        for i, xyz in enumerate(frames):
            n = len(xyz)
            f.write(
                struct.pack(
                    ">iii12s13i2d",
                    1993,
                    13,
                    12,
                    b"GMX_trn_file",
                    0,
                    0,
                    72,
                    0,
                    0,
                    0,
                    0,
                    24 * n,
                    0,
                    0,
                    n,
                    i,
                    0,
                    i * 0.002,
                    0,
                )
            )
            f.write((np.eye(3) * side).astype(">f8").tobytes())
            f.write(xyz.astype(">f8").tobytes())


def read_trr(file):
    with open(file, "rb") as f:
        while raw := f.read(24):
            assert struct.unpack(">iii12s", raw) == (1993, 13, 12, b"GMX_trn_file")
            h = struct.unpack(">13i2d", f.read(68))
            assert h[2] == 72 and h[7] == 24 * h[10] and h[9] == h[7], h
            f.read(sum(h[:7]))
            x = np.frombuffer(f.read(h[7]), dtype=">f8").astype(float).reshape(-1, 3)
            f.read(h[8])
            force = np.frombuffer(f.read(h[9]), dtype=">f8").astype(float).reshape(-1, 3)
            yield x, force


def gmx_single(top, x, gro, tag, extras=()):
    # A cubic box large enough that every pair interacts once. No image in range, no shifts or tails.
    frames = [x, *extras]
    cutoff = float(np.ceil(max(np.linalg.norm(np.ptp(xyz, axis=0)) for xyz in frames) + 0.4))
    side = 2 * (cutoff + 1.0)
    mdp = f"""integrator = md
nsteps = 0
dt = 0.0005
nstlist = 10
cutoff-scheme = Verlet
verlet-buffer-tolerance = -1
pbc = xyz
rlist = {cutoff}
rcoulomb = {cutoff}
rvdw = {cutoff}
coulombtype = Cut-off
coulomb-modifier = None
vdwtype = Cut-off
vdw-modifier = None
DispCorr = no
nstenergy = 1
nstcalcenergy = 1
nstfout = 1
nstxout = 1
constraints = none
comm-mode = none
"""
    Path("sp.mdp").write_text(mdp)
    write_trr("sp.trr", frames, side)
    lines = Path(gro).read_text().splitlines()
    assert len(lines) == len(x) + 3
    # grompp uses a conventional starting frame for validation. mdrun reads double precision TRR.
    Path("sp.gro").write_text(
        "\n".join(
            lines[:2]
            + [l[:20] + "".join(f"{v:15.10f}" for v in xx) for l, xx in zip(lines[2:-1], x)]
            + [f"{side} {side} {side}"]
        )
        + "\n"
    )
    rc1, g = command(
        [
            GMX,
            "grompp",
            "-f",
            "sp.mdp",
            "-c",
            "sp.gro",
            "-p",
            top,
            "-o",
            tag + ".tpr",
            "-pp",
            tag + ".pp.top",
            "-po",
            tag + ".mdp",
        ],
        tag + "_grompp",
    )
    rc2, o = command(
        [
            GMX,
            "mdrun",
            "-s",
            tag + ".tpr",
            "-deffnm",
            tag,
            "-rerun",
            "sp.trr",
            "-nb",
            "cpu",
            "-ntmpi",
            "1",
            "-ntomp",
            "1",
            "-reprod",
            "-pin",
            "off",
        ],
        tag + "_mdrun",
    )
    rc3, menu = command(
        [GMX, "energy", "-dp", "-f", tag + ".edr", "-o", tag + ".xvg"],
        tag + "_energy",
        "1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 0\n",
    )
    legend = [
        s.split('"')[1]
        for s in Path(tag + ".xvg").read_text().splitlines()
        if s.startswith("@") and ' legend "' in s
    ]
    result = np.loadtxt(tag + ".xvg", comments=("#", "@"), ndmin=2)
    assert len(result) == len(frames)
    assert result.shape[1] == len(legend) + 1, legend
    records = []
    for i, ((xx, force), row) in enumerate(zip(read_trr(tag + ".trr"), result, strict=True)):
        assert np.max(abs(xx - frames[i])) < 1e-12
        en = dict(zip(legend, map(float, row[1:])))
        records.append((en, force))
    audit = dict(
        grompp_exit=rc1,
        mdrun_exit=rc2,
        energy_exit=rc3,
        warnings=len(re.findall(r"(?im)^\s*WARNING\b", g + "\n" + o)),
        cutoff_nm=cutoff,
        box_nm=side,
        coordinates_sha256=ndarray_hash(x),
        mdp_sha256=hashfile("sp.mdp"),
        input_trr_sha256=hashfile("sp.trr"),
        output_trr_sha256=hashfile(tag + ".trr"),
        top_sha256=hashfile(top),
        processed_parameters_sha256=sha(
            "\n".join(
                l.split(";")[0].strip()
                for l in Path(tag + ".pp.top").read_text().splitlines()
                if l.split(";")[0].strip()
            ).encode()
        ),
    )
    return records, audit


def amber_source():
    a = app.AmberPrmtopFile("sys.prmtop")
    x = np.asarray(app.AmberInpcrdFile("sys.inpcrd").positions.value_in_unit(u.nanometer))
    # A rigid translation is shared by all readers. No coordinate truncation.
    x = x - x.min(axis=0) + 1.0
    return a.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False
    ), x


def reader(top):
    s = app.GromacsTopFile(top)
    return s.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False
    )


FELEC = 1 / (4 * math.pi * (1e-6 * 8.8541878128e-12 / (1.602176634e-19**2 * 6.02214076e23)))
GMX_TERMS = {
    "Bond": "bond",
    "Angle": "angle",
    "Proper Dih.": "proper",
    "Per. Imp. Dih.": "improper",
    "CMAP Dih.": "cmap",
    "LJ-14": "lj14",
    "Coulomb-14": "elec14",
    "LJ (SR)": "lj",
    "Coulomb (SR)": "coulomb",
    "Potential": "total",
}


def gmx_terms(values):
    out = dict.fromkeys(TERMS, 0.0)
    for k, v in values.items():
        out[GMX_TERMS[k]] += v
    assert abs(sum(out[k] for k in TERMS[:-1]) - out["total"]) < 1e-6
    return out


def nonbonded(f, x):
    # Independently reconstruct four components in kJ/mol. Avoid singular LJ on excluded pairs.
    par = np.asarray([[v._value for v in f.getParticleParameters(i)] for i in range(len(x))])
    exc = [f.getExceptionParameters(i) for i in range(f.getNumExceptions())]
    exidx = defaultdict(set)
    lj14 = elec14 = 0.0
    for i, j, q, s, e in exc:
        exidx[min(i, j)].add(max(i, j))
        r = np.linalg.norm(x[i] - x[j])
        a = (s._value / r) ** 6
        lj14 += 4 * e._value * a * (a - 1)
        elec14 += FELEC * q._value / r
    lj = elec = 0.0
    for k in range(0, len(x), 256):
        i, j = np.triu_indices(min(256, len(x) - k), k=k + 1, m=len(x))
        i += k
        r = np.linalg.norm(x[i] - x[j], axis=1)
        valid = np.ones(len(i), bool)
        if len(i):
            offset = np.cumsum(np.r_[0, np.arange(len(x) - k - 1, len(x) - k - 1 - min(256, len(x) - k), -1)])
            for a1 in range(k, min(k + 256, len(x))):
                for a2 in exidx.get(a1, ()):
                    valid[offset[a1 - k] + a2 - a1 - 1] = False
        i, j, r = i[valid], j[valid], r[valid]
        a = ((par[i, 1] + par[j, 1]) / (2 * r)) ** 6
        lj += np.sum(4 * np.sqrt(par[i, 2] * par[j, 2]) * a * (a - 1))
        elec += np.sum(par[i, 0] * par[j, 0] / r) * FELEC
    return dict(lj=float(lj), coulomb=float(elec), lj14=float(lj14), elec14=float(elec14))


def state(ctx, g=None):
    params = {} if g is None else {"groups": {g}}
    st = ctx.getState(getForces=True, getEnergy=True, **params)
    return st.getPotentialEnergy()._value, st.getForces(asNumpy=True)._value


def context(system):
    return mm.Context(system, mm.VerletIntegrator(0.0005), mm.Platform.getPlatformByName("Reference"))


def evaluate(s, x, bonds, impropers=None, extra=()):
    assert s.getNumParticles() == len(x)
    # Instrument the original System with force groups. Split energy readout only, leave forces intact.
    groups = defaultdict(list)
    for i, f in enumerate(s.getForces()):
        f.setForceGroup(i)
        groups[type(f).__name__].append((i, f))
    assert set(groups) <= set(
        "HarmonicBondForce HarmonicAngleForce PeriodicTorsionForce CMAPTorsionForce NonbondedForce CMMotionRemover".split()
    ), list(groups)
    result = dict.fromkeys(TERMS, 0.0)
    ctx = context(s)
    ctx.setPositions(x)
    result["total"], F = state(ctx)
    cf = np.zeros_like(F)
    for label, k in [
        ("HarmonicBondForce", "bond"),
        ("HarmonicAngleForce", "angle"),
        ("PeriodicTorsionForce", "proper"),
        ("CMAPTorsionForce", "cmap"),
    ]:
        for idx, f in groups[label]:
            e, force = state(ctx, idx)
            result[k] += e
            if k == "cmap":
                cf += force
    tmp = mm.System()
    for _ in x:
        tmp.addParticle(1)
    imp = mm.PeriodicTorsionForce()
    for _, f in groups["PeriodicTorsionForce"]:
        for j in range(f.getNumTorsions()):
            z = f.getTorsionParameters(j)
            if impropers is None:
                is_imp = not all(tuple(sorted(pair)) in bonds for pair in zip(z[:3], z[1:4]))
            else:
                is_imp = tuple(z[:4]) in impropers or tuple(z[:4][::-1]) in impropers
            if is_imp:
                imp.addTorsion(*z)
    tmp.addForce(imp)
    sub = context(tmp)
    sub.setPositions(x)
    result["improper"] = state(sub)[0]
    result["proper"] -= result["improper"]
    del sub
    [(idx, f)] = groups["NonbondedForce"]
    assert f.getNonbondedMethod() == mm.NonbondedForce.NoCutoff
    result.update(nonbonded(f, x))
    residual = result["total"] - sum(result[k] for k in TERMS[:-1])
    assert abs(residual) < max(2e-6, abs(result["total"]) * 1e-9), (residual, result)
    frames = []
    for xyz in extra:
        ctx.setPositions(xyz)
        frames.append(state(ctx)[0])
    meta = dict(
        decomposition_residual=residual,
        n_constraints=s.getNumConstraints(),
        n_virtual_sites=sum(s.isVirtualSite(i) for i in range(len(x))),
        cmap_maps=sum(f.getNumMaps() for _, f in groups["CMAPTorsionForce"]),
        cmap_torsions=sum(f.getNumTorsions() for _, f in groups["CMAPTorsionForce"]),
        n_improper=imp.getNumTorsions(),
        n_exceptions=f.getNumExceptions(),
        frame_energies=frames,
    )
    del ctx
    return result, F, cf, meta


def forces(v):
    h = np.linalg.norm(v, axis=1)
    return dict(
        max_norm=float(h.max()),
        rms_norm=float(np.sqrt(np.mean(h * h))),
        max_atom0=int(h.argmax()),
        component_rmse=float(np.sqrt(np.mean(v * v))),
    )


def compare(name, ref, new, directory, records):
    e0, f0 = ref[:2]
    e, f = new[:2]
    de = {k: e[k] - e0[k] for k in TERMS}
    stats = dict(energy=e, delta=de, force=forces(f - f0), force_sha256=ndarray_hash(f))
    if len(new) == 4:
        stats["engine"] = new[3]
    if len(new) == 3:
        stats["engine"] = new[2]
    stats["delta_kcal_mol"] = de["total"] / 4.184
    records[name] = stats
    np.save(Path(directory) / (name + "_forces.npy"), f)
    return stats


def per_residue(s, x, atoms):
    # Evaluate each observed five-atom interaction with its own engine-loaded grid, preserving orientation.
    [src] = [f for f in s.getForces() if isinstance(f, mm.CMAPTorsionForce)]
    mini = mm.System()
    for _ in range(5):
        mini.addParticle(1)
    maps = []
    for i in range(src.getNumMaps()):
        f = mm.CMAPTorsionForce()
        n, g = src.getMapParameters(i)
        f.addMap(n, g)
        f.addTorsion(0, 0, 1, 2, 3, 1, 2, 3, 4)
        f.setForceGroup(i)
        mini.addForce(f)
        maps.append(np.asarray(g._value))
    ctx = context(mini)
    rows = []
    for j in range(src.getNumTorsions()):
        i, a, b, c, d, b2, c2, d2, e = src.getTorsionParameters(j)
        assert (b, c, d) == (b2, c2, d2)
        pos = x[[a, b, c, d, e]]
        ctx.setPositions(pos)
        val, f = state(ctx, i)
        rows.append((atoms[c].residue.idx + 1, atoms[c].residue.name, i, val, f))
    return rows, maps


def restore_maps(p):
    # Causal intervention on the atom-type key. Retain every ParmEd numeric value outside CMAP.
    lines = Path("parmed.top").read_text().splitlines()
    atomtype = next(l.split() for l in lines if l.startswith("XC "))
    center = {c.atom3.idx + 1: c.type.idx for c in p.cmaps}
    assert all(
        [c.atom1.type, c.atom2.type, c.atom3.type, c.atom4.type, c.atom5.type] == ["C", "N", "XC", "C", "N"]
        for c in p.cmaps
    )
    output = []
    section = ""
    for l in lines:
        if l.startswith("["):
            section = l.strip("[] ")
            if section == "cmaptypes":
                for t in p.cmap_types:
                    output.append(" ".join([f"ZX{t.idx}", *atomtype[1:]]))
                output += ["", "[ cmaptypes ]"]
                for t in p.cmap_types:
                    grid = [f"{val * 4.184:.12g}" for val in t.grid]
                    output.append(f"C N ZX{t.idx} C N 1 {t.resolution} {t.resolution} \\")
                    output.append(" \\\n".join(" ".join(grid[k : k + 8]) for k in range(0, len(grid), 8)))
        if section == "cmaptypes":
            continue
        if section == "atoms" and l.strip() and l.split()[0].isdigit():
            fields = l.split()
            ix = int(fields[0])
            if ix in center:
                assert fields[1] == "XC"
                fields[1] = "ZX" + str(center[ix])
                l = " ".join(fields)
        output.append(l)
    Path("restored.top").write_text("\n".join(output) + "\n")


def native_index_check():
    def section(f, s):
        part = Path(f + ".top").read_text().split("[ " + s + " ]")[1].split("[")[0]
        return [v for v in (l.split() for l in part.splitlines()) if v and v[0].isdigit()]

    a, b = [section(n, "atoms") for n in ["parmed", "native"]]
    assert len(a) == len(b)
    assert all(
        x[2] == y[2] and x[4][0] == y[4][0] and abs(float(x[6]) - float(y[6])) < 1e-6 for x, y in zip(a, b)
    )
    assert all(
        x[4] == y[4] or x[4].startswith("H") or (x[4], y[4]) in [("CD1", "CD"), ("O", "OXT"), ("OXT", "O")]
        for x, y in zip(a, b)
    )
    left, right = [
        {tuple(sorted(map(int, r[:2]))) for r in section(f, "bonds")} for f in ("parmed", "native")
    ]
    assert left == right
    swap = a[-1][4] == "OXT" and b[-1][4] == "O"
    if swap:
        assert a[-2][4] == "O" and b[-2][4] == "OXT"
    return dict(
        swap_terminal_oxygens=swap,
        same_bonds=len(left),
        same_residue_element_charge=len(a),
        name_aliases=sum(x[4] != y[4] for x, y in zip(a, b)),
    )


def protein_job(task):
    simulation()
    code, ff = task
    with at("work/protein/" + code + "/" + ff):
        p = prm.load_file("sys.prmtop")
        s, x = amber_source()
        bonds = {tuple(sorted((q.atom1.idx, q.atom2.idx))) for q in p.bonds}
        im = {tuple(w.idx for w in [q.atom1, q.atom2, q.atom3, q.atom4]) for q in p.dihedrals if q.improper}
        original = evaluate(s, x, bonds, im)
        conv = reader("parmed.top")
        reread = evaluate(conv, x, bonds, im)
        records = {}
        compare("amber", original, original, ".", records)
        compare("top_openmm", original, reread, ".", records)
        data = read("inputs.json")
        data.update(
            system=code,
            coordinates_sha256=ndarray_hash(x),
            comparisons=records,
            charge_e=round(sum(a.charge for a in p.atoms), 8),
            labels=[f"{a.residue.name}{a.residue.idx + 1}/{a.name}" for a in p.atoms],
        )
        names = ["parmed"]
        if ff == "ff19SB":
            restore_maps(p)
            names += ["restored", "native"]
            data["native_alignment"] = native_index_check()
            src, grids = per_residue(s, x, p.atoms)
            out, exported = per_residue(conv, x, p.atoms)
            data["retained_grid_indices"] = [
                int(np.argmin([np.max(abs(other - g)) for g in grids])) for other in exported
            ]
            assert all(
                np.max(abs(other - grids[i])) < 1e-6
                for i, other in zip(data["retained_grid_indices"], exported)
            )
            data["per_residue"] = []
            for (r, n, k, e, f), (r2, n2, k2, e2, f2) in zip(src, out, strict=True):
                assert (r, n) == (r2, n2)
                data["per_residue"].append(
                    dict(
                        position=r,
                        residue=n,
                        grid0=k,
                        exported_grid0=data["retained_grid_indices"][k2],
                        native=e,
                        exported=e2,
                        delta=e2 - e,
                        local_max_dF=forces(f2 - f)["max_norm"],
                    )
                )
            assert (
                abs(sum(q["delta"] for q in data["per_residue"]) - records["top_openmm"]["delta"]["cmap"])
                < 1e-5
            )
            data["wrong_cmap_count"] = sum(r["grid0"] != r["exported_grid0"] for r in data["per_residue"])
            data["cmap_only_dF"] = forces(reread[2] - original[2])
            data["non_cmap_dF"] = forces((reread[1] - original[1]) - (reread[2] - original[2]))
            restored = evaluate(reader("restored.top"), x, bonds, im)
            compare("restored_openmm", original, restored, ".", records)
        for name in names:
            ix = np.arange(len(x))
            if name == "native" and data["native_alignment"]["swap_terminal_oxygens"]:
                ix[-2:] = ix[-2:][::-1]
            vals, meta = gmx_single(
                name + ".top", x[ix], "native.gro" if name == "native" else "parmed.gro", name + "_run"
            )
            e, F = vals[0]
            compare(name + "_gmx", original, (gmx_terms(e), F[ix], meta), ".", records)
        dump("result.json", data)
        print(
            code,
            ff,
            [
                (k, round(v["delta_kcal_mol"], 6), round(v["force"]["max_norm"], 6))
                for k, v in records.items()
            ],
            flush=True,
        )
    return code, ff


def drug_panel():
    w7 = read("raw/w7_chemprop_v2_audit.json")
    p = [r for r in csv.DictReader(open("raw/w2_panel.csv")) if r["cohort"] == "FDA"]
    variants = {d["name"]: d for d in w7["microstates"] if d["primary"]}
    assert len(p) == 50 and len(variants) == 33
    result = []
    for r in p:
        for kind, s, method in [
            ("parent", r["smiles"], "panel"),
            ("state", variants.get(r["name"], {}).get("smiles"), variants.get(r["name"], {}).get("method")),
            ("macro_repeat", r["smiles"] if r["category"] == "macrocycle" else None, "second_seed"),
        ]:
            if s:
                result.append(
                    dict(
                        id=r["cid"] + "_" + kind,
                        name=r["name"],
                        cid=r["cid"],
                        category=r["category"],
                        kind=kind,
                        smiles=s,
                        source=method,
                        parent_key=r["inchi_key"],
                        seed=7311 if kind == "macro_repeat" else 1010,
                    )
                )
    assert len(result) == 89
    return result


def conformer(r):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors

    m = Chem.MolFromSmiles(r["smiles"])
    key = Chem.MolToInchiKey(m)
    if r["kind"] != "state":
        assert key == r["parent_key"]
    explicit = Chem.AddHs(m)
    conf = AllChem.ETKDGv3()
    conf.randomSeed = r["seed"]
    conf.numThreads = 1
    conf.maxIterations = 500
    ret = AllChem.EmbedMolecule(explicit, conf)
    if ret != 0:
        conf.useRandomCoords = True
        ret = AllChem.EmbedMolecule(explicit, conf)
    assert ret == 0, r["id"]
    if AllChem.MMFFHasAllMoleculeParams(explicit):
        method = "MMFF94"
        opt = AllChem.MMFFOptimizeMolecule(explicit, maxIters=1000)
    else:
        method = "UFF"
        opt = AllChem.UFFOptimizeMolecule(explicit, maxIters=1000)
    with at("work/drug/" + r["id"]):
        explicit.SetProp("_Name", r["id"])
        with Chem.SDWriter("drug.sdf") as writer:
            writer.write(explicit)
        m2 = Chem.SDMolSupplier("drug.sdf", removeHs=False)[0]
        assert m2.GetNumAtoms() == explicit.GetNumAtoms()
        dump(
            "molecule.json",
            dict(
                **r,
                input_sdf_sha256=hashfile("drug.sdf"),
                net=Chem.GetFormalCharge(m),
                smiles_sha256=sha(r["smiles"].encode()),
                atoms=explicit.GetNumAtoms(),
                mw=AllChem.CalcExactMolWt(m),
                formula=rdMolDescriptors.CalcMolFormula(m),
                input_key=key,
                sdf_key=Chem.MolToInchiKey(m2),
                embedding_exit=ret,
                random_coords=bool(conf.useRandomCoords),
                optimization=method,
                optimization_exit=opt,
            ),
        )
    return r["id"]


def shell_obabel(version):
    return (
        os.environ.get("OBABEL_NEW", "obabel") if version == "3.2" else os.environ.get("OBABEL_OLD", "obabel")
    )


def ga_run(task):
    case, via = task
    with at("work/drug/" + case):
        data = read("molecule.json")
        with at(via):
            if via == "via_mol2":
                ob_rc, _ = command(
                    [shell_obabel("3.2"), "-isdf", "../drug.sdf", "-omol2", "-O", "bridge.mol2"], "bridge"
                )
                inp, typ = "bridge.mol2", "mol2"
            else:
                ob_rc = None
                inp, typ = "../drug.sdf", "sdf"
            args = [
                "antechamber",
                "-i",
                inp,
                "-fi",
                typ,
                "-o",
                "ga.mol2",
                "-fo",
                "mol2",
                "-at",
                "gaff2",
                "-c",
                "bcc",
                "-nc",
                str(data["net"]),
                "-s",
                "2",
                "-pf",
                "n",
            ]
            ret, out = command(args, "ante", required=False, timeout=3600)
            record = dict(
                bridge_exit=ob_rc,
                antechamber_exit=ret,
                input_sha256=hashfile(inp),
                diagnostics=dict(
                    Counter(
                        re.findall(
                            r"(?i)\b(?:warning|error|fatal|failed|failure|unusual|suspicious|abnormal)\b",
                            out.lower(),
                        )
                    )
                ),
            )
            if Path("sqm.out").exists():
                sqm = Path("sqm.out").read_text(errors="replace")
                record.update(
                    sqm_sha256=hashfile("sqm.out"),
                    sqm_scf_failure=bool(re.search("SCF .*fail|SCF .*not converg", sqm, re.I)),
                    sqm_finished="Calculation Completed" in sqm,
                    sqm_convergence=[
                        s.strip()[:130]
                        for s in sqm.splitlines()
                        if re.search(r"(?:[Cc]onverg|exceeded|not reached|failed)", s) and "/" not in s
                    ][-5:],
                )
            if ret == 0 and Path("ga.mol2").exists():
                record["mol2_sha256"] = hashfile("ga.mol2")
                rc, _ = command(
                    ["parmchk2", "-i", "ga.mol2", "-f", "mol2", "-o", "lig.frcmod", "-s", "gaff2"],
                    "parmchk",
                    required=False,
                )
                record["parmchk_exit"] = rc
                if rc == 0 and Path("lig.frcmod").exists():
                    record["attention_lines"] = Path("lig.frcmod").read_text().count("ATTN")
                    record["frcmod_sha256"] = hashfile("lig.frcmod")
                    Path("leap.in").write_text(
                        "source leaprc.gaff2\nloadamberparams lig.frcmod\nlig = loadmol2 ga.mol2\ncheck lig\nsaveamberparm lig ga.prmtop ga.inpcrd\nquit\n"
                    )
                    rc, log = command(["tleap", "-f", "leap.in"], "ga_leap", required=False)
                    record["tleap_exit"] = rc
                    record["prmtop"] = hashfile("ga.prmtop") if Path("ga.prmtop").exists() else None
                    record["tleap_errors"] = len(
                        re.findall("FATAL|not found|does not have a type", log, re.I)
                    )
            dump("execution.json", record)
            print(case, via, ret, record.get("parmchk_exit"), record.get("tleap_exit"), flush=True)
    return case


def conf_all(jobs):
    get_sources()
    with ProcessPoolExecutor(jobs) as pool:
        for r in pool.map(conformer, drug_panel()):
            print(r, flush=True)


def ga_all(jobs):
    with ProcessPoolExecutor(jobs) as pool:
        cases = sorted(drug_panel(), key=lambda r: -len(r["smiles"]))
        list(
            pool.map(
                ga_run,
                [
                    (r["id"], route)
                    for r in cases
                    if r["kind"] != "macro_repeat"
                    for route in ["direct", "via_mol2"]
                ],
            )
        )


def init_off():
    simulation()
    global Chem, off, Interchange, ou, ff
    from rdkit import Chem
    import openff.toolkit as off
    from openff.interchange import Interchange
    from openff.units import unit as ou

    ff = off.ForceField("openff-2.3.0.offxml")


def off_audit(ic, data):
    xyz = ic.positions.m_as(ou.nanometer)
    x = xyz - xyz.min(axis=0) + 1.0
    s = ic.to_openmm(combine_nonbonded_forces=True, add_constrained_forces=True)
    default = ic.to_openmm()
    ic.box = np.eye(3) * float(2 * (np.ceil(np.linalg.norm(np.ptp(x, axis=0)) + 0.4) + 1.0)) * ou.nanometer
    ic.positions = x * ou.nanometer
    ic.to_gromacs("sage", decimal=10)
    nb = next(f for f in s.getForces() if isinstance(f, mm.NonbondedForce))
    assert nb.getNonbondedMethod() == mm.NonbondedForce.NoCutoff
    t = ic.topology
    bonds = {tuple(sorted([t.atom_index(b.atom1), t.atom_index(b.atom2)])) for b in t.bonds}
    # SMIRNOFF trefoils store the central atom in position 2. Resolve fused-ring ambiguities from the force collection.
    center = []
    if "ImproperTorsions" in ic.collections:
        for i in ic["ImproperTorsions"].key_map:
            center.append(tuple(sorted(i.atom_indices)))
    imp_sets = set(center)
    imp = set()
    for f in s.getForces():
        if not isinstance(f, mm.PeriodicTorsionForce):
            continue
        for j in range(f.getNumTorsions()):
            z = tuple(f.getTorsionParameters(j)[:4])
            if tuple(sorted(z)) in imp_sets and not all(
                tuple(sorted(pair)) in bonds for pair in zip(z[:3], z[1:])
            ):
                imp.add(z)
    top = Path("sage.top").read_text()
    q_scale = float(ic["Electrostatics"].scale_14)
    table_line = next(
        l for l in top.split("[ defaults ]")[1].splitlines() if l.strip() and l.split()[0].isdigit()
    )
    exported = table_line.split()[4]
    corrected = table_line.rsplit(exported, 1)[0] + str(q_scale)
    Path("qscale.top").write_text(top.replace(table_line, corrected, 1))
    original = evaluate(s, x, bonds, imp)
    default_e = evaluate(default, x, bonds, imp)
    records = {}
    compare("openff", original, original, ".", records)
    compare("openff_default", original, default_e, ".", records)
    data.update(
        atoms=len(x),
        labels=[f"{a.symbol}{i}" for i, a in enumerate(t.atoms)],
        coordinates_sha256=ndarray_hash(x),
        charge_e=[nb.getParticleParameters(i)[0]._value for i in range(len(x))],
        source_scale14=q_scale,
        exported_scale14=float(exported),
        topology_bonds=len(bonds),
        comparisons=records,
        input_gro_sha256=hashfile("sage.gro"),
        input_top_sha256=hashfile("sage.top"),
        assigned_improper_sets=len(imp_sets),
        forcefield="Sage 2.3.0",
    )
    for name in ["sage", "qscale"]:
        vals, meta = gmx_single(name + ".top", x, "sage.gro", name + "_run")
        e, F = vals[0]
        en = gmx_terms(e)
        # The .top export can group all trefoils into the periodic improper class.
        compare(name + "_gmx", original, (en, F, meta), ".", records)
    data["predicted_rounding_dE"] = original[0]["elec14"] * (float(exported) / q_scale - 1)
    data["status"] = "compared"
    return data


def off_job(case):
    with at("work/drug/" + case):
        m = Chem.SDMolSupplier("drug.sdf", removeHs=False)[0]
        data = read("molecule.json")
        data["system"] = case
        with warnings.catch_warnings(record=True) as warn:
            warnings.simplefilter("always")
            try:
                mol = off.Molecule.from_rdkit(m, allow_undefined_stereo=True, hydrogens_are_explicit=True)
                mol.name = "DRG"
                ic = Interchange.from_smirnoff(ff, [mol])
                off_audit(ic, data)
            except Exception as e:
                # Preserve the failure class. Only unsupported boron inputs are a planned negative control.
                if "B" not in [a.GetSymbol() for a in m.GetAtoms()]:
                    raise
                data.update(status="rejected", exception=type(e).__name__)
                Path("refusal.log").write_text(str(e))
            data["warning_classes"] = dict(Counter(str(x.category.__name__) for x in warn))
        dump("off.json", data)
        print(
            case,
            data["status"],
            [
                (key, round(z["delta"]["total"], 8), round(z["force"]["max_norm"], 8))
                for key, z in data.get("comparisons", {}).items()
            ],
            flush=True,
        )
    return case


def off_all(jobs):
    with ProcessPoolExecutor(jobs, initializer=init_off) as pool:
        list(pool.map(off_job, [r["id"] for r in drug_panel()]))


def complex_off():
    init_off()
    from rdkit.Chem import AllChem

    raw = Path("raw/3HTB.pdb").read_text()
    block = "\n".join(l for l in raw.splitlines() if l.startswith("HETATM") and l[17:20] == "JZ4") + "\nEND\n"
    mol = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False)
    fixed = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles("CCCc1ccccc1O"), mol)
    ligand = Chem.AddHs(fixed, addCoords=True)
    assert Chem.MolToSmiles(Chem.RemoveHs(ligand)) == "CCCc1ccccc1O"
    with at("work/complex"):
        a = app.AmberPrmtopFile("../protein/3HTB_obs/ff14SB/sys.prmtop")
        pos = app.AmberInpcrdFile("../protein/3HTB_obs/ff14SB/sys.inpcrd").positions
        with open("receptor.pdb", "w") as out:
            app.PDBFile.writeFile(a.topology, pos, out)
        topology = off.Topology.from_pdb("receptor.pdb")
        mol = off.Molecule.from_rdkit(ligand, hydrogens_are_explicit=True)
        mol.name = "JZ4"
        for i, atom in enumerate(mol.atoms):
            atom.metadata["residue_name"] = "JZ4"
            atom.metadata["residue_number"] = "164"
            atom.metadata["chain_id"] = "A"
            atom.name = atom.symbol + str(i + 1)
        topology.add_molecule(mol)
        ff_port = "ff14sb_off_impropers_0.0.4.offxml"
        blend = off.ForceField("openff-2.3.0.offxml", ff_port)
        data = dict(
            name="3HTB-JZ4",
            kind="complex",
            system="3HTB_JZ4",
            protein_ff=ff_port,
            ligand_smiles="CCCc1ccccc1O",
            receptor_sha256=hashfile("receptor.pdb"),
            pdb_sha256=PDB_SHA["3HTB"],
        )
        ic = Interchange.from_smirnoff(blend, topology)
        off_audit(ic, data)
        dump("off.json", data)
        print([(k, r["delta"]["total"], r["force"]["max_norm"]) for k, r in data["comparisons"].items()])


def wet_mdp(em=False, prod=False, seed=1010):
    d = dict(
        integrator="steep" if em else "md",
        nsteps=10000 if em else 5000 if prod else 0,
        dt=0.002 if prod else 0.0005,
        nstlist=10,
        cutoff_scheme="Verlet",
        pbc="xyz",
        rlist=1.05,
        rcoulomb=1.0,
        rvdw=1.0,
        verlet_buffer_tolerance=-1,
        coulombtype="PME",
        coulomb_modifier="None",
        vdwtype="Cut-off",
        vdw_modifier="None",
        DispCorr="no",
        pme_order=5,
        ewald_rtol=1e-6,
        fourier_nx=96,
        fourier_ny=96,
        fourier_nz=96,
        nstenergy=25 if prod else 1,
        nstcalcenergy=25 if prod else 1,
        nstxout=25 if prod else 1 if not em else 0,
        nstfout=0 if em or prod else 1,
        nstlog=100,
        constraints="h-bonds" if prod else "none",
        ld_seed=seed,
    )
    if em:
        d.update(emtol=500, emstep=0.01)
    if prod:
        d.update(
            tcoupl="v-rescale",
            tc_grps="System",
            tau_t=0.5,
            ref_t=300,
            gen_vel="yes",
            gen_temp=300,
            gen_seed=seed,
            lincs_iter=1,
            lincs_order=4,
        )
    return "".join(f"{k.lower().replace('_', '-')} = {v}\n" for k, v in d.items())


def wet_run(prefix, mdp, top, gro, rerun=None):
    Path(prefix + ".mdp").write_text(mdp)
    rc, g = command(
        [
            GMX,
            "grompp",
            "-f",
            prefix + ".mdp",
            "-p",
            top,
            "-c",
            gro,
            "-o",
            prefix + ".tpr",
            "-po",
            prefix + "_out.mdp",
        ],
        prefix + "_pre",
    )
    args = [
        GMX,
        "mdrun",
        "-s",
        prefix + ".tpr",
        "-deffnm",
        prefix,
        "-nb",
        "cpu",
        "-pme",
        "cpu",
        "-ntmpi",
        "1",
        "-ntomp",
        os.environ.get("OMP_NUM_THREADS", "1"),
        "-pin",
        "off",
        "-reprod",
    ]
    if rerun:
        args.extend(["-rerun", rerun])
    rc2, t = command(args, prefix + "_exec")
    result = dict(
        grompp_exit=rc,
        mdrun_exit=rc2,
        warnings=len(re.findall(r"(?im)^\s*WARNING\b|LINCS WARNING", g + "\n" + t)),
        mdp_sha256=hashfile(prefix + ".mdp"),
        input_top_sha256=hashfile(top),
        input_gro_sha256=hashfile(gro),
        tpr_sha256=hashfile(prefix + ".tpr"),
        edr_sha256=hashfile(prefix + ".edr"),
    )
    if "integrator = steep" in mdp:
        result["max_force"] = float(re.search(r"Maximum force\s*=\s*(\S+)", t)[1])
        assert result["max_force"] < 500
    return result


def wet_setup(ff):
    simulation()
    from scipy.special import erfcinv

    with at("work/wet/" + ff):
        shutil.copyfile("../../protein/1UBQ/amber.pdb", "amber.pdb")
        txt = f"source leaprc.protein.{ff}\nsource leaprc.water.tip3p\np = loadpdb amber.pdb\nsolvatebox p TIP3PBOX 10.0\nsaveamberparm p sys.prmtop sys.inpcrd\nquit\n"
        Path("build.in").write_text(txt)
        rc, o = command(["tleap", "-f", "build.in"], "tleap")
        assert "Errors = 0" in o
        p = prm.load_file("sys.prmtop", "sys.inpcrd")
        p.save("parmed.top", overwrite=True)
        p.save("parmed.gro", precision=10, overwrite=True)
        if ff == "ff19SB":
            restore_maps(p)
        a = app.AmberPrmtopFile("sys.prmtop")
        coords = app.AmberInpcrdFile("sys.inpcrd")
        x = np.asarray(coords.positions.value_in_unit(u.nanometer))
        box = np.asarray(coords.boxVectors.value_in_unit(u.nanometer))
        sys = a.createSystem(
            nonbondedMethod=app.PME,
            nonbondedCutoff=1 * u.nanometer,
            rigidWater=True,
            constraints=None,
            removeCMMotion=False,
        )
        sys.setDefaultPeriodicBoxVectors(*box)
        nb = next(f for f in sys.getForces() if isinstance(f, mm.NonbondedForce))
        nb.setUseDispersionCorrection(False)
        nb.setPMEParameters(float(erfcinv(1e-6)), 96, 96, 96)
        for i, f in enumerate(sys.getForces()):
            f.setForceGroup(i)
        ctx = context(sys)
        ctx.setPositions(x)
        ene, F = state(ctx)
        ee = {}
        for i, f in enumerate(sys.getForces()):
            ee[type(f).__name__] = state(ctx, i)[0]
        del ctx
        write_trr("input.trr", [x], box)
        np.save("amber_forces.npy", F)
        data = dict(
            ff=ff,
            system="1UBQ_TIP3P",
            atoms=len(x),
            box_nm=box.tolist(),
            tleap_exit=rc,
            alpha_nm=float(erfcinv(1e-6)),
            grids=[96] * 3,
            order=5,
            amber=ee,
            amber_total=ene,
            amber_force_sha256=ndarray_hash(F),
            comparisons={},
            sha256={
                f: hashfile(f)
                for f in ["sys.prmtop", "sys.inpcrd", "parmed.top", "parmed.gro", "input.trr", "build.in"]
            },
        )
        for top in ["parmed", "restored"] if ff == "ff19SB" else ["parmed"]:
            meta = wet_run(top, wet_mdp(), top + ".top", "parmed.gro", "input.trr")
            rc, _ = command(
                [GMX, "energy", "-f", top + ".edr", "-o", top + ".xvg", "-dp"],
                top + "_energy",
                " ".join(str(i) for i in range(1, 21)) + " 0\n",
            )
            keys = [
                s.split('"')[1]
                for s in Path(top + ".xvg").read_text().splitlines()
                if s.startswith("@") and ' legend "' in s
            ]
            e = dict(zip(keys, np.loadtxt(top + ".xvg", comments=("#", "@"))[1:].tolist(), strict=True))
            [(xx, force)] = list(read_trr(top + ".trr"))
            assert abs(xx - x).max() < 1e-10
            data["comparisons"][top] = dict(
                engine=meta,
                energy=e,
                delta_total=e["Potential"] - ene,
                force=forces(force - F),
                energy_exit=rc,
                force_sha256=ndarray_hash(force),
            )
            np.save(top + "_forces.npy", force)
            print(ff, top, ene, e["Potential"] - ene, forces(force - F), flush=True)
        dump("wet.json", data)


def wet_terms(ff):
    # Split the reference PME energy by charge ablation and the explicit 1-4 exception list.
    simulation()
    with at(Path("work/wet") / ff):
        raw = read("wet.json")
        a = app.AmberPrmtopFile("sys.prmtop")
        coords = app.AmberInpcrdFile("sys.inpcrd")
        x = np.asarray(coords.positions.value_in_unit(u.nanometer))
        box = np.asarray(coords.boxVectors.value_in_unit(u.nanometer))
        system = a.createSystem(
            nonbondedMethod=app.PME,
            nonbondedCutoff=1 * u.nanometer,
            rigidWater=True,
            constraints=None,
            removeCMMotion=False,
        )
        system.setDefaultPeriodicBoxVectors(*box)
        nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        nb.setUseDispersionCorrection(False)
        nb.setPMEParameters(raw["alpha_nm"], *raw["grids"])
        assert not nb.getExceptionsUsePeriodicBoundaryConditions()
        p = prm.load_file("sys.prmtop")
        imp = {tuple(y.idx for y in [d.atom1, d.atom2, d.atom3, d.atom4]) for d in p.dihedrals if d.improper}
        tors = mm.PeriodicTorsionForce()
        for f in system.getForces():
            if isinstance(f, mm.PeriodicTorsionForce):
                for i in range(f.getNumTorsions()):
                    z = f.getTorsionParameters(i)
                    if tuple(z[:4]) in imp or tuple(z[:4][::-1]) in imp:
                        tors.addTorsion(*z)
        for j in range(nb.getNumParticles()):
            q, s, e = nb.getParticleParameters(j)
            nb.setParticleParameters(j, 0.0, s, e)
        lj14 = qq14 = 0.0
        for j in range(nb.getNumExceptions()):
            i, k, q, s, e = nb.getExceptionParameters(j)
            r = np.linalg.norm(x[i] - x[k])
            a6 = (s._value / r) ** 6
            lj14 += 4 * e._value * a6 * (a6 - 1)
            qq14 += FELEC * q._value / r
            nb.setExceptionParameters(j, i, k, 0.0, s, e)
        nb.setForceGroup(21)
        tors.setForceGroup(22)
        system.addForce(tors)
        ctx = context(system)
        ctx.setPositions(x)
        all_lj = state(ctx, 21)[0]
        improper = state(ctx, 22)[0]
        ref = raw["amber"]
        en = dict(
            bond=ref["HarmonicBondForce"],
            angle=ref["HarmonicAngleForce"],
            proper=ref["PeriodicTorsionForce"] - improper,
            improper=improper,
            cmap=ref.get("CMAPTorsionForce", 0.0),
            lj14=float(lj14),
            elec14=float(qq14),
            lj=float(all_lj - lj14),
            coulomb=float(ref["NonbondedForce"] - all_lj - qq14),
            total=raw["amber_total"],
        )
        assert abs(sum(en[k] for k in TERMS[:-1]) - en["total"]) < 1e-6
        dump("terms.json", en)
        print(ff, en, flush=True)


def wet_minimize():
    os.environ["OMP_NUM_THREADS"] = "4"
    with at("work/wet/ff19SB"):
        em = wet_run("em", wet_mdp(em=True), "restored.top", "parmed.gro")
        dump("min.json", em)


def run_order(seed):
    simulation()
    os.environ["OMP_NUM_THREADS"] = "4"
    with at("work/wet/ff19SB/order" + str(seed)):
        md = wet_run("traj", wet_mdp(prod=True, seed=seed), "../restored.top", "../em.gro")
        meta = dict(seed=seed, production=md, trajectory_sha256=hashfile("traj.trr"), arms={})
        for kind in ["parmed", "restored"]:
            single = wet_mdp().replace("nstxout = 1", "nstxout = 0").replace("nstfout = 1", "nstfout = 0")
            run = wet_run(kind, single, "../" + kind + ".top", "../parmed.gro", "traj.trr")
            rc, _ = command(
                [GMX, "energy", "-dp", "-f", kind + ".edr", "-o", kind + ".xvg"],
                kind + "_energy",
                "CMAP-Dih.\nPotential\n0\n",
            )
            keys = [
                s.split('"')[1]
                for s in Path(kind + ".xvg").read_text().splitlines()
                if s.startswith("@") and ' legend "' in s
            ]
            y = np.loadtxt(kind + ".xvg", comments=("#", "@"))
            assert "CMAP Dih." in keys and "Potential" in keys, (keys, y.shape)
            meta["arms"][kind] = dict(
                engine=run, energy_exit=rc, time_ps=y[:, 0].tolist(), **dict(zip(keys, y[:, 1:].T.tolist()))
            )
        x, y = meta["arms"]["restored"], meta["arms"]["parmed"]
        assert x["time_ps"] == y["time_ps"] and len(y["time_ps"]) == 201
        assert (
            np.max(
                abs((np.array(x["Potential"]) - y["Potential"]) - (np.array(x["CMAP Dih."]) - y["CMAP Dih."]))
            )
            < 1e-6
        )
        meta.update(order_results(x, y))
        dump("order.json", meta)
        print(seed, meta["inverted_pairs"], meta["top10_replaced"], flush=True)


def order_results(x, y):
    idx = [i for i, t in enumerate(x["time_ps"]) if t > 5]
    ex = x["Potential"]
    ey = y["Potential"]
    a = sorted(idx, key=ex.__getitem__)
    b = sorted(idx, key=ey.__getitem__)
    flipped = [(i, j) for i in idx for j in idx if ex[i] < ex[j] and ey[i] > ey[j]]
    delta = [ey[i] - ex[i] for i in idx]
    return dict(
        inverted_pairs=len(flipped),
        pairs=len(idx) * (len(idx) - 1) // 2,
        top10_replaced=len(set(a[:10]) - set(b[:10])),
        largest_flip_frame_ids=list(max(flipped, key=lambda q: ex[q[1]] - ex[q[0]])) if flipped else None,
        top_frames=[a[0], b[0]],
        bias_range=[min(delta), max(delta)],
    )


def babel_run(version, s, flags=()):
    from rdkit import Chem

    p = subprocess.run(
        [shell_obabel(version), "-ismi", "-osmi", *flags],
        input=(s + "\n").encode(),
        capture_output=True,
        check=False,
    )
    raw = p.stdout.decode().strip().split()
    smiles = raw[0] if raw else ""
    unsan = Chem.MolFromSmiles(smiles, sanitize=False) if smiles else None
    m = Chem.MolFromSmiles(smiles) if smiles else None
    result = dict(
        smiles=smiles,
        input_sha256=sha((s + "\n").encode()),
        exit=p.returncode,
        stdout_sha256=sha(p.stdout),
        warnings=p.stderr.lower().count(b"warning"),
        errors=p.stderr.lower().count(b"error"),
        charge=None if unsan is None else Chem.GetFormalCharge(unsan),
        rdkit_readable=m is not None,
    )
    return result, m


def heavy_edges(m):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()}


def stereo_difference(m, out):
    if (
        out is None
        or m.GetNumAtoms() != out.GetNumAtoms()
        or heavy_edges(m) != heavy_edges(out)
        or any(x.GetAtomicNum() != y.GetAtomicNum() for x, y in zip(m.GetAtoms(), out.GetAtoms()))
    ):
        return dict(status="unaligned")
    assigned = {1, 2}
    lost = []
    inv = []
    compared = []
    new = []
    for i, (x, y) in enumerate(zip(m.GetAtoms(), out.GetAtoms())):
        u, v = int(x.GetChiralTag()), int(y.GetChiralTag())
        if u not in assigned:
            if v in assigned:
                new.append(i)
            continue
        if v not in assigned:
            lost.append(i)
            continue
        a = [n.GetIdx() for n in x.GetNeighbors()]
        order = [a.index(n.GetIdx()) for n in y.GetNeighbors()]
        odd = sum(n > w for j, n in enumerate(order) for w in order[j + 1 :]) % 2
        compared.append(i)
        if (u != v) != bool(odd):
            inv.append(i)

    def double(mol):
        return {
            tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): str(b.GetStereo())
            for b in mol.GetBonds()
            if str(b.GetStereo()) in {"STEREOE", "STEREOZ"}
        }

    a, b = double(m), double(out)

    def stereo_atoms(mol, edge):
        bond = mol.GetBondBetweenAtoms(*edge)
        ids = list(bond.GetStereoAtoms())
        return ids if bond.GetBeginAtomIdx() == edge[0] else ids[::-1]

    inverted_double = []
    for edge in a.keys() & b.keys():
        u, v = stereo_atoms(m, edge), stereo_atoms(out, edge)
        assert len(u) == len(v) == 2
        if (a[edge] != b[edge]) != bool(sum(i != j for i, j in zip(u, v)) % 2):
            inverted_double.append(edge)
    return dict(
        status="aligned",
        inverted_double0=sorted(inverted_double),
        compared_centers0=compared,
        lost0=lost,
        inverted0=inv,
        gained0=new,
        assigned_double=len(a),
        lost_double0=sorted(a.keys() - b.keys()),
        changed_EZ_label0=sorted(k for k in a.keys() & b.keys() if a[k] != b[k]),
    )


def babel_panel(data):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    s = data["smiles"]
    mol = Chem.MolFromSmiles(s)
    tagged = Chem.Mol(mol)
    for a in tagged.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    indexed = Chem.MolToSmiles(tagged, canonical=False)
    base = Chem.MolToSmiles(mol, allHsExplicit=True, canonical=False)
    match = re.search(r"\[(?:C|N)(?:H[1-3]?)?\]", base)
    result = {}
    for ver in ["3.1", "3.2"]:
        tests = {}
        for tag, flags in [("plain", []), ("pH74", ["-p", "7.4"])]:
            meta, product = babel_run(ver, s, flags)
            tracer, mp = babel_run(ver, indexed, flags + ["-xa"])
            method = "identity_checked"
            if product is not None and mp is not None:
                ids = [a.GetAtomMapNum() - 1 for a in mp.GetAtoms()]
                for a in mp.GetAtoms():
                    a.SetAtomMapNum(0)
                if sorted(ids) == list(range(mol.GetNumAtoms())) and Chem.MolToSmiles(mp) == Chem.MolToSmiles(
                    product
                ):
                    product = Chem.RenumberAtoms(mp, [ids.index(i) for i in range(len(ids))])
                    method = "map_tracer_confirmed"
            meta.update(
                alignment=method,
                tracer=tracer,
                stereo=stereo_difference(mol, product),
                exact_match=product is not None and Chem.MolToSmiles(product) == Chem.MolToSmiles(mol),
            )
            tests[tag] = meta
        tests["explicit_zero"] = {}
        if match:
            for sign in ["", "+0", "-0"]:
                x = base[: match.end() - 1] + sign + base[match.end() - 1 :]
                m = Chem.MolFromSmiles(x)
                assert m is not None and Chem.MolToSmiles(m) == Chem.MolToSmiles(mol)
                meta, _ = babel_run(ver, x)
                meta.update(input=x, expected_charge=Chem.GetFormalCharge(m), atom_token=match.group())
                tests["explicit_zero"][sign or "unsigned"] = meta
        result[ver] = tests
    with at("work/drug/" + data["id"]):
        dump("babel.json", result)


def babel_all(jobs):
    from rdkit import Chem

    data = {}
    for ver in ["3.1", "3.2"]:
        p = subprocess.run([shell_obabel(ver), "-V"], text=True, capture_output=True, check=True)
        rows = []
        for s in ("[C+0]", "[N+0]", "[CH3+0]", "[C-0]", "[C]", "[N]", "[CH3]"):
            vals, _ = babel_run(ver, s)
            rows.append(dict(input=s, expected_charge=Chem.GetFormalCharge(Chem.MolFromSmiles(s)), **vals))
        data[ver] = dict(
            version=p.stdout.strip().split(" --")[0],
            version_exit=p.returncode,
            binary_sha256=hashfile(shutil.which(shell_obabel(ver))),
            controls=rows,
        )
    dump("work/babel.json", data)
    with ProcessPoolExecutor(jobs) as pool:
        list(pool.map(babel_panel, [d for d in drug_panel() if d["kind"] != "macro_repeat"]))


def mol2_payload(path, m):
    from rdkit import Chem

    raw = Path(path).read_text()

    def block(kind):
        return [
            s.split()
            for s in raw.split("@<TRIPOS>" + kind)[1].split("@<TRIPOS>")[0].strip().splitlines()
            if s.strip()
        ]

    atoms = block("ATOM")
    assert len(atoms) == m.GetNumAtoms() and all(int(x[0]) == i + 1 for i, x in enumerate(atoms))
    xyz = np.array([r[2:5] for r in atoms], float)
    err = np.max(np.abs(xyz - m.GetConformer().GetPositions()))
    assert err < 0.0011, (path, err)
    edges = {tuple(sorted([int(x[1]) - 1, int(x[2]) - 1])): x[3] for x in block("BOND")}
    ref = {
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): "ar"
        if b.GetIsAromatic()
        else str(int(b.GetBondTypeAsDouble()))
        for b in m.GetBonds()
    }
    norm = {k: "1" if v == "am" else v for k, v in edges.items()}
    diff = [
        [i, j, ref.get((i, j)), norm.get((i, j))]
        for i, j in sorted(set(ref) | set(norm))
        if ref.get((i, j)) != norm.get((i, j))
    ]
    # Probe the bond layer alone. Keep SDF formal charges, never use MOL2 partial charges as formal charges.
    rm = Chem.RWMol(Chem.Mol(m))
    for edge in ref:
        rm.RemoveBond(*edge)
    for atom in rm.GetAtoms():
        atom.SetIsAromatic(False)
    types = {
        "1": Chem.BondType.SINGLE,
        "2": Chem.BondType.DOUBLE,
        "3": Chem.BondType.TRIPLE,
        "ar": Chem.BondType.AROMATIC,
    }
    for (i, j), typ in norm.items():
        rm.AddBond(i, j, types[typ])
    restored = rm.GetMol()
    problem = Chem.SanitizeMol(restored, catchErrors=True)
    match = None
    if not problem:
        match = Chem.MolToSmiles(restored, isomericSmiles=False) == Chem.MolToSmiles(m, isomericSmiles=False)
    return dict(
        types=[x[5] for x in atoms],
        partial_e=[float(x[8]) for x in atoms],
        max_input_component_delta_A=float(err),
        edges0=[[i, j, edges[i, j]] for i, j in sorted(edges)],
        changed_orders0=diff,
        missing_edges0=sorted(ref.keys() - edges.keys()),
        added_edges0=sorted(edges.keys() - ref.keys()),
        sanitize_with_sdf_charge=str(problem),
        sanitized_constitution_match=match,
    )


def ga_assess(data):
    from rdkit import Chem

    with at("work/drug/" + data["id"]):
        m = Chem.SDMolSupplier("drug.sdf", removeHs=False)[0]
        routes = {}
        for route in ["direct", "via_mol2"]:
            with at(route):
                rec = read("execution.json")
                routes[route] = rec
                if route == "via_mol2":
                    rec["bridge"] = mol2_payload("bridge.mol2", m)
                if Path("sqm.out").exists():
                    log = Path("sqm.out").read_text(errors="replace")
                    rec.update(
                        unsupported_element="UNSUPPORTED ELEMENT" in log,
                        geometry_converged="geometry converged" in log.lower(),
                    )
                if rec["antechamber_exit"] == 0:
                    rec["typed"] = mol2_payload("ga.mol2", m)
                    rec["charge_residual_e"] = sum(rec["typed"]["partial_e"]) - data["net"]
                    if data["status"] == "compared":
                        rec["max_abs_charge_difference_sage_e"] = max(
                            abs(i - j)
                            for i, j in zip(rec["typed"]["partial_e"], data["charge_e"], strict=True)
                        )
                    prmtop = prm.load_file("ga.prmtop")
                    rec["atom_count_tleap"] = len(prmtop.atoms)
                    rec["bond_count_tleap"] = len(prmtop.bonds)
                    rec["tleap_charge_e"] = sum(a.charge for a in prmtop.atoms)
                    rec["tleap_zero_bond_k"] = sum(b.type.k == 0 for b in prmtop.bonds)
                    rec["tleap_zero_angle_k"] = sum(a.type.k == 0 for a in prmtop.angles)
        if all("typed" in r for r in routes.values()):
            s, t = routes["direct"]["typed"], routes["via_mol2"]["typed"]
            diffs = [y - x for x, y in zip(s["partial_e"], t["partial_e"], strict=True)]
            routes["paired"] = dict(
                typed_bonds_equal=s["edges0"] == t["edges0"],
                changed_types0=[
                    i for i, (x, y) in enumerate(zip(s["types"], t["types"], strict=True)) if x != y
                ],
                max_abs_charge_diff_e=max(map(abs, diffs)),
                charge_rms_diff_e=math.sqrt(sum(x * x for x in diffs) / len(diffs)),
            )
        dump("gaff.json", routes)
        return routes


def ga_analysis():
    simulation()
    for r in drug_panel():
        if r["kind"] != "macro_repeat":
            ga_assess(read("work/drug/" + r["id"] + "/off.json"))


def ga_energy(case):
    from rdkit import Chem

    with at("work/drug/" + case):
        data = read("gaff.json")
        reference = Chem.SDMolSupplier("drug.sdf", removeHs=False)[0]
        sdf_can = Chem.MolToSmiles(Chem.RemoveHs(reference))
        xyz = reference.GetConformer().GetPositions() / 10.0
        coords = xyz - xyz.min(axis=0) + 1.0
        sqm = []
        systems = []
        for route in ["direct", "via_mol2"]:
            rec = data[route]
            with at(route):
                if route == "via_mol2":
                    reread = Chem.MolFromMol2File("bridge.mol2", removeHs=True)
                    rec["bridge"].update(
                        rdkit_mol2_read=reread is not None,
                        rdkit_exact_match=reread is not None and Chem.MolToSmiles(reread) == sdf_can,
                        rdkit_charge=Chem.GetFormalCharge(reread) if reread else None,
                    )
                if rec["antechamber_exit"] != 0:
                    continue
                z = [
                    [int(s.split()[0]), *map(float, s.split()[2:])]
                    for s in Path("sqm.in").read_text().splitlines()[5:]
                    if s.strip()
                ]
                assert len(z) == len(xyz)
                assert [x[0] for x in z] == [a.GetAtomicNum() for a in reference.GetAtoms()]
                rec["sqm_element_xyz_sha256"] = sha(canonical(z))
                sqm.append(z)
                s = app.AmberPrmtopFile("ga.prmtop").createSystem(
                    nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False
                )
                ctx = context(s)
                ctx.setPositions(coords)
                e, f = state(ctx)
                del ctx
                systems.append((e, f))
                np.save("gaff_forces.npy", f)
                rec.update(
                    potential_kJ_mol=e, force_sha256=ndarray_hash(f), coordinates_sha256=ndarray_hash(coords)
                )
        if len(systems) == 2:
            (e, f), (ex, fx) = systems
            data["paired"].update(
                sqm_element_xyz_match=sqm[0] == sqm[1], delta_total=ex - e, force=forces(fx - f)
            )
            off = read("off.json")
            if off["status"] == "compared":
                assert np.max(np.abs((coords - xyz)[0] - (coords - xyz))) < 1e-9
                data["paired"]["direct_minus_sage_kJ_mol"] = (
                    e - off["comparisons"]["openff"]["energy"]["total"]
                )
                data["paired"]["direct_minus_sage_force"] = forces(f - np.load("openff_forces.npy"))
        dump("gaff.json", data)


def ga_energies(jobs):
    with ProcessPoolExecutor(jobs, initializer=simulation) as pool:
        list(pool.map(ga_energy, [r["id"] for r in drug_panel() if r["kind"] != "macro_repeat"]))


def repeat_parmchk(task):
    case, route = task
    with at("work/drug/" + case + "/" + route):
        execution = read("execution.json")
        if execution["antechamber_exit"] != 0:
            return
        assert hashfile("ga.mol2") == execution["mol2_sha256"]
        result = dict(mol2_sha256=hashfile("ga.mol2"), initial_frcmod=execution["frcmod_sha256"], arms={})
        # Serial fresh processes within each ligand. No concurrent writers in a leaf directory.
        parm = Path(os.environ["AMBERHOME"]) / "dat/leap/parm"
        arms = [
            ("g1", ["-s", "1"], 1),
            ("p1", ["-p", str(parm / "gaff.dat")], 1),
            ("p2", ["-p", str(parm / "gaff2.dat")], 1),
            ("g2", ["-s", "2"], 8 if route == "direct" else 1),
            ("text", ["-s", "gaff2"], 32 if route == "direct" else 0),
        ]
        with at("repeat"):
            shutil.copyfile("../ga.mol2", "ga.mol2")
            for key, flags, n in arms:
                if not n:
                    continue
                values = []
                for _ in range(n):
                    Path("lig.frcmod").unlink(missing_ok=True)
                    rc, log = command(
                        ["parmchk2", "-i", "ga.mol2", "-f", "mol2", "-o", "lig.frcmod", *flags],
                        "check",
                        required=False,
                    )
                    h = hashfile("lig.frcmod") if Path("lig.frcmod").exists() else None
                    values.append(
                        dict(
                            exit=rc,
                            output_sha256=h,
                            log_sha256=sha(log.encode()),
                            warning_count=log.lower().count("warning"),
                        )
                    )
                    if h:
                        shutil.copyfile("lig.frcmod", h + ".frcmod")
                result["arms"][key] = values
            result["hashes"] = {k: v[0]["output_sha256"] for k, v in result["arms"].items() if k != "text"}
            hs = result["hashes"]
            assert all(hs.values())

            def label(h):
                if h == hs["g1"] == hs["g2"]:
                    return "indistinguishable"
                return "g1" if h == hs["g1"] else "g2" if h == hs["g2"] else "other"

            result["initial_class"] = label(result["initial_frcmod"])
            if "text" in result["arms"]:
                result["text_classes"] = dict(
                    Counter(label(q["output_sha256"]) for q in result["arms"]["text"])
                )
            result["builds"] = {}
            Path("leap.in").write_text(Path("../leap.in").read_text())
            for key in ["g1", "g2"] if route == "direct" and hs["g1"] != hs["g2"] else ["g2"]:
                h = hs[key]
                shutil.copyfile(h + ".frcmod", "lig.frcmod")
                rc, log = command(["tleap", "-f", "leap.in"], "check_leap", required=False)
                build = dict(
                    exit=rc,
                    warnings=int(re.search(r"Warnings = (\d+)", log).group(1))
                    if "Warnings =" in log
                    else None,
                    attention=Path("lig.frcmod").read_text().count("ATTN"),
                )
                result["builds"][key] = build
                if rc:
                    continue
                shutil.copyfile("ga.prmtop", key + ".prmtop")
                build["prmtop_sha256"] = hashfile("ga.prmtop")
                build["body_sha256"] = sha(b"\n".join(Path("ga.prmtop").read_bytes().splitlines()[1:]))
        dump("repeat.json", result)
    return case, route


def repeats(jobs):
    with ProcessPoolExecutor(jobs) as pool:
        for v in pool.map(
            repeat_parmchk,
            [
                (r["id"], route)
                for r in drug_panel()
                if r["kind"] != "macro_repeat"
                for route in ("direct", "via_mol2")
            ],
        ):
            if v:
                print(*v, flush=True)


def ga_system(path):
    p = app.AmberPrmtopFile(str(path))
    return p.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False
    )


def ga_control(case):
    from rdkit import Chem

    with at("work/drug/" + case):
        record = read("gaff.json")
        if "paired" not in record:
            return
        m = Chem.SDMolSupplier("drug.sdf", removeHs=False)[0]
        x = m.GetConformer().GetPositions() / 10.0
        x = x - x.min(axis=0) + 1.0
        q = read("direct/repeat.json")
        other = read("via_mol2/repeat.json")
        data = dict(
            system=case,
            ff="GAFF2",
            atoms=len(x),
            coordinates_sha256=ndarray_hash(x),
            direct=q,
            via_mol2=other,
            labels=[],
            comparisons={},
        )
        assert data["coordinates_sha256"] == record["direct"]["coordinates_sha256"]
        for name, path in [
            ("direct_numeric", "direct/repeat/g2.prmtop"),
            ("via_mol2_numeric", "via_mol2/repeat/g2.prmtop"),
            ("direct_g1_frcmod", "direct/repeat/g1.prmtop"),
        ]:
            if name == "direct_g1_frcmod" and "g1" not in q["builds"]:
                continue
            p = prm.load_file(path)
            assert len(p.atoms) == len(x) and [a.atomic_number for a in p.atoms] == [
                a.GetAtomicNum() for a in m.GetAtoms()
            ]
            bonds = {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in p.bonds}
            assert bonds == heavy_edges(m)
            imp = {
                tuple(y.idx for y in [d.atom1, d.atom2, d.atom3, d.atom4]) for d in p.dihedrals if d.improper
            }
            vals = evaluate(ga_system(path), x, bonds, imp)
            if name == "direct_numeric":
                ref = vals
                data["labels"] = [a.name for a in p.atoms]
            compare(name, ref, vals, ".", data["comparisons"])
        for name, route in [("initial_direct", "direct"), ("initial_via", "via_mol2")]:
            path = route + "/ga.prmtop"
            p = prm.load_file(path)
            im = {
                tuple(y.idx for y in [d.atom1, d.atom2, d.atom3, d.atom4]) for d in p.dihedrals if d.improper
            }
            vals = evaluate(ga_system(path), x, bonds, im)
            assert abs(vals[0]["total"] - record[route]["potential_kJ_mol"]) < 1e-6
            compare(name, ref, vals, ".", data["comparisons"])
        dump("ga_control.json", data)
        return case


def ga_rank(case):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    with at("work/drug/" + case):
        info = read("molecule.json")
        m = Chem.AddHs(Chem.MolFromSmiles(info["smiles"]))
        config = AllChem.ETKDGv3()
        config.randomSeed = 17013
        config.numThreads = 1
        config.maxIterations = 500
        ids = list(AllChem.EmbedMultipleConfs(m, numConfs=16, params=config))
        if AllChem.MMFFHasAllMoleculeParams(m):
            method = "MMFF94"
            codes = AllChem.MMFFOptimizeMoleculeConfs(m, numThreads=1, maxIters=1000)
        else:
            method = "UFF"
            codes = AllChem.UFFOptimizeMoleculeConfs(m, numThreads=1, maxIters=1000)
        X = [m.GetConformer(i).GetPositions() / 10 for i in ids]
        record = dict(
            case=case,
            method=method,
            embedded=len(ids),
            optimizer_exit=[int(r) for r, e in codes],
            optimizer_energy=[float(e) for r, e in codes],
            coordinates_sha256=ndarray_hash(X),
            seed=17013,
        )
        for label, key in [("intended", "g2"), ("alternate", "g1")]:
            ctx = context(ga_system("direct/repeat/" + key + ".prmtop"))
            energy = []
            for x in X:
                ctx.setPositions(x)
                energy.append(state(ctx)[0])
            record[label] = energy
            del ctx
        idx = [i for i, (r, e) in enumerate(codes) if r == 0]
        x, y = record["intended"], record["alternate"]
        flips = [(i, j) for i in idx for j in idx if x[i] < x[j] and y[i] > y[j]]
        record.update(ranked=len(idx), pairs=len(idx) * (len(idx) - 1) // 2, flips=len(flips))
        if idx:
            u = min(idx, key=x.__getitem__)
            v = min(idx, key=y.__getitem__)
            record.update(winners=[u, v], intended_penalty=x[v] - x[u], alternate_penalty=y[u] - y[v])
        dump("ga_rank.json", record)
        return case


def control_runs(jobs):
    with ProcessPoolExecutor(jobs, initializer=simulation) as pool:
        cases = list(pool.map(ga_control, [r["id"] for r in drug_panel() if r["kind"] != "macro_repeat"]))
        sample = []
        for case in cases:
            if not case:
                continue
            data = read("work/drug/" + case + "/ga_control.json")
            if len(data["direct"]["text_classes"]) == 2 and "direct_g1_frcmod" in data["comparisons"]:
                sample.append((data["comparisons"]["direct_g1_frcmod"]["force"]["max_norm"], case))
        rank_cases = [case for _, case in sorted(sample, reverse=True)[:10]]
        dump("work/rank_cases.json", rank_cases)
        for r in pool.map(ga_rank, rank_cases):
            print(r, flush=True)


def environment():
    import importlib.metadata as md

    base = Path(os.environ["AMBERHOME"])
    site = Path(prm.__file__).parent.parent
    flags = ["frcmod.ff19SB", "frcmod.ff14SB", "gaff.dat", "gaff2.dat"]
    files = [base / "dat/leap/parm" / f for f in flags] + [
        base / "dat/antechamber/PARMCHK.DAT",
        base / "bin/wrapped_progs/parmchk2",
        base / "bin/wrapped_progs/antechamber",
        base / "bin/teLeap",
        base / "bin/sqm",
        site / "parmed/parameters.py",
        site / "parmed/gromacs/gromacstop.py",
        site / "openforcefields/offxml/openff-2.3.0.offxml",
        site / "openff/amber_ff_ports/offxml/ff14sb_off_impropers_0.0.4.offxml",
        site / "openff/nagl_models/models/am1bcc/openff-gnn-am1bcc-1.0.0.pt",
        Path(shutil.which(GMX)),
    ]
    gmx = subprocess.run([GMX, "--version"], capture_output=True, text=True, check=True)
    assert re.search(r"Precision:\s+double", gmx.stdout)
    ff19 = (base / "dat/leap/parm/frcmod.ff19SB").read_text()
    return dict(
        python=sys.version.split()[0],
        platform="OpenMM Reference",
        versions={
            k: md.version(k)
            for k in [
                "rdkit",
                "openmm",
                "parmed",
                "openff-toolkit",
                "openff-interchange",
                "openff-nagl",
                "numpy",
                "scipy",
                "torch",
            ]
        },
        packages=[
            p.stem
            for k in ["openff-forcefields", "openff-nagl-models", "ambertools", "openff-amber-ff-ports"]
            for p in sorted((base / "conda-meta").glob(k + "-*.json"))
        ],
        resources_sha256={f.name: hashfile(f) for f in files},
        gromacs=re.search(r"GROMACS version:\s+(\S+)", gmx.stdout)[1],
        precision="double",
        gmx_version_exit=gmx.returncode,
        grid_titles=re.findall(r"(?m)^%FLAG CMAP_TITLE\s*\n([^\n]+)", ff19),
        coulomb_kJ_nm_mol_e2=FELEC,
    )


def cmaps(proteins):
    grouped = defaultdict(list)
    for d in proteins:
        if d["ff"] != "ff19SB" or d["system"] == "3HTB_obs":
            continue
        for row in d["per_residue"]:
            k = {"HIE": "HIS", "CYX": "CYS"}.get(row["residue"], row["residue"])
            grouped[k].append(row)
    return {
        k: dict(
            n=len(rows),
            wrong=sum(v["grid0"] != v["exported_grid0"] for v in rows),
            signed_kJ_mol=sum(v["delta"] for v in rows),
            mean_abs_kJ_mol=sum(abs(v["delta"]) for v in rows) / len(rows),
            largest_abs_kJ_mol=max(abs(v["delta"]) for v in rows),
            max_local_force=max(v["local_max_dF"] for v in rows),
        )
        for k, rows in sorted(grouped.items())
    }


def summarize(report):
    compared = [d for d in report["interchange"] if d["status"] == "compared"]
    tests = list(report["chemistry"].values())
    ga = [d["controlled"] for d in tests if "controlled" in d]
    repeats = [v["direct"] for v in ga]
    ranking = [v["conformer_ranking"] for v in tests if "conformer_ranking" in v]

    def extrema(ll, method):
        q = [(v["system"], v["comparisons"][method]) for v in ll if method in v["comparisons"]]
        ex = max(q, key=lambda p: abs(p[1]["delta"]["total"]))
        fx = max(q, key=lambda p: p[1]["force"]["max_norm"])
        return dict(
            n=len(q),
            max_abs_energy_system=ex[0],
            signed_at_max_kJ_mol=ex[1]["delta"]["total"],
            max_force_system=fx[0],
            max_force=fx[1]["force"]["max_norm"],
            above_1_kcal=sum(abs(r["delta_kcal_mol"]) > 1 for _, r in q),
            above_1e_5_force=sum(r["force"]["max_norm"] > 1e-5 for _, r in q),
        )

    out = dict(
        per_amino_acid=cmaps(report["proteins"]),
        openff_counts=dict(Counter(d["kind"] for d in compared)),
        sage=extrema(compared, "sage_gmx"),
        corrected=extrema(compared, "qscale_gmx"),
        max_unexplained_dE_kJ_mol=max(
            abs(d["comparisons"]["sage_gmx"]["delta"]["total"] - d["predicted_rounding_dE"]) for d in compared
        ),
        charge_zero_states=sum(d["kind"] == "state" and d["net"] == 0 for d in compared),
        input_sdf_key_changes=sum(d["sdf_key"] != d["input_key"] for d in report["interchange"]),
        gaff2_pairs=len(ga),
        babel={},
        gaff2_swapped=extrema(ga, "direct_g1_frcmod"),
        gaff2_via_mol2=extrema(ga, "via_mol2_numeric"),
        initial_direct=extrema(ga, "initial_direct"),
        gaff2_text_classes=dict(sum((Counter(r["text_classes"]) for r in repeats), Counter())),
        text_varies=sum(len(r["text_classes"]) > 1 for r in repeats),
        numeric_runs=sum(len(r["arms"]["g2"]) for r in repeats),
        numeric_varies=sum(len({v["output_sha256"] for v in r["arms"]["g2"]}) > 1 for r in repeats),
        gaff2_initial=dict(Counter(v["initial_class"] for v in repeats)),
        ga_rank=dict(
            n=len(ranking),
            flips=sum(v["flips"] for v in ranking),
            pairs=sum(v["pairs"] for v in ranking),
            winner_changes=sum(v["winners"][0] != v["winners"][1] for v in ranking if "winners" in v),
            both_margins_gt1kJ=sum(
                min(v.get("intended_penalty", 0), v.get("alternate_penalty", 0)) > 1 for v in ranking
            ),
        ),
    )
    for ver in report["babel_controls"]:
        d = [z["babel"][ver] for z in tests]
        values = {}
        for k in ["plain", "pH74"]:
            vals = [v[k] for v in d]
            checks = [u["stereo"] for u in vals if u["stereo"]["status"] == "aligned"]
            values[k] = dict(
                n=len(vals),
                exit_zero=sum(y["exit"] == 0 for y in vals),
                aligned=len(checks),
                charge_changed=sum(x["charge"] != v["net"] for x, v in zip(vals, tests)),
                exact_graph=sum(q["exact_match"] for q in vals),
                **{
                    key: sum(len(x[key]) for x in checks)
                    for key in [
                        "compared_centers0",
                        "inverted0",
                        "lost0",
                        "inverted_double0",
                        "lost_double0",
                        "changed_EZ_label0",
                    ]
                },
            )
        for s in ["unsigned", "+0", "-0"]:
            arm = [r["explicit_zero"][s] for r in d if s in r["explicit_zero"]]
            values[s] = dict(
                n=len(arm),
                charge_changed=sum(z["charge"] != z["expected_charge"] for z in arm),
                rdkit_readable=sum(z["rdkit_readable"] for z in arm),
                exit_zero_clean=sum(not z["warnings"] and not z["errors"] and z["exit"] == 0 for z in arm),
            )
        out["babel"][ver] = values
    return out


def systems(report):
    for d in report["proteins"]:
        yield "protein", d, "amber"
    for d in report["periodic"]:
        yield "periodic", d, "amber"
    for d in [*report["interchange"], report["complex"]]:
        yield "openff", d, "openff"
    for k, v in sorted(report["chemistry"].items()):
        if "controlled" in v:
            yield "gaff", v["controlled"], "direct_numeric"


def compare_rows(report):
    for family, d, ref in systems(report):
        obs = d.get("comparisons", {})
        for method in [ref, *sorted(set(obs) - {ref})]:
            r = obs.get(method, {})
            eng = r.get("engine", {})
            e = r.get("energy", {})
            de = r.get("delta", {})
            if family == "periodic":
                e = (
                    d["amber_terms"]
                    if method == ref
                    else {
                        **dict.fromkeys(TERMS, 0.0),
                        **{GMX_TERMS[k]: v for k, v in e.items() if k in GMX_TERMS},
                    }
                )
                if method != ref:
                    e["coulomb"] += r["energy"]["Coul. recip."]
                de = {k: e[k] - d["amber_terms"][k] for k in TERMS}
            force = r.get("force", {})
            if family == "periodic" and method == ref:
                force = dict(max_norm=0.0, rms_norm=0.0, component_rmse=0.0)
            yield dict(
                family=family,
                system=d["system"],
                label=d.get("name", d["system"]),
                ff=d.get("ff", "Sage 2.3.0"),
                status=d.get("exception", "compared"),
                reference=ref,
                method=method,
                atoms=d["atoms"],
                grompp_exit=eng.get("grompp_exit"),
                mdrun_exit=eng.get("mdrun_exit"),
                energy_exit=eng.get("energy_exit", r.get("energy_exit")),
                gmx_warnings=eng.get("warnings"),
                **{k + "_kJ_mol": e.get(k) for k in TERMS},
                **{"delta_" + k + "_kJ_mol": de.get(k) for k in TERMS},
                delta_total_kcal_mol=de["total"] / 4.184 if de else None,
                **{k: force.get(k) for k in ["max_norm", "rms_norm", "component_rmse", "max_atom0"]},
                force_sha256=r.get("force_sha256", d.get("amber_force_sha256")),
                input_xyz_sha256=d.get("coordinates_sha256"),
            )


def vector_blocks(report):
    for family, d, ref in systems(report):
        if d.get("status") == "rejected":
            continue
        if family == "protein":
            folder = Path("work/protein") / d["system"] / d["ff"]
        elif family == "periodic":
            folder = Path("work/wet") / d["ff"]
        elif d.get("kind") == "complex":
            folder = Path("work/complex")
        else:
            folder = Path("work/drug") / d["system"]
        for method in [ref, *sorted(set(d["comparisons"]) - {ref})]:
            rec = d["comparisons"].get(method)
            checksum = d["amber_force_sha256"] if rec is None else rec["force_sha256"]
            key = (d["system"], d.get("ff", "Sage 2.3.0"), method)
            yield (
                key,
                d["atoms"],
                folder / (method + "_forces.npy"),
                method == ref,
                checksum,
                rec["force"] if rec else None,
            )


def write_vectors(file, report):
    with file.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["system", "ff", "method", "atom0", "fx", "fy", "fz"])
        for key, n, path, _, checksum, _ in vector_blocks(report):
            arr = np.load(path, allow_pickle=False)
            assert arr.shape == (n, 3) and ndarray_hash(arr) == checksum
            writer.writerows([*key, i, *map(float, v)] for i, v in enumerate(arr))


def assemble(dest):
    simulation()
    from rdkit import Chem

    get_sources()
    proteins = []
    periodic = []
    for ff in ("ff14SB", "ff19SB"):
        for code in PROTEINS:
            folder = Path("work/protein") / code / ff
            d = read(folder / "result.json")
            x = np.asarray(
                app.AmberInpcrdFile(str(folder / "sys.inpcrd")).positions.value_in_unit(u.nanometer)
            )
            x = x - x.min(axis=0) + 1.0
            assert ndarray_hash(x) == d["coordinates_sha256"]
            d["coordinates_nm"] = x.tolist()
            if ff == "ff19SB":
                d["sha256"]["restored.top"] = hashfile(folder / "restored.top")
                p = prm.load_file(str(folder / "sys.prmtop"))
                try:
                    prm.parameters.ParameterSet.from_structure(p, allow_unequal_duplicates=False)
                except prm.exceptions.ParameterError as e:
                    d["strict_parameter_check"] = str(e)
                else:
                    raise AssertionError("strict parameter extraction did not detect unequal keys")
            proteins.append(d)
        wet = Path("work/wet") / ff
        entry = read(wet / "wet.json")
        entry["amber_terms"] = read(wet / "terms.json")
        w = prm.load_file(str(wet / "sys.prmtop"))
        entry["labels"] = [f"{a.residue.name}{a.residue.idx + 1}/{a.name}" for a in w.atoms]
        xyz = np.asarray(app.AmberInpcrdFile(str(wet / "sys.inpcrd")).positions.value_in_unit(u.nanometer))
        entry.update(coordinates_sha256=ndarray_hash(xyz), coordinates_nm=xyz.tolist())
        periodic.append(entry)
    report = dict(
        schema="w10-ff-v1",
        environment=environment(),
        inputs=PUBLIC,
        proteins=proteins,
        periodic=periodic,
        conventions=dict(
            energy="kJ/mol",
            force="kJ/mol/nm",
            coordinates="nm",
            delta="method minus reference",
            indices="zero based except residue positions and PDB numbering",
        ),
        order_replay=[read(f"work/wet/ff19SB/order{seed}/order.json") for seed in (1010, 2020, 3030)],
        minimization=read("work/wet/ff19SB/min.json"),
        complex=read("work/complex/off.json"),
        interchange=[],
        babel_controls=read("work/babel.json"),
        chemistry={},
    )
    selected = read("work/rank_cases.json")
    for mol in drug_panel():
        key = mol["id"]
        folder = Path("work/drug") / key
        d = read(folder / "off.json")
        assert d["input_sdf_sha256"] == hashfile(folder / "drug.sdf")
        embedded = Chem.SDMolSupplier(str(folder / "drug.sdf"), removeHs=True)[0]
        d["embedding_stereo"] = stereo_difference(Chem.MolFromSmiles(d["smiles"]), embedded)
        report["interchange"].append(d)
        if d["kind"] != "macro_repeat":
            ga = read(folder / "gaff.json")
            rec = dict(net=d["net"], babel=read(folder / "babel.json"), gaff=ga)
            if "paired" in ga:
                rec["controlled"] = read(folder / "ga_control.json")
                rec["controlled"]["name"] = d["name"]
                xyz = (
                    Chem.SDMolSupplier(str(folder / "drug.sdf"), removeHs=False)[0]
                    .GetConformer()
                    .GetPositions()
                    / 10.0
                )
                xyz = xyz - xyz.min(axis=0) + 1.0
                assert ndarray_hash(xyz) == rec["controlled"]["coordinates_sha256"]
                rec["controlled"]["coordinates_nm"] = xyz.tolist()
                if key in selected:
                    rec["conformer_ranking"] = read(folder / "ga_rank.json")
            report["chemistry"][key] = rec
        if d["status"] == "compared":
            [(x, _)] = list(read_trr(folder / "sage_run.trr"))
            assert ndarray_hash(x) == d["coordinates_sha256"]
            d["coordinates_nm"] = x.tolist()
            if d["kind"] != "macro_repeat":
                rec["max_sage_gaff_input_difference_nm"] = float(np.max(abs(x - xyz)))
                assert rec["max_sage_gaff_input_difference_nm"] < 1e-12
    [(x, _)] = list(read_trr("work/complex/sage_run.trr"))
    assert ndarray_hash(x) == report["complex"]["coordinates_sha256"]
    report["complex"]["coordinates_nm"] = x.tolist()
    report["summary"] = summarize(report)
    table(dest / TABLE, list(compare_rows(report)))
    write_vectors(dest / VECTORS, report)
    report["csv_sha256"] = {k: hashfile(dest / k) for k in (TABLE, VECTORS)}
    dump(dest / REPORT, report)


def close(x, y):
    assert math.isclose(x, y, abs_tol=1e-8, rel_tol=1e-10), (x, y)


def verify_vectors(path, data):
    with path.open() as f:
        it = csv.reader(f)
        assert next(it) == ["system", "ff", "method", "atom0", "fx", "fy", "fz"]
        total = 0
        for key, n, _, first, expected, stats in vector_blocks(data):
            if first:
                base = []
            sums = []
            h = hashlib.sha256()
            for i in range(n):
                row = next(it)
                assert tuple(row[:3]) == key and int(row[3]) == i
                val = tuple(map(float, row[4:]))
                h.update(struct.pack("<ddd", *val))
                if first:
                    base.append(val)
                sums.append(sum((u - v) ** 2 for u, v in zip(val, base[i])))
            assert h.hexdigest() == expected, key
            if stats:
                close(math.sqrt(max(sums)), stats["max_norm"])
                close(math.sqrt(math.fsum(sums) / n), stats["rms_norm"])
                close(math.sqrt(math.fsum(sums) / (3 * n)), stats["component_rmse"])
                close(math.sqrt(sums[stats["max_atom0"]]), stats["max_norm"])
            total += n
        assert next(it, None) is None
    return total


def verify_repeats(r):
    h = r["hashes"]
    assert h["g1"] == h["p1"] and h["g2"] == h["p2"]
    assert r["initial_frcmod"] in set(h.values())
    for key, arm in r["arms"].items():
        for trial in arm:
            assert trial["exit"] == 0 and trial["warning_count"] == 0
            if key == "text":
                assert trial["output_sha256"] in set(h.values())
            else:
                assert trial["output_sha256"] == h[key]
    if "text" in r["arms"]:
        assert len(r["arms"]["text"]) == 32 and len(r["arms"]["g2"]) == 8
        counts = Counter(
            (
                "indistinguishable"
                if h["g1"] == h["g2"]
                else "g1"
                if trial["output_sha256"] == h["g1"]
                else "g2"
            )
            for trial in r["arms"]["text"]
        )
        assert dict(counts) == r["text_classes"]
    assert all(v["exit"] == 0 and v["attention"] == 0 for v in r["builds"].values())


def verify(dest):
    data = read(dest / REPORT)
    assert data["inputs"] == json.loads(canonical(PUBLIC))
    assert len(data["environment"]["grid_titles"]) == 16 and data["environment"]["gromacs"] == "2026.4"
    for name in (TABLE, VECTORS):
        assert hashfile(dest / name) == data["csv_sha256"][name]
    with (dest / TABLE).open() as f:
        reader = csv.DictReader(f)
        for r, expected in zip(reader, compare_rows(data), strict=True):
            assert r == {k: "" if v is None else str(v) for k, v in expected.items()}, (
                r["system"],
                r["method"],
            )
    n = verify_vectors(dest / VECTORS, data)
    assert len(data["proteins"]) == 8 and len(data["periodic"]) == 2
    for family, d, ref in systems(data):
        if d.get("status") == "rejected":
            assert d["exception"] == "UnassignedBondError"
            continue
        assert len(d["labels"]) == d["atoms"] == len(d["coordinates_nm"])
        assert (
            sha(b"".join(struct.pack("<3d", *xyz) for xyz in d["coordinates_nm"])) == d["coordinates_sha256"]
        )
        if family == "periodic":
            close(d["amber_total"], sum(d["amber"].values()))
            close(d["amber_total"], sum(d["amber_terms"][k] for k in TERMS[:-1]))
            for item in d["comparisons"].values():
                assert (
                    item["engine"]["mdrun_exit"] == item["engine"]["grompp_exit"] == item["energy_exit"] == 0
                )
                close(item["delta_total"], item["energy"]["Potential"] - d["amber_total"])
            continue
        for name, rec in d["comparisons"].items():
            e = rec["energy"]
            assert abs(e["total"] - sum(e[k] for k in TERMS[:-1])) < 2e-5
            for term in TERMS:
                close(rec["delta"][term], e[term] - d["comparisons"][ref]["energy"][term])
            close(rec["delta_kcal_mol"], rec["delta"]["total"] / 4.184)
            if name.endswith("_gmx"):
                engine = rec["engine"]
                assert engine["grompp_exit"] == engine["mdrun_exit"] == engine["energy_exit"] == 0
        if family == "protein" and d["ff"] == "ff19SB":
            assert d["pdb2gmx_exit"] == d["tleap_exit"] == 0
            assert len(d["retained_grid_indices"]) == 1 and d["amber_maps"] > 1
            assert d["strict_parameter_check"].startswith("Unequal CMAP")
            q = d["per_residue"]
            assert len(q) == d["amber_cmaps"]
            assert d["wrong_cmap_count"] == sum(t["grid0"] != t["exported_grid0"] for t in q)
            for t in q:
                close(t["delta"], t["exported"] - t["native"])
            assert abs(d["comparisons"]["top_openmm"]["delta"]["cmap"] - sum(t["delta"] for t in q)) < 1e-5
            assert abs(d["comparisons"]["restored_gmx"]["delta"]["total"]) < 0.001
            assert abs(d["comparisons"]["native_gmx"]["delta_kcal_mol"]) < 0.002
        elif family == "openff":
            close(
                d["predicted_rounding_dE"],
                d["comparisons"]["openff"]["energy"]["elec14"]
                * (d["exported_scale14"] / d["source_scale14"] - 1),
            )
            assert abs(d["comparisons"]["qscale_gmx"]["delta"]["total"]) < 1e-5
    for trial in data["order_replay"]:
        x, y = [trial["arms"][name] for name in ["restored", "parmed"]]
        assert x["time_ps"] == y["time_ps"] and trial["pairs"] == 4950
        assert (
            max(
                abs((i - j) - (k - l))
                for i, j, k, l in zip(x["Potential"], y["Potential"], x["CMAP Dih."], y["CMAP Dih."])
            )
            < 1e-6
        )
        for k, v in order_results(x, y).items():
            assert trial[k] == v
    assert len(data["chemistry"]) == 83 and len(data["interchange"]) == 89
    for test in data["chemistry"].values():
        for d in test["babel"].values():
            for arm in d["explicit_zero"].values():
                assert arm["input_sha256"] == sha((arm["input"] + "\n").encode())
        ga = test["gaff"]
        if "controlled" in test:
            c = test["controlled"]
            for route in ("direct", "via_mol2"):
                d = ga[route]
                assert d["antechamber_exit"] == d["parmchk_exit"] == d["tleap_exit"] == 0
                assert d["sqm_finished"] and d["geometry_converged"] and not d["sqm_scf_failure"]
                assert (
                    c[route]["mol2_sha256"] == d["mol2_sha256"]
                    and c[route]["initial_frcmod"] == d["frcmod_sha256"]
                )
                verify_repeats(c[route])
            assert ga["paired"]["typed_bonds_equal"] and not ga["paired"]["changed_types0"]
        else:
            for route in ("direct", "via_mol2"):
                assert ga[route]["antechamber_exit"] == 1 and ga[route]["unsupported_element"]
        if "conformer_ranking" in test:
            m = test["conformer_ranking"]
            active = [i for i, v in enumerate(m["optimizer_exit"]) if v == 0]
            x = m["intended"]
            y = m["alternate"]
            assert m["flips"] == sum(x[i] < x[j] and y[i] > y[j] for i in active for j in active)
            if active:
                assert m["winners"] == [min(active, key=a.__getitem__) for a in [x, y]]
    assert data["summary"] == summarize(data)
    summary = data["summary"]
    assert len(summary["per_amino_acid"]) == 20 and summary["gaff2_pairs"] == 80
    assert summary["openff_counts"] == {"parent": 47, "state": 33, "macro_repeat": 6}
    print(
        f"PASS W10-A | 8 dry and 2 periodic systems | 86 Sage ligands and 1 complex | 80 GAFF2 pairs | {n:,} atom force vectors"
    )


def witness():
    # One exact CMAP contrast plus the original prednisone option-selection test.
    get_sources({"1UBQ.pdb", "w2_panel.csv", "w7_chemprop_v2_audit.json"})
    prepare_protein("1UBQ")
    for ff_name in ["ff14SB", "ff19SB"]:
        protein_job(("1UBQ", ff_name))
    mol = next(r for r in drug_panel() if r["id"] == "5865_parent")
    conformer(mol)
    ga_run((mol["id"], "direct"))
    repeat_parmchk((mol["id"], "direct"))
    item = read("work/drug/5865_parent/direct/repeat.json")
    print(
        "Prednisone option outputs",
        item["text_classes"],
        "numeric 2 distinct outputs",
        len({t["output_sha256"] for t in item["arms"]["g2"]}),
    )


STAGES = ["sources", "protein", "wet", "drugs", "interchange", "gaff", "assemble"]


def execute(stage, jobs):
    if stage == "sources":
        get_sources()
    elif stage == "protein":
        with ProcessPoolExecutor(min(4, jobs)) as pool:
            list(pool.map(prepare_protein, PROTEINS))
            list(pool.map(protein_job, [(code, ff) for code in PROTEINS for ff in ("ff14SB", "ff19SB")]))
    elif stage == "wet":
        with ProcessPoolExecutor(min(3, jobs)) as pool:
            list(pool.map(wet_setup, ["ff14SB", "ff19SB"]))
            list(pool.map(wet_terms, ["ff14SB", "ff19SB"]))
            pool.submit(wet_minimize).result()
            list(pool.map(run_order, [1010, 2020, 3030]))
    elif stage == "drugs":
        conf_all(jobs)
        babel_all(jobs)
    elif stage == "interchange":
        with ProcessPoolExecutor(1) as proc:
            proc.submit(complex_off).result()
        off_all(min(jobs, 10))
    elif stage == "gaff":
        ga_all(jobs)
        ga_analysis()
        ga_energies(jobs)
        repeats(jobs)
        control_runs(jobs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--verify",
        nargs="?",
        const="",
        metavar="DIR",
        help="Check a local W10 evidence directory using only the standard library",
    )
    mode.add_argument(
        "--run", action="store_true", help="Run the public CPU experiment and assemble the results"
    )
    mode.add_argument(
        "--stage", choices=STAGES + ["witness"], help="Run one stage in an existing scratch tree"
    )
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--evidence", type=Path, default=ROOT / "evidence/codex_w10")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires Python assertions enabled")
    dest = (Path(args.verify) if args.verify else args.evidence).resolve()
    if not args.run and not args.stage:
        verify(dest)
        return
    if not args.work or args.jobs < 1:
        parser.error("Supply --work DIR and positive --jobs for live stages")
    args.work.mkdir(exist_ok=True, parents=True)
    os.chdir(args.work)
    for folder in ["work", "raw"]:
        Path(folder).mkdir(exist_ok=True)
    os.environ.update(
        CUDA_VISIBLE_DEVICES="",
        HIP_VISIBLE_DEVICES="",
        GMX_DISABLE_GPU_DETECTION="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        OPENMM_CPU_THREADS="1",
    )
    for stage in STAGES if args.run else [args.stage]:
        if stage == "witness":
            witness()
        elif stage == "assemble":
            dest.mkdir(exist_ok=True, parents=True)
            assemble(dest)
            verify(dest)
        else:
            execute(stage, args.jobs)


if __name__ == "__main__":
    main()
