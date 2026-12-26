"""Fill two internal 5X1V breaks using the aligned C protomer in the same crystal."""

import json, hashlib, subprocess as sp, os
from pathlib import Path as P
from openmm import (
    app,
    unit,
    Platform,
    CustomExternalForce,
    Context,
    VerletIntegrator,
    LocalEnergyMinimizer,
)
import numpy as np


def check(cmd, log):
    with open(log, "w") as f:
        sp.run(cmd, stdout=f, stderr=sp.STDOUT, check=True)


def build():
    out = P("work/receptor")
    out.mkdir(parents=True, exist_ok=True)
    source = P("raw/5X1V.pdb")
    lines = source.read_text().splitlines()
    data = {}
    abc = "ACDEFGHIKLMNPQRSTVWY"
    code = dict(
        zip(
            "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
            abc,
        )
    )
    xyz = lambda l: np.array([float(l[j : j + 8]) for j in [30, 38, 46]])
    ccd = np.array(
        [xyz(l) for l in lines if l[:6] == "HETATM" and l[17:22] == "7XX A" and l[16] in " A"]
    )
    assert len(ccd) == 19
    for l in lines:
        if l[:6] == "ATOM  " and l[21] in "ABC" and l[16] in " A":
            data[l[21], int(l[22:26]), l[12:16].strip()] = l[:16] + " " + l[17:]
    p = {k: xyz(l) for k, l in data.items()}
    seq = "".join(code[data["C", i, "CA"][17:20]] for i in range(14, 532))
    gap = {}
    built = []
    added = set()
    for c, s, e in [("A", 187, 192), ("B", 125, 129)]:
        assert [i for i in range(14, 532) if (c, i, "CA") not in p] == list(range(s, e + 1))
        ix = [(i, n) for i in [*range(s - 3, s), *range(e + 1, e + 4)] for n in ["N", "CA", "C", "O"]]
        a, b = [np.array([p[k, i, n] for i, n in ix]) for k in ("C", c)]
        u, d, v = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
        M = u @ v
        assert np.linalg.det(M) > 0
        T = lambda t: (t - a.mean(0)) @ M + b.mean(0)
        d1 = p[c, s - 1, "C"] - T(p["C", s - 1, "C"])
        d2 = p[c, e + 1, "N"] - T(p["C", e + 1, "N"])
        gap[c] = dict(
            start=s, end=e, donor="C", flank_rmsd_A=float(np.sqrt(((T(a) - b) ** 2).sum(1).mean()))
        )
        for i in range(14, 532):
            donor = "C" if s <= i <= e else c
            assert code[data[donor, i, "CA"][17:20]] == seq[i - 14]
            for (ch, r, n), l in data.items():
                if ch == donor and r == i:
                    if donor == "C":
                        added.add((c, r))
                        w = (i - s) / (e - s)
                        x = T(p[ch, r, n]) + (1 - w) * d1 + w * d2
                        l = l[:21] + c + l[22:30] + "".join(f"{t:8.3f}" for t in x) + l[54:]
                    built.append(l[:6] + f"{len(built) + 1:5d}" + l[11:])
        built.append("TER")
    os.chdir(out)
    P("model.pdb").write_text("\n".join(built + ["END", ""]))
    P("build.in").write_text(
        "source leaprc.protein.ff14SB\nr = loadpdb model.pdb\ncheck r\nsaveamberparm r test.prmtop test.inpcrd\nquit\n"
    )
    check(["tleap", "-f", "build.in"], "leap.stdout")
    parm = app.AmberPrmtopFile("test.prmtop")
    pos = app.AmberInpcrdFile("test.inpcrd").positions
    system = parm.createSystem(
        nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1 * unit.nanometer, constraints=None
    )
    assert len(list(parm.topology.residues())) == 1036
    restraint = CustomExternalForce("0.5*k*((x-a)^2+(y-b)^2+(z-c)^2)")
    for name in ["a", "b", "c", "k"]:
        restraint.addPerParticleParameter(name)
    arrays = pos.value_in_unit(unit.nanometer)
    for a in parm.topology.atoms():
        if a.element.symbol == "H":
            continue
        i = a.residue.index
        if ("AB"[i // 518], i % 518 + 14) not in added:
            system.setParticleMass(a.index, 0)
        else:
            restraint.addParticle(a.index, [*arrays[a.index], 1000])
    system.addForce(restraint)
    ctx = Context(system, VerletIntegrator(0.001), Platform.getPlatformByName("CPU"), {"Threads": "6"})
    ctx.setPositions(pos)
    energy = (
        lambda: ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    e0 = energy()
    LocalEnergyMinimizer.minimize(ctx, tolerance=15, maxIterations=300)
    e1 = energy()
    new = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    assert np.isfinite(new).all() and e1 < e0
    mapped = {}
    for a, x in zip(parm.topology.atoms(), new, strict=True):
        i = a.residue.index
        mapped["AB"[i // 518], i % 518 + 14, a.name] = x
    contacts = {}
    for c in "AB":
        q = [np.linalg.norm(mapped[c, i, "C"] - mapped[c, i + 1, "N"]) for i in range(14, 531)]
        assert max(q) < 1.6 and min(q) > 1.1
        gap[c].update(
            peptide_min_A=float(min(q)),
            peptide_max_A=float(max(q)),
            min_modelled_heavy_to_7XX_A=float(
                min(
                    np.linalg.norm(ccd - x, axis=1).min()
                    for (ch, r, n), x in mapped.items()
                    if (ch, r) in added and ch == c and not n.startswith("H")
                )
            ),
        )
        contacts[c] = sorted(
            {
                int(l[22:26])
                for l in built
                if l[:4] == "ATOM" and l[21] == c and np.min(np.linalg.norm(xyz(l) - ccd, axis=1)) <= 5.0
            }
        )
    heavy = []
    for l in built:
        if l == "TER":
            heavy.append(l)
        else:
            key = (l[21], int(l[22:26]), l[12:16].strip())
            v = mapped[key]
            if key[:2] not in added:
                assert np.linalg.norm(v - xyz(l)) < 0.003
            heavy.append(l[:30] + "".join(f"{t:8.3f}" for t in v) + l[54:])
    P("receptor.pdb").write_text("\n".join(heavy + ["END", ""]))
    with open("protonated.pdb", "w") as fh:
        app.PDBFile.writeFile(parm.topology, new * unit.angstrom, fh)
    check(
        [
            str(P(os.environ["DOCK"]).with_name("mk_prepare_receptor.py")),
            "--read_pdb",
            "receptor.pdb",
            "-o",
            "receptor",
            "-p",
        ],
        "meeko.log",
    )
    n = len({l[21:27] for l in P("receptor.pdbqt").read_text().splitlines() if l.startswith("ATOM")})
    assert n == 1036, n
    summary = dict(
        pdb="5X1V",
        chains="AB",
        residues_per_chain=len(seq),
        sequence=seq,
        repairs=gap,
        contacts_5A=contacts,
        center_A=ccd.mean(axis=0).round(6).tolist(),
        tleap_atoms=len(new),
        prmtop_sha256=hashlib.sha256(P("test.prmtop").read_bytes()).hexdigest(),
        ff14SB_restrained_kJ_mol=[e0, e1],
        sha256={
            f: hashlib.sha256(P(f).read_bytes()).hexdigest()
            for f in ["model.pdb", "receptor.pdb", "protonated.pdb", "receptor.pdbqt"]
        },
    )
    P("receptor.json").write_text(json.dumps(summary, indent=2))
    print(summary)


if __name__ == "__main__":
    build()
