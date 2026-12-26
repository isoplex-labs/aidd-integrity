"""Build wet GROMACS inputs. All measurements use a fixed seed per cohort member."""

import re, hashlib, sys, os, json, subprocess as sp
from pathlib import Path as P
import numpy as np


def digest(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(cmd, name, stdin=""):
    with open(name + ".out", "w") as fh:
        proc = sp.run(
            [os.environ["GMX"], *cmd.split()], input=stdin, text=True, stdout=fh, stderr=sp.STDOUT
        )
    if proc.returncode:
        print(P(name + ".out").read_text()[-1500:])
        raise RuntimeError((P.cwd().name, name, proc.returncode))


def read(name):
    return json.loads(P(name).read_text())


def dump(name, obj):
    P(name).write_text(json.dumps(obj, indent=2, allow_nan=False))


def seed(key):
    return int(hashlib.sha256(("12012|md|" + key).encode()).hexdigest()[:7], 16)


def top():
    a = P("protein.top").read_text()
    b = P("ligand.top").read_text()
    assert re.search(r"\[ molecules \][^[]*system1\s+2\b", a)
    assert re.search(r"\[ molecules \][^[]*LIG\s+1\b", b)
    fields = lambda t, x, y: t.split("[ " + x + " ]", 1)[1].split("[ " + y + " ]", 1)[0]
    defaults = []
    for v in (a, b):
        txt = fields(v, "defaults", "atomtypes")
        w = next(l.split() for l in txt.splitlines() if l.strip() and not l.lstrip().startswith(";"))
        assert w[:3] == ["1", "2", "yes"] and float(w[3]) == 0.5 and abs(float(w[4]) - 5 / 6) < 1e-6
        defaults.append(w)
    at = fields(a, "atomtypes", "moleculetype") + fields(b, "atomtypes", "moleculetype")
    protein = fields(a, "moleculetype", "system")
    ligand = fields(b, "moleculetype", "system")
    # Use Amber TIP3P OW/HW LJ and SETTLE geometry. Ion Rmin/2 and epsilon from frcmod.ionsjc_tip3p.
    text = "[ defaults ]\n1 2 yes 0.5 0.8333333333333333\n\n[ atomtypes ]\n" + at
    text += "OW12 8 16.0000 0 A 0.315061 0.636386\nHW12 1 1.0080 0 A 0 0\n"
    for name, num, mass, r, e in [
        ("SOD12", 11, 22.99, 1.369, 0.0874393),
        ("CLA12", 17, 35.45, 2.513, 0.0355910),
    ]:
        text += f"{name} {num} {mass} 0 A {0.2 * r / (2 ** (1 / 6)):.12f} {e * 4.184:.12f}\n"
    text += (
        "\n[ moleculetype ]\n"
        + protein
        + "\n[ moleculetype ]\n"
        + ligand
        + """
[ moleculetype ]
SOL 2
[ atoms ]
1 OW12 1 SOL OW 1 -0.834 16.0000
2 HW12 1 SOL HW1 1 0.417 1.008
3 HW12 1 SOL HW2 1 0.417 1.008
#ifdef WARM_WATER
[ bonds ]
1 2 1 0.09572 502416.0
1 3 1 0.09572 502416.0
[ angles ]
2 1 3 1 104.52 628.02
#else
[ settles ]
1 1 0.09572 0.15139
[ exclusions ]
1 2 3
2 1 3
3 1 2
#endif

[ moleculetype ]
NA 1
[ atoms ]
1 SOD12 1 NA NA 1 1.0 22.99
[ moleculetype ]
CL 1
[ atoms ]
1 CLA12 1 CL CL 1 -1.0 35.45
[ system ]
PKM2 AB + LIG in TIP3P
[ molecules ]
system1  2
LIG      1
"""
    )
    P("wet.top").write_text(text)
    return defaults


def mdp(st, key, phase, steps=None):
    dt = 2
    opt = dict(
        integrator="md",
        dt=dt / 1000,
        nsteps=220000 // dt if steps is None else steps,
        cutoff_scheme="Verlet",
        pbc="xyz",
        nstlist=50,
        verlet_buffer_tolerance=0.005,
        rcoulomb=1.0,
        coulombtype="PME",
        fourierspacing=0.12,
        pme_order=4,
        vdwtype="Cut-off",
        rvdw=1.0,
        vdw_modifier="Potential-switch",
        rvdw_switch=0.9,
        DispCorr="EnerPres",
        constraints="h-bonds",
        constraint_algorithm="lincs",
        lincs_order=6,
        lincs_iter=2,
        lincs_warnangle=30,
        tcoupl="v-rescale",
        tc_grps="System",
        tau_t=1,
        ref_t=300,
        pcoupl="no",
        gen_vel="yes",
        gen_seed=seed(key),
        gen_temp=300,
        ld_seed=seed(key) + 1,
        mass_repartition_factor=3 if st == "A" or phase == "mass" else 1,
        nstxout_compressed=2000 // dt,
        compressed_x_grps="Solute",
        compressed_x_precision=1000,
        nstenergy=200 // dt,
        nstcalcenergy=200 // dt,
        nstlog=2000 // dt,
    )
    if phase == "mass":
        opt.update(gen_vel="no", nsteps=0)
    if phase == "em":
        opt = dict(
            integrator="steep",
            emtol=500,
            emstep=0.01,
            nsteps=15000 if steps is None else steps,
            cutoff_scheme="Verlet",
            pbc="xyz",
            nstlist=10,
            rcoulomb=1,
            coulombtype="PME",
            fourierspacing=0.12,
            pme_order=4,
            vdwtype="Cut-off",
            rvdw=1,
            vdw_modifier="Potential-switch",
            rvdw_switch=0.9,
            DispCorr="EnerPres",
            constraints="none",
            nstlog=100,
            nstenergy=100,
        )
    return "".join(f"{k.replace('_', '-')} = {v}\n" for k, v in opt.items())


def index(name, count):
    return f"[ {name} ]\n" + "".join(
        " ".join(map(str, range(i, min(i + 15, count + 1)))) + "\n" for i in range(1, count + 1, 15)
    )


def prep(steps=None):
    ff = read("ff.json")
    defaults = top()
    run("editconf -f dry.gro -o box.gro -bt dodecahedron -d 1.1", "box")
    run("solvate -cp box.gro -cs spc216.gro -p wet.top -o solv.gro", "solvate")
    P("em.mdp").write_text(mdp("B", ff["id"], "em", steps))
    run("grompp -f em.mdp -c solv.gro -p wet.top -o ions.tpr -maxwarn 1", "ions")
    # Sole allowed warning at this intermediate step is the soon-to-be-neutralized solute.
    ionlog = P("ions.out").read_text()
    warnings = re.findall(r"^WARNING \d+.*(?:\n[ \t].*)+", ionlog, re.M)
    assert len(warnings) == 1 and "charge" in warnings[0].lower(), warnings
    run(
        "genion -s ions.tpr -p wet.top -o wet.gro -pname NA -nname CL -neutral -conc 0.15 -seed "
        + str(seed(ff["id"])),
        "genion",
        "SOL\n",
    )
    molecules = P("wet.top").read_text().split("[ molecules ]")[-1]
    counts = {
        l.split()[0]: int(l.split()[1])
        for l in molecules.splitlines()
        if l.strip() and not l.lstrip().startswith(";")
    }
    assert counts["system1"] == 2 and counts["LIG"] == 1
    assert counts["CL"] - counts["NA"] == round(ff["protein_charge"]) + ff["source_charge"], counts
    n = ff["n_protein"] + ff["n_ligand"]
    natoms = n + counts["SOL"] * 3 + counts["NA"] + counts["CL"]
    with open("wet.gro") as fh:
        next(fh)
        assert int(next(fh)) == natoms
    P("index.ndx").write_text(index("System", natoms) + index("Solute", n))
    P("relax.mdp").write_text("define = -DWARM_WATER\n" + mdp("B", ff["id"], "em", steps=250))
    run("grompp -f relax.mdp -c wet.gro -p wet.top -o relax.tpr", "em_grompp")
    assert not re.search(r"^WARNING", P("em_grompp.out").read_text(), re.M)
    dump(
        "wet.json",
        dict(
            n_atoms=natoms,
            n_solute=n,
            seed=seed(ff["id"]),
            molecules=counts,
            original_defaults=defaults,
            wet_sha256=digest("wet.gro"),
            top_sha256=digest("wet.top"),
            relax_input_sha256=digest("relax.tpr"),
        ),
    )
    print("prepared", ff["id"], natoms, counts, flush=True)


def mass_table(tpr):
    proc = sp.Popen([os.environ["GMX"], "dump", "-s", tpr], stdout=sp.PIPE, stderr=sp.DEVNULL, text=True)
    by = []
    grid = {}
    charges = []
    for l in proc.stdout:
        kv = re.match(r"\s*(fourier-n[x-z]|rcoulomb|rvdw|nk[x-z]|dt|nsteps)\s*=\s*(\S+)", l)
        if kv:
            grid[kv[1]] = float(kv[2])
        if re.match(r"\s*moltype \(\d+\):", l):
            by.append([])
            charges.append([])
        if "ptype=" in l and "m=" in l and "q=" in l:
            m = re.search(r"\bm=\s*([-.+eE\d]+)", l)
            q = re.search(r"\bq=\s*([-.+eE\d]+)", l)
            if m:
                by[-1].append(float(m[1]))
                charges[-1].append(float(q[1]))
    assert proc.wait() == 0
    # gmx dump prints rounded masses. Use the binary TPR for round-trip and parity checks.
    import MDAnalysis as mda
    from MDAnalysis.topology.TPRParser import TPRParser

    u = mda.Universe(TPRParser(tpr).parse())
    m = u.atoms.masses
    sizes = list(map(len, by))
    n = 2 * sizes[0] + sizes[1]
    i = n + 3 * read("wet.json")["molecules"]["SOL"]
    exact = [m[: sizes[0]], m[2 * sizes[0] : n], m[n : n + 3], m[i : i + 1], m[-1:]]
    assert np.array_equal(exact[0], m[sizes[0] : 2 * sizes[0]])
    for q, h in zip(exact, by, strict=True):
        assert np.allclose(q, h, atol=6e-5, rtol=0)
    return [q.tolist() for q in exact], grid, [float(sum(q)) for q in charges]


def substitute(table):
    section = ""
    k = -1
    idx = 0
    output = []
    used = []
    for l in P("wet.top").read_text().splitlines():
        if l.startswith("["):
            section = l.strip("[] ")
            if section == "atoms":
                k += 1
                idx = 0
                used.append(0)
        elif section == "atoms" and l.strip() and l.split()[0].isdigit():
            match = list(re.finditer(r"\S+", l))[7]
            l = l[: match.start()] + str(table[k][idx]) + l[match.end() :]
            idx += 1
            used[-1] += 1
        output.append(l)
    assert used == list(map(len, table)), (used, list(map(len, table)))
    P("pre.top").write_text("\n".join(output) + "\n")


def setup(st, steps=None):
    ff = read("ff.json")
    top = "wet.top"
    if st == "C":
        P("mass.mdp").write_text(mdp(st, ff["id"], "mass"))
        run("grompp -f mass.mdp -p wet.top -c em.gro -n index.ndx -o mass.tpr", "mass")
        table, _, _ = mass_table("mass.tpr")
        substitute(table)
        top = "pre.top"
    P("md.mdp").write_text(mdp(st, ff["id"], "md", steps))
    run("grompp -f md.mdp -p " + top + " -c em.gro -n index.ndx -o md.tpr", "md_grompp")
    masses, grid, charges = mass_table("md.tpr")
    assert [len(m) for m in masses] == [8017, ff["n_ligand"], 3, 1, 1]
    assert (
        abs(sum(charges[:1]) * 2 - ff["protein_charge"]) < 0.002
        and abs(charges[1] - ff["source_charge"]) < 0.002
    )
    if st == "C":
        assert masses == table
    P("tpr_masses.json").write_text(json.dumps(masses))
    h = min(min(m) for m in masses)
    assert abs(h - (1.008 if st == "B" else 3.024)) < 0.002
    assert abs(masses[2][1] - h) < 0.002
    meta = dict(
        stack=st,
        settings=grid,
        type_charge=charges,
        min_mass=h,
        water_mass=masses[2],
        mass_sha256=hashlib.sha256(json.dumps(masses).encode()).hexdigest(),
        total_mass_solute=2 * sum(masses[0]) + sum(masses[1]),
        mass_roundtrip=(masses == table) if st == "C" else None,
        md_tpr_sha256=digest("md.tpr"),
        md_mdp_sha256=digest("md.mdp"),
        md_top_sha256=digest(top),
        em_gro_sha256=digest("em.gro"),
    )
    dump("setup.json", meta)
    print(st, meta, flush=True)


if __name__ == "__main__":
    os.chdir(sys.argv[1])
    op = sys.argv[2]
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else None
    if op == "prep":
        prep(steps)
    else:
        setup(op, steps)
