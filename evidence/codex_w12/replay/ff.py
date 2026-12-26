"""ff14SB / Sage 2.3.0 hybrid solute. Export force fields separately, audit the serial atom maps."""

import csv, os, json, sys, shutil, subprocess as sp, re
from pathlib import Path as P
from importlib.metadata import version
import numpy as np
from rdkit import Chem
import parmed as pmd
import openff.toolkit as off
from openff.interchange import Interchange
from openff.units import unit as ou
from chemistry import digest, probe


def ff_export(source, d, expected):
    src = P(source).resolve()
    d.mkdir(parents=True, exist_ok=False)
    shutil.copy(src / "protein.pdb", d / "protein.pdb")
    shutil.copy(src / "lig.sdf", d / "lig.sdf")
    os.chdir(d)
    audit = json.loads((src / "audit.json").read_text())
    assert digest(P("protein.pdb").read_bytes()) == audit["protein_sha256"]
    assert digest(P("lig.sdf").read_bytes()) == audit["ligand_sha256"]
    P("build.in").write_text(
        "source leaprc.protein.ff14SB\nr = loadpdb protein.pdb\ncheck r\nsaveamberparm r protein.prmtop protein.inpcrd\nquit\n"
    )
    with open("tleap.log", "w") as fh:
        sp.run(["tleap", "-f", "build.in"], stdout=fh, stderr=sp.STDOUT, check=True)
    raw = pmd.load_file("protein.prmtop", "protein.inpcrd")
    assert len(raw.residues) == 1036 and len(raw.atoms) == 16034
    raw.save("protein.top", format="gromacs")
    positions = raw.coordinates
    assert np.all(np.isfinite(positions))
    peptides = []
    heavy = {
        (l[21], int(l[22:26]), l[12:16].strip()): np.array([float(l[j : j + 8]) for j in (30, 38, 46)])
        for l in P("protein.pdb").read_text().splitlines()
        if l.startswith("ATOM")
    }
    errors = []
    for a in raw.atoms:
        if a.atomic_number > 1 and a.name != "OXT":
            i = a.residue.idx
            key = ("AB"[i // 518], i % 518 + 14, a.name)
            errors.append(float(np.linalg.norm(positions[a.idx] - heavy[key])))
    assert len(errors) == len(heavy) and max(errors) < 0.0001
    for b in raw.bonds:
        a, c = b.atom1, b.atom2
        u, v = sorted([a.residue.idx, c.residue.idx])
        if u != v:
            assert v == u + 1 and u != 517 and {a.name, c.name} == {"C", "N"}
            peptides.append(float(np.linalg.norm(positions[a.idx] - positions[c.idx])))
    assert len(peptides) == 1034
    print("receptor", len(raw.atoms), max(peptides), flush=True)
    mol = Chem.MolFromMolFile("lig.sdf", removeHs=False)
    q = int(expected["charge_pH74"])
    assert Chem.GetFormalCharge(mol) == q
    target = Chem.MolFromSmiles(expected["smiles_pH74"])
    n = target.GetNumAtoms()
    assert [a.GetSymbol() for a in mol.GetAtoms()][:n] == [a.GetSymbol() for a in target.GetAtoms()]
    _, info = probe(target, mol.GetConformer().GetPositions()[:n])
    offmol = off.Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    offmol.name = "LIG"
    for i, a in enumerate(offmol.atoms):
        a.name = f"{a.symbol}{i + 1}"
        a.metadata.update(residue_name="LIG", residue_number="1", chain_id="L")
    force = off.ForceField("openff-2.3.0.offxml")
    ic = Interchange.from_smirnoff(force, [offmol])
    xyz = ic.positions.m_as(ou.angstrom)
    assert np.allclose(xyz, mol.GetConformer().GetPositions(), rtol=0, atol=1e-5)
    assert list(a.atomic_number for a in offmol.atoms) == [a.GetAtomicNum() for a in mol.GetAtoms()]
    ic.box = np.eye(3) * 20 * ou.nanometer
    ic.to_gromacs("ligand", decimal=8)
    scale = float(ic["Electrostatics"].scale_14)
    print("ligand", len(xyz), q, "scale14", scale, flush=True)
    # Preserve all explicit source masses and charges in the merged topology.
    names = [(a.residue.idx + 1, a.residue.name, a.name) for a in raw.atoms] + [
        (1037, "LIG", a.name) for a in offmol.atoms
    ]
    labels = [(a.residue.idx, a.name, a.atomic_number, a.residue.name) for a in raw.atoms]
    pos = np.concatenate([positions, xyz]) / 10
    gro = ["PKM2 5X1V dimer + LIG", str(len(names))]
    for (i, res, atom), x in zip(names, pos, strict=True):
        assert len(atom) <= 5
        gro.append(f"{i:5}{res:<5}{atom:>5}{len(gro) - 1:5}" + "".join(f"{v:8.3f}" for v in x))
    P("dry.gro").write_text("\n".join(gro + ["  20.00000  20.00000  20.00000", ""]))
    meta = dict(
        id=expected["id"],
        ff="ff14SB",
        ligand_ff="openff-2.3.0.offxml",
        interchange=version("openff-interchange"),
        q14=scale,
        force_model=force["NAGLCharges"].model_file,
        source_protein_sha256=audit["protein_sha256"],
        source_ligand_sha256=audit["ligand_sha256"],
        n_protein=len(positions),
        n_ligand=len(xyz),
        heavy=n,
        source_charge=q,
        protein_charge=float(sum(a.charge for a in raw.atoms)),
        n_peptide=len(peptides),
        min_peptide_A=min(peptides),
        max_peptide_A=max(peptides),
        protein_heavy_export_max_A=max(errors),
        lig_check=info,
        dry_gro_sha256=digest(P("dry.gro").read_bytes()),
        tleap_warnings=len(re.findall("Warning!", P("tleap.log").read_text())),
    )
    P("ff.json").write_text(json.dumps(meta, indent=2))
    P("mapping.json").write_text(
        json.dumps(dict(protein=labels, ligand=[(a.name, a.atomic_number) for a in offmol.atoms]))
    )
    print("finished", meta["id"], len(names), flush=True)


if __name__ == "__main__":
    v = {r["id"]: r for r in csv.DictReader(open("out/w12_cohort_120.csv"))}
    ff_export(P(sys.argv[1]), P(sys.argv[2]), v[sys.argv[3]])
