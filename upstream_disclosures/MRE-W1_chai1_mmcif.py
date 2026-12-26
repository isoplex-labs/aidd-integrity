#!/usr/bin/env python3
"""Embargoed. Chai-1 0.6.1 single-ligand mmCIF reader and PDB overflow control.

    python MRE-W1_chai1_mmcif.py --fasta example.fasta example/pred.*.cif

Use a two-chain Chai FASTA and its original ligand SMILES. The ligand stays in
mmCIF. HETATM records in a temporary string only illustrate fixed-width overflow.
The molecular graph and formal charges come from the input. No new connectivity
is inferred from distances. This test does not determine axial configuration.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

import gemmi
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler


def extract(path, smiles):
    ref = Chem.MolFromSmiles(smiles)
    if ref is None or len(Chem.GetMolFrags(ref)) != 1:
        raise ValueError("Expected one connected ligand")
    block = gemmi.cif.read_file(str(path)).sole_block()
    table = block.find("_atom_site.", [
        "label_asym_id", "label_comp_id", "label_atom_id", "type_symbol",
        "Cartn_x", "Cartn_y", "Cartn_z",
    ])
    xyz = {}
    for chain, residue, name, element, x, y, z in table:
        if chain == "B":
            if name in xyz or residue != "LIG2":
                raise ValueError(f"Unexpected Chai ligand row {residue} {name}")
            xyz[name] = (element.title(), (float(x), float(y), float(z)))
    if len(xyz) != ref.GetNumAtoms():
        raise ValueError("Wrong number of atoms")
    counts = Counter()
    conf = Chem.Conformer(len(xyz))
    for atom in ref.GetAtoms():
        element = atom.GetSymbol()
        counts[element] += 1
        name = f"{element.upper()}{counts[element]}_1"
        if name not in xyz or xyz[name][0] != element:
            raise ValueError(f"Expected {name} with element {element}")
        conf.SetAtomPosition(atom.GetIdx(), xyz[name][1])
    pred = Chem.Mol(ref)
    Chem.RemoveStereochemistry(pred)
    pred.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(pred, replaceExistingTags=True)
    return ref, pred, xyz


def labels(mol):
    copy = Chem.Mol(mol)
    for item in [*copy.GetAtoms(), *copy.GetBonds()]:
        item.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(copy)
    return {f"{kind}{v.GetIdx()}": v.GetProp("_CIPCode")
            for kind, items in [("atom", copy.GetAtoms()), ("bond", copy.GetBonds())]
            for v in items if v.HasProp("_CIPCode")}


def demo(path, smiles):
    ref, pred, xyz = extract(path, smiles)
    lines = [
        f"HETATM{i:5} {name:<4} LIG B   1    {x:8.3f}{y:8.3f}{z:8.3f}"
        f"{1:6.2f}{0:6.2f}          {el:>2}  "
        for i, (name, (el, (x, y, z))) in enumerate(xyz.items(), 1)
    ]
    bad = Chem.MolFromPDBBlock("\n".join(lines) + "\nEND\n", sanitize=False,
                               removeHs=False, proximityBonding=False)
    expected, observed = labels(ref), labels(pred)
    return dict(file=path.name, heavy_atoms=len(xyz), ids_wider_than_four=sum(len(x) > 4 for x in xyz),
                naive_pdb_failed=bad is None, input_key=Chem.MolToInchiKey(ref),
                coordinate_key=Chem.MolToInchiKey(pred), input_labels=expected,
                observed_labels=observed, mismatches=[k for k in expected if expected[k] != observed.get(k)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("cif", type=Path, nargs="+")
    args = parser.parse_args()
    sections = args.fasta.read_text().split(">")
    ligand, = [s for s in sections if s.startswith("ligand|")]
    smiles = "".join(ligand.splitlines()[1:])
    print(json.dumps([demo(f, smiles) for f in args.cif], indent=2))
