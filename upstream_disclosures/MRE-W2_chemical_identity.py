#!/usr/bin/env python3
"""Embargoed W2 chemical round trips and blinded isomer controls. See evidence README."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import AllChem

SEED = 12011
MACROS = ["Cyclosporine A", "Sirolimus", "Tacrolimus", "Erythromycin", "Azithromycin", "Rifampicin"]


def smiles(m):
    return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=True)


def embed(parent):
    m = Chem.AddHs(parent)
    p = AllChem.ETKDGv3()
    p.randomSeed = SEED
    p.numThreads = 1
    p.useRandomCoords = True
    if AllChem.EmbedMolecule(m, p) != 0:
        raise ValueError("ETKDGv3 did not embed this molecule")
    if AllChem.MMFFHasAllMoleculeParams(m):
        ff = "MMFF94s"
        status = AllChem.MMFFOptimizeMolecule(m, mmffVariant=ff, maxIters=1500)
    else:
        ff = "UFF"
        status = AllChem.UFFOptimizeMolecule(m, maxIters=1500)
    return m, {"force_field": ff, "optimization_status": int(status)}


def prepare(m, rigid=False):
    setup = MoleculePreparation(rigid_macrocycles=rigid).prepare(Chem.Mol(m))
    if len(setup) != 1:
        raise ValueError(f"Unexpected setup count {len(setup)}")
    q, ok, msg = PDBQTWriterLegacy.write_string(setup[0], add_index_map=True)
    if not ok:
        raise ValueError(msg)
    return q


def restore(q):
    mols = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(q, skip_typing=True, poses_to_read=1))
    if len(mols) != 1 or mols[0] is None:
        raise ValueError("Template reconstruction failed")
    return Chem.RemoveHs(mols[0])


def compare(src, other):
    if other is None:
        return {"parsed": False, "exact": False}
    ref = Chem.RemoveHs(src)
    obs = Chem.RemoveHs(other)
    expected = smiles(ref)
    actual = smiles(obs)
    no_stereo = lambda m: Chem.MolToSmiles(m, isomericSmiles=False)
    out = {
        "parsed": True, "exact": actual == expected, "observed_smiles": actual,
        "same_nonisomeric_smiles": no_stereo(obs) == no_stereo(ref),
        "observed_net_charge": Chem.GetFormalCharge(obs),
        "observed_heavy_atoms": obs.GetNumHeavyAtoms(),
    }
    if obs.GetNumAtoms() != ref.GetNumAtoms():
        return out
    # Map heavy atoms by their coordinates, independent of graph changes and atom ordering.
    distances = np.linalg.norm(ref.GetConformer().GetPositions()[:, None, :] -
                               obs.GetConformer().GetPositions()[None, :, :], axis=-1)
    perm = distances.argmin(axis=1)
    if len(set(perm)) != len(perm) or distances.min(axis=1).max() > .002:
        out["coordinate_bijection"] = False
        return out
    obs = Chem.RenumberAtoms(obs, perm.tolist())
    out["coordinate_bijection"] = True

    def edges(m):
        return {tuple(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()])): b.GetBondTypeAsDouble()
                for b in m.GetBonds()}

    def labels(m):
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        Chem.AssignCIPLabels(m)
        tetra = {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}
        db = {tuple(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()])): b.GetProp("_CIPCode")
              for b in m.GetBonds() if b.HasProp("_CIPCode")}
        return tetra, db

    e0, e1 = edges(ref), edges(obs)
    out["edge_additions_or_deletions"] = len(e0.keys() ^ e1.keys())
    out["order_changes_on_common_edges"] = sum(e0[k] != e1[k] for k in e0.keys() & e1.keys())
    out["element_mismatches"] = sum(x.GetAtomicNum() != y.GetAtomicNum()
                                    for x, y in zip(ref.GetAtoms(), obs.GetAtoms()))
    for label, a, b in zip(("tetra", "alkene"), labels(ref), labels(obs)):
        out[label + "_expected"] = len(a)
        out[label + "_missing_or_changed"] = sum(b.get(k) != a[k] for k in a)
        out[label + "_added"] = len(b.keys() - a.keys())
    return out


def inverted(m, category):
    # One selected center per parent. Resolve unspecified single centers as synthetic pairs.
    a, b = Chem.Mol(m), Chem.Mol(m)
    if category == "alkene":
        db = [bond for bond in m.GetBonds() if bond.GetStereo() in
              (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)]
        assert len(db) == 1
        i = db[0].GetIdx()
        for bond in b.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        b.GetBondWithIdx(i).SetStereo(Chem.BondStereo.STEREOZ if db[0].GetStereo() ==
                                       Chem.BondStereo.STEREOE else Chem.BondStereo.STEREOE)
        Chem.SetDoubleBondNeighborDirections(b)
        kind, declared, element = "E/Z", True, "C=C"
    else:
        sites = [s for s in Chem.FindPotentialStereo(m) if s.type == Chem.StereoType.Atom_Tetrahedral
                 and m.GetAtomWithIdx(s.centeredOn).GetSymbol() in ("C", "P", "S")]
        if not sites:
            return None
        sites.sort(key=lambda t: (t.specified != Chem.StereoSpecified.Specified,
                                  m.GetAtomWithIdx(t.centeredOn).GetSymbol() == "C", t.centeredOn))
        i = sites[0].centeredOn
        element = m.GetAtomWithIdx(i).GetSymbol()
        declared = bool(sites[0].specified == Chem.StereoSpecified.Specified)
        if not declared:
            assert len(sites) == 1
            a.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        b = Chem.Mol(a)
        b.GetAtomWithIdx(i).InvertChirality()
        kind = "diastereomer" if len(sites) > 1 else "enantiomer"
    s0, s1 = smiles(a), smiles(b)
    assert s0 != s1 and Chem.MolToSmiles(a, False) == Chem.MolToSmiles(b, False)
    assert smiles(Chem.MolFromSmiles(s1)) == s1
    return dict(reference_smiles=s0, challenge_smiles=s1, source_stereo_specified=declared,
                kind=kind, element=element, input_index_zero_based=i)


def pdb_read(block):
    return Chem.MolFromPDBBlock(block, sanitize=True, removeHs=True, proximityBonding=True)


def error(exc):
    return {"error_type": type(exc).__name__, "message": str(exc).splitlines()[0][:200]}


def process(item):
    row, out = item
    name = row["name"]
    ref = Chem.MolFromSmiles(row["smiles"])
    assert Chem.MolToInchiKey(ref) == row["inchi_key"]
    folder = out / row["cid"]
    folder.mkdir(parents=True, exist_ok=True)
    m, details = embed(ref)
    heavy = Chem.RemoveHs(m)
    assert smiles(heavy) == smiles(ref)
    r = dict(name=name, cid=int(row["cid"]), category=row["category"], cohort=row["cohort"],
             smiles=row["smiles"], canonical=smiles(ref), inchi_key=row["inchi_key"],
             fda_application=row["fda_application"], input_charge=Chem.GetFormalCharge(ref),
             specified_centers=dict(Counter(a.GetSymbol() for a in ref.GetAtoms() if a.GetChiralTag())),
             n_axial_tags=sum("ATROP" in str(b.GetStereo()) for b in ref.GetBonds()),
             n_heavy=ref.GetNumHeavyAtoms(), embedding=details)
    for label, flavor in [("pdb_default", 0), ("pdb_single_conect", 8),
                          ("pdb_flavor2", 2), ("pdb_no_conect", 10)]:
        block = Chem.MolToPDBBlock(heavy, flavor=flavor)
        if flavor == 10:
            assert "CONECT" not in block
        try:
            r[label] = compare(heavy, pdb_read(block))
        except (ValueError, RuntimeError) as exc:
            r[label] = {"parsed": False, "exact": False, **error(exc)}
        r[label]["conect_records"] = block.count("CONECT")
    try:
        q = prepare(m)
    except (KeyError, ValueError, RuntimeError) as exc:
        r["meeko"] = {"prepared": False, **error(exc)}
    else:
        (folder / "input.pdbqt").write_text(q)
        atoms = [line for line in q.splitlines() if line.startswith(("ATOM", "HETATM"))]
        qtypes = Counter(line.split()[-1] for line in atoms)
        r["meeko"] = {"prepared": True, "sha256": hashlib.sha256(q.encode()).hexdigest(),
                      "CG0": qtypes["CG0"], "G0": qtypes["G0"],
                      "branches": sum(x.startswith("BRANCH") for x in q.splitlines())}
        try:
            typed = PDBQTMolecule(q)
        except (KeyError, ValueError, RuntimeError) as exc:
            r["default_reader"] = {"parsed": False, **error(exc)}
        else:
            r["default_reader"] = {"parsed": True}
            typed_mols = RDKitMolCreate.from_pdbqt_mol(typed)
            r["default_reader"]["exact"] = len(typed_mols) == 1 and smiles(typed_mols[0]) == smiles(ref)
        block = "\n".join(line[:66] for line in atoms) + "\nEND\n"
        for mode, fn in [("naive", lambda: pdb_read(block)), ("template", lambda: restore(q))]:
            try:
                r[mode] = compare(heavy, fn())
            except (ValueError, RuntimeError, KeyError) as exc:
                r[mode] = {"parsed": False, "exact": False, **error(exc)}
    if name in MACROS:
        (folder / "rigid.pdbqt").write_text(prepare(m, rigid=True))
    r["challenge"] = inverted(ref, row["category"])
    if r["challenge"]:
        a = r["challenge"]
        wrong, a["embedding"] = embed(Chem.MolFromSmiles(a["challenge_smiles"]))
        three = Chem.Mol(wrong)
        Chem.AssignStereochemistryFrom3D(three, replaceExistingTags=True)
        a["coordinates_smiles"] = smiles(three)
        a["coordinate_match"] = a["coordinates_smiles"] == a["challenge_smiles"]
        (folder / "wrong.mol").write_text(Chem.MolToMolBlock(wrong, forceV3000=True))
        try:
            wq = prepare(wrong)
            (folder / "wrong.pdbqt").write_text(wq)
            a["prepared"] = True
        except (KeyError, ValueError, RuntimeError) as exc:
            a.update(prepared=False, **error(exc))
    (folder / "seams.json").write_text(json.dumps(r, indent=2, allow_nan=False))
    return name, r["meeko"], (r["challenge"] or {}).get("coordinate_match")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    a = p.parse_args()
    rows = list(csv.DictReader(a.panel.open()))
    assert sum(row["cohort"] == "FDA" for row in rows) == 50
    with ProcessPoolExecutor(a.jobs) as pool:
        for row in pool.map(process, [(r, a.out) for r in rows]):
            print(*row, flush=True)


if __name__ == "__main__":
    main()
