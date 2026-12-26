"""Coordinate-derived ligand integrity checks, following the W8 heavy-atom test."""

import hashlib, json
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDistGeom


def digest(s):
    return hashlib.sha256(s if isinstance(s, bytes) else s.encode()).hexdigest()


def labels(m):
    u = Chem.Mol(m)
    for v in [*u.GetAtoms(), *u.GetBonds()]:
        v.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(u)
    return {
        prefix + str(v.GetIdx()): v.GetProp("_CIPCode")
        for prefix, items in [("a", u.GetAtoms()), ("b", u.GetBonds())]
        for v in items
        if v.HasProp("_CIPCode")
    }


def probe(ref, xyz):
    xyz = np.ascontiguousarray(xyz, dtype=float)
    assert xyz.shape == (ref.GetNumAtoms(), 3) and np.isfinite(xyz).all()
    m = Chem.Mol(ref)
    m.RemoveAllConformers()
    Chem.RemoveStereochemistry(m)
    c = Chem.Conformer(len(xyz))
    c.Set3D(True)
    c.SetPositions(xyz)
    m.AddConformer(c)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    Chem.AssignStereochemistry(m, force=True, cleanIt=True)
    a, b = labels(ref), labels(m)
    changes = {k: [v, b.get(k)] for k, v in a.items() if b.get(k) != v}
    inv = [k for k, (x, y) in changes.items() if {x, y} in ({"R", "S"}, {"E", "Z"})]
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(ref)
    distances = []
    for bond in ref.GetBonds():
        i, j = sorted([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()])
        length = float(np.linalg.norm(xyz[i] - xyz[j]))
        lo, hi = float(bounds[j, i]), float(bounds[i, j])
        distances.append([max(0.0, lo - length, length - hi), i, j, length, lo, hi])
    worst = max(distances)
    ik = Chem.MolToInchiKey(m)
    key_differs = ik != Chem.MolToInchiKey(ref)
    actual = Chem.MolToSmiles(m)
    return m, dict(
        expected=a,
        observed=b,
        changes=changes,
        stereo_error=bool(changes),
        inverted=bool(inv),
        max_bond_excess_A=worst[0],
        worst_bond=worst,
        inchikey_3d=ik,
        key_differs=key_differs,
        smiles_3d=actual,
        smiles_differs=actual != Chem.MolToSmiles(ref),
        failed=bool(changes or key_differs or worst[0] > 0.25 or actual != Chem.MolToSmiles(ref)),
    )


def aligned(ref, m):
    """Reorder recovered heavy atoms using the explicit template stereochemistry."""
    h = Chem.RemoveHs(m)
    assert h.GetNumAtoms() == ref.GetNumAtoms()
    order = h.GetSubstructMatch(ref, useChirality=True)
    if not order:
        order = h.GetSubstructMatch(ref, useChirality=False)
    if not order:
        raise ValueError((Chem.MolToSmiles(h), Chem.MolToSmiles(ref)))
    return h.GetConformer().GetPositions()[list(order)]


def recover(qt):
    from meeko import PDBQTMolecule, RDKitMolCreate

    (m,) = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(qt, skip_typing=True, poses_to_read=1))
    assert m is not None
    return m


def lattice(m):
    v = m.GetConformer().GetPositions()
    return sorted(
        (a.GetSymbol(), *(int(round(t * 1000)) for t in v[a.GetIdx()]))
        for a in m.GetAtoms()
        if a.GetAtomicNum() > 1
    )


def lattice_sha(m):
    return digest(json.dumps(lattice(m), separators=(",", ":")))


def sdf(m, name):
    m.SetProp("_Name", name)
    return Chem.MolToMolBlock(m) + "$$$$\n"
