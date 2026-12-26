"""Validate explicit protein graph including Amber carboxylate and terminal charge sites."""

from rdkit import Chem
import collections


def receptor_mol(path):
    m = Chem.MolFromPDBFile(str(path), removeHs=False)
    assert m and m.GetNumAtoms() == 16034 and m.GetNumBonds() == 16162
    sites = collections.Counter()
    for a in m.GetAtoms():
        pdb = a.GetPDBResidueInfo()
        if a.GetNumImplicitHs():
            pair = (pdb.GetResidueName(), pdb.GetName().strip())
            assert (
                a.GetSymbol() == "O"
                and a.GetNumImplicitHs() == 1
                and pair in [("GLU", "OE2"), ("ASP", "OD2"), ("PRO", "OXT")]
            )
            a.SetFormalCharge(-1)
            a.SetNoImplicit(True)
            sites[pair] += 1
        i = pdb.GetResidueNumber() - 1
        pdb.SetChainId("AB"[i // 518])
        pdb.SetResidueNumber(14 + i % 518)
    Chem.SanitizeMol(m)
    assert not any(a.GetNumImplicitHs() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
    assert Chem.GetFormalCharge(m) == 4 and sum(sites.values()) == 132
    return m
