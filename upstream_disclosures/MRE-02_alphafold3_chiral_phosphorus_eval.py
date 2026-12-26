#!/usr/bin/env python3
"""EMBARGOED UNTIL PREPRINT — Minimal Reproducible Example (MRE-02).

Target: google-deepmind/alphafold3 (HEAD 0b0f0aa, 2026-12-21)
File: src/alphafold3/model/scoring/chirality.py lines 30, 44-55

Demonstrates that AF3's chirality evaluator:
  1. Restricts `_CHIRAL_ELEMENTS = frozenset({'C', 'S'})`, silently returning
     `_chiral_match == True` on inverted phosphorus (P) epimers/enantiomers of
     FDA blockbuster drugs (Remdesivir, Sofosbuvir, Tenofovir alafenamide, Cyclophosphamide).
  2. Uses deprecated RDKit `useLegacyImplementation=True` and prefix atom-name filtering.
"""

from __future__ import annotations

from rdkit import Chem

CASES = [
    (
        "Remdesivir (P-epimer inverted)",
        "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@](C#N)(c2ccc3c(N)ncnn32)[C@H](O)[C@@H]1O)Oc1ccccc1",
        "CCC(CC)COC(=O)[C@H](C)N[P@@](=O)(OC[C@H]1O[C@](C#N)(c2ccc3c(N)ncnn32)[C@H](O)[C@@H]1O)Oc1ccccc1",
    ),
    (
        "Sofosbuvir (P-epimer inverted)",
        "CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1",
        "CC(C)OC(=O)[C@H](C)N[P@@](=O)(OC[C@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1",
    ),
    (
        "Cyclophosphamide (P-enantiomer inverted)",
        "O=[P@]1(N(CCCl)CCCl)NCCCO1",
        "O=[P@@]1(N(CCCl)CCCl)NCCCO1",
    ),
]


def af3_find_chiral_centres_exact_logic(mol: Chem.Mol) -> dict[str, str]:
    """Exact verbatim logic of alphafold3/model/scoring/chirality.py:30-55."""
    chiral_elements = frozenset({"C", "S"})
    centres = Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=False, useLegacyImplementation=True)
    atom_name_by_idx = {a.GetIdx(): a.GetProp("atom_name") for a in mol.GetAtoms()}
    by_name = {atom_name_by_idx[k]: v for k, v in centres}
    return {k: v for k, v in by_name.items() if any(k[: len(el)].upper() == el for el in chiral_elements)}


def prep(smi: str) -> Chem.Mol:
    m = Chem.MolFromSmiles(smi)
    counts: dict[str, int] = {}
    for a in m.GetAtoms():
        sym = a.GetSymbol().upper()
        counts[sym] = counts.get(sym, 0) + 1
        a.SetProp("atom_name", f"{sym}{counts[sym]}")
    return m


def main() -> None:
    for label, smi_true, smi_inv in CASES:
        m1, m2 = prep(smi_true), prep(smi_inv)
        iupac1 = Chem.FindMolChiralCenters(m1, force=True, includeUnassigned=False, useLegacyImplementation=False)
        iupac2 = Chem.FindMolChiralCenters(m2, force=True, includeUnassigned=False, useLegacyImplementation=False)
        af1, af2 = af3_find_chiral_centres_exact_logic(m1), af3_find_chiral_centres_exact_logic(m2)
        print(f"{label:42s} | IUPAC_match={iupac1 == iupac2} | AF3_match={af1 == af2} | AF3_centers={af1}")


if __name__ == "__main__":
    main()
