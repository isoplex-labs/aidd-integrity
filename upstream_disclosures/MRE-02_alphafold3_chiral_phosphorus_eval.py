#!/usr/bin/env python3
"""EMBARGOED UNTIL PREPRINT — Minimal Reproducible Example (MRE-02).

Target: google-deepmind/alphafold3 (HEAD 0b0f0aa, 2026-12-21)
File: src/alphafold3/model/scoring/chirality.py lines 30, 44-55

Demonstrates all three defects in AF3's ligand chirality evaluator across the
full 5/5 chiral-phosphorus FDA drug subset + 2/2 E/Z alkene drugs from
evidence/tier2_probes/fda_panel_20_crosstool_audit.json (7/20 total false passes):
  1. `_CHIRAL_ELEMENTS = frozenset({'C', 'S'})` omits phosphorus (P), silently
     returning `_chiral_match == True` on inverted P-epimers/enantiomers of
     all 5/5 chiral-P FDA drugs (Remdesivir, Sofosbuvir, Tenofovir alafenamide,
     Cyclophosphamide, Ifosfamide), while catching chiral-S control (Esomeprazole).
  2. Double-bond E/Z stereochemistry is not checked at all, silently returning
     `_chiral_match == True` on inverted geometric isomers (Z-Tamoxifen, E-DES).
  3. Prefix atom-name filtering (`k[:len(el)].upper() == el`) + deprecated RDKit
     `useLegacyImplementation=True` spuriously matches 2-letter elements sharing
     a 1-letter prefix (e.g., `SI1` matches `'S'`) instead of checking exact
     element symbols via `atom.GetSymbol()`.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

# Full 5/5 chiral-P FDA drugs from evidence/tier2_probes/fda_panel_20_crosstool_audit.json
CHIRAL_P_CASES = [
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
        "Tenofovir_AF (P-epimer inverted)",
        "CC(C)OC(=O)[C@H](C)N[P@](=O)(CO[C@H](C)Cn1cnc2c(N)ncnc21)Oc1ccccc1",
        "CC(C)OC(=O)[C@H](C)N[P@@](=O)(CO[C@H](C)Cn1cnc2c(N)ncnc21)Oc1ccccc1",
    ),
    (
        "Cyclophosphamide (P-enantiomer inverted)",
        "O=[P@]1(N(CCCl)CCCl)NCCCO1",
        "O=[P@@]1(N(CCCl)CCCl)NCCCO1",
    ),
    (
        "Ifosfamide (P-enantiomer inverted)",
        "O=[P@]1(NCCCl)NCCCO1",
        "O=[P@@]1(NCCCl)NCCCO1",
    ),
]

# 2/2 E/Z alkene FDA drugs from the same 20-drug panel (giving 7/20 false passes total)
EZ_ALKENE_CASES = [
    (
        "Z_Tamoxifen (E/Z alkene inverted)",
        "CC/C(=C(/c1ccccc1)c1ccc(OCC[NH+](C)C)cc1)c1ccccc1",
        "CC/C(=C(\\c1ccccc1)c1ccc(OCC[NH+](C)C)cc1)c1ccccc1",
    ),
    (
        "E_Diethylstilbestrol (E/Z alkene inverted)",
        "CC/C(=C(\\CC)c1ccc(O)cc1)c1ccc(O)cc1",
        "CC/C(=C(/CC)c1ccc(O)cc1)c1ccc(O)cc1",
    ),
]

# Positive control (chiral-S caught by AF3) & prefix-match control (Si matches 'S' prefix!)
CONTROLS = [
    (
        "Esomeprazole (chiral-S positive control)",
        "COc1ccc2nc([S@@](=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1",
        "COc1ccc2nc([S@](=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1",
    ),
    (
        "Chiral-Si silane (prefix 'SI1'[:1]=='S')",
        "C[Si@](CC)(CCC)c1ccccc1",
        "C[Si@@](CC)(CCC)c1ccccc1",
    ),
]


def af3_find_chiral_centres_exact_logic(mol: Chem.Mol) -> dict[str, str]:
    """Exact verbatim logic of alphafold3/model/scoring/chirality.py:30,44-55."""
    chiral_elements = frozenset({"C", "S"})
    centres = Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=False, useLegacyImplementation=True)
    atom_name_by_idx = {a.GetIdx(): a.GetProp("atom_name") for a in mol.GetAtoms()}
    by_name = {atom_name_by_idx[k]: v for k, v in centres}
    return {k: v for k, v in by_name.items() if any(k[: len(el)].upper() == el for el in chiral_elements)}


def fixed_find_stereo_signature(mol: Chem.Mol) -> tuple[dict[str, str], dict[tuple[str, str], str]]:
    """Corrected full-element IUPAC-2013 tetrahedral + E/Z double-bond stereochemistry check."""
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    centres = Chem.FindMolChiralCenters(m, force=True, includeUnassigned=False, useLegacyImplementation=False)
    atom_name = {a.GetIdx(): a.GetProp("atom_name") for a in m.GetAtoms()}
    tetra = {atom_name[idx]: label for idx, label in centres}
    ez_bonds: dict[tuple[str, str], str] = {}
    for b in m.GetBonds():
        if b.HasProp("_CIPCode"):
            a1, a2 = atom_name[b.GetBeginAtomIdx()], atom_name[b.GetEndAtomIdx()]
            key = (a1, a2) if a1 <= a2 else (a2, a1)
            ez_bonds[key] = b.GetProp("_CIPCode")
    return tetra, ez_bonds


def prep(smi: str) -> Chem.Mol:
    m = Chem.MolFromSmiles(smi)
    assert m is not None, f"Failed to parse SMILES: {smi}"
    counts: dict[str, int] = {}
    for a in m.GetAtoms():
        sym = a.GetSymbol().upper()
        counts[sym] = counts.get(sym, 0) + 1
        a.SetProp("atom_name", f"{sym}{counts[sym]}")
    return m


def main() -> None:
    print("=== 1. Full 5/5 Chiral-Phosphorus FDA Drugs (AF3 False Passes) ===")
    p_false_passes = 0
    for label, smi_true, smi_inv in CHIRAL_P_CASES:
        m1, m2 = prep(smi_true), prep(smi_inv)
        iupac1 = Chem.FindMolChiralCenters(m1, force=True, includeUnassigned=False, useLegacyImplementation=False)
        iupac2 = Chem.FindMolChiralCenters(m2, force=True, includeUnassigned=False, useLegacyImplementation=False)
        af1, af2 = af3_find_chiral_centres_exact_logic(m1), af3_find_chiral_centres_exact_logic(m2)
        fix1, fix2 = fixed_find_stereo_signature(m1), fixed_find_stereo_signature(m2)
        assert iupac1 != iupac2, f"Expected true P-isomer difference for {label}"
        assert af1 == af2, f"Expected AF3 false pass on {label}"
        assert fix1 != fix2, f"Fixed evaluator missed {label}"
        p_false_passes += int(af1 == af2)
        print(f"{label:44s} | IUPAC_match={str(iupac1 == iupac2):5s} | AF3_match={str(af1 == af2):5s} | Fixed_match={str(fix1 == fix2):5s} | AF3_centers={af1}")

    print("\n=== 2. 2/2 E/Z Alkene FDA Drugs (AF3 False Passes -> 7/20 Panel Total) ===")
    ez_false_passes = 0
    for label, smi_true, smi_inv in EZ_ALKENE_CASES:
        m1, m2 = prep(smi_true), prep(smi_inv)
        iso_match = Chem.MolToSmiles(m1, isomericSmiles=True, canonical=True) == Chem.MolToSmiles(
            m2, isomericSmiles=True, canonical=True
        )
        af1, af2 = af3_find_chiral_centres_exact_logic(m1), af3_find_chiral_centres_exact_logic(m2)
        fix1, fix2 = fixed_find_stereo_signature(m1), fixed_find_stereo_signature(m2)
        assert not iso_match and af1 == af2 and fix1 != fix2
        ez_false_passes += int(af1 == af2)
        print(f"{label:44s} | IsoSMI_match={str(iso_match):5s} | AF3_match={str(af1 == af2):5s} | Fixed_match={str(fix1 == fix2):5s} | AF3_centers={af1}")

    print("\n=== 3. Controls (Chiral-S Caught; Prefix Bug Matches 'SI1' Against 'S') ===")
    for label, smi_true, smi_inv in CONTROLS:
        m1, m2 = prep(smi_true), prep(smi_inv)
        af1, af2 = af3_find_chiral_centres_exact_logic(m1), af3_find_chiral_centres_exact_logic(m2)
        fix1, fix2 = fixed_find_stereo_signature(m1), fixed_find_stereo_signature(m2)
        assert af1 != af2 and fix1 != fix2
        print(f"{label:44s} | AF3_match={str(af1 == af2):5s} | Fixed_match={str(fix1 == fix2):5s} | AF3_centers={af1} vs {af2}")

    print(
        f"\nSUMMARY: chiral-P AF3 false passes = {p_false_passes}/{len(CHIRAL_P_CASES)}, "
        f"E/Z alkene AF3 false passes = {ez_false_passes}/{len(EZ_ALKENE_CASES)}, "
        f"fixed evaluator false passes = 0/{len(CHIRAL_P_CASES) + len(EZ_ALKENE_CASES)}."
    )


if __name__ == "__main__":
    main()
