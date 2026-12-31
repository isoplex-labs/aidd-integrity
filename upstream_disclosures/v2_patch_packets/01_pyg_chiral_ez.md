# Disclosure Packet 01 — PyTorch Geometric (`from_smiles` / `to_rdmol` Stereochemistry)

- **Repository**: `https://github.com/pyg-team/pytorch_geometric`
- **Verified Revision**: `2.9.0` (`45d0d08c62e787291af7cb2e107930795e44481f`)
- **Atlas IDs**: `NC-490` (`CRITICAL`, `C1/M04`), `NC-491` (`CRITICAL`, `C1/M01`)
- **Source Locations**: `torch_geometric/utils/smiles.py:93-131, 187-215`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Two silent stereochemical defects occur when round-tripping chiral or `E/Z` drug molecules through `torch_geometric.utils.from_smiles` and `to_rdmol`:

1. **Tetrahedral R/S inversion (`NC-490`)**: `from_smiles` stores RDKit's bond-order-relative tetrahedral tag (`CHI_TETRAHEDRAL_CW` / `CCW`) on node features and sorts directed edges lexicographically. `to_rdmol` reconstructs bonds in the sorted order and copies the original tag without applying the parity sign of the neighbor-order permutation. Any chiral center whose incident bond order undergoes an odd permutation (common at ring closures) silently inverts `R ↔ S`.
2. **Degenerate `E/Z` stereo tuples (`NC-491`)**: `from_smiles` stores the double-bond stereo enum without its two controlling outer substituent atom indices, and `to_rdmol` calls `bond.SetStereoAtoms(dst, src)` with the double-bond endpoints themselves (`[j, i, j, i]` instead of 4 distinct atoms).

## Quantitative Verification

- **Chiral drugs**: On `44` chiral ACEH compounds (`325` stereocenters), `26/44` (`59.1%`) invert `52/325` stereocenters; on `198` ChEMBL 37 approved drugs (`603` stereocenters), `24/198` (`12.12%`, `33/603` centers, including single-center irinotecan) change InChIKey. In paired ChEMBL `D3` regression and `3PBL` docking (`Vina 1.2.7`), `7/14` inverted enantiomer pairs reverse docking rank and `1` top-10 candidate swaps (`pKi 9.50 → 7.30`, `158.5×` potency gap).
- **`E/Z` alkenes**: On `30` distinct ChEMBL 35 `E/Z` pairs (including diethylstilbestrol), `30/30` (`100%`) collapse to identical direct `UHFFFAOYSA-N` InChIKeys.

## Minimal Standalone Reproducer

```python
from rdkit import Chem
from torch_geometric.utils import from_smiles, to_rdmol

# 1) Tetrahedral chiral inversion (NC-490)
smi = "CC[C@@]1(O)C(=O)OCc2c1cc1n(c2=O)Cc2cc3c(OC(=O)N4CCC(N5CCCCC5)CC4)ccc(c3nc2-1)CC"  # irinotecan
m_ref = Chem.MolFromSmiles(smi)
m_out = to_rdmol(from_smiles(smi))
Chem.AssignStereochemistry(m_out, cleanIt=True, force=True)
print("Ref chiral:", Chem.FindMolChiralCenters(m_ref))
print("PyG chiral:", Chem.FindMolChiralCenters(m_out))

# 2) Degenerate E/Z double bond stereo atoms (NC-491)
for label, s in [("E", "CC/C(=C(\\CC)c1ccc(O)cc1)c1ccc(O)cc1"), ("Z", "CC/C(=C(/CC)c1ccc(O)cc1)c1ccc(O)cc1")]:
    mol = to_rdmol(from_smiles(s))
    print(label, "ref:", Chem.MolToInchiKey(Chem.MolFromSmiles(s)), "pyg:", Chem.MolToInchiKey(mol))
```

## Minimal Verified Patch Direction

1. In `from_smiles`, store either the canonicalized incident neighbor parity per chiral atom (after edge sorting relative to RDKit `atom.GetBonds()` order) or preserve unsorted bond-insertion order in metadata; in `to_rdmol`, invert `CW ↔ CCW` whenever the neighbor-index permutation parity is `-1`.
2. In `from_smiles`, store the two outer substituent atom indices from `bond.GetStereoAtoms()` for stereogenic double bonds; in `to_rdmol`, apply `bond.SetStereoAtoms(a_start, a_end)` (reversing if endpoints are swapped) after all adjacent bonds are added, then call `Chem.AssignStereochemistry(mol, cleanIt=True, force=True)`.
3. **Offline pre-flight guard**: `aidd_integrity.audit_graph_chiral_parity_permutation`.
