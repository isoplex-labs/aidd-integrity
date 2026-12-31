# Disclosure Packet 04 — gufe (`Fe(II) → Fe(III)` Charge Shift, `E/Z` Serialization & Isotope Loss)

- **Repository**: `https://github.com/OpenFreeEnergy/gufe`
- **Verified Revision**: `HEAD` (`2a162894b87aafafedc5b2322197e51833677471`)
- **Atlas IDs**: `NC-468` (`CRITICAL`, `C1/M01`), `NC-466` (`HIGH`, `C1/M01`), `NC-467` (`MEDIUM`, `C1/M01`)
- **Source Locations**: `src/gufe/components/proteincomponent.py:295-315, 625-634`; `src/gufe/components/smallmoleculecomponent.py:281-285`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

1. **Divalent `Fe(II)` silently promoted to `+3 e` (`NC-468`)**: `ProteinComponent` import misassigns explicit `FE2` (`+2`) sites to `+3 e`, shifting total metalloprotein net charge by `+1 e` and misallocating counterions.
2. **`SmallMoleculeComponent` JSON round-trip strips `E/Z` double-bond stereo (`NC-466`)**: Serialization and subsequent stereo cleanup discard ordered double-bond substituent references, collapsing distinct `E`/`Z` alkene graphs to identical unspecified InChIKeys.
3. **`ProteinComponent` strips atomic isotope numbers (`NC-467`)**: Isotopically labeled peptides (e.g., `13C` Ala–Gly, `147.0725 Da`) revert to unlabeled mass (`146.0691 Da`) and collide on identical `GufeKey`s.

## Quantitative Verification

- **`NC-468`**: Across `7/7` RCSB `FE2`+`AKG` crystal structures (`1DRT`, `1DRY`, `1H2L`, `1OII`, `1OS7`, `2FD8`, `3OUJ`), `ProteinComponent` assigns `+3 e` instead of `+2 e` (even when `2+` is explicitly populated, which OpenMM's native reader preserves as `+2`), shifting net system charge by `+1 e` and altering bare Fe–AKG vacuum point-charge Coulomb energy by `-193.94 kcal/mol` on average (range `-185.71` to `-206.74 kcal/mol`).
- **`NC-466`**: Across `30/30` ChEMBL 35 `E/Z` alkene pairs (`to_dict → gc → from_dict`), `30/30` (`100%`) collapse graph InChIKeys (vs `0/30` patched), allowing strict graph-level stereochemical filters to pass opposite geometric isomers.

## Minimal Standalone Reproducer

```python
from rdkit import Chem
from gufe import SmallMoleculeComponent

for tag, smi in [("E", "CC/C(=C(\\CC)c1ccc(O)cc1)c1ccc(O)cc1"), ("Z", "CC/C(=C(/CC)c1ccc(O)cc1)c1ccc(O)cc1")]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    comp = SmallMoleculeComponent.from_rdkit(mol)
    d = comp.to_dict()
    del comp
    restored = SmallMoleculeComponent.from_dict(d)
    m2 = Chem.RemoveHs(restored.to_rdkit())
    Chem.AssignStereochemistry(m2, cleanIt=True, force=True)
    print(tag, Chem.MolToInchiKey(m2))
```

## Minimal Verified Patch Direction

1. In `proteincomponent.py`, honor explicit PDB/mmCIF formal charges (and `FE2` residue template `+2`) without overwriting `Fe(II)` with `+3`, and retain per-atom isotope numbers in topology serialization and `GufeKey` hashing.
2. In `smallmoleculecomponent.py`, serialize explicit RDKit double-bond `GetStereoAtoms()`, stereo enums, and adjacent single-bond directions so `from_dict` reconstructs exact `E/Z` stereochemistry before stereo cleanup.
3. **Offline pre-flight guard**: `aidd_integrity.audit_metal_oxidation_and_cif_charges`.
