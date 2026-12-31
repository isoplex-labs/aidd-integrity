# Disclosure Packet 13 — PLINDER (Missing Formal Charge Metal Hydrides & Asymmetric ECFP4 Leakage)

- **Repository**: `https://github.com/plinder-org/plinder`
- **Verified Revision**: `1.1.0` (`177c0bdaf12e909e16c3db602ba0c9b4794c88c1`)
- **Atlas IDs**: `NC-498` (`HIGH`, `C1/M01`), `NC-499` (`HIGH`, `C5/M15`)
- **Source Locations**: `src/plinder/data/annotations/cif_utils.py:411-431, 1309-1339`; `src/plinder/core/scores/ligand.py:85-112, 141-167`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

1. **Missing `pdbx_formal_charge` converts divalent metal ions into neutral atoms/hydrides (`NC-498`)**: When `_atom_site.pdbx_formal_charge` is omitted or populated with `'?'`, `cif_utils.py` skips CCD charge recovery and passes bondless metal singletons to RDKit, which infers implicit hydrogens on `Mg`/`Ca` (`[MgH2]`, `[CaH2]`) and sets `Fe`/`Mn`/`Zn` to neutral `0`.
2. **Asymmetric grouping under-reports cross-set ligand similarity leakage (`NC-499`)**: `cross_ligand_chemical_similarity` groups candidate pairs by the **target** set before mapping query systems and keeping the first occurrence, making maximum cross-set ECFP4 Tanimoto scores depend on pair direction and numerical ID ordering.

## Quantitative Verification

- **`NC-498`**: Across `52` divalent metal sites in `28` RCSB crystal structures (`5` Ca, `19` Fe2, `8` Mg, `5` Mn, `15` Zn) plus PLINDER's bundled `2Y4I` `ATP–MG` fixture, **`52/52` (`100%`)** lose their `+2` formal charge and `13/52` (`25.0%`, all Mg/Ca) become neutral metal hydrides (`[MgH2]`, `[CaH2]`), causing charge-aware metal-coordination fingerprints (`ProLIF` +2 SMARTS) to drop **`185/185`** coordination contacts.
- **`NC-499`**: Across `10` random splits of `200` Lipophilicity molecules (`20` Murcko scaffolds × `10` ligands), **`65/322` (`20.19%`)** true test leaks (`ECFP4 >= 60`) are explicitly under-reported below `60` (`106/322 = 32.92%` under `test_first` ID ordering; an additional `108` rows are missing from output, yielding `53.73%` missed leakage if missing rows are treated as clean).

## Minimal Verified Patch Direction

1. In `cif_utils.py`, recover unique formal charges from the mmCIF Chemical Component Dictionary (CCD) for monatomic metal ions whenever `_atom_site.pdbx_formal_charge` is missing or `'?'`, and call `atom.SetNoImplicit(True)` before RDKit sanitization.
2. In `scores/ligand.py:85-112`, orient every similarity pair `(query_id, target_id)` strictly by query-set membership before taking the maximum similarity per query ligand and per query system.
3. **Offline pre-flight guard**: `aidd_integrity.audit_metal_oxidation_and_cif_charges`.
