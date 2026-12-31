# Disclosure Packet 07 — REINVENT4 (`LibInvent` Chiral Inversion, `DoubleSigmoid` NaN & Scoring Cache)

- **Repository**: `https://github.com/MolecularAI/REINVENT4`
- **Verified Revision**: `4.9.34` (`98816bf051eb76689692769ff432c7a07dc2aed7`)
- **Atlas IDs**: `NC-502` (`CRITICAL`, `C1/M04`), `NC-503`–`NC-509` (`HIGH`/`MEDIUM`, `C1`/`C3`/`C5`)
- **Source Locations**: `reinvent/chemistry/library_design/bond_maker.py:68-81`; `reinvent/scoring/transforms/sigmoid_functions.py:35-52`; `reinvent/scoring/scorer.py:68-85`; `reinvent/scoring/aggregators/means.py:39-42, 59-72`; `reinvent/runmodes/RL/memories/filters/scaffold_filter.py:134-166`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Eight live-reproduced, patch-verified `exit 0` discrepancies across generative chemistry attachment and RL scoring:

1. **LibInvent tetrahedral chiral inversion (`NC-502`, `CRITICAL`)**: `bond_maker.py` appends the new decoration bond to the end of the atom's adjacency list and deletes the dummy attachment atom without inverting RDKit `CW/CCW` chirality on odd neighbor permutations. Joining enantiomeric ibuprofen scaffolds `C[C@H](*)C(=O)O` and `C[C@@H](*)C(=O)O` with `*c1ccc(CC(C)C)cc1` yields inverted `[S, R]` instead of exact `[R, S]` (`100%` inversion).
2. **`E/Z` alkene collapse (`NC-503`)**: Both `LibInvent` and `LinkInvent` delete dummy bonds without transferring `BondDir` slash/backslash markers onto the new connecting single bond, collapsing distinct `E`/`Z` products into unspecified SMILES and marking the batch `[VALID, DUPLICATE]`.
3. **Randomization strips stereochemistry (`NC-504`)** & **chiral `CustomAlerts` ignores `useChirality=True` (`NC-505`)**.
4. **`DoubleSigmoid` converts `NaN` to finite `0.0` (`NC-506`)**: Pre-allocating a `float32` zero array leaves `NaN` inputs as `0.0`, defeating downstream `NaN` weight redistribution and halving aspirin's equal-weight aggregate reward with QED (`0.550122 → 0.275061`).
5. **Fragment-score cache keyed by full-product SMILES (`NC-508`)**: LinkInvent fragment descriptors (`*CC*` MW `30.07` vs `*OCCO*` MW `62.068` assembling to the same product) return `[30.07, 30.07]` forward and `[62.068, 62.068]` reversed.
6. **Zero-weight finite endpoint defeats `NaN` missingness guard (`NC-509`)**: With QED `weight=0` (finite) and external endpoint `weight=1` (`NaN`), geometric mean returns perfect reward **`1.0`** and arithmetic mean returns **`0.0`** instead of `NaN`.
7. **`ScaffoldSimilarity.peek_penalty` queries raw unmapped scaffold (`NC-507`)**, letting overflowed similar scaffolds bypass Inception replay penalties.

## Minimal Verified Patch Direction

- In `bond_maker.py:68-81`, count neighbors following each dummy attachment atom; if odd, call `atom.InvertChirality()` before bond edits, and copy/orient dummy `BondDir` onto the newly created single bond (verified to restore exact `[R, S]` and `[VALID, VALID]`).
- In `sigmoid_functions.py:35-52`, initialize output with `np.full_like(x, np.nan)` so `NaN` entries propagate cleanly.
- In `means.py:39-42, 59-72`, mask zero-weight endpoints before checking active-weight missingness and emit `NaN` when active positive weight sums to `0`.
- In `compute_scores.py`, bypass whole-product caching (or key by `(product_smiles, fragment_smiles)`) for fragment components; in `scaffold_filter.py`, resolve the representative similarity bucket in `peek_penalty(..., record=False)`.
- **Offline pre-flight guards**: `aidd_integrity.audit_graph_chiral_parity_permutation`, `aidd_integrity.audit_retrosynthesis_stereo_and_weights`.
