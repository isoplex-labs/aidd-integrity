# Disclosure Packet 08 — AiZynthFinder (`E/Z` Stock Collision, Fingerprint Cache, Weighted Scorer & MCTS Pruning)

- **Repository**: `https://github.com/MolecularAI/aizynthfinder`
- **Verified Revision**: `4.4.1` (`21ff546d5f22331b078390a2f12dc04defc3f39c`)
- **Atlas IDs**: `NC-510` (`CRITICAL`, `C1/M01`), `NC-511`–`NC-515` (`HIGH`/`MEDIUM`, `C3`/`C5`)
- **Source Locations**: `aizynthfinder/chem/mol.py:57-64, 112-117, 155-177`; `aizynthfinder/context/scoring/scorers.py:54-75, 92-104`; `aizynthfinder/analysis/routes.py:170-182, 219-251, 279-304`; `aizynthfinder/search/mcts/node.py:380-406, 527-534`; `aizynthfinder/analysis/tree_analysis.py:361-387`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Six live-reproduced, patch-verified `exit 0` discrepancies across retrosynthetic stock matching, caching, scoring, and search:

1. **`E/Z` double-bond stereo erasure in stock lookup (`NC-510`, `CRITICAL`)**: `Molecule` parses SMILES with `sanitize=False` and calls `SanitizeMol` without `Chem.AssignStereochemistry(mol, cleanIt=True, force=True)`. Both `E`- and `Z`-cinnamic acid collapse to unspecified `WBYWAXJHAXSJNI-UHFFFAOYSA-N` (vs exact RDKit `VOTSOKGWSA-N` and `SREVYHEPSA-N`). With an `E`-only stock, `Z`-cinnamic methyl ester is falsely returned as `is_solved = True` with an in-stock route.
2. **Morgan fingerprint cache ignores `chiral` flag (`NC-511`)**: `Molecule.fingerprint` caches by `(radius, nbits)` only; querying achiral then chiral Morgan fingerprints on `(R)`- and `(S)`-ibuprofen yields `8` and `7` bit errors and collapses enantiomer Hamming distance from `7` to `0`.
3. **`CombinedScorer` geometric mean ignores weights (`NC-512`)**: On a one-step aspirin route with component scores `[1.0, 0.5]`, weights `[1, 3]` and `[3, 1]` both return unweighted `0.707107` instead of exact weighted geometric means `0.594604` and `0.840896`.
4. **`RouteCollection.rescore` desynchronizes distance matrix & metadata (`NC-513`)**: Reordering 3 cached aspirin routes (`[1, 2, 0]`) leaves `distance_matrix` off by `0.354503`, shifts identical cluster pair `(0, 1) → (1, 2)`, and keeps stale `route_metadata` `[1, 2, 3]` instead of `[2, 3, 1]`.
5. **MCTS cycle pruning checks sibling template outcomes (`NC-514`)**: Checking all `reaction.reactants` instead of only `reaction.reactants[reaction.index]` prunes valid acyclic regioisomer solutions (`0` solved routes vs `1` valid solved route).
6. **`_collect_top_items` skips deduplication when `len(candidates) <= nmin` (`NC-515`)**: Emits `2` identical single-step methyl salicylate routes under default `nmin = 5` vs `1` unique route under `nmin = 1`.

## Minimal Standalone Reproducer

```python
from rdkit import Chem
from aizynthfinder.chem import Molecule

for tag, smi in [("E", "O=C(O)/C=C/c1ccccc1"), ("Z", "O=C(O)/C=C\\c1ccccc1")]:
    m_az = Molecule(smiles=smi)
    m_rd = Chem.MolFromSmiles(smi)
    print(tag, "AiZynthFinder:", m_az.inchi_key, "RDKit:", Chem.MolToInchiKey(m_rd))
```

## Minimal Verified Patch Direction

- Call `Chem.AssignStereochemistry(mol, cleanIt=True, force=True)` after `SanitizeMol` on both `rd_mol` and `mapped_mol` in `chem/mol.py` (re-index existing stocks from source SMILES), and include `chiral` in `Molecule.fingerprint` cache keys `(radius, nbits, chiral)`.
- In `scorers.py`, compute `prod(x_i ** (w_i / sum(w)))` in `mean-geometric`; in `routes.py`, permute `route_metadata` and invalidate cached `distance_matrix`/clusters on `rescore`.
- In `mcts/node.py`, inspect only `reaction.reactants[reaction.index]` during ancestor pruning; in `tree_analysis.py`, deduplicate by reaction-tree hash unconditionally before applying `nmin/nmax`.
- **Offline pre-flight guard**: `aidd_integrity.audit_retrosynthesis_stereo_and_weights`.
