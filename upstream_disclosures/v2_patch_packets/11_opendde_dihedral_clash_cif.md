# Disclosure Packet 11 — OpenDDE (Planar Trans Dihedral Collapse, `cdist` Clashes & mmCIF Metadata Loss)

- **Repository**: `https://github.com/aurekaresearch/OpenDDE`
- **Verified Revision**: `2.0.1` (`41f404af54df1a810c22d256cc9f314dbbf9a149`)
- **Atlas IDs**: `NC-530` (`CRITICAL`, `C4/M11`), `NC-529` (`HIGH`, `C4/M11`), `NC-522`–`NC-528` (`HIGH`/`MEDIUM`, `C1/M01`)
- **Source Locations**: `opendde/tfg/potentials.py:222-236, 259-270, 840-876`; `opendde/metrics/clash.py:129-145, 242-255`; `opendde/data/utils.py:607-750, 989-990`; `opendde/data/core/parser.py:267-531`; `opendde/data/tools/rewrite_biotite.py:27-38`; `opendde/data/inference/json_parser.py:424-430, 525-560`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Nine live-reproduced, patch-verified `exit 0` discrepancies spanning TFG steering geometry, clash evaluation, and PDB/mmCIF round-tripping:

1. **Planar `trans` dihedral (`π`) collapses to `0.0 rad` (`NC-530`, `CRITICAL`)**: `StereoBondPotential` multiplies the dihedral magnitude by `sign(dot(cross(n1, n2), b2))`; for ideal planar antiparallel `trans` bonds (`φ = ±π`), the triple product is `0`, collapsing `|φ|` from `3.141593` to `0.0 rad` and injecting a spurious `+2.617993 rad` steering penalty.
2. **Translation-sensitive float32 clash false positives (`NC-529`)**: `clash.py` uses default matmul-based `torch.cdist`, where subtracting large squared coordinate norms cancels in `float32`; translating two `1.25 Å`-separated 26-atom chains (`0` clashes below `1.1 Å`) by `(+4096, +4096, +4096) Å` flips reported clashes from `0 (False)` to `26 (True)`.
3. **mmCIF / PDB metadata & bond loss (`NC-522`–`NC-528`)**:
   - `NC-522`: PDB-to-mmCIF omits `occupancy`/`b_factor` on read and overwrites them with `1.0`/`0.0` (`267/754` zero-occ rows on `3NIR`; `644/644` B-factors zeroed on `1A8O`).
   - `NC-523`: Overwrites `_atom_site.auth_seq_id` with sequential indices (`7,454/12,956` atoms shifted on antibody `1IGT`, including all `176/176` insertion-code atoms, e.g., `B 52A → 53A`).
   - `NC-524`: Erases all `534/534` alternate conformer `altloc` labels (`A/B/C/D → '.'`) on `3NIR`.
   - `NC-525`: Writes numeric `label_seq_id = '1'` instead of `'.'` on all `172/172` `HEM` atoms in `4HHB`.
   - `NC-526`: `rewrite_biotite.py` omits `metalc`, dropping `4/4` `HIS NE2–HEM FE` coordination links in `4HHB`.
   - `NC-527`: Truncates `_entity_poly_seq` to resolved coordinates only, dropping `136` unobserved residues in `2Y4I`.
   - `NC-528`: SMILES ligand featurization writes every bond as `BondType.ANY (0)`, turning `[1,1,1,2,1]` into `['?','?','?','?','?']` in `_chem_comp_bond`.

## Minimal Verified Patch Direction

- In `potentials.py`, compute signed dihedral with `torch.where(ipr > 0, -phi, phi)` (or standard `atan2`) so `ipr == 0` preserves `±π` rather than multiplying by `0`.
- In `clash.py`, pass `compute_mode="donot_use_mm_for_euclid_dist"` to `torch.cdist` (or center coordinates by shared mean first).
- In `data/utils.py`, `parser.py`, `rewrite_biotite.py`, and `json_parser.py`: request `extra_fields=["occupancy", "b_factor"]`, preserve `auth_seq_id`/`label_alt_id`/non-polymer `label_seq_id='.'`, map `metalc → COORDINATION`, retain full parsed `_entity_poly_seq`, and map RDKit `BondType` enums explicitly instead of `BondType.ANY`.
- **Offline pre-flight guards**: `aidd_integrity.audit_rigid_transform_and_dihedral_singularity`, `aidd_integrity.audit_metal_oxidation_and_cif_charges`.
