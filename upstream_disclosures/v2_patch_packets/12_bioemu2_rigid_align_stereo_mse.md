# Disclosure Packet 12 — BioEmu-2 (`weighted_rigid_align` Translation, RDKit Stereo/Charge & `MSE` Export)

- **Repository**: `https://github.com/microsoft/bioemu2`
- **Verified Revision**: `0.1.0rc0` (`c87387a640c2a63d4a187f24c55e93552429903e`)
- **Atlas IDs**: `NC-531` (`CRITICAL`, `C4/M11`), `NC-532`–`NC-537` (`HIGH`/`MEDIUM`, `C1/M01`, `C1/M04`)
- **Source Locations**: `src/bioemu2/denoising/rigid_align.py:139-152, 193-208`; `src/bioemu2/structure/inference_inputs.py:309-323, 419-433, 588-644`; `src/bioemu2/structure/templates.py:284-352`; `src/bioemu2/structure/cif.py:103-216`; `src/bioemu2/trajectory_io.py:40-59`; `src/bioemu2/data_interface/cif.py:273-280, 345-371`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests (`17/17` controls passed cleanly).

## Summary

Seven live-reproduced, patch-verified `exit 0` discrepancies in rigid alignment, RDKit graph extraction, and mmCIF/trajectory serialization:

1. **`weighted_rigid_align` returns unrotated centroid difference as translation (`NC-531`, `CRITICAL`)**: While the returned aligned coordinates `z` are accurate (`7.15e-7 Å`), the returned translation `t` equals `mu_target - mu_source` rather than `mu_target - mu_source @ R^T`. Reapplying `(R, t)` as `X @ R^T + t` produces a **`3.866666 Å`** reconstruction error (`[3.1333, -3.6667, 2.0]` vs exact `[7.0, -3.0, 2.0]`; patched error `2.38e-7 Å`).
2. **RDKit extraction strips ligand stereochemistry (`NC-532`) and formal charges (`NC-533`)**: Extracting RDKit graphs from BioEmu-2 structure templates loses `4/4` `R/S` and `E/Z` descriptors and resets protonated amine (`+1`) and CCD `Zn2+` (`+2`) formal charges to `[0, 0, 0, 0, 0, 0]` and `[0]`.
3. **Modified residues (`MSE`) exported as `'X'`, dropping all modifications on re-import (`NC-537`)**: Round-tripping `1A8O` (71 residues, `4` selenomethionines at positions `1, 35, 64, 65`) writes `'X'` into `_entity_poly` canonical sequences and empties the re-imported modifications list (`4 → 0`).
4. **Non-polymer `ATOM`/`label_seq_id=1` (`NC-534`)**, **MDTraj trajectory CIF drops formal charges to `'?'` (`NC-535`)**, and **SMILES template naming depends on input string order (`NC-536`)** (`CCCO` vs `OCCC` yield different heavy-atom names because `CanonicalRankAtoms` runs after `AddHs`).

## Minimal Standalone Reproducer (`NC-531`)

```python
import torch
from bioemu2.denoising.rigid_align import weighted_rigid_align

x = torch.tensor([[[1.,1.,1.],[3.,1.,1.],[1.,4.,1.],[1.,1.,5.],[2.,3.,4.]]])
R = torch.tensor([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
t = torch.tensor([7.,-3.,2.])
w = torch.arange(1., 6.)[None]
y = x @ R.T + t
z, R_hat, t_hat = weighted_rigid_align(x, y, w, w.bool())
print("Returned t:", t_hat.flatten().tolist(), "Expected:", t.tolist())
print("Reconstruction max error (A):", (x @ R_hat.mT + t_hat - z).abs().max().item())
```

## Minimal Verified Patch Direction

- In `rigid_align.py:139-152`, return `t = mu_target - mu_source @ R.transpose(-1, -2)`.
- In `inference_inputs.py`, call `atom.SetFormalCharge(int(q))` from `structure.charge` and preserve stereo via `AssignStereochemistryFrom3D` / explicit template stereo; in `trajectory_io.py`, forward `formal_charge` to `Topology.add_atom`.
- In `structure/cif.py` and `data_interface/cif.py`, emit `HETATM` + `label_seq_id='.'` for `NONPOLYMER` entities and map CCD modified residues (`MSE → M`) to canonical parent one-letter codes in `_entity_poly`.
- In `templates.py`, sort heavy-atom indices by heavy-atom `CanonicalRankAtoms` prior to `AddHs`.
- **Offline pre-flight guards**: `aidd_integrity.audit_rigid_transform_and_dihedral_singularity`, `aidd_integrity.audit_metal_oxidation_and_cif_charges`.
