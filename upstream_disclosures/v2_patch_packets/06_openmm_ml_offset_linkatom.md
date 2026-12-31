# Disclosure Packet 06 — openmm-ml (`NonbondedForce` Offsets, Link-Atom PBC Wrapping & Reaction Field)

- **Repository**: `https://github.com/openmm/openmm-ml`
- **Verified Revision**: `1.9` (`3096b77f31b1aa8d4d68ee9f29acf921f7668987`)
- **Atlas IDs**: `NC-473` (`CRITICAL`, `C2/M06`), `NC-474` (`HIGH`, `C2/M06`), `NC-475` (`HIGH`, `C2/M06`)
- **Source Locations**: `openmmml/embeddings/utilities.py:154-155, 450-473, 504-505`; `openmmml/embeddings/mechanicalembedding.py:149`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests.

## Summary

Three silent energy errors occur in `MLPotential.createMixedSystem` (all `exit 0`):

1. **Dropped `NonbondedForce` particle/exception parameter offsets (`NC-473`)**: `createMixedSystem` ignores active `NonbondedForce` particle/exception charge offsets inside the ML region and leaves a residual `1–4` exception across the ML boundary, shifting the `λ = 0` pure-MM endpoint away from the original MM Hamiltonian.
2. **Non-MIC link-atom placement across periodic faces (`NC-474`)**: Covalent ML/MM boundary link-atom capping computes `r_cap = r_qm + alpha * (r_mm - r_qm)` from raw Cartesian coordinates without applying minimum-image periodic displacement, producing huge energy spikes whenever a peptide spans a periodic box face.
3. **Omitted reaction-field terms in interpolated Coulomb (`NC-475`)**: Under `CutoffPeriodic` reaction-field electrostatics, the interpolated mechanical-embedding custom Coulomb force omits the OpenMM $k_{\text{rf}}$ and $c_{\text{rf}}$ terms at `λ = 0`.

## Quantitative Verification

- **`NC-473`**: On a constrained Na⁺/Cl⁻ pair in `244` TIP3P waters (`η = 0.5`), `λ = 0` shifts by **`-260.503980 kJ/mol`** (`-62.2619 kcal/mol`). On explicitly solvated `ACE–ALA–NME` (`343` TIP3P waters, `ANI-1ccx` member 0, `4` starting conformations × `11` `λ` windows), paired thermodynamic integration shifts by **`-15.0357 kJ/mol` (`-3.5936 kcal/mol`)**, `95% t-CI [-17.3058, -12.7656] kJ/mol`.
- **`NC-474`**: Across `200` frames of a `1 ps` periodic-face trajectory of `ACE–ALA–NME` (`ALA C – NME N` boundary), **`94/200` (`47.0%`)** frames (`94/94` face-crossing, `0/106` interior) exhibit link-atom cap jumps up to `0.1819 nm` and energy spikes of **`+382.5` to `+1,343.5 kJ/mol`** (mean `+749.61 kJ/mol` on crossing frames).
- **`NC-475`**: On `TIP3P` water under `CutoffPeriodic` reaction field at `λ = 0`, energy shifts from `-19.67557` to `-19.35016 kJ/mol` and $F_x$ from `-247.15119` to `-241.59715 kJ/mol/nm`.

## Minimal Verified Patch Direction

1. In `openmmml/embeddings/utilities.py:450-473` and `mechanicalembedding.py:149`, evaluate and transfer active `NonbondedForce` particle and exception parameter offsets consistently into the ML-region masking/interpolation logic and zero all intra-ML `1–4` exceptions.
2. In `utilities.py:154-155`, apply periodic minimum-image wrapping to `(r_mm - r_qm)` when the system uses periodic boundary conditions before placing the link atom.
3. In `utilities.py:504-505`, add OpenMM's exact reaction-field expression $k_{\text{rf}} r^2 - c_{\text{rf}}$ when `NonbondedForce.getNonbondedMethod() == CutoffPeriodic`.
