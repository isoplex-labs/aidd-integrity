# Native Core & Full-Stack Silent-Failure Candidate Pool (`evidence/native_core_hunt`)

**Embargo Notice**: All unpatched upstream findings in this directory are embargoed for responsible disclosure until preprint release.

## Summary Totals (Rounds 1 + 2 + 3, Verified `2026-12-30`)
- **228 live-reproduced, `exit 0`, upstream-`HEAD`-unfixed (0 prior open issues) silent scientific corruptions** (`NC-01`–`NC-228`) across **40+ authoritative AIDD toolchains**:
  - `native_core_candidates.csv` (**Round 1**, `NC-01`–`NC-31`): `31` unfixed-at-HEAD hits + `3` secondary/boundary (`SEC-01`–`SEC-03`).
  - `native_core_candidates_r2.csv` (**Round 2**, `NC-32`–`NC-132`): `101` unfixed-at-HEAD hits + `5` installed-only fixed at HEAD (`INST-01`–`INST-05`) + `3` open upstream issues (`ISS-01`–`ISS-03`).
  - `native_core_candidates_r3.csv` (**Round 3**, `NC-133`–`NC-228`): `96` unfixed-at-HEAD hits + `10` open upstream issues (`ISS-04`–`ISS-13`) + `4` installed-only fixed-at-HEAD groups (`INST-06`–`INST-09`).
- **45 verified clean negative control groups** (`NEG-01`–`NEG-45`) in `negative_controls.csv` (including `Dimorphite-DL 2.1.0` 0 silent bugs, `PLUMED 2.10.3` 56/56 core CVs analytical force/virial clean, `MACE 0.3.18` float64 stress/forces clean, and `OpenFF NAGL` single-molecule permutation invariance).
- `SHA256SUMS`: Integrity checksums for all files in this directory.

## Companion Dossiers
- Round 1 (`NC-01`–`NC-31`, native C/C++/Fortran core): `../../dossiers/NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`
- Round 2 (`NC-32`–`NC-132`, AI co-folding, RDKit/Meeko/OpenFF/ProLIF/Chemprop, GROMACS/OpenMM/OpenFE/ParmEd, ASE/Vina/GNINA/MDTraj/MDA): `../../dossiers/NATIVE_CORE_ROUND2_CANDIDATES.md`
- Round 3 (`NC-133`–`NC-228`, PDBFixer/BioPython/Biotite/Gemmi/FreeSASA, PoseBusters/DockQ/alchemlyb/pymbar/spyrmsd, PLUMED/xTB, NAGL/Interchange/geomeTRIC/AF3/AtomWorks/BindCraft/PLIP/PROPKA/PDB2PQR/ACPYPE): `../../dossiers/NATIVE_CORE_ROUND3_CANDIDATES.md`
- Dedicated `parmchk2` C-source & ASLR forensics: `../../dossiers/W10_parmchk2_c_forensics.md`

## Selection Guidance
This directory is intentionally decoupled from `README.md`, `manuscript/`, and numbered wave tables (`TABLE_00`–`TABLE_15`) so candidate items can be selectively promoted into final manuscript display items, SDK guards, and responsible-disclosure MREs without merge conflicts.
