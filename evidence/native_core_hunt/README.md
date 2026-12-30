# Native Core & Full-Stack Silent-Failure Candidate Pool (`evidence/native_core_hunt`)

**Embargo Notice**: All unpatched upstream findings in this directory are embargoed for responsible disclosure until preprint release.

## Files
- `native_core_candidates.csv`: Round-1 ledger of **31 live-reproduced `exit 0` silent scientific corruptions** (`NC-01`–`NC-31`) plus **3 secondary/boundary findings** (`SEC-01`–`SEC-03`), verified unfixed at upstream `HEAD` as of `2026-12-30`.
- `native_core_candidates_r2.csv`: Round-2 ledger of **101 live-reproduced `exit 0` silent scientific corruptions** (`NC-32`–`NC-132`) verified unfixed at upstream `HEAD` across co-folding/design, cheminformatics/docking, MD/FEP, and MLIP/ASE/analysis toolchains — plus explicitly separated entries for `5` installed-only bugs already fixed at `HEAD` (`INST-01`–`INST-05`) and `3` unfixed bugs with existing upstream issues (`ISS-01`–`ISS-03`).
- `native_core_candidates_r3.csv`: Round-3 ledger of **96 live-reproduced `exit 0` silent scientific corruptions** (`NC-133`–`NC-228`) across structure preparation, referee metrics (`PoseBusters`, `DockQ v2`, `pymbar`, `alchemlyb`), `pKa`/QM optimization, `ACPYPE`, `PLUMED`, and `xTB` — plus `10` open-issue controls (`ISS-04`–`ISS-13`) and `4` installed-only controls (`INST-06`–`INST-09`).
- `native_core_candidates_r4.csv`: Round-4 ecosystem-expansion ledger of **51 strictly deduplicated, live-reproduced `exit 0` silent scientific corruptions** (`NC-229`–`NC-279`) verified unfixed at upstream `HEAD` across newly audited docking, cheminformatics, MolML, inverse-folding, neural-potential, and trajectory packages (`PoseCheck`, `ODDT`, `ProDy`, `ProteinMPNN`, `MolScrub`, `DeepChem`, `Smina`, `TorchANI 2`, `tblite / GFN2-xTB`, plus uncovered defect paths in `PDB2PQR`, `PROPKA`, `PLIP`, `BioPython`, `Biotite`, `spyrmsd`, `pymbar`, `alchemlyb`).
- `negative_controls.csv`: Machine-readable ledger of **57 verified clean negative controls** (`NEG-01`–`NEG-57`) audited across Rounds 1–4.
- `SHA256SUMS`: Integrity checksums for all files in this directory.

## Companion Dossiers
- Round 1 (`NC-01`–`NC-31`): `../../dossiers/NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`
- Round 2 (`NC-32`–`NC-132`): `../../dossiers/NATIVE_CORE_ROUND2_CANDIDATES.md`
- Round 3 (`NC-133`–`NC-228`): `../../dossiers/NATIVE_CORE_ROUND3_CANDIDATES.md`
- Round 4 (`NC-229`–`NC-279` + Quantitative Ablations & `AtlasProbeBench`): `../../dossiers/W18_round4_ecosystem_expansion_and_probebench.md`
- Dedicated `parmchk2` C-source & ASLR forensics: `../../dossiers/W10_parmchk2_c_forensics.md`
