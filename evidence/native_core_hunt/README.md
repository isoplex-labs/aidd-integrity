# Native Core & Full-Stack Silent-Failure Candidate Pool (`evidence/native_core_hunt`)

**Embargo Notice**: All unpatched upstream findings in this directory are embargoed for responsible disclosure until preprint release.

## Files
- `native_core_candidates.csv`: Round-1 ledger of **31 live-reproduced `exit 0` silent scientific corruptions** (`NC-01`–`NC-31`, including live `openmmforcefields 0.15.1` × `parmchk2` Bug 2 quantification) plus **3 secondary/boundary findings** (`SEC-01`–`SEC-03`), verified unfixed at upstream `HEAD` as of `2026-12-30`.
- `native_core_candidates_r2.csv`: Round-2 ledger of **101 additional live-reproduced `exit 0` silent scientific corruptions** (`NC-32`–`NC-132`) verified unfixed at upstream `HEAD` as of `2026-12-30` across 2026 AI co-folding/design, cheminformatics/docking, MD/FEP, and MLIP/ASE/analysis toolchains — plus explicitly separated entries for `5` installed-only bugs already fixed at `HEAD` (`INST-01`–`INST-05`) and `3` unfixed bugs with existing upstream issues (`ISS-01`–`ISS-03`).
- `negative_controls.csv`: Machine-readable ledger of **35 verified clean negative controls** (`NEG-01`–`NEG-35`) audited across both rounds.
- `SHA256SUMS`: Integrity checksums for all files in this directory.

## Companion Dossiers
- Round 1 (`NC-01`–`NC-31`): `../../dossiers/NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`
- Round 2 (`NC-32`–`NC-132` + Combined Top-16 Shortlist): `../../dossiers/NATIVE_CORE_ROUND2_CANDIDATES.md`
- Dedicated `parmchk2` C-source & ASLR forensics: `../../dossiers/W10_parmchk2_c_forensics.md`

## Selection Guidance
This directory is intentionally decoupled from `README.md`, `manuscript/`, and numbered wave tables (`TABLE_00`–`TABLE_15`) so candidate items can be selectively promoted into final manuscript display items, SDK guards, and responsible-disclosure MREs without merge conflicts.
