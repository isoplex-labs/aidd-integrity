# Native Core Silent-Failure Candidate Pool (`evidence/native_core_hunt`)

**Embargo Notice**: All unpatched upstream findings in this directory are embargoed for responsible disclosure until preprint release.

## Files
- `native_core_candidates.csv`: Machine-readable ledger of **31 live-reproduced `exit 0` silent scientific corruptions** (`NC-01` through `NC-31`, including `openmmforcefields 0.15.1` × `parmchk2` Bug 2 quantification) plus **3 secondary/boundary findings** (`SEC-01` through `SEC-03`), verified unfixed at upstream `HEAD` as of `2026-12-30`.
- `negative_controls.csv`: Machine-readable ledger of **16 verified clean negative controls** (`NEG-01` through `NEG-16`) tested under identical audit conditions.
- `SHA256SUMS`: Integrity checksums for files in this directory.
- Narrative companion & mechanism clustering: `../../dossiers/NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`.

## Selection Guidance
This directory is intentionally decoupled from `README.md`, `manuscript/`, and numbered wave tables (`TABLE_00`–`TABLE_15`) so candidate items can be selectively promoted into final manuscript display items, SDK guards, and responsible-disclosure MREs without merge conflicts.
