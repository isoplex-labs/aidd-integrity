# W20 — Round-8 Active Supply-Chain Downstream Counterfactual Benchmark & Public GitHub Code Exposure Census (`evidence/supplementary_w20`)

This directory archives the complete paired CPU counterfactual experimental outputs (`24` Round-8 `NC` IDs, `141,710` live-executed data rows across 6 tracks) and the companion 18-query / `356`-repository read-only public GitHub code exposure census.

## Full Technical Report & Structured Summary
- [`reports/w20_r8_downstream_report.md`](reports/w20_r8_downstream_report.md): Complete 6-track paired counterfactual report documenting datasets, fixed commits, quantitative downstream decision deltas, and negative controls (`PyG`, `OpenADMET-Models`, `scikit-fingerprints`, `LAMMPS`, `gufe`, `cinnabar`, `PLINDER`, `openmm-ml`, `deeptime`, `MatterSim`, `Orb-models`, `NequIP`).
- `w20_r8_downstream_summary.json`: Machine-readable per-defect (`24` `NC` IDs) summary with commits, CSV SHA-256 digests, methods, quantitative metrics, and explicit limitations.

## Per-Track Machine-Readable Counterfactual CSVs (`141,710` rows total)
- `ds_w20_pyg_chiral_ez_impact.csv`: Benchmark 1 (`PyG` `NC-490`, `NC-491`) — `198` ChEMBL 37 FDA chiral drugs (`603` centers), `30` ChEMBL 35 `E/Z` alkene pairs, `290` real same-assay enantiomer potency pairs (`D3`, `SERT`, `β2-AR`), 3D `ETKDGv3`/`MMFF94` conformer shifts, and chiral pocket docking subset (`7/14` rank reversals).
- `ds_w20_openadmet_skfp_leakage_cv.csv.gz` (lossless gzip of 22 MB raw CSV): Benchmark 2 (`OpenADMET-Models` `NC-500`, `NC-501`; `scikit-fingerprints` `NC-488`, `NC-489`) — 10-seed scaffold-split leakage (`52.50%` leaked validation rows), 5-fold CV signed-RAE reversal (mean baseline wins), MaxMin integer budget doubling (`2×`), and count-Tanimoto applicability-domain collapse.
- `ds_w20_lammps_fep_respa_ewald.csv`: Benchmark 3 (`LAMMPS` `NC-461`, `NC-462`, `NC-463`) — r-RESPA vs Verlet alchemical softcore MD (`-5.238` pp gauche shift), Ewald splitting fixed-`λ=0.5` BAR shift (`-6.9017 kcal/mol`) vs full charging TI control, and Class II `PairIJ` restart TI bias (`+8.31948 kcal/mol`).
- `ds_w20_gufe_cinnabar_fep_impact.csv`: Benchmark 4 (`gufe` `NC-466`, `NC-468`; `cinnabar` `NC-464`, `NC-465`) — `7/7` real Fe(II) systems gaining `+1 e`, `E/Z` isomer collapse, `12/12` identical-model false-positive significance (`p = 0`), and `60/113` thermodynamic cycle-closure pass/fail flips upon replicate row reversal.
- `ds_w20_plinder_openmmml_impact.csv`: Benchmark 5 (`PLINDER` `NC-498`, `NC-499`; `openmm-ml` `NC-473`, `NC-474`) — metal-cofactor formal-charge checks (`2Y4I` `[MgH2]`), `65/322` true near-neighbor cross-set ligand pairs under-reported below leakage thresholds, fixed salt-pair `-260.504 kJ/mol` endpoint bias, and real neural-potential peptide ML/MM TI bias (`-3.594 kcal/mol`).
- `ds_w20_deeptime_mlip_impact.csv`: Benchmark 6 (`deeptime` `NC-469`, `NC-470`, `NC-472`; `MatterSim` `NC-496`; `Orb-models` `NC-484`, `NC-486`; `NequIP` `NC-478`) — kinetic TPT/MFPT and `3/24` TICA fixed-lag feature-selection reversals, `MatterSim` in-place mutation altering lowest-energy conformer choice on `15/16` molecules, stale ASE ingestion (`NequIP`), and `OrbMol-v2` weight control.

## Public GitHub Code Exposure Census (`356` Distinct Public Repositories)
- `ds_w20_r8_github_exposure_census.csv` & `ds_w20_r8_github_exposure_census.json`: Read-only GitHub code search audit across `18` single-term queries (`356` unique public repositories excluding upstream/author repos) with exact Wilson 95% confidence intervals.
- `SHA256SUMS`: SHA-256 integrity manifest covering all files in this directory.
