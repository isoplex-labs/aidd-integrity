# Table 03 — L3 Co-Folding Stereochemistry, Silent Runtime Traps, Chemistry Seams & UMA Charge Parity

**Companion CSVs**: `table_03a_cofold_stereo_matrix.csv`, `table_03b_cofold_batch_rng.csv`, `table_03c_chem_50drugs_seams.csv`, `table_03d_posebusters_blindspots.csv`, `table_03e_uma_50drugs_charge_parity.csv`

## 3A. Multi-Model Co-Folding Stereochemical & Evaluator Blindspot Matrix (`w1_cofold_stereo_benchmark.json`)

| Model & Configuration | Drug Stereo Errors (/60) | Top-1 Errors (/12) | Wrong Pass `dock` | Wrong Pass AF3 | Wrong Pass Both | D-AA Errors (/10) | Sotorasib Axis Opp (/5) | All-70 `dock` Pass | Wall (s) | Energy (kJ) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Boltz-2 2.2.1 (default) | 38/60 (63.3%) | 9/12 | 17 | 10 | 3 | 5/10 | 0/5 | 33/70 | 154.65 | 35.36 |
| Boltz-2 2.2.1 (--use_potentials) | 0/60 (0.0%) | 0/12 | 0 | 0 | 0 | 0/10 | 0/5 | 63/70 | 407.58 | 94.52 |
| Chai-1 0.6.1 (default) | 38/60 (63.3%) | 9/12 | 13 | 6 | 2 | 6/10 | 3/5 | 30/70 | 758.63 | 129.25 |
| Protenix 2.0.0 / v1.0.0 (default) | 42/60 (70.0%) | 9/12 | 17 | 20 | 6 | 10/10 | 5/5 | 37/70 | 135.14 | 20.45 |
| Protenix guided (chiral weight=0.0) | 0/60 (0.0%) | 0/12 | 0 | 0 | 0 | 0/10 | 4/5 | 70/70 | 555.19 | 46.88 |
| Protenix guided (chiral weight=0.25) | 0/60 (0.0%) | 0/12 | 0 | 0 | 0 | 0/10 | 3/5 | 70/70 | 597.25 | 49.52 |

- **Scope & Boundary**: All 12 drugs + 2 D-AA controls are cross-paired with `3HTB` (sequence-only, no external MSA/templates); probes measure stereochemical & geometric fidelity, not cognate binding affinity. Sotorasib standard SMILES omits axial chirality (`6OIM` `MOV` dihedral `-85.51 deg` used as external reference).
- **Chai-1 PDB vs mmCIF Parser Diagnosis**: Fixed-width PDB conversion failed `30/30` archived Chai-1 files (`315/810` ligand atom names >4 chars shifted element columns), whereas direct mmCIF field/element parsing recovered `30/30` (`810/810` atoms).

## 3B. Boltz-2 Silent Runtime Traps — Batch-Order RNG Coupling & Stage-1/Stage-2 Pose Desync (`w1_cofold_silent_traps.json`)

| Dir Pos | Drug | Top-1 Lig RMSD in CA Frame (A) | Lig Self-Fit (A) | Bit-Equal to Solo? | Delta Confidence | Delta Pred pIC50 |
| ---: | :--- | ---: | ---: | :---: | ---: | ---: |
| 1 | Remdesivir | 0.000 | 0.000 | Yes | +0.00000 | +0.03613 |
| 2 | R_Thalidomide | 2.348 | 0.808 | No | +0.01177 | -0.11234 |
| 3 | Sofosbuvir | 10.395 | 3.303 | No | +0.02353 | -0.00467 |
| 4 | S_Ibuprofen | 5.669 | 1.570 | No | -0.00382 | -0.00792 |
| 5 | Oseltamivir | 5.028 | 1.810 | No | +0.02897 | +0.11650 |
| 6 | Z_Tamoxifen | 1.019 | 0.491 | No | +0.00958 | -0.02768 |

- **Dual-Stage Stage-1 Export vs Stage-2 Affinity Pose Desync (`n=24` single-file runs, 4 isomer pairs x 3 seeds)**: Median receptor-aligned ligand RMSD **`3.463 A`** (max **`11.550 A`**, `15/24` > `2 A`); `12/24` violate input stereo in Stage-1 and `12/24` in Stage-2 (`8/24` flip between stages). `48/48` dataloader `ref_pos` replays preserve the submitted InChIKey, yet `12/12` isomer pairs already collapse to identical 3D keys at Stage-1 top-1 AND `12/12` at Stage-2 affinity scoring (paired pIC50 median abs delta `0.0266` vs between-seed `0.0433`).
- **Modified Residues (`OMH`/`B3L`/N-Me/beta-AA)**: Internal bond outliers (`>0.30 A`) drop `25/40 -> 7/40` (original) and `34/40 -> 0/40` (N-Me/beta-AA) with potentials, yet potentials induce `10/165` compressed cross-residue C–N bonds down to `0.565 A` (`pTM 0.822`); default high-confidence broken internal bonds include `1UBQ OMH57` (`P–OG = 3.476 A`, ref `1.705 A`, `pTM 0.928 / ipTM 0.827`) and `B3L15` (`CB–C = 2.522 A`, `pTM 0.941 / ipTM 0.869`).

## 3C. 50-FDA-Drug Chemistry Format Conversion & Microstate Seams (`w2_chem_seams_50drugs.json`)

| Format / Representation Seam | Observed Count | Rate | Mechanistic Detail |
| :--- | ---: | ---: | :--- |
| RDKit 2026.9.3 default heavy-atom PDB roundtrip | 18/50 | 36.0% | 10 new tetra labels + 8/8 E/Z lost; 0 non-isomeric graph changes |
| PDB without CONECT (flavor=10) | 50/50 | 100.0% | All 50 bond orders altered; 9/32 tetra labels lost/changed |
| Naive PDBQT -> RDKit (cols 1-66) | 50/50 | 100.0% | 11 unreadable (G0/Cl), remaining 39 all bond-order corrupted |
| Meeko 0.9.0 template + skip_typing + RDKitMolCreate | 50/50 restored | 100.0% | Exact graph + stereo recovery pre-docking; 3 boronic drugs crash default PDBQTMolecule with KeyError('B') |
| Flexible macrocycles G0/CG0 dummy injection | 6/6 | 100.0% | Each injects 2 CG0 + 2 G0 closure dummies (breaks naive PDB parsers) |
| Heidenreich trivalent lone-pair SMILES challenge | 5/5 challenge pairs | 100.0% | Equivalent SMILES yield opposite CIP in RDKit 2026.9.3; controls 0/4 diffs; self-roundtrip 0/18 |
| pH 7.4 ionization sensitivity (OpenBabel vs Dimorphite-DL) | 29/50 both charged | 58.0% | 17/50 same nonzero net Q; 13/50 disagree on net charge |

## 3D. PoseBusters 0.7.0 Prospective Stereochemical & Bondless-PDB Blindspots (`w2_chem_seams_50drugs.json`)

| Challenge Wrong-Stereoisomer Group | `mol` All-Pass (False Pass) | `dock` All-Pass (False Pass) | Coord-Verified `dock` Pass | `redock` Stereo Caught |
| :--- | ---: | ---: | ---: | ---: |
| Enantiomers (single chiral flip) | 18/18 (100.0%) | 11/17 (64.7%) | 11/17 | 17/17 (100.0%) |
| Diastereomers | 24/24 (100.0%) | 4/23 (17.4%) | 4/21 | 23/23 (100.0%) |
| Alkene E/Z isomers | 2/2 (100.0%) | 1/2 (50.0%) | 1/2 | 2/2 (100.0%) |
| Source-specified stereo subset | 34/34 (100.0%) | 9/32 (28.1%) | 9/30 | 32/32 (100.0%) |
| All challenge wrong stereoisomers | 44/44 (100.0%) | 16/42 (38.1%) | 16/40 | 42/42 (100.0%) |

- **Additional PoseBusters 0.7.0 Channels**: Bond-order-free docked PDB (`n=42`): all `42/42` graphs altered, yet `11/42` pass `21/22` and `8/42` pass `22/22`! Default identity neutralization collapses `20/20` OpenBabel and `30/30` Dimorphite-DL raw-InChI-different protonation states; omits `/FixedH` (tautomers) and `/RecMet` (metal connectivity).

## 3E. FairChem UMA (`881a9a2`) 50-FDA-Drug Charge & Pauli Spin Parity Audit (`w3_fairchem_uma_50drugs_and_qm.json`)

| pH 7.4 Microstate Class | n | Wrong Net Charge (Q->0) | Pauli Parity Impossible | spin=0 Accepted | Doublet on Even-e- Accepted |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Neutral (Q=0) | 10 | 0/10 (0.0%) | 0/10 (0.0%) | 10/10 | 10/10 |
| Monoanion (Q=-1) | 12 | 12/12 (100.0%) | 12/12 (100.0%) | 12/12 | 12/12 |
| Monocation (Q=+1) | 12 | 12/12 (100.0%) | 12/12 (100.0%) | 12/12 | 12/12 |
| Dianion (Q=-2) | 5 | 5/5 (100.0%) | 0/5 (0.0%) | 5/5 | 5/5 |
| Dication (Q=+2) | 4 | 4/4 (100.0%) | 0/4 (0.0%) | 4/4 | 4/4 |
| Zwitterion (Q=0, charged sites) | 7 | 0/7 (0.0%) | 0/7 (0.0%) | 7/7 | 7/7 |
| All 50 FDA Drugs | 50 | 33/50 (66.0%) | 24/50 (48.0%) | 50/50 | 50/50 |
