# Table 04 — L4 Virtual Screening / Pipeline Seams & L5 MD, Free Energy and Dataset Hygiene

**Companion CSVs**: `table_04a_unidock_vs_decision.csv`, `table_04b_macrocycle_docking.csv`, `table_04c_pipeline_seams.csv`, `table_04d_openmm_nve.csv`, `table_04e_gromacs_pme.csv`, `table_04f_openfe_audit.csv`, `table_04g_cycpeptmpdb4d_errata.csv`

## 4A. Uni-Dock 1.2.0 Virtual Screening Reproducibility (`3HTB`, 256 Ligands, 70 Runs = 17,920 Pair Comparisons; `w2_vs_decision_impact_full.json`)

| Parser Mode | Batch / Workers | Top-10 Jaccard [95% CI] | Top-10 Recall | Top-20 J | Top-50 J | Spearman rho | Kendall tau-b | RMSD >2 A | Abs dE >1 kcal/mol |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Default OMP=6 | `b32_w1` | 1.000 [1.000, 1.000] | 1.000 | 0.962 | 0.884 | 0.928 | 0.807 | 48.71% | 15.08% |
| Default OMP=6 | `b64_w1` | 0.730 [0.667, 0.896] | 0.840 | 0.822 | 0.849 | 0.916 | 0.789 | 50.00% | 16.80% |
| Default OMP=6 | `b128_w1` | 0.927 [0.818, 1.000] | 0.960 | 0.924 | 0.894 | 0.931 | 0.812 | 51.02% | 13.67% |
| Default OMP=6 | `b256_w1` | 0.927 [0.818, 1.000] | 0.960 | 0.925 | 0.873 | 0.930 | 0.809 | 51.21% | 15.78% |
| Default OMP=6 | `b64_w2` | 1.000 [1.000, 1.000] | 1.000 | 0.906 | 0.850 | 0.915 | 0.787 | 50.55% | 16.91% |
| Default OMP=6 | `b64_w4` | 0.855 [0.818, 0.909] | 0.920 | 0.889 | 0.806 | 0.923 | 0.792 | 50.74% | 17.58% |
| Default OMP=6 | `b128_w2` | 0.891 [0.818, 1.000] | 0.940 | 0.897 | 0.860 | 0.921 | 0.797 | 50.62% | 15.31% |
| Serial OMP=1 | `b64_w4` | 1.000 [1.000, 1.000] | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.00% | 0.00% |

- **Headline Contrast**: Across all 7 configs, default `OMP=6` flips Top-10 hit-list members in **`31/70`** replicate pairs (`9,033/17,920` pose flips > `2 A`), vs **`0/70`** (`0/17,920` flips) under `OMP=1` (all 7 `OMP=1` rows in `table_04a_unidock_vs_decision.csv` are exact `1.000`). Changing serial batch size `64 -> 128` or `64 -> 256` still drops Top-10 Jaccard to `0.818` (`9/11`, `48.4%` pose flips). AutoDock Vina 1.2.7 CPU control (`180/180` runs across `cpu=1/4/8`) is 100% bit-exact.

## 4B. Flexible vs Rigid Macrocycle Docking & Ring-Closure Audit (`w2_unidock_macrocycle_and_grid.json`)

| Macrocycle | Vina 28 A Flex (Rank) | Vina 28 A Bond (A) | Vina 28 A Rigid (Rank) | Uni-Dock 28 A Flex (Rank) | Uni-Dock 28 A Bond (A) | Uni-Dock 28 A Rigid | Uni-Dock 30 A Bond (A) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cyclosporine A | -5.929 (#31) | 22.612 | -1.557 (#56) | +86.990 (#51) | 5.748 | +20.878 | 11.283 |
| Sirolimus | -5.248 (#52) | 27.501 | -4.641 (#54) | +220.839 (#55) | 22.648 | -2.633 | 20.941 |
| Tacrolimus | -5.521 (#43) | 18.741 | -6.201 (#22) | +92.758 (#52) | 12.010 | -3.106 | 4.599 |
| Erythromycin | -4.306 (#56) | 1.559 | -4.700 (#53) | +128.314 (#53) | 14.556 | -3.439 | 8.591 |
| Azithromycin | -4.561 (#55) | 1.578 | -6.040 (#29) | +271.848 (#56) | 9.380 | -3.263 | 9.856 |
| Rifampicin | -7.566 (#1) | 18.936 | -2.747 (#55) | +178.439 (#54) | 12.175 | -2.927 | 9.948 |

- **Version Calibration**: Uni-Dock 1.2.0 resolved the old 1.1.0 `<-100 kcal/mol` glue explosion and raised the grid ceiling to `531,441` (`112/112` exact repeat files at `28 A` [`438,976` pts] and `30 A` [`531,441` pts]), yet **`6/6`** flexible macrocycles still fail ring closure (`4.60–22.65 A`). In Vina 1.2.7 (`28 A`), broken-ring Rifampicin (`18.936 A` reconstructed C–C bond; glue distances `20.020/20.126 A` exceeding the `20 A` cutoff) ranks **`#1`** vs rigid `#55`.

## 4C. Downstream Structural Orchestration Seams (`w2_pipeline_seams.json`)

| Tool & Commit | Trigger Condition | Measured Quantitative Distortion | Silent Failure Mode |
| :--- | :--- | :--- | :--- |
| LigandMPNN (`26ec57a`) | Missing PDB element cols 77-78 or ligand on unselected chain B | 10/10 -> 0/10 JZ4 atoms kept; full-PDB counterexample bypasses empty check (52 -> 31 protein neighbors) | Zero Python warning or stdout in `parse_PDB`; silent inverse folding without drug |
| BindCraft (`7713aa0`) | Multi-chain target `1A22` (A+B) + binder C (200 A away) | `interface='A_B'` measures 766 target-internal contacts vs 0 expected `AB_C` contacts | Depends on ColabDesign export chain collapsing; risk triggers whenever 3 chains persist |
| Protenix 2.0.0 (`85767b8`) | `CIFWriter` non-polymer & branched sugar export (#376) | 4/4 non-polymer rows emit integer `label_seq_id` (1,2,167,301) with no `_entity_poly_seq` parent | Gemmi parses silently; breaks PDBx/mmCIF v5.0 relational validity |
| ipSAE v4 (`6174cf9`) | Compressed Boltz-2 TPO token layout with expanded AF3 mask (#28) | A->B shifts 0.448952 -> 0.503575; 160 shifted rows from res 160; 23,387/23,736 interchain PAE cells altered (mean \|d\| 5.998 A) | Exits 0 with zero bounds warning whenever ligand/ion tokens pad array length |

## 4D. OpenMM 8.4 `1UBQ` NVE Precision (`w4_md_precision_pbc_pme.json`) & `3HTB–JZ4` PBC Control

| Precision | Signed Slopes (3 Reps, kJ/mol/ns) | Median Abs Slope | RMS About Mean (kJ/mol) | Detrended RMS (kJ/mol) | Median Throughput (ns/day) |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `single` | +2179.63, +2148.67, +2092.10 | 2148.67 | 31.288 | 3.642 | 606.94 |
| `mixed` | +4.78, +26.32, +17.01 | 17.01 | 3.727 | 3.727 | 536.49 |
| `double` | -28.07, +48.30, -11.98 | 28.07 | 3.788 | 3.775 | 33.01 |

- **Mixed-Precision Sweet Spot**: `mixed` retains **`88.4%`** of `single` speed, runs **`16.25x`** faster than `double`, and cuts median absolute NVE drift by **`126.3x`** relative to `single` (`17.01` vs `2,148.67 kJ/mol/ns`).
- **`3HTB–JZ4` PBC & Union-Min Control**: Un-imaged raw `ligRMSD` peaks at **`70.762 A`** (`11/51` frames > `40 A`; `0/14` contacts at `t=0`) vs **`1.302 A`** max (`0.633 A` median, `51/51 < 2 A`) after periodic imaging. Translating `JZ4` `17.0 A` out of the pocket yields `100%` union-min occupancy (`TYR88` `3.680 A`) while the per-residue core gate (`>=2` residues `>=50%`) rejects it (`1` residue).

## 4E. GROMACS 2026.4 Concurrent Auto-PME vs Fixed-PME (`w4_md_precision_pbc_pme.json` & `w4_gromacs_pme.csv`)

| 1UBQ Configuration | Launches | Worker Records | Launches w/ Mixed Endpoints | Median ns/day | IQR ns/day | Wh/ns |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Auto-PME, 1 worker | 5 | 5 | 0/5 | 896.53 | 10.21 | 6.301 |
| Auto-PME, 4 workers (MPS) | 5 | 20 | 5/5 | 1,244.59 | 233.45 | 6.512 |
| Fixed-PME (72^3, 1.0 nm), 4 workers (MPS) | 5 | 20 | 0/5 | 1,490.77 | 4.25 | 5.560 |

- **Denominator Precision**: All `50` auto-PME workers diverged across `4` grids (`52^3–72^3`) and `4` cutoffs (`1.000–1.310 nm`). Fixed-PME verifies joint `72^3 + 1.0 nm` on `80/80` GROMACS workers (`50` fixed + `30` CUDA-graph); `30` OpenMM records log `72^3` without a cutoff column (`110/110` mesh-only). Fixed 4-worker MPS delivers **`1.661x`** vs 1-worker auto (`-11.76%` Wh/ns) and **`1.200x`** vs 4-worker auto (`-14.62%` Wh/ns, `55.0x` narrower IQR).

## 4F. OpenFE (`d0741e0`) 10 Public Charge-Changing Pairs (`w4_openfe_audit.json`)

| Series | Neutral -> Charged Edge | Ligand dQ (e) | Mapped Heavy | Direct Default: Waters (Net Q A/B) | RBFE Planner: Waters (Net Q A/B) |
| :--- | :--- | ---: | ---: | ---: | ---: |
| CDK2 | `34 -> 39charg` | -1 | 27 | 0 (+0.0 / -1.0) | 1 (+0.0 / -0.0) |
| DLK | `18 -> 17charg` | +1 | 24 | 0 (+0.0 / +1.0) | 1 (+0.0 / +0.0) |
| EGFR | `21 -> 27chargR` | +1 | 37 | 0 (+0.0 / +1.0) | 1 (+0.0 / +0.0) |
| EPHX2 | `33 -> 47charg` | -1 | 25 | 0 (-0.0 / -1.0) | 1 (-0.0 / -0.0) |
| IRAK4_S2 | `14 -> 17charg` | +1 | 32 | 0 (-0.0 / +1.0) | 1 (-0.0 / -0.0) |
| IRAK4_S3 | `27 -> 19charg` | +1 | 29 | 0 (-0.0 / +1.0) | 1 (-0.0 / +0.0) |
| ITK | `17 -> 1charg` | +1 | 31 | 0 (-0.0 / +1.0) | 1 (-0.0 / +0.0) |
| JAK1 | `17 -> 16charg` | +1 | 19 | 0 (-0.0 / +1.0) | 1 (-0.0 / -0.0) |
| JNK1 | `6a -> 19b_charg` | -1 | 16 | 0 (+0.0 / -1.0) | 1 (+0.0 / -0.0) |
| TYK2 | `jmc_31 -> jmc_32charg` | -1 | 26 | 0 (-0.0 / -1.0) | 1 (-0.0 / +0.0) |

- **Honest Negative/Boundary Verification**: Direct protocol emits a warning and leaves `10/10` hybrid systems uncompensated (`dQ = +-1 e`), whereas the RBFE network planner automatically activates alchemical water charge correction (`10/10` neutralized). Both RDKit `2025.9.6` and `2026.9.3` passed all `305` tested upstream OpenFE protocol/geometry/mapping tests with no ABI failure observed.

## 4G. CycPeptMPDB-4D Full 5,160-Entry / 1,032,000-Frame Errata Breakdown (`w4_cycpeptmpdb4d_full_errata.json`)

| CSV Source Series | Entries | Heavy Graph Diff (2-Nal vs 1-Nal) | H-Count Diff | PAMPA Floor (-10.0) | Discordant Duplicate Rows |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2015_Wang | 62 | 0 | 3 | 8 | 2 |
| 2016_Furukawa | 688 | 100 | 0 | 8 | 36 |
| 2018_Naylor | 54 | 0 | 0 | 0 | 2 |
| 2020_Townsend | 2,960 | 0 | 0 | 199 | 0 |
| 2021_Kelly | 1,396 | 0 | 0 | 0 | 0 |
| **Total** | **5,160** | **100** | **3** | **215** | **40** |

- **Structural & Stereo Audit Totals**: `100/5,160` (`1.938%`; all in `2016_Furukawa`, `14.535%`, exact index set `1160 + 40k + j`) pair 2-Nal CSV SMILES with 1-Nal PDB coordinates in both water and hexane (`200/10,314` representatives) while passing formula/heavy-count checks; `3` `2015_Wang` entries (`1076, 1077, 1093`) have extra side-chain hydrogens. Zero tetrahedral inversions across `7,034,650` center-model checks (5,060 isomorphic records) and `80,800` conditional checks (100 alternate-graph records); `20` duplicate-SMILES pairs (`40` rows) exhibit `0.01–0.74` log-unit PAMPA label conflicts (`3` flip across `-6.0`).
