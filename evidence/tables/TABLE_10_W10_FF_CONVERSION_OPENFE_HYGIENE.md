# Table 10 — Wave-3 W10: Cross-Engine Force-Field Conversion, OpenFE/LINCS & 15-Target LIT-PCBA / TDC Hygiene

**Companion CSVs**: `table_10a_w10_parmed_ff19sb_cmap.csv`, `table_10b_w10_critical_ff_fep_md_faults.csv`, `table_10c_w10_litpcba_15targets_hygiene.csv`, `table_10d_w10_tdc_admet_calibrated_control.csv`  
**Full Dossier**: [W10_ff_conversion_openfe_datasets.md](../../dossiers/W10_ff_conversion_openfe_datasets.md)

## 10A. ParmEd 4.3.1 `AMBER ff19SB` -> `GROMACS 2026.4` Silent CMAP Grid Collapse (`258/280` Wrong Terms)

| Protein System | CMAP Grids | Wrong CMAP Terms | ParmEd dE (kcal/mol) | Max \|dF\| (kJ/mol/nm) | RMS \|dF\| | Restored dE (kcal/mol) |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: |
| 1UBQ (76 aa) | 13 -> 1 | 68/74 | -8.40955 | 410.932 | 49.313 | -0.000031 |
| 1CRN (46 aa) | 11 -> 1 | 39/44 | +16.14453 | 221.496 | 33.866 | -0.000025 |
| 3HTB (164 aa) | 14 -> 1 | 151/162 | -8.86297 | 337.214 | 47.998 | -0.000072 |

## 10B. Four High-Impact Silent L5 Production Faults (`AmberTools`, `GROMACS 2026.4`, `OpenFE`, `OpenBabel`)

| Silent Production Fault | Audited Scope | Quantitative Primary Measurement | Exit / Diagnostics |
| :--- | :--- | :--- | :---: |
| AmberTools 24.8 parmchk2 -s gaff2 nondeterminism | 74 distinguishable FDA drug MOL2 x 32 calls (2,368 total) | 582/2,368 silently output GAFF1 (vs 0/640 with -s 2); 55/74 drugs >1 kcal/mol (max \|dE\|=50.14 kcal/mol, max \|dF\|=1941.56 kJ/mol/nm); 69/1200 conformer flips (3 global minimum flips) | 0 (0 warnings) |
| GROMACS 2026.4 built-in HMR (mass-repartition-factor=3) + gen-vel=yes | 1UBQ & 3HTB-JZ4 (2/4 fs x 3 seeds = 12 runs, gen-temp=300 K) | 12/12 start at 614.97-627.67 K (vs 298.27-302.46 K ordinary control); last-quarter mean (1.5-2.0 ps) 296.10-304.92 K (hiding initial thermal shock) | 0 (0 LINCS warnings) |
| OpenFE IndustryBenchmarks2024 JACS thrombin reversed light-chain residues | 11 ligands, 14 RBFE edges (CYS1-ASP1A-ALA1B-GLU1C reversed vs 2ZFF) | 5 unphysical 4.99-7.06 A C-N peptide bonds; +746,506.24 kJ/mol initial energy spike (+539,888.75 nonbonded, +202,721.02 bond) | 0 (0 OpenFE/OpenMM warnings) |
| OpenBabel 3.1.0 & 3.2.1 explicit zero-charge SMILES ([C+0]/[C-0]) | 83 FDA parent/state inputs | +0: 83/83 shifted +1e (RDKit readable 1/83); -0: 83/83 shifted -1e (RDKit readable 0/83) | 0 (0 warnings) |

## 10C. Full 15-Target `LIT-PCBA` Dataset Hygiene Audit (`2,808,770` Total Records)

| Target | Raw Actives | Raw Inactives | Exact Iso Conflicts | 2D Conn Conflicts | Dup Actives | Dup Inactives | Near-0.90 Actives |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ADRB2 | 17 | 312,483 | 0 | 0 | 0 | 570 | 0 |
| ALDH1 | 7,168 | 137,965 | 22 | 62 | 23 | 2,208 | 0 |
| ESR1_ago | 13 | 5,583 | 6 | 6 | 0 | 1,184 | 0 |
| ESR1_ant | 102 | 4,948 | 8 | 10 | 14 | 1,104 | 0 |
| FEN1 | 369 | 355,402 | 8 | 10 | 9 | 4,294 | 0 |
| GBA | 166 | 296,052 | 4 | 7 | 2 | 4,292 | 0 |
| IDH1 | 39 | 362,049 | 0 | 0 | 0 | 2,984 | 0 |
| KAT2A | 194 | 348,548 | 7 | 10 | 0 | 5,287 | 0 |
| MAPK1 | 308 | 62,629 | 6 | 8 | 0 | 935 | 0 |
| MTORC1 | 97 | 32,972 | 0 | 0 | 0 | 0 | 0 |
| OPRK1 | 24 | 269,816 | 0 | 1 | 0 | 236 | 0 |
| PKM2 | 546 | 245,523 | 0 | 2 | 0 | 747 | 2 |
| PPARG | 27 | 5,211 | 2 | 2 | 3 | 1,126 | 0 |
| TP53 | 79 | 4,168 | 0 | 1 | 15 | 812 | 0 |
| VDR | 884 | 355,388 | 29 | 37 | 13 | 5,847 | 0 |
| **TOTAL (15 targets)** | **10,033** | **2,798,737** | **92** | **156** | **79** | **31,626** | **2** |

## 10D. Calibrated Negative Controls (`OpenFF Interchange`, `GROMACS LINCS`, and 8 `TDC` ADMET Endpoints)

- **OpenFF Interchange 0.5.5 (`Sage 2.3.0`)**: `86/86` ligand exports (47 parents, 33 states, 6 macrocycles) agree between `OpenMM 8.4` and `GROMACS 2026.4` within `0.001886 kJ/mol` (`<2.47e-7 kJ/mol` once `fudgeQQ` precision matches).
- **GROMACS 2026.4 LINCS**: Across 180 stress runs (84 completed, `46,834` frames), `4` exited `0` with LINCS warnings (unconstrained JZ4 `C8-C9` stretched to `1.901 A`), while `0` monitored protein chiral centers inverted.

| TDC Endpoint | Records | Metric | Loose / Strict Cross-Split | Raw Mean | Purged Mean | Delta (Raw - Purged) |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: |
| caco2_wang | 910 | RMSE | 2 / 0 | 0.5390 | 0.5247 | +0.0143 +/- 0.0136 |
| lipophilicity_astrazeneca | 4,200 | RMSE | 0 / 0 | 0.9604 | 0.9604 | +0.0000 +/- 0.0000 |
| solubility_aqsoldb | 9,982 | RMSE | 24 / 1 | 1.6938 | 1.7034 | -0.0095 +/- 0.0112 |
| ppbr_az | 2,790 | RMSE | 0 / 0 | 13.5821 | 13.5821 | +0.0000 +/- 0.0000 |
| clearance_hepatocyte_az | 1,213 | RMSE | 0 / 0 | 45.4257 | 45.4257 | +0.0000 +/- 0.0000 |
| herg | 655 | AUROC | 7 / 5 | 0.7854 | 0.7839 | +0.0014 +/- 0.0182 |
| ames | 7,278 | AUROC | 19 / 0 | 0.8354 | 0.8358 | -0.0004 +/- 0.0013 |
| bbb_martins | 2,030 | AUROC | 3 / 0 | 0.8683 | 0.8659 | +0.0025 +/- 0.0069 |
