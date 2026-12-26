# Table 08 — Wave-2 W7: Chemprop 2.3.1, OpenFF/NAGL 0.6.1 & ProLIF/MDAnalysis

**Companion CSVs**: `table_08a_w7_chemprop_v2_stereopairs.csv`, `table_08b_w7_openff_nagl_outliers.csv`, `table_08c_w7_prolif_route_loss.csv`  
**Full Dossier**: [W7_chemprop_openff_mdanalysis_prolif.md](../../dossiers/W7_chemprop_openff_mdanalysis_prolif.md)

## 8A. Chemprop 2.3.1: Stereochemical Encoding & SMILES-Order Sensitivity

| Fixed-Mapping Stereochemical Control | Feature Changed | Max \|dMolLogP\| | Max \|dTPSA\| (A^2) |
| :--- | ---: | ---: | ---: |
| Invert all labeled tetrahedral centers (mirror) | 20/20 | 1.11820 | 92.422 |
| Invert first labeled C stereocenter | 31/31 | 0.53204 | 35.959 |
| Invert P stereocenter only | 3/3 | 0.35916 | 15.571 |
| Invert S stereocenter only | 1/1 | 0.18705 | 6.237 |
| Invert single alkene E/Z bond | 13/13 | 1.05790 | 10.895 |
| Invert single imine E/Z bond | 2/2 | 0.50751 | 36.435 |
| Opposite axial stereolabels (Sotorasib, Adagrasib) | 0/2 | 0.00000 | 0.000 |

### Five-Draw Equivalent SMILES-Order Volatility Across 50 FDA Drugs (132/250 Changed Features; 11/20 Mirror Collisions)

| Task | 5-Draw Max \|delta\| (Drug) | Spearman rho Range | Kendall tau-b Range | Top-10 Replacements (5 Draws) |
| :--- | ---: | ---: | ---: | :--- |
| MolLogP | 1.31098 (Simvastatin) | 0.9754 .. 0.9911 | 0.8873 .. 0.9347 | 1, 1, 1, 1, 1 |
| TPSA | 89.78351 (Cyclosporine A) | 0.9487 .. 0.9732 | 0.8253 .. 0.8890 | 2, 1, 3, 3, 1 |

## 8B. OpenFF Toolkit 0.19.1 + NAGL 0.6.1.post3 (Sage 2.3.0): Coverage, Outliers & Boundaries

| Dataset Slice (vs Open ELF10-AM1-BCC) | Atoms | Atom RMSE (e) | Max \|dq\| (e) | Atoms >0.10 e | Dipole Mag RMSE |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Parents (47/50 ok; 3 B-drugs rejected) | 2,748 | 0.02113 | 0.43187 | 14/2748 (4 drugs) | 0.4921 D |
| pH 7.4 Primary States (33/33 ok, 9 zwitterions) | 1,798 | 0.02469 | 0.41493 | 13/1798 (5 drugs) | 2.2114 D |

| Parent Drug Outlier (>0.10 e vs ELF10) | Worst Atom & Functional Group | Max \|dq\| (e) | Atoms >0.10 e | Drug RMSE (e) |
| :--- | :--- | ---: | ---: | ---: |
| Tenofovir alafenamide | atom 3 (N; aromatic\|heterocycle) | 0.43187 | 4 | 0.06398 |
| Omeprazole | atom 17 (N; aromatic\|heterocycle) | 0.43141 | 4 | 0.07752 |
| Esomeprazole | atom 17 (N; aromatic\|heterocycle) | 0.43141 | 4 | 0.07752 |
| Famotidine | atom 4 (S; aromatic\|heterocycle) | 0.18350 | 2 | 0.04500 |

> **Runtime & Conservation Boundaries**: Normalized NAGL charge-sum error `<=4.44e-15 e` (parents) and `<=3.11e-15 e` (states); `0.0` conformer variance across 15 flexible drugs (vs `15.463 kcal/mol` median Coulomb-sum range for single-conformer AM1-BCC). However, `compute_properties(as_numpy=False)` fails `80/80` (shape mismatch), raw CPU BF16 AMP drifts charge sum to `0.036621 e`, and built-in non-DGL CUDA inference fails `0/80` on mixed tensor devices.

## 8C. ProLIF 2.2.3 Format-Seam Interaction Loss (47 Docked Parents) & 3HTB-JZ4 51-Frame PBC Restoration

| Ligand Ingestion Route (Same Heavy-Atom XYZ) | Returned | Mean Jaccard | Pooled Prec / Rec | Lost >=1 Critical (HB/Pi) | HBDonor TP (/11) | PiStacking TP (/1) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Template-recovered SDF (explicit H, reference) | 47/47 | 1.000 | 1.000 / 1.000 | 0/47 (0.00%) | 11 | 1 |
| PDBQT -> MDAnalysis -> ProLIF direct | 0/47 | — | — | — | — | — |
| PDBQT element+xyz distance-inferred bonds | 47/47 | 0.838 | 0.996 / 0.869 | 1/47 (2.13%) | 11 | 0 |
| Heavy-atom PDB without CONECT | 47/47 | 0.805 | 0.996 / 0.841 | 11/47 (23.40%) | 0 | 0 |
| All-H PDB without CONECT (keep H) | 46/47 | 0.897 | 0.996 / 0.908 | 1/46 (2.17%) | 10 | 0 |
| Heavy-atom SDF (default IFP) | 47/47 | 0.905 | 1.000 / 0.928 | 10/47 (21.28%) | 0 | 1 |
| Heavy-atom SDF (implicit-H rules) | 47/47 | 0.862 | 0.943 / 0.931 | 9/47 (19.15%) | 8 | 1 |

| 3HTB-JZ4 Trajectory Processing (51 Frames) | Zero-Bit Frames | GLN102 HBDonor Occ | Max Lig RMSD (Ca-fit) | Max All-Heavy RMSD |
| :--- | ---: | ---: | ---: | ---: |
| Original continuous coordinates (reference) | 0/51 (0.00%) | 45/51 | 1.154 A | 0.977 A |
| Default box origin, whole-fragment wrap | 0/51 (0.00%) | 45/51 | 1.154 A | 0.977 A |
| Shifted box origin, whole-molecule wrap | 11/51 (21.57%) | 36/51 | 70.937 A | 6.222 A |
| unwrap + protein center_in_box (no ligand reimage) | 11/51 (21.57%) | 36/51 | 70.937 A | 6.222 A |
| unwrap + protein center + ligand fragment reimage | 0/51 (0.00%) | 45/51 | 1.154 A | 0.977 A |
