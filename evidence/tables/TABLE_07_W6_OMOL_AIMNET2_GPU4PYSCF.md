# Table 07 — Wave-2 W6: MACE-OMOL-0, AIMNet2 & GPU4PySCF 1.9.4

**Companion CSVs**: `table_07a_w6_mlip_precision_sweep.csv`, `table_07b_w6_nve_energy_and_speed.csv`, `table_07c_w6_gpu4pyscf_streams.csv`  
**Full Dossier**: [W6_omol_aimnet2_gpu4pyscf.md](../../dossiers/W6_omol_aimnet2_gpu4pyscf.md)

## 7A. 40 Hydrated FDA Drug Clusters (10 Drugs x 4 Water Shells): FP32 Exhaustion & Readout Generalization

| Model & Build | Precision / Readout Mode | MAE (kcal/mol) | Max \|dE\| (kcal/mol) | >1 kcal/mol | <0.01 kcal/mol | Max \|dF\| (eV/A) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| MACE-OMOL-0 (0.3.17) | FP32 eager | 6.231211 | 23.273785 | 32/40 | 0/40 | 7.82e-05 |
| MACE-OMOL-0 (0.3.17) | FP32 cuEq (raw) | 6.225581 | 23.273785 | 35/40 | 0/40 | 9.03e-05 |
| MACE-OMOL-0 (0.3.17) | cuEq + OFF23 node-only shortcut (control) | 430.666281 | 2375.979004 | 28/40 | 12/40 | 9.03e-05 |
| MACE-OMOL-0 (0.3.17) | cuEq + full FP64 readout (repaired) | 0.000776 | 0.003176 | 0/40 | 40/40 | 9.03e-05 |
| MACE-OMOL-0 (0.3.18) | FP32 eager | 0.356296 | 1.851723 | 4/40 | 2/40 | 1.06e-04 |
| MACE-OMOL-0 (0.3.18) | FP32 cuEq (raw) | 0.356296 | 1.851723 | 4/40 | 2/40 | 7.84e-05 |
| MACE-OMOL-0 (0.3.18) | cuEq + full FP64 readout (repaired) | 0.000778 | 0.003165 | 0/40 | 40/40 | 7.84e-05 |
| AIMNet2 (0.2.6) | Native FP32 (built-in FP64 shift/sum) | 0.000557 | 0.002553 | 0/40 | 40/40 | 7.81e-05 |
| AIMNet2 (0.2.6) | Native + deliberate FP32 scalar cast | 0.472780 | 1.656604 | 9/40 | 0/40 | 7.81e-05 |
| AIMNet2 (0.2.6) | BF16 autocast | 7.212669 | 29.966330 | 31/40 | 0/40 | 1.04e+00 |

## 7B. Charge/Spin Routing Sensitivity (38 Ion Pairs) & 960-Atom 480-Step NVE Conservation

| Model | Median \|dE\| (76 geom) | Median / Max Gap Err (kcal/mol) | Gap Err >1 | Conformer Flips | Max \|dF\| (eV/A) | Stateful / Key-Spelling Finding |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| MACE-OMOL-0 (0.3.17 & 0.3.18) | 95.43 | 0.305 / 6.058 | 11/38 | 3/38 | 3.752 | 0.3.17 silently ignores `total_charge`/`total_spin=3`; 0.3.18 rejects both 76/76 |
| AIMNet2 0.2.6 (wB97M-D3) | 101.77 | 1.279 / 7.968 | 23/38 | 7/38 | 5.225 | Reusing AIMNet2ASE leaks prior opposite-sign charge into 38/38 drugs |

| Model | NVE Variant (960 atoms, 480 steps) | E_tot SD (kcal/mol) | Endpoint dE | Int-ULP Steps | Mean ms/step | Speedup vs Own FP64 [95% CI] |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| OMOL 0.3.17 | FP64 eager | 0.21459 | -0.4657 | 0/480 | 2465.21 | 1.00x |
| OMOL 0.3.17 | FP32 cuEq (raw) | 0.91728 | +1.3695 | 480/480 | 104.96 | 23.49x [23.03, 23.75] |
| OMOL 0.3.17 | cuEq + FP64 readout | 0.21459 | -0.4634 | 0/480 | 103.79 | 23.75x [23.68, 23.83] |
| OMOL 0.3.18 | FP64 eager | 0.21459 | -0.4657 | 0/480 | 2466.66 | 1.00x |
| OMOL 0.3.18 | FP32 cuEq (raw) | 0.45900 | -0.0753 | 480/480 | 104.45 | 23.62x [23.54, 23.69] |
| OMOL 0.3.18 | cuEq + FP64 readout | 0.21454 | -0.4654 | 0/480 | 104.44 | 23.62x [23.56, 23.68] |
| AIMNet2 0.2.6 | Promoted FP64 | 0.18317 | -0.0038 | 0/480 | 50.90 | 1.00x |
| AIMNet2 0.2.6 | Native FP32 (FP64 readout) | 0.18313 | -0.0028 | 0/480 | 12.93 | 3.94x [3.76, 4.12] |
| AIMNet2 0.2.6 | BF16 autocast | 6.15818 | -0.0144 | 0/480 | 14.24 | 3.57x [3.41, 3.75] |

## 7C. GPU4PySCF 1.9.4 Stream Placement, 20/20 Gradient Corruption Replication & 104-Pair DFT Ranking

| SCF & Gradient Stream Placement (26 Inputs) | Exit 0 | Conv \|dE\|<1e-9 Eh | Silent Unconv SCF | Exceptions | Finite Grads | Max \|dG\| vs CPU (Eh/bohr) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Default stream throughout | 26/26 | 26/26 | 0 | 0 | 26 | 5.25e-06 |
| Nonblocking stream throughout | 14/26 | 0/26 | 14 | 12 | 0 | — |
| Nonblocking + call-boundary fences | 15/26 | 0/26 | 15 | 11 | 0 | — |
| Nonblocking + CUDA_LAUNCH_BLOCKING=1 | 26/26 | 26/26 | 0 | 0 | 26 | 5.25e-06 |
| Default SCF -> first gradient nonblocking | 2/26 | 26/26 | 0 | 24 | 2 | 8.18e+04 |

### Independent 20-Process Replication on Converged Fluorouracil Tautomers

| Replication Mode | Exit 0 | SCF Conv <1e-9 Eh | Range of Max \|dG\| vs CPU (Eh/bohr) | Max \|dG\| vs Paired Default |
| :--- | ---: | ---: | ---: | ---: |
| Default stream (20 fresh procs) | 20/20 | 20/20 | 1.43e-06 .. 3.10e-06 | 0.00e+00 |
| Default SCF -> nonblocking first grad (20 procs) | 20/20 | 20/20 | **50,090.4 .. 51,671.0** | **51,671.0** |
| Same transition + CUDA_LAUNCH_BLOCKING=1 (20 procs) | 20/20 | 20/20 | 1.43e-06 .. 3.10e-06 | 1.51e-11 |

### Conformer & Tautomer Ranking Grid Sweep (104 Paired GPU Comparisons, 0/104 Inversions)

| Functional & Integrals | GPU Grid | Pairs | Max Gap Err (kcal/mol) | Rank Flips | Median Warm Speedup |
| :--- | :---: | ---: | ---: | ---: | ---: |
| B3LYP (DF) | Grid 4 | 10 | 1.803e-07 | 0/10 | 3.62x |
| B3LYP (DF) | Grid 3 | 10 | 0.01539 | 0/10 | 6.20x |
| B3LYP (DF) | Grid 2 | 10 | 0.03525 | 0/10 | 7.73x |
| B3LYP (DF) | Grid 1 | 10 | 0.09121 | 0/10 | 10.96x |
| B3LYP (exact) | Grid 4 | 10 | 2.497e-08 | 0/10 | 0.73x |
| B3LYP (exact) | Grid 3 | 10 | 0.01539 | 0/10 | 0.86x |
| B3LYP (exact) | Grid 2 | 10 | 0.03525 | 0/10 | 0.88x |
| B3LYP (exact) | Grid 1 | 10 | 0.09122 | 0/10 | 0.92x |
| wb97x-d (DF) | Grid 4 | 3 | 5.993e-08 | 0/3 | 3.74x |
| wb97x-d (DF) | Grid 3 | 3 | 0.01244 | 0/3 | 5.95x |
| wb97x-d (DF) | Grid 2 | 3 | 0.01183 | 0/3 | 8.03x |
| wb97x-d (DF) | Grid 1 | 3 | 0.4046 | 0/3 | 10.93x |
| wb97x-d (exact) | Grid 4 | 3 | 2.925e-08 | 0/3 | 1.65x |
| wb97x-d (exact) | Grid 3 | 3 | 0.01244 | 0/3 | 1.88x |
| wb97x-d (exact) | Grid 2 | 3 | 0.01183 | 0/3 | 1.92x |
| wb97x-d (exact) | Grid 1 | 3 | 0.4046 | 0/3 | 1.98x |
