# Table 14 — Wave-4 W13: Prospective Blind Validation of Predictable Safety Boundaries

**Companion CSVs**: `table_14a_w13_prospective_ncrit.csv`, `table_14b_w13_cross_seam_matrix.csv`, `table_14c_w13_probe_overhead.csv`, `table_14d_w13_regime3_oracle_audit.csv`  
**Full Dossier**: [W13_prospective_safety_boundaries.md](../../dossiers/W13_prospective_safety_boundaries.md) (Pre-registered UTC `2026-12-26T08:26:34Z` prior to first forward `08:29:08Z`; `0` overlap across `31` new drugs/ligands vs W2/W3/W6)

## 14A. Pre-Registered 480-Point Numerical Phase Boundary Validation (`47–2,199` Atoms, Fig. 2a)

| MLIP Architecture | Precision / Readout Mode | n | Median \|dE\| (kcal/mol) | Max \|dE\| (kcal/mol) | Breach >1 kcal/mol | Ncrit Accuracy | Ncrit FN |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| MACE-MP-0 | Raw FP32 | 48 | 0.06442 | 4.573 | 12/48 | 75.0% | 12 |
| MACE-MP-0 | Raw BF16 | 48 | 1.117e+04 | 2.012e+05 | 48/48 | 100.0% | 0 |
| MACE-OFF23 | Raw FP32 | 48 | 9.812 | 140.3 | 39/48 | 62.5% | 18 |
| MACE-OFF23 | FP32 + FP64 readout | 48 | 0.001826 | 0.009002 | 0/48 | 100.0% | 0 |
| MACE-OFF23 | Raw BF16 | 48 | 7.727e+04 | 2.352e+07 | 48/48 | 100.0% | 0 |
| MACE-OMOL-0 0.3.18 | Raw FP32 | 48 | 11.01 | 142.2 | 39/48 | 64.6% | 17 |
| MACE-OMOL-0 0.3.18 | FP32 + full FP64 readout | 48 | 0.0002959 | 0.005341 | 0/48 | 100.0% | 0 |
| MACE-OMOL-0 0.3.18 | Raw BF16 | 48 | 1.951e+28 | 2.17e+31 | 48/48 | 100.0% | 0 |
| AIMNet2 0.2.6 | Native FP32 (FP64 readout) | 48 | 0.0009472 | 0.008796 | 0/48 | 100.0% | 0 |
| AIMNet2 0.2.6 | BF16 autocast (FP64 readout) | 48 | 40.62 | 291.6 | 48/48 | 0.0% | 48 |

> **Exact Two-Condition Physical Boundary Law**: (1) For **terminal scalar rounding alone** (`cast_only_half_ulp`), pre-registered `0.5 ULP` achieves **`462/480` (96.25%) accuracy**, **`150/150` (100%) sensitivity**, and **`0/312` (0.00%) false-safe rate** (log-log `R^2 = 0.973`, Spearman `rho = 0.985` across `15.35` decades); (2) On **full low-precision forward passes**, readout-only `Ncrit` gives `385/480` (80.21%) accuracy and `0.5 ULP` exhibits `36.54%` false-safe rate (`114/312`), driven by inner-layer `BF16` amplification (`AIMNet2 BF16` `48/48` breaches despite FP64 readout) and internal accumulation; (3) Enforcing BOTH **inner `>= FP32` + FP64 readout** (`OFF23`, `OMOL`, `AIMNet2`) achieves **`0/144` breaches** (`max <= 0.0090 kcal/mol`) across all `47–2,199` atoms.

## 14B. Prospective `12 x 6` Cross-Seam Information Conservation Matrix (`25` Unseen Ligands, `300` Transitions, Fig. 3a)

| Format / Tool Transition | HeavyGraph | BondOrder | ChargeSpin | StereoCIP | AtomResidueIndex | CrossEntityEdge |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Canonical SMILES to RDKit | 25/25 | 25/25 | 25/25 | 21/21 | 25/25 | N/A |
| Randomized SMILES to Chemprop 2.3.1 | 25/25 | 25/25 | 25/25 | 21/21 | 25/25 | N/A |
| RDKit to SDF V2000 to RDKit | 25/25 | 25/25 | 25/25 | 21/21 | 25/25 | N/A |
| RDKit to SDF V3000 to RDKit | 25/25 | 25/25 | 25/25 | 21/21 | 25/25 | N/A |
| Meeko PDBQT to Meeko template SDF | 25/25 | 25/25 | 25/25 | 21/21 | 24/25 | N/A |
| Meeko PDBQT to raw RDKit | 25/25 | 0/25 | 16/25 | 13/21 | 0/25 | N/A |
| Meeko PDBQT to Open Babel SDF to RDKit | 14/25 | 13/25 | 3/25 | 2/21 | 0/25 | N/A |
| PDB CONECT to RDKit and ProLIF | 25/25 | 25/25 | 25/25 | 17/21 | 25/25 | N/A |
| PDB no CONECT to RDKit and ProLIF | 25/25 | 0/25 | 25/25 | 13/21 | 25/25 | N/A |
| Complex to Gemmi mmCIF | 0/25 | 0/25 | 21/21 | 0/21 | 25/25 | 4/4 |
| RDKit to ASE default | 0/25 | 0/25 | 13/25 | 0/21 | 25/25 | N/A |
| Sage 2.3.0 via Interchange to OpenMM and GROMACS | 25/25 | 0/25 | 25/25 | 0/21 | 25/25 | N/A |

> **Chemprop Note**: Randomized SMILES preserve RDKit canonical CIP (`21/21`), yet `108/200` randomized encodings mutate local `CW/CCW` chiral tags inside `Chemprop 2.3.1`.

## 14C. Five-Contract Probe CPU Overhead Scaling (`N = 1` & `N = 1,000`, `11` Repeats)

| Batch N | Atlas Probe | Median (ms/mol) | IQR (ms/mol) | % of 1 OFF23 Call | % of 100-Step NVE |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 1 | `Phi_chem` | 0.4118 | 0.1466 | 3.687% | 0.0359% |
| 1 | `Phi_phys` | 0.0347 | 0.0271 | 0.304% | 0.0029% |
| 1 | `Phi_num` | 0.0021 | 0.0025 | 0.019% | 0.0002% |
| 1 | `Phi_meta` | 0.1628 | 0.0508 | 1.431% | 0.0130% |
| 1 | `Phi_det` | 0.0160 | 0.0304 | 0.144% | 0.0013% |
| 1 | `all_five` | 0.7899 | 0.1764 | 7.023% | 0.0678% |
| 1000 | `Phi_chem` | 0.4337 | 0.0029 | 3.825% | 0.0320% |
| 1000 | `Phi_phys` | 0.0166 | 0.0001 | 0.146% | 0.0012% |
| 1000 | `Phi_num` | 0.0003 | 0.0000 | 0.002% | 0.0000% |
| 1000 | `Phi_meta` | 0.1101 | 0.0011 | 0.971% | 0.0081% |
| 1000 | `Phi_det` | 0.0075 | 0.0001 | 0.066% | 0.0006% |
| 1000 | `all_five` | 0.7559 | 0.0046 | 6.667% | 0.0558% |

## 14D. Regime III Reference-Free Oracle Escalation Audit (`W11` Two-Seed Replay, `270` Matched Samples / `90` Target-Runs, Fig. 6c)

| Reference-Free Signal | Sample Caught (/11) | Sample False Alarms (/259) | Sample Fallbacks (/270) | Target Caught (/10) | Target Fallbacks (/90) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Predicted contacts < 15 | 0/11 | 0/259 | 0/270 | 0/10 | 0/90 |
| Buried SASA < 400 A^2 | 0/11 | 0/259 | 0/270 | 0/10 | 0/90 |
| Steric clash pairs > 0 | 3/11 | 20/259 | 23/270 | 5/10 | 21/90 |
| Interchain mean PAE > 20 A | 3/11 | 72/259 | 75/270 | 7/10 | 31/90 |
| Interface PAE > 10 A | 11/11 | 124/259 | 135/270 | 10/10 | 52/90 |
| Within-seed interface Jaccard < 0.25 | 11/11 | 113/259 | 124/270 | 10/10 | 48/90 |
| Two-seed mean Jaccard < 0.25 | 10/11 | 113/259 | 123/270 | 10/10 | 47/90 |
| Cross-seed top Jaccard < 0.25 | 10/11 | 115/259 | 125/270 | 10/10 | 52/90 |

> **Honest Regime III Conclusion**: `within_jaccard < 0.25` catches all `11/11` matched collapses (`10/10` target-level collapses), but only by triggering `113/259` sample false alarms (`48/90` target fallbacks). Under the stricter `|dDockQ| <= 0.25` criterion including top-1, `1WEJ` FP8 shows a large shift missed by the union of ALL frozen reference-free alarms.
