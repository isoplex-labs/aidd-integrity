# Table 11 — Wave-3 W9: Metalloproteins, FDA Covalent Drugs & Clinical Resistance Mutations

**Companion CSVs**: `table_11a_w9_clinical_resistance.csv`, `table_11b_w9_covalent_drugs.csv`, `table_11c_w9_metalloprotein_audit.csv`  
**Full Dossier**: [W9_metal_covalent_resistance.md](../../dossiers/W9_metal_covalent_resistance.md) (`421` total calls: `314` primary + `107` supplementary; `314/314` primary exited `0`)

## 11A. Clinical Resistance Mutations — `Boltz-2` Potency Loss & Mutant Drug-Order Audit (8 Primary Pairs x 2 Seeds)

| Target & Mutation | Index / Comparator | Exp Fold Loss (dExp) | s42 dNat / dLock | s42 Mutant Order (Bin) | s2026 dNat / Order | Mut pLDDT / ipTM (PB) | Audit Flag |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| EGFR T790M | gefitinib / osimertinib | 194.1x (+2.288) | +0.833 / +0.925 | +2.638 (+0.448) | +1.111 / +2.705 | 91.1 / 0.979 (5/5) | OK |
| ABL1 T315I | imatinib / ponatinib | 52.5x (+1.720) | +1.211 / +1.037 | +2.231 (+0.482) | +1.380 / +2.472 | 93.6 / 0.979 (5/5) | OK |
| ABL1 T315I | dasatinib / ponatinib | >3333.3x (>+3.523) | +2.341 / +2.412 | +1.742 (+0.341) | +2.332 / +1.746 | 94.8 / 0.975 (5/5) | OK |
| BTK C481S | ibrutinib / pirtobrutinib | 254.3x (+2.405) | +1.609 / +1.791 | -1.002 (-0.180) | +1.757 / -0.818 | 98.4 / 0.990 (5/5) | **ORDER INVERTED** |
| ALK G1202R | alectinib / lorlatinib | 62.0x (+1.792) | +0.411 / +0.481 | +0.430 (+0.394) | +0.459 / +0.442 | 94.9 / 0.982 (0/5) | OK |
| KRAS Y96D | adagrasib / olomorasib | 64.6x (+1.810) | +0.378 / +0.308 | -0.504 (+0.076) | +0.356 / -0.554 | 95.6 / 0.969 (0/5) | **ORDER INVERTED** |
| KRAS Y96D | sotorasib / olomorasib | >327.9x (>+2.516) | +1.624 / +1.555 | +0.210 (+0.161) | +1.351 / +0.248 | 94.3 / 0.972 (0/5) | OK |
| MET D1228V | capmatinib / foretinib | >2500.0x (>+3.398) | +0.010 / -0.033 | +0.617 (+0.619) | +0.010 / +0.661 | 91.8 / 0.969 (5/5) | **CLIFF MISSED** |

> **Headline Clinical Drug-Order & Calibrated Controls**: On **`BTK C481S`**, same-assay ADP-Glo reports `ibrutinib 178 nM` vs `pirtobrutinib 8.5 nM` (**21x weaker**), yet `Boltz-2` ranks `ibrutinib` **`~10x` stronger** (`pIC50 7.592` vs `6.590`, `d = -1.002`; binary `0.889` vs `0.709`; both `pLDDT > 98`, `ipTM > 0.99`, `5/5` `dock`-pass; reproduced at `-0.818` in seed `2026`). On `MET D1228V`, `capmatinib` loses `>2,500x` (`0.4 -> >1,000 nM`) yet `Boltz-2` predicts `+0.010` (`1.02x`, `5/5` `dock`-pass). Calibrated negative control: across all 3 engines (`120` primary mutant poses: Boltz-2 `0/40`, Chai-1 `0/40`, Protenix `0/40`), **`0/120`** severe `<2.2 A` mutant sidechain clashes occurred (no direct evidence of training-set memorization).

## 11B. Six FDA Covalent Drugs (`4G5J`, `6JXT`, `6J6M`, `7SI9`, `6OIM`, `6UT0`) — Bond, Stereo & Export Matrix

| Engine (Seed) | Audit Arm | Endpoints OK | S1 In-Band | S1 Unbonded | CIF Explicit Bonds | S1 Stereo Flips | S2 Stereo Flips | S1 RMSD (A) |
| :--- | :--- | :---: | ---: | ---: | :---: | ---: | ---: | ---: |
| Boltz-2 (s42) | CCD + bond + affinity (default) | 6/6 | 18/30 | 0/30 | 0/30 | 10/30 (5 adj) | 12/30 | 0.51 |
| Boltz-2 (s42) | CCD + bond + potentials + affinity | 6/6 | 17/30 | 0/30 | 0/30 | 0/30 (0 adj) | 13/30 | 0.46 |
| Boltz-2 (s2026) | CCD + bond + potentials + affinity | 6/6 | 15/30 | 0/30 | 0/30 | 0/30 (0 adj) | 10/30 | 0.45 |
| Boltz-2 (s42) | CCD + bond + GDP/Mg (holo, 2 KRAS) | 2/2 | 7/10 | 0/10 | 0/10 | 6/10 (5 adj) | 8/10 | 0.73 |
| Boltz-2 (s42) | Post-reaction SMILES (stale atom IDs) | 0/6 | 0/10 | 10/10 | 0/10 | 2/10 (0 adj) | — | 1.43 |
| Boltz-2 (s42) | CCD no-bond control | 0/6 | 0/30 | 30/30 | 0/0 | 5/30 (2 adj) | — | 0.87 |
| Chai-1 (s42) | Native covalent restraints | 6/6 | 15/30 | 0/30 | 0/30 | 2/30 (2 adj) | — | 0.93 |
| Chai-1 (s42) | Native + GDP/Mg (holo, 2 KRAS) | 2/2 | 2/10 | 0/10 | 0/10 | 5/10 (5 adj) | — | 1.06 |
| Protenix (s42) | Native `covalent_bonds` | 6/6 | 1/30 | 0/30 | 30/30 | 11/30 (8 adj) | — | 13.06 |
| Protenix (s42) | Foreign AF3 `bondedAtomPairs` key | 0/6 | 0/30 | 30/30 | 0/0 | 8/30 (4 adj) | — | 13.84 |

> **Key Covalent Integrity Findings**: (1) Enabling `--use_potentials` cures `Boltz-2` Stage-1 stereo flips from `10/30` to **`0/30`** in both seeds (`42` & `2026`), yet Stage-2 affinity disables guidance and silently re-inverts **`13/30`** (`s42`) and **`10/30`** (`s2026`) — including `5/5` `6OIM` (`C20`) & `6UT0` (`C19`) with `1.75 A` Sγ–C, `pLDDT 91.83`, `ipTM 0.949`; (2) `Chai-1` with GDP+Mg flips `20/20` `6UT0` poses (`C19`/`C15`, `pLDDT 94.09`, `ipTM 0.933`); (3) `Boltz-2` and `Chai-1` emit **`0/30`** Gemmi-readable explicit covalent bonds in native CIF (PDB writer recovers `6/6` `CONECT`); (4) `Protenix` writes `30/30` explicit CIF bonds for native `covalent_bonds`, but silently ignores foreign AF3 `bondedAtomPairs` (`30/30` unbonded, bit-identical to no-bond runs under deterministic mode); (5) post-reaction SMILES reusing old atom IDs silently links the **wrong carbon** (`4G5J C35->C27`, `6J6M C36->C02`, true reactive carbon `3.33–8.67 A` away while passing `dock`).

## 11C. Metalloprotein Cofactor Omission, `3NXU` Heme-Cavity Invasion & `Boltz-2` Zero-Direct-Pair Affinity Mask

| PDB (Tier) | Drug | Cofactor | RMSD On / Off (A) | On `dock` | Off `dock` -> Overlay | d_pIC50 (d_Bin) | Stage-2 Mask & 20 A Shift |
| :--- | :--- | :---: | ---: | :---: | :---: | ---: | :--- |
| `3HS4` (P) | acetazolamide | ZN | 0.31 / 0.38 | 5/5 | 5/5 -> 5/5 | +0.205 (+0.003) | 1 atoms · 0 pairs (2/2 inv.) |
| `4M2U` (P) | dorzolamide | ZN | 0.20 / 0.24 | 5/5 | 5/5 -> 5/5 | +0.323 (+0.002) | 1 atoms · 0 pairs (2/2 inv.) |
| `1JK3` (S) | batimastat | ZN | 1.26 / 1.78 | 5/5 | 4/5 -> 1/5 | +0.550 (+0.110) | 1 atoms · 0 pairs (2/2 inv.) |
| `2F8C` (P) | zoledronic acid | 3xMG | 0.97 / 2.69 | 4/5 | 4/5 -> 2/5 | -0.284 (+0.067) | 3 atoms · 0 pairs (2/2 inv.) |
| `3NXU` (P) | ritonavir | HEM | 2.24 / 6.56 | 1/5 | 5/5 -> 0/5 | -0.473 (+0.100) | 43 atoms · 0 pairs (2/2 inv.) |
| `5EEI` (S) | vorinostat | ZN | 4.33 / 4.40 | 0/5 | 0/5 -> 0/5 | +0.445 (+0.034) | 1 atoms · 0 pairs (2/2 inv.) |
| `1T69` (S) | vorinostat | ZN | 4.35 / 4.52 | 5/5 | 5/5 -> 5/5 | +0.416 (+0.013) | 1 atoms · 0 pairs (2/2 inv.) |
| `1O86` (P) | lisinopril | ZN | 0.42 / 0.62 | 5/5 | 5/5 -> 5/5 | +0.577 (+0.288) | 1 atoms · 0 pairs (2/2 inv.) |
| `1UZE` (P) | enalaprilat | ZN | 0.22 / 0.24 | 5/5 | 5/5 -> 5/5 | +0.072 (+0.038) | 1 atoms · 0 pairs (2/2 inv.) |
| `4LXZ` (P) | vorinostat | ZN | 0.26 / 0.26 | 5/5 | 5/5 -> 5/5 | +0.331 (+0.023) | 1 atoms · 0 pairs (2/2 inv.) |
| `5JMY` (P) | sacubitrilat | ZN | 0.46 / 0.68 | 1/5 | 3/5 -> 3/5 | +0.127 (+0.091) | 1 atoms · 0 pairs (2/2 inv.) |

> **Three-Engine Metalloprotein Summary & `us`-Scale Guard Overhead**: On the 8 primary complexes (`40` poses each), donor-in-band passes with cofactor vs omitted-proxy are: `Boltz-2` **`38/40`** vs `31/40`, `Chai-1` **`40/40`** vs `29/40`, and `Protenix` **`20/40`** vs `0/40`. On `CYP3A4–ritonavir (3NXU)`, omitting Heme causes ritonavir to invade the empty porphyrin cavity (`RMSD 6.56 A`, `13–18` atoms `<1.8 A` from crystal heme) while passing **`5/5` `PoseBusters dock`** (`pLDDT 88.81`, `ipTM 0.801`, and scoring **2.97x stronger** in regression; drops to **`0/5`** once crystal heme is overlaid!). Across all `11/11` complexes, `Boltz-2` retains cofactor atoms yet sets **0 direct cofactor-ligand pairs** in both affinity heads (`22/22` heads bit-identical after `20 A` cofactor translation). `Phi_chem` catches `33/33` omissions (`0/33` false alarms) in **`3.81 us/case`** and `Phi_meta` catches `11/11` masked pairs in **`6.83 us/case`**.
