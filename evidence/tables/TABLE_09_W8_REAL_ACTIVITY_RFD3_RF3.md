# Table 09 — Wave-2 W8: Real Wet-Lab LIT-PCBA, Cognate Eutomer/Distomer & Foundry RFdiffusion3/RF3

**Companion CSVs**: `table_09a_w8_litpcba_enrichment.csv`, `table_09b_w8_cognate_eutomer_distomer.csv`, `table_09c_w8_foundry_rf3_contrasts.csv`  
**Full Dossier**: [W8_real_activity_and_rfd3_rf3.md](../../dossiers/W8_real_activity_and_rfd3_rf3.md)

## 9A. Real Wet-Lab LIT-PCBA Virtual Screening Enrichment Volatility (`Uni-Dock 1.2.0`, 5 Replicates per Setting)

| Target (Actives/Total) | Uni-Dock Setting | Distinct Output Sets | EF1% [min..max] | Top-10 Hits | Top-25 Hits | BEDROC(80.5) | AUROC | Silent Empty |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| TP53 (`4AGO`, 64/1064) | OMP=1, b=64 (Certified) | 1/5 | 3.02 .. 3.02 | 2 .. 2 | 4 .. 4 | 0.139 .. 0.139 | 0.611 .. 0.611 | 0 |
| TP53 (`4AGO`, 64/1064) | OMP=6, b=64 (Default) | 5/5 | 1.51 .. 4.53 | 1 .. 3 | 3 .. 5 | 0.125 .. 0.161 | 0.602 .. 0.624 | 1 |
| TP53 (`4AGO`, 64/1064) | OMP=6, b=256 (Default) | 5/5 | 1.51 .. 4.53 | 1 .. 3 | 3 .. 5 | 0.127 .. 0.185 | 0.605 .. 0.636 | 0 |
| MTORC1 (`1FAP`, 97/1097) | OMP=1, b=64 (Certified) | 1/5 | 0.00 .. 0.00 | 0 .. 0 | 1 .. 1 | 0.017 .. 0.017 | 0.445 .. 0.445 | 0 |
| MTORC1 (`1FAP`, 97/1097) | OMP=6, b=64 (Default) | 5/5 | 1.03 .. 2.06 | 1 .. 2 | 1 .. 4 | 0.069 .. 0.149 | 0.422 .. 0.453 | 4 |
| MTORC1 (`1FAP`, 97/1097) | OMP=6, b=256 (Default) | 5/5 | 0.00 .. 1.03 | 0 .. 1 | 0 .. 3 | 0.016 .. 0.121 | 0.417 .. 0.451 | 3 |
| PKM2 (`5X1V`, 546/1546) | OMP=1, b=64 (Certified) | 1/5 | 1.24 .. 1.24 | 6 .. 6 | 12 .. 12 | 0.516 .. 0.516 | 0.640 .. 0.640 | 0 |
| PKM2 (`5X1V`, 546/1546) | OMP=6, b=64 (Default) | 5/5 | 0.71 .. 1.24 | 4 .. 6 | 9 .. 12 | 0.436 .. 0.478 | 0.631 .. 0.639 | 0 |
| PKM2 (`5X1V`, 546/1546) | OMP=6, b=256 (Default) | 5/5 | 1.06 .. 1.59 | 4 .. 5 | 8 .. 10 | 0.420 .. 0.472 | 0.633 .. 0.638 | 0 |

> **Broken-Ring `#1` False-Positive Ranking on `TP53` (`4AGO`)**: Under deterministic `OMP=1`, an **inactive** macrocycle (`SID 144206778`) whose Meeko-cut ring stretched from `1.490 A` to `5.787 A` ranks **`#1/1,064`** in all `5/5` replicates (`-24.511 kcal/mol`, `UNBOUND +40.555`), whereas independent `Vina 1.2.7` scores it `-4.017 kcal/mol` (rank `#219/219` dead last).

## 9B. Twelve Same-Assay Cognate Eutomer/Distomer Pairs (`Boltz-2.2.1`, 11.5x–437.5x Exp IC50 Cliffs)

| Stage-1 Policy | Stage-1 Stereo Err | Stage-2 Stereo Err | Top-1 Right->Wrong | S1-vs-S2 RMSD (A) | Native Dir pIC50 (Prob) | Locked Dir pIC50 (Prob) | Native Med \|d_pred\| |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Default (no potentials) | 68/120 (51 dock-pass) | 76/120 (54 dock-pass) | 3/10 | 1.87 [0.22..11.04] | 6/12 (5/12) | 9/12 (8/12) | 0.038 |
| All-potentials (Stage-1) | 0/120 (0 dock-pass) | 72/120 (51 dock-pass) | 15/24 | 1.73 [0.47..12.55] | 6/12 (6/12) | 5/12 (5/12) | 0.135 |
| Selective fallback (Stage-1) | 0/120 (0 dock-pass) | 72/120 (53 dock-pass) | 17/24 | 2.24 [0.25..11.10] | 8/12 (9/12) | 8/12 (8/12) | 0.064 |

> **Causal Proof (`fixed-crop` counterfactual)**: Holding the crop mask and RNG fixed while swapping in different Stage-1 exported structures yields **`120/120` bit-identical Stage-2 coordinates** (`max_abs_coord_shift = 0.0 A`, `max_abs_pIC50_shift = 0.0`), proving Stage-1 stereochemistry is discarded during Stage-2 affinity resampling.

## 9C. RosettaCommons Foundry 1.0.0 (`RFdiffusion3` & `RF3` 0.1.0 + `AtomWorks 3.0.4`)

- **RFD3 Silent PDB vs mmCIF Contig Split (`10/10`)**: On all `10` crystals parsing in both formats (`4,109` verified Cα atoms), passing the **identical contig string** silently selects `auth_seq_id` from PDB vs `label_seq_id` from mmCIF (up to **`17.565 A`** internal distance-matrix divergence on `2IIV` `A39-54` vs `A77-92` and **`13.872 A`** on `3LHG` `A60-75` vs `A106-121`), with `0` warnings; explicit copy/chain/label specification recovers **`12/12`**.
- **RF3 Ligand Stereochemistry (`base`)**: **`14`** inversions + **`2`** unassigned (`16/30` total stereo failures across 6 FDA drugs × 5 draws; `Remdesivir` `5/5`, `Sofosbuvir` `3/5`, `Rifampicin` `5/5`; chiral P centers have zero explicit chirality rows).

| RF3 Paired Control (6 Drugs x 5 Draws, Seed 42) | Bit-Exact Coords | Lig RMSD Med / Max (A) | Lig >2 A | Stereo Changed | Top-1 Flip |
| :--- | ---: | ---: | ---: | ---: | ---: |
| RF3 default repeat (same order, seed 42) | 10/30 | 0.403 / 6.155 | 6/30 | 5/30 | 1/6 |
| RF3 deterministic repeat (same order) | 30/30 | 0.000 / 0.000 | 0/30 | 0/30 | 0/6 |
| RF3 deterministic, reversed batch order | 0/30 | 5.644 / 19.033 | 29/30 | 16/30 | 5/6 |
| RF3 per-input RNG reset, reversed batch order | 30/30 | 0.000 / 0.000 | 0/30 | 0/30 | 0/6 |
| RF3 matched reference BF16 vs FP32 | 0/30 | 2.602 / 18.056 | 16/30 | 9/30 | 5/6 |
| RF3 matched fallback eager vs compiled Transition | 0/30 | 1.397 / 16.501 | 11/30 | 11/30 | 1/6 |
