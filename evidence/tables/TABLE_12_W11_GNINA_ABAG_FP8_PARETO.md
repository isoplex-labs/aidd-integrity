# Table 12 — Wave-3 W11: GNINA 1.3.3 LIT-PCBA Seams, Ab-Ag Decoys & Multi-Chain FP8/BF16 Tail Pareto

**Companion CSVs**: `table_12a_w11_gnina_litpcba_cnnscore.csv`, `table_12b_w11_abag_decoy_calibration.csv`, `table_12c_w11_multichain_precision_collapse.csv`, `table_12d_w11_live_pareto_2seeds.csv`  
**Full Dossier**: [W11_gnina_abag_fp8_tail.md](../../dossiers/W11_gnina_abag_fp8_tail.md)

## 12A. GNINA 1.3.3 (`CUDA`) on 3,608 Common Wet-Lab `LIT-PCBA` Poses (CNNscore Routes)

| Target | Ingestion Route (Same Heavy XYZ) | EF1% | EF5% | BEDROC(80.5) | Top-10 / 25 / 100 Actives | Top-100 Jaccard |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| TP53 | Template-recovered SDF (ref) | 0.0000 | 0.3220 | 0.02468 | 0 / 1 / 8 | 1.0000 |
| TP53 | Raw PDBQT (GNINA parser) | 0.0000 | 0.3220 | 0.02468 | 0 / 1 / 8 | 1.0000 |
| TP53 | Heavy-atom PDB (no CONECT) | 0.0000 | 0.3220 | 0.00581 | 0 / 0 / 6 | 0.8349 |
| TP53 | External OpenBabel PDBQT->SDF | 0.0000 | 0.3220 | 0.03150 | 0 / 1 / 4 | 0.3986 |
| MTORC1 | Template-recovered SDF (ref) | 0.0000 | 0.4211 | 0.03200 | 0 / 1 / 7 | 1.0000 |
| MTORC1 | Raw PDBQT (GNINA parser) | 0.0000 | 0.4211 | 0.03200 | 0 / 1 / 7 | 1.0000 |
| MTORC1 | Heavy-atom PDB (no CONECT) | 0.0000 | 0.2105 | 0.02582 | 0 / 1 / 5 | 0.8182 |
| MTORC1 | External OpenBabel PDBQT->SDF | 1.0144 | 0.4211 | 0.04054 | 0 / 1 / 7 | 0.3423 |
| PKM2 | Template-recovered SDF (ref) | 0.7004 | 0.8110 | 0.31300 | 3 / 7 / 30 | 1.0000 |
| PKM2 | Raw PDBQT (GNINA parser) | 0.7004 | 0.8110 | 0.31300 | 3 / 7 / 30 | 1.0000 |
| PKM2 | Heavy-atom PDB (no CONECT) | 0.8755 | 0.8110 | 0.33448 | 2 / 9 / 30 | 0.8519 |
| PKM2 | External OpenBabel PDBQT->SDF | 0.7004 | 0.7741 | 0.27573 | 4 / 6 / 30 | 0.6260 |

> **Additional GNINA Causal Findings**: (1) On `PKM2` ranked by `CNNaffinity`, raw PDBQT promotes inactive `SID 7964949` from `#95` (`7.001 pK`) to `#10` (`7.539 pK`) via 4 aromatic vs aliphatic carbon atom types (`A` vs `C`), cutting Top-10 actives `4 -> 3` and Top-5% `32 -> 31`; (2) GNINA's own PDBQT->SDF export wipes **`833/833`** nonzero net charges to `0` (dropping combined Top-100 actives `45 -> 42` on re-read); (3) resetting V2000 atom-line valence fields eliminates **`882/882`** verified-identity OpenBabel CNN outliers (`70.7%` of all CPU outliers) to `<1.6e-5 pK`; (4) fixed-command GNINA is `2,560/2,560` reproducible.

## 12B. Antibody-Antigen (`Ab-Ag`) Cognate (10) vs Cross-Swapped Decoy (20) Calibration

| Engine | ipTM >=0.70 (Cog·Swap) | ipTM >=0.75 (Cog·Swap) | ipTM >=0.80 (Cog·Swap) | ipSAE >=0.50 (Cog·Swap) | Cog DockQ >=0.23 | AUROC (ipTM / ipSAE / Comb) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Boltz-2 | 7/10 · 12/20 | 7/10 · 7/20 | 6/10 · 3/20 | 6/10 · 3/20 | 6/10 | 0.725 / 0.775 / 0.805 |
| Protenix (fused default) | 0/10 · 0/20 | 0/10 · 0/20 | 0/10 · 0/20 | 0/10 · 0/20 | 0/10 | 0.525 / 0.700 / 0.700 |
| Chai-1 | 3/10 · 0/20 | 2/10 · 0/20 | 1/10 · 0/20 | 2/10 · 0/20 | 5/10 | 0.670 / 0.640 / 0.615 |

> **Cognate Hallucination & Protenix Non-Determinism**: `Boltz-2` passes `1VFB` (`ipTM 0.9015`, `ipSAE 0.5509`) with only `1/47` crystal contacts (`DockQ 0.0544`) and `8RP8` (`ipTM 0.9233`, `ipSAE 0.7847`) with only `4/46` contacts (`DockQ 0.0914`); `Protenix` default repeat with seed `12011` reproduces `0/90` coords and flips `12/435` strict `ipTM` pairs (`Top-10` cognate hits `2 -> 3`), cured to `90/90` exact / `0/435` flips in deterministic mode.

## 12C. Multi-Chain Precision Collapse (15 Targets x 3 Samples, Seed 12011 vs Resident FP32)

| Engine & Precision | Med \|dDockQ\| | Worst dDockQ | LRMSD Med/Max (A) | Paired Loss (/45) | Loss w/ pLDDT>=80 | Loss w/ ipTM>=0.70 | Top-1 Loss (/15) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Boltz-2 BF16 (highest) | 0.0007 | -0.4886 | 0.18 / 33.86 | 2/45 | 1/2 | 0/2 | 1/15 |
| Boltz-2 BF16 (medium) | 0.0025 | -0.4889 | 0.33 / 32.78 | 1/45 | 1/1 | 0/1 | 0/15 |
| Boltz-2 FP8 (E4M3 transition) | 0.0119 | -0.7937 | 2.88 / 57.31 | 3/45 | 3/3 | 0/3 | 2/15 |
| Boltz-2 INT4 (weight sim) | 0.0190 | -0.7732 | 6.55 / 40.81 | 7/45 | 4/7 | 1/7 | 2/15 |
| Protenix BF16 | 0.0045 | -0.0469 | 13.54 / 56.43 | 3/45 | 0/3 | 0/3 | 1/15 |
| OpenFold3 BF16 | 0.0039 | -0.0480 | 18.01 / 48.00 | 7/45 | 0/7 | 0/7 | 1/15 |

## 12D. Live Measured Two-Seed Selective-Fallback Pareto (`Boltz-2`, 15 Multi-Chain Complexes)

| Seed | Policy | Fallback (/15) | Wall (s) | Energy (Wh) | Paired Rec / Init | Rem Top-1 Loss | Violations (/15) | Speedup vs FP32 |
| :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12011 | `reference` | 0/15 | 287.80 | 26.233 | — | 0 | 0 | 1.00x |
| 12011 | `fp8_direct` | 0/15 | 245.71 | 21.707 | 0/3 | 2 | 3 | 1.17x |
| 12011 | `fp8_margin` | 6/15 | 361.43 | 32.150 | 0/3 | 2 | 3 | 0.80x |
| 12011 | `fp8_variance` | 6/15 | 366.54 | 32.643 | 3/3 | 0 | 1 | 0.79x |
| 12011 | `fp8_screen` | 2/15 | 288.67 | 25.539 | 3/3 | 0 | 1 | 1.00x |
| 12011 | `fp8_union` | 10/15 | 441.73 | 39.397 | 3/3 | 0 | 1 | 0.65x |
| 12011 | `fp8_cautious` | 14/15 | 515.44 | 46.685 | 3/3 | 0 | 0 | 0.56x |
| 12011 | `fp8_witness` | 3/15 | 303.83 | 27.291 | 3/3 | 0 | 0 | 0.95x |
| 12011 | `bf16_direct` | 0/15 | 234.20 | 20.978 | 0/2 | 1 | 2 | 1.23x |
| 12011 | `bf16_screen` | 2/15 | 277.47 | 24.913 | 1/2 | 1 | 1 | 1.04x |
| 12011 | `bf16_union` | 11/15 | 455.11 | 41.104 | 1/2 | 1 | 1 | 0.63x |
| 12011 | `bf16_witness` | 2/15 | 271.05 | 24.169 | 2/2 | 0 | 0 | 1.06x |
| 12011 | `medium_direct` | 0/15 | 165.97 | 15.211 | 0/1 | 0 | 1 | 1.73x |
| 12011 | `medium_variance` | 5/15 | 269.49 | 24.751 | 1/1 | 0 | 0 | 1.07x |
| 12011 | `medium_screen` | 1/15 | 192.42 | 17.724 | 1/1 | 0 | 0 | 1.50x |
| 12011 | `medium_witness` | 1/15 | 192.39 | 17.681 | 1/1 | 0 | 0 | 1.50x |
| 12012 | `reference` | 0/15 | 288.01 | 26.285 | — | 0 | 0 | 1.00x |
| 12012 | `fp8_direct` | 0/15 | 245.84 | 22.054 | 0/2 | 2 | 2 | 1.17x |
| 12012 | `fp8_screen` | 1/15 | 262.51 | 23.616 | 0/2 | 2 | 2 | 1.10x |
| 12012 | `bf16_direct` | 0/15 | 235.08 | 21.007 | 0/1 | 0 | 1 | 1.23x |
| 12012 | `bf16_screen` | 0/15 | 235.21 | 21.027 | 0/1 | 0 | 1 | 1.22x |
| 12012 | `medium_direct` | 0/15 | 166.35 | 15.294 | 0/2 | 0 | 2 | 1.73x |
| 12012 | `medium_screen` | 1/15 | 197.75 | 18.237 | 0/2 | 0 | 2 | 1.46x |

> **Critical Cross-Seed Generalization Limit**: On seed `12011`, `medium_screen` achieves `0/15` violations while cutting time `33.1%` (`287.80 -> 192.42 s`) and energy `32.4%` (`26.233 -> 17.724 Wh`). However, freezing the exact same heuristic rule (`ipTM >= 0.70` and mean pairwise contact Jaccard `< 0.10`) on fresh seed `12012` misses `8K4Q` sample 0 collapsing (`30/51 -> 0/51` contacts, `DockQ 0.558 -> 0.005`, `pLDDT 86.92`), proving reference-free proxy heuristics do not yet guarantee cross-seed zero-violation certification for multi-chain low-precision diffusion.
