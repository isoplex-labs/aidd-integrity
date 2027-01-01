# Table 05 — Certified Acceleration Ledger, W1 Live Pareto & 4-Stage Public Campaign

**Companion CSVs**: `table_05a_certified_acceleration.csv`, `table_05b_w1_selective_fallback_pareto.csv`, `table_05c_public_campaign_stacks.csv`

## 5A. Machine-Checkable Certified Acceleration Ledger (7 Core SHA-256 Certificates + W3/W4 Extensions)

| Certificate ID | Tool / Engine | Tier Mode | Median Speedup | IQR / 95% CI | Energy Delta | Integrity Pass | Status |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :---: |
| `CERT-BOLTZ2-EXACT-GRAPH` | Boltz-2 v2.2.1 | `exact` | 1.420x | [1.372, 1.468] | -18.17% | 100.0% (2/2) | PASS |
| `CERT-BOLTZGEN-EXACT-NATIVE` | BoltzGen v0.3.2 | `exact` | 1.130x | [1.130, 1.130] | -4.92% | 100.0% (48576/48576) | PASS |
| `CERT-CHAI1-CACHED-LOW-2XMPS` | Chai-1 v0.6.1 | `bounded` | 1.712x | [1.570, 1.854] | -14.04% | 100.0% (72/72) | PASS |
| `CERT-MACE-GUARDED-COMPILE` | MACE-MP-0 (MACE-Torch 0.3.17/0.3.18) | `bounded` | 8.729x | [5.755, 8.932] | -88.71% | 100.0% (3/3) | PASS |
| `CERT-UNIDOCK-OMP1-4XMPS` | Uni-Dock v1.2.0 | `exact` | 2.659x | [2.659, 2.659] | -57.64% | 100.0% (1024/1024) | PASS |
| `CERT-GROMACS-FIXED-PME-4XMPS` | GROMACS 2026.4 | `exact` | 1.680x | [1.670, 1.689] | -11.76% | 100.0% (32/32) | PASS |
| `CERT-GPU4PYSCF-FP64-EXACT` | GPU4PySCF (FP64 DFT) | `exact` | 10.257x | [8.553, 10.975] | — | 100.0% (12/12) | PASS |
| `W3-CERT-MACE-OFF23-FP64E0` | MACE-OFF23 (cuEq + FP64-E0) | `bounded` | 5.895x | [5.856, 5.935] (9.48x res.) | +0.098% vs raw | 100.0% (40/40) | PASS |
| `W4-CERT-OPENMM-MIXED-NVE` | OpenMM 8.4 (`mixed` vs `double`) | `bounded` | 16.252x | 88.4% of single | — | 100.0% (3/3 reps) | PASS |

## 5B. W1 Live $(\epsilon, \Phi)$ Selective-Fallback Pareto Frontier (`w1_selective_fallback_pareto.csv`; 22 Policies, 2,138 Scored Instances)

| Policy (* = Pareto-nondominated) | Mode | Wall (s) | Energy (kJ) | Speedup vs Matched Guard | Triggers | Returned | Stereo Err (Pre -> Ret) | Num Tail Err | Unsuccessful (/60) | `dock` Fail | Pareto? |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `eager` | Std | 107.01 | 30.11 | 3.073x | 0/60 | 60/60 | 40 -> 40 | 0 | 41/60 | 25/60 | No |
| `graph`* | Std | 102.32 | 30.84 | 3.214x | 0/60 | 60/60 | 40 -> 40 | 0 | 41/60 | 25/60 | Yes |
| `dit_bf16`* | Std | 55.37 | 16.14 | 5.940x | 0/60 | 60/60 | 39 -> 39 | 16 | 45/60 | 35/60 | Yes |
| `fp8_3` | Std | 57.09 | 16.08 | 5.761x | 0/60 | 60/60 | 43 -> 43 | 13 | 46/60 | 28/60 | No |
| `guard` | Std | 328.87 | 82.16 | 1.000x | 0/60 | 60/60 | 0 -> 0 | 0 | 2/60 | 5/60 | No |
| `graph_guard` | Std | 326.95 | 82.21 | 1.006x | 0/60 | 60/60 | 0 -> 0 | 0 | 2/60 | 5/60 | No |
| `chem` | Std | 357.91 | 91.95 | 0.919x | 41/60 | 59/60 | 40 -> 0 | 1 | 2/60 | 8/59 | No |
| `balanced` | Std | 410.29 | 104.21 | 0.802x | 53/60 | 59/60 | 40 -> 0 | 2 | 3/60 | 4/59 | No |
| `strict` | Std | 416.52 | 108.64 | 0.790x | 56/60 | 44/60 | 40 -> 0 | 2 | 18/60 | 0/44 | No |
| `mixed` | Std | 355.52 | 88.68 | 0.925x | 51/60 | 60/60 | 39 -> 0 | 2 | 2/60 | 5/60 | No |
| `fp8_sel` | Std | 365.69 | 91.76 | 0.899x | 54/60 | 58/60 | 43 -> 0 | 3 | 5/60 | 4/58 | No |
| `stock_sel` | Std | 412.30 | 105.07 | 0.798x | 53/60 | 60/60 | 40 -> 0 | 2 | 2/60 | 4/60 | No |
| `cached_guard`* | Std | 237.86 | 76.57 | 1.383x | 0/60 | 60/60 | 0 -> 0 | 2 | 3/60 | 5/60 | Yes |
| `cached_sel` | Std | 317.74 | 99.33 | 1.035x | 53/60 | 58/60 | 40 -> 0 | 1 | 3/60 | 4/58 | No |
| `cached_mixed` | Std | 264.90 | 80.78 | 1.241x | 51/60 | 59/60 | 39 -> 0 | 4 | 5/60 | 5/59 | No |
| `tight_mixed`* | Std | 287.09 | 85.21 | 1.146x | 57/60 | 59/60 | 39 -> 0 | 1 | 2/60 | 4/59 | Yes |
| `tight_fp8` | Std | 284.68 | 85.77 | 1.155x | 57/60 | 58/60 | 43 -> 0 | 1 | 3/60 | 4/58 | No |
| `rechecked`* | Std | 330.07 | 99.83 | 0.996x | 53/60 | 60/60 | 40 -> 0 | 1 | 1/60 | 4/60 | Yes |
| `det_eager`* | Det | 116.94 | 29.60 | 3.687x | 0/60 | 60/60 | 40 -> 40 | 0 | 41/60 | 25/60 | Yes |
| `det_guard` | Det | 431.13 | 86.52 | 1.000x | 0/60 | 60/60 | 0 -> 0 | 0 | 2/60 | 5/60 | No |
| `det_cached`* | Det | 254.89 | 76.93 | 1.691x | 0/60 | 60/60 | 0 -> 0 | 0 | 2/60 | 5/60 | Yes |
| `det_select`* | Det | 367.61 | 102.38 | 1.173x | 53/60 | 60/60 | 40 -> 0 | 0 | 0/60 | 4/60 | Yes |

- **Key Empirical Finding**: Across all `22` live policies, **`det_select`** (`367.61 s`, `1.173x` vs `det_guard`, total probe overhead `0.189 s` / `1.57 ms/sample`) is the **only** configuration delivering **`60/60` (100%) coverage**, **`0/60` stereo errors**, **`0/60` chemical/bond failures**, **`0/60` numerical tail errors**, and **`60/60` bit-exact coordinates** vs matched unaccelerated reference (with `4/60` `Z_Tamoxifen` `double_bond_flatness` `dock` flags explicitly retained and reported).
- **Regime Crossover**: Because default `eager` already fails `40/60` (`66.7%`) stereo checks on this challenging panel (`88.3%` trigger rate), caching constraint initialization (`cached_guard`: `1.383x`; `det_cached`: `1.691x`) maximizes raw throughput when residual unconditional-guidance bond errors (`2/60`) are tolerated, whereas probe-gated selective fallback + re-checked retry (`det_select`) uniquely eliminates those residual errors.

## 5C. Four-Stage Independent Public Fixture Campaign (`public_campaign_comparison.json`)

| Stack | Screening (J10 / Flip) | Co-Folding Stereo | MLIP Rescoring dE | MD PME Retained (ns/day) | Screen+MD Time (vs B) | Screen+MD Wh Saved |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Stack A** (Official defaults) | 0.7425 (47.7% flip) | 7/18 (6 PB-blind) | +10.236 kcal/mol | 35% (1,244.6 ns/d) | 62.78 s (1.25x vs B) | -7.1% vs B |
| **Stack B** (Conservative reference) | 1.0000 (0.0% flip) | 18/18 (0 PB-blind) | +0.000 kcal/mol | 100% (972.8 ns/d) | 78.32 s (1.00x vs B) | +0.0% vs B |
| **Stack C** (Certified selective replay) | 1.0000 (0.0% flip) | 18/18 (0 PB-blind) | +0.000 kcal/mol | 100% (1,490.8 ns/d) | 49.10 s (1.60x vs B) | +10.0% vs B |

> **Scope Note**: The four stages in `public_campaign_comparison.json` are independent public fixtures (not a single linked compound cohort); stage pass rates are never multiplied together and unmatched co-folding/rescoring wall times are kept explicitly `null` rather than imputed.
