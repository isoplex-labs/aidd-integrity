# Table 13 — Wave-4 W12: True Single-Cohort 5-Stage Linked Wet-Lab `LIT-PCBA` (`PKM2`) Campaign

**Companion CSVs**: `table_13a_w12_linked_summary.csv`, `table_13b_w12_per_stage_metrics.csv`, `table_13c_w12_matched_controls.csv`  
**Full Dossier**: [W12_linked_end_to_end_campaign.md](../../dossiers/W12_linked_end_to_end_campaign.md) (`120` wet-lab `PKM2 / 5X1V` SIDs = `40` actives + `80` inactives, `0` contradictions, `34` disjoint metered jobs, `169,989` NVML samples)

## 13A. True End-to-End Single-Cohort Funnel Survival, Cumulative Wall Time, Energy & Silent Flags

| Pipeline Stack | Wet-Lab Active Survival (120 -> 24 -> 12 -> 6 -> MD) | Cumulative Wall (s) | Cumulative NVML (Wh) | Silent Violations (S1..S5) |
| :--- | :---: | ---: | ---: | :--- |
| **Stack A (Default Fast Handoff)** | 40 -> 8 -> 4 -> 1 -> **1/6** | 2,321.86 | 150.20 | 231 (91, 120, 10, 4, 6) |
| **Stack B (Conservative Reference)** | 40 -> 13 -> 8 -> 4 -> **4/6** | 8,899.57 | 560.30 | 0 (0, 0, 0, 0, 0) |
| **Stack C (Atlas Safe Acceleration)** | 40 -> 13 -> 7 -> 3 -> **3/6** | 2,871.37 | 191.21 | 0 (0, 0, 0, 0, 0) |

> **Headline & Honest Boundary**: On the exact same 120 wet-lab `PKM2` compounds, **`Stack C`** achieves **`3.10x`** cumulative speedup (`8,899.6 -> 2,871.4 s`) and **`-65.87%`** NVML board energy savings (`560.30 -> 191.21 Wh`) relative to conservative `Stack B` with **`0` silent integrity violations** (vs **`231`** in `Stack A`, whose surviving actives collapse to **`1/6`**). Honestly noted: `Stack C` retains **`3/6`** actives vs `Stack B`'s **`4/6`** (`-1` active from stochastic Stage-3 co-folding; `p043` is the sole shared active before post-hoc crystal-contact filtering), so zero integrity flags does not guarantee hit-set identity across stochastic diffusion seeds.

## 13B. Per-Stage Resource & Speedup Decomposition (`Stack A` / `Stack B` / `Stack C`)

| Stage | Wall Time A / B / C (s) | Speedup C vs B | Wh Saved C vs B | Out TP (A / B / C) | Silent Flags (A / B / C) |
| :--- | ---: | ---: | ---: | :---: | :---: |
| S1: Uni-Dock Screen (3x120) | 64.3 / 63.1 / 21.1 | **2.99x** | -62.3% | 40 / 40 / 40 | 91 / 0 / 0 |
| S2: GNINA + ProLIF Triage | 10.5 / 13.3 / 13.1 | **1.01x** | -4.0% | 8 / 13 / 13 | 120 / 0 / 0 |
| S3: Boltz-2 Co-Folding (24) | 1,436.5 / 6,866.1 / 2,048.3 | **3.35x** | -69.0% | 4 / 8 / 7 | 10 / 0 / 0 |
| S4: MACE-OMOL Water Cluster (12) | 28.7 / 65.8 / 29.2 | **2.26x** | -58.4% | 1 / 4 / 3 | 4 / 0 / 0 |
| S5: GROMACS 2026 MD (6x200 ps) | 781.9 / 1,891.3 / 759.6 | **2.49x** | -38.1% | 1 / 4 / 3 | 6 / 0 / 0 |
| **TOTAL (Cumulative 5-Stage)** | 2,321.9 / 8,899.6 / 2,871.4 | **3.10x** | **-65.87%** | 1/6 · 4/6 · 3/6 | **231 / 0 / 0** |

## 13C. Matched Same-Input Causal Controls (Isolating Seam Effects From Upstream Drift)

| Controlled Stage Comparison | Stack A (Unguarded Default) | Stack B & C (Reference / Certified) |
| :--- | :--- | :--- |
| S1 Screening Reproducibility (3x120) | Stack A OMP=6 Top-24 Jaccard 0.778 (90/120 poses flip >2 A; 11 TP/run) | Stack B & C OMP=1 Top-24 Jaccard 1.000 (0 pose flips; 15 TP/run; C is 2.99x faster) |
| S2 Rescoring Seam (120 poses) | Stack A vs B Top-24 Jaccard 0.455 (rho 0.682); PDB readback drops 52 charges, alters 120 graphs, drops 18/88 H-bonds | Stack B & C identical scores/lists (13/24 TP); restoring template on A poses preserves pure CNN Top-24 |
| S3 Common-24 Co-Folding Control | Stack A on B's 24 inputs keeps 6/12 TP; 5/24 A primary flips pass PoseBusters dock (p087 R->S persists through 100/100 MD frames!) | Stack B keeps 8/12 TP, Stack C keeps 7/12 TP (3.35x faster, -69.0% Wh; 6/24 flagged retries all pass stereo; Stage-1/2 coordinate lock swaps 9 & 16 pairs) |
| S4 Same-Geometry Water Clusters (B's 12) | Stack A raw FP32 + charge=0: MAE 16.071 kcal/mol (max 110.71), 19/66 inversions | Stack C FP64 readout + charge guard: MAE 0.000842 kcal/mol (max 0.001233), 0/66 inversions (2.26x faster) |
| S5 Minimized B-6 MD Control (6x200 ps) | Stack A built-in HMR + gen-vel starts at 618.08 K (primary 617.47 K; 4/6 PME grids drift) | Stack C separated HMR + fixed PME starts at 300.53 K (primary 300.15 K; 6/6 PME fixed; 2.49x faster; 90/90 synthetic PBC shifts restored) |
