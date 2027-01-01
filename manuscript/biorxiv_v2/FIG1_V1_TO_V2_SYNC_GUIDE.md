# Figure 1 Synchronization Guide: `bioRxiv v1` (110 Tools) → `bioRxiv v2` (116 Tools)

This document records the exact, cell-by-cell numerical changes between the submitted `bioRxiv v1` Figure 1 (`manuscript/biorxiv_v1/assets/fig1_atlas_overview.jpg`, `110` components / `610` S1 / `146` S2) and the regenerated pure-English `bioRxiv v2` / *Nature Computational Science* Figure 1 (`manuscript/figures/atlas_ncs_en/out/fig1_atlas_overview.{png,pdf}`, `116` components / `647` S1 / `170` S2). All v2 values are derived deterministically from [`registry/master_silent_failures_registry.json`](../../registry/master_silent_failures_registry.json).

---

## 1. Top-Level Atlas Totals (`v1` → `v2`)

| Metric | `bioRxiv v1` (submitted) | `bioRxiv v2` (current) | Exact Delta |
| :--- | :---: | :---: | :---: |
| Evaluated components (Table S0) | `110` (`SW-01`–`SW-110`) | **`116`** (`SW-01`–`SW-116`) | `+6` (`REINVENT4`, `AiZynthFinder`, `Psi4`, `JAX / XLA`, `OpenDDE`, `BioEmu-2`) |
| Components with any Table S1 finding | `107 / 110` (`97.3%`) | **`113 / 116`** (`97.4%`) | `+6` (`3` clean zero-finding tools unchanged: `ImmuneBuilder`, `BioPhi`, `IntelliFold`) |
| Components with `HEAD`-unfixed defects | `105 / 110` (`95.5%`) | **`111 / 116`** (`95.7%`) | `+6` |
| Total deduplicated root causes (Table S1) | `610` | **`647`** | `+37` (`36` active `HEAD`-unfixed `NC-502`–`NC-537` + `1` open-issue `ISS-63` `psi4#3589`) |
| Active `HEAD`-unfixed root causes | `529` (`86.7%`) | **`565`** (`87.3%`) | `+36` |
| Secondary boundary cases | `3` | **`3`** | `0` |
| Category 6 (`INST` + `ISS`) supply-chain records | `78` (`16` + `62`) | **`79`** (`16` + `63`) | `+1` (`ISS-63`, `psi4/psi4#3589`) |
| Severe (`CRITICAL` / `CATASTROPHIC`) sites | `206` | **`211`** | `+5` (`NC-502`, `NC-510`, `NC-516`, `NC-530`, `NC-531`) |
| Verified positive baselines & negative controls (Table S2) | `146` (`20` + `126`) | **`170`** (`20` + `150`) | `+24` (`NEG-127`–`NEG-150`) |
| Primary software citations (`[S1]`–`[S129]`) | `123` | **`129`** | `+6` |

---

## 2. Panel-by-Panel Changes (`a`–`d`)

### Panel a (Representative Failure Scenes)
- **Preserved 4-scene raster with exact `v2` sample-1 `pLDDT` fix**: The top 428-px illustrated header from `manuscript/figures/fig1_atlas_overview.jpg` (byte-identical to the locked `v1` archive) is preserved at full resolution (`PDB 3HTB` rifampicin `1.4 Å` vs `18.9 Å`; `PDB 1AHW` `FP8` matched `sample 1` antigen-aligned `Fab` Cα centroid detachment `64.3 Å`; explicit-water `FP32` `1.44 kcal/mol` discretization steps; `PDB 1M17` `EGFR`–erlotinib `SO(3)` rotation flipping druggability `0.64 → 0.32` across `57%` of views), while `v2` explicitly updates the scene-2 subtitle overlay to **`sample-1 pLDDT = 85.4`** (read directly from `w11_multichain_precision_samples.csv` row 147) so the `64.3 Å` detachment and `pLDDT` belong to the exact same `FP8` sample (distinct from the top-ranked `FP8` pose: `41.8 Å` DockQ LRMSD vs `FP32`, `pLDDT = 85.6`). The locked `v1` archive remains untouched.

### Panel b (`19 × 116` Panorama OncoPrint Matrix)
Six newly audited active supply-chain columns are added in blue labels within their respective functional layers:

| Layer Group (`v1` → `v2`) | Added Tool Column | Active `HEAD` | `C6` Lag/Issue | Controls (`✓`) | Populated Pattern Rows |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `L1` JIT & graphs (`5 → 6`) | **`JAX / XLA`** (`SW-114`) | `3` | `0` | `3` | `M11` (3 moderate/high: `NC-519`–`NC-521`) |
| `L2` Quantum & ML potentials (`26 → 27`) | **`Psi4`** (`SW-113`) | `3` | `1` | `5` | `M06` (severe `NC-516` + `NC-517`, `NC-518`), `M19` (`ISS-63`) |
| `L3` Co-folding, design & search (`32 → 34`) | **`OpenDDE`** (`SW-115`) | `9` | `0` | `3` | `M01` (7: `NC-522`–`NC-528`), `M11` (severe `NC-530` + `NC-529`) |
| `L3` Co-folding, design & search (`32 → 34`) | **`BioEmu-2`** (`SW-116`) | `7` | `0` | `3` | `M01` (5: `NC-532`–`NC-535`, `NC-537`), `M04` (`NC-536`), `M11` (severe `NC-531`) |
| `L4` Docking & cheminformatics (`25 → 27`) | **`REINVENT4`** (`SW-111`) | `8` | `0` | `6` | `M01` (severe `NC-502` + `NC-503`, `NC-504`), `M06` (`NC-505`, `NC-506`, `NC-509`), `M08` (`NC-507`), `M09` (`NC-508`) |
| `L4` Docking & cheminformatics (`25 → 27`) | **`AiZynthFinder`** (`SW-112`) | `6` | `0` | `5` | `M01` (severe `NC-510`), `M06` (`NC-512`, `NC-514`), `M08` (`NC-511`, `NC-513`, `NC-515`) |
| `L5` MD, force fields & free energy (`22 → 22`) | *(no new tool; `NC-535` touches `MDTraj`)* | — | — | — | `L5` tool count unchanged (`22`) |

#### Category & Pattern Margin Counts (`v1` → `v2`)

| Category / Pattern | Root Causes (`v1 → v2`) | Severe (`v1 → v2`) | Affected Tools (`v1 → v2`) |
| :--- | :---: | :---: | :---: |
| **`C1` Structure I/O & force-field conversion** | `200 → 217` (`+17`) | `77 → 79` (`+2`) | `75/110 (68%) → 79/116 (68%)` |
| — `M01` Fixed-column & non-standard field I/O | `136 → 152` (`+16`) | `43 → 45` | `57 → 61 (53%)` |
| — `M02` Unphysical isomers from auto-cleaning | `28 → 28` | `12 → 12` | `11 → 11 (9%)` |
| — `M03` Force-field & unit conversion loss | `31 → 31` | `19 → 19` | `19 → 19 (16%)` |
| — `M04` Order-sensitive graph/SMILES chirality | `5 → 6` (`+1`) | `3 → 3` | `7 → 8 (7%)` |
| **`C2` Cross-stage pose & context mismatch** | `96 → 104` (`+8`) | `36 → 37` (`+1`) | `47/110 (43%) → 50/116 (43%)` |
| — `M05` Decoupled generation & scoring poses | `3 → 3` | `2 → 2` | `2 → 2 (2%)` |
| — `M06` Dropped charge, cofactor or PBC context | `79 → 87` (`+8`) | `25 → 26` | `44 → 47 (41%)` |
| — `M07` Alchemical force overwrite & solver flip | `14 → 14` | `9 → 9` | `5 → 5 (4%)` |
| **`C3` Concurrency & residual state** | `106 → 111` (`+5`) | `35 → 35` | `59/110 (54%) → 61/116 (53%)` |
| — `M08` Cross-sample cache leak & input mutation | `74 → 78` (`+4`) | `23 → 23` | `49 → 51 (44%)` |
| — `M09` Thread race, shared RNG & batch bleed | `23 → 24` (`+1`) | `7 → 7` | `22 → 23 (20%)` |
| — `M10` Uninitialized memory, async or init order | `9 → 9` | `5 → 5` | `8 → 8 (7%)` |
| **`C4` Low precision & graph compilation** | `84 → 90` (`+6`) | `28 → 30` (`+2`) | `47/110 (43%) → 50/116 (43%)` |
| — `M11` Geometric, PBC & statistical singularities | `78 → 84` (`+6`) | `25 → 27` | `41 → 44 (38%)` |
| — `M12` / `M13` / `M14` | `3 / 2 / 1` (unchanged) | `2 / 0 / 1` | `3 / 4 / 3` (unchanged) |
| **`C5` Evaluation metrics & benchmark hygiene** | `46 → 46` | `15 → 15` | `26/110 (24%) → 26/116 (22%)` |
| **`C6` Dependency pinning & release lag** | `78 → 79` (`+1`) | `15 → 15` | `43/110 (39%) → 44/116 (38%)` |
| — `M18` Downstream version pin or release lag | `16 → 16` | `6 → 6` | `11 → 11 (9%)` |
| — `M19` Upgrade regression & unmerged open bugs | `62 → 63` (`+1`) | `9 → 9` | `34 → 35 (30%)` |

### Panel c (647-Record Three-Column Sankey Diagram)
- **Implementation layer (`647`)**: Python modeling & evaluation **`447` (`69%`)**, Compiled C/C++/Fortran/CUDA/Rust **`181` (`28%`)**, File formats & datasets **`19` (`3%`)** (classified deterministically per record in `build_fig1_en.py`).
- **Silent failure categories (`647`)**: `C1: 217`, `C2: 104`, `C3: 111`, `C4: 90`, `C5: 46`, `C6: 79`.
- **Corrupted outputs (`647`)**: Altered structure & chirality **`222` (`34%`)**, Corrupted energy & forces **`211` (`33%`)**, Irreproducible outputs **`117` (`18%`)**, Inverted rankings & QC **`97` (`15%`)**.

### Panel d (`5 × 6` Layer Bubble Matrix & Fix-Status Bars)
- **Overall `HEAD`-unfixed share**: `565 / 647 = 87.3%` (`87%` active unfixed on `HEAD`, `13%` open issue / lag / boundary).
- **Layer-attributed totals (cross-layer records attributed to each involved layer)**:
  - `L1` Graphs & JIT base (`6`): **`10`** (`9` unfixed `90%`, `1` lag) — bubbles: `C1 33%, C2 0%, C3 17%, C4 83%, C5 0%, C6 17%`.
  - `L2` QM & ML potentials (`27`): **`104`** (`86` unfixed `83%`, `18` lag) — bubbles: `C1 63%, C2 22%, C3 59%, C4 59%, C5 0%, C6 41%`.
  - `L3` Co-folding & search (`34`): **`137`** (`115` unfixed `84%`, `22` lag) — bubbles: `C1 68%, C2 47%, C3 38%, C4 24%, C5 35%, C6 38%`.
  - `L4` Docking & cheminformatics (`27`): **`155`** (`140` unfixed `90%`, `15` lag) — bubbles: `C1 74%, C2 63%, C3 59%, C4 30%, C5 26%, C6 26%`.
  - `L5` MD, FFs & free energy (`22`): **`261`** (`238` unfixed `91%`, `23` lag) — bubbles: `C1 77%, C2 50%, C3 68%, C4 59%, C5 32%, C6 55%`.
