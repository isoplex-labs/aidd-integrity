# W15 — Multi-Architecture Cross-Hardware Verification (`Turing T4 sm_75` × `Ampere A100 sm_80` × `Ada L4 sm_89` × CPU × `Blackwell sm_120`)

**Status**: Complete across 4 NVIDIA microarchitectures (`Turing T4 sm_75`, `Ampere A100-SXM4-40GB sm_80`, `Ada L4 sm_89` [native `FP8`], and frozen `Blackwell RTX PRO 5000 72GB sm_120`) + CPU references + PyTorch `2.11`/`2.14` delta arm; `Hopper H100 (sm_90)` unavailable (`generic::resource_exhausted`)  
**Evidence Directory**: [evidence/codex_w15/](../evidence/codex_w15/) · **Data Table**: [TABLE_15_W15_CROSS_HARDWARE.md](../evidence/tables/TABLE_15_W15_CROSS_HARDWARE.md) · **Embargoed MRE**: [MRE-W15_cross_hardware_replay.py](../upstream_disclosures/MRE-W15_cross_hardware_replay.py)

---

## 1. Scientific Motivation, Version Parity & Cloud Provenance

A recurring methodological question for single-GPU audit studies is which failure modes and safe-acceleration ratios reflect **hardware-agnostic numerical or software mechanisms** versus generation-specific kernels or package versions. W15 decouples microarchitecture from software version by executing identical frozen workloads, SHA-256 verified checkpoints, and matched starting states across four NVIDIA generations:

| Architecture | GPU SKU | SM | VRAM | FP64 Ratio | Native BF16 / FP8 | Driver / CUDA | Host CPU / RAM | Cloud Cost |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Turing** (Phase 1) | `Tesla T4` | `sm_75` | `15,360 MiB` | `1:32` | No / No (FP16 native) | `580.82.07` / `13.0` | `2` vCPU / `12 GiB` | `2.00 CU` |
| **Ampere** (Phase 2) | `NVIDIA A100-SXM4-40GB` | `sm_80` | `40,960 MiB` | **`1:2`** | **Yes** / No | `580.82.07` / `13.0` | `12` vCPU / `83 GiB` | `12.00 CU` |
| **Ada** (Phase 2) | `NVIDIA L4` | `sm_89` | `23,034 MiB` | `1:64` | **Yes** / **Yes** | `580.82.07` / `13.0` | `12` vCPU / `53 GiB` | `7.21 CU` |
| **Blackwell** (Frozen base) | `RTX PRO 5000 72GB` | `sm_120` | `73,728 MiB` | `1:64` | **Yes** / **Yes** | frozen W1–W13 | `12`–`32`t host | local ref |

Every remote GPU ran six isolated Python `3.12.16` environments pinned to exact package versions matching the frozen Blackwell base: `mlip` (`torch 2.11.0+cu128`, `triton 3.6.0`, `mace-torch 0.3.17`, `aimnet 0.2.6`, `ase 3.30.0`, `e3nn 0.4.4`, plus `cuequivariance* 0.14.1` on `sm_80+`), `omol` (`torch 2.11.0+cu128`, `mace-torch 0.3.18@79e484a`), `qm` (`gpu4pyscf-cuda12x 1.9.4`, `gpu4pyscf-libxc-cuda12x 0.9.0`, `pyscf 2.15.1`, `cupy-cuda12x 14.3.0`), `md` (`openmm 8.4.0.post2`, `openmm-cuda-12 8.4.0.post2`, `pdbfixer 1.12.0`), `boltz` (`torch 2.11.0+cu128`, `boltz 2.2.1`, `numpy 1.26.4`, `pytorch-lightning 2.5.0`, `boltz2_conf.ckpt`), and `cueq` (`torch 2.11.0+cu128`, `cuequivariance* 0.14.1`, `sm_80+`). System Python `3.13.18` (`torch 2.14.1+cu130`, `triton 3.8.0`) served exclusively as a compiler version-delta control arm.

**Cloud Availability Note**: On the legacy `/tun/m/assign` endpoint, `H100`, `A100`, and `L4` timed out after `~30.8 s` with opaque HTTP `503`. Switching to the Google Colab Public API (`colaboratory.googleapis.com`, zero retry loops) allocated `A100` (`33.09 s`) and `L4` (`5.33 s`), while returning explicit `CreateAssignment: generic::resource_exhausted: assignWithRetry: after 1 retries: context deadline exceeded` on all three single `H100` checks (`32.76–32.89 s`). All VMs were stopped immediately after artifact retrieval (`0` active assignments; **`978.79 / 1,000.00 CU`** remaining; `21.21 CU` total spend).

---

## 2. Headline Cross-Architecture Results

### 2.1 W15-B · `Boltz-2 2.2.1` Multi-Chain Cross-GPU Drift & Native `FP8` Tail Behavior (`255` Target Runs, `765` Samples)

All `15/15` W11 multi-chain complexes (`9HO4`, `242` res → `8CR8`, `521` res; `seed=12011` and `12012`; `200` steps, `3` cycles, `3` samples, `use_kernels=False`) ran with **`0` OOMs** on `T4` (`fp32`, `12011`), `A100` (`fp32,bf16,medium`, `12011`+`12012`), and `L4` (`fp32,bf16,medium,native fp8`, `12011`+`12012`). `atom_keys_sha256` matched W11 **`100%` byte-for-byte** across all 4 GPUs, and `feature_sha256` matched **`90/90`** identically between `A100` and `L4` *(differing from W11's stored `input_feature_sha256` solely due to serializer dict formatting)*.

**Table A — Same-Mode, Same-Seed Cross-GPU Comparison vs Frozen `Blackwell sm_120` (W11):**

| GPU vs `Blackwell` | Mode | Seed | `n` (targets/samples) | Top-1 Flips | Bit-Identical | Med `vs_BW DockQ` (min) | Med `vs_BW LRMSD` (max, Å) | `ΔDockQ` range | Med Wall (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `T4 (sm_75)` | `fp32` | `12011` | `15 / 45` | **`0 / 15`** | `0 / 45` | `1.0000` (`0.9941`) | **`0.0001`** (`1.078`) | `[-0.0028, 0.0000]` | `130.4` |
| `A100 (sm_80)` | `fp32` | `12011` | `15 / 45` | **`0 / 15`** | `0 / 45` | `1.0000` (`0.8190`) | **`0.0001`** (`7.902`) | `[-0.0287, 0.0000]` | `24.5` |
| `A100 (sm_80)` | `fp32` | `12012` | `15 / 45` | **`0 / 15`** | `0 / 45` | `1.0000` (`0.9951`) | **`0.0001`** (`0.037`) | `[-0.0002, 0.0000]` | `24.3` |
| `L4 (sm_89)` | `fp32` | `12011` | `15 / 45` | **`0 / 15`** | `0 / 45` | `1.0000` (`0.9957`) | **`0.0001`** (`0.187`) | `[-0.0007, 0.0000]` | `64.6` |
| `L4 (sm_89)` | `fp32` | `12012` | `15 / 45` | **`0 / 15`** | `0 / 45` | `1.0000` (`0.9999`) | **`0.0001`** (`0.012`) | `[-0.0001, 0.0000]` | `64.7` |
| `A100 (sm_80)` | `bf16` | `12011` | `15 / 45` | `6 / 15` | `0 / 45` | `0.9893` (`0.0791`) | `0.2346` (`20.488`) | `[-0.0338, +0.0402]` | `20.3` |
| `A100 (sm_80)` | `bf16` | `12012` | `15 / 45` | `2 / 15` | `0 / 45` | `0.9930` (`0.0050`) | `0.1824` (`78.336`) | `[-0.0231, +0.5282]` | `20.2` |
| `L4 (sm_89)` | `bf16` | `12011` | `15 / 45` | `5 / 15` | `0 / 45` | `0.9936` (`0.2196`) | `0.1829` (`12.313`) | `[-0.0453, +0.0505]` | `50.2` |
| `L4 (sm_89)` | `bf16` | `12012` | `15 / 45` | `1 / 15` | `0 / 45` | `0.9927` (`0.1198`) | `0.1450` (`17.401`) | `[-0.0236, +0.0671]` | `50.3` |
| `A100 (sm_80)` | `medium` | `12011` | `15 / 45` | `9 / 15` | `0 / 45` | `0.9815` (`0.0237`) | `0.2939` (`43.465`) | `[-0.7611, +0.0406]` | `16.1` |
| `A100 (sm_80)` | `medium` | `12012` | `15 / 45` | `4 / 15` | `0 / 45` | `0.9822` (`0.0155`) | `0.1919` (`42.671`) | `[-0.0080, +0.0583]` | `15.9` |
| `L4 (sm_89)` | `medium` | `12011` | `15 / 45` | `4 / 15` | `0 / 45` | `0.9844` (`0.0200`) | `0.2643` (`57.580`) | `[-0.0115, +0.1021]` | `37.8` |
| `L4 (sm_89)` | `medium` | `12012` | `15 / 45` | `3 / 15` | `0 / 45` | `0.9828` (`0.0151`) | `0.2606` (`43.734`) | `[-0.0340, +0.0692]` | `37.8` |
| **`L4 (sm_89)`** | **`fp8`** | **`12011`** | `15 / 45` | **`10 / 15`** | `0 / 45` | **`0.7979`** (`0.0099`) | **`2.0569`** (`55.339`) | `[-0.3813, +0.0334]` | `52.9` |
| **`L4 (sm_89)`** | **`fp8`** | **`12012`** | `15 / 45` | **`9 / 15`** | `0 / 45` | **`0.7590`** (`0.0122`) | **`1.9866`** (`50.507`) | `[-0.5581, +0.8168]` | `53.2` |

**Table B — Within-Architecture Precision Collapse Agreement (`L4` / `A100` vs Own `FP32`, Compared Against `Blackwell` W11):**

| GPU | Mode | Seed | Top-1 Flips (vs own `FP32`) | Collapses (Arch / BW) | Shared / Arch-only / BW-only | Min `ΔDockQ` (Arch / BW) | Key Collapse Cases |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `A100 (sm_80)` | `bf16` | `12011` | `6/15` (BW `2/15`) | `1/45` vs `2/45` | `1 / 0 / 1` | `-0.460` / `-0.489` | Shared: `1AHW/2` (`0.516→0.056`, `65/73→4/73`); BW-only: borderline `9HO4/0` (`-0.045`) |
| `A100 (sm_80)` | `bf16` | `12012` | `2/15` (BW `2/15`) | `0/45` vs `1/45` | `0 / 0 / 1` | `-0.086` / `-0.553` | Divergence: `8K4Q/0` kept `27/51` (`0.533`) on A100 vs collapsed (`-0.553`) on BW |
| `A100 (sm_80)` | `medium` | `12011` | `5/15` (BW `4/15`) | `2/45` vs `1/45` | `1 / 1 / 0` | `-0.779` / `-0.489` | Shared: `1AHW/2`; A100-only: `1AHW/1` (`0.807→0.028`, `64/73→2/73`, vs BW `-0.018`) |
| `A100 (sm_80)` | `medium` | `12012` | `3/15` (BW `4/15`) | `1/45` vs `2/45` | `1 / 0 / 1` | `-0.553` / `-0.553` | Shared: `8K4Q/0` (`0.558→0.005`, `30/51→0/51`); BW-only: borderline `1IRA/1` |
| `L4 (sm_89)` | `bf16` | `12011` | `7/15` (BW `2/15`) | `1/45` vs `2/45` | `1 / 0 / 1` | `-0.488` / `-0.489` | Shared: `1AHW/2` (`0.544→0.055`, `64/73→4/73`); BW-only: borderline `9HO4/0` |
| `L4 (sm_89)` | `bf16` | `12012` | `1/15` (BW `2/15`) | `1/45` vs `1/45` | `1 / 0 / 0` | `-0.553` / `-0.553` | Shared: `8K4Q/0` (`0.558→0.005`, `30/51→0/51`) |
| `L4 (sm_89)` | `medium` | `12011` | `3/15` (BW `4/15`) | `2/45` vs `1/45` | `1 / 1 / 0` | `-0.488` / `-0.489` | Shared: `1AHW/2`; L4-only: borderline `1IRA/1` (`2/112→0/112`) |
| `L4 (sm_89)` | `medium` | `12012` | `3/15` (BW `4/15`) | `2/45` vs `2/45` | `1 / 1 / 1` | `-0.553` / `-0.553` | Shared: `8K4Q/0`; `1IRA/0` (L4) vs `1IRA/1` (BW) borderline `2→0` |
| **`L4 (sm_89)`** | **`fp8`** | **`12011`** | **`6/15`** (BW `12/15`) | **`3/45` vs `3/45`** | **`3 / 0 / 0`** | `-0.793` / `-0.794` | **All 3 shared**: `1AHW/1` (`0.807→0.014`, `64/73→0/73`), `1AHW/2` (`0.544→0.023`), `1VFB/1` (`2/47→0/47`) |
| **`L4 (sm_89)`** | **`fp8`** | **`12012`** | **`8/15`** (BW `3/15`) | **`2/45` vs `2/45`** | **`1 / 1 / 1`** | `-0.677` / `-0.120` | Shared: `9GOX/0` (`3/44→0/44`); **L4-only: `1WEJ/2`** (`0.864→0.186`, `39/43→4/43`, BW `-0.120`); BW-only: `1IRA/0` |

**Objective takeaway**: Across all four microarchitectures, **`FP32` keeps `0/75` Top-1 flips** with median `vs_BW LRMSD = 0.0001 Å` (with one modest `A100 12011` sample outlier reaching `7.902 Å`, `ΔDockQ = -0.0287`). Reducing precision induces both **larger cross-GPU divergence** (`BF16`: `1–6/15` flips, `medium`: `3–9/15` flips, native `FP8`: **`9–10/15` flips**, median `LRMSD ~2.0 Å`, max `55.3 Å`) and **severe tail collapses that are partially hardware-dependent**: on `seed=12011`, `L4` and `Blackwell` native `FP8` share the exact same `3/3` collapses (notably `1AHW/1,2`), whereas on `seed=12012`, `1WEJ/2` collapses strongly only on `L4` (`-0.677`) while `8K4Q/0` under `bf16` collapses on `L4`/`Blackwell` (`-0.553`) yet stays intact on `A100` (`-0.025`). Thus, cross-GPU low-precision runs cannot be treated as interchangeable replicas of a single cliff profile.

---

### 2.2 W15-A · MLIP 48-Point Phase Boundary, `cuEquivariance`, & Inductor Version Control

**P1 Dynamic-Range Boundary (`48` unseen W13 geometries, `47–2,199` atoms, across `T4`, `A100`, and `L4`; every finite evaluated geometry scored with matched Blackwell W13 `fp64` fallback whenever local `OMOL fp64` OOMs — verified `0.0 kcal/mol` exact agreement across all overlapping `30/30` `T4`, `40/40` `A100`, and `35/35` `L4` geometries):**
- **True un-narrowed checkpoint `FP64-E0` readout removes all breaches on every tested GPU**:
  - `MACE-OFF23` `fp32_raw` (raw breaches `40/48` `T4`, `39/48` `A100`, `37/48` `L4`; max `134.6–146.5 kcal/mol`) → `FP64-E0`: **`0/48`** on all 3 GPUs (max `0.00870–0.00944 kcal/mol`). *(Reading `E0` after `default_dtype="float32"` casts `atomic_energies_fn` in place leaks `0.372 kcal/mol` at `2,147` atoms.)*
  - `MACE-OMOL-0 XL` `fp32_default` (`0.0` bit-identical vs `Blackwell` on all 3 GPUs): `A100 40 GB` fits all `48/48` geometries and reproduces `W13` identically with **`2/48` breaches** (`Venetoclax-499`, `1,608` atoms, `1.1148 kcal/mol`; `Lopinavir-499`, `1,591` atoms, `1.0737 kcal/mol`), `L4` (`41/48` fit) likewise hits **`2/41` breaches** (`Venetoclax-499` `1.1148`, `Lopinavir-499` `1.0737`), and `T4` (`36/48` fit, `<= 1,010` atoms) hits `0/36` (`max 0.5766` on `Paclitaxel-299`). `fp32_raw` breaches **`28/36`** on `T4` (`max 59.12` on `Venetoclax-299`, `1,008` atoms), **`35/42`** on `L4` (`max 145.11` on `Finasteride-501`, `1,566` atoms), and **`40/48`** on `A100` (`max 142.23` on `Finasteride-501`, `1,566` atoms) → true un-narrowed `FP64-E0`: **`0/36` (`T4`, max `0.00210`), `0/41` (`L4`, max `0.00339`), `0/48` (`A100`, max `0.00500 kcal/mol`)**.
  - `AIMNet2 0.2.6` native `FP32` (built-in FP64 summation): **`0/48`** on all 3 GPUs (max `0.00658–0.00925 kcal/mol`).
- **Low-precision failure reproduces across all 3 remote GPUs**: `fp16_raw` is **`48/48` non-finite** on both `MACE-OFF23` and `MACE-OMOL-0` on `T4`, `A100`, and `L4` (`288/288` total); `bf16_raw` breaches **`48/48`** on every GPU (`max 2.31e7 kcal/mol` on `OFF23`, `2.23e31–2.64e31 kcal/mol` on `OMOL-0`); `AIMNet2` `bf16_autocast` breaches `48/48` (`291.9–319.7 kcal/mol`) and `fp16_autocast` breaches `41–42/48` (`38.9–44.2 kcal/mol`).
- **`MACE-OFF23` `cuEquivariance 0.14.1` (`A100` & `L4`, warmed `231 / 966 / 2,199` atoms; cold-JIT `47`-atom `Rivaroxaban-0` quarantined)**: Because `w15_a_cueq_accel.py:74` executed only `1` warmup call before timing the first geometry (`Rivaroxaban-0`, `47` atoms), cold `e3nn` TorchScript JIT compilation over calls `2–3` polluted that row (`126.9–156.0 ms` `e3nn`), so `Rivaroxaban-0 (47)` is tagged `cold_jit_warmup=True` and excluded from warmed speedup ranges (`TABLE_15F`). Across the fully warmed `231 / 966 / 2,199`-atom geometries in `float64`, `cuEq` matches `e3nn` within `|ΔE| <= 6.74e-5 kcal/mol` and `|ΔF| <= 2.80e-6 kcal/mol/Å`, delivering **`2.05×` (`231`), `4.63×` (`966`), and `4.93×` (`2,199`)** (`750.95 → 152.43 ms/step`) on `L4` (`1:64` FP64), whereas on `A100`'s native `1:2` FP64 hardware warmed `cuEq` `float64` is slower than `e3nn` at `231` (`0.76×`, `29.04 vs 38.39 ms`) and `966` (`0.91×`, `44.42 vs 48.71 ms`) atoms and reaches **`1.51×`** only at `2,199` atoms (`90.26 → 59.85 ms/step`). In raw `float32` (warmed `1.19–3.22×` `A100`, `2.86–3.99×` `L4`), tiny kernel-order force differences (`|ΔF| <= 1.18e-4 kcal/mol/Å`) still shift total energy by **`17.30 kcal/mol`** on `A100` (`Venetoclax-696`) and `1.44–2.88 kcal/mol` on `L4` — another direct manifestation of FP32 `E0` ULP coarseness.

**Inductor Single- vs Dual-Slot Modular Defect (Version-Specific Compiler Check, Calibrated Scope):**
- On **`torch 2.11.0+cu128 / triton 3.6.0`**, single-slot (`slots=1`) compilation drops `xmask` (`mask=None`) across all four tested GPUs, with the autotuned block-width tuple `(scatter_add_, index_add_, scatter_reduce_)` shifting by GPU:
  - `Blackwell sm_120` & `Turing T4 sm_75`: `(128, 128, 128)` → `(8/20, 8/20, 8/20)` non-cancelling pairs.
  - `Ada L4 sm_89`: `(128, 256, 128)` → `(8/20, 13/20, 8/20)`.
  - `Ampere A100 sm_80`: `(128, 256, 256)` → `(8/20, 13/20, 13/20)`.
  - All 12 `(GPU, op)` combinations match the modulo-`XBLOCK` diagnostic formula (`pred_ok=True/True`), and dual-slot (`slots=2`) restores `mask=xmask` (`0/20`) on all four GPUs.
- On **`torch 2.14.1+cu130 / triton 3.8.0`**, the defect is **fixed upstream** on all three remote GPUs (`T4`, `A100`, `L4`: `0/20`, `mask=xmask` even at `slots=1`, `grad_max_abs_err = 0.0`). This cleanly illustrates why version-matched controls are necessary when testing compiler-lowering bugs across hardware generations; it is a version-specific codegen defect rather than a general hardware property.

---

### 2.3 W15-C · Physics Engine Hardware-Ratio Calibration & `cuEquivariance` `L=100->101` Boundary

**`OpenMM 8.4.0.post2` `1UBQ` (Byte-Identical W4 XML `5f52bf0a25ea...` & 3 Matched Starting States):**

| Architecture (FP64 Ratio) | `single` (`kJ/mol/ns`, `ns/day`) | `mixed` (`kJ/mol/ns`, `ns/day`) | `double` (`kJ/mol/ns`, `ns/day`) | Steps (`double`) | `mixed / double` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Turing T4 sm_75` (`1:32`) | `+2,166.30` / `186.7` | `+24.98` / `170.6` | `54.31` / `7.4` | `10,000` | `23.05×` |
| `Ada L4 sm_89` (`1:64`) | `+2,130.97` / `370.2` | `2.66` / `345.4` | `30.99` / `14.6` | `10,000` | `23.66×` |
| `Blackwell sm_120` (`1:64`) | `+2,148.67` / `606.9` | `+17.01` / `536.5` | `28.07` / `33.0` | `50,000` | `16.25×` |
| **`Ampere A100 sm_80` (`1:2`)** | `+2,130.98` / `399.0` | `2.66` / `392.5` | `9.42` / **`181.6`** | **`50,000`** | **`2.16×`** |

`single`-precision drift (`~2,131–2,166 kJ/mol/ns`) is essentially identical across all four generations, while the Regime I `mixed`-over-`double` speedup scales directly with each GPU's hardware FP64 ratio (`2.16×` on `A100` native 1:2 FP64 vs `16.25–23.66×` on workstation/inference 1:32–1:64 cards; `A100 double` is **`5.5×`** faster than `Blackwell`, **`12.4×`** faster than `L4`, and **`24.6×`** faster than `T4`).

**`GPU4PySCF 1.9.4` (`B3LYP/6-31G*` DF4 + Isolated Non-Blocking CuPy Stream Tests):**
- **DF4 Throughput Calibration (Common W6 `12`-Thread EPYC Baseline Primary)**: Against the shared bare-metal W6 `12`-thread EPYC DF4 baseline across all `10` pairs (`|ΔGap| <= 2.33e-7 kcal/mol`), GPU speedups order strictly by hardware FP64 capability:
  - **`A100 (sm_80, 1:2 FP64)`**: **`2.59–13.52×`** (median `5.60×`; `2.67–6.31 s`, `0.40–0.85×` Blackwell time; secondary vs local throttled `12`-vCPU cloud Xeon: `14.32–34.67×` over `10` pairs)
  - **`Blackwell (sm_120, 1:64 FP64)`**: **`2.19–5.44×`** (median `3.62×`; `3.15–15.68 s`, `1.00×` ref)
  - **`L4 (sm_89, 1:64 FP64)`**: **`1.46–3.02×`** (median `2.19×`; `4.73–29.45 s`, `1.31–1.88×` Blackwell time; secondary vs local `12`-vCPU cloud Xeon: `7.55–8.44×` over `3` pairs)
  - **`T4 (sm_75, 1:32 FP64)`**: **`0.94–1.53×`** (median `1.07×`; `7.39–63.22 s`, `2.34–4.03×` Blackwell time; secondary vs local `2`-vCPU cloud Xeon: `11.77–12.82×` over `3` pairs)
- **Stream-Coupling Hazard (All 4 GPUs)**: `default` and `blocking_launch` converge cleanly on all 4 architectures (`max |Δgrad| <= 5.25e-6 Eh/bohr`), whereas `nonblocking` and `sync` silently fail to converge (`rc=0, conv=False`) and **both `gradient_first` (first gradient on non-blocking stream) AND `gradient` (non-blocking replay after a clean default-stream first gradient) silently return corrupted gradients with `rc=0, exc=None`**:
  - `Blackwell sm_120`: `gradient_first` `2/26` silent (`81,844 Eh/bohr`) + `24/26` exceptions; `gradient` non-blocking replay `0/26` silent + `26/26` exceptions (`6` outer + `20` replay; first default-stream grad `<= 5.25e-6`)
  - `Turing T4 sm_75`: `gradient_first` `2/4` silent (`1,761 Eh/bohr`) + `2/4` exceptions (`PBCint1e_ipkin` after converged SCF*); `gradient` non-blocking replay **`2/4` silent (`3,268 Eh/bohr`)** + `2/4` exceptions
  - `Ada L4 sm_89`: `gradient_first` `2/4` silent (`1,299,344 Eh/bohr`) + `2/4` exceptions (`PBCint1e_ipkin` after converged SCF*); `gradient` non-blocking replay **`2/4` silent (`175,285 Eh/bohr`)** + `2/4` exceptions
  - **`Ampere A100 sm_80`**: `gradient_first` **`4/4` silent (`106,039,333 Eh/bohr`, `0/4` exceptions)**; `gradient` non-blocking replay **`4/4` silent (`58,313,628 Eh/bohr`, `0/4` exceptions)**
  - *(Note `*`: in immutable raw `T4`/`L4` `gradient_first` JSONs, `2/4` runs threw `RuntimeError: PBCint1e_ipkin failed` inside `nuc_grad_method().kernel()` — which is only entered after `if grad and mf.converged:` — and the original `w15_c_gpu4pyscf.py` exception handler overwrote `converged=False` (`SCF_s` absent); `w15_c_gpu4pyscf.py` has been fixed to preserve `converged=True` for future replays while keeping raw JSONs unmodified.)*

**`cuEquivariance 0.14.1` `L=100->101` Backward Determinism Boundary (`30` repeats, `use_deterministic_algorithms(True)`):**
- `L=100` (`torch` & direct `cueq`): `0/30` differing `dBias` passes and `0.0` drift on `Blackwell` (W1 wrapper), `A100`, and `L4`.
- `L=101`: `dBias` flips **`30/30`** (`Blackwell`, `fwd=0.03125`), **`30/30`** (`A100`, `fwd=0.030273`, repeat max `0.0019531`), and **`29/30`** (`L4`, `fwd=0.023438`, repeat max `0.0019531`); `dQ` stays `0/30` across repeats. *(Note: W1 called `of3._cueq_triangle_attn`, whereas W15 Phase 2 called `cuequivariance_torch.triangle_attention` directly with the same BF16 bias dtype; both reproduce the identical `L=100 -> 101` nondeterminism step.)*

---

## 3. W15-D · Cross-Architecture Portability Summary

| Safe Recipe (Regime I) | `T4 (sm_75)` | `A100 (sm_80)` | `L4 (sm_89)` | `Blackwell (sm_120)` |
| :--- | :--- | :--- | :--- | :--- |
| `MACE-OFF23` + true `FP64-E0` | `0/48` (`0.00944`) | `0/48` (`0.00870`) | `0/48` (`0.00919`) | `0/48` (`0.0090`) |
| `MACE-OMOL-0` + true `FP64-E0` | `0/36` (`0.00210`) | `0/48` (`0.00500`) | `0/41` (`0.00339`) | `0/48` (`0.0053`) |
| `AIMNet2 0.2.6` native `FP32` | `0/48` (`0.00658`) | `0/48` (`0.00925`) | `0/48` (`0.00679`) | `0/48` (`<0.01`) |
| `Inductor` dual-slot guard (`torch 2.11`) | `0/20` (fixed in `2.14`) | `0/20` (fixed in `2.14`) | `0/20` (fixed in `2.14`) | `0/20` |
| `OpenMM 8.4` `mixed` (`1UBQ` vs `double`) | `23.05×` (`+24.98`) | `2.16×` (`2.66`, `1:2` FP64) | `23.66×` (`2.66`) | `16.25×` (`+17.01`) |
| `GPU4PySCF 1.9.4` default-stream DF4 (vs W6 12t EPYC) | `0.94–1.53×` | **`2.59–13.52×`** | `1.46–3.02×` | `2.19–5.44×` |
| `Boltz-2 2.2.1` `FP32` exact graph | `0/15` flips (`12011`) | `0/30` flips (`12011+12`) | `0/30` flips (`12011+12`) | Base reference |

## 4. Honest Limitations

1. **No `Hopper H100 (sm_90)` data**: All three single Public API probes returned `generic::resource_exhausted` (`0` retries). Scripts remain drop-in ready under `evidence/codex_w15/replay/`.
2. **`OpenMM double` step length on 1:32/1:64 cards**: `T4` and `L4` ran `10,000` steps/rep for `double` (`7.4` and `14.6 ns/day`), whereas `A100` (`181.6 ns/day`) and `Blackwell` (`33.0 ns/day`) ran full `50,000` steps/rep.
3. **`GPU4PySCF` CPU baselines**: Primary cross-GPU speedups use W6's shared bare-metal `12`-thread EPYC reference (`10/10` pairs); local cloud host vCPU comparisons (`A100` `10` pairs / `12` vCPU; `L4` `3` pairs / `12` vCPU; `T4` `3` pairs / `2` vCPU) are reported as secondary columns in `TABLE_15F` because cloud vCPUs are `~5.5×` slower per thread than bare-metal EPYC.
4. **Cold TorchScript JIT row in `MACE-OFF23 cuEq`**: `w15_a_cueq_accel.py:74` ran only `1` warmup call before timing the first geometry (`Rivaroxaban-0`, `47` atoms), causing cold `e3nn` TorchScript JIT compilation to inflate its runtime (`126.9–156.0 ms`); that row is explicitly quarantined (`cold_jit_warmup=True`) and excluded from warmed speedup summaries (`231 / 966 / 2,199` atoms).
5. **Immutable raw `T4`/`L4` `GPU4PySCF` `gradient_first` JSONs**: `2/4` `Aspirin` runs on `T4` and `L4` threw `RuntimeError: PBCint1e_ipkin failed` during nuclear gradient evaluation after SCF converged, where the legacy `w15_c_gpu4pyscf.py` exception handler overwrote `converged=False`; raw JSONs remain untouched, the bug is fixed in `replay/w15_c_gpu4pyscf.py`, and `analyze_w15_local.py` / `TABLE_15D` flag these rows explicitly.
6. **Partial `A100` vs `Blackwell` `FP32` tail sensitivity**: While `0/75` Top-1 flips occurred in `FP32`, one `A100 seed=12011` sample deviated by `7.902 Å` (`ΔDockQ = -0.0287`), showing that `FP32` cross-GPU trajectories are not bit-identical even when ranking is preserved.
7. **Direct `cuEq` call vs `OpenFold3` wrapper**: Phase 2 (`A100`, `L4`) invoked `cuequivariance_torch.triangle_attention` directly rather than installing full `OpenFold3`, yielding matching `L=100->101` nondeterminism behavior with small numeric scale differences vs W1 (`dBias_diff 0.09375` vs `0.13281`, repeat max `0.0019531`).
