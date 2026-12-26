# W15 — Multi-Architecture Cross-Hardware Verification (Phase 1: Turing `sm_75` × CPU × Blackwell `sm_120`)

**Status**: Phase 1 complete (`Tesla T4 sm_75` × CPU vs frozen `RTX PRO 5000 72GB Blackwell sm_120`); Phase 2 schema ready for `L4 (sm_89)` / `A100 (sm_80)` / `H100 (sm_90)`  
**Evidence Directory**: [evidence/codex_w15/](../evidence/codex_w15/) · **Data Table**: [TABLE_15_W15_CROSS_HARDWARE.md](../evidence/tables/TABLE_15_W15_CROSS_HARDWARE.md) · **Embargoed MRE**: [MRE-W15_cross_hardware_replay.py](../upstream_disclosures/MRE-W15_cross_hardware_replay.py)

---

## 1. Scientific Motivation & Version-Parity Design

A frequent question for single-generation GPU audits is whether observed silent failure modes (P1–P4) and safe-acceleration boundaries are specific to one microarchitecture (`Blackwell sm_120`) or specific software releases. W15 decouples **hardware architecture** from **software version** by executing identical frozen workloads, checkpoints (SHA-256 verified), and starting states on **NVIDIA Tesla T4 (`sm_75`, Turing, 15,360 MiB VRAM, driver `580.82.07`, CUDA `13.0`, 2-vCPU Xeon @ 2.00 GHz, 12 GiB RAM)** across five isolated Python `3.12.16` environments pinned to the exact package versions of the frozen Blackwell base:

| Environment | Matched Package Stack (Parity with W3/W4/W6/W11/W13) | Extra Delta Control |
| :--- | :--- | :--- |
| `mlip` | `torch 2.11.0+cu128`, `triton 3.6.0`, `mace-torch 0.3.17`, `aimnet 0.2.6`, `ase 3.30.0`, `e3nn 0.4.4`, `rdkit 2026.9.3` | — |
| `omol` | `torch 2.11.0+cu128`, `mace-torch 0.3.18` (commit `79e484a`), `ase 3.30.0`, `e3nn 0.4.4` | — |
| `qm` | `gpu4pyscf-cuda12x 1.9.4`, `gpu4pyscf-libxc-cuda12x 0.9.0`, `pyscf 2.15.1`, `cupy-cuda12x 14.3.0` | — |
| `md` | `openmm 8.4.0.post2`, `openmm-cuda-12 8.4.0.post2`, `pdbfixer 1.12.0` | — |
| `boltz` | `torch 2.11.0+cu128`, `boltz 2.2.1`, `numpy 1.26.4`, `pytorch-lightning 2.5.0`, `boltz2_conf.ckpt` (`090e82ac...`) | — |
| System (`sys`) | Python `3.13.18` | **`torch 2.14.1+cu130` / `triton 3.8.0`** (Inductor fix test) |

**Cloud Tier Availability (Honest Scope Note)**: Initial and follow-up single low-frequency sequential allocation probes (no retry loops) for `H100`, `A100`, and `L4` on Google Colab returned backend `503 Service Unavailable` after `~30.8 s` on `POST /tun/m/assign` (whereas `T4` allocated reliably at `1.32 CU/hr`; total Phase 1 compute spend `2.00 CU` of `1,000.00 CU`, `0` active sessions remaining). Consequently, Phase 1 delivers complete **Turing (`sm_75`) × CPU × Blackwell (`sm_120`)** parity, including **Turing-native FP16** pressure testing. Native `BF16` Tensor Core sweeps, native `FP8` multi-chain tail-collapse comparisons (`H100` vs `L4` vs `Blackwell`), and `sm_80+` `cuEquivariance` backward-determinism checks (`L=100->101`) remain queued for Phase 2 using the same reusable scripts under `evidence/codex_w15/replay/`.

---

## 2. Headline Cross-Architecture Results

### 2.1 W15-A · Inductor Modular Non-Cancellation: Hardware-Invariant, Fixed in Newer PyTorch/Triton

On the exact 20-pair W3 dynamic-shape shift-plus-reduction microbenchmark (`scatter_add_`, `index_add_`, `scatter_reduce_`), separating microarchitecture from compiler version yields a crisp `2 × 2` diagnostic matrix:

- **`Blackwell sm_120` + `torch 2.11.0+cu128` / `triton 3.6.0`** (W3 base): `slots=1` drops `xmask` (`mask=None`), `B=128`, **`8/20` non-cancellation** on all 3 ops; `slots=2` restores `xmask` (`0/20`).
- **`Turing T4 sm_75` + `torch 2.11.0+cu128` / `triton 3.6.0`**: **Identical reproduction** (`B=128`, `mask=None`, **`8/20` non-cancellation** on all 3 ops; `slots=2` → `0/20`, `mask=xmask`).
- **`Turing T4 sm_75` + `torch 2.14.1+cu130` / `triton 3.8.0`**: **Fixed upstream** (`B=None`, `mask=xmask`, **`0/20` non-cancellation** on all 3 ops even at `slots=1`, gradient error `0.0`).

**Takeaway**: The W3 Inductor modular non-cancellation defect is a **cross-architecture compiler lowering property** (reproducing identically across Turing `sm_75` and Blackwell `sm_120` on `torch 2.11.0`), *not* a Blackwell-specific kernel quirk — and newer `PyTorch 2.14.1` / `Triton 3.8.0` restores the masked `tl.atomic_add(..., xmask)` lowering. Without the version-pinned `torch 2.11.0` control arm, running only the Colab default `torch 2.14.1` would have falsely attributed an upstream compiler fix to GPU hardware generation.

### 2.2 W15-A · P1 Numerical Phase Boundary (`48` Unseen W13 Ladder Geometries, `47–2,199` Atoms)

| Model | Regime | `n` ok/total (OOM/NF) | Median \|dE\| vs own FP64 (kcal/mol) | Max \|dE\| vs own FP64 (kcal/mol) | Breaches `>1` | True FP64-E0 Max \|dE\| | Breaches (FP64-E0) | Max \|dE\| vs Blackwell |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `MACE-OFF23` | `fp64` | `48/48` | `0` | `0` | `0` | `2.47e-7` | `0` | `1.07e-8` |
| `MACE-OFF23` | `fp32_raw` | `48/48` | `9.69` | `146.45` | `40/48` | **`0.00944`** | **`0/48`** | `28.8` (raw) / `0.00944` (r64) |
| `MACE-OFF23` | **`fp16_raw`** (Turing) | **`0/48` (48 NF)** | — | `Inf/NaN` | — | — | — | — |
| `MACE-OFF23` | `bf16_raw` | `48/48` | `8.32e4` | `2.31e7` | `48/48` | `512` | `47/48` | `5.67e5` |
| `MACE-OMOL-0 XL` | `fp64` | `30/48` (18 OOM) | `0` | `0` | `0` | `1.34e-9` | `0` | **`0.0`** (bit-exact) |
| `MACE-OMOL-0 XL` | `fp32_default` | `36/48` (12 OOM) | `0.0723` | `0.301` | `0/36` | **`0.000894`** | **`0/36`** | **`0.0`** (bit-exact) |
| `MACE-OMOL-0 XL` | `fp32_raw` | `36/48` (12 OOM) | `3.62` | `19.03` | `22/36` | **`0.000905`** | **`0/36`** | `4.32` (raw) / `0.00207` (r64) |
| `MACE-OMOL-0 XL` | **`fp16_raw`** (Turing) | **`0/48` (48 NF)** | — | `Inf/NaN` | — | — | — | — |
| `MACE-OMOL-0 XL` | `bf16_raw` | `48/48` | `1.69e27` | `2.60e30` | `30/30` | `2.58e30` | `30/30` | `4.23e30` |
| `AIMNet2 0.2.6` | `fp64` | `48/48` | `0` | `0` | `0` | — | — | `0.00341` |
| `AIMNet2 0.2.6` | `fp32_native` | `48/48` | `0.000913` | **`0.00658`** | **`0/48`** | native FP64 | **`0/48`** | `0.00552` |
| `AIMNet2 0.2.6` | `fp16_autocast` | `48/48` | `6.68` | `41.3` | `42/48` | — | — | — |
| `AIMNet2 0.2.6` | `bf16_autocast` | `48/48` | `39.0` | `306` | `48/48` | — | — | `50.6` |

Key cross-hardware observations:
1. **Two-condition P1 law holds 100% on Turing `sm_75`**: Combining inner `>= FP32` with true un-narrowed FP64 `E0` readout eliminates **all** breaches across `MACE-OFF23` (`0/48`, max `0.00944 kcal/mol`), `MACE-OMOL-0` (`0/36`, max `0.000905 kcal/mol`), and `AIMNet2` (`0/48`, max `0.00658 kcal/mol`).
2. **Pre-cast `E0` extraction pitfall (new engineering catch)**: Calling `MACECalculator(..., default_dtype="float32")` narrows `atomic_energies_fn.atomic_energies` to FP32 in place. Summing those *narrowed* `E0` constants in FP64 still leaks **`0.372 kcal/mol`** at `2,147` atoms (`Rivaroxaban-700`, total `r64` error `0.381 kcal/mol`). Reading `E0` from the un-narrowed FP64 checkpoint restores the error `40×` down to `0.00944 kcal/mol`.
3. **Turing-native FP16 overflow (`96/96` non-finite)**: Both `MACE-OFF23` and `MACE-OMOL-0` overflow `FP16` (`max=65,504`) on `48/48` geometries (e.g., dry `Rivaroxaban-0` already sits at `-58,087 eV`), and `AIMNet2` `fp16_autocast` breaches `42/48` (`max 41.3 kcal/mol`) despite retaining FP64 atomic summation.
4. **BF16 divergence persists across generations**: `MACE-OMOL-0 bf16_raw` reproduces Blackwell's `10^30 kcal/mol` internal collapse on Turing (`max 2.60e30 kcal/mol`), while `fp32_default` and `fp64` match Blackwell bit-for-bit (`max |ΔE| = 0.0` across all `36` and `30` fitting systems, respectively). *(Note: `MACE-OMOL-0 bf16_raw` reports `30/30` breaches above `1 kcal/mol` against own-arch `fp64` where `fp64` fit in 15 GB; the remaining 18 largest `fp64` systems OOM'd cleanly on T4.)*

### 2.3 W15-B1 · `Boltz-2 FP32` Cross-Hardware Drift & Top-1 Stability (`15/15` W11 Complexes, `seed=12011`)

All `15/15` W11 multi-chain targets (`9HO4` 242 residues through `8CR8` 521 residues) completed on `T4` (`15 GB` VRAM) with **`0` OOMs** (peak VRAM `3.12–6.00 GB`, wall time `65.2–286.8 s`/target, `use_kernels=False`, identical `boltz2_conf.ckpt`, `atom_keys_sha256` matching W11 `15/15` byte-for-byte):

- **Top-1 candidate flip rate (`T4 FP32` vs `Blackwell FP32`)**: **`0 / 15` (0.0%)**
- **Collapse count (`T4 FP32` vs `Blackwell FP32`)**: **`0 / 45` (0.0%)**
- **Bit-identical coordinate arrays**: `0 / 45` (tiny floating-point rounding differences appear across SM generations)
- **`versus_Blackwell DockQ`**: median **`1.000000`**, min **`0.994065`**
- **`versus_Blackwell LRMSD`**: median **`0.0001 Å`**, max **`1.0777 Å`** (on `1AHW/2`, `ΔDockQ = -0.002796` — the very same antibody–tissue factor cliff sample where W11 observed BF16/FP8 catastrophic collapses)
- **Overall `ΔDockQ` vs Blackwell FP32**: median `+0.000000`, range `[-0.002796, +0.000011]`

**Scientific contrast**: Cross-generation **FP32 hardware differences** (`Turing sm_75` vs `Blackwell sm_120`) shift coordinates by only `0.0001 Å` median (`0/15` Top-1 flips, `0/45` collapses), confirming that **precision reduction (`BF16`/`FP8`) rather than GPU architecture change** drives the severe multi-chain cliff flips observed in W11. *(Honest limitation: cross-GPU `BF16` and `FP8` tail-collapse comparison awaits Phase 2 access to `L4`/`A100`/`H100`.)*

### 2.4 W15-C · Physics Engine Cross-Hardware Parity (`OpenMM 8.4.0.post2` & `GPU4PySCF 1.9.4`)

**`OpenMM 1UBQ` (byte-identical W4 system XML `5f52bf0a25ea...` and 3 matched starting states):**

| Architecture | Precision | Steps / rep | Signed Slopes (`kJ/mol/ns`) | Median \|Slope\| (`kJ/mol/ns`) | Median Throughput (`ns/day`) | Speedup vs Own `double` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `Blackwell sm_120` (W4) | `single` | `50,000` | `+2179.63, +2148.67, +2092.10` | `2,148.67` | `606.9` | `18.39×` |
| `Blackwell sm_120` (W4) | **`mixed`** | `50,000` | `+4.78, +26.32, +17.01` | **`17.01`** | **`536.5`** | **`16.25×`** |
| `Blackwell sm_120` (W4) | `double` | `50,000` | `-28.07, +48.30, -11.98` | `28.07` | `33.0` | `1.00×` |
| `Turing T4 sm_75` (W15) | `single` | `50,000` | `+2181.51, +2166.30, +2022.81` | `2,166.30` | `186.7` | `25.23×` |
| `Turing T4 sm_75` (W15) | **`mixed`** | `50,000` | `+51.51, -12.63, +24.98` | **`24.98`** | **`170.6`** | **`23.05×`** |
| `Turing T4 sm_75` (W15) | `double` | `10,000` | `-54.31, +114.56, -34.40` | `54.31` | `7.4` | `1.00×` |

The `+2,150 kJ/mol/ns` `single`-precision NVE drift and the `mixed`-precision Regime I safe acceleration (`88–91%` of `single` speed, `16.3–23.1×` over `double`) transfer cleanly across generations.

**`GPU4PySCF 1.9.4` (B3LYP/6-31G* DF4 + 24 isolated non-blocking CuPy stream trials):**

- **Stream-safety reproduction (`Fluorouracil A/B`, `Aspirin A/B` × 6 modes = 24 fresh processes)**:
  - `default` (`4/4` converged, `max |Δgrad| = 3.105e-6 Eh/bohr`) & `blocking_launch` (`4/4` converged, `3.105e-6 Eh/bohr`) match Blackwell cleanly.
  - `nonblocking` (`4/4` `rc=0, conv=False`) & `sync` (`4/4` `rc=0, conv=False`) silently fail to converge even with call-boundary fences, reproducing W6 identically.
  - `gradient_first` (converged default-stream SCF → first gradient on non-blocking stream): **`Fluorouracil A/B` silently return `1,753.86` and `1,761.45 Eh/bohr` corrupted gradients (`rc=0, conv=True, exc=None`)**, while `Aspirin A/B` raise `RuntimeError: PBCint1e_ipkin failed`. The P4 stream-coupling hazard is fully architecture-independent.
- **FP64 DF4 Throughput (`10/10` B3LYP/6-31G* pairs)**: `T4` achieves exact `|ΔGap| <= 4.78e-8 kcal/mol` on the 3 locally benchmarked CPU pairs (`11.77–12.82×` vs 2-vCPU Xeon), runs `2.34–4.03×` slower than `Blackwell RTX PRO 5000`, and sits near parity (`0.94–1.53×`) with a 12-thread EPYC CPU (highlighting why native high-rate FP64 accelerators such as `A100`/`H100` remain critical targets for Phase 2 QM scaling).

---

## 3. W15-D · Regime I Safe-Acceleration Portability Matrix (Phase 1)

| Safe Recipe (Regime I) | Blackwell (`sm_120`) Base | Turing `T4` (`sm_75`) Verified Parity | Status |
| :--- | :--- | :--- | :---: |
| `MACE-OFF23` + true FP64-`E0` readout | `0/48` breaches (`max 0.0090 kcal/mol`) | `0/48` breaches (`max 0.00944 kcal/mol`) | **Ported** |
| `MACE-OMOL-0` + true FP64-`E0` readout | `0/48` breaches (`max 0.0053 kcal/mol`) | `0/36` breaches (`max 0.000905 kcal/mol`; `fp32_default` `0.0` bit-match) | **Ported** (15 GB caps `fp32` at ~1,010–1,610 atoms) |
| `AIMNet2 0.2.6` native `FP32` | `0/48` breaches | `0/48` breaches (`max 0.00658 kcal/mol`) | **Ported** |
| `PyTorch Inductor` dual-slot guard (`torch 2.11`) | `0/20` (`mask=xmask`) vs `8/20` single | `0/20` (`mask=xmask`) vs `8/20` single; fixed natively in `torch 2.14.1` | **Ported + Version-Scoped** |
| `OpenMM 8.4` `mixed` precision (`1UBQ`) | `16.25×` vs `double`, `+17.01 kJ/mol/ns` | `23.05×` vs `double`, `+24.98 kJ/mol/ns` | **Ported** |
| `GPU4PySCF 1.9.4` default-stream FP64 DF4 | `0` corruptions, `10.26×` vs 32-core CPU | `0` corruptions, `<=4.78e-8 kcal/mol` gap, `11.77–12.82×` vs 2-vCPU Xeon | **Ported** (`nonblocking` fails on both) |
| `Boltz-2 2.2.1` `FP32` exact graph | Base reference (`15` complexes) | `0/15` Top-1 flips, `0/45` collapses, `med LRMSD 0.0001 Å` | **Ported** |

## 4. Honest Limitations & Phase 2 Drop-in Plan

1. **No `L4`/`A100`/`H100` data in Phase 1**: Cloud capacity errors (`503 Service Unavailable`) blocked Ada, Ampere, and Hopper runs. Neither native `FP8` cross-GPU tail-collapse equivalence nor `sm_80+` `cuEquivariance` `L=100->101` checks are claimed in Phase 1.
2. **Modest `1UBQ` `double` duration on T4**: `10,000` steps (`10 ps`) per replicate were collected for `T4 double` (`7.4 ns/day`, ~`117 s`/rep) versus `50,000` steps on `Blackwell`, so `double` slope variance is naturally wider while throughput (`ns/day`) is exact.
3. **Host CPU mismatch on QM benchmark**: Local Colab Xeon provided `2` vCPUs (vs `12`/`32` threads in W6), so both local `2`-vCPU and matched W6 `12`-thread EPYC ratios are reported explicitly.
4. **Zero-friction Phase 2 replay**: Running `evidence/codex_w15/replay/*.py` with `--arch l4_sm89` / `a100_sm80` / `h100_sm90` appends directly into `analyze_w15_local.py` without schema changes.
