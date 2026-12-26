# Table 15 — W15 Phase 1: Cross-Hardware Verification (`Turing T4 sm_75` × CPU × `Blackwell sm_120`)

**Companion CSVs**: `table_15a_w15_inductor_crosshw.csv`, `table_15b_w15_mlip_crosshw.csv`, `table_15c_w15_boltz2_fp32_crosshw.csv`, `table_15d_w15_openmm_and_qm_crosshw.csv`  
**Full Dossier**: [W15_cross_hardware_verification.md](../../dossiers/W15_cross_hardware_verification.md) · **Manifest**: [evidence/codex_w15/SHA256SUMS](../codex_w15/SHA256SUMS) (`38` files)  
**Phase 2 Status**: Schema ready for `L4 (sm_89)` / `A100 (sm_80)` / `H100 (sm_90)`; cloud allocation returned persistent HTTP `503 Service Unavailable` during Phase 1.

## 15A. PyTorch Inductor Modular Non-Cancellation (Architecture × Version Control)

| Arch / Run | PyTorch | Triton | Op | Slots | Block B | Non-Cancel | Mask | Max \|dGrad\| |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :---: | ---: |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 1 | 128 | 8/20 | `None` | 0 |
| `blackwell_sm120` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 1 | 128 | 8/20 | `None` | 0 |
| `t4_sm75 (T4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `index_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `index_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_reduce_` | 1 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_reduce_` | 2 | None | 0/20 | `xmask` | 0 |

## 15B. W13 48-Point MLIP Phase Boundary on Turing `T4 sm_75` (`47–2,199` Atoms)

| Model | Regime | ok/total (NF, OOM) | Med \|dE\| | Max \|dE\| | Br>1 | True FP64-E0 Max | Br64 | Max \|dE\| vs BW |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `off` | `bf16_raw` | 48/48 (0 NF, 0 OOM) | 8.32e+04 | 2.31e+07 | 48 | 512 | 47 | 5.67e+05 |
| `off` | `fp16_raw` | 0/48 (48 NF, 0 OOM) | Inf/NaN | Inf/NaN | 0 | — | — | — |
| `off` | `fp32_raw` | 48/48 (0 NF, 0 OOM) | 9.69 | 146 | 40 | 0.00944 | 0 | 28.8 |
| `off` | `fp64` | 48/48 (0 NF, 0 OOM) | 0 | 0 | 0 | 2.47e-07 | 0 | 1.07e-08 |
| `omol` | `bf16_raw` | 48/48 (0 NF, 0 OOM) | 1.69e+27 | 2.6e+30 | 30 | 2.58e+30 | 30 | 4.23e+30 |
| `omol` | `fp16_raw` | 0/48 (48 NF, 0 OOM) | Inf/NaN | Inf/NaN | 0 | — | — | — |
| `omol` | `fp32_default` | 36/48 (0 NF, 12 OOM) | 0.0723 | 0.301 | 0 | 0.000894 | 0 | 0 |
| `omol` | `fp32_raw` | 36/48 (0 NF, 12 OOM) | 3.62 | 19 | 22 | 0.000905 | 0 | 4.32 |
| `omol` | `fp64` | 30/48 (0 NF, 18 OOM) | 0 | 0 | 0 | 1.34e-09 | 0 | 0 |
| `aim` | `bf16_autocast` | 48/48 (0 NF, 0 OOM) | 39 | 306 | 48 | — | — | 50.6 |
| `aim` | `fp16_autocast` | 48/48 (0 NF, 0 OOM) | 6.68 | 41.3 | 42 | — | — | — |
| `aim` | `fp32_native` | 48/48 (0 NF, 0 OOM) | 0.000913 | 0.00658 | 0 | — | — | 0.00552 |
| `aim` | `fp64` | 48/48 (0 NF, 0 OOM) | 0 | 0 | 0 | — | — | 0.00341 |

> **Key Findings**: (1) `MACE-OFF23` and `MACE-OMOL-0` Turing-native `fp16_raw` overflow `48/48` (96/96 non-finite); (2) true un-narrowed checkpoint `FP64-E0` readout yields `0/48` (`0.00944 kcal/mol`) on OFF23 and `0/36` (`0.000905 kcal/mol`) on OMOL (reading `E0` after `default_dtype='float32'` cast leaks `0.372 kcal/mol` at `2,147` atoms); (3) `OMOL fp32_default` and `fp64` match Blackwell bit-for-bit (`max |dE| = 0.0`).

## 15C. `Boltz-2` `FP32` Cross-Hardware Stability (`T4 sm_75` vs `Blackwell sm_120`, `seed=12011`)

| Target | Res | T4 Wall (s) | Peak GB | Top (T4/BW) | Flip | Collapses | Worst dDockQ | Max vs-BW LRMSD (A) |
| :--- | ---: | ---: | ---: | :---: | :---: | :---: | ---: | ---: |
| `9HO4` | 242 | 65.2 | 3.12 | 0 / 0 | No | 0/3 | -0.0000 | 0.0002 |
| `2P49` | 247 | 66.2 | 3.17 | 2 / 2 | No | 0/3 | -0.0000 | 0.0001 |
| `7D4B` | 267 | 78.4 | 3.40 | 2 / 2 | No | 0/3 | +0.0000 | 0.0001 |
| `2PTC` | 281 | 88.8 | 3.58 | 2 / 2 | No | 0/3 | +0.0000 | 0.0001 |
| `6XGU` | 307 | 102.2 | 3.95 | 1 / 1 | No | 0/3 | +0.0000 | 0.0024 |
| `1WEJ` | 328 | 113.0 | 4.28 | 2 / 2 | No | 0/3 | -0.0000 | 0.0001 |
| `8K4Q` | 335 | 119.1 | 4.40 | 2 / 2 | No | 0/3 | -0.0000 | 0.0000 |
| `1VFB` | 352 | 130.4 | 4.71 | 2 / 2 | No | 0/3 | -0.0000 | 0.0001 |
| `8RP8` | 353 | 131.6 | 4.73 | 1 / 1 | No | 0/3 | -0.0000 | 0.0002 |
| `7EOW` | 369 | 142.7 | 5.04 | 0 / 0 | No | 0/3 | -0.0000 | 0.0006 |
| `1A22` | 429 | 191.1 | 4.75 | 2 / 2 | No | 0/3 | -0.0000 | 0.0004 |
| `1AHW` | 443 | 202.5 | 4.92 | 1 / 1 | No | 0/3 | -0.0028 | 1.0777 |
| `1IRA` | 471 | 231.1 | 5.29 | 1 / 1 | No | 0/3 | -0.0000 | 0.0100 |
| `9GOX` | 492 | 252.8 | 5.58 | 1 / 1 | No | 0/3 | -0.0000 | 0.0007 |
| `8CR8` | 521 | 286.8 | 6.00 | 1 / 1 | No | 0/3 | -0.0000 | 0.0001 |

> **Summary**: `15/15` targets completed with `0` OOMs; **`0/15` Top-1 flips**, **`0/45` collapses**, `vs_Blackwell DockQ` median `1.000000` (min `0.994065`), `vs_Blackwell LRMSD` median `0.0001 A` (max `1.0777 A` on `1AHW/2`).

## 15D. `OpenMM 8.4.0.post2` (`1UBQ`) & `GPU4PySCF 1.9.4` Stream Safety Parity

### OpenMM `1UBQ` (Byte-Identical W4 System XML & Starting States)

| Arch | Precision | Steps/rep | Signed Slopes (kJ/mol/ns) | Med \|Slope\| | Med ns/day |
| :--- | :--- | ---: | :--- | ---: | ---: |
| `blackwell_sm120` | `double` | 50,000 | `-28.07,+48.30,-11.98` | 28.07 | 33.0 |
| `blackwell_sm120` | `mixed` | 50,000 | `+4.78,+26.32,+17.01` | 17.01 | 536.5 |
| `blackwell_sm120` | `single` | 50,000 | `+2179.63,+2148.67,+2092.10` | 2,148.67 | 606.9 |
| `t4_sm75` | `single` | 50,000 | `+2181.51,+2166.30,+2022.81` | 2,166.30 | 186.7 |
| `t4_sm75` | `mixed` | 50,000 | `+51.51,-12.63,+24.98` | 24.98 | 170.6 |
| `t4_sm75` | `double` | 10,000 | `-54.31,+114.56,-34.40` | 54.31 | 7.4 |

### `GPU4PySCF 1.9.4` Isolated Non-Blocking CuPy Stream Tests (`B3LYP/6-31G*` DF4)

| Arch | Stream Mode | n | rc=0 (no exc) | SCF Conv | SCF Non-Conv (rc=0) | Silent Bad Grad (rc=0) | Exc | Max \|dGrad\| (Eh/bohr) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `blackwell_sm120` | `default` | 26 | 26 | 26 | 0 | 0 | 0 | 5.254e-06 |
| `blackwell_sm120` | `nonblocking` | 26 | 14 | 0 | 14 | 0 | 12 | — |
| `blackwell_sm120` | `sync` | 26 | 15 | 0 | 15 | 0 | 11 | — |
| `blackwell_sm120` | `blocking_launch` | 26 | 26 | 26 | 0 | 0 | 0 | 5.254e-06 |
| `blackwell_sm120` | `gradient` | 26 | 20 | 26 | 0 | 0 | 6 | 5.254e-06 |
| `blackwell_sm120` | `gradient_first` | 26 | 2 | 26 | 0 | 2 | 24 | 8.184e+04 |
| `t4_sm75` | `default` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `t4_sm75` | `nonblocking` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `t4_sm75` | `sync` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `t4_sm75` | `blocking_launch` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `t4_sm75` | `gradient` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `t4_sm75` | `gradient_first` | 4 | 2 | 2 | 0 | 2 | 2 | 1.761e+03 |
