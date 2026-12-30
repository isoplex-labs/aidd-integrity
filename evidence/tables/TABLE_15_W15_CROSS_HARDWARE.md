# Table 15 — W15 Phase 1+2: Multi-Architecture Cross-Hardware Verification (`T4 sm_75` × `A100 sm_80` × `L4 sm_89` × CPU × `Blackwell sm_120`)

**Companion CSVs**: `table_15a_w15_inductor_crosshw.csv`, `table_15b_w15_mlip_crosshw.csv`, `table_15c_w15_boltz2_fp32_crosshw.csv`, `table_15d_w15_openmm_and_qm_crosshw.csv`, `table_15e_w15_boltz2_crossgpu_and_fp8.csv`, `table_15f_w15_cueq_and_qm_df4.csv`  
**Full Dossier**: [W15_cross_hardware_verification.md](../../dossiers/W15_cross_hardware_verification.md) · **Manifest**: [evidence/codex_w15/SHA256SUMS](../codex_w15/SHA256SUMS) (`299` files)  
**Scope**: `Turing T4 (sm_75)`, `Ampere A100-SXM4-40GB (sm_80, 1:2 FP64)`, `Ada L4 (sm_89, native FP8)`, and frozen `Blackwell RTX PRO 5000 (sm_120)`. Three single Public API checks for `Hopper H100 (sm_90)` returned `generic::resource_exhausted`.

## 15A. PyTorch Inductor Modular Non-Cancellation (Version-Specific Compiler Defect)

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
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `index_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `t4_sm75 (T4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_reduce_` | 1 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 1 | 256 | 13/20 | `None` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 1 | 256 | 13/20 | `None` | 0 |
| `a100_sm80 (a100_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 2 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `index_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `a100_sm80 (a100_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_reduce_` | 1 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 1 | 128 | 8/20 | `None` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 1 | 256 | 13/20 | `None` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `index_add_` | 2 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 1 | 128 | 8/20 | `None` | 0 |
| `l4_sm89 (l4_torch2.11.0+cu128)` | `2.11.0+cu128` | `3.6.0` | `scatter_reduce_` | 2 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `index_add_` | 1 | None | 0/20 | `xmask` | 0 |
| `l4_sm89 (l4_torch2.14.1+cu130_triton3.8)` | `2.14.1+cu130` | `3.8.0` | `scatter_reduce_` | 1 | None | 0/20 | `xmask` | 0 |

> **Calibrated note**: In `torch 2.11.0+cu128 / triton 3.6.0`, the autotuned `(scatter_add_, index_add_, scatter_reduce_)` block-width tuple shifts across GPUs (`T4`/`Blackwell` `(128,128,128)`, `L4` `(128,256,128)`, `A100` `(128,256,256)`), matching modulo-`XBLOCK` counts on every op. Dual-slot (`slots=2`) and newer `torch 2.14.1+cu130 / triton 3.8.0` both restore `mask=xmask` (`0/20`, full rows in `table_15a_w15_inductor_crosshw.csv`).

## 15B. W13 48-Point MLIP Ladder (`47–2,199` Atoms, `T4` / `A100` / `L4`)

| Arch | Model | Regime | Scored/Total (NF, OOM; Ref) | Med \|dE\| | Max \|dE\| (Worst Geom, N) | Br>1 | True FP64-E0 Max | Br64 | Max \|dE\| vs BW |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `t4_sm75` | `off` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local) | 8.32e+04 | 2.31e+07 (`Paclitaxel-695`, 2,198) | 48/48 | 512 | 47 | 5.67e+05 |
| `t4_sm75` | `off` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `t4_sm75` | `off` | `fp32_raw` | 48/48 (0 NF, 0 OOM; local) | 9.69 | 146.5 (`Paclitaxel-695`, 2,198) | 40/48 | 0.00944 | 0 | 28.8 |
| `t4_sm75` | `off` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | 2.47e-07 | 0 | 1.07e-08 |
| `t4_sm75` | `omol` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local+BW*) | 2.29e+28 | 2.238e+31 (`Finasteride-301`, 966) | 48/48 | 2.23e+31 | 48 | 4.23e+30 |
| `t4_sm75` | `omol` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `t4_sm75` | `omol` | `fp32_default` | 36/48 (0 NF, 12 OOM; local+BW*) | 0.0747 | 0.5766 (`Paclitaxel-299`, 1,010) | 0/36 | 0.0021 | 0 | 0 |
| `t4_sm75` | `omol` | `fp32_raw` | 36/48 (0 NF, 12 OOM; local+BW*) | 8.97 | 59.12 (`Venetoclax-299`, 1,008) | 28/36 | 0.00207 | 0 | 4.32 |
| `t4_sm75` | `omol` | `fp64` | 30/48 (0 NF, 18 OOM; local) | 0 | 0 | 0/30 | 1.34e-09 | 0 | 0 |
| `t4_sm75` | `aim` | `bf16_autocast` | 48/48 (0 NF, 0 OOM; local) | 39 | 305.5 (`Lopinavir-700`, 2,194) | 48/48 | — | — | 50.6 |
| `t4_sm75` | `aim` | `fp16_autocast` | 48/48 (0 NF, 0 OOM; local) | 6.68 | 41.3 (`Finasteride-700`, 2,163) | 42/48 | — | — | — |
| `t4_sm75` | `aim` | `fp32_native` | 48/48 (0 NF, 0 OOM; local) | 0.000913 | 0.00658 (`Venetoclax-696`, 2,199) | 0/48 | — | — | 0.00552 |
| `t4_sm75` | `aim` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | — | — | 0.00341 |
| `a100_sm80` | `off` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local) | 8.32e+04 | 2.31e+07 (`Paclitaxel-695`, 2,198) | 48/48 | 509 | 48 | 5.67e+05 |
| `a100_sm80` | `off` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `a100_sm80` | `off` | `fp32_raw` | 48/48 (0 NF, 0 OOM; local) | 9.69 | 143.2 (`Venetoclax-696`, 2,199) | 39/48 | 0.0087 | 0 | 25.9 |
| `a100_sm80` | `off` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | 2.47e-07 | 0 | 1.07e-08 |
| `a100_sm80` | `omol` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local+BW*) | 2.47e+28 | 2.227e+31 (`Rivaroxaban-499`, 1,544) | 48/48 | 2.25e+31 | 48 | 8.16e+30 |
| `a100_sm80` | `omol` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `a100_sm80` | `omol` | `fp32_default` | 48/48 (0 NF, 0 OOM; local+BW*) | 0.0891 | 1.115 (`Venetoclax-499`, 1,608) | 2/48 | 0.005 | 0 | 0 |
| `a100_sm80` | `omol` | `fp32_raw` | 48/48 (0 NF, 0 OOM; local+BW*) | 10.2 | 142.2 (`Finasteride-501`, 1,566) | 40/48 | 0.00499 | 0 | 4.32 |
| `a100_sm80` | `omol` | `fp64` | 40/48 (0 NF, 8 OOM; local) | 0 | 0 | 0/40 | 5.37e-09 | 0 | 0 |
| `a100_sm80` | `aim` | `bf16_autocast` | 48/48 (0 NF, 0 OOM; local) | 39.8 | 319.7 (`Lopinavir-700`, 2,194) | 48/48 | — | — | 31.3 |
| `a100_sm80` | `aim` | `fp16_autocast` | 48/48 (0 NF, 0 OOM; local) | 6.51 | 44.16 (`Finasteride-700`, 2,163) | 41/48 | — | — | — |
| `a100_sm80` | `aim` | `fp32_native` | 48/48 (0 NF, 0 OOM; local) | 0.000514 | 0.009249 (`Venetoclax-696`, 2,199) | 0/48 | — | — | 0.00678 |
| `a100_sm80` | `aim` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | — | — | 0.002 |
| `l4_sm89` | `off` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local) | 8.34e+04 | 2.314e+07 (`Venetoclax-696`, 2,199) | 48/48 | 522 | 47 | 5.67e+05 |
| `l4_sm89` | `off` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `l4_sm89` | `off` | `fp32_raw` | 48/48 (0 NF, 0 OOM; local) | 10 | 134.6 (`Venetoclax-696`, 2,199) | 37/48 | 0.00919 | 0 | 8.65 |
| `l4_sm89` | `off` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | 2.47e-07 | 0 | 1.07e-08 |
| `l4_sm89` | `omol` | `bf16_raw` | 48/48 (0 NF, 0 OOM; local+BW*) | 2.04e+28 | 2.638e+31 (`Finasteride-301`, 966) | 48/48 | 2.65e+31 | 48 | 8.22e+30 |
| `l4_sm89` | `omol` | `fp16_raw` | 0/48 (48 NF, 0 OOM; —) | Inf/NaN | Inf/NaN | 0/0 | — | — | — |
| `l4_sm89` | `omol` | `fp32_default` | 41/48 (0 NF, 7 OOM; local+BW*) | 0.0787 | 1.115 (`Venetoclax-499`, 1,608) | 2/41 | 0.00339 | 0 | 0 |
| `l4_sm89` | `omol` | `fp32_raw` | 42/48 (0 NF, 6 OOM; local+BW*) | 9.28 | 145.1 (`Finasteride-501`, 1,566) | 35/42 | 0.00342 | 0 | 5.77 |
| `l4_sm89` | `omol` | `fp64` | 35/48 (0 NF, 13 OOM; local) | 0 | 0 | 0/35 | 1.34e-09 | 0 | 0 |
| `l4_sm89` | `aim` | `bf16_autocast` | 48/48 (0 NF, 0 OOM; local) | 39.7 | 291.9 (`Finasteride-700`, 2,163) | 48/48 | — | — | 27.5 |
| `l4_sm89` | `aim` | `fp16_autocast` | 48/48 (0 NF, 0 OOM; local) | 6.47 | 38.86 (`Rivaroxaban-700`, 2,147) | 41/48 | — | — | — |
| `l4_sm89` | `aim` | `fp32_native` | 48/48 (0 NF, 0 OOM; local) | 0.000884 | 0.006791 (`Finasteride-501`, 1,566) | 0/48 | — | — | 0.00398 |
| `l4_sm89` | `aim` | `fp64` | 48/48 (0 NF, 0 OOM; local) | 0 | 0 | 0/48 | — | — | 0.00271 |

> **Key Findings**: Every finite evaluated geometry is scored (`n_scored == n_ok_finite`; zero OOM drops). `local+BW*` uses the exact matched Blackwell W13 `fp64` reference whenever local `OMOL fp64` OOMs (`8` A100, `13` L4, `18` T4; verified `0.0 kcal/mol` exact agreement across all overlapping `30/30` T4, `40/40` A100, `35/35` L4 points). `fp16_raw` is `48/48` non-finite on both `MACE-OFF23` and `MACE-OMOL-0` across all 3 remote GPUs (`288/288`). `OMOL fp32_default` matches Blackwell bit-for-bit (`0.0`) on all 3 GPUs: `A100 40 GB` fits all `48/48` geometries and reproduces W13 identically with **`2/48` breaches** (`Venetoclax-499`, `1,608` atoms, `1.115 kcal/mol`; `Lopinavir-499`, `1,591` atoms, `1.074 kcal/mol`), and `L4` (`41/48` fit) hits **`2/41` breaches** (`Venetoclax-499`, `Lopinavir-499`). True un-narrowed checkpoint `FP64-E0` readout clears **all** breaches on every tested GPU (`0/48` `OFF23` max `0.00870–0.00944`; `0/48` `A100` `OMOL` max `0.00500`, `0/41` `L4` `OMOL` max `0.00339`, `0/36` `T4` `OMOL` max `0.00210`; `0/48` `AIMNet2` native `FP32` max `0.00658–0.00925 kcal/mol`).

## 15C. `Boltz-2 2.2.1` Same-Mode Cross-GPU Comparison vs Frozen `Blackwell sm_120` (W11)

| Arch | Mode | Seed | n (tgt/smp) | Top-1 Flips | Med vs-BW DockQ (min) | Med vs-BW LRMSD (max, A) | dDockQ Range | Med Wall (s) |
| :--- | :---: | :---: | :---: | :---: | ---: | ---: | :---: | ---: |
| `a100_sm80` | `bf16` | 12011 | 15/45 | 6/15 | 0.9893 (0.0791) | 0.2346 (20.488) | [-0.0338, +0.0402] | 20.3 |
| `a100_sm80` | `bf16` | 12012 | 15/45 | 2/15 | 0.9930 (0.0050) | 0.1824 (78.336) | [-0.0231, +0.5282] | 20.2 |
| `a100_sm80` | `fp32` | 12011 | 15/45 | 0/15 | 1.0000 (0.8190) | 0.0001 (7.902) | [-0.0287, +0.0000] | 24.5 |
| `a100_sm80` | `fp32` | 12012 | 15/45 | 0/15 | 1.0000 (0.9951) | 0.0001 (0.037) | [-0.0002, +0.0000] | 24.3 |
| `a100_sm80` | `medium` | 12011 | 15/45 | 9/15 | 0.9815 (0.0237) | 0.2939 (43.465) | [-0.7611, +0.0406] | 16.1 |
| `a100_sm80` | `medium` | 12012 | 15/45 | 4/15 | 0.9822 (0.0155) | 0.1919 (42.671) | [-0.0080, +0.0583] | 15.9 |
| `l4_sm89` | `bf16` | 12011 | 15/45 | 5/15 | 0.9936 (0.2196) | 0.1829 (12.313) | [-0.0453, +0.0505] | 50.2 |
| `l4_sm89` | `bf16` | 12012 | 15/45 | 1/15 | 0.9927 (0.1198) | 0.1450 (17.401) | [-0.0236, +0.0671] | 50.3 |
| `l4_sm89` | `fp32` | 12011 | 15/45 | 0/15 | 1.0000 (0.9957) | 0.0001 (0.187) | [-0.0007, +0.0000] | 64.6 |
| `l4_sm89` | `fp32` | 12012 | 15/45 | 0/15 | 1.0000 (0.9999) | 0.0001 (0.012) | [-0.0001, +0.0000] | 64.7 |
| `l4_sm89` | `fp8` | 12011 | 15/45 | 10/15 | 0.7979 (0.0099) | 2.0569 (55.339) | [-0.3813, +0.0334] | 52.9 |
| `l4_sm89` | `fp8` | 12012 | 15/45 | 9/15 | 0.7590 (0.0122) | 1.9866 (50.507) | [-0.5581, +0.8168] | 53.2 |
| `l4_sm89` | `medium` | 12011 | 15/45 | 4/15 | 0.9844 (0.0200) | 0.2643 (57.580) | [-0.0115, +0.1021] | 37.8 |
| `l4_sm89` | `medium` | 12012 | 15/45 | 3/15 | 0.9828 (0.0151) | 0.2606 (43.734) | [-0.0340, +0.0692] | 37.8 |
| `t4_sm75` | `fp32` | 12011 | 15/45 | 0/15 | 1.0000 (0.9941) | 0.0001 (1.078) | [-0.0028, +0.0000] | 130.4 |

> **Parity note**: `atom_keys_sha256` matches W11 `100%` byte-for-byte across all `255` target runs (`765` samples, `0` OOMs); `feature_sha256` matches `90/90` identically between `A100` and `L4` (differing from W11's stored digest solely due to serializer format). `FP32` gives **`0/75` Top-1 flips** across all 4 GPUs (one `A100 12011` sample drifts `7.902 A`, `dDockQ=-0.0287`), whereas native `FP8` (`L4` vs `Blackwell`) flips `10/15` (`12011`) and `9/15` (`12012`) Top-1 rankings.

## 15E. Within-Architecture Precision Collapses (`L4`/`A100` vs Own `FP32`, Compared to `Blackwell` W11)

| Arch | Mode | Seed | Top-1 Flips (vs FP32) | Collapses (Arch) | Collapses (BW) | Shared / Arch-only / BW-only | Med vs-FP32 DockQ (min) | Min dDockQ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | ---: | ---: |
| `a100_sm80` | `bf16` | 12011 | 6/15 | 1/45 | 2/45 | 1 / 0 / 1 | 0.9847 (0.0516) | -0.4601 |
| `a100_sm80` | `bf16` | 12012 | 2/15 | 0/45 | 1/45 | 0 / 0 / 1 | 0.9919 (0.0315) | -0.0863 |
| `a100_sm80` | `medium` | 12011 | 5/15 | 2/45 | 1/45 | 1 / 1 / 0 | 0.9957 (0.0226) | -0.7792 |
| `a100_sm80` | `medium` | 12012 | 3/15 | 1/45 | 2/45 | 1 / 0 / 1 | 0.9941 (0.0054) | -0.5527 |
| `l4_sm89` | `bf16` | 12011 | 7/15 | 1/45 | 2/45 | 1 / 0 / 1 | 0.9931 (0.0516) | -0.4884 |
| `l4_sm89` | `bf16` | 12012 | 1/15 | 1/45 | 1/45 | 1 / 0 / 0 | 0.9922 (0.0053) | -0.5528 |
| `l4_sm89` | `fp8` | 12011 | 6/15 | 3/45 | 3/45 | 3 / 0 / 0 | 0.8050 (0.0121) | -0.7931 |
| `l4_sm89` | `fp8` | 12012 | 8/15 | 2/45 | 2/45 | 1 / 1 / 1 | 0.7817 (0.0124) | -0.6775 |
| `l4_sm89` | `medium` | 12011 | 3/15 | 2/45 | 1/45 | 1 / 1 / 0 | 0.9944 (0.0281) | -0.4885 |
| `l4_sm89` | `medium` | 12012 | 3/15 | 2/45 | 2/45 | 1 / 1 / 1 | 0.9884 (0.0055) | -0.5526 |

### Native `FP8` Tail-Collapse Overlap (`L4 sm_89` vs `Blackwell sm_120`)

| Arch | Seed | Target/Sample | Arch DockQ (FP32 -> FP8, d) | Arch Kept | Arch Col | BW dDockQ | BW Col |
| :--- | :---: | :--- | :--- | :---: | :---: | ---: | :---: |
| `l4_sm89` | 12011 | `1AHW/1` | 0.807 → 0.014 (-0.793) | `64/73` → `0/73` | Yes | -0.794 | Yes |
| `l4_sm89` | 12011 | `1AHW/2` | 0.544 → 0.023 (-0.521) | `64/73` → `2/73` | Yes | -0.530 | Yes |
| `l4_sm89` | 12011 | `1VFB/1` | 0.057 → 0.092 (+0.035) | `2/47` → `0/47` | Yes | +0.035 | Yes |
| `l4_sm89` | 12012 | `1IRA/0` | 0.040 → 0.027 (-0.013) | `2/112` → `1/112` | No | -0.007 | Yes |
| `l4_sm89` | 12012 | `1WEJ/2` | 0.864 → 0.186 (-0.677) | `39/43` → `4/43` | Yes | -0.119 | No |
| `l4_sm89` | 12012 | `9GOX/0` | 0.048 → 0.018 (-0.030) | `3/44` → `0/44` | Yes | -0.028 | Yes |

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
| `a100_sm80` | `single` | 50,000 | `+2106.36,+2130.98,+2163.64` | 2,130.98 | 399.0 |
| `a100_sm80` | `mixed` | 50,000 | `+24.68,-0.49,-2.66` | 2.66 | 392.5 |
| `a100_sm80` | `double` | 50,000 | `-1.73,-9.42,+14.58` | 9.42 | 181.6 |
| `l4_sm89` | `single` | 50,000 | `+2106.39,+2130.97,+2163.66` | 2,130.97 | 370.2 |
| `l4_sm89` | `mixed` | 50,000 | `+24.68,-0.49,-2.66` | 2.66 | 345.4 |
| `l4_sm89` | `double` | 10,000 | `-38.65,-13.74,-30.99` | 30.99 | 14.6 |

### `GPU4PySCF 1.9.4` Isolated Non-Blocking CuPy Stream Tests (`B3LYP/6-31G*` DF4)

| Arch | Stream Mode | n | rc=0 (no exc) | SCF Conv | SCF Non-Conv (rc=0) | Silent Bad Grad (rc=0) | Exc | Max \|dGrad\| (Eh/bohr) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `blackwell_sm120` | `default` | 26 | 26 | 26 | 0 | 0 | 0 | 5.254e-06 |
| `blackwell_sm120` | `nonblocking` | 26 | 14 | 0 | 14 | 0 | 12 | — |
| `blackwell_sm120` | `sync` | 26 | 15 | 0 | 15 | 0 | 11 | — |
| `blackwell_sm120` | `blocking_launch` | 26 | 26 | 26 | 0 | 0 | 0 | 5.254e-06 |
| `blackwell_sm120` | `gradient` (NB replay) | 26 | 0 | 26 | 0 | 0 | 26 | — |
| `blackwell_sm120` | `gradient_first` | 26 | 2 | 26 | 0 | 2 | 24 | 8.184e+04 |
| `t4_sm75` | `default` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `t4_sm75` | `nonblocking` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `t4_sm75` | `sync` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `t4_sm75` | `blocking_launch` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `t4_sm75` | `gradient` (NB replay) | 4 | 2 | 4 | 0 | 2 | 2 | 3.268e+03 |
| `t4_sm75` | `gradient_first` | 4 | 2 | 2* | 0 | 2 | 2 | 1.761e+03 |
| `a100_sm80` | `default` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `a100_sm80` | `nonblocking` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `a100_sm80` | `sync` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `a100_sm80` | `blocking_launch` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `a100_sm80` | `gradient` (NB replay) | 4 | 4 | 4 | 0 | 4 | 0 | 5.831e+07 |
| `a100_sm80` | `gradient_first` | 4 | 4 | 4 | 0 | 4 | 0 | 1.060e+08 |
| `l4_sm89` | `default` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `l4_sm89` | `nonblocking` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `l4_sm89` | `sync` | 4 | 4 | 0 | 4 | 0 | 0 | — |
| `l4_sm89` | `blocking_launch` | 4 | 4 | 4 | 0 | 0 | 0 | 3.105e-06 |
| `l4_sm89` | `gradient` (NB replay) | 4 | 2 | 4 | 0 | 2 | 2 | 1.753e+05 |
| `l4_sm89` | `gradient_first` | 4 | 2 | 2* | 0 | 2 | 2 | 1.299e+06 |

> **Stream Notes**: (1) `gradient` (NB replay) runs default-stream SCF + clean default-stream first gradient (`<= 3.105e-06 Eh/bohr` on `T4/A100/L4`, `<= 5.254e-06` on `Blackwell`), then replays the gradient on a non-blocking stream; the table reports the **non-blocking replay** outcome directly (`4/4` silent `5.831e+07` on `A100`, `2/4` silent `1.753e+05` on `L4`, `2/4` silent `3.268e+03` on `T4`, vs `26/26` exceptions [`6` outer + `20` replay] on `Blackwell`). (2) `*` On `T4`/`L4` `gradient_first`, `2/4` immutable raw JSON rows (`Aspirin A/B`) threw `RuntimeError: PBCint1e_ipkin failed` inside `nuc_grad_method().kernel()` (which is gated by `if grad and mf.converged:`), where the legacy exception handler in `w15_c_gpu4pyscf.py` discarded `row` and wrote `converged=False` (`SCF_s` absent); the runner script has been fixed for future replays while preserving raw JSONs unmodified.

## 15F. `MACE-OFF23 cuEquivariance`, `cuEq L=100->101` Boundary & `GPU4PySCF` DF4 Scaling

### `MACE-OFF23` `cuEquivariance 0.14.1` vs `e3nn` (`A100` & `L4`)

| Arch | Dtype | Geometry | Atoms | e3nn (ms) | cuEq (ms) | Speedup | \|dE\| (kcal/mol) | Max \|dF\| (kcal/mol/A) | Timing Status |
| :--- | :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `a100_sm80` | `float32` | `Rivaroxaban-0` | 47 | 155.85 | 35.49 | 4.39×* | 0 | 2.474e-05 | cold JIT (1 warmup)* |
| `a100_sm80` | `float32` | `Venetoclax-40` | 231 | 112.16 | 37.48 | 2.99× | 0 | 4.605e-05 | warmed |
| `a100_sm80` | `float32` | `Finasteride-301` | 966 | 152.67 | 47.38 | 3.22× | 0 | 6.649e-05 | warmed |
| `a100_sm80` | `float32` | `Venetoclax-696` | 2199 | 70.87 | 59.58 | 1.19× | 17.3 | 5.910e-05 | warmed |
| `a100_sm80` | `float64` | `Rivaroxaban-0` | 47 | 127.27 | 36.16 | 3.52×* | 2.419e-06 | 1.350e-06 | cold JIT (1 warmup)* |
| `a100_sm80` | `float64` | `Venetoclax-40` | 231 | 29.04 | 38.39 | 0.76× | 1.017e-06 | 2.382e-06 | warmed |
| `a100_sm80` | `float64` | `Finasteride-301` | 966 | 44.42 | 48.71 | 0.91× | 2.736e-05 | 9.497e-07 | warmed |
| `a100_sm80` | `float64` | `Venetoclax-696` | 2199 | 90.26 | 59.85 | 1.51× | 6.735e-05 | 2.801e-06 | warmed |
| `l4_sm89` | `float32` | `Rivaroxaban-0` | 47 | 156.03 | 36.13 | 4.32×* | 0.5405 | 4.124e-05 | cold JIT (1 warmup)* |
| `l4_sm89` | `float32` | `Venetoclax-40` | 231 | 109.60 | 36.81 | 2.98× | 2.162 | 7.079e-05 | warmed |
| `l4_sm89` | `float32` | `Finasteride-301` | 966 | 177.69 | 44.50 | 3.99× | 1.441 | 7.766e-05 | warmed |
| `l4_sm89` | `float32` | `Venetoclax-696` | 2199 | 160.26 | 56.11 | 2.86× | 2.883 | 1.175e-04 | warmed |
| `l4_sm89` | `float64` | `Rivaroxaban-0` | 47 | 126.89 | 36.02 | 3.52×* | 2.418e-06 | 1.350e-06 | cold JIT (1 warmup)* |
| `l4_sm89` | `float64` | `Venetoclax-40` | 231 | 77.32 | 37.63 | 2.05× | 1.017e-06 | 2.382e-06 | warmed |
| `l4_sm89` | `float64` | `Finasteride-301` | 966 | 322.90 | 69.69 | 4.63× | 2.736e-05 | 9.497e-07 | warmed |
| `l4_sm89` | `float64` | `Venetoclax-696` | 2199 | 750.95 | 152.43 | 4.93× | 6.734e-05 | 2.801e-06 | warmed |

> **Warmup Quarantine Note**: `*` `Rivaroxaban-0 (47 atoms)` is flagged `cold_jit_warmup=True` (`w15_a_cueq_accel.py:74` executed only `1` warmup call before timing the first geometry, causing cold `e3nn` TorchScript JIT compilation over calls `2–3` to inflate `47`-atom `e3nn` latency to `126.9–156.0 ms`) and is **excluded** from warmed speedup summaries. Across the fully warmed `231 / 966 / 2,199`-atom rows: on `A100` (`1:2` FP64), warmed `cuEq` `float64` is `0.76×` (`231`), `0.91×` (`966`), and `1.51×` (`2,199`) (`|dE| <= 6.74e-05 kcal/mol`, `|dF| <= 2.80e-06`), while warmed `float32` is `1.19–3.22×` (`|dE| = 17.30 kcal/mol` at `2,199`); on `L4` (`1:64` FP64), warmed `cuEq` `float64` is `2.05×` (`231`), `4.63×` (`966`), and `4.93×` (`2,199`), while warmed `float32` is `2.86–3.99×` (`|dE| = 1.44–2.88 kcal/mol`).

### `cuEquivariance 0.14.1` `L=100->101` Determinism Boundary (`30` repeats, BF16)

| Arch | API Path | L | Route | Fwd vs L=100 torch | dBias Changed | dBias Repeat Max |
| :--- | :--- | ---: | :---: | ---: | :---: | ---: |
| `blackwell_sm120` | `openfold3_wrapper` | 100 | `torch` | 0 | 0/30 | — |
| `blackwell_sm120` | `openfold3_wrapper` | 101 | `cueq` | 0.03125 | 30/30 | — |
| `blackwell_sm120` | `openfold3_wrapper` | 128 | `cueq` | 0.03125 | 30/30 | — |
| `blackwell_sm120` | `openfold3_wrapper` | 256 | `cueq` | 0.03125 | 30/30 | — |
| `a100_sm80` | `cuequivariance_torch_direct` | 100 | `torch` | 0 | 0/30 | 0 |
| `a100_sm80` | `cuequivariance_torch_direct` | 100 | `cueq` | 0 | 0/30 | 0 |
| `a100_sm80` | `cuequivariance_torch_direct` | 101 | `cueq` | 0.030273 | 30/30 | 0.001953 |
| `a100_sm80` | `cuequivariance_torch_direct` | 128 | `cueq` | 0.030273 | 30/30 | 0.001953 |
| `a100_sm80` | `cuequivariance_torch_direct` | 256 | `cueq` | 0.030273 | 25/30 | 0.001953 |
| `l4_sm89` | `cuequivariance_torch_direct` | 100 | `torch` | 0 | 0/30 | 0 |
| `l4_sm89` | `cuequivariance_torch_direct` | 100 | `cueq` | 0 | 0/30 | 0 |
| `l4_sm89` | `cuequivariance_torch_direct` | 101 | `cueq` | 0.023438 | 29/30 | 0.001953 |
| `l4_sm89` | `cuequivariance_torch_direct` | 128 | `cueq` | 0.023438 | 23/30 | 0.001953 |
| `l4_sm89` | `cuequivariance_torch_direct` | 256 | `cueq` | 0.023438 | 1/30 | 9.537e-07 |

### `GPU4PySCF 1.9.4` `B3LYP/6-31G*` DF4 Throughput (10-Pair Benchmark, Common W6 12t EPYC Baseline Primary)

| Arch | Pairs | vs W6 CPU (12t EPYC, primary) | Time Ratio vs BW | vs Local Cloud vCPU (secondary) | Max \|dGap\| (kcal/mol) |
| :--- | ---: | :---: | :---: | :---: | ---: |
| `a100_sm80` | 10 | **2.59–13.52×** (med 5.60×) | 0.40–0.85× | 14.32–34.67× (10p, 12vCPU) | 2.33e-07 |
| `blackwell_sm120` | 10 | **2.19–5.44×** (med 3.62×) | 1.00× (ref) | ref (10p, 12t EPYC) | 1.80e-07 |
| `l4_sm89` | 10 | **1.46–3.02×** (med 2.19×) | 1.31–1.88× | 7.55–8.44× (3p, 12vCPU) | 6.85e-08 |
| `t4_sm75` | 10 | **0.94–1.53×** (med 1.07×) | 2.34–4.03× | 11.77–12.82× (3p, 2vCPU) | 4.78e-08 |

> **Common-Baseline Note**: Cross-architecture DF4 speedups lead with the shared bare-metal W6 `12`-thread EPYC baseline across all `10` pairs (`A100 2.59–13.52× > Blackwell 2.19–5.44× > L4 1.46–3.02× > T4 0.94–1.53×`). Local cloud host vCPU ratios are shown strictly as a secondary column because throttled cloud vCPUs are `~5.5×` slower per thread than bare-metal EPYC (which would otherwise make `L4`/`T4` appear faster than `Blackwell`).
