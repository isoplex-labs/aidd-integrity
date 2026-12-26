# Table 02 — L1 Compiler/Kernel Integrity & L2 Numerical Precision (MLIP, Attention, QM)

**Companion CSVs**: `table_02a_inductor_noncancel.csv`, `table_02b_mace_off23_hydration.csv`, `table_02c_mace_off23_nve.csv`, `table_02d_openfold3_cueq_kernels.csv`, `table_02e_gpu4pyscf_fp64.csv`

## 2A. PyTorch 2.11 Inductor Single-Slot Reduction Non-Cancellation (`w3_inductor_modular_noncancel.json`)

| Operator | Variant | Slots | Triton Block B | Non-Cancelled Pairs (of 20) | Max Abs Grad Err | Formula Match? | Triton Atomic Mask |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: | :---: |
| `scatter_add_` | single | 1 | 128 | 8/20 (40%) | 0.0 | Yes | `None` |
| `scatter_add_` | guarded2 | 2 | None | 0/20 (0%) | 0.0 | Yes | `xmask` |
| `index_add_` | single | 1 | 128 | 8/20 (40%) | 0.0 | Yes | `None` |
| `index_add_` | guarded2 | 2 | None | 0/20 (0%) | 0.0 | Yes | `xmask` |
| `scatter_reduce_` | single | 1 | 128 | 8/20 (40%) | 0.0 | Yes | `None` |
| `scatter_reduce_` | guarded2 | 2 | None | 0/20 (0%) | 0.0 | Yes | `xmask` |

- **Mathematical caveat verified on CUDA**: Dynamic compilation (`B=128`) obeys $\delta/s = -B\,\mathbf{1}\{\,p_B(h)+p_B(g)\ge B\,\}$ on all `20/20` pairs (`-128` on `8/20`), whereas static compilation (`dynamic=False`) produced mixed launch widths on `(501, 99, 600)` yielding $\Delta_{\text{phantom}} = +128$ — proving the two-term modular law requires identical launch widths across host, guest, and complex.
- **Archived MACE-MP-0 guarded compile context (`cuda_phase2_mace.csv`)**: Guarded `cuEq + compile` passes all checks (`<=0.00098 meV/atom`, `<=0.00724 meV/A`) at `1.63x` (`33` atoms) up to `9.14x` (`2,001` atoms).

## 2B. MACE-OFF23 FP32 Mantissa Exhaustion & `FP64-E0` Readout Fix Across 40 Hydrated FDA Clusters (`w3_mace_off23_fp32_exhaustion_and_fix.json`)

| Hydration Shell | n | FP32 Eager MAE (kcal/mol) | FP32 cuEq MAE (kcal/mol) | FP32 cuEq Max (kcal/mol) | Raw >1 kcal/mol | FP64-Readout MAE (kcal/mol) | FP64-Readout Max (kcal/mol) | Repaired <0.01 kcal/mol | MAE Reduction |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 H2O (n=10) | 10 | 6.1884 | 6.2155 | 14.0737 | 9/10 | 0.000143 | 0.000274 | 10/10 | 43,580x |
| 150 H2O (n=10) | 10 | 9.2925 | 8.7971 | 16.6112 | 10/10 | 0.000124 | 0.000396 | 10/10 | 71,213x |
| 300 H2O (n=10) | 10 | 8.8461 | 8.8551 | 17.2249 | 10/10 | 0.000188 | 0.000336 | 10/10 | 46,989x |
| 500 H2O (n=10) | 10 | 19.2576 | 19.6809 | 41.9442 | 10/10 | 0.000361 | 0.000763 | 10/10 | 54,521x |
| All 40 hydrated | 40 | 10.8962 | 10.8872 | 41.9442 | 39/40 | 0.000204 | 0.000763 | 40/40 | 53,396x |

## 2C. MACE-OFF23 977-Atom (`Remdesivir + 300 H2O`) 480-Step GPU NVE MD & Resident-Graph Timing

| Method | Total Energy SD (kcal/mol) | Final - Init (kcal/mol) | Fitted Slope (kcal/mol/ps) | ASE NVE ms/step | NVE Speedup vs FP64 | Resident Graph ms | Resident Speedup vs FP64 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| FP64 eager (reference) | 0.234777 | -0.093254 | -0.05387 | 125.353 | 1.00x | 115.04 | 1.00x |
| FP32 cuEq (raw) | 1.002760 | +0.437763 | -0.93597 | 21.243 | 5.90x | 12.19 | 9.43x |
| FP32 cuEq + FP64-E0 readout (repaired) | 0.234790 | -0.092267 | -0.04976 | 21.264 | 5.90x | 12.14 | 9.48x |

- **ULP Lattice Quantification**: `480/480` raw FP32 cuEq potential-energy steps were exact integer multiples of `1.44128425 kcal/mol` (`0.0625 eV`; `46` flat steps, `81` single-ULP moves) vs `0` flat steps in FP64 and repaired cuEq.
- **Near-Zero Overhead**: Repair adds `+0.098%` step wall time (paired block bootstrap 95% CI `[-0.63%, +0.82%]`; median `5.29 us/call` host reduction) while delivering `5.90x` speedup in ASE NVE and `9.48x` on resident GPU graphs.

## 2D. OpenFold3 + cuEquivariance 0.14.1 Sequence-Length Switch & BF16 `dBias` Nondeterminism (`w1_cofold_silent_traps.json`)

| Seq Length L | Observed Path | dBias Differing Repeats | Max Changed Elements | dBias Max Abs Diff | BF16 Softmax Max Abs vs FP32 |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 64 | torch | 0/30 | 0 / 16,384 | 0.000000 | 0.005598 |
| 96 | torch | 0/30 | 0 / 36,864 | 0.000000 | 0.005628 |
| 100 | torch | 0/30 | 0 / 40,000 | 0.000000 | 0.005188 |
| 104 | cueq | 30/30 | 13 / 43,264 | 0.001953 | 0.005100 |
| 128 | cueq | 30/30 | 12 / 65,536 | 0.007812 | 0.006238 |
| 192 | cueq | 30/30 | 29 / 147,456 | 0.007812 | 0.005101 |
| 256 | cueq | 30/30 | 36 / 262,144 | 0.003906 | 0.006527 |

- **Padding Control (`100 -> 101`)**: Adding 1 masked token switches OpenFold3 from `torch` to `cuEq`, creating a `0.03125` forward max abs diff on the unmasked region and flipping `dBias` from `0/30` to `30/30` differing backward passes under `torch.use_deterministic_algorithms(True)`.

## 2E. GPU4PySCF FP64 Electronic-Structure Exactness (`w3_fairchem_uma_50drugs_and_qm.json` & `qm_parity.csv`)

| Public Case | Method & Scope | Max Abs dE (Eh) | Max Grad Comp Err (Eh/bohr) | SCF Speedup | Grad Speedup | Complete Speedup |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| PubChem `156391` | Archived B3LYP/def2-SVP (3 trials) | 2.03272e-10 | 1.77133e-07 | 10.73x | 6.60x | 10.17x |
| PubChem `15725919` | Archived B3LYP/def2-SVP (3 trials) | 1.97360e-10 | 1.17598e-07 | 6.79x | 5.70x | 6.60x |
| PubChem `2244` | Archived B3LYP/def2-SVP (3 trials) | 1.45292e-10 | 5.10071e-07 | 11.15x | 7.29x | 10.60x |
| PubChem `39912` | Archived B3LYP/def2-SVP (3 trials) | 1.02091e-10 | 1.19902e-07 | 9.34x | 6.72x | 8.95x |
| Aspirin (W3 independent) | B3LYP/6-31G* DF (cold GPU, 14 SCF cycles) | 2.20552e-11 | 1.82014e-06 | — (cold) | — (cold) | — (cold) |
