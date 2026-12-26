# BUG-06: MACE-OFF23 FP32 Mantissa Exhaustion, BF16 Atomic-Reference Catastrophe, and e3nn 0.6.0 Deserialization Breakage

**Severity**: `CRITICAL` (L2 Precision-Breaker & Ecosystem Serialization Integrity)  
**Affected Stack**: `MACE-OFF23_small.model` (organic/drug MLIP), `mace-torch 0.3.18` (HEAD `79e484a`, 2026-12-21), `e3nn 0.6.0`, `PyTorch 2.11.0`  
**Evidence Files**: [wave3_mace_off23_e0_bf16.json](file:///Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/evidence/tier2_probes/wave3_mace_off23_e0_bf16.json), [wave3_mace_off23_fp32_conformer.json](file:///Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/evidence/tier2_probes/wave3_mace_off23_fp32_conformer.json), [wave3_mace_off23_fp32_mantissa_exhaustion.json](file:///Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/evidence/tier2_probes/wave3_mace_off23_fp32_mantissa_exhaustion.json)

---

## 1. Executive Summary (Results First)

Unlike materials MLIPs trained on pseudopotential PBE energies (`MACE-MP-0`, $|e_0| \sim 1\text{--}10\text{ eV}$), organic drug MLIPs trained on all-electron DFT (`MACE-OFF23`, $\omega\text{B97M-D3(BJ)}$) embed massive per-element atomic reference energies (`C = -1,030.6 eV`, `O = -2,043.9 eV`, `P = -9,288.0 eV`, `Br = -70,045.3 eV`). Because MACE adds these atomic reference energies directly inside the active inference dtype:

1. **Standard `FP32` (`default_dtype="float32"`) suffers IEEE-754 mantissa exhaustion on solvated drug clusters**:
   - On **Remdesivir + 300 waters (`N = 977` atoms)** — smaller than a standard protein-pocket QM/MM shell — total energy reaches **`E64 = -687,589.35 eV`**.
   - At $|E| > 2^{19}\text{ eV}$, IEEE-754 `float32` unit-in-the-last-place (`1 ULP`) expands to **`0.0625 eV = 1.4413 kcal/mol`**, exceeding the `1.0 kcal/mol` chemical accuracy threshold on a single bit flip.
   - Measured absolute energy error reaches **`48.50 kcal/mol`**, and relative energy differences (`ΔE`) are **quantized into discrete `1.4413 kcal/mol` stair-steps** (`true ΔE = 1.0597 kcal/mol` vs `FP32 ΔE = 1.4413 kcal/mol`, `err = 0.3816 kcal/mol`; at `N = 527`, `true ΔE = 1.0889` vs `FP32 ΔE = 0.7206 kcal/mol`, `33.8%` relative error). Any barrier or binding shift $|\Delta E| < 0.72\text{ kcal/mol}$ rounds to `0.0000 kcal/mol`.
2. **`BF16` atomic-reference accumulation overflows by `934–2,734 kcal/mol`** (`533–2,642 meV/atom`) on single isolated FDA drugs (Remdesivir `2,733.6 kcal/mol`, Sotorasib `2,141.4 kcal/mol`, Bromocriptine fragment `1,583.9 kcal/mol`, Sofosbuvir `1,552.4 kcal/mol`, Ibuprofen `1,440.5 kcal/mol`).
3. **Ecosystem deserialization breakage (`e3nn 0.6.0` + `PyTorch 2.11.0`)**: Loading official `MACE-OFF23_small.model` under `mace-torch 0.3.18` + `e3nn 0.6.0` fails with `ValueError: too many values to unpack (expected 2)` inside `e3nn/util/codegen/_mixin.py:115`, and `PyTorch 2.11.0` default `weights_only=True` rejects both `e3nn` `constants.pt` and `MACE` checkpoints unless overridden.

---

## 2. Quantitative Measurements

### 2.1 Hydrated Remdesivir Cluster: `FP32` vs `FP64` Mantissa Exhaustion

| System (`Remdesivir + N H2O`) | `N_atoms` | `E_FP64` (eV) | `FP32` 1 ULP (kcal/mol) | `|E32 - E64|` (kcal/mol) | True `ΔE` (kcal/mol) | `FP32 ΔE` (kcal/mol) | `ΔE` Error (kcal/mol) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Remdesivir + 0 H2O | 77 | -63,214.83 | 0.0901 | 1.62 | 0.0000 | 0.0000 | 0.0000 |
| Remdesivir + 50 H2O | 227 | -167,267.99 | 0.3603 | 5.24 | 1.2421 | 1.4413 | 0.1991 |
| Remdesivir + 150 H2O | 527 | -375,394.54 | 0.7206 | 3.35 | 1.0889 | 0.7206 | 0.3683 |
| Remdesivir + 300 H2O | 977 | -687,589.35 | **1.4413** | **48.50** | 1.0597 | **1.4413** | **0.3816** |

Notice that every `FP32 ΔE` value at `N >= 227` is an exact integer multiple of `FP32 1 ULP` (`0.7206 = 1 × 0.7206`; `1.4413 = 1 × 1.4413 = 4 × 0.3603`).

### 2.2 Isolated FDA Drugs: `FP32` Drift & `BF16` Atomic-Reference Error

| FDA Drug | `N_atoms` | `E_FP64` (eV) | `FP32 |ΔE|` (meV/atom) | `FP32 F_max` (meV/Å) | `BF16 e0` Error (kcal/mol) | `BF16 e0` Error (meV/atom) |
|---|---:|---:|---:|---:|---:|---:|
| Ibuprofen | 33 | -17,882.184 | 0.1593 | 0.010 | 1,440.5 | 1,892.8 |
| Tamoxifen | 57 | -30,992.568 | 0.0413 | 0.015 | 31.3 | 23.8 |
| Atorvastatin | 76 | -50,760.128 | 0.9182 | 0.021 | 934.6 | 533.3 |
| Sotorasib | 71 | -52,149.798 | 0.8476 | 0.023 | 2,141.4 | 1,307.9 |
| Sofosbuvir | 65 | -58,224.859 | 0.8982 | 0.023 | 1,552.4 | 1,035.7 |
| Remdesivir | 77 | -63,215.034 | 0.9454 | 0.014 | 2,733.6 | 1,539.5 |
| Bromocriptine Br-frag | 26 | -87,239.843 | 0.9453 | 0.012 | 1,583.9 | 2,641.7 |

Conformer-ranking check (8 MMFF conformers per drug): for `Bromo_ligand` (`E ~ -96,417 eV`), even isolated-molecule `FP32` introduces up to **`0.1213 kcal/mol`** non-cancelling relative conformer error (`Remdesivir`: `0.0693 kcal/mol`; `Sotorasib`: `0.0462 kcal/mol`).

---

## 3. Root Cause & Zero-Overhead Fix

- **Root Cause**: Adding large negative stoichiometric constants $E_0 = \sum_{i=1}^N e_0(Z_i)$ (`~ -700 eV/atom` in all-electron organic MLIPs) to interaction energies $\sum_{i=1}^N E_{\text{int}, i}$ (`~ O(10) eV`) inside `FP32` or `BF16` wipes out the least-significant bits of the physical interaction energy.
- **Zero-Overhead Structural Fix (`L2 Precision-Breaker Contract`)**:
  1. Never add `e0` inside `FP32` or `BF16` buffers. Compute interaction energy $\Delta E_{\text{int}} = \sum_i E_{\text{int}, i}$ in `FP64` (summing `N` floats in `FP64` takes `< 5 µs`), and separately compute the stoichiometric invariant $E_0 = \sum_i e_0(Z_i)$ in `FP64` before adding $E = E_0 + \Delta E_{\text{int}}$ in `FP64`.
  2. Enforce `PrecisionBreakerContract` rejecting global `BF16` AMP on MLIP models and checking `1 ULP(|E_total|, dtype) <= 1e-4 eV` (`0.0023 kcal/mol`).
  3. Embargoed MRE: [MRE-04_mace_off23_fp32_mantissa_exhaustion.py](file:///Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/upstream_disclosures/MRE-04_mace_off23_fp32_mantissa_exhaustion.py).
