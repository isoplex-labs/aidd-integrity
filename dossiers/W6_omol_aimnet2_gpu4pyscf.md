# Energy resolution, molecular metadata and SCF integrity

**Two gradients were numerically wrong despite converged energies and successful process exits.** After a default-stream GPU4PySCF solve, moving the first gradient to a nonblocking stream returned finite arrays for 2/26 inputs and raised errors for the other 24. Both returned arrays erred by more than 50,000 Eh/bohr in one component. The default-stream comparison stayed within 5.26e−6 Eh/bohr of CPU PySCF on all 26 inputs.

**MACE-OMOL-0 exceeded 1 kcal/mol on 35/40 hydrated cases with MACE 0.3.17 and 4/40 with the 0.3.18 build.** The same FP32 cuEq forward passes gave errors below 0.01 kcal/mol on all 40 cases in both builds when the final readout retained FP64. AIMNet2's native FP32 network already met that threshold on 40/40 cases.

**Input routing changed conformer selection.** With only ASE initial charges, OMOL inverted 3/38 pairs and AIMNet2 inverted 7/38. All three OMOL inversions persisted in the subset where setting the charge to zero preserves electron parity.

[Protocol, versions and replay](../evidence/codex_w6/README.md) · One NVIDIA RTX PRO 5000 72GB Blackwell · PyTorch 2.11.0+cu128 · ASE 3.30.0

## Frozen solvent subtraction

Errors below are relative to the corresponding model's FP64 calculation on identical coordinates. Each case subtracts water and isolated drug energies from the complex energy. Ten drugs × four nested water loads give 40 cases. The ten empty-shell identities and four additional hydrated brompheniramine cases are separate. These are finite-cluster energy differences.

| Network and readout | MAE, kcal/mol | Max absolute, kcal/mol | >1 | <0.01 | Max force component error, eV/Å |
|---|---:|---:|---:|---:|---:|
| OMOL 0.3.17 FP32 eager | 6.2312 | 23.2738 | 32/40 | 0/40 | 7.82e−5 |
| OMOL 0.3.17 FP32 cuEq | 6.2256 | 23.2738 | 35/40 | 0/40 | 9.03e−5 |
| OMOL 0.3.17 cuEq + FP64 readout | 0.000776 | 0.003176 | 0/40 | 40/40 | 9.03e−5 |
| OMOL 0.3.18 FP32 eager | 0.3563 | 1.8517 | 4/40 | 2/40 | 1.06e−4 |
| OMOL 0.3.18 FP32 cuEq | 0.3563 | 1.8517 | 4/40 | 2/40 | 7.84e−5 |
| OMOL 0.3.18 cuEq + FP64 readout | 0.000778 | 0.003165 | 0/40 | 40/40 | 7.84e−5 |
| AIMNet2 native | 0.000557 | 0.002553 | 0/40 | 40/40 | 7.81e−5 |
| AIMNet2 native with deliberate FP32 scalar cast | 0.4728 | 1.6566 | 9/40 | 0/40 | 7.81e−5 |
| AIMNet2 BF16 autocast | 7.2127 | 29.9663 | 31/40 | 0/40 | 1.0355 |

**Location of the loss.** All 83 [OMOL atomic references](../evidence/codex_w6/w6_mace_omol_fp32_and_charge.json) are exactly representable in FP32. At 500 waters, one FP32 ULP is 2.883 kcal/mol. In 0.3.17, none of 120 raw cuEq scalar components matched the FP32 cast of the reconstructed energy. The largest deviation was 103.67 ULP. In 0.3.18 at `79e484a`, 120/120 matched that cast, with a maximum deviation of 0.500 ULP. The newer build reduced accumulation error but still returned an FP32 scalar.

**Readout constraint.** Sum the atomic references, charge/spin embedding and scaled interaction separately in FP64. The FP64 reconstruction matched the FP64 model for all 120 terms in each build. In 0.3.17 the ASE node output omits the embedding. Reusing the OFF23 node-only shortcut exceeded 1 kcal/mol in all 28 charged cases and peaked at 2,375.98 kcal/mol for azithromycin with 500 waters. Version 0.3.18 includes the embedding in the node output. The corrected readout keeps the force calculation unchanged.

The [AIMNet2 0.2.6 records](../evidence/codex_w6/w6_aimnet2_charge_and_precision.json) show FP64 at the atomic shift, atomic sum and final energy for every native case. A second FP32 path using differentiable D3 gave a 0.000496 kcal/mol MAE against the promoted reference. BF16 output was finite throughout. The largest brompheniramine errors were 1.827 kcal/mol for 0.3.18 raw cuEq, 0.00173 after repair and 0.00291 for native AIMNet2.

## Charge and spin at fixed geometry

Each pair has two distinct ETKDGv3/MMFF94s minima. The explicit-Q calculation uses multiplicity one. A flip means the sign of B−A changed. Energy shifts across charge states measure sensitivity to the supplied electron count. They have no interpretation as equilibrium protonation energies.

| Initial charges only, new Atoms per call | Median absolute energy shift over 76 geometries, kcal/mol | Median / max absolute gap error, kcal/mol | >1 | Flips | Max force component error, eV/Å |
|---|---:|---:|---:|---:|---:|
| OMOL, both versions | 95.43 | 0.305 / 6.058 | 11/38 | 3/38 | 3.752 |
| AIMNet2 wB97M-D3 | 101.77 | 1.279 / 7.968 | 23/38 | 7/38 | 5.225 |

- Both interfaces used zero charge on 76/76 geometries with only `initial_charges` or with no charge input. Both read `atoms.info["charge"]`. The phosphenytoin gap moved from −4.378 to +1.680 kcal/mol in OMOL and from −3.488 to +4.480 in AIMNet2. Excluding reference gaps below 0.1 kcal/mol left 2/36 and 7/37 inversions, respectively.
- For 28 singly charged drugs, Q = 0 gives odd electron counts with a nominal singlet. Among the ten doubly charged drugs, both models inverted 3/10 and shifted 7/10 gaps by more than 1 kcal/mol. The panel represents specified pH 7.4 microstates without population estimates.
- OMOL 0.3.17 silently used zero for `total_charge` and one for `total_spin=3`. The 0.3.18 build rejected both mismatched spellings on 76/76 inputs each. Explicit key mapping restored Q in both builds. With Q fixed, `spin=3` changed the ordering on 11/38 pairs. Multiplicity three is an input-routing test.
- Reusing an AIMNet2ASE instance changed the fallback. All 38 second drugs with initial charges only inherited the preceding opposite-sign charge. An explicit calculation at that preceding charge reproduced the energy within 0.000012 kcal/mol. Set `atoms.info["charge"]` on every input when reusing a calculator.
- The closed-shell AIMNet2 calculator warned about constructor `mult=3` on 38/38 first calls and 0/38 after a singlet on the same underlying calculator. The NSE model accepted `info["spin"]=3` on 38/38 geometries. Summed spin charges fell within 0.000017 of two. `total_spin=3` left NSE at its singlet default.

## Energy conservation and elapsed time

[OMOL time series](../evidence/codex_w6/w6_mace_omol_nve_trace.csv) and [AIMNet2 trajectories](../evidence/codex_w6/w6_aimnet2_charge_and_precision.json) use 960 atoms, rosuvastatin anion with 300 waters, 480 steps of 0.5 fs and identical starts within each model family. SD includes frame zero. Lattice counts use changes in potential energy. One initial FP32 ULP is 1.4413 kcal/mol.

| Model and method | Total energy SD, kcal/mol | Endpoint change, kcal/mol | Integer ULP steps | Mean ms/step | Speed vs own FP64, 95% paired interval |
|---|---:|---:|---:|---:|---:|
| OMOL 0.3.17 FP64 eager | 0.21459 | −0.466 | 0/480 | 2465.21 | 1.00 |
| OMOL 0.3.17 raw cuEq | 0.91728 | +1.370 | 480/480 | 104.96 | 23.49 [23.03, 23.75] |
| OMOL 0.3.17 cuEq + FP64 readout | 0.21459 | −0.463 | 0/480 | 103.79 | 23.75 [23.68, 23.83] |
| OMOL 0.3.18 FP64 eager | 0.21459 | −0.466 | 0/480 | 2466.66 | 1.00 |
| OMOL 0.3.18 raw cuEq | 0.45900 | −0.075 | 480/480 | 104.45 | 23.62 [23.54, 23.69] |
| OMOL 0.3.18 cuEq + FP64 readout | 0.21454 | −0.465 | 0/480 | 104.44 | 23.62 [23.56, 23.68] |
| AIMNet2 promoted FP64 | 0.18317 | −0.00382 | 0/480 | 50.90 | 1.00 |
| AIMNet2 native | 0.18313 | −0.00285 | 0/480 | 12.93 | 3.94 [3.76, 4.12] |
| AIMNet2 BF16 autocast | 6.15818 | −0.01437 | 0/480 | 14.24 | 3.57 [3.41, 3.75] |

Each raw OMOL trajectory had 43 zero potential increments. Recomputing only its readout on the same frames gave SDs of 0.21458 and 0.21459 kcal/mol in version order. Repaired versus raw cuEq step time changed by −1.108% [−3.180%, +0.090%] on 0.3.17 and −0.013% [−0.246%, +0.178%] on 0.3.18. Omitting the first complete six-block cycle gave −0.200% and −0.030%, respectively. All four paired bootstrap intervals include zero.

Each preparation reached the 200-step FIRE cap before meeting the force target. After Langevin warm-up the starts were 303.14 K for OMOL and 308.19 K for AIMNet2. These 0.24 ps tests measure short-run fluctuations. The small BF16 endpoint change coexisted with a 38.34 kcal/mol total-energy range.

## Stream placement and gradient integrity

[GPU4PySCF 1.9.4 vs PySCF 2.15.1](../evidence/codex_w6/w6_gpu4pyscf_integrity.json) · CuPy 14.3.0 · DF-RKS · grid 4 · SCF tolerance 1e−10. Twenty B3LYP/6-31G* inputs and six ωB97X-D/def2-SVP inputs were tested in separate processes per setting.

| SCF and derivative placement | Exit 0 | Converged energy within 1e−9 Eh of CPU | Failed SCF without exception | Exceptions | Returned gradients |
|---|---:|---:|---:|---:|---:|
| Default stream throughout | 26/26 | 26/26 | 0 | 0 | 26 |
| Nonblocking throughout | 14/26 | 0/26 | 14 | 12 | 0 |
| Nonblocking with call-boundary fences | 15/26 | 0/26 | 15 | 11 | 0 |
| Nonblocking with `CUDA_LAUNCH_BLOCKING=1` | 26/26 | 26/26 | 0 | 0 | 26 |
| Default SCF, first gradient nonblocking | 2/26 | 26/26 | 0 | 24 | 2 |

The maximum absolute energy deviation was 4.11e−10 Eh on the default stream and with launch blocking. Their gradients agreed within 3.04e−10 Eh/bohr. Every normally returned nonblocking SCF without launch blocking exhausted 50 cycles. No gradient was requested on a failed SCF. Call-boundary fences did not recover this path.

**Converged density, incorrect derivative.** For the two B3LYP fluorouracil tautomers, the default SCF energy before the stream transition agreed with CPU within 3.5e−11 Eh. The first nonblocking derivative returned −51,289.405 and −81,843.829 Eh/bohr on the same carbon y coordinate. CPU energy differences at ±0.0005 bohr gave −0.017399 and +0.001614 Eh/bohr. Repeating at ±0.001 bohr kept the discrepancy from the CPU analytical value within 2.57e−6 Eh/bohr.

**Post hoc confirmation.** Ten additional processes per selected tautomer gave 20/20 finite first-gradient failures with exit code zero. All 20 SCF energies were within 3.44e−11 Eh of CPU. Maximum absolute gradient errors ranged from 50,090 to 51,671 Eh/bohr. With launch blocking, the same stream transition agreed with the paired default gradient within 1.52e−11 Eh/bohr. Both controls stayed within 3.11e−6 Eh/bohr of CPU across 20 calls each. This replication rate applies to the two selected inputs.

When a default gradient preceded the nonblocking replay, 20/26 trials caught a runtime exception and returned to the default stream. The remaining six processes aborted. No finite nonblocking replay was recorded in this order. Keep SCF and gradients on the default stream and check convergence before accepting an energy. Launch blocking is a diagnostic control. These experiments do not locate an implementation fault inside a kernel.

## Repeatability at fixed nuclei

Ten fresh DF-RKS solves per drug and backend used B3LYP/6-31G*, grid 4 and SCF tolerance 1e−10. All 80 solves on the 12-thread CPU and GPU converged. Each group produced ten distinct gradient arrays. A one-thread CPU control also converged 40/40 times, with one bit pattern per drug for both energy and the complete gradient.

| Input A | Distinct energies, CPU / GPU | Energy spread, ULP, CPU / GPU | Largest gradient component spread, Eh/bohr, CPU / GPU |
|---|---:|---:|---:|
| Fluorouracil | 10 / 3 | 24 / 4 | 5.04e−13 / 1.42e−11 |
| Aspirin | 7 / 4 | 20 / 6 | 1.34e−12 / 5.72e−11 |
| Cyclophosphamide | 7 / 5 | 26 / 10 | 6.66e−13 / 1.55e−11 |
| Valproate | 6 / 6 | 22 / 12 | 5.41e−13 / 2.26e−11 |

Maximum energy ranges were 5.91e−12 Eh on the 12-thread CPU reference and 2.27e−12 Eh on GPU. The largest GPU gradient ULP count, 890,634,240, occurred at a component near 4.99e−5 Eh/bohr. Component size sets the ULP. These repeats measure end-to-end variability and do not identify a specific reduction mechanism.

## Conformer and tautomer ranking

The [104 paired GPU comparisons](../evidence/codex_w6/w6_gpu4pyscf_conformer_table.csv) produced **zero inversions**, both against CPU DF grid 4 and against CPU grid 4 with matching integrals. The smallest absolute CPU DF reference gap was 0.0618 kcal/mol for valproate at B3LYP. Each table cell lists GPU grids **4 / 3 / 2 / 1** in order. Errors and ratios use the CPU reference with matching integrals.

| Functional and integrals | Pairs per level | Max absolute gap error, kcal/mol | Median CPU / GPU warm SCF time |
|---|---:|---:|---:|
| B3LYP, DF | 10 | 1.80e−7 / 0.0154 / 0.0352 / 0.0912 | 3.62 / 6.20 / 7.73 / 10.96 |
| B3LYP, conventional | 10 | 2.50e−8 / 0.0154 / 0.0352 / 0.0912 | 0.73 / 0.86 / 0.88 / 0.92 |
| ωB97X-D, DF | 3 | 5.99e−8 / 0.0124 / 0.0118 / 0.4046 | 3.74 / 5.95 / 8.03 / 10.93 |
| ωB97X-D, conventional | 3 | 2.92e−8 / 0.0124 / 0.0118 / 0.4046 | 1.65 / 1.88 / 1.92 / 1.98 |

The CPU grid-4 DF versus conventional gap change reached 0.00158 kcal/mol for B3LYP and 0.00361 for ωB97X-D. On GPU, the first B3LYP DF grid-4 SCF call for fluorouracil A took 169.54 s. Its warmed solve took 1.47 s. Ratios use one warm observation per geometry and setting on the shared host. Grid 4 also tightens SCF tolerance from 1e−9 to 1e−10.
