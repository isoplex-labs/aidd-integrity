# Energy integrity in compiled molecular models and mixed-precision calculations

In 40 hydrated drug clusters, retaining FP64 atomic references and summing the FP32 MACE-OFF23 interaction terms in FP64 reduced mean absolute interaction-energy error from **10.887 to 0.000204 kcal/mol**. In 977-atom dynamics the corrected cuEq calculation cost 0.098% more per step than raw cuEq and ran 5.90× as fast as FP64 eager.

Two other checks exposed errors that energy and force comparisons alone can miss. A compiled reduction gave a spurious energy difference in 8 of 20 pairs despite exact input gradients. An OMol validator defaulted the charge to zero for all 33 ions in a 50-drug panel. The final section reports an independent FP64 electronic-structure comparison. [Reproduction and data dictionary](../evidence/codex_w3/README.md)

## Single-graph reduction

### What the carry calculation predicts

Let an elementwise shift add $s$ before summation. Suppose invalid tail lanes load zero, add the same $s$, and participate in the final atomic addition. If the launch width is $B$, there are

$$
p_B(n)=(-n)\bmod B=B\lceil n/B\rceil-n
$$

invalid lanes. The excess is $s p_B(n)$. For a complex of $h+g$ atoms, subtracting the isolated host and guest gives

$$
\delta/s=p_B(h+g)-p_B(h)-p_B(g)
        =-B\,\mathbf{1}\{p_B(h)+p_B(g)\ge B\}.
$$

The equality follows because $p_B(h+g)$ is the residue of $p_B(h)+p_B(g)$, a sum between 0 and $2B-2$. This proof needs the **same block width and shift** in all three terms. The extra term has zero derivative with respect to the valid inputs for fixed atom counts and a constant shift. Gradient agreement alone therefore cannot certify the energy. An error-free difference can also hide incorrect absolute energies.

The [operator reproduction](../upstream_disclosures/MRE-W3_inductor_modular_carry.py) uses externally supplied all-zero indices, a unit shift, FP32 inputs, eager autograd and full-graph compilation. The 20 size pairs cover hosts of 100–900 atoms and guests of 25–120, including exact boundaries and near misses. They are a designed panel. Their fractions describe these pairs only. A separate calibration at 1,025 atoms measures the effective block for a power-of-two width no larger than 1,024. The experiment checks each length, each difference and every input derivative. The two-slot guard retains the first output slot. It assumes all valid indices are zero.

### CUDA results and limits

On an NVIDIA RTX PRO 5000 72GB Blackwell with PyTorch 2.11.0+cu128 and Triton 3.6.0, dynamic compilation produced an effective **B = 128**. Each of the three single-slot operators had an uncancelled residual of −128 on **8/20 pairs (40%)**, and zero on the other 12. The same eight pairs failed in each operator. With two slots, all 60 operator–pair checks gave zero residual and the individual lengths also agreed with eager evaluation. The largest absolute input-gradient error was exactly **0.0** for every pair in all six variants. For the 76,896 possible integer pairs in the stated ranges, the formula predicts 32,362 nonzero residuals (42.09%) at this width. Only the 20 listed pairs were measured on CUDA.

The [generated Triton excerpts](../evidence/codex_w3/w3_inductor_modular_noncancel.json) show masked input loads, a unit shift and an atomic addition. Each single-slot target was constant and the atomic mask was `None`. The guarded version kept an indexed destination and passed `xmask`. For example, at 480 + 32 atoms the compiled single-slot sums were 512, 128 and 512 for the host, guest and complex. The complex alone was exact, yet subtraction gave −128.

Two controls restrict the interpretation.

* **Static shapes.** With `dynamic=False`, 501, 99 and 600 inputs gave 512, 128 and 768. Subtraction gave **+128**, outside the shared-width prediction. The same pair gave zero dynamically. Mixed launch widths require the three individual padding terms.
* **Channels and producers.** For 501 rows of ones, a single channel plus a fused unit shift produced 1,013 instead of 1,002 through `index_add_`. The unshifted slice and both four-channel variants were exact. This supports an operator-level reproducer for the UMA pattern. It does not establish that an end-to-end UMA inference incurs a shift.

### Independent model-level context

In the archived [MACE parity table](../evidence/tier1_public/mace_parity.csv), the unguarded 501-atom single-graph runs failed **6/6** checks across e3nn and cuEq. Their maximum energy errors were 3.60315–3.60363 meV/atom. Guarding passed **6/6** at that size, with at most 0.001950 meV/atom. Across available sizes, all 15 guarded single-graph and all 39 unguarded multigraph compiled checks passed. These panels have different size coverage.

The separate [guarded MACE-MP-0 timing table](../evidence/tier1_public/cuda_phase2_mace.csv) reports speedups over e3nn of 1.63×, 1.93×, 2.78×, 9.14× and 8.73× for 33, 99, 501, 2,001 and 5,001 atoms. Each has seven windows. The largest reported guarded discrepancies across those five cases were 0.00097607 meV/atom and 0.00724196 meV/Å. This is a reanalysis of public rows. The new compilation experiment exercises primitives only. The multi-channel sum in FairChem's `escn_md.py` at line 202 operates on an embedding slice and may have a different producer, channel count and lowering.

## MACE-OFF23 energy resolution

### An energy difference needs an adequate accumulator

For element references $e_0$ and learned per-atom contributions $u_i$, the reported total is

$$
E=\sum_i e_0(Z_i)+\sum_i u_i.
$$

The checkpoint contains, for example, −2,043.933693 eV for O, −9,287.407133 eV for P and −70,045.283851 eV for Br. An FP32 number of magnitude in $[2^k,2^{k+1})$ has spacing $2^{k-23}$ eV. At 977 atoms, the reference sum alone is −684,180.745834 eV. One FP32 step is **0.0625 eV or 1.44128425 kcal/mol**. At 500 waters the spacing doubles. This spacing bounds the resolution of the final value. Roundoff during repeated addition can accumulate over many steps, so one ULP does not bound the total error.

The binding proxy is $E(D+W)-E(W)-E(D)$ at frozen coordinates. The water and solute fragments are exact slices of the complex. Each reported scalar is promoted before subtraction. With no waters, we reuse the solute energy and set the empty contribution to zero. The ten such controls are excluded from accuracy rates. The remaining 40 examples measure numerical cancellation in finite clusters. They do not estimate a thermodynamic binding or hydration free energy.

The panel comprises ibuprofen, atorvastatin, sotorasib, remdesivir, sofosbuvir, cyclophosphamide, omeprazole, brompheniramine, diclofenac and ritonavir. Brompheniramine supplies Br as an intact drug. Neutral parents are appropriate for this numerical control and are separate from the ionization panel below. The [data](../evidence/codex_w3/w3_mace_off23_fp32_exhaustion_and_fix.json) give SMILES, generated stereochemical identifiers, formulae, seeds and geometry hashes. The preparations use RDKit ETKDGv3 and MMFF94s with nested, contact-filtered, randomly oriented waters. Every variant sees the same coordinates for a given case.

### Repair and scope

The [reproducer](../upstream_disclosures/MRE-W3_mace_off23_fp64e0_fix.py) reads the FP64 reference table before casting any parameters. The tested `ScaleShiftMACE` path forms each node energy by separately promoting the reference and learned term to double precision. The ASE adapter then subtracts the same rounded reference from each node. The repair sums those returned interaction terms in FP64, adds the FP64 sum of the **original** reference values, and updates total, free and per-atom energies. The tensor products, radial layers and force calculation remain in FP32. This uses data already returned by ASE. A second implementation performs the reduction on a resident graph with fixed species and atom order.

The patch requires the checked per-atom semantics of mace-torch 0.3.17, one unpadded graph, one head and the energy units used by this checkpoint. A forward hook on `scale_shift` directly checks the recovered terms in the untimed sweep. Casting an already rounded scalar to double cannot recover them. Rebuilding composition-dependent offsets is necessary when species or atom order changes. No package or checkpoint was modified.

On CPU, FP64 eager gave −39.104870 kcal/mol for remdesivir plus 300 waters. Raw FP32 eager gave −30.176889, an error of +8.927981. The corrected FP32 result was −39.105067, an error of −0.000197 kcal/mol. The same comparison with 50 waters changed the error from −7.526709 to +0.000183 kcal/mol.

### Frozen-cluster results on CUDA

Mean absolute errors relative to FP64 eager, in kcal/mol, are computed on ten drugs at each hydration level. The largest cluster contained 1,598 atoms.

| Waters | FP32 eager | FP32 cuEq | cuEq with FP64 readout | Maximum after repair |
|---:|---:|---:|---:|---:|
| 50 | 6.1884 | 6.2155 | 0.000143 | 0.000274 |
| 150 | 9.2925 | 8.7971 | 0.000124 | 0.000396 |
| 300 | 8.8461 | 8.8551 | 0.000188 | 0.000336 |
| 500 | 19.2576 | 19.6809 | 0.000361 | 0.000763 |
| **All 40** | **10.8962** | **10.8872** | **0.000204** | **0.000763** |

Raw cuEq exceeded 1 kcal/mol on 39/40 cases. Its maximum absolute error was 41.9442 kcal/mol for brompheniramine with 500 waters. All 40 corrected differences were below 0.01 kcal/mol, with the largest for atorvastatin with 500 waters. For remdesivir with 300 waters the signed errors were +9.108142 (FP32 eager), +10.459346 (FP32 cuEq) and +0.000061 (corrected cuEq). The raw FP32 cuEq interaction terms alone, summed in FP64 with the reference offsets cancelled algebraically, already yielded a mean absolute error of 0.000180 kcal/mol.

The recovered FP32 interaction terms matched the hooked layer outputs exactly in every tested forward pass. The repair leaves the same forward pass's forces bitwise unchanged. Separate evaluations of raw and patched cuEq differed by up to 4.67 × 10⁻⁶ eV/Å per force component across the hydrated cases. Force errors relative to FP64 can remain after repairing the energy.

Twelve repeated evaluations at each of three hydration levels compared both readouts of the same remdesivir forward pass. With 300 waters the raw signed errors ranged from +9.1081 to +10.5494 kcal/mol. After repair the range was −0.000258 to +0.000287. Across all 36 repeats at 150, 300 and 500 waters the largest corrected absolute error was below 0.000416 kcal/mol. These are repeated evaluations of fixed coordinates.

### NVE conservation and cost

All three 977-atom trajectories start from identical positions and momenta. Preparation used a capped FIRE relaxation followed by 160 Langevin steps. FIRE reached its 200-step cap at a maximum force of 0.480 eV/Å, above the 0.1 eV/Å target. This is a finite-cluster numerical test without a claim of equilibrium. The starting temperature after warm-up and center-of-mass removal was 304.69 K. Production used ASE VelocityVerlet, 480 steps of 0.5 fs, with no thermostat, constraints or rescaling. The [trace](../evidence/codex_w3/w3_mace_off23_nve_trace.csv) includes step zero and separate potential, kinetic and total energies.

| Method | Total energy SD (kcal/mol) | Final minus initial (kcal/mol) | Fitted slope (kcal/mol/ps) | Mean ms/step |
|---|---:|---:|---:|---:|
| FP64 eager | 0.234777 | −0.093254 | −0.05387 | 125.353 |
| FP32 cuEq | 1.002760 | +0.437763 | −0.93597 | 21.243 |
| FP32 cuEq with FP64 readout | 0.234790 | −0.092267 | −0.04976 | 21.264 |

**All 480 raw FP32 potential-energy increments** were exact integer multiples of 1.44128425 kcal/mol. There were 46 flat steps and 81 single-ULP moves. Neither FP64 nor the repaired run had a flat step. Kinetic energy is continuous at this scale, so the lattice test applies to potential energy. Relative to each trajectory's own starting total, the RMS discrepancy from FP64 fell from 1.27501 to **0.000852 kcal/mol**. Replacing only the readout on the raw trajectory, without reintegration, gave a total-energy SD of 0.234803 kcal/mol. This isolates a reporting error while preserving the actual path. Slopes are descriptive over 0.240 ps and cannot establish long-time stability.

The three methods were interleaved in 48 blocks of ten steps each, cycling through every execution order. Synchronized wall times include force evaluation, integration and energy reads. Relative to raw FP32 cuEq the mean step cost increased **0.098%** (paired block bootstrap 95% interval −0.63% to +0.82%). The repaired method ran **5.90×** as fast as FP64 eager (5.86–5.93×). The correction alone took a median 5.29 µs per call on the already returned arrays. This supports overhead below 2% in this run. Exact zero cost and cross-device performance are untested.

In a separate fixed-graph check, energy and forces took 115.04 ms for eager FP64, 12.19 ms for raw cuEq and 12.14 ms for the GPU-resident repair. The repaired speedup was 9.48× over FP64. The raw-relative timing interval included zero change (−2.82% to +1.90%). The device readout differed from a host reduction on the same pass by 2.33 × 10⁻¹⁰ eV. This measurement excludes graph construction, result transfers and integration.

### Deserialization

PyTorch 2.11.0+cu128 rejected the trusted full-object checkpoint with `UnpicklingError` for both omitted and explicit `weights_only=True` arguments in fresh processes. The unsupported global was `mace.modules.models.ScaleShiftMACE`. With explicit full-object loading, both mace-torch 0.3.17 and 0.3.18 succeeded with e3nn 0.4.4. Both failed with e3nn 0.6.0 in `_mixin.py:115 __setstate__` with `ValueError: too many values to unpack (expected 2)`. Cross-checks changed only the e3nn import location within each environment. The full-object exception is specific to this checkpoint and version matrix. The reproducer checks the file digest before deserializing it. Use full-object loading only for a trusted artifact.

## FairChem UMA charge and multiplicity

At FairChem revision `881a9a2`, each of the 50 public drug moieties received explicit hydrogens and RDKit integer formal charges in ASE's initial-charge array. The hand-selected microstates represent plausible pH 7.4 inputs. They are conditional examples with counterions removed. No pKa calculation, equilibrium population estimate or efficacy inference is involved. Coordinates are unused by the validator. The nitro resonance form of metronidazole is classified as neutral. Zwitterions have separate positive and negative ionizable sites.

With `atoms.info` initially empty, `validate_uma_atoms_data(atoms, "omol")` issued warnings for missing charge and multiplicity, assigned $Q=0, M=1$, and retained the original charge array. The table counts divergence from the specified microstate and failure of $(\sum Z-Q)\bmod 2=(M-1)\bmod 2$ under the assigned metadata.

| Input class | n | Incorrect total charge | Inconsistent parity |
|---|---:|---:|---:|
| Neutral | 10 | 0/10 | 0/10 |
| −1 | 12 | 12/12 | 12/12 |
| +1 | 12 | 12/12 | 12/12 |
| −2 | 5 | 5/5 | 0/5 |
| +2 | 4 | 4/4 | 0/4 |
| Zwitterion | 7 | 0/7 | 0/7 |
| **All** | **50** | **33/50 (66%)** | **24/50 (48%)** |

Parity alone misses all nine divalent errors. In separate controls with the correct explicit charge, the validator accepted zero multiplicity for 50/50 and a doublet for 50/50 even-electron inputs. It also preserved all 50 explicitly assigned singlets and rejected negative multiplicity in all 50 cases. These are validator outcomes. They establish neither a rate in the wider drug population nor a measured error in predicted UMA energies.

Supply an independently established integer charge and positive multiplicity to OMol, then enforce electron parity. Do not infer a formal charge from arbitrary partial charges. See the [individual structures and control outcomes](../evidence/codex_w3/w3_fairchem_uma_50drugs_and_qm.json) and [reproducer](../upstream_disclosures/MRE-W3_uma_qm.py).

## FP64 electronic structure

The [archived parity table](../evidence/tier1_public/qm_parity.csv) has three paired trials per public case. The final column uses the paired complete-calculation speedup from the [summary table](../evidence/tier1_public/summary.csv). The component columns give medians of the separate per-trial speedups.

| Public case | Max abs. ΔE (Eh) | Max gradient component error (Eh/bohr) | SCF | Gradient | Complete |
|---|---:|---:|---:|---:|---:|
| 156391 | 2.03272e−10 | 1.77133e−7 | 10.73× | 6.60× | 10.17× |
| 15725919 | 1.97360e−10 | 1.17598e−7 | 6.79× | 5.70× | 6.60× |
| 2244 | 1.45292e−10 | 5.10071e−7 | 11.15× | 7.29× | 10.60× |
| 39912 | 1.02091e−10 | 1.19902e−7 | 9.34× | 6.72× | 8.95× |

All 12 archived checks passed. Three rows for case 156391 exceed a strict $2.0\times10^{-10}$ Eh threshold. The maximum absolute difference was $2.0327206585\times10^{-10}$ Eh. Across individual trials, SCF speedups ranged from 6.65× to 11.43× and gradient speedups from 1.73× to 7.32×. The four complete-calculation medians ranged from 6.60× to 10.60×.

### Independent aspirin calculation

An RDKit ETKDGv3 conformer (seed 2244, MMFF94 optimization) supplied the same 21-atom neutral singlet to PySCF 2.15.1 and GPU4PySCF 1.9.4. Both used restricted B3LYP/6-31G*, density fitting with def2-universal-jkfit, grid level 2, SCF tolerance 10⁻¹⁰ and no grid response. Both converged in 14 cycles with 198 atomic orbitals and FP64 orbitals and gradients. The reported grid lengths were 188,680 on CPU and 188,928 on GPU. We did not enforce identical quadrature arrays.

The energies were −648.6771485465922 and −648.6771485465702 Eh, respectively. GPU minus CPU was **+2.20552 × 10⁻¹¹ Eh**. Across 63 gradient components, the maximum absolute difference was 1.82014 × 10⁻⁶ Eh/bohr and the RMS difference was 4.24878 × 10⁻⁷ Eh/bohr. The largest atomwise vector difference was 1.90060 × 10⁻⁶ Eh/bohr. The gradient discrepancy exceeds the archived component maximum on a different geometry. Energy agreement alone does not guarantee gradient agreement at the same tolerance.

The cold GPU SCF took 116.95 s and its gradient took 2.68 s. The CPU calls took 10.22 s and 5.09 s. This first-call measurement is excluded from the paired public speedups. The [full coordinates, energies and gradients](../evidence/codex_w3/w3_fairchem_uma_50drugs_and_qm.json) support independent recomputation.

