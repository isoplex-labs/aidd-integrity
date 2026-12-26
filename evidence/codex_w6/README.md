# Electronic energy and input integrity

[Measurement dossier](../../dossiers/W6_omol_aimnet2_gpu4pyscf.md) · [Embargoed examples](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)

| Archive | Unit of observation |
|---|---|
| [MACE-OMOL-0](w6_mace_omol_fp32_and_charge.json) | Checkpoint and 83 atomic references in eV, two MACE versions, charge routes, solvent triples, MD starts and timing blocks |
| [OMOL dynamics](w6_mace_omol_nve_trace.csv) | One initial frame and 480 timed steps per trajectory. Each row contains potential, kinetic and total energy, same-frame readouts and elapsed time |
| [AIMNet2](w6_aimnet2_charge_and_precision.json) | Molecular inputs, charge routing and reuse, spin controls, precision sweep, matched starts, trajectories and timings |
| [Electronic structure](w6_gpu4pyscf_integrity.json) | All 20 nuclear geometries, method settings, first calls, separate stream processes, SCF results, gradient arrays and 10-repeat spreads |
| [Ranking table](w6_gpu4pyscf_conformer_table.csv) | 104 paired comparisons. Each of 13 method–pair combinations has four GPU grids and two integral strategies |

## Tested environment

One NVIDIA RTX PRO 5000 72GB Blackwell (SM 12.0), driver 580.126.20, Linux x86-64, AMD EPYC 9K65, CPython 3.12.13. Each accelerator run used one visible device. Timings are elapsed time on a shared host. No compilation time is inferred from a first-call measurement.

| Interpreter | Measured stack |
|---|---|
| `OMOL` | [MACE 0.3.18 at 79e484a](https://github.com/ACEsuit/mace/commit/79e484ac46e3de5d061caa8be4de885456b41787), e3nn 0.4.4, cuEquivariance, cuEquivariance-Torch and both CUDA ops packages 0.14.1, matscipy 1.3.1, NumPy 2.5.5 |
| `LEGACY` | MACE 0.3.17, e3nn 0.4.4, same cuEquivariance and matscipy versions, NumPy 2.3.5 |
| `AIM` | [aimnet 0.2.6](https://pypi.org/project/aimnet/0.2.6/), nvalchemi-toolkit-ops 0.6.0, warp-lang 1.20.1, NumPy 2.5.5 |
| `QM` | [GPU4PySCF 1.9.4](https://pypi.org/project/gpu4pyscf-cuda12x/1.9.4/), gpu4pyscf-libxc-cuda12x 0.9.0, CuPy 14.3.0, CUDA runtime 12.9, PySCF 2.15.1, CPU Libxc 7.1.2, NumPy 2.5.5 |

The first three environments used PyTorch 2.11.0+cu128, CUDA 12.8, highest FP32 matmul precision, ASE 3.30.0 and RDKit 2026.9.3. The AIMNet2 wheel SHA-256 was `7a847bed8e908953cbe0c185d579f81488089ac83821632e12cd9f382fd64ebc`.

| Local model variable and official file | SHA-256 |
|---|---|
| `OMOL_FILE` · [MACE-omol-0-extra-large-1024.model](https://github.com/ACEsuit/mace-foundations/releases/download/mace_omol_0/MACE-omol-0-extra-large-1024.model) | `9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469` |
| `AIM_FILE` · [aimnet2_wb97m_d3_0.pt](https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/aimnet2_wb97m_d3_0.pt) | `f0f7c054539ad3261bd36f9b11c56d12f87cb723e25bea7521755bbd3ec24e28` |
| `NSE_FILE` · [aimnet2nse_wb97m_0.pt](https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2NSE/aimnet2nse_wb97m_0.pt) | `b98b3449b2a3765de6a188edff9344a38cc72df75f9d9bf68f4b898a253c5864` |

[OMOL release](https://github.com/ACEsuit/mace-foundations/releases/tag/mace_omol_0) and [AIMNet2 model guide](https://isayevlab.github.io/aimnetcentral/models/guide/). The examples check the digests before model loading. They do not download or redistribute model weights. The MACE checkpoint contains a serialized model object.

## Reading the molecular records

- [W2 parents](../codex_w2/w2_panel.csv) and [W3 ion panel](../codex_w3/w3_fairchem_uma_50drugs_and_qm.json) supply public drug identities. CIDs identify parents. The stored SMILES fix the tested microstate and stereochemistry. One plausible pH 7.4 assignment per drug, explicit H, no counterions, no pKa prediction. A selected stereoisomer represents an unspecified mixture.
- ETKDGv3 and MMFF94s use one thread. Select the lowest converged MMFF energy and the next lowest with heavy-atom symmetry-aware RMSD ≥0.2 Å and an MMFF gap ≥0.05 kcal/mol. Of 39 proposed panel ions, aspirin anion had no second qualifying conformer. The 38 pairs comprise 14 monoanions, 14 monocations, six dianions and four dications. Neutral aspirin remains a different QM fixture.
- `charge.cases` uses two frozen geometries per ion. The sign convention is test minus explicit Q. Relative energy is B minus A. A flip requires opposite nonzero signs. Force errors include both maximum absolute component and maximum atom-vector norm. The zero-charge intervention holds the nuclei fixed and changes the electron count. It gives odd electron counts for 28/38 ions at multiplicity one.
- `sweep.rows` uses the same ten W2 solutes in both models. W2 has no bromine. [Brompheniramine](https://pubchem.ncbi.nlm.nih.gov/compound/6834) is a separate five-row supplement. The nonperiodic 3.10 Å oxygen lattice has randomized water orientations and contact filters. The 50, 150, 300 and 500 water shells are prefixes of one ordered array. Geometry hashes use little-endian int32 atomic numbers followed by float64 Cartesian coordinates in Å.
- Each energy triple is complex, water, drug in eV. Subtract fixed slices in that order in binary64, then multiply by 23.06054783061903. The complex and drug carry Q, water carries zero. At zero waters the drug result is reused, yielding an algebraic zero. Summaries exclude those identities and the supplement. Errors use strict cutoffs. The proxy measures arithmetic on fixed geometries, without thermal averaging or free-energy terms.
- OMOL's corrected readout sums original FP64 atomic references, embedding contributions and scaled interactions separately in FP64. Both learned terms are captured from the same forward pass. `ase_node_only_control` tests the W3 shortcut. The old ASE node output omits the embedding term. The newer version includes it. The repaired scalar shares the raw forces by construction.
- AIMNet2's native path uses its shipped calculator. The promoted reference reinstates double coordinates after neighbor selection, promotes floating model inputs, weights and buffers, and differentiates the package's Coulomb and D3 energies. Neighbor indices use the native coordinate path. `fp32_autograd` controls for the differentiable path. `postcast_control` deliberately rounds the three returned scalars to FP32. BF16 uses PyTorch autocast. Closed-shell and NSE energies are only compared within a checkpoint.

## Dynamics and electronic structure

Each potential starts from rosuvastatin anion plus 300 waters. Preparation uses FP32 forces, FIRE with a 0.08 Å step cap and 0.1 eV/Å target for at most 200 steps, then 160 Langevin steps at 300 K, 0.5 fs and friction 0.02/fs. Initial configurations and momenta are archived. Comparisons share a start within each potential. Both MACE versions replay the same initial state. The older version caches the geometry-independent embedding offset at fixed composition, Q and spin. Hook checks at the two endpoints verify that offset. Both preparations reached the FIRE step cap, with residual peak forces of 0.344 eV/Å for OMOL and 0.471 eV/Å for AIMNet2. This is a short numerical test without an equilibration claim.

NVE uses ASE VelocityVerlet for 480 steps of 0.5 fs. All six method orders occur eight times in 48 matched blocks of ten steps. Synchronized wall times include neighbor rebuilding, energy and forces, integration and the selected readout. Diagnostic alternative readouts follow the timer. Percentile intervals resample whole matched blocks 10,000 times with seed 671. The separate OMOL timing sensitivity removes the entire first six-block cycle and resamples the remaining 42 blocks. Energy SD uses all 481 frames. The lattice fraction counts exact integer multiples of the initial FP32 potential-energy ULP in 480 potential increments, including zero. Kinetic energy is excluded from that test.

The QM pairs use fixed geometries and spin 2S = 0. The 20 inputs matched their PubChem parent connectivity after uncharging and tautomer normalization. Fluorouracil and propylthiouracil are tautomer comparisons. The remaining eight are conformers. B3LYP/6-31G* covers all ten pairs. Fluorouracil, aspirin and valproate also use ωB97X-D/def2-SVP. PySCF rejects the short ωB97X-D spelling. Libxc 471 supplies the electronic part via `HYB_GGA_XC_WB97X_D`. The [CHG term](https://manual.q-chem.com/6.1/qchem_manual.pdf#page=214) with [D2 parameters](https://doi.org/10.1002/jcc.20495) is added once to energies and analytical gradients. Six central-difference checks are archived.

Grid 4 uses SCF tolerance 1e−10. GPU levels 1–3 use 1e−9. DF uses def2-universal-jkfit. Conventional integrals provide matched controls. Pair speedup divides summed CPU SCF seconds by summed GPU SCF seconds for the two geometries. Grid construction and integral work inside the solver are included. Gradient time, first calls and separate stream processes are excluded. Each warm geometry has one solve per ranking configuration. The four repeatability cases each use ten fresh solvers per backend. The main CPU series has 12 OpenMP threads. A one-thread control uses a separate process per drug. ULP spread uses ordered binary64 representations of the same signed component.

Every stream trial runs in a fresh process. `sync` adds fences at solver boundaries inside the nonblocking stream. `blocking_launch` sets `CUDA_LAUNCH_BLOCKING=1` before Python starts. `gradient` reuses one converged default-stream density for a nonblocking analytical gradient and a subsequent default-stream control. A second process per geometry uses `gradient_first` to move the first derivative call to a nonblocking stream immediately after default-stream SCF. An unconverged scalar remains in the raw record and is ineligible for ranking or an accuracy pass. Process exit, exceptions, convergence and numerical agreement are independent fields.

The two B3LYP fluorouracil tautomers were selected after the first-gradient panel. The follow-up uses ten additional processes per tautomer and mode, including the same stream transition with launch blocking. It also evaluates CPU central differences on atom 7, Cartesian axis 1 (zero-based), with displacements of 0.001 and 0.0005 bohr. That component had the largest initial discrepancy in both tautomers. The finite differences rebuild the quadrature and need not coincide exactly with analytical gradients evaluated without grid response. These follow-ups are separate from the 26 primary inputs.

## Local replay

Use a fresh `OUT` directory and the four Python executables and three model paths above. Run from the repository root with one authorized accelerator visible. The examples share geometry and metric code. A second generation of the molecular and quantum inputs matched the original files byte for byte. Keep all three files together.

```sh
M=upstream_disclosures/MRE-W6_mace_omol_fp64e0_and_charge.py
A=upstream_disclosures/MRE-W6_aimnet2_audit.py
Q=upstream_disclosures/MRE-W6_gpu4pyscf_stream_and_ranking.py
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
"$OMOL" "$M" fixtures --folder "$OUT"
"$OMOL" "$M" static --folder "$OUT" --model "$OMOL_FILE"
"$LEGACY" "$M" static --folder "$OUT" --model "$OMOL_FILE"
"$OMOL" "$M" md --folder "$OUT" --model "$OMOL_FILE"
"$LEGACY" "$M" md --folder "$OUT" --model "$OMOL_FILE" --start "$OUT/start_0.3.18.json"
"$OMOL" "$M" merge --folder "$OUT"
"$AIM" "$A" static --folder "$OUT" --model "$AIM_FILE"
"$AIM" "$A" md --folder "$OUT" --model "$AIM_FILE"
"$AIM" "$A" spin --folder "$OUT" --model "$AIM_FILE" --nse "$NSE_FILE"
"$OMOL" "$Q" fixtures --folder "$OUT"
export OMP_NUM_THREADS=12 MKL_NUM_THREADS=12 OMP_DYNAMIC=FALSE
for job in cpu gpu cpu_exact gpu_exact cpu_repeat gpu_repeat streams fd confirm
do
  "$QM" "$Q" "$job" --folder "$OUT" || exit 1
done
for name in Fluorouracil Aspirin Cyclophosphamide Valproate
do
  OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$QM" "$Q" cpu_serial_repeat --folder "$OUT" --names "$name" || exit 1
done
"$QM" "$Q" merge --folder "$OUT"
```

For identical MD starts, pass `--start` with the relevant archived JSON to each `md` stage. Recreating a start from its seed can change low bits. Stochastic reductions, process outcomes and timings are observations of these runs.
