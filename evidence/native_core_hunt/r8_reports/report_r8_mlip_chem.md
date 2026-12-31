> **Archival Curation Note**: Mapped into `../native_core_candidates_r8.csv` and `Supplementary Data S1/S2` as **14 active `HEAD`-unfixed items (`NC-476`–`NC-489`, E02–E04, E06–E16)**, **3 open-issue controls (`ISS-56` e3nn#541, `ISS-57` torchmd-net#397, `ISS-58` selfies#134)**, and **5 verified clean controls (`NEG-117`–`NEG-121`)**. Item `E17` (SELFIES atom-map omission by grammar design) was conservatively excluded from `live_hit`.

# Geometric equivariance, force and stress consistency, and molecular representation

**CPU benchmark · 31 December 2026 · seven source revisions · 18 discrepancies · five controls**

A 4 Å ion pair acquired ten times the expected Coulomb energy in one unit system. An equivalent choice of crystallographic basis removed 208 of 2,496 directed edges from a copper graph. A stratified molecular split returned twice the requested number of test examples. All three calls completed normally.

The four small neural potentials agreed with local energy differences on the reference structures at unit length scale. All 28 unmapped molecules retained chemical identity after strict SELFIES round trips. Two separate SELFIES findings concern correspondence between atoms, tokens and annotations. They provide no evidence of a drug changing stereochemistry.

Each entry describes one reproducible discrepancy. Outputs that share a mechanism are grouped together. E01–E02 cover numerical precision and conditioning. E04 tests label validity, E09 tests a component convention, E15 tests an accepted integer argument, and E17–E18 test annotation fidelity. The remaining entries measure errors in specific model, graph or chemistry code paths. It does not estimate their frequency in production. The five NEG rows identify matched tests that agreed with independent references.

## Source and execution record

| Package | Version at execution | Import | Verified Git HEAD |
|---|---|---|---|
| [e3nn](https://github.com/e3nn/e3nn) | 0.6.0 | `e3nn` | [`2aa7f58440a06b15352a2cbce01fa4c26f824969`](https://github.com/e3nn/e3nn/tree/2aa7f58440a06b15352a2cbce01fa4c26f824969) |
| [NequIP](https://github.com/mir-group/nequip) | 0.19.3 | `nequip` | [`d0175bde71790b4fbc4709aae0081911e0bdc8a8`](https://github.com/mir-group/nequip/tree/d0175bde71790b4fbc4709aae0081911e0bdc8a8) |
| [TorchMD-Net](https://github.com/torchmd/torchmd-net) | 3.1.1 (exact tag `v3.1.1`) | `torchmdnet` | [`32e18746b8578c266f962d97308474129049e37b`](https://github.com/torchmd/torchmd-net/tree/32e18746b8578c266f962d97308474129049e37b) |
| [SevenNet](https://github.com/MDIL-SNU/SevenNet) | 0.14.0.dev0 | `sevenn` | [`43331ca2283614c6833a1dc00294e86f668a892f`](https://github.com/MDIL-SNU/SevenNet/tree/43331ca2283614c6833a1dc00294e86f668a892f) |
| [Orb-models](https://github.com/orbital-materials/orb-models) | 0.3.2.dev | `orb_models` | [`441d7686c76d6ab26aa074fcbdf8763bdf2d8f82`](https://github.com/orbital-materials/orb-models/tree/441d7686c76d6ab26aa074fcbdf8763bdf2d8f82) |
| [scikit-fingerprints](https://github.com/scikit-fingerprints/scikit-fingerprints) | untagged source, `0.0.0` placeholder | `skfp` | [`25f872f326bcf81542b91564fbc3adc4e48c3538`](https://github.com/scikit-fingerprints/scikit-fingerprints/tree/25f872f326bcf81542b91564fbc3adc4e48c3538) |
| [SELFIES](https://github.com/aspuru-guzik-group/selfies) | 2.2.0 | `selfies` | [`eb6177e5f20cfd8787f2ac4423f5b38dce6eeeb8`](https://github.com/aspuru-guzik-group/selfies/tree/eb6177e5f20cfd8787f2ac4423f5b38dce6eeeb8) |

Each SHA came from `git rev-parse HEAD`. All seven working trees had empty `git status --porcelain` output. For testing, the import path was ordered by source checkout. A separate import audit verified each module's path against its corresponding tree. Four checkouts were sparse. TorchMD-Net obtained its version from the exact Git tag because its source import had no installed version metadata. [skfp's build file](https://github.com/scikit-fingerprints/scikit-fingerprints/blob/25f872f326bcf81542b91564fbc3adc4e48c3538/pyproject.toml#L3) defers versioning to release automation. SevenNet's declared `0.14.0.dev` was normalized to `0.14.0.dev0`.

All benchmark processes ran on the designated remote x86-64 CPU over fresh SSH connections with `ControlMaster=no`, `ControlPath=none` and `CUDA_VISIBLE_DEVICES=""`. One isolated virtual environment read the base scientific libraries. Temporary files and caches stayed in the scratch tree. The CUDA-capable PyTorch build and Warp's driver probe did not select a GPU. Each reported Python process exited with code **0**, including the one returning a non-finite derivative. Tests used seeded random parameters only. TorchMD-Net's ASE adapter read a locally generated 69,255-byte checkpoint.

| Layer | Recorded dependencies |
|---|---|
| Numerical | CPython 3.12.13, PyTorch 2.11.0+cu128, NumPy 2.3.5, SciPy 1.18.1, opt-einsum-fx 0.1.4 |
| Atomistic | ASE 3.30.0, matscipy 1.3.1, torch-geometric 2.8.1, warp-lang 1.20.1, nvalchemi-toolkit-ops 0.4.1 |
| Model configuration | Lightning 2.6.6, torchmetrics 1.9.0, hydra-core 1.3.8, OmegaConf 2.3.1 |
| Chemistry | RDKit 2026.9.3, scikit-learn 1.10.0, pandas 3.1.2, joblib 1.6.0 |

## Results at a glance

Paths are relative to each repository. Source links point to the measured commits. The first value is the package result. The second is the target, analytic value or independent numerical estimate. Force, stress, virial and charge use eV/Å, eV/Å³, eV and elementary charges respectively. Figures in this table are shortened. The cards and execution transcripts retain the measured precision.

| ID | Package | Source | Benchmark | Observed vs reference | Scientific impact |
|---|---|---|---|---|---|
| [E01](#e01) | e3nn | [`e3nn/o3/_wigner.py:54-59`](https://github.com/e3nn/e3nn/blob/2aa7f58440a06b15352a2cbce01fa4c26f824969/e3nn/o3/_wigner.py#L54-L59) | Float64 input, default float32, ℓ=6 composition | 1.83107e−6 vs 0 max error | Rotation consistency can fail double-precision tests. |
| [E02](#e02) | e3nn | [`e3nn/o3/_rotation.py:693-697`](https://github.com/e3nn/e3nn/blob/2aa7f58440a06b15352a2cbce01fa4c26f824969/e3nn/o3/_rotation.py#L693-L697) | Near-pole Y–X–Y round trip and identity tangent | β = 0 vs 1e−4 rad, derivative NaN vs 1 | Small tilts disappear and a differentiable vector map yields an invalid gradient. |
| [E03](#e03) | NequIP | [`nequip/integrations/ase.py:129-153`](https://github.com/mir-group/nequip/blob/d0175bde71790b4fbc4709aae0081911e0bdc8a8/nequip/integrations/ase.py#L129-L153) | Non-unit length conversion on strained Cu | F₁ₓ −0.290346 vs −0.153645, σₓₓ 0.286092 vs 0.0423944 | Forces and cell work disagree with the energy surface. |
| [E04](#e04) | NequIP | [`nequip/data/ase.py:81-89`](https://github.com/mir-group/nequip/blob/d0175bde71790b4fbc4709aae0081911e0bdc8a8/nequip/data/ase.py#L81-L89) | Single-point labels after a bond displacement | E 0 vs 0.0625, F₁ₓ 0 vs −0.5 | Training records can pair a new structure with an old target. |
| [E05](#e05) | TorchMD-Net | [`torchmdnet/priors/coulomb.py:108-122`](https://github.com/torchmd/torchmd-net/blob/32e18746b8578c266f962d97308474129049e37b/torchmdnet/priors/coulomb.py#L108-L122) | Na⁺/Cl⁻ at 4 Å | −35.9990 vs −3.59990 eV | Electrostatic attraction and force are tenfold too large. |
| [E06](#e06) | TorchMD-Net | [`torchmdnet/priors/d2.py:169-184`](https://github.com/torchmd/torchmd-net/blob/32e18746b8578c266f962d97308474129049e37b/torchmdnet/priors/d2.py#L169-L184) | Ar pair across a periodic face | 0 vs −0.01159264 eV | An in-range dispersion term is lost. |
| [E07](#e07) | TorchMD-Net | [`torchmdnet/extensions/warp_ops/neighbors.py:222-236`](https://github.com/torchmd/torchmd-net/blob/32e18746b8578c266f962d97308474129049e37b/torchmdnet/extensions/warp_ops/neighbors.py#L222-L236) | Two cubic boxes in one cell-list batch | 4 vs 2 directed edges | The graph of a sample depends on its batch companion. |
| [E08](#e08) | TorchMD-Net | [`torchmdnet/calculators.py:270-274`](https://github.com/torchmd/torchmd-net/blob/32e18746b8578c266f962d97308474129049e37b/torchmdnet/calculators.py#L270-L274) | ASE film with open z direction | F(1,z) +0.00866602 vs 0 | A fictitious image adds an out-of-plane force. |
| [E09](#e09) | SevenNet | [`sevenn/calculator.py:173-177`](https://github.com/MDIL-SNU/SevenNet/blob/43331ca2283614c6833a1dc00294e86f668a892f/sevenn/calculator.py#L173-L177) | Summed atomic virial in ASE order | yz −0.0561074 vs −0.0311639 eV by strain | Local shear components acquire the wrong labels. |
| [E10](#e10) | SevenNet | [`sevenn/train/dataload.py:39-50`](https://github.com/MDIL-SNU/SevenNet/blob/43331ca2283614c6833a1dc00294e86f668a892f/sevenn/train/dataload.py#L39-L50) | Cu(111) slab cell in the matscipy graph | det H 5129.9161 vs 317.7858 Å³ | Graph geometry and stored normalization volume disagree. |
| [E11](#e11) | Orb-models | [`orb_models/common/atoms/graph_featurization.py:125-155`](https://github.com/orbital-materials/orb-models/blob/441d7686c76d6ab26aa074fcbdf8763bdf2d8f82/orb_models/common/atoms/graph_featurization.py#L125-L155) | Equivalent skew basis, SciPy graph | 2,288 vs 2,496 edges | A lattice basis change alters the interaction graph. |
| [E12](#e12) | Orb-models | [`orb_models/common/atoms/graph_featurization.py:410-419`](https://github.com/orbital-materials/orb-models/blob/441d7686c76d6ab26aa074fcbdf8763bdf2d8f82/orb_models/common/atoms/graph_featurization.py#L410-L419) | Half-supercell reversal after atom permutation | 4,533 vs 4,536 edges | One ordering drops three directed messages. |
| [E13](#e13) | Orb-models | [`orb_models/forcefield/inference/calculator.py:56-87`](https://github.com/orbital-materials/orb-models/blob/441d7686c76d6ab26aa074fcbdf8763bdf2d8f82/orb_models/forcefield/inference/calculator.py#L56-L87) | Cached total charge after water ionization | −2.22e−16 vs +1 e | A charge-constrained head serves a stale neutral state. |
| [E14](#e14) | scikit-fingerprints | [`skfp/model_selection/splitters/scaffold_split.py:349-360`](https://github.com/scikit-fingerprints/scikit-fingerprints/blob/25f872f326bcf81542b91564fbc3adc4e48c3538/skfp/model_selection/splitters/scaffold_split.py#L349-L360) | Generic Murcko skeleton separation | 1 shared skeleton vs 0 | Apparent scaffold extrapolation includes familiar frameworks. |
| [E15](#e15) | scikit-fingerprints | [`skfp/model_selection/splitters/maxmin_split.py:446-463`](https://github.com/scikit-fingerprints/scikit-fingerprints/blob/25f872f326bcf81542b91564fbc3adc4e48c3538/skfp/model_selection/splitters/maxmin_split.py#L446-L463) | Stratified MaxMin with integer size | 8 vs 4 held out | The validation budget and training set change. |
| [E16](#e16) | scikit-fingerprints | [`skfp/applicability_domain/distance_to_centroid.py:174-189`](https://github.com/scikit-fingerprints/scikit-fingerprints/blob/25f872f326bcf81542b91564fbc3adc4e48c3538/skfp/applicability_domain/distance_to_centroid.py#L174-L189) | Bulk count Tanimoto to training centroid | Aspirin distance 0 vs 0.385419 | Single-query novelty collapses to zero. |
| [E17](#e17) | SELFIES | [`selfies/utils/smiles_utils.py:146-150`](https://github.com/aspuru-guzik-group/selfies/blob/eb6177e5f20cfd8787f2ac4423f5b38dce6eeeb8/selfies/utils/smiles_utils.py#L146-L150) | Atom-mapped alanine round trip | 0 vs 6 nonzero atom maps | Reaction atom correspondence is lost. |
| [E18](#e18) | SELFIES | [`selfies/encoder.py:190-212`](https://github.com/aspuru-guzik-group/selfies/blob/eb6177e5f20cfd8787f2ac4423f5b38dce6eeeb8/selfies/encoder.py#L190-L212) | Drug token attribution | 15 vs 0 mismatches in 85 records | Branch and oxygen labels can attach to unrelated tokens. |
| [NEG-1](#neg-1) | e3nn | [`e3nn/o3/_tensor_product/_tensor_product.py:298-318`](https://github.com/e3nn/e3nn/blob/2aa7f58440a06b15352a2cbce01fa4c26f824969/e3nn/o3/_tensor_product/_tensor_product.py#L298-L318) | O(3), tensor normalization and scatter | Inversion residual 0 vs 0, dot channel 18.475208614068027 vs 32/√3 | Checks parity, scale and float64 reduction. |
| [NEG-2](#neg-2) | NequIP | [`nequip/nn/grad_output.py:217-236`](https://github.com/mir-group/nequip/blob/d0175bde71790b4fbc4709aae0081911e0bdc8a8/nequip/nn/grad_output.py#L217-L236) | Conservative Cu model, unit conversions set to one | F₁ₓ −0.153644683732 vs −0.153644683643 | Checks force sign and cell derivatives. |
| [NEG-3](#neg-3) | Orb-models | [`orb_models/common/atoms/graph_featurization.py:343-367`](https://github.com/orbital-materials/orb-models/blob/441d7686c76d6ab26aa074fcbdf8763bdf2d8f82/orb_models/common/atoms/graph_featurization.py#L343-L367) | Skew Cu with explicit self images and cap 8 | 72 vs 72 full, 32 vs 32 capped | Separates intended truncation from image loss. |
| [NEG-4](#neg-4) | scikit-fingerprints | [`skfp/fingerprints/ecfp.py:213-228`](https://github.com/scikit-fingerprints/scikit-fingerprints/blob/25f872f326bcf81542b91564fbc3adc4e48c3538/skfp/fingerprints/ecfp.py#L213-L228) | Bit, count and parent fidelity | 0 vs 0 mismatches across 131,072 entries and 16 parents | Checks feature generation independently of splitting. |
| [NEG-5](#neg-5) | SELFIES | [`selfies/encoder.py:64-94`](https://github.com/aspuru-guzik-group/selfies/blob/eb6177e5f20cfd8787f2ac4423f5b38dce6eeeb8/selfies/encoder.py#L64-L94) | Strict molecular round trip | 28 vs 28 identities retained | Checks stereochemistry, charges, radicals and isotope retention. |

## Reference calculations and interpretation

**Differentiation.** Rows of $X$ are Cartesian positions and rows of $H$ are lattice vectors. At volume $V=|\det H|$ the central references are

$$
F^{\rm FD}_{ia}=\frac{E(X-he_{ia},H)-E(X+he_{ia},H)}{2h},\qquad
\sigma^{\rm FD}_{ab}=\frac{E(XA_+,HA_+)-E(XA_-,HA_-)}{2hV},
$$

$$
A_\pm=I\pm h(e_a e_b^\mathsf{T}+e_b e_a^\mathsf{T})/2,\qquad W=-V\sigma .
$$

This holds fractional coordinates fixed and uses engineering shear. The ASE order is $(xx,yy,zz,yz,xz,xy)$ with tensile stress positive. Units are eV, Å, eV/Å and eV/Å³, with the random model output interpreted in eV. A strain step is dimensionless. The scripts use zero-based indices. Matrix errors are largest absolute entries. No physical accuracy of learned parameters is inferred.

The Cu fixture has four atoms in a distorted fcc cell with $V=46.1214$ Å³. One atom moves off its high-symmetry site so that the three shear components differ. We vary **all** coordinates and six strain components. TorchMD-Net uses water in a 12 Å cube. Its [ASE adapter](https://github.com/torchmd/torchmd-net/blob/32e18746b8578c266f962d97308474129049e37b/torchmdnet/calculators.py#L200) exposes only energy and forces. There are no image interactions in the water test, so the independent force-derived stress is $-(X^\mathsf{T}F+F^\mathsf{T}X)/(2V)$. This identity would require image terms for bonds that cross a cell boundary.

| Model and precision | Step | Max force error | Max stress error | Largest component of total force |
|---|---:|---:|---:|---:|
| NequIP, float64, unit scale | 1e−5 | 8.977227294870715e−11 | 8.558551090054323e−11 | 2.7755575615628914e−17 |
| TorchMD-Net ET, float64 | 1e−5 | 1.7327129317392005e−10 | <4.3e−14, derived | 6.938893903907228e−18 |
| SevenNet, float32 | 0.002 | 1.0814517736434937e−5 | 3.116115094826087e−7 | 9.313225746154785e−10 |
| Orb conservative, float64 | 1e−5 | 1.9056382334755803e−10 | 4.369858587396219e−12 | 5.204170427930421e−18 |

Halving the step gave maximum force/stress errors of $7.874\times10^{-11}/1.963\times10^{-11}$ for NequIP, $2.772\times10^{-5}/7.098\times10^{-7}$ for SevenNet and $3.151\times10^{-10}/3.846\times10^{-12}$ for Orb. Single-precision subtraction limits resolution in SevenNet. For these fixtures the control tolerances are $10^{-8}$ for either double-precision derivative and $5\times10^{-5}$ for force and $2\times10^{-6}$ for stress in single precision. These are descriptive tolerances for this run. Exact comparisons apply to integers, edge identities, splits and canonical strings.

**Periodicity.** For an allowed integer image $n$, $d_{ijn}=x_j-x_i+nH$. A minimum image minimizes $\|d_{ijn}\|$. An all-image graph contains every directed tuple $(i,j,n)$ with $0<\|d_{ijn}\|<r_c$. In small cells this retains multiple images, including $i=j,n\ne0$. No coincident distinct sites occur. For the generic enumeration, $s=XH^{-1}$ gives a safe finite bound

$$
|n_k|\le \left\lceil r_c\|(H^{-1})_{:k}\|_2+\max_i s_{ik}-\min_i s_{ik}\right\rceil .
$$

The Orb script checks this set against ASE before scoring. For the four-site Cu cell, $[-2,2]^3$ suffices. NequIP and SevenNet each returned all 72 edges at 4.1 Å, including 24 self images. SevenNet's separate force model uses 3.3 Å. Neither graph transform takes a per-site cap in this call. Hard caps and global storage budgets are evaluated separately below.

**Reuse.** For each calculator we evaluated a common sequence with fixed weights, comparing energy and every force component against a fresh wrapper at each step. The four configurations are the original, one species substitution, the original composition with lattice and positions multiplied by 1.035, and the original again. Cu→Ni applies to NequIP, SevenNet and Orb. Ar→Ne applies to TorchMD-Net. All four printed `reuse [0.0, 0.0, 0.0, 0.0]`. The comparison is a zero check on each quantity, without interpreting the maximum of unlike units as a physical observable. Charge-only metadata and imported single-point records follow separate paths.

## Discrepancy cards

Each card identifies its executable block and the relevant lines within it. The [reproduction section](#reproduction) includes the actual programs, shared fixtures and outputs. Each proposed remedy is a local mathematical or implementation change. No upstream source was edited.

<a id="e01"></a>

### E01 · e3nn · Double-precision Wigner composition

**Run** [eq.py](#eq-py), lines 1–16. Set $A=R_y(0.7)R_x(1.1)R_y(-2.2)$ and $B=R_y(-0.9)R_x(0.5)R_y(1.2)$ in float64. The identities are $D(AB)=D(A)D(B)$ and $D(A)^\mathsf{T}D(A)=I$.

| Default dtype | Output dtype | ℓ = 6 composition residual | Orthogonality residual | ℓ ≤ 1 Cartesian block residual for either sign |
|---|---|---:|---:|---:|
| float32 | float64 | 1.8310673594867932e−6 | 1.199040866595169e−14 | 2.1981126968606546e−7 |
| float64 | float64 | 8.770761894538737e−15 | 1.354472090042691e−14 | 1.4432899320127035e−15 |

**Mechanism.** `e3nn/o3/_wigner.py:11-25,43-59,94-99` constructs ladder coefficients and the complex basis in the global default precision before multiplying by the angles. Exponentials of rounded skew generators can remain orthogonal while losing the group law to first order in generator error. The returned dtype alone misses that loss.

**Correction.** Build ladder square roots and the corresponding complex basis in the angle precision from the start, using complex128 for real float64. Setting the default to float64 before the call recovered the second row.

<a id="e02"></a>

### E02 · e3nn · Euler poles erase small rotations and corrupt gradients

**Run** [eq.py](#eq-py), lines 17–22 and 34–37. For $(0.4,10^{-4},0.8)$ in float32 the recovered middle angle was 0. The rotation matrix changed by 9.210609277943149e−5. At $\pi-10^{-4}$ the reconstruction error was 9.223118104273453e−5. At the poles themselves the two forward errors were 5.960464477539063e−8 and 1.7881393432617188e−7. The non-unique Euler angles at the poles are immaterial to this matrix test.

**Mechanism.** `e3nn/o3/_rotation.py:404-409,693-697` computes $\beta=\arccos y_1$ for $y=Re_y$. The normalized cosine rounds to ±1 while transverse information survives. `e3nn/o3/_irreps.py:197-200` uses this chart even for the vector representation. At $x=0$, $D^{1o}(R_x(x))_{21}=\sin x$ gave the correct value 0 and a `nan` derivative versus the analytic 1. Here both the polar derivative and the azimuth at the origin are singular.

**Correction.** $\operatorname{atan2}(\sqrt{y_0^2+y_2^2},y_1)$ reduced the two near-pole matrix errors to 0 and 5.960464477539063e−8. For derivatives at the pole, bypass Euler extraction with $D^{1o}(R)=R$ or a differentiable Cartesian representation. The angle substitution alone gives no such gradient guarantee.

<a id="e03"></a>

### E03 · NequIP · Length conversion changes derivatives without rescaling geometry

**Run** [nq.py](#nq-py), lines 1–34, with the standard species and neighbor transforms. With $L=0.529177210903$ Å per model length and one eV per model energy, the adapter returned $F_{1x}=-0.2903463727588142$ versus −0.1536446836425398 by energy differences. $\sigma_{xx}=0.28609175940436227$ versus 0.042394424777970924. The maximum stress residual was 0.24369733462639134 and remained 0.24369733459413517 at half step.

**Mechanism.** `nequip/integrations/ase.py:102-115,129-153` passes ASE geometry to the supplied transforms unscaled but multiplies the output derivatives by $1/L$ and $1/L^3$. For energy factor $U$ the consistent function is $E_{\rm ASE}(X,H)=U E_m(X/L,H/L)$. The reported derivatives assume this input transformation. The energy in this test used $U E_m(X,H)$. A 4.1-model-unit cutoff saw 72 edges versus 0 on the explicitly converted coordinates. The FD numbers differentiate the energy actually served, not the corrected model.

**Correction.** Convert positions and cell once, before neighborhood construction. Keep the derivative factors. For callers with an explicit input-unit transform, avoid converting twice. The unit-scale result is NEG-2.

<a id="e04"></a>

### E04 · NequIP · Stale single-point training labels

**Run** [nq.py](#nq-py), lines 36–49. A two-site harmonic fixture with $E=(r-1)^2$ has zero energy and force at 1 Å. After moving atom 1 to 1.25 Å, ASE flagged `['positions']`. The imported energy and $F_{1x}$ remained 0 and 0. Analytically the new values are 0.0625 and $-2(1.25-1)=-0.5$. For a Cu→Ni substitution, ASE flagged `['numbers']`. The copied label was 2.129379466021677 versus a fresh model evaluation of 4.555509135518488.

**Mechanism.** `nequip/data/ase.py:81-89` deep-copies the raw single-point result dictionary even if the attached atomic state changed. This tests data ingestion after editing an ASE frame. Ordinary live calculator reuse passed.

**Correction.** Before promoting single-point labels, require `not atoms.calc.check_state(atoms)`. Reject stale labels with the changed fields or require a recomputation. The import routine cannot infer a new physical target.

<a id="e05"></a>

### E05 · TorchMD-Net · Coulomb energy depends on coordinate units

**Run** [td.py](#td-py), lines 1–15. Use $q=(+1,-1)$, $r=4\times10^{-10}$ m and a fully enabled switching function. With the implementation's constant $K=2.30707\times10^{-28}$ J m and $J_e=1.602176634\times10^{-19}$ J/eV, $E=-K/(J_e r)$ and $F_{1x}=-K\,10^{-10}/(J_e r^2)$ in eV/Å.

| Coordinates | Energy (eV) | Force on second ion (eV/Å) |
|---|---:|---:|
| 4 Å | −35.998995851040476 | −8.99974896276012 |
| 0.4 nm | −3.5998995851040476 | −0.8999748962760121 |
| Analytic | −3.5998995851040476 | ≈ −0.899974896276012 |

**Mechanism.** `torchmdnet/priors/coulomb.py:23-26,107-123` computes $d_{\rm nm}=10^9 s d$ for dataset length scale $s$ in metres, then divides by $s d_{\rm nm}$ instead of $10^{-9}d_{\rm nm}$. The excess factor is $10^{-9}/s$. The factor of one half correctly cancels double enumeration.

**Correction.** Once distances are in nm, use $K\,10^9/J_e$ as the prefactor. Convert all box lengths and switch radii consistently. The measured unit error already occurs without PBC.

<a id="e06"></a>

### E06 · TorchMD-Net · D2 omits the periodic Ar image

**Run** [td.py](#td-py), lines 1–10 and 16–19. A 12 Å cube with cutoff 5 Å gives the same 4 Å minimum distance for separations 4 and 8 Å. The prior returned −0.011592641234042354 and 0 eV, respectively. For either configuration the single-pair calculation gives

$$
E_{\rm D2}=-\frac{4.61}{(0.4)^6}\,
\frac{1}{1+\exp[-20(0.4/0.319-1)]}\frac{1}{N_A J_e}
=-0.011592641234042354\ \mathrm{eV}.
$$

**Mechanism.** The Ar parameters are at `torchmdnet/priors/d2.py:69,109`. The model forwards the cell at `torchmdnet/models/model.py:620-623`. The prior accepts it at `torchmdnet/priors/d2.py:163-170` but calls `self.distances(pos, batch)` at line 179. The empty list then returns the input energy at lines 183–184, bypassing the damped sum at lines 187–201.

**Correction.** Forward `box=box` to the neighbor routine in the same units as positions before converting the distances to nm. These dimensions satisfy the half-box condition.

<a id="e07"></a>

### E07 · TorchMD-Net · Cell lists use the first box for every sample

**Run** [td.py](#td-py), lines 20–30. Place one pair at 10 Å separation in each of two cubes of widths 12 and 15 Å. The minimum distances are 2 and 5 Å. At 3 Å cutoff the directed reference is `[2.0, 2.0]`. The brute backend returned that list. The cell backend returned `[2.0, 2.0, 2.0, 2.0]`. The second box on its own produced `[]` with both backends.

**Mechanism.** `torchmdnet/models/utils.py:160-162,246-247` allows per-sample cells. `torchmdnet/extensions/warp_ops/neighbors.py:222-236,254,267-274` selects `box_vectors[0]` and sends only its diagonal. `torchmdnet/extensions/warp_kernels/neighbors_cell.py:125-134` wraps every coordinate as $d_k-L_k\operatorname{round}(d_k/L_k)$ using this shared vector.

**Correction.** Build and index the grid and wrapping lengths by batch member, or dispatch heterogeneous boxes to the brute routine.

**Backend boundary.** With $a=(12,0,0),b=(4,12,0),c=(0,0,12)$ and $d=(4,10,0)$, $d-b=(0,-2,0)$. Brute returned two 2 Å edges. Cell returned none because the diagonal-only calculation gives $\sqrt{20}>3$. The cell kernel states an orthogonal-only restriction at line 5. This is a dispatch limitation, excluded from the discrepancy count. Both backends gave zero edges for one site with a 3 Å cutoff, as required by the box size.

<a id="e08"></a>

### E08 · TorchMD-Net · ASE treats an open axis as periodic

**Run** [ta.py](#ta-py), lines 1–10 and 41–50, using the locally saved float32 ET. Two Ar sites differ only by 9 Å in $z$. Lateral periods are 12 Å and the model cutoff is 4 Å. With $z$ open, the energy must equal the isolated-pair value since no cross-site image lies in range.

| PBC mask | Energy (eV) | $F_{1z}$ (eV/Å) |
|---|---:|---:|
| F F F, reference for open z | 0.15886816382408142 | −0.0 |
| T T F | 0.1548616588115692 | 0.008666018955409527 |
| T T T | 0.1548616588115692 | 0.008666018955409527 |

**Mechanism.** `torchmdnet/calculators.py:270-274,310-319` turns `atoms.pbc.any()` into a full box. This creates a 3 Å image across the open face. The reported force follows that fictitious interaction. Fresh calculators were used for each mask.

**Correction.** Enforce $n_z=0$ in the image search for this mask. Reject mixed periodicity explicitly when the underlying model cannot express it.

<a id="e09"></a>

### E09 · SevenNet · Atomic virials keep the internal shear order

**Run** [seven.py](#seven-py), lines 13–28. Request `compute_atomic_virial=True`. Compare the sum of `get_stresses()`, interpreted as per-atom virials, against $-V\sigma$ and the negative strain derivative. The three diagonal terms agree to float32 precision with the total virial.

| ASE shear slot | Raw sum (eV) | $-V\sigma$ (eV) | Negative central strain derivative (eV) |
|---|---:|---:|---:|
| yz | −0.05610738694667816 | −0.031171307688555687 | −0.031163915991783142 |
| xz | −0.03117130696773529 | −0.012374931625934553 | −0.012373551726341248 |
| xy | −0.012374931946396828 | −0.05610738952432295 | −0.0561010092496872 |

**Mechanism.** `sevenn/nn/force_output.py:198-215,225-237` forms the negative edge moment with shear order $(xy,yz,zx)$. `sevenn/calculator.py:173-177` reverses the stress sign and permutes only the global output. The atomic array retains native order, even though callers retrieve it through ASE's six-component interface. This is a convention mismatch. The global stress agrees with the energy derivatives.

**Correction.** Apply `[:,[0,1,2,4,5,3]]` to the atomic virials when exporting them in ASE order. Retain their virial sign and energy units. A stress density would additionally require a specified volume partition.

<a id="e10"></a>

### E10 · SevenNet · A neighbor-search cell escapes into slab metadata

**Run** [seven.py](#seven-py), lines 7–12. Translate a 2×2×3 Cu(111) film with 5 Å vacuum rigidly along the open axis. With `with_shift=True`, the physical cell height stays 14.156921938165306 Å. The declared volume remains 317.78578466092665 Å³.

| Translation | Graph height (Å) | Determinant of graph cell (Å³) |
|---|---:|---:|
| 0 Å | 228.53074360871938 | 5129.916092922508 |
| 10 Å | 453.5307436087194 | 10180.57624779334 |

**Mechanism.** In the matscipy path, `sevenn/train/dataload.py:39-55,84-89` sets the open row to $5r_c(1+\max_{ia}|X_{ia}|)e_z$ in place. Lines 108–111 and 123–129 return this working array beside the original volume. A rigid shift thus changes the graph cell. The ASE object itself keeps its cell. A consumer that recomputes volume from the graph cell would get a different normalization from one reading the stored volume.

**Correction.** Modify a private copy for the search. Store the original lattice and its volume together. Preserve any artificial padding only as internal search state.

<a id="e11"></a>

### E11 · Orb-models · Lattice basis dependence of a full supercell graph

**Run** [og.py](#og-py), lines 1–35, with `knn_scipy` and `half_supercell=False`. Start from a cubic 2×2×2 conventional fcc supercell, $H=7.2I$. Change to $H'=UH$ with rows of $U$ given by $(1,0,0),(2,1,0),(0,0,1)$ and wrap positions. Since $\det U=1$, this preserves the lattice and the infinite atomic arrangement. At 6 Å, direct enumeration and ASE both give 2,496 directed edges in either basis. Orb gives 2,496 then 2,288, with 208 missing and zero extra. The cap of 120 exceeds the required 78.

**Mechanism.** `orb_models/common/atoms/graph_featurization.py:125-155,635-637` takes integer translations within the radius and expands them by $\{-1,0,1\}^3$. Here only the origin is within 6 Å as a lattice vector. An atom displacement can still cancel a longer translation. One missing tuple is $(0,3,-2,0,0)$, with length 5.692099788303081 Å.

**Correction.** Enumerate image coefficients using the reciprocal bounds above, then filter by actual pair separation. A reduced basis can lower the enumeration cost. This finding concerns the SciPy path and a non-reduced basis.

<a id="e12"></a>

### E12 · Orb-models · Reversal skips the first atom of the first image

**Run** [og.py](#og-py), lines 1–27 and 36–40. In a 108-site fcc cube with $r_c=5$ Å, put the site near $(0,9,9)$ first. The half-supercell graph has 4,533 edges versus 4,536 by enumeration. Put that same site last and all 4,536 return. The example $(0,72,-1,1,1)$ has length 4.409081537009722 Å. The required maximum degree is 42.

**Mechanism.** `orb_models/common/atoms/graph_featurization.py:46-50,641-654` stores the central cell first and then image $(1,-1,-1)$. An image receiver is encoded as $j'=cN+j$. At lines 410–419 the test `j' > N` misses $c=1,j=0$, so the reverse edge is never created. This defect occurs without the skew basis of E11. The half-supercell optimization was enabled explicitly.

**Correction.** Reverse when $j'\ge N$, or when the image offset is nonzero. Check the bijection $(i,j,n)\leftrightarrow(j,i,-n)$ before capping.

<a id="e13"></a>

### E13 · Orb-models · Charge changes bypass calculator invalidation

**Run** [of.py](#of-py), lines 8–29. An unconditioned conservative model has an exposed experimental `LatentChargeHead` with default total-charge enforcement. For fixed water geometry change $(Q,\mathrm{multiplicity})$ from $(0,1)$ to $(1,2)$. The neutral sum and reused cation sum were both −2.220446049250313e−16 e. A fresh calculator gave 0.9999999999999998 e for the cation.

**Mechanism.** `orb_models/forcefield/forcefield_adapter.py:531-542` transfers charge and spin. `orb_models/forcefield/models/forcefield_heads.py:752-765` projects raw values as $q_i=\tilde q_i-\overline{\tilde q}+Q/N$ at unit scale. The sum must be $Q$. But `orb_models/forcefield/inference/calculator.py:56-63,70-87` checks the metadata only for a `ChargeSpinConditioner`. This fixture printed `conditioner None charge aware False`. Only the sum constraint is being tested. The accuracy of individual partial charges is unknown.

**Correction.** Include charge and spin in the cache key whenever any active head or energy term depends on them. Recompute on a change, including metadata addition or removal.

<a id="e14"></a>

### E14 · skfp · Generic scaffold groups use object identity

**Run** [split.py](#split-py), lines 1–26. Define $M$ as RDKit Murcko extraction and $G$ as genericization. The group key is $k(m)=\operatorname{canonicalSMILES}(M(G(M(m))))$. The required intersection of train and test keys is empty. With `use_csk=True` the deterministic test indices were `[0,1,2,3]` and the randomized indices were `[2,5,8,10]`. Both shared `C1CCCCC1` with training. For the deterministic split all four held-out rows therefore have a known generic skeleton.

**Mechanism.** `skfp/model_selection/splitters/scaffold_split.py:133-143,346-360` deep-copies each molecule and uses a newly constructed RDKit `Mol` as a dictionary key in the generic path. Structurally equal copies need not be equal dictionary keys. The normal path uses strings. `skfp/model_selection/splitters/randomized_scaffold_split.py:144-146` shuffles groups from that same helper.

**Correction.** Remove stereochemistry according to policy and serialize the final generic scaffold as a canonical string before grouping. Allocate intact groups, reporting the resulting sizes when exact quotas are infeasible.

#### Which related pairs crossed the split?

The four pairs at rows (0,1), (2,3), (4,5) and (6,7) represent opposite 1-phenylethanol configurations, 2-pyridone/2-hydroxypyridine, benzoic acid/sodium benzoate, and duplicate acetaminophen. Charge-parent then tautomer-parent canonicalization matched the last three pairs and retained the first pair's opposite stereo labels. A 1 means exactly one member entered the test fold. Every split covered each input row once.

| Split, 25% target | Sorted test indices | Stereo | Tautomer | Salt | Duplicate |
|---|---|---:|---:|---:|---:|
| Scaffold, default | 2, 3, 8, 10 | 0 | 0 | 0 | 0 |
| Scaffold, generic | 0, 1, 2, 3 | 0 | 0 | 0 | 0 |
| Randomized generic, seed 7 | 2, 5, 8, 10 | 0 | 1 | 1 | 0 |
| Butina | 11, 12, 13, 15 | 0 | 0 | 0 | 0 |
| MaxMin, seed 42 | 5, 8, 10, 11 | 0 | 0 | 1 | 0 |
| Stratified MaxMin, seed 42 | 4, 6, 8, 10 | 0 | 0 | 1 | 1 |

Butina clusters ECFP4 distances at `skfp/model_selection/splitters/butina_split.py:353-366`. MaxMin selects test rows then sends the complement to training at `skfp/model_selection/splitters/maxmin_split.py:132-143`. Maximizing within-test diversity does not enforce cross-fold parent exclusion. These observations are leakage risks under a parent-disjoint study design. Only the violation of requested generic grouping is counted here. Group normalized parents before picking rows if parent exclusion is the scientific objective.

<a id="e15"></a>

### E15 · skfp · Integer test size is applied once per class

**Run** [split.py](#split-py), lines 37–40 with the same 16 structures and two equal classes. A fraction of 0.25 selected 4 samples with counts `[2,2]`. The accepted integer 4 selected `[4,6,8,9,10,11,13,15]`, counts `[4,4]`. The expected global quota is 4 and there is no rounding ambiguity.

**Mechanism.** `skfp/model_selection/splitters/maxmin_split.py:357-363,384-388` annotates fractions but discusses integer sizes relative to the whole dataset. Lines 446–463 pass the full size into every class-specific call. The size validator at `skfp/model_selection/splitters/utils.py:33-44` therefore runs on each class. For $C$ classes each larger than $k$, $n_{\rm test}=Ck$ instead of $k$. The result depends on the accepted integer convention.

**Correction.** Allocate $\lfloor k n_c/N\rfloor$ to each class and distribute remaining places by largest fractional remainders, respecting class capacities. Alternatively reject integers consistently if only fractions are supported.

<a id="e16"></a>

### E16 · skfp · Bulk Tanimoto computes query-to-query distances

**Run** [ad.py](#ad-py). For eight count ECFPs let $c=N^{-1}\sum_i x_i$. The independent distance follows the dot-product convention at `skfp/distances/tanimoto.py:513-517,529-540`,

$$
d(x,c)=1-\frac{x^\mathsf{T}c}{x^\mathsf{T}x+c^\mathsf{T}c-x^\mathsf{T}c}.
$$

Aspirin alone returned `[0.0]` versus `[0.3854193885550039]`. Aspirin and acetaminophen returned `[0.0,0.5402298850574713,0.5402298850574713,0.0]` versus `[0.3854193885550039,0.43231212359256355]`. The fitted 99th percentile was 0.8888888888888888 versus 0.6169324896646994.

**Mechanism.** `skfp/applicability_domain/distance_to_centroid.py:174-189,215-219` stores the bulk function without binding the centroid. The one-argument route at `skfp/distances/tanimoto.py:504-510,601` compares the query matrix to itself. Flattening gives $m^2$ entries for $m$ queries. Every singleton receives its self-distance.

**Correction.** Bind the second argument to `self.centroid_` during both fit and inference and return the sole column. Calibrate the percentile on $N$ distances to the fitted centroid.

<a id="e17"></a>

### E17 · SELFIES · Mapped alanine retains its stereochemistry but loses correspondence

**Run** [sf.py](#sf-py), lines 27–32. The strict input `[NH2:1][C@@H:2]([CH3:3])[C:4](=[O:5])[OH:6]` became `[NH2][C@@H1]([CH3])[CH0](=[OH0])[OH1]`. RDKit reported map vectors `[1,2,3,4,5,6]` and `[0,0,0,0,0,0]`. Removing the original maps gave the same canonical `C[C@H](N)C(=O)O` on both sides.

**Mechanism.** `selfies/utils/smiles_utils.py:11-19,146-150,176-183` accepts the atom-class suffix and assigns its capture to `_`. No class is carried by the atom object. Thus for the map field $m_i$ the round trip implements $m'_i=0$ rather than $m'_i=m_i$. This is a representation limit for mapped reaction data. It does not alter the molecular graph.

**Correction.** Preserve an explicit atom-order side table and reattach it after validating correspondence, or reject mapped inputs when a lossless mapped round trip is requested.

<a id="e18"></a>

### E18 · SELFIES · Branch attribution indices point at different tokens

**Run** [sf.py](#sf-py), lines 34–39. For a single fragment, independently tokenize the encoder string into bracketed symbols $t$. Each returned record $(i,u)$ should have $t_i=u$. Attribution mode returned the same SELFIES text as ordinary encoding. The mismatched record counts are lower bounds on misalignment because a wrong index can point to an identical symbol.

| Molecule | Records | Unique indices | Mismatched tokens | Example at zero-based index |
|---|---:|---:|---:|---|
| Aspirin | 19 | 17 | 2 | 3 claims `[=Branch1]`, contains `[C]` |
| Acetaminophen | 17 | 15 | 2 | 11 claims `[Branch1]`, contains `[C]` |
| Ibuprofen | 25 | 19 | 5 | 9 claims `[=O]`, contains `[=C]` |
| Levodopa | 24 | 20 | 6 | 9 and 13 claim `[O]`, contain `[Branch1]` |

**Mechanism.** `selfies/encoder.py:190-212` recurses with the local prefix length, dropping the enclosing offset. It then records the branch marker using the final index after appending the length tokens. For enclosing offset $a$, preceding local length $p$ and $q$ length tokens, the marker belongs at $a+p$ and the child begins at $a+p+1+q$. The code can assign the marker the last length token's index and misplace nested atoms.

**Correction.** Reserve the marker index immediately. Construct child records relative to zero, then translate all of them by the exact child offset once. Verify both a one-to-one index cover and token equality after flattening.

## Five verified controls

<a id="neg-1"></a>

### NEG-1 · e3nn · Cartesian parity, tensor products and grouped sums

[eq.py](#eq-py), lines 7–32, uses the independent action $\operatorname{diag}(1,s,A,sA)$ on `0e+0o+1e+1o` for $R=sA$, $s=\pm1$. In float64 with a float64 default, both signs had max error 1.4432899320127035e−15. Pure inversion had exactly zero residual. Wigner orthogonality and composition are recorded in E01. `e3nn/o3/_irreps.py:772-788` handles the determinant and parity.

For $v=(1,2,3)$ and $w=(4,5,6)$, $v\cdot w=32$. Component, norm and no irrep rescaling at `e3nn/o3/_tensor_product/_tensor_product.py:298-318` give $(32/\sqrt3,32\sqrt3,32/\sqrt3)$, measured as $(18.475208614068027,55.425625842204084,18.475208614068027)$. Two scalar paths with two and one elements give $6/\sqrt3$, $3/2+3/\sqrt2$ and $6$ for element, path and no path normalization. Outputs were 3.4641016151377544, 3.621320343559643 and 6.0. The additive helper at `e3nn/nn/models/gate_points_2101.py:20-24` returned float64 rows `[[4,5,6],[-2,4,4],[0,0,0]]`, exactly the grouped sums including an empty bin.

<a id="neg-2"></a>

### NEG-2 · Conservative model derivatives and elemental shifts

[nq.py](#nq-py), lines 18–27, gives −0.15364468373231208 versus −0.1536446836425398 eV/Å for $F_{1x}$ and 0.04239442482189884 versus 0.042394424777970924 eV/Å³ for $\sigma_{xx}$. `nequip/nn/grad_output.py:217-236,249-276` negates the position gradient and divides the strain derivative by the absolute cell volume. With unchanged weights, shifting Cu by 1 and Ni by 2 changed the Cu₃Ni energy by exactly $3(1)+2=5$ eV, consistent with `nequip/nn/atomwise.py:268-281`.

The cross-model table gives all-component error bounds. Additional direct checks are SevenNet's $E-\sum_i E_i=0$ at `sevenn/calculator.py:167-173`, Orb's $F_{1x}=-0.00038426736054849274$ versus −0.0003842675511123161 at `orb_models/forcefield/models/forcefield_utils.py:176-241`, and TorchMD-Net's $F_{1x}=-0.036206138236827744$ versus −0.036206138320782344 at `torchmdnet/models/model.py:626-636`. The corresponding water $xy$ force moment divided by volume is −1.9530774497280682e−5 versus −1.953077449157438e−5 by strain. No native TorchMD-Net stress output was available.

<a id="neg-3"></a>

### NEG-3 · Triclinic image membership and nearest-neighbor cutoff

[og.py](#og-py), lines 4–29, returned 72 of 72 tuples at 4.1 Å with 24 nontrivial self images and 18 neighbors per site. At $k=8$ there were 32 of the original 72 directed edges, eight per site and no self images. All four sorted distance sequences matched the nearest eight enumerated distances within $10^{-12}$ Å. `orb_models/common/atoms/graph_featurization.py:343-367` queries $k+1$ entries and removes the central self hit.

Two limits matter when comparing backends.

- [td.py](#td-py), lines 31–33, uses a five-site cross. `max_num_pairs=-2` yielded 8 edges with degrees `[4,1,1,1,1]`, all physically in range. `torchmdnet/models/utils.py:151-154,280-301` implements a global $2N=10$ capacity and checks overflow. This budget does not perform per-site nearest-two selection.
- At 3 Å, the Orb SciPy graph of a film with mask T T F and 1 Å vacuum on each side had 144 edges against 120 allowed. `orb_models/common/atoms/graph_featurization.py:555,629-637,703` explicitly excludes partial periodicity and uses any periodic axis to trigger 3D replication. The extra 24 are outside the documented domain. Enforce the axis mask or reject that input. This result is excluded from the 18.

<a id="neg-4"></a>

### NEG-4 · Fingerprint and preprocessing fidelity

[split.py](#split-py), lines 27–36. The Morgan reference has radius 2, chirality enabled and 2,048 bins. The RDKit path reference disables count simulation. Direct RDKit generators and the skfp wrappers were compared element by element for all 16 molecules.

| Representation | skfp sum | RDKit sum | Unequal entries out of 32,768 |
|---|---:|---:|---:|
| Chiral ECFP bits | 252 | 252 | 0 |
| Chiral ECFP counts | 396 | 396 | 0 |
| RDKit path bits | 2,289 | 2,289 | 0 |
| RDKit path counts | 5,064 | 5,064 | 0 |

`skfp/fingerprints/ecfp.py:208-228` and `skfp/fingerprints/rdkit_fp.py:223-243` delegate to the corresponding generator methods. This tests wrapper configuration and output fidelity. For `MolStandardizer(largest_fragment_only=True)` at `skfp/preprocessing/standardization.py:123-140`, all 16 canonical outputs matched RDKit `Cleanup(FragmentParent(m))`. Sodium benzoate gave `O=C([O-])c1ccccc1`. Parent-fragment selection leaves an anion here, so a charge-parent operation is a separate grouping choice.

<a id="neg-5"></a>

### NEG-5 · Strict SELFIES identity on drugs and chemical stress cases

[sf.py](#sf-py), lines 1–26. The input panel includes aspirin, acetaminophen, ibuprofen and (S)-naproxen, active ingredients described in [FDA's OTC ingredient guide](https://www.fda.gov/drugs/safe-use-over-counter-pain-relievers-and-fever-reducers/best-way-take-your-over-counter-pain-reliever-seriously-four-panel-brochure). The naproxen configuration follows the [FDA chemistry review](https://www.accessdata.fda.gov/drugsatfda_docs/anda/2001/75-390_Naproxen_chemr.pdf#page=4) and RDKit returned `[(8,'S')]`. The inline SMILES represent active molecules and structural probes. They do not encode formulated products or a representative drug sample.

For each input $s$, compare the RDKit signature of $s$ and $\operatorname{decoder}(\operatorname{encoder}(s,\mathrm{strict=True}))$. The signature includes canonical isomeric SMILES, molecular formula, total formal charge, radical electron count, isotope list and aromatic atom count. `selfies/encoder.py:64-94` handles Kekulé conversion, constraints and ring chirality. `selfies/decoder.py:55-73,220-249` reconstructs fragments and rings.

The script printed `identity 28 []`. Both alanine configurations remained distinct, as did `C/C=C/C(=O)O` and `C/C=C\C(=O)O`. The remaining probes include a zwitterion, salt, isotope-labeled stereocentre, methyl and nitroxide radicals, aromatic species, macrocycles, bridged rings, P(V), S(VI) and stereogenic sulfur. This finite panel demonstrates 28 matches under the specified signature. It establishes no universal round-trip guarantee.

## Reproduction

Use the pinned source trees above with the listed dependencies on the designated CPU. In a scratch working directory, save each named Python block verbatim. The host-specific paths have been omitted. Set `SRC` to the parent of the seven checkout roots, using the repository names as directory names or substituting their actual locations. The run used full source trees for e3nn, NequIP and Orb, plus sparse source trees for the other four packages. SevenNet needs distribution metadata in the temporary environment for its version lookup. The imports themselves must resolve to the checkout sources.

```sh
set -eu
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$SRC/e3nn:$SRC/nequip:$SRC/orb-models:$SRC/torchmd-net:$SRC/SevenNet:$SRC/selfies:$SRC/scikit-fingerprints"
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/cache" TORCH_HOME="$PWD/cache/torch"
export TORCH_EXTENSIONS_DIR="$PWD/cache/ext" WARP_CACHE_PATH="$PWD/cache/warp"
export NUMBA_CACHE_DIR="$PWD/cache/numba" MPLCONFIGDIR="$PWD/cache/mpl"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"
python versions.py
for driver in eq nq td ta seven of og split ad sf
do
    python "$driver.py"
done
for driver in nq seven of
do
    python refine.py "$driver"
done
```

Every driver runs in a separate Python process, avoiding cross-model default dtype and seed changes. `common.py` is imported by the atomistic drivers. The ten benchmark drivers, the import audit and three step-refinement runs each returned status 0. The main scripts were compared with their executed files before cleanup. The step-refinement block reproduces the additional commands used for the half-step check. Transcripts omit runtime and kernel startup messages. The step-refinement transcript includes each process status before its half-step results and omits the repeated primary output. Numbers are reported at the printed precision. Thread settings, PyTorch builds and neighbor ordering may affect final digits. Orb warns that its charge head is experimental. The isolated Ar pair triggers a zero-vector warning in TorchMD-Net. Both are relevant to interpreting the fixtures.

<a id="versions-py"></a>

### `versions.py` · Import and revision audit · results in the source table

```python
import importlib,os,subprocess as sp
from pathlib import Path
for d,n in zip(os.environ['PYTHONPATH'].split(':'),'e3nn nequip orb_models torchmdnet sevenn selfies skfp'.split()):
    m=importlib.import_module(n)
    assert Path(m.__file__).is_relative_to(d),m.__file__
    git=lambda *x:sp.check_output(['git','-C',d,*x],text=True).strip()
    print(n,getattr(m,'__version__','no-module-version'),git('rev-parse','HEAD'),git('status','--porcelain'),git('remote','get-url','origin'))
```

<a id="common-py"></a>

### `common.py` · Shared Cu geometry, all-coordinate differences, six strains, edge enumeration and calculator reuse

```python
import numpy as np, torch
from ase import Atoms
from ase.build import bulk, fcc111
from ase.neighborlist import neighbor_list
def probe(a,calc,h):
    a.calc=calc
    F=a.get_forces()
    S=a.get_stress()
    def e(t,i=None,j=None):
        b=a.copy()
        if i is None: b.positions[1,0]+=t
        else:
            A=np.eye(3)
            A[i,j]+=t/2
            A[j,i]+=t/2
            b.set_cell(a.cell.array@A,scale_atoms=True)
        b.calc=calc
        return b.get_potential_energy()
    f=(e(-h)-e(h))/(2*h)
    ff=np.empty_like(F,dtype=float)
    for q in np.ndindex(F.shape):
        b=a.copy()
        b.calc=calc
        b.positions[q]-=h
        lo=b.get_potential_energy()
        b.positions[q]+=2*h
        ff[q]=(lo-b.get_potential_energy())/(2*h)
    s=np.array([(e(h,i,j)-e(-h,i,j))/(2*h*a.get_volume())
                for i,j in [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]])
    print('Fx,FD,sumFmax',*[float(x) for x in (F[1,0],f,abs(F.sum(0)).max())])
    print('stress',S.tolist(),'FD',s.tolist(),'max',abs(s-S).max())
    print("maxForceError",np.max(abs(ff-F)))
    return s
def reuse(a,make,symbol):
    calc=make()
    errs=[]
    for k in range(4):
        b=a.copy()
        if k==1: b[0].symbol=symbol
        if k==2: b.set_cell(a.cell.array*1.035,scale_atoms=True)
        b.calc=calc
        E,F=b.get_potential_energy(),b.get_forces()
        b.calc=make()
        errs.append(float(max(abs(E-b.get_potential_energy()),abs(F-b.get_forces()).max())))
    print('reuse',errs)
def xtal():
    a=bulk('Cu','fcc',a=3.6,cubic=True)
    a.set_cell([[3.65,0,0],[.31,3.6,0],[.04,.12,3.51]],scale_atoms=True)
    a.positions[1]+=[.08,.02,.015]
    return a
def edges(a,r,e,u):
    from itertools import product
    ref={(i,j,*n) for i,j in product(range(len(a)),repeat=2)
         for n in product(range(-2,3),repeat=3) if (i!=j or any(n))
         and np.linalg.norm(a.positions[j]-a.positions[i]+n@a.cell.array)<r}
    got=set(map(tuple,np.c_[e.T,u]))
    assert len(got)==e.shape[1]
    print('edges',len(got),len(ref),len(got^ref),'self',sum(int(x==y) for x,y,*_ in got))
```

<a id="eq-py"></a>

### `eq.py` · E01, E02 and NEG-1 · O(3) and tensor algebra

```python
import math, torch as t
from e3nn import o3
from e3nn.nn.models.gate_points_2101 import scatter
def R(a,b,c,d=t.float64):
    return o3.angles_to_matrix(*t.tensor([a,b,c],dtype=d))
def err(x): return abs(x).max().item()
for d in [t.float32,t.float64]:
    A,B=R(.7,1.1,-2.2),R(-.9,.5,1.2)
    t.set_default_dtype(d)
    def D(x): return o3.Irrep('6e').D_from_matrix(x)
    W=D(A)
    print('D',d,W.dtype,err(W.T@W-t.eye(13)),err(D(A@B)-W@D(B)))
    for s in [1,-1]:
        U=o3.Irreps('0e+0o+1e+1o').D_from_matrix(s*A)
        ref=t.block_diag(t.ones(1,1),s*t.ones(1,1),A,s*A)
        print(s,err(U-ref),err(o3.Irreps('0e+0o+1e+1o').D_from_matrix(s*t.eye(3,dtype=t.float64))-t.diag(t.tensor([1,s,1,1,1,s,s,s]))))
    for b in [0.,1.e-4,math.pi-1.e-4,math.pi]:
        X=R(.4,b,.8,d)
        ang=o3.matrix_to_angles(X)
        y=X[:,1]
        alt=t.atan2(t.linalg.vector_norm(y[[0,2]]),y[1])
        print('beta',b,ang[1].item(),err(o3.angles_to_matrix(*ang)-X),err(o3.angles_to_matrix(ang[0],alt,ang[2])-X))
v=t.tensor([[1.,2.,3.],[4.,5.,6.],[-3.,2.,1.]])
out=scatter(v,t.tensor([1,0,1]),3)
print('scatter',out.dtype,out.tolist())
for n in ['component','norm','none']:
    p=o3.TensorProduct('1o','1o','0e',[(0,0,0,'uuu',False)],irrep_normalization=n)
    print(n,p(v[0],v[1]).item(),32/math.sqrt(3)*(3 if n=='norm' else 1))
for mode in ['element','path','none']:
    p=o3.TensorProduct('2x0e+0e','0e','0e',[(i,0,0,'uvw',True) for i in range(2)],
                       path_normalization=mode,internal_weights=False)
    print(mode,p(v[0],t.ones(1),t.ones(3)).item())

x=t.tensor(0.,requires_grad=True)
M=o3.matrix_x(x)
H=o3.Irrep('1o').D_from_matrix(M)
print('tangent',H[2,1].item(),t.autograd.grad(H[2,1],x)[0].item(),t.autograd.grad(o3.matrix_x(x)[2,1],x)[0].item())
```

<details>
<summary>Measured output · exit code 0</summary>

```text
D torch.float32 torch.float64 1.199040866595169e-14 1.8310673594867932e-06
1 2.1981126968606546e-07 0.0
-1 2.1981126968606546e-07 0.0
beta 0.0 0.0 5.960464477539063e-08 5.960464477539063e-08
beta 0.0001 0.0 9.210609277943149e-05 0.0
beta 3.141492653589793 3.1415927410125732 9.223118104273453e-05 5.960464477539063e-08
beta 3.141592653589793 3.1415927410125732 1.7881393432617188e-07 1.7881393432617188e-07
D torch.float64 torch.float64 1.354472090042691e-14 8.770761894538737e-15
1 1.4432899320127035e-15 0.0
-1 1.4432899320127035e-15 0.0
beta 0.0 0.0 5.551115123125783e-17 5.551115123125783e-17
beta 0.0001 9.999999973779312e-05 2.4150854113867e-13 2.220446049250313e-16
beta 3.141492653589793 3.1414926535900554 2.417386494972529e-13 0.0
beta 3.141592653589793 3.141592653589793 1.6653345369377348e-16 1.6653345369377348e-16
scatter torch.float64 [[4.0, 5.0, 6.0], [-2.0, 4.0, 4.0], [0.0, 0.0, 0.0]]
component 18.475208614068027 18.475208614068027
norm 55.425625842204084 55.425625842204084
none 18.475208614068027 18.475208614068027
element 3.4641016151377544
path 3.621320343559643
none 6.0
tangent 0.0 nan 1.0
```

</details>

<a id="nq-py"></a>

### `nq.py` · E03, E04 and NEG-2 · NequIP

```python
from common import *
from nequip.utils.global_state import set_global_state
from nequip.model import NequIPGNNModel
from nequip.integrations.ase import NequIPCalculator
from nequip.data.transforms import ChemicalSpeciesToAtomTypeMapper, NeighborListTransform
from nequip.data import from_ase
from ase.calculators.singlepoint import SinglePointCalculator
set_global_state()
types=['Cu','Ni']
def model(shifts):
    return NequIPGNNModel(seed=19,model_dtype='float64',r_max=4.1,type_names=types,
        num_layers=2,num_features=8,radial_mlp_width=8,avg_num_neighbors=12.,
        per_type_energy_shifts=dict(zip(types,shifts)),per_type_energy_scales=1.).eval()
m=model([1.,2.])
def make(L=1.,g=m):
    return NequIPCalculator(g,'cpu',length_units_to_A=L,transforms=[
        ChemicalSpeciesToAtomTypeMapper(types),NeighborListTransform(4.1)])
a=xtal()
d=make().atoms_to_data(a)
edges(a,4.1,d['edge_index'],d['edge_cell_shift'])
probe(a,make(),1.e-5)
reuse(a,make,'Ni')
a[0].symbol='Ni'
a.calc=make()
E=a.get_potential_energy()
a.calc=make(g=model([0.,0.]))
print('shifts',E-a.get_potential_energy())
a=xtal()
L=0.529177210903
probe(a,make(L),1.e-5)
print('unscaled edges',make(L).atoms_to_data(a)['edge_index'].shape[1])
b=a.copy()
b.set_cell(a.cell.array/L,scale_atoms=True)
print('scaled edges',make().atoms_to_data(b)['edge_index'].shape[1])

a=Atoms('H2',positions=[[0.,0.,0.],[1.,0.,0.]])
a.calc=SinglePointCalculator(a,energy=0.,forces=np.zeros((2,3)))
a.positions[1,0]+=0.25
d=from_ase(a)
print('spring',a.calc.check_state(a),d['total_energy'].item(),d['forces'][1,0].item(),
      (a.get_distance(0,1)-1)**2,-2*(a.get_distance(0,1)-1))
a=xtal()
a.calc=make()
old=a.get_potential_energy()
a.calc=SinglePointCalculator(a,energy=old)
a[0].symbol='Ni'
print("composition",a.calc.check_state(a),from_ase(a)['total_energy'].item())
a.calc=make()
print("new E",a.get_potential_energy())
```

<details>
<summary>Measured output · exit code 0</summary>

```text
edges 72 72 0 self 24
Fx,FD,sumFmax -0.15364468373231208 -0.1536446836425398 2.7755575615628914e-17
stress [0.04239442482189884, 0.03576101484816189, 0.024277025226390032, 0.005240531953983796, 0.00237653416157859, 0.014417071221880807] FD [0.042394424777970924, 0.035761014839312655, 0.024277025311975543, 0.0052405319470994124, 0.002376534159107346, 0.014417071205057527] max 8.558551090054323e-11
maxForceError 8.977227294870715e-11
reuse [0.0, 0.0, 0.0, 0.0]
shifts 5.0
Fx,FD,sumFmax -0.2903463727588142 -0.1536446836425398 5.551115123125783e-17
stress [0.28609175940436227, 0.24132729006176706, 0.16382948676153133, 0.03536486255512435, 0.01603764746017698, 0.09729121903772862] FD [0.042394424777970924, 0.035761014839312655, 0.024277025311975543, 0.0052405319470994124, 0.002376534159107346, 0.014417071205057527] max 0.24369733462639134
maxForceError 0.1367016891162744
unscaled edges 72
scaled edges 0
spring ['positions'] 0.0 0.0 0.0625 -0.5
composition ['numbers'] 2.129379466021677
new E 4.555509135518488
```

</details>

<a id="td-py"></a>

### `td.py` · E05–E07 · pair potentials and minimum images

```python
import torch as t, math
from torchmdnet.priors.coulomb import Coulomb
from torchmdnet.priors.d2 import D2
from torchmdnet.models.utils import OptimizedDistance
t.set_default_dtype(t.float64)
J=1.602176634e-19
y=t.zeros(1,1)
b=t.tensor([0,0])
box=12*t.eye(3)
def pair(r): return t.tensor([[0.,0.,0.],[r,0.,0.]])
for scale in [1e-10,1e-9]:
    p=pair(4e-10/scale).requires_grad_()
    u=Coulomb(.1,.2,24,scale,J).post_reduce(y,t.tensor([11,17]),p,b,
            extra_args={'partial_charges':t.tensor([1.,-1.])})
    print('Coul',scale,u.item(),-2.30707e-28/J/4e-10,-t.autograd.grad(u,p)[0][1,0].item()*1e-10/scale)
d=D2(5.,24,list(range(55)),1e-10,J,dtype=t.float64)
for r in [4.,8.]:
    print('D2',r,d.post_reduce(y,t.tensor([18,18]),pair(r),b,box).item(),
          -4.61/.4**6/(1+math.exp(-20*(.4/.319-1)))/6.02214076e23/J)
for meth in ['brute','cell']:
    dis=OptimizedDistance(0.,3.,-20,return_vecs=True,strategy=meth,box=box)
    p=pair(10.).repeat(2,1)
    print(meth,'batch',dis(p,t.tensor([0,0,1,1]),t.stack([box,1.25*box]))[1].tolist())
    other=OptimizedDistance(0.,3.,-20,strategy=meth,box=1.25*box)
    print(meth,'box2',other(pair(10.),b)[1].tolist())
    H=box.clone()
    H[1,0]=4.
    p=t.tensor([[0.,0.,0.],[4.,10.,0.]])
    print(meth,'skew',dis(p,b,H)[1].tolist())
    print('self',meth,dis(t.zeros(1,3),t.tensor([0]),box)[0].shape[1])
p=t.tensor([[0.,0.,0.],[1.,0.,0.],[-1.,0.,0.],[0.,1.,0.],[0.,-1.,0.]])
e=OptimizedDistance(0.,1.2,-2)(p)[0]
print('budget',e.shape[1],e[0].bincount().tolist())
```

<details>
<summary>Measured output · exit code 0</summary>

```text
Coul 1e-10 -35.998995851040476 -3.5998995851040476 -8.99974896276012
Coul 1e-09 -3.5998995851040476 -3.5998995851040476 -0.8999748962760121
D2 4.0 -0.011592641234042354 -0.011592641234042354
D2 8.0 0.0 -0.011592641234042354
brute batch [2.0, 2.0]
brute box2 []
brute skew [2.0, 2.0]
self brute 0
cell batch [2.0, 2.0, 2.0, 2.0]
cell box2 []
cell skew []
self cell 0
budget 8 [4, 1, 1, 1, 1]
```

</details>

<a id="ta-py"></a>

### `ta.py` · E08 and the water derivative comparison · TorchMD-Net ET

```python
from common import *
from torchmdnet.models.model import create_model
from torchmdnet.calculators import TMDNETCalculator
torch.manual_seed(30)
k=dict(model='equivariant-transformer',embedding_dimension=16,num_layers=2,
       num_heads=2,num_rbf=8,rbf_type='expnorm',activation='silu',attn_activation='silu',
       trainable_rbf=False,neighbor_embedding=True,distance_influence='both',
       cutoff_lower=0.,cutoff_upper=4.,max_z=100,max_num_neighbors=64,atom_filter=-1,
       derivative=True,output_model='Scalar',reduce_op='add',prior_model=None,precision=64)
m=create_model(k).eval()
p=torch.tensor([[0.,0.,0.],[.9572,0.,0.],[-.239,.927,0.]],dtype=torch.float64)
z=torch.tensor([8,1,1])
H=torch.eye(3,dtype=p.dtype)*12
def E(p,H): return m(z,p.clone(),box=H)[0].item()
_,F=m(z,p.clone(),box=H)
h=1.e-5
dp=torch.zeros_like(p)
dp[1,0]=h
print('force',F[1,0].item(),(E(p-dp,H)-E(p+dp,H))/(2*h))
ff=torch.zeros_like(p)
for i,j in np.ndindex(p.shape):
    u=torch.zeros_like(p)
    u[i,j]=h
    ff[i,j]=(E(p-u,H)-E(p+u,H))/(2*h)
print("maxForceError",float((ff-F).abs().max()))
def strain(x):
    A=torch.eye(3,dtype=p.dtype)
    A[0,1]=A[1,0]=x/2
    return E(p@A,H@A)
print('xy',-(p.T@F)[0,1].item()/1728,(strain(h)-strain(-h))/(2*h*1728))
S=-(p.T@F+F.T@p)/3456
v=[]
for i,j in [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]:
    d=torch.zeros_like(H)
    d[i,j]+=h/2
    d[j,i]+=h/2
    fd=(E(p+p@d,H+H@d)-E(p-p@d,H-H@d))/(2*h*1728)
    v.append((S[i,j].item(),fd))
print('all',v)
print('net',F.sum(0).abs().max().item())
k['precision']=32
torch.save(dict(hyper_parameters=k,state_dict=m.float().state_dict()),'tiny.pt')
def make(): return TMDNETCalculator('tiny.pt')
a=Atoms('Ar2',positions=[[1,1,1],[1,1,10]],cell=[12]*3,info={'charge':0})
a.pbc=True
reuse(a,make,'Ne')
for pbc in [False,[True,True,False],True]:
    a.pbc=pbc
    a.calc=make()
    print('Ar',pbc,a.get_potential_energy(),float(a.get_forces()[1,2]))
```

<details>
<summary>Measured output · exit code 0</summary>

```text
force -0.036206138236827744 -0.036206138320782344
maxForceError 1.7327129317392005e-10
xy -1.9530774497280682e-05 -1.953077449157438e-05
all [(2.5091296289111614e-05, 2.509129632140232e-05), (1.5060845096796951e-05, 1.5060845139505057e-05), (-0.0, 0.0), (-0.0, 0.0), (-0.0, 0.0), (-1.9530774497280682e-05, -1.953077449157438e-05)]
net 6.938893903907228e-18
reuse [0.0, 0.0, 0.0, 0.0]
Ar False 0.15886816382408142 -0.0
Ar [True, True, False] 0.1548616588115692 0.008666018955409527
Ar True 0.1548616588115692 0.008666018955409527
```

</details>

<a id="seven-py"></a>

### `seven.py` · E09–E10 · SevenNet graph and virials

```python
from common import *
import copy
from sevenn.train.dataload import unlabeled_atoms_to_graph
from sevenn import _keys as K, _const as C
from sevenn.model_build import build_E3_equivariant_model
from sevenn.calculator import SevenNetCalculator
slab=fcc111('Cu',(2,2,3),a=3.6,vacuum=5)
for dz in [0,10]:
    a=slab.copy()
    a.translate([0,0,dz])
    d=unlabeled_atoms_to_graph(a,4.5,True)
    print('cell',a.cell[2,2],d[K.CELL][2,2],d[K.CELL_VOLUME],np.linalg.det(d[K.CELL]))
a=xtal()
d=unlabeled_atoms_to_graph(a,4.1,True)
edges(a,4.1,d[K.EDGE_IDX],d[K.CELL_SHIFT])
torch.manual_seed(17)
c=copy.deepcopy(C.DEFAULT_E3_EQUIVARIANT_MODEL_CONFIG)
c.update({K.NUM_SPECIES:2,K.TYPE_MAP:{29:0,28:1},K.SHIFT:0.,K.SCALE:1.,
          K.CONV_DENOMINATOR:3.,K.NODE_FEATURE_MULTIPLICITY:4,K.NUM_CONVOLUTION:2,
          K.CONVOLUTION_WEIGHT_NN_HIDDEN_NEURONS:[8],K.CUTOFF:3.3})
m=build_E3_equivariant_model(c)
def make():
    return SevenNetCalculator(m,file_type='model_instance',device='cpu',compute_atomic_virial=True)
s=probe(a,make(),.002)
print('FD W',(-a.get_volume()*s).tolist())
print('W',a.get_stresses().sum(0).tolist(),(-a.get_volume()*a.get_stress()).tolist())
print('additivity',a.get_potential_energy()-a.get_potential_energies().sum())
reuse(a,make,'Ni')
```

<details>
<summary>Measured output · exit code 0</summary>

```text
cell 14.156921938165306 228.53074360871938 317.78578466092665 5129.916092922508
cell 14.156921938165306 453.5307436087194 317.78578466092665 10180.57624779334
edges 72 72 0 self 24
Fx,FD,sumFmax -0.013048190623521805 -0.01305900514125824 9.313225746154785e-10
stress [0.003647876437753439, 0.003206906607374549, 0.0029844341333955526, 0.0006758534582331777, 0.00026831214199773967, 0.0012165153166279197] FD [0.0036480001406046453, 0.00320690749554399, 0.0029847457449050352, 0.0006756931921360396, 0.00026828222314026126, 0.0012163769800935616] max 3.116115094826087e-07
maxForceError 1.0814517736434937e-05
FD W [-0.16825087368488312, -0.1479070633649826, -0.1376606523990631, -0.031163915991783142, -0.012373551726341248, -0.0561010092496872]
W [-0.16824516654014587, -0.14790701866149902, -0.13764627277851105, -0.05610738694667816, -0.03117130696773529, -0.012374931946396828] [-0.16824516833620148, -0.14790702240136455, -0.13764628043998967, -0.031171307688555687, -0.012374931625934553, -0.05610738952432295]
additivity 0.0
reuse [0.0, 0.0, 0.0, 0.0]
```

</details>

<a id="og-py"></a>

### `og.py` · E11, E12 and NEG-3 · Orb image enumeration

```python
from common import *
from itertools import product
from orb_models.common.atoms.graph_featurization import compute_pbc_radius_graph as graph
def check(tag,a,r,k=120,half=False):
    H=a.cell.array
    x=a.positions
    e,v,u=graph(positions=torch.tensor(x),cell=torch.tensor(H),pbc=torch.tensor(a.pbc),
        radius=r,max_number_neighbors=k,edge_method='knn_scipy',float_dtype=torch.float64,
        device='cpu',half_supercell=half)
    got={tuple(map(int,z)) for z in torch.cat([e.T,u],1)}
    assert len(got)==e.shape[1]
    lim=np.ceil(r*np.linalg.norm(np.linalg.inv(H),axis=0)+np.ptp(x@np.linalg.inv(H),axis=0)).astype(int)
    ref=set()
    for n in product(*(range(-b,b+1) if p else [0] for b,p in zip(lim,a.pbc))):
        d=np.linalg.norm(x[None,:,:]-x[:,None,:]+n@H,axis=2)
        for i,j in zip(*np.where((d>0)&(d<r))): ref.add((int(i),int(j),*n))
    i,j,s=neighbor_list('ijS',a,r)
    assert ref==set(map(tuple,np.c_[i,j,s]))
    print(tag,len(got),len(ref),len(ref-got),len(got-ref),
          sum(i==j for i,j,*_ in got),max(e[0].bincount()).item())
    if ref-got:
        i,j,*n=min(ref-got)
        print('first',i,j,n,np.linalg.norm(x[j]-x[i]+n@H))
    if k==8:
        for i in range(len(a)):
            ranks=sorted(np.linalg.norm(x[j]-x[i]+n@H) for t,j,*n in ref if t==i)
            assert np.allclose(sorted(v[e[0]==i].norm(dim=1).numpy()),ranks[:k],rtol=0,atol=1e-12)
check('full',xtal(),4.1)
check('cap',xtal(),4.1,k=8)
cu=bulk('Cu','fcc',a=3.6,cubic=True)
a=cu.repeat((2,2,2))
check('cube',a,6.)
a.set_cell(np.array([[1,0,0],[2,1,0],[0,0,1]])@a.cell.array)
a.wrap()
check('skew',a,6.)
a=cu.repeat((3,3,3))
i=np.linalg.norm(a.positions-[0,9,9],axis=1).argmin()
order=[j for j in range(len(a)) if j!=i]
check('first',a[[i]+order],5.,half=True)
check('last',a[order+[i]],5.,half=True)
check('partial',fcc111('Cu',size=(2,2,3),a=3.6,vacuum=1.),3.)
```

<details>
<summary>Measured output · exit code 0</summary>

```text
full 72 72 0 0 24 18
cap 32 72 40 0 0 8
first 0 0 [-1, 0, 0] 3.65
cube 2496 2496 0 0 0 78
skew 2288 2496 208 0 0 73
first 0 3 [-2, 0, 0] 5.692099788303081
first 4533 4536 3 0 0 42
first 0 72 [-1, 1, 1] 4.409081537009722
last 4536 4536 0 0 0 42
partial 144 120 0 24 0 12
```

</details>

<a id="of-py"></a>

### `of.py` · E13 and the conservative Orb derivative comparison

```python
from common import *
from orb_models.common.models.gns import MoleculeGNS
from orb_models.common.models.rbf import ExpNormalSmearing
from orb_models.forcefield.forcefield_adapter import ForcefieldAtomsAdapter
from orb_models.forcefield.models.conservative_regressor import ConservativeForcefieldRegressor
from orb_models.forcefield.models.forcefield_heads import EnergyHead,LatentChargeHead
from orb_models.forcefield.inference.calculator import ORBCalculator
torch.manual_seed(13)
torch.set_default_dtype(torch.float64)
kw=dict(latent_dim=9,num_mlp_layers=1,mlp_hidden_dim=16)
g=MoleculeGNS(**kw,num_message_passing_steps=2,rbf_transform=ExpNormalSmearing(num_rbf=10))
m=ConservativeForcefieldRegressor(model=g,heads={
    'energy':EnergyHead(**kw,predict_atom_avg=True,dropout=None,checkpoint=None,online_normalisation=True),
    'latent_charges':LatentChargeHead(**kw)},expose_experimental_charges=True).double().eval()
def make():
    return ORBCalculator(m,ForcefieldAtomsAdapter(radius=4.1,max_num_neighbors=50),
                         edge_method='knn_scipy',device='cpu')
a=xtal()
probe(a,make(),1.e-5)
print("conditioner",m.model.conditioner, "charge aware",a.calc.expects_charge_and_spin)
reuse(a,make,'Ni')
a=Atoms('OH2',positions=[[0,0,0],[.957,0,0],[-.239,.927,0]])
a.info.update(charge=0,spin=1)
a.calc=make()
print('neutral',a.get_charges().sum())
a.info.update(charge=1,spin=2)
print('cached',a.get_charges().sum())
a.calc=make()
print('fresh',a.get_charges().sum())
```

<details>
<summary>Measured output · exit code 0</summary>

```text
Fx,FD,sumFmax -0.00038426736054849274 -0.0003842675511123161 5.204170427930421e-18
stress [0.0021309341391405464, 0.002467583293865175, 0.002637639906035611, -0.00013348524811361654, 0.00021427558088722237, 7.281876067013819e-05] FD [0.002130934139638566, 0.002467583293859251, 0.0026376399068943437, -0.00013348524738212347, 0.00021427557898985423, 7.28187563002796e-05] max 4.369858587396219e-12
maxForceError 1.9056382334755803e-10
conditioner None charge aware False
reuse [0.0, 0.0, 0.0, 0.0]
neutral -2.220446049250313e-16
cached -2.220446049250313e-16
fresh 0.9999999999999998
```

</details>

<a id="split-py"></a>

### `split.py` · E14, E15 and NEG-4 · splitters, fingerprints and parents

```python
import numpy as np
from skfp.model_selection.splitters import *
from skfp.fingerprints import ECFPFingerprint,RDKitFingerprint
from skfp.preprocessing import MolStandardizer
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as G
from rdkit.Chem.Scaffolds import MurckoScaffold as M
from rdkit.Chem.MolStandardize import rdMolStandardize as MS
S=['C[C@H](O)c1ccccc1','C[C@@H](O)c1ccccc1','O=c1cccc[nH]1','Oc1ccccn1',
   'O=C(O)c1ccccc1','[Na+].O=C([O-])c1ccccc1','CC(=O)Nc1ccc(O)cc1','CC(=O)Nc1ccc(O)cc1',
   'Cn1c(=O)c2c(ncn2C)n(C)c1=O','CCOc1ccccc1','C1CCNCC1','CCN1CCOCC1',
   'c1ccc2ccccc2c1','NCC(=O)O','CC(=O)Oc1ccccc1C(=O)O','c1ccsc1']
mols=list(map(Chem.MolFromSmiles,S))
def key(m):
    s=M.GetScaffoldForMol(m)
    return Chem.MolToSmiles(M.GetScaffoldForMol(M.MakeScaffoldGeneric(s)))
keys=list(map(key,mols))
print('keys',keys)
for fun,kw in [(scaffold_train_test_split,{}),(scaffold_train_test_split,dict(use_csk=True)),
               (randomized_scaffold_train_test_split,dict(use_csk=True,random_state=7)),
               (butina_train_test_split,{}),(maxmin_train_test_split,dict(random_state=42)),
               (maxmin_stratified_train_test_split,dict(labels=[0,0,1,1]*4,random_state=42))]:
    a,b=fun(S,test_size=.25,return_indices=True,**kw)[:2]
    assert sorted(a+b)==list(range(len(S)))
    print(fun.__name__,sorted(b),[int((i in a)!=(i+1 in a)) for i in range(0,8,2)],
          sorted(set(keys[i] for i in a)&set(keys[i] for i in b)))
for count in [False,True]:
    for fp,g in [(ECFPFingerprint(include_chirality=True,count=count),G.GetMorganGenerator(radius=2,includeChirality=True)),
                 (RDKitFingerprint(count=count,count_simulation=False),G.GetRDKitFPGenerator(countSimulation=False))]:
        x=fp.transform(S)
        y=np.array([(g.GetCountFingerprintAsNumPy(m) if count else g.GetFingerprintAsNumPy(m)) for m in mols])
        print(type(fp).__name__,count,x.shape,x.sum(),y.sum(),np.count_nonzero(x!=y))
out=MolStandardizer(largest_fragment_only=True).transform(S)
can=Chem.MolToSmiles
print('parent',sum(can(v)!=can(MS.Cleanup(MS.FragmentParent(m))) for v,m in zip(out,mols)),can(out[5]))
print('pair keys', [can(MS.TautomerParent(MS.ChargeParent(m))) for m in mols[:8]])
strat=maxmin_stratified_train_test_split
for size in [.25,4]:
    a,b,u,v=strat(S,[0,0,1,1]*4,test_size=size,random_state=42,return_indices=True)
    print('strat',size,sorted(b),np.bincount(v).tolist())
```

<details>
<summary>Measured output · exit code 0</summary>

```text
keys ['C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCC2CCCC2C1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCCCC1', 'C1CCC2CCCCC2C1', '', 'C1CCCCC1', 'C1CCCC1']
scaffold_train_test_split [2, 3, 8, 10] [0, 0, 0, 0] ['C1CCCCC1']
scaffold_train_test_split [0, 1, 2, 3] [0, 0, 0, 0] ['C1CCCCC1']
randomized_scaffold_train_test_split [2, 5, 8, 10] [0, 1, 1, 0] ['C1CCCCC1']
butina_train_test_split [11, 12, 13, 15] [0, 0, 0, 0] ['C1CCCCC1']
maxmin_train_test_split [5, 8, 10, 11] [0, 0, 1, 0] ['C1CCCCC1']
maxmin_stratified_train_test_split [4, 6, 8, 10] [0, 0, 1, 1] ['C1CCCCC1']
ECFPFingerprint False (16, 2048) 252 252 0
RDKitFingerprint False (16, 2048) 2289 2289 0
ECFPFingerprint True (16, 2048) 396 396 0
RDKitFingerprint True (16, 2048) 5064 5064 0
parent 0 O=C([O-])c1ccccc1
pair keys ['C[C@H](O)c1ccccc1', 'C[C@@H](O)c1ccccc1', 'O=c1cccc[nH]1', 'O=c1cccc[nH]1', 'O=C(O)c1ccccc1', 'O=C(O)c1ccccc1', 'CC(=O)Nc1ccc(O)cc1', 'CC(=O)Nc1ccc(O)cc1']
strat 0.25 [4, 6, 8, 10] [2, 2]
strat 4 [4, 6, 8, 9, 10, 11, 13, 15] [4, 4]
```

</details>

<a id="ad-py"></a>

### `ad.py` · E16 · applicability-domain distance

```python
import numpy as np
from skfp.fingerprints import ECFPFingerprint
from skfp.applicability_domain import DistanceToCentroidADChecker
S=['CC(=O)Oc1ccccc1C(=O)O','CC(=O)Nc1ccc(O)cc1','CC(C)Cc1ccc(C(C)C(=O)O)cc1','O=C(O)c1ccccc1O','O=C(N)c1cccnc1','CCN(CC)C(=O)c1cccnc1','Cn1c(=O)c2c(ncn2C)n(C)c1=O','Cn1c(=O)c2[nH]cnc2n(C)c1=O']
x=ECFPFingerprint(count=True).transform(S)
d=DistanceToCentroidADChecker(metric='bulk_tanimoto_count_distance').fit(x)
c=x.mean(0)
x=x.astype(float)
r=1-x@c/((x*x).sum(1)+c@c-x@c)
print('centroid',d.score_samples(x[:1]).tolist(),d.score_samples(x[:2]).tolist(),r[:2].tolist(),d.threshold_,np.percentile(r,99))
```

<details>
<summary>Measured output · exit code 0</summary>

```text
centroid [0.0] [0.0, 0.5402298850574713, 0.5402298850574713, 0.0] [0.3854193885550039, 0.43231212359256355] 0.8888888888888888 0.6169324896646994
```

</details>

<a id="sf-py"></a>

### `sf.py` · E17, E18 and NEG-5 · strict round trips and annotations

```python
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
import selfies as sf
panel=[
 'CC(=O)Oc1ccccc1C(=O)O','CC(=O)Nc1ccc(O)cc1','CC(C)Cc1ccc(C(C)C(=O)O)cc1',
 'COc1ccc2cc([C@H](C)C(=O)O)ccc2c1','CN(C)C(=N)NC(=N)N',
 'NS(=O)(=O)c1cc2c(cc1Cl)NCNS2(=O)=O','O=P(O)(O)C(O)(CP(=O)(O)O)CCCN',
 'NC12CC3CC(CC(C3)C1)C2','C/C=C/C(=O)O',r'C/C=C\C(=O)O',
 'N[C@H](C)C(=O)O','N[C@@H](C)C(=O)O','[NH3+]CC(=O)[O-]',
 'O=C([O-])c1ccccc1.[Na+]','[13CH3][C@@H]([2H])O','[CH3]','[O]O',
 '[O]N1C(C)(C)CCCC1(C)C','[c]1ccccc1','[O-][n+]1ccccc1','[nH]1cccc1',
 'O=C1OCCCCCCCCCCC1','C1CCCC/C=C/CCCCC1','C1[C@H]2CC[C@@H]1C2O',
 'CS(=O)(=O)C','COP(=O)(O)OC','C[S@@](=O)c1ccccc1',
 'N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O']
def signature(s):
    m=Chem.MolFromSmiles(s)
    assert m is not None
    return (Chem.MolToSmiles(m,isomericSmiles=True),CalcMolFormula(m),
            Chem.GetFormalCharge(m),sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
            sorted(a.GetIsotope() for a in m.GetAtoms() if a.GetIsotope()),
            sum(a.GetIsAromatic() for a in m.GetAtoms()))
def rt(s): return sf.decoder(sf.encoder(s,strict=True))
diff=[(s,signature(s),signature(rt(s))) for s in panel if signature(s)!=signature(rt(s))]
print('identity',len(panel),diff)
for i in [3,8,9,10,11,14,17,23]:
    print(i,signature(panel[i])[0],signature(rt(panel[i]))[0])
s='[NH2:1][C@@H:2]([CH3:3])[C:4](=[O:5])[OH:6]'
def maps(s): return [a.GetAtomMapNum() for a in Chem.MolFromSmiles(s).GetAtoms()]
print('map',maps(s),maps(rt(s)),rt(s))
a=Chem.MolFromSmiles(s)
for atom in a.GetAtoms(): atom.SetAtomMapNum(0)
print('stripped',Chem.MolToSmiles(a),signature(rt(s))[0])
print('centres',Chem.FindMolChiralCenters(Chem.MolFromSmiles(panel[3])))
for s in [panel[0],panel[1],panel[2],panel[27]]:
    enc,rows=sf.encoder(s,attribute=True)
    assert enc==sf.encoder(s)
    tok=__import__('re').findall(r'\[[^\]]+\]',enc)
    bad=[(r.index,r.token,tok[r.index]) for r in rows if r.token!=tok[r.index]]
    print('attr',s,len(rows),len(set(r.index for r in rows)),bad)
```

<details>
<summary>Measured output · exit code 0</summary>

```text
identity 28 []
3 COc1ccc2cc([C@H](C)C(=O)O)ccc2c1 COc1ccc2cc([C@H](C)C(=O)O)ccc2c1
8 C/C=C/C(=O)O C/C=C/C(=O)O
9 C/C=C\C(=O)O C/C=C\C(=O)O
10 C[C@@H](N)C(=O)O C[C@@H](N)C(=O)O
11 C[C@H](N)C(=O)O C[C@H](N)C(=O)O
14 [2H][C@H]([13CH3])O [2H][C@H]([13CH3])O
17 CC1(C)CCCC(C)(C)N1[O] CC1(C)CCCC(C)(C)N1[O]
23 OC1[C@@H]2CC[C@H]1C2 OC1[C@@H]2CC[C@H]1C2
map [1, 2, 3, 4, 5, 6] [0, 0, 0, 0, 0, 0] [NH2][C@@H1]([CH3])[CH0](=[OH0])[OH1]
stripped C[C@H](N)C(=O)O C[C@H](N)C(=O)O
centres [(8, 'S')]
attr CC(=O)Oc1ccccc1C(=O)O 19 17 [(3, '[=Branch1]', '[C]'), (16, '[=Branch1]', '[C]')]
attr CC(=O)Nc1ccc(O)cc1 17 15 [(3, '[=Branch1]', '[C]'), (11, '[Branch1]', '[C]')]
attr CC(C)Cc1ccc(C(C)C(=O)O)cc1 25 19 [(3, '[Branch1]', '[C]'), (14, '[Branch1]', '[C]'), (9, '[=O]', '[=C]'), (18, '[=Branch1]', '[C]'), (11, '[Branch1]', '[#Branch2]')]
attr N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O 24 20 [(9, '[O]', '[Branch1]'), (10, '[Branch1]', '[C]'), (13, '[O]', '[Branch1]'), (14, '[Branch1]', '[C]'), (3, '[Branch1]', '[S]'), (21, '[=Branch1]', '[C]')]
```

</details>

<a id="refine-py"></a>

### `refine.py` · Half-step checks for NequIP, SevenNet and Orb

```python
import sys,runpy
name=sys.argv[1]
d=runpy.run_path(name+'.py')
a=d['xtal']()
h=1.e-3 if name=='seven' else 5.e-6
print('half step',name)
d['probe'](a,d['make'](),h)
if name=='nq':
    d['probe'](a,d['make'](d['L']),h)
```

<details>
<summary>Measured output · exit code 0</summary>

```text
0
half step nq
Fx,FD,sumFmax -0.15364468373231208 -0.15364468377576657 2.7755575615628914e-17
stress [0.04239442482189884, 0.03576101484816189, 0.024277025226390032, 0.005240531953983796, 0.00237653416157859, 0.014417071221880807] FD [0.04239442481022708, 0.03576101484605274, 0.02427702524601894, 0.005240531953839504, 0.002376534161033086, 0.014417071218056274] max 1.962890613937951e-11
maxForceError 7.873777845002206e-11
Fx,FD,sumFmax -0.2903463727588142 -0.15364468377576657 5.551115123125783e-17
stress [0.28609175940436227, 0.24132729006176706, 0.16382948676153133, 0.03536486255512435, 0.01603764746017698, 0.09729121903772862] FD [0.04239442481022708, 0.03576101484605274, 0.02427702524601894, 0.005240531953839504, 0.002376534161033086, 0.014417071218056274] max 0.24369733459413517
maxForceError 0.13670168898304763
0
half step seven
Fx,FD,sumFmax -0.013048190623521805 -0.013031065464019775 9.313225746154785e-10
stress [0.003647876437753439, 0.003206906607374549, 0.0029844341333955526, 0.0006758534582331777, 0.00026831214199773967, 0.0012165153166279197] FD [0.003648202069118224, 0.0032067055670304116, 0.0029841803450670157, 0.000675652806433324, 0.0002689687800864278, 0.0012172250798505907] max 7.0976322267104e-07
maxForceError 2.772151492536068e-05
0
half step of
Fx,FD,sumFmax -0.00038426736054849274 -0.0003842675511123161 5.204170427930421e-18
stress [0.0021309341391405464, 0.002467583293865175, 0.002637639906035611, -0.00013348524811361654, 0.00021427558088722237, 7.281876067013819e-05] FD [0.002130934139638566, 0.0024675832977107317, 0.0026376399068943437, -0.0001334852512336042, 0.00021427558284133497, 7.281876015176034e-05] max 3.845556685588836e-12
maxForceError 3.1507894210019787e-10
```

</details>

## Cleanup verification

After the numerical runs and source checks, the designated scratch tree was already absent when the final cleanup command ran. The explicit recursive removal returned exit code 0. A **separate, fresh SSH connection** with connection sharing disabled then ran the conjunction of `test ! -e` and `test ! -L` on that same path. **Exit code 0** confirmed that neither a directory entry nor a dangling symbolic link remained. All benchmark checkouts, temporary environments, scripts, caches and local model files were confined to that tree. The base environments and model stores were left untouched.
