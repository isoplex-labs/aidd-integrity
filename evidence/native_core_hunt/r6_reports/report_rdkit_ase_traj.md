# Numerical fidelity across molecular preparation, simulation and trajectory analysis

**CPU reproducibility audit · 31 December 2026 · Analysis study**

**17 verified discrepancies, 3 matching open upstream reports, 1 release defect resolved on the default branch and 4 clean controls.** The strongest changes were a large kinetic-energy injection during a reduced-cell restart, radical creation during bond-order recovery, stale descriptors on a new tautomer, omission of a complete protein interface and a changed 1–4 electrostatic scale. These are reproducible effects on the specified inputs. Their prevalence in production datasets was not estimated.

## 1. Sources and evaluation design

Every default branch was checked twice using `git ls-remote --symref … HEAD` against a shallow checkout. The two checks agreed for all repositories. The SHA links pin the code tested. The final two numbers in each row count open issues and open PRs or merge requests.

| Repository | Baseline | Default branch | Verified commit | Issues / changes |
|---|---|---|---|---:|
| [RDKit](https://github.com/rdkit/rdkit) · `rdkit/rdkit` | 2026.09.3 | `master` | [`87d3e0d91ca4167ca6d2e9291a41adf67fa61b19`](https://github.com/rdkit/rdkit/commit/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19) | [66](https://github.com/rdkit/rdkit/issues) / [118](https://github.com/rdkit/rdkit/pulls) |
| [ASE](https://gitlab.com/ase/ase) · `ase/ase` | 3.30.0 | `master` | [`44c892a8a78bdb60b98c536720ec5d899c70f1e6`](https://gitlab.com/ase/ase/-/commit/44c892a8a78bdb60b98c536720ec5d899c70f1e6) | [712](https://gitlab.com/ase/ase/-/issues) / [299](https://gitlab.com/ase/ase/-/merge_requests) |
| [MDAnalysis](https://github.com/MDAnalysis/mdanalysis) · `MDAnalysis/mdanalysis` | 2.11.0 | `develop` | [`d965de9254568acf4640c3332b9c103eb7a7a49a`](https://github.com/MDAnalysis/mdanalysis/commit/d965de9254568acf4640c3332b9c103eb7a7a49a) | [478](https://github.com/MDAnalysis/mdanalysis/issues) / [143](https://github.com/MDAnalysis/mdanalysis/pulls) |
| [MDTraj](https://github.com/mdtraj/mdtraj) · `mdtraj/mdtraj` | 1.11.2 | `main` | [`6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e`](https://github.com/mdtraj/mdtraj/commit/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e) | [91](https://github.com/mdtraj/mdtraj/issues) / [58](https://github.com/mdtraj/mdtraj/pulls) |
| [ProLIF](https://github.com/chemosim-lab/ProLIF) · `chemosim-lab/ProLIF` | 2.2.3 | `master` | [`fbd59d728dbf23d256e4a89d45994b1b4e643d14`](https://github.com/chemosim-lab/ProLIF/commit/fbd59d728dbf23d256e4a89d45994b1b4e643d14) | [18](https://github.com/chemosim-lab/ProLIF/issues) / [9](https://github.com/chemosim-lab/ProLIF/pulls) |
| [OpenFF Toolkit](https://github.com/openforcefield/openff-toolkit) · `openforcefield/openff-toolkit` | 0.19.1 | `main` | [`74c1f0863d19fc59e7e3d819ac372065f3329c9b`](https://github.com/openforcefield/openff-toolkit/commit/74c1f0863d19fc59e7e3d819ac372065f3329c9b) | [258](https://github.com/openforcefield/openff-toolkit/issues) / [9](https://github.com/openforcefield/openff-toolkit/pulls) |
| [OpenFF Interchange](https://github.com/openforcefield/openff-interchange) · `openforcefield/openff-interchange` | 0.5.5 | `main` | [`f5872fda9704e90d22ccd519cc8733f98f9e9637`](https://github.com/openforcefield/openff-interchange/commit/f5872fda9704e90d22ccd519cc8733f98f9e9637) | [101](https://github.com/openforcefield/openff-interchange/issues) / [10](https://github.com/openforcefield/openff-interchange/pulls) |

### Scope and classification

- **Source search.** The supplied deduplication list was read first. Listed locations and whole-file exclusions were excluded as evaluation targets. This is a targeted sample of workflows. In particular the broad embedding exclusion prevents conclusions on ETKDG threading, and the excluded SASA implementation was not reassessed. Only the tests below support a classification. No incidence estimate, MLIP benchmark, binding affinity or clinical inference follows from these data.
- **Open records.** The read-only search covered 2,370 open records, including 646 proposed changes. We searched public titles and descriptions from paginated snapshots, checked totals and recent IDs against the live GitHub search and GitLab project APIs, and reviewed close matches. Search terms accompany each card. Comments, private reports and differently described work may be missed. `verified_discrepancy` means a reproduced default-branch discrepancy for which the public search found no matching open report. A related method name alone does not establish a match. No issue, PR or comment was posted.
- **Study principles.** P1 is lossless cross-tool transfer. P2 is model or scoring alignment. P3 is independence from state, order and execution schedule. P4 is numerical resolution, units and physical conservation. Each item has one primary mechanism family. Under the two requested labels, `M1_state_order` covers shared state, ordering and identity collisions. `M3_typo_lut` covers a wrong constant, field assignment, branch, coordinate transform or formula. The latter is a forced grouping for mathematical errors and does not imply a literal transcription error.
- **Severity.** CRITICAL denotes a gross physical failure in the demonstrated workflow. HIGH denotes a changed chemical identity, materially distorted physical observable or lost interaction population. MEDIUM-HIGH denotes a consequential error under a narrower sampling or optimization condition. MEDIUM denotes a bounded or threshold-local effect. Severity refers to the tested workflow, not a census of affected users.
- **Units and comparisons.** Molecular geometry uses Å unless explicitly given in nm. ASE energies are eV, UFF energies kcal mol⁻¹, and exported Coulomb energies kJ mol⁻¹. Frame and SDF record indices start at zero. References use direct geometric enumeration, conservation identities, explicit parameter sums, finite differences or fresh independent state. When a reference shares chemistry perception or a calculator with the library, the test isolates the transfer or numerical step. It does not validate the physical model itself.

### What ran

All reported numerical cases completed with **exit 0** in remote CPU processes. CUDA visibility was empty. OpenMM was restricted to CPU and the OpenFF case inspected system parameters without a dynamics context. Thread pools were limited to one except for the two-thread MDTraj comparison. The host exposed one CPU to the job. This comparison tests execution modes and does not establish scaling or the absence of all races.

- ASE ran from the release and the pinned Python source tree. OpenFF ran first against the baseline and then with both pinned Toolkit and Interchange trees imported together. ProLIF used a scratch-installed 2.2.3 baseline and the pinned source.
- MDAnalysis and MDTraj used their release installations and the default-branch Python trees with release native extensions. The disputed Python operations ran directly from the pinned files. The numerical references independently check their inputs or results. No full native rebuild of either trajectory library was performed.
- RDKit used the 2026.09.3 wheel, the pinned `AllChem.py`, and targeted C++20 builds of `Crippen.cpp`, `ForceField.cpp` and the verbatim `TautomerEnumerator::canonicalize` definition from the default branch against release dependencies. An attempted larger standalone build of the tautomer translation unit did not run normally. It contributed no measurement. The isolated canonicalization builds ran successfully, including the 3D, scoring and order probes. The [release tag](https://github.com/rdkit/rdkit/tree/2b54009e0b381fa12447402412dd0701d16f8138) and pinned branch had byte-identical `Tautomer.cpp`, `Tautomer.h`, `Crippen.cpp`, `MolSurf.cpp` and `ForceField.cpp`. This is verification of the changed behavior at source-function level, with no claim of a complete development wheel.
- Python 3.12 was used throughout. The RDKit and MDTraj environment used NumPy 2.5.5. ASE used NumPy 2.3.5. The MDAnalysis and OpenFF environments used NumPy 2.5.5 and RDKit 2026.03.1 for supporting chemistry. SciPy was 1.18.1 and OpenMM for the export checks was 8.4.0.

### Public fixtures

The letters below identify inputs in the runnable appendix. H is the HIV protease dimer. C is the cobrotoxin snapshot. Only ATOM records are used for protein coordinates. No ligand bond orders were inferred from PDB records.

| Key | Pinned input | SHA-256 |
|---|---|---|
| H | [`testsuite/MDAnalysisTests/data/1hvr.pdb`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/testsuite/MDAnalysisTests/data/1hvr.pdb) | `f698d3a5da059e37e4f6d68a33478b596351895e1b26179721187bb0e879513b` |
| C | [`testsuite/MDAnalysisTests/data/cobrotoxin_dry_neutral_0.pdb`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/testsuite/MDAnalysisTests/data/cobrotoxin_dry_neutral_0.pdb) | `c88d353da60e12d7e2c18fded47545143aa500371e1533fceb400af7b7fdef49` |
| S | [`openff/interchange/_tests/data/MiniDrugBankTrimmed.sdf`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/_tests/data/MiniDrugBankTrimmed.sdf) | `911e602b1f1a4ccdfa44be9d0695ad3caeb242d5e0eb1e5ae3b59e3c8cad1bb3` |
| W | [`Data/Crippen.txt`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Data/Crippen.txt) | `3ba3cdf38d611a4041ef0557ee8f5788b61524b8856dc07e1aded671f0a3388d` |
| B | [`rdkit/Chem/AllChem.py`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/rdkit/Chem/AllChem.py) | pinned source above |

## 2. `verified_discrepancy`

The 17 cards comprise one CRITICAL, nine HIGH, five MEDIUM-HIGH and two MEDIUM results. The table gives the most relevant comparison from each test. Arrows show a reference or initial state changing to the observed output.

| ID | Library and operation | Quantitative result | Principles | Severity | `mechanism_family` |
|---|---|---|---|---|---|
| [R01](#r01) | ASE · LAMMPS cell reduction wraps velocities | 0.0451197 → 1719.8019597 eV | P1 P4 | CRITICAL | `M3_typo_lut` |
| [R02](#r02) | RDKit · Bond-order restoration creates a neutral aminyl radical | 1 missing H and 1 radical electron | P1 P2 | HIGH | `M3_typo_lut` |
| [R03](#r03) | RDKit · Canonicalization carries descriptors across a tautomer change | TPSA +3.49 Å² and logP +0.6495 | P2 P3 | HIGH | `M1_state_order` |
| [R04](#r04) | MDTraj · Default all-pairs contacts omit the protein interface | 0 of 114 close cross-chain pairs returned | P2 | HIGH | `M3_typo_lut` |
| [R05](#r05) | OpenFF Interchange · LAMMPS export changes the requested 1–4 Coulomb scale | 0.5 → 0.8333333333, +161.96 kJ mol⁻¹ | P1 P2 P4 | HIGH | `M3_typo_lut` |
| [R06](#r06) | RDKit · Crippen logP remembers the first hydrogen convention | Lidocaine −0.21346 vs 2.58374 | P2 P3 | HIGH | `M1_state_order` |
| [R07](#r07) | MDAnalysis · Repeated water residue numbers create a fictitious bridge | 0 → 1 bridge in each of two frames | P1 P3 | HIGH | `M1_state_order` |
| [R08](#r08) | ASE · The ideal-gas entropy default mixes pressure units | TΔS = +0.662863 eV at 298.15 K | P4 | HIGH | `M3_typo_lut` |
| [R09](#r09) | ASE · POSCAR sorting detaches velocities from atoms | 0.03733995 → 0.11154540 eV | P1 P4 | HIGH | `M1_state_order` |
| [R10](#r10) | ASE · Image flags use the original cell after reduction | Unwrapped O–H 0.96 → 9.04 Å | P1 P4 | HIGH | `M3_typo_lut` |
| [R11](#r11) | ASE · Finite shear breaks StrainFilter force–energy consistency | xx force 0.565107 vs 0.758888 eV | P2 P4 | MEDIUM-HIGH | `M3_typo_lut` |
| [R12](#r12) | MDAnalysis · Hydrogen-bond counts double when a frame is resampled | [14,7,14] vs [7,7,7] | P3 | MEDIUM-HIGH | `M1_state_order` |
| [R13](#r13) | RDKit · Canonicalization duplicates conformers on unchanged graphs | 1 input → 2 identical records | P1 P3 | MEDIUM-HIGH | `M1_state_order` |
| [R14](#r14) | ASE · Periodic endpoint representation changes full-spring NEB forces | ΔFz = 0.09037683 eV Å⁻¹ | P3 P4 | MEDIUM-HIGH | `M3_typo_lut` |
| [R15](#r15) | MDAnalysis · A plane-restricted fit misses the minimum RMSD | Rotation 11.0211° vs optimum 2.3384° | P2 P4 | MEDIUM-HIGH | `M3_typo_lut` |
| [R16](#r16) | ASE · A cached vibration spectrum overrides a new difference scheme | 145.088254 vs 147.172424 cm⁻¹ | P3 P4 | MEDIUM | `M1_state_order` |
| [R17](#r17) | ProLIF · Cation–π detection depends on the first two ring atoms | Same 29.8° pose gives 4/6 hits | P2 P3 | MEDIUM | `M1_state_order` |

<a id="r01"></a>

### R01 · ASE · LAMMPS cell reduction wraps velocities

**CRITICAL** · P1 P4 · `M3_typo_lut` · `solids.py` · exit 0

[`ase/io/lammpsdata.py:561-566`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L561-566), [`L692-696`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L692-696) · [`ase/calculators/lammps/coordinatetransform.py:214-242`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/calculators/lammps/coordinatetransform.py#L214-242)

**Test.** Export a periodic water molecule as LAMMPS data with masses, velocities and `reduce_cell=True`, leaving image flags off. The cell rows in Å are (10,0,0), (6,10,0), (0,0,10). The reduced second row is (−4,10,0). This changes the basis without rotating these Cartesian axes.

**Observed and reference.** The oxygen velocity (−0.01,0.02,−0.01) becomes (9.99,0.02,9.99) in ASE velocity units. Directly summing ½m‖v‖² gives 0.0451197 eV before export and 1719.8019597 eV after readback. The unreduced export returns 0.0451197 eV. A rotation alone preserves kinetic energy.

**Workflow impact.** The position conversion applies periodic wrapping whenever the prism is reduced, including when its argument is a velocity. A restart can begin with extreme kinetic energy. The trigger is cell reduction with velocities enabled.

**Proposed fix.** Apply `vel = atoms.get_velocities() @ prismobj.rot_mat` before unit conversion. Wrap positions only.

**Open-record search.** reduce_cell, Prism, velocities, LAMMPS, triclinic.

<a id="r02"></a>

### R02 · RDKit · Bond-order restoration creates a neutral aminyl radical

**HIGH** · P1 P2 · `M3_typo_lut` · `mols.py` · exit 0

[`rdkit/Chem/AllChem.py:434-454`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/rdkit/Chem/AllChem.py#L434-L454), [`L460-474`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/rdkit/Chem/AllChem.py#L460-L474)

**Test.** Use the closed-shell epinephrine stereoisomer `CNC[C@@H](O)c1ccc(O)c(O)c1` as the neutral template. Give the target its single-bond heavy-atom graph with protonated `[NH2+]`. Repeat for `CNCC[C@@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1`, a fluoxetine stereoisomer. Neither template has separate H atoms. See the [documented template operation](https://www.rdkit.org/docs/source/rdkit.Chem.AllChem.html).

**Observed and reference.** The neutral amine has two C–N single bonds and needs one N–H bond for valence three. Both outputs contain `C[N]C` with one unpaired electron. Formulas are C₉H₁₂NO₃ and C₁₇H₁₇F₃NO instead of C₉H₁₃NO₃ and C₁₇H₁₈F₃NO. Each exact mass falls by 1.007825032 Da. Restoring implicit H permission and clearing the induced radical recovers both isomeric templates.

**Workflow impact.** The fallback copies charge and explicit H count but retains the target nitrogen’s `NoImplicit=True`. A non-radical input becomes open shell during sanitization, changing downstream atom typing. The fluoxetine graph admits symmetry-related matches. The epinephrine case reproduces without that ambiguity.

**Proposed fix.** Copy `a2.SetNoImplicit(a.GetNoImplicit())` together with H count and charge before sanitization.

**Open-record search.** AssignBondOrdersFromTemplate, NoImplicit, radical, template charge. The open scaffold radical report [#10066](https://github.com/rdkit/rdkit/issues/10066) concerns a different operation.

<a id="r03"></a>

### R03 · RDKit · Canonicalization carries descriptors across a tautomer change

**HIGH** · P2 P3 · `M1_state_order` · `mols.py` · exit 0

[`Code/GraphMol/MolStandardize/Tautomer.cpp:1005-1028`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L1005-L1028) · [`Code/RDGeneral/RDProps.h:167-175`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/RDGeneral/RDProps.h#L167-L175) · [`Code/GraphMol/Descriptors/MolSurf.cpp:344-356`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/Descriptors/MolSurf.cpp#L344-L356) · [`Code/GraphMol/Descriptors/Crippen.cpp:87-91`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/Descriptors/Crippen.cpp#L87-L91)

**Test.** Measure `MolLogP` and `CalcTPSA` on `CC(O)=Nc1ccc(O)cc1` and then use default `TautomerEnumerator.Canonicalize`. Compare the product against an unmeasured input passed through the same canonicalizer. Both give the paracetamol graph `CC(=O)Nc1ccc(O)cc1`.

**Observed and reference.** The previously measured path reports 2.0001 and 52.82 Å². The unmeasured path gives 1.3506 and 49.33 Å². Independent first-match Crippen summation gives 1.3506. The amide N, carbonyl O and phenol O contribute 12.03 + 17.07 + 20.23 = 49.33 Å². The methoxy analogue also shifts by +0.6495 and +3.49 Å².

**Workflow impact.** `updateProps(mol)` restores computed values from the original graph. Descriptor filters can give different decisions for the identical canonical molecule depending on whether descriptors were computed earlier. Here both calls use the same H convention.

**Proposed fix.** Transfer user metadata selectively and discard graph-derived properties before returning the canonical graph.

**Open-record search.** tautomer, updateProps, descriptor, TPSA, logP, cache. The optimized-score change [#9932](https://github.com/rdkit/rdkit/pull/9932) is assessed separately in K03.

<a id="r04"></a>

### R04 · MDTraj · Default all-pairs contacts omit the protein interface

**HIGH** · P2 · `M3_typo_lut` · `contacts_cases.py` · exit 0

[`mdtraj/geometry/contact.py:50-54`](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/mdtraj/geometry/contact.py#L50-L54), [`L131-145`](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/mdtraj/geometry/contact.py#L131-L145), [`L205-210`](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/mdtraj/geometry/contact.py#L205-L210)

**Test.** Construct a heavy-atom topology from the 196 ATOM residues of HIV protease 1HVR, keeping the two chains separate. Run `compute_contacts(t)` with its default `contacts='all'`. Enumerate cross-chain pairs with both Cα atoms and j ≥ i+3, using even the documented global sequence gap. See the [public contact definition](https://mdtraj.readthedocs.io/en/latest/api/generated/mdtraj.compute_contacts.html).

**Observed and reference.** Of 9,601 eligible cross-chain pairs, direct double-precision all-atom minima put 114 below 0.45 nm. The closest is 0.261076103 nm. The default returns 9,120 within-chain pairs and zero cross-chain pairs. Supplying those 9,601 pairs explicitly agrees to 4.91 × 10⁻⁷ nm or better.

**Workflow impact.** The same-chain condition removes the entire interface before distance evaluation. This is a discrepancy with the public all-pairs description. A deliberately intrachain contact map remains valid. An interface occupancy calculation built on the default pair list has no interface observations.

**Proposed fix.** Generate all cross-chain pairs and apply the sequence-gap exclusion within each chain. Expose a documented intrachain-only option if desired.

**Open-record search.** compute_contacts, interchain, between chains, residue_pairs, all pairs. The performance PR [#2241](https://github.com/mdtraj/mdtraj/pull/2241) groups by chain and does not report the omitted interface.

<a id="r05"></a>

### R05 · OpenFF Interchange · LAMMPS export changes the requested 1–4 Coulomb scale

**HIGH** · P1 P2 P4 · `M3_typo_lut` · `transfer.py` · exit 0

[`openff/interchange/components/interchange.py:476-496`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/components/interchange.py#L476-L496), [`L526-530`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/components/interchange.py#L526-L530) · [`openff/interchange/components/mdconfig.py:331-357`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/components/mdconfig.py#L331-L357) · [`openff/interchange/smirnoff/_nonbonded.py:468`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/smirnoff/_nonbonded.py#L468)

**Test.** Use DrugBank_3346 from S, record 13, its 20 explicit atoms, supplied charges, a 4 nm cube and `openff_unconstrained-2.2.1.offxml`. Set only `Electrostatics.scale14=0.5`. Export with `Interchange.to_lammps`. Read both the input and the data file. Repeat with unchanged Sage parameters.

**Observed and reference.** Independent shortest-path enumeration gives 40 unordered pairs three bonds apart. At fixed coordinates 1389.354576 Σ qᵢqⱼ/rᵢⱼ with r in Å gives 485.87973836 kJ mol⁻¹ unscaled. The requested term is 242.93986918. The emitted `special_bonds` line implies 404.89978195, or 404.89978443 using rounded output charges and positions. OpenMM exceptions give 242.93986918. Unmodified Sage agrees on both routes to file precision.

**Workflow impact.** The writer hardcodes AMBER-like scales. The numerical shift concerns only the 1–4 Coulomb component in this conformer. A separate switching-function warning occurs in both exports. No LAMMPS trajectory or total free energy was evaluated.

**Proposed fix.** Populate `special_bonds` from the active vdW and Electrostatics collections’ scale factors.

**Open-record search.** LAMMPS, special_bonds, scale_14, scale14, scaling, 1-4. The AMBER improper report [#686](https://github.com/openforcefield/openff-interchange/issues/686) concerns a different engine and pairing rule.

<a id="r06"></a>

### R06 · RDKit · Crippen logP remembers the first hydrogen convention

**HIGH** · P2 P3 · `M1_state_order` · `mols.py` · exit 0

[`Code/GraphMol/Descriptors/Crippen.cpp:87-102`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/Descriptors/Crippen.cpp#L87-L102), [`L114-119`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/Descriptors/Crippen.cpp#L114-L119) · [`rdkit/Chem/Crippen.py:169-174`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/rdkit/Chem/Crippen.py#L169-L174)

**Test.** On one unmodified implicit-H molecule call `MolLogP(m,False)`, then default `MolLogP(m)`. Next force the included-H value and request the excluded-H value again. Independently match each atom to the first applicable row in W and sum contributions in double precision.

**Observed and reference.** Default after the excluded-H call gives −0.21346 vs 2.58374 for lidocaine, 0.15110 vs 1.31010 for aspirin and 0.68420 vs 3.07320 for ibuprofen. Reversing which convention populates the cache reverses the error. Forced values agree with the independent sum.

**Workflow impact.** The molecular logP and refractivity cache keys omit `includeHs`. A multi-stage descriptor pipeline can move the same compound across a lipophilicity threshold without a molecular edit.

**Proposed fix.** Key both aggregate caches by `includeHs`, or bypass the aggregate cache on nondefault requests.

**Open-record search.** Crippen, MolLogP, includeHs, cache, refractivity.

<a id="r07"></a>

### R07 · MDAnalysis · Repeated water residue numbers create a fictitious bridge

**HIGH** · P1 P3 · `M1_state_order` · `motion.py` · exit 0

[`package/MDAnalysis/analysis/hydrogenbonds/wbridge_analysis.py:1457-1476`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/hydrogenbonds/wbridge_analysis.py#L1457-L1476), [`L1601-1626`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/hydrogenbonds/wbridge_analysis.py#L1601-L1626), [`L1685-1690`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/hydrogenbonds/wbridge_analysis.py#L1685-L1690)

**Test.** Use an ALA backbone donor, a GLY carbonyl acceptor and two explicit waters in different segments W1 and W2. The endpoint heavy atoms are 8.6 Å apart. Place water O atoms at 2.85 and 5.75 Å along that axis. Use order 1, selection 1 donor, default H-distance and angle thresholds. Change only W2’s displayed residue number from 8 to 7, matching W1.

**Observed and reference.** The two linear H bonds have H···A distances 1.85 and 1.89 Å and angles 180°. The first ends at W1 and the second begins at W2. The intersection of water identities is empty. `count_by_time()` gives [0,0] with distinct numbers and [1,1] with reused numbers. The two independent D–A distances remain 2.85 Å.

**Workflow impact.** The graph uses `(resname,resid)` for water identity, so two separate molecules become one vertex. Repeated segment numbering can produce a fully occupied one-water link across an empty path. This is a constructed local protein–water geometry.

**Proposed fix.** Use the topology’s unique `resindex` as the internal vertex key throughout construction and traversal.

**Open-record search.** WaterBridgeAnalysis, water_pool, segid, duplicate resid, resindex. The water-bridge parallelization PR [#5151](https://github.com/MDAnalysis/mdanalysis/pull/5151) addresses scheduling.

<a id="r08"></a>

### R08 · ASE · The ideal-gas entropy default mixes pressure units

**HIGH** · P4 · `M3_typo_lut` · `solids.py` · exit 0

[`ase/thermochemistry.py:322`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/thermochemistry.py#L322), [`L498-505`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/thermochemistry.py#L498-505), [`L602-610`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/thermochemistry.py#L602-610), [`L1492-1525`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/thermochemistry.py#L1492-1525) · [`ase/units.py:222-223`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/units.py#L222-223)

**Test.** Evaluate `IdealGasThermo.get_entropy(298.15,verbose=False)` on ASE N₂ with vibration 0.292 eV, linear geometry, symmetry number 2 and spin 0. Repeat with `pressure=100000`. Independently sum the ideal-gas translational, linear-rotor and harmonic-oscillator entropies at 1 bar.

**Observed and reference.** The signature uses `units.bar`, numerically 6.24150912588 × 10⁻⁷ in ASE pressure units. The Pa calculation treats this number as pascals. Default S = 0.004213697436 and explicit 1 bar S = 0.001990443520 eV K⁻¹. The latter equals the independent partition-function result. The offset −T kB ln(6.24150912588 × 10⁻⁷ / 10⁵) is 63.95657 kJ mol⁻¹.

**Workflow impact.** Manually forming H − TS from the default entropy would lower the 1-bar value by this amount per gas molecule. `get_gibbs_energy` requires an explicit pressure, which avoids this particular default.

**Proposed fix.** Set the Pa-valued default to `1.0e5` and use the same unit as `referencepressure`.

**Open-record search.** IdealGasThermo, get_entropy, units.bar, thermochemistry pressure.

<a id="r09"></a>

### R09 · ASE · POSCAR sorting detaches velocities from atoms

**HIGH** · P1 P4 · `M1_state_order` · `solids.py` · exit 0

[`ase/io/vasp.py:924-930`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/vasp.py#L924-930), [`L967-974`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/vasp.py#L967-974)

**Test.** Write periodic H₂O in order O,H,H with velocities (0.01,0,0), (0,0.25,0), (0,0,0.1) in ASE units. Read the VASP text back with and without `sort=True`.

**Observed and reference.** The order becomes H,H,O, yet velocity rows remain O,H,H. The mass-weighted kinetic energy rises from 0.03733995 to 0.11154540 eV. Without sorting it is 0.03733995000000014 eV. A joint permutation of masses and velocities leaves that sum invariant.

**Workflow impact.** The element permutation is applied to positions and flags only. Restart velocities can move between light and heavy atoms in a multispecies cell.

**Proposed fix.** Apply `vel = vel[ind]` when sorting, before serializing the velocity rows.

**Open-record search.** POSCAR, write_vasp, sort, velocities, CONTCAR. The earlier request [#1460](https://gitlab.com/ase/ase/-/issues/1460) asks for velocity output in general.

<a id="r10"></a>

### R10 · ASE · Image flags use the original cell after reduction

**HIGH** · P1 P4 · `M3_typo_lut` · `solids.py` · exit 0

[`ase/io/lammpsdata.py:561-570`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L561-570), [`L591-600`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L591-600), [`L612-614`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L612-614), [`L278-280`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/io/lammpsdata.py#L278-280) · [`ase/calculators/lammps/coordinatetransform.py:157-159`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/calculators/lammps/coordinatetransform.py#L157-159), [`L235-242`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/calculators/lammps/coordinatetransform.py#L235-242)

**Test.** Use the periodic cell from R01 with `write_image_flags=True` and **velocities off**. Set positions to (6.35,8,2), (7.31,8,2), (6.11,8.93,2) Å. The x component of the second lattice vector changes from +6 to −4 Å.

**Observed and reference.** The first H has original fractional x = 0.251 and reduced fractional x = 1.051, requiring x image 1. The exported flags leave it at x = −2.69 Å after reconstruction. Its direct O–H length is 9.04 Å. Minimum-image distance and unreduced readback both give 0.96 Å.

**Workflow impact.** The integer flags come from the original basis while positions are wrapped in the output basis. Unwrapped intramolecular coordinates and displacement histories are affected. R01 reproduces with flags off and needs a different correction.

**Proposed fix.** Take `floor((positions @ rot_mat) @ inv(output_cell))` on periodic axes and wrap using that same basis.

**Open-record search.** image flags, write_image_flags, reduce_cell, prism, LAMMPS wrapping.

<a id="r11"></a>

### R11 · ASE · Finite shear breaks StrainFilter force–energy consistency

**MEDIUM-HIGH** · P2 P4 · `M3_typo_lut` · `solids.py` · exit 0

[`ase/filters.py:319-337`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/filters.py#L319-337)

**Test.** Apply engineering shear γxy = 0.12 to the conventional four-atom fcc Cu cell, a = 3.61 Å, EMT calculator. Keep all six generalized coordinates active. Differentiate potential energy centrally in the six strain coordinates using h = 10⁻⁵ and 10⁻⁶.

**Observed and reference.** The xx generalized force is 0.565107354 eV. The two negative derivatives are 0.758888149 and 0.758888147 eV. The largest absolute residual is 0.193780795 eV at the larger step. The xy force is −3.184146595 vs −3.229679886 eV. Units are eV per dimensionless strain.

**Workflow impact.** `set_positions` uses the original cell while the force is the current-volume Cauchy virial. At finite deformation, gradients in the original coordinates require the deformation Jacobian. A cell optimizer can therefore receive a nonconjugate search direction.

**Proposed fix.** With row cells A = A₀F, project `−V sym(F⁻ᵀ σ)` into the six engineering-strain coordinates and then mask.

**Open-record search.** StrainFilter, Cauchy, finite strain, strain gradient, cell filter. The mask report [#1625](https://gitlab.com/ase/ase/-/issues/1625) concerns constrained degrees of freedom. This test has no mask restriction.

<a id="r12"></a>

### R12 · MDAnalysis · Hydrogen-bond counts double when a frame is resampled

**MEDIUM-HIGH** · P3 · `M1_state_order` · `motion.py` · exit 0

[`package/MDAnalysis/analysis/hydrogenbonds/hbond_analysis.py:823-835`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/hydrogenbonds/hbond_analysis.py#L823-L835), [`L937-955`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/hydrogenbonds/hbond_analysis.py#L937-L955)

**Test.** Take the 182 N, H and O backbone sites selected by exact atom names in C. Use the original frame and a copy translated by 1 Å along x. Request `run(frames=[0,1,0])` and `count_by_time()`. Use explicit N,H,O selections and no PBC.

**Observed and reference.** Independent triplet enumeration with D–H ≤ 1.2 Å, 1 < D–A ≤ 3 Å and D–H–A > 150° finds seven bonds per occurrence. There are correctly 21 raw rows, but the returned counts sum to 35. The two-water motif also gives [4,2,4] instead of [2,2,2].

**Workflow impact.** The reduction groups by original frame number then looks up that pooled count once per occurrence. Bootstrap samples with replacement gain a second multiplicity weight. Ordinary unique-frame selection is unaffected in this test.

**Proposed fix.** Store each iteration’s bond count by analysis index and return that vector in sample order.

**Open-record search.** count_by_time, duplicate frames, repeated frames, HBA, multiplicity.

<a id="r13"></a>

### R13 · RDKit · Canonicalization duplicates conformers on unchanged graphs

**MEDIUM-HIGH** · P1 P3 · `M1_state_order` · `mols.py` · exit 0

[`Code/GraphMol/MolStandardize/Tautomer.cpp:648-655`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L648-L655), [`L950-955`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L950-L955), [`L997-1002`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L997-L1002), [`L1023-1033`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L1023-L1033)

**Test.** Remove explicit H from S records 1 and 13, retaining the supplied coordinate array for each fixture. Call `TautomerEnumerator.Canonicalize` once. Check atom identity, coordinate multiplicity and maximum Cartesian difference from the input.

**Observed and reference.** DrugBank_2800 and DrugBank_3346 each preserve the isomeric graph yet return two conformers for one input. The maximum coordinate difference of each returned conformer from the input is exactly 0 Å. A separate native probe assigning ID 3 to a single paracetamol conformer returns IDs 3 and 4.

**Workflow impact.** The selected candidate can already carry the original coordinates. The unconditional restoration loop appends another copy. This changes per-record counts and can overweight these molecules in pooled pose statistics. An average within a molecule of identical copies is unchanged.

**Proposed fix.** Clear the result’s conformers, then copy each source conformer exactly once with its original ID.

**Open-record search.** tautomer, conformer duplication, canonicalize, conformer IDs.

<a id="r14"></a>

### R14 · ASE · Periodic endpoint representation changes full-spring NEB forces

**MEDIUM-HIGH** · P3 P4 · `M3_typo_lut` · `solids.py` · exit 0

[`ase/mep/neb.py:36-45`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/mep/neb.py#L36-45), [`L75-83`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/mep/neb.py#L75-83), [`L184-199`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/mep/neb.py#L184-199)

**Test.** Use three EMT images of Cu on a 3×3×3 Cu(100) slab. With L = 7.65796644 Å, the adatom’s (x,height) pairs are (L−1.2,1.8), (L,2.2), (L+1.2,1.8) Å at y = 1.28 Å. Subtract exactly L only from the final x. Evaluate `method='eb'` with k = 0.1 eV Å⁻².

**Observed and reference.** The middle physical Fz is −1.336695005 eV Å⁻¹. For this short, nonwinding path each segment length is ℓ = √(1.2²+0.4²) Å and the rest length is 1.2 Å. Fz − 2k(ℓ−1.2)0.4/ℓ = −1.340800341. The unwrapped path agrees. The wrapped endpoint gives −1.250423507. `improvedtangent` gives −1.336695005 for both.

**Workflow impact.** Segment vectors use minimum images but the full-spring reference length uses raw endpoints. Equivalent endpoint encodings change a transverse spring force. This test measures the force at one geometry, without inferring a relaxed barrier shift.

**Proposed fix.** Compute the reference chord from the sum of consistently unwrapped segment vectors, preserving a chosen winding.

**Open-record search.** NEB, eqlength, beeline, full spring, minimum image, endpoint.

<a id="r15"></a>

### R15 · MDAnalysis · A plane-restricted fit misses the minimum RMSD

**MEDIUM-HIGH** · P2 P4 · `M3_typo_lut` · `motion.py` · exit 0

[`package/MDAnalysis/transformations/fit.py:153-163`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/transformations/fit.py#L153-L163), [`L260-284`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/transformations/fit.py#L260-L284)

**Test.** Center the 98 Cα coordinates in chain A of H. Apply an extrinsic xyz rotation (35°,40°,15°). Use `fit_rot_trans(...,plane='xy')` with equal weights. Preserve z and solve the two-dimensional least-squares rotation independently.

**Observed and reference.** For the 2 × 2 matrix `H = Xxy.T @ Yxy` the minimizing angle is `atan2(H[0,1] − H[1,0], trace(H))`, or 2.33837557°. The API applies 11.02109707°. Three-dimensional RMSD is 9.64566881 vs 9.52082744 Å, with 1.72256178 Å RMS separation between the two fitted coordinate arrays. The large shared residual includes forbidden tilt.

**Workflow impact.** The routine removes Euler components from an unconstrained 3D fit. Projecting that solution need not minimize the constrained objective. Membrane-frame lateral coordinates can depend on out-of-plane tilt.

**Proposed fix.** Solve the weighted in-plane Procrustes problem directly and preserve the orthogonal coordinate.

**Open-record search.** fit_rot_trans, plane, planar alignment, xy, Euler, constrained RMSD.

<a id="r16"></a>

### R16 · ASE · A cached vibration spectrum overrides a new difference scheme

**MEDIUM** · P3 P4 · `M1_state_order` · `solids.py` · exit 0

[`ase/vibrations/vibrations.py:430-446`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/vibrations/vibrations.py#L430-446), [`L498-513`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/vibrations/vibrations.py#L498-513), [`L526-534`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/vibrations/vibrations.py#L526-534)

**Test.** Use a Cu adatom at (1.28,1.28) Å and height 1.8 Å on the R14 slab. Displace only this atom by 0.02 Å. Reuse the force files for `get_frequencies(direction='forward')` and then default central frequencies on the same object.

**Observed and reference.** Both calls give 145.08825372 cm⁻¹ for the highest mode. A fresh object reading the very same force files gives 147.17242433 cm⁻¹. Separately symmetrizing the central force derivative and diagonalizing the mass-weighted Hessian gives 76.34407712, 76.34885677 and 147.17242433 cm⁻¹.

**Workflow impact.** The vibration object is returned before checking the requested direction or method. A convergence comparison can appear to agree exactly even when the finite-difference estimates differ.

**Proposed fix.** Require both cached method and direction to match before returning `_vibrations`.

**Open-record search.** get_frequencies, read_cache, vibrations cache, direction, finite difference.

<a id="r17"></a>

### R17 · ProLIF · Cation–π detection depends on the first two ring atoms

**MEDIUM** · P2 P3 · `M1_state_order` · `rings.py` · exit 0

[`prolif/utils.py:87-99`](https://github.com/chemosim-lab/ProLIF/blob/fbd59d728dbf23d256e4a89d45994b1b4e643d14/prolif/utils.py#L87-L99) · [`prolif/interactions/interactions.py:283-289`](https://github.com/chemosim-lab/ProLIF/blob/fbd59d728dbf23d256e4a89d45994b1b4e643d14/prolif/interactions/interactions.py#L283-L289), [`L298-327`](https://github.com/chemosim-lab/ProLIF/blob/fbd59d728dbf23d256e4a89d45994b1b4e643d14/prolif/interactions/interactions.py#L298-L327)

**Test.** Use the six ring carbons of Phe A53 in H in CG, CD1, CE1, CZ, CE2, CD2 order. Model an ammonium contact 4.0 Å from their centroid toward projected CG. Fix the pose and cycle the six atom indices. Fit a plane to all six coordinates by SVD. These are controlled cation placements, not measured binding poses.

**Observed and reference.** The fitted RMS height is only 0.006364 Å. At 29.8° to the fitted normal the local estimates range from 29.39014° to 30.100914°, producing [1,1,1,0,0,1] with the default 30° cutoff. At 30.2° two of six pass. All six agree at 28° and 32°. `PiCation` mirrors these results.

**Workflow impact.** The centroid and first two matched atoms define the normal. Slight nonplanarity therefore changes a binary fingerprint under pure atom relabeling. The demonstrated effect is confined to contacts near the threshold.

**Proposed fix.** Use the smallest right singular vector of all centered ring coordinates and `acos(abs(n·u))` for unit vectors.

**Open-record search.** CationPi, PiCation, ring normal, atom order, aromatic plane. The ring-intersection PR [#389](https://github.com/chemosim-lab/ProLIF/pull/389) concerns edge-to-face stacking and ligand–protein role reversal.

## 3. `known_upstream_issue`

### K01 · RDKit · UFF energy after an external coordinate evaluation

**HIGH** · P2 P3 P4 · `M1_state_order` · [#10085](https://github.com/rdkit/rdkit/issues/10085) · `mols.py` · exit 0

[`Code/ForceField/ForceField.cpp:172-190`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/ForceField/ForceField.cpp#L172-L190), [`L287-330`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/ForceField/ForceField.cpp#L287-L330), [`L357-367`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/ForceField/ForceField.cpp#L357-L367)

At S record 13, let x be the 20-atom conformer and displace atom 0 by +0.1 Å along x to obtain y. The same UFF object returns 64.47639867 kcal mol⁻¹ at its stored geometry, 66.78214270 at y and then **66.78349482** at its unchanged stored geometry. A fresh field and explicit evaluation of x recover **64.47639867**. Independent 12-point Gauss–Legendre integration of the fresh x-gradient along the displacement gives 2.30574402 kcal mol⁻¹, matching E(y) − E(x). The main-branch C++ energy sequence agrees. The issue also names other force fields. Only UFF was counted here.

A mixed-coordinate distance cache changes a score on a repeated pose. **Proposed fix.** Invalidate the distance matrix whenever the evaluated geometry changes, including transitions back to stored coordinates.

### K02 · MDTraj · Soft contact distances collapse to zero

**HIGH** · P2 P4 · `M3_typo_lut` · [#2202](https://github.com/mdtraj/mdtraj/pull/2202) · `contacts_cases.py` · exit 0

[`mdtraj/geometry/contact.py:263-277`](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/mdtraj/geometry/contact.py#L263-L277)

Using heavy atoms of C, select the four cystine pairs by S–S distance below 0.225 nm. At the default β = 20 nm with `soft_min=True`, residue-index pairs (2,23), (16,40), (42,53) and (54,59) give **[0,0,0,0] nm** with a NumPy exponential-range warning. Stable double-precision β / logsumexp(β/dᵢ) gives **[0.20183576, 0.20114516, 0.19979607, 0.20211928] nm** on the same atom pairs. A zero replaces each finite close contact.

**Proposed fix.** Accumulate the log-sum-exp in double precision and convert only the final distances.

### K03 · RDKit · The tautomer score prefilter changes the winner

**HIGH** · P2 P3 · `M3_typo_lut` · [#9932](https://github.com/rdkit/rdkit/pull/9932) · `mols.py` · exit 0

[`Code/GraphMol/MolStandardize/Tautomer.cpp:113-119`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L113-L119), [`L139-177`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L139-L177), [`L1015-1023`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L1015-L1023) · [`Code/GraphMol/MolStandardize/Tautomer.h:118-139`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.h#L118-L139)

For the PR’s NCI 2858 input `N=C1NC(=O)CS1`, the five full scores are 8, 10, 99, 10 and 100 in the enumeration order printed by the appendix. The optimized route selects `N=c1[nH]c(O)cs1` with score 100. The exocyclic N attached by a non-ring double bond to aromatic carbon contributes −1, so its full score is 99. The true maximum is `Nc1nc(O)cs1` at 100. Starting from each of the five enumerated forms yields a 3-to-2 split between the two default outputs. Recanonicalizing the first winner gives the second. The compiled default-branch function reproduces the score split.

The original aromaticity can remove a later scoring term and change a registration key. **Proposed fix.** Use aromaticity-independent atomic numbers in the connectivity prefilters and retain the full scoring SMARTS.

## 4. `resolved_on_main`

### F01 · ASE · NVT ignores momenta set after dynamics construction

**HIGH** · P3 P4 · `M1_state_order` · `solids.py` · exit 0

[`ase/md/nose_hoover_chain.py:113-124`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/md/nose_hoover_chain.py#L113-124), [`L138-145`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/md/nose_hoover_chain.py#L138-145)

With the same four-atom Cu crystal, set momenta [(1,0,0),(−1,0,0),(0,1,0),(0,−1,0)] in ASE units either before or after constructing `NoseHooverChainNVT`. Use 1 fs, 300 K and 100 fs damping. Both inputs have K = 0.03147326346 eV immediately before stepping. In 3.30.0 the late initialization gives **6.19 × 10⁻³³ eV** after one step vs **0.03143037509 eV** when initialized early. Main returns **0.03143037509 eV** and x₀ = 0.00154577671 Å in both orders. As an independent scale check, the leading free displacement Δt p/m is approximately 0.00155 Å.

A common initialization order could erase a newly thermalized state. **Main-branch correction.** Read positions and momenta from the current atoms at the start of each step. The installed constructor’s saved copies at lines 114–115 were the stale state. No current open record matching that exact ordering defect was identified.

## 5. `verified_clean_control`

The four controls are local tests of specific invariants. They do not certify an entire package.

| Control | Tested behavior and reference | Observed result |
|---|---|---|
| C01 · RDKit · P1 P3 P4 | For each R02 stereoisomer use 32 atom permutations, seed 622. Run Cleanup, FragmentParent, Uncharger and canonicalization on the hydrochloride. Compare with the specified neutral isomer. Also compare the UFF gradient of S record 13 to coordinate-wise finite differences using a fresh field per call. | **64/64** neutral graphs and specified centers retained, S and R respectively. Pinned C++ canonicalization on the corresponding permuted neutral inputs also retained **64/64**. Maximum fresh-field gradient error fell from 2.8421 × 10⁻⁶ to 2.4117 × 10⁻⁸ kcal mol⁻¹ Å⁻¹ as h went from 10⁻⁴ to 10⁻⁵ Å. |
| C02 · ASE · P2 P4 | In the conventional Cu cell, compare all components of UnitCellFilter and FrechetCellFilter with central energy differences for the symmetric perturbation in the appendix. Integrate NVE for 40 fs at 1 and 0.5 fs. | Maximum errors at h = 10⁻⁵ were **8.29 × 10⁻¹⁰** and **9.84 × 10⁻¹⁰** in the filters’ generalized force units. At h = 10⁻⁶ both remained below 10⁻⁸. Maximum absolute energy excursions fell from **1.04296 × 10⁻⁵** to **2.60679 × 10⁻⁶ eV**. Net momentum norm stayed below 1.6 × 10⁻¹⁴ ASE units at the two endpoints. |
| C03 · MDAnalysis and MDTraj · P2 P3 P4 | Compare fitted RMSD with an SVD proper rotation after displacing 10 Cα sites of H. Cross a 30 Å box at 1 Å per frame, unwrap and compute MSD. Fit 15 rigid copies of all 196 Cα sites using serial and parallel MDTraj superposition. | MDAnalysis **0.627499377620536 Å** vs **0.627499377620592 Å**. Reconstructed x = 28…35 Å, MSD = [0,1,4,9,16,25,36,49] Å². MDTraj serial and parallel coordinates differed by **0** at stored precision. Worst rigid-fit RMSD was **4.21 × 10⁻⁷ nm or less**. |
| C04 · OpenFF and ProLIF · P1 P2 P3 | On S record 13, compare OpenMM particle charges and 40 shortest-path 1–4 charge products against the input at scales 0.8333333333 and 0.5. Round-trip isomeric identity. Check well-separated cation–π poses from R17 in both role directions. | **20/20** charges and **40/40** scaled products agreed at each setting with zero maximum absolute difference in e and e². Isomeric SMILES remained `C[C@@H](O)[C@@H](N)c1nccs1`. All six ring orders passed at 28° and all failed at 32° in both directions. |

**Pinned control locations**

- C01 · [`Code/GraphMol/MolStandardize/Tautomer.cpp:1005-1033`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L1005-L1033) · [`Code/ForceField/ForceField.cpp:313-345`](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/ForceField/ForceField.cpp#L313-L345)
- C02 · [`ase/filters.py:542-561`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/filters.py#L542-561), [`L660-673`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/filters.py#L660-673) · [`ase/md/verlet.py:37-65`](https://gitlab.com/ase/ase/-/blob/44c892a8a78bdb60b98c536720ec5d899c70f1e6/ase/md/verlet.py#L37-65)
- C03 · [`package/MDAnalysis/analysis/rms.py:258-282`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/rms.py#L258-L282) · [`package/MDAnalysis/transformations/nojump.py:165-180`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/transformations/nojump.py#L165-L180) · [`package/MDAnalysis/analysis/msd.py:443-458`](https://github.com/MDAnalysis/mdanalysis/blob/d965de9254568acf4640c3332b9c103eb7a7a49a/package/MDAnalysis/analysis/msd.py#L443-L458) · [`mdtraj/core/trajectory.py:1127-1173`](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/mdtraj/core/trajectory.py#L1127-L1173)
- C04 · [`openff/interchange/interop/openmm/_nonbonded.py:339-369`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/interop/openmm/_nonbonded.py#L339-L369), [`L478-492`](https://github.com/openforcefield/openff-interchange/blob/f5872fda9704e90d22ccd519cc8733f98f9e9637/openff/interchange/interop/openmm/_nonbonded.py#L478-L492) · [`prolif/interactions/interactions.py:283-327`](https://github.com/chemosim-lab/ProLIF/blob/fbd59d728dbf23d256e4a89d45994b1b4e643d14/prolif/interactions/interactions.py#L283-L327)

**Scope of stereochemical retention.** The clean result concerns two centers remote from a tautomerizable π system. Default RDKit enumeration can clear configured sp³ stereo at participating atoms. The starting α configuration in S record 15 was unspecified in the output. That policy-dependent observation was excluded from the discrepancy count. An identifier pipeline should declare its stereo-removal policy explicitly.

## 6. Cleanup

**Confirmed deleted on 31 December 2026 at 06:40:47 UTC.** The entire designated isolated temporary scratch directory, including source checkouts, temporary installations, build outputs, scripts and data, was removed. A second SSH session independently confirmed that neither a directory entry nor a symbolic link remained. Both checks returned exit 0. Existing environments and repositories were left unchanged.

## Reproduction appendix

The following six self-contained Python blocks accept the public fixtures from §1 as positional arguments, in the order listed. Use the corresponding release interpreter or an environment with the pinned source importable. The RDKit probes use the 2026.09.3 interpreter. All blocks expect Python 3.12. The scripts use temporary files for vibrations and format exports. Keep bytecode writing disabled and temporary storage in the designated scratch area. Set `CUDA_VISIBLE_DEVICES=""`, `OPENMM_DEFAULT_PLATFORM=CPU`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `OMP_NUM_THREADS=1`, changing only the last to 2 for the MDTraj block. The numerical values in the cards are the comparison targets.

| Block | Arguments | Library | Cases | Exit |
|---|---|---|---|---:|
| `mols.py` | S W B | RDKit | R02, R03, R06, R13, K01, K03, C01 | 0 |
| `solids.py` | — | ASE | R01, R08–R11, R14, R16, F01, C02 | 0 |
| `motion.py` | H C | MDAnalysis | R07, R12, R15, C03 | 0 |
| `contacts_cases.py` | H C | MDTraj | R04, K02, C03 | 0 |
| `rings.py` | H | ProLIF | R17, C04 | 0 |
| `transfer.py` | S | OpenFF | R05, C04 | 0 |

**RDKit source cross-check.** The Python probes are portable public-API reproductions. For the native confirmation, compile the corresponding pinned source into a C++20 test against compatible RDKit libraries. For R06, call `Descriptors::calcCrippenDescriptors` with (includeHs, force) = (0,0), (1,0), (1,1), (0,0) on the same ROMol. For K01, build an explicit-H `UFF::constructForceField` on S record 13 and use the sequence in the card. For R03, R13, K03 and the stereochemical order check, the isolated translation unit contained the includes, namespaces and unmodified [canonicalize function body](https://github.com/rdkit/rdkit/blob/87d3e0d91ca4167ca6d2e9291a41adf67fa61b19/Code/GraphMol/MolStandardize/Tautomer.cpp#L1005-L1034) with hidden symbol visibility. Enumeration, scoring and picking linked to the matching release library. We checked that the two versions of the complete source file had the same SHA-256, `354e37295993ce5225b74e951d1f276b0c5080d32c04299840f0be52fb83349b`. For S records 1 and 13, we passed heavy-atom coordinates in SMILES traversal order. The two resulting counts were both 2, with zero maximum displacement. R02 additionally loads B directly. F01 requires the same ASE block in both source environments.

**Warnings.** Symmetry-related template matches in R02, exponential range in K02, a separate nonbonded switching warning in R05 and a ProLIF import deprecation did not stop their respective runs. The fixes in this report are one-line recommendations. No upstream code was patched.

### RDKit · `mols.py`

```python
from sys import argv
from rdkit import Chem,rdBase
from rdkit.Chem import Crippen,AllChem,rdMolDescriptors as desc
from rdkit.Chem.MolStandardize import rdMolStandardize as ms
import numpy as np,importlib.util,math
print(rdBase.rdkitVersion)
spec=importlib.util.spec_from_file_location("headAllChem",argv[3])
head=importlib.util.module_from_spec(spec)
spec.loader.exec_module(head)
def logp(s,H=True):
    m=Chem.MolFromSmiles(s)
    if H:m=Chem.AddHs(m)
    contributions={}
    for line in open(argv[2]):
        if not line.strip() or line.startswith('#'):continue
        key,pat,val,*_=line.split('\t')
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(pat),uniquify=False):
            contributions.setdefault(match[0],float(val))
    assert len(contributions)==m.GetNumAtoms()
    return math.fsum(contributions.values())
for s in ['CCN(CC)CC(=O)Nc1c(C)cccc1C','CC(=O)Oc1ccccc1C(=O)O','CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1']:
    m=Chem.MolFromSmiles(s)
    print('Crippen',s,Crippen.MolLogP(m,False),Crippen.MolLogP(m),Crippen.MolLogP(m,True,True),Crippen.MolLogP(m,False),logp(s,False),logp(s))
e=ms.TautomerEnumerator()
for s in ['CC(O)=Nc1ccc(O)cc1','CC(O)=Nc1ccc(OC)cc1']:
    a=Chem.MolFromSmiles(s)
    def describe(m):return Crippen.MolLogP(m),desc.CalcTPSA(m)
    before=describe(a)
    b=e.Canonicalize(a)
    t=Chem.MolToSmiles(b)
    print('tautomer',s,t,before,describe(b),describe(e.Canonicalize(Chem.MolFromSmiles(s))),logp(t))
d=Chem.SDMolSupplier(argv[1],removeHs=False)
for i in [1,13,15]:
    a=Chem.RemoveHs(d[i])
    b=e.Canonicalize(a)
    print('confs',i,Chem.MolToSmiles(a),Chem.MolToSmiles(b),a.GetNumConformers(),b.GetNumConformers(),[np.max(abs(c.GetPositions()-a.GetConformer().GetPositions())) for c in b.GetConformers()])
for s in ['CNC[C@@H](O)c1ccc(O)c(O)c1','CNCC[C@@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1']:
    t=Chem.MolFromSmiles(s)
    a=Chem.MolFromSmiles(s.replace('N','[NH2+]').replace('c','C'))
    for module in (AllChem,head):
        b=module.AssignBondOrdersFromTemplate(t,a)
        print('template',module.__name__,Chem.MolToSmiles(b),desc.CalcMolFormula(b),b.GetAtomWithIdx(1).GetNumRadicalElectrons(),desc.CalcExactMolWt(t)-desc.CalcExactMolWt(b))
        b.GetAtomWithIdx(1).SetNoImplicit(False)
        b.GetAtomWithIdx(1).SetNumRadicalElectrons(0)
        Chem.SanitizeMol(b)
        assert Chem.MolToSmiles(b)==Chem.MolToSmiles(t)
    m=Chem.MolFromSmiles(s.replace('N','[NH2+]')+'.[Cl-]')
    rng=np.random.default_rng(622)
    out=set()
    for j in range(32):
        a=Chem.RenumberAtoms(m,rng.permutation(m.GetNumAtoms()).tolist())
        a=ms.Uncharger().uncharge(ms.FragmentParent(ms.Cleanup(a)))
        b=e.Canonicalize(a)
        out.add((Chem.MolToSmiles(b),Chem.GetFormalCharge(b),str(Chem.FindMolChiralCenters(b)[0][1])))
    print('standardize',s,out,Chem.FindMolChiralCenters(t))
m=d[13]
def ff():return AllChem.UFFGetMoleculeForceField(m)
F=ff()
x=m.GetConformer().GetPositions().ravel()
y=x.copy()
y[0]+=.1
print('UFF',F.CalcEnergy(),F.CalcEnergy(y.tolist()),F.CalcEnergy(),ff().CalcEnergy())
G=np.array(ff().CalcGrad())
for h in [1e-4,1e-5]:
    fd=np.array([(ff().CalcEnergy((x+t).tolist())-ff().CalcEnergy((x-t).tolist()))/(2*h) for t in np.eye(x.size)*h])
    print('fresh gradient error',h,np.max(abs(fd-G)))
p,w=np.polynomial.legendre.leggauss(12)
def grad(t):
    z=x.copy()
    z[0]+=t
    return ff().CalcGrad(z.tolist())[0]
print('work',.05*sum(b*grad(.05*(a+1)) for a,b in zip(p,w)))
m=Chem.MolFromSmiles('N=C1NC(=O)CS1')
for a in e.Enumerate(m):
    print(Chem.MolToSmiles(a),e.ScoreTautomer(a),Chem.MolToSmiles(e.Canonicalize(a)))
print('full',Chem.MolToSmiles(e.Canonicalize(m,e.ScoreTautomer)))
```

### ASE · `solids.py`

```python
import numpy as np, io, tempfile, ase
from ase import Atoms, units
from ase.io import write,read
from ase.build import bulk, molecule, fcc100, add_adsorbate
from ase.filters import StrainFilter, FrechetCellFilter, UnitCellFilter
from ase.calculators.emt import EMT
from ase.thermochemistry import IdealGasThermo
from ase.vibrations import Vibrations
from ase.mep import NEB
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.verlet import VelocityVerlet
print('version',ase.__version__)
T=298.15
gas=IdealGasThermo([.292],geometry='linear',atoms=molecule('N2'),symmetrynumber=2,spin=0)
s=gas.get_entropy(T,verbose=False)
p=gas.get_entropy(T,pressure=1e5,verbose=False)
m=gas.atoms.get_masses().sum()*units._amu
k,h=units._k,units._hplanck
I=max(gas.atoms.get_moments_of_inertia())*units._amu*1e-20
x=.292/(units.kB*T)
ref=units.kB*(2.5+np.log((2*np.pi*m*k*T/h**2)**1.5*k*T/1e5)
             +1+np.log(8*np.pi**2*I*k*T/(2*h**2))+x/np.expm1(x)-np.log1p(-np.exp(-x)))
print('entropy',units.bar,s,p,ref,T*(s-ref),T*(s-ref)*96.48533)
w=Atoms('OH2',positions=[[2,2,2],[2.96,2,2],[1.76,2.93,2]],cell=[10]*3,pbc=True)
w.set_velocities(np.array([[.01,0,0],[0,.25,0],[0,0,.1]]))
def rt(a,fmt,**kw):
    out=io.StringIO()
    write(out,a,format=fmt,**kw)
    return read(io.StringIO(out.getvalue()),format=fmt)
for sort in (False,True):
    y=rt(w,'vasp',sort=sort)
    print('sort',sort,y.symbols,w.get_kinetic_energy(),y.get_kinetic_energy())
a=w.copy()
a.cell=[[10,0,0],[6,10,0],[0,0,10]]
a.translate([4.35,6,0])
a.set_velocities(np.array([[-.01,.02,-.01],[.12,-.16,.08],[-.04,-.16,.08]]))
for red in [False,True]:
    for flags,vel in [(False,True),(True,False)]:
        y=rt(a,'lammps-data',masses=True,velocities=vel,write_image_flags=flags,reduce_cell=red)
        if vel:print('velocity',red,y.get_velocities()[0],y.get_kinetic_energy(),a.get_kinetic_energy())
        if flags:print('image',red,y.cell[1],y.positions[:,0],a.positions[:,0],y.get_distance(0,1),y.get_distance(0,1,mic=True))
def cu():
    a=bulk('Cu','fcc',a=3.61,cubic=True)
    a.calc=EMT()
    return a
for cls in [StrainFilter,FrechetCellFilter,UnitCellFilter]:
    a=cu()
    f=cls(a)
    P=f.get_positions()
    if cls==StrainFilter: P.flat[-1]=.12
    else: P[-3:]+=len(a)*np.array([[.02,.04,0],[.04,-.01,.02],[0,.02,.03]])
    f.set_positions(P)
    g=f.get_forces().ravel()
    def E(q):
        f.set_positions(q.reshape(P.shape))
        return a.get_potential_energy()
    for h in [1e-5,1e-6]:
        fd=np.array([(E(P.ravel()-v)-E(P.ravel()+v))/(2*h) for v in np.eye(P.size)*h])
        print(cls.__name__,h,abs(g-fd).max(),g[-6],fd[-6],g[-1],fd[-1])
def surf(x,z):
    a=fcc100('Cu',(3,3,3),a=3.61,vacuum=6)
    add_adsorbate(a,'Cu',z,(x,1.28))
    a.calc=EMT()
    return a
L=surf(0,2).cell[0,0]
for method in ['eb','improvedtangent']:
    for end in [1.2+L,1.2]:
        imgs=[surf(x,z) for x,z in [(L-1.2,1.8),(L,2.2),(end,1.8)]]
        F=imgs[1].get_forces()[-1].copy()
        band=NEB(imgs,k=.1,method=method)
        out=band.get_forces()[-1]
        print('band',method,L,end,F[2],out[2],'ref z',F[2]-2*.1*(np.hypot(1.2,.4)-1.2)*.4/np.hypot(1.2,.4) if method=='eb' else F[2])
a=surf(1.28,1.8)
with tempfile.TemporaryDirectory() as d:
    v=Vibrations(a,indices=[len(a)-1],name=d+'/v',delta=.02)
    v.run()
    fw=v.get_frequencies(direction='forward')
    cen=v.get_frequencies()
    fresh=Vibrations(a,indices=[len(a)-1],name=d+'/v',delta=.02).get_frequencies()
    def force(x):
        b=a.copy()
        b.calc=EMT()
        b.positions[-1]+=x
        return b.get_forces()[-1]
    H=np.array([(force(-x)-force(x))/.04 for x in .02*np.eye(3)])
    freq=units._hbar*1e10/np.sqrt(units._e*units._amu)/units.invcm*np.sqrt(np.linalg.eigvalsh((H+H.T)/2)/a.get_masses()[-1]+0j)
    print('vib forward,cached central,fresh central,FD',fw,cen,fresh,freq)
for late in (False,True):
    a=cu()
    mom=np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0]],float)
    if not late: a.set_momenta(mom)
    dyn=NoseHooverChainNVT(a,timestep=units.fs,temperature_K=300,tdamp=100*units.fs)
    if late: a.set_momenta(mom)
    K=a.get_kinetic_energy()
    dyn.run(1)
    print('nhc late',late,K,a.get_kinetic_energy(),a.positions[0,0])
for step in (1,.5):
    a=cu()
    a.set_momenta(mom)
    dyn=VelocityVerlet(a,timestep=step*units.fs)
    E0=a.get_total_energy()
    ds=[]
    for i in range(int(40/step)):
        dyn.run(1)
        ds.append(abs(a.get_total_energy()-E0))
    print('NVE',step,max(ds),np.linalg.norm(a.get_momenta().sum(0)))
```

### MDAnalysis · `motion.py`

```python
from sys import argv
import numpy as np, MDAnalysis as md
from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis as HBA, WaterBridgeAnalysis as WBA
from MDAnalysis.transformations import fit_rot_trans
from MDAnalysis.analysis.rms import rmsd
from MDAnalysis.transformations.nojump import NoJump
from MDAnalysis.analysis.msd import EinsteinMSD
from scipy.spatial.transform import Rotation
print(md.__version__)
def waters(same):
    u=md.Universe.empty(9,n_residues=4,n_segments=4,atom_resindex=[0,0,1,1,1,2,2,2,3],residue_segindex=[0,1,2,3],trajectory=True)
    for k,v in dict(names='N H OW HW1 HW2 OW HW1 HW2 O'.split(),types=list('NHOHHOHHO'),resnames=['ALA','SOL','SOL','GLY'],resids=[10,7,7 if same else 8,20],segids=['A','W1','W2','B']).items():u.add_TopologyAttr(k,v)
    u.add_bonds([(0,1),(2,3),(2,4),(5,6),(5,7)])
    X=np.array([[0,0,0],[1,0,0],[2.85,0,0],[2.85,.96,0],[2.85,-.24,.93],[5.75,0,0],[6.71,0,0],[5.51,-.93,0],[8.6,0,0]])
    u.load_new(np.array([X,X],dtype=np.float32))
    b=WBA(u,'segid A','segid B',selection1_type='donor',donors=['N','OW'],acceptors=['O','OW']).run()
    print('repeated water id',same,b.count_by_time(),b.results.timeseries[0])
    h=HBA(u,hydrogens_sel='type H',acceptors_sel='type O')
    h.run()
    print('HBA',h.results.hbonds[:2],h.count_by_time())
    h.run(frames=[0,1,0])
    print('bootstrap',h.frames,h.results.hbonds[:,0],h.count_by_time())
waters(False)
waters(True)
lines=open(argv[1])
Y=np.array([[float(l[j:j+8]) for j in (30,38,46)] for l in lines if l.startswith('ATOM') and l[21]=='A' and l[12:16].strip()=='CA'])
def system(P):
    u=md.Universe.empty(len(P),trajectory=True)
    u.add_TopologyAttr('masses',np.ones(len(P))*12.011)
    u.atoms.positions=P
    return u
Y-=Y.mean(0)
X=Rotation.from_euler('xyz',[35,40,15],degrees=True).apply(Y)
A,B=system(X),system(Y)
def root(x):return np.sqrt(np.mean(np.sum(x*x,axis=1)))
fit_rot_trans(A.atoms,B.atoms,plane='xy')(A.trajectory.ts)
out=A.atoms.positions
def arg(x,y):
    H=x[:,:2].T@y[:,:2]
    return np.rad2deg(np.arctan2(H[0,1]-H[1,0],np.trace(H)))
angle=arg(X,Y)
best=Rotation.from_euler('z',angle,degrees=True).apply(X)
print('plane',len(Y),arg(X,out),angle,root(out-Y),root(best-Y),root(out-best),abs(out[:,2]-X[:,2]).max())
X[35:45]+=[2,1,0]
X-=X.mean(0)
u,s,vt=np.linalg.svd(X.T@Y)
R=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
print('Kabsch',rmsd(X,Y,superposition=True),root(X@R-Y))
z=md.Universe.empty(1,trajectory=True)
z.load_new(np.array([[[i%30,2,2]] for i in range(28,36)],dtype=np.float32),dimensions=[30,30,30,90,90,90])
z.trajectory.add_transformations(NoJump())
e=EinsteinMSD(z,msd_type='xyz',fft=False).run()
print('unjump',z.trajectory.coordinate_array[:,0,0],e.results.timeseries)
raw=[l for l in open(argv[2]) if l.startswith("ATOM") and l[12:16].strip() in ("N","H","O")]
names=np.array([l[12:16].strip() for l in raw])
X=np.array([[float(l[j:j+8]) for j in (30,38,46)] for l in raw])
u=md.Universe.empty(len(X),trajectory=True)
u.add_TopologyAttr("names",names)
u.load_new(np.array([X,X+[1,0,0]],dtype=np.float32))
hb=HBA(u,donors_sel="name N",hydrogens_sel="name H",acceptors_sel="name O").run(frames=[0,1,0])
def norm(x):return np.linalg.norm(x)
n=0
for D in X[names=='N']:
    for H in X[names=='H']:
        if norm(D-H)>1.2:continue
        for A in X[names=='O']:
            if 1<norm(D-A)<=3 and (D-H)@(A-H)<np.cos(np.deg2rad(150))*norm(D-H)*norm(A-H):
                n+=1
print("protein HBA",len(X),n,len(hb.results.hbonds),hb.count_by_time())
```

### MDTraj · `contacts_cases.py`

```python
from sys import argv
import mdtraj as md,numpy as np,itertools
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
def heavy(f):
    top=md.Topology()
    keys={}
    chains={}
    xyz=[]
    for l in open(argv[1 if f=="1hvr" else 2]):
        if l.startswith('ENDMDL'):break
        if not l.startswith('ATOM'):continue
        atom=l[12:16].strip()
        sym=l[76:78].strip() or atom[0]
        if sym=='H':continue
        c=l[21]
        r=int(l[22:26])
        if c not in chains:chains[c]=top.add_chain()
        if (c,r) not in keys:keys[c,r]=top.add_residue(l[17:20],chains[c],resSeq=r)
        top.add_atom(atom,md.element.get_by_symbol(sym),keys[c,r])
        xyz.append([float(l[j:j+8]) for j in (30,38,46)])
    return md.Trajectory(np.array([xyz])/10,top)
t=heavy('1hvr')
from scipy.spatial.transform import Rotation
ids=np.array([a.index for a in t.top.atoms if a.name=='CA'])
X=t.xyz[0,ids].astype(float)
X-=X.mean(0)
Z=np.stack([Rotation.from_euler('xyz',[22,17,k],degrees=True).apply(X)+[3,2,1] for k in range(0,150,10)])
b=md.Trajectory(X[None],None)
fits=[md.Trajectory(Z.copy(),None).superpose(b,parallel=par).xyz for par in (False,True)]
print("rigid",len(X),np.max(abs(fits[0]-fits[1])),max(np.sqrt(np.mean(np.sum((x-X)**2,-1))) for x in fits[1]))
d,p=md.compute_contacts(t)
res=list(t.top.residues)
cross=np.array([(i,j) for i,j in itertools.combinations(range(len(res)),2) if j>=i+3 and res[i].chain!=res[j].chain and all(any(a.name=='CA' for a in res[k].atoms) for k in (i,j))])
def coords(t):
    return [t.xyz[0,[a.index for a in r.atoms]].astype(float) for r in t.top.residues]
c=coords(t)
ref=np.array([cdist(c[i],c[j]).min() for i,j in cross])
dc,_=md.compute_contacts(t,cross)
print('HIV',t.n_residues,len(p),len(cross),sum(res[i].chain!=res[j].chain for i,j in p),sum(ref<.45),min(ref),cross[np.argmin(ref)],max(abs(dc[0]-ref)))
t=heavy('cobrotoxin_dry_neutral_0')
c=coords(t)
sg=[a for a in t.top.atoms if a.name=='SG']
pairs=[(a.residue.index,b.residue.index) for a,b in itertools.combinations(sg,2) if np.linalg.norm(t.xyz[0,a.index]-t.xyz[0,b.index])<.225]
ref=[20/logsumexp(20/cdist(c[i],c[j])) for i,j in pairs]
out=md.compute_contacts(t,pairs,soft_min=True)[0]
print('cystines',pairs,out,ref)
```

### ProLIF · `rings.py`

```python
from sys import argv
import numpy as np,prolif
from prolif.interactions import CationPi,PiCation
from prolif.residue import Residue
from rdkit import Chem
def res(smiles,xyz,order=None):
    m=Chem.MolFromSmiles(smiles)
    c=Chem.Conformer(len(xyz))
    for i,x in enumerate(xyz):
        c.SetAtomPosition(i,x)
        m.GetAtomWithIdx(i).SetUnsignedProp('mapindex',i)
    m.AddConformer(c)
    if order is not None:m=Chem.RenumberAtoms(m,order)
    return Residue(m)
rows={l[12:16].strip():[float(l[j:j+8]) for j in (30,38,46)] for l in open(argv[1]) if l.startswith("ATOM") and l[17:26]=="PHE A  53"}
X=np.array([rows[key] for key in "CG CD1 CE1 CZ CE2 CD2".split()])
X-=X.mean(axis=0)
n=np.linalg.svd(X,full_matrices=False)[2][-1]
if n[2]<0:n=-n
e=X[0]-n*(n@X[0])
e/=np.linalg.norm(e)
print('ring RMS height',np.linalg.norm(X@n)/np.sqrt(6))
for theta in [28,29.8,30.2,32]:
    a=np.deg2rad(theta)
    p=4*(np.sin(a)*e+np.cos(a)*n)
    cat=res('[NH3+]C',[p,p*1.37])
    hit,angle,reverse=[],[],[]
    for i in range(6):
        ring=res('c1ccccc1',X,np.roll(np.arange(6),-i).tolist())
        cp=CationPi()
        ix=ring.GetSubstructMatches(cp.pi_ring[0])[0]
        A,B=ring.xyz[list(ix[:2])]
        normal=np.cross(A,B)
        angle.append(np.rad2deg(np.arccos(abs(normal@p)/4/np.linalg.norm(normal))))
        hit.append(len(list(cp.detect(cat,ring))))
        reverse.append(len(list(PiCation().detect(ring,cat))))
    print(theta,hit,reverse,np.round(angle,6))
```

### OpenFF · `transfer.py`

```python
from sys import argv
from rdkit import Chem
from openff.toolkit import Molecule,ForceField
from openff.interchange import Interchange
from openff.units import unit
import numpy as np, openmm as om,networkx as nx, pathlib,tempfile
import openff.interchange,openff.toolkit
s=Chem.SDMolSupplier(argv[1],removeHs=False)[13]
mol=Molecule.from_rdkit(s,hydrogens_are_explicit=True)
q=np.array([a.GetDoubleProp("PartialCharge") for a in s.GetAtoms()])
mol.partial_charges=q*unit.elementary_charge
X=s.GetConformer().GetPositions()
G=nx.Graph((b.GetBeginAtomIdx(),b.GetEndAtomIdx()) for b in s.GetBonds())
pairs=[(i,j) for i,d in nx.all_pairs_shortest_path_length(G,cutoff=3) for j,n in d.items() if n==3 and j>i]
U=sum(1389.354576*q[i]*q[j]/np.linalg.norm(X[i]-X[j]) for i,j in pairs)
print(s.GetProp('_Name'),Chem.MolToSmiles(Chem.RemoveHs(s)),len(X),len(pairs),sum(q),U)
for change in (False,True):
    ff=ForceField("openff_unconstrained-2.2.1.offxml")
    if change: ff['Electrostatics'].scale14=.5
    ic=Interchange.from_smirnoff(ff,mol.to_topology(),charge_from_molecules=[mol],box=np.eye(3)*4*unit.nanometer)
    with tempfile.TemporaryDirectory() as d:
        ic.to_lammps(d+'/s')
        line=next(l for l in pathlib.Path(d+'/s_pointenergy.in').read_text().splitlines() if l.startswith("special_bonds"))
        f=float(line.split()[-1])
        lines=pathlib.Path(d+'/s.lmp').read_text().splitlines()
        k=lines.index("Atoms")+2
        row={int(r[0])-1:np.array(r[3:7],float) for r in (l.split() for l in lines[k:k+len(q)])}
        print('parsed 1-4',f*sum(1389.354576*row[i][0]*row[j][0]/np.linalg.norm(row[i][1:]-row[j][1:]) for i,j in pairs))
        target=ic['Electrostatics'].scale_14
        print('target,LAMMPS',target,line,U*target,U*f,U*(f-target))
    sys=ic.to_openmm(combine_nonbonded_forces=True)
    nb=next(x for x in sys.getForces() if isinstance(x,om.NonbondedForce))
    exc={}
    for t in range(nb.getNumExceptions()):
        i,j,c,_,_=nb.getExceptionParameters(t)
        exc[tuple(sorted([i,j]))]=c.value_in_unit(om.unit.elementary_charge**2)
    charges=np.array([nb.getParticleParameters(i)[0].value_in_unit(om.unit.elementary_charge) for i in range(len(q))])
    print('OpenMM',len(charges),max(abs(charges-q)),max(abs(exc[i,j]-target*q[i]*q[j]) for i,j in pairs),sum(1389.354576*exc[i,j]/np.linalg.norm(X[i]-X[j]) for i,j in pairs))
    print('Stereo',Chem.MolToSmiles(Chem.RemoveHs(mol.to_rdkit())))
```
