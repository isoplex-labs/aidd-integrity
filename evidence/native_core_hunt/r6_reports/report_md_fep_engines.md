# Numerical fidelity in molecular dynamics and alchemical free energy workflows

**CPU audit · 31 December 2026 · Scientific analysis**

| Classification | Count | Interpretation |
|---|---:|---|
| `verified_discrepancy` | **16** | Reproduced on the pinned default branch. No matching open report or change request found for this specific failure. |
| `known_upstream_issue` | 2 | Reproduced upstream and matched an open report. |
| `resolved_on_main` | 1 | Reproduced in the installed release and passed on the default branch. |
| `verified_clean_control` | 4 | One bounded quantitative comparison per suite. |

**Principal result.** On the same peptide frames, reversing the two BAR work sets returned **+7.2550 kJ/mol in both directions**. The independent roots were −0.3784 and +0.3784 kJ/mol. Two separate model-transfer errors removed three peptide constraints and 32 ordinary bond terms, respectively. These are finite-input comparisons. A single-configuration energy error does not establish the magnitude or sign of a converged binding ΔΔG error.

## 1. Repositories, evidence and scope

Each row links to the default-branch commit. The ten existing depth-one checkouts were checked against fresh `git ls-remote --symref … HEAD` responses. All ten matched. File links below resolve to these commits. GM main identifies itself as 2028.0-dev and OM master as 8.7.

| Key | Repository | Branch | Full SHA | Execution evidence |
|---|---|---|---|---|
| GM | [gromacs/gromacs](https://gitlab.com/gromacs/gromacs) | `main` | [`4961ceb5c5894a85ac7543503f9db1453b863975`](https://gitlab.com/gromacs/gromacs/-/commit/4961ceb5c5894a85ac7543503f9db1453b863975) | Compiled `gmx`, mixed precision, CPU only. Compared 2026.4. |
| OM | [openmm/openmm](https://github.com/openmm/openmm) | `master` | [`08dbd565f07016cd52329d76dba63c5444b2cae0`](https://github.com/openmm/openmm/commit/08dbd565f07016cd52329d76dba63c5444b2cae0) | Built Reference and CPU kernels. Loaded the upstream application layer and rebuilt its Cython helper. Compared 8.4 and 8.6.1. |
| CT | [Amber-MD/cpptraj](https://github.com/Amber-MD/cpptraj) | `master` | [`8879402e8c48e97bd2ceff9d156b277284622d34`](https://github.com/Amber-MD/cpptraj/commit/8879402e8c48e97bd2ceff9d156b277284622d34) | V7.17.3 CPU build with NetCDF. Compared V6.24.0. |
| PE | [ParmEd/ParmEd](https://github.com/ParmEd/ParmEd) | `master` | [`ea32b47be30766c692d3079ee461cd0e7ad04374`](https://github.com/ParmEd/ParmEd/commit/ea32b47be30766c692d3079ee461cd0e7ad04374) | Imported source directly. Compared 4.3.1. |
| AC | [Amber-MD/AmberClassic](https://github.com/Amber-MD/AmberClassic) | `main` | [`bb75e83313e7ae73da4b520d6122fe4752bd1762`](https://github.com/Amber-MD/AmberClassic/commit/bb75e83313e7ae73da4b520d6122fe4752bd1762) | Source provenance only. The LEaP and SANDER control used installed AmberTools. |
| OF | [OpenFreeEnergy/openfe](https://github.com/OpenFreeEnergy/openfe) | `main` | [`d0741e03a97fa49d55bf2d52a3b86a09d507850a`](https://github.com/OpenFreeEnergy/openfe/commit/d0741e03a97fa49d55bf2d52a3b86a09d507850a) | Executed the upstream relative hybrid topology factory. |
| OT | [choderalab/openmmtools](https://github.com/choderalab/openmmtools) | `main` | [`f6fe77ad09a1122ffe87e29e5b76a4c2761b5be2`](https://github.com/choderalab/openmmtools/commit/f6fe77ad09a1122ffe87e29e5b76a4c2761b5be2) | Executed the upstream absolute alchemical factory. |
| GU | [OpenFreeEnergy/gufe](https://github.com/OpenFreeEnergy/gufe) | `main` | [`2a162894b87aafafedc5b2322197e51833677471`](https://github.com/OpenFreeEnergy/gufe/commit/2a162894b87aafafedc5b2322197e51833677471) | Ligand mapping distances and charge. |
| KA | [OpenFreeEnergy/kartograf](https://github.com/OpenFreeEnergy/kartograf) | `main` | [`f5db61f5feff141d4ce7dbf979754ac1f3e7f6de`](https://github.com/OpenFreeEnergy/kartograf/commit/f5db61f5feff141d4ce7dbf979754ac1f3e7f6de) | Scoring of fixed mappings. |
| LO | [OpenFreeEnergy/Lomap](https://github.com/OpenFreeEnergy/Lomap) | `main` | [`00ca6f3286c0e427b3981ef7eb1d3e007861e7e4`](https://github.com/OpenFreeEnergy/Lomap/commit/00ca6f3286c0e427b3981ef7eb1d3e007861e7e4) | Default and common-substructure scores on fixed mappings. |

### How to read the evidence

* **Execution.** Every reported measurement completed with exit status 0, including the analysis commands and reference calculations. Linux x86-64, Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. CUDA visibility was empty. GROMACS used `mdrun -nb cpu -pme cpu -bonded cpu -update cpu -ntmpi 1 -ntomp 1`. OpenMM used Reference except for the explicit one-thread CPU comparison. No GPU calculations were used.
* **Build boundary.** OM kernel checks linked a C++ driver to the freshly built library. OM application checks ran unmodified upstream Python with its rebuilt `compiled.pyx` and the 8.6.1 Python bindings. PE, OF and OT numerical comparisons used OpenMM 8.4 Reference as the common evaluator. CT used the existing build of the matching checkout. The API tests exercise the indicated functions. They do not represent complete production simulations.
* **Scope.** Source locations in the supplied exclusion list were excluded from the findings and targeted tests. Counts group repeated seeds, related branches, versions and alternate examples under a single mechanism. Sampling was targeted. No suite-wide pass rate or prevalence estimate follows from these counts. Long multistate runs, complete binding protocols and mapping generation are outside the executed evidence.
* **Units.** Unless specified, lengths are nm, energies are kJ/mol, forces are kJ/mol/nm and times are ps. CT uses Å. Frames and Python atom indices start at zero in recipes. CLI atom and residue numbers start at one. For coordinate transforms, box vectors are rows of $B$. A minimum image minimizes $\|\Delta x+nB\|$ over lattice translations.
* **Tags.** P1 covers transfer of physical information, P2 model or scoring fidelity, P3 state and ordering independence, and P4 units, numerical resolution and conservation. The first tag is primary. Within the requested two-family scheme, `M1_state_order` covers retained state, selection, image and ordering effects. `M3_typo_lut` covers wrong coefficients, indices, lookups or missing dispatch cases. These labels describe observed behavior. Severity reflects the affected calculation. CRITICAL denotes a changed Hamiltonian with dominant or missing interactions. HIGH denotes a large estimator, force or topology change. MEDIUM-HIGH denotes a narrower observable or preparation risk.

### Public tracker screening

The read-only screen searched open titles and descriptions, including pull or merge requests. The snapshot and follow-up queries span approximately 06:14–06:35 UTC on the audit date. The deduplicated snapshots contained [684 GM issues](https://gitlab.com/gromacs/gromacs/-/issues?state=opened) and [343 GM merge requests](https://gitlab.com/gromacs/gromacs/-/merge_requests?state=opened), plus open GitHub issues and PRs for [OM, 404](https://github.com/openmm/openmm/issues?q=is%3Aopen), [CT, 71](https://github.com/Amber-MD/cpptraj/issues?q=is%3Aopen), [PE, 219](https://github.com/ParmEd/ParmEd/issues?q=is%3Aopen), [OF, 477](https://github.com/OpenFreeEnergy/openfe/issues?q=is%3Aopen), [OT, 273](https://github.com/choderalab/openmmtools/issues?q=is%3Aopen), [GU, 142](https://github.com/OpenFreeEnergy/gufe/issues?q=is%3Aopen), [KA, 19](https://github.com/OpenFreeEnergy/kartograf/issues?q=is%3Aopen) and [LO, 22](https://github.com/OpenFreeEnergy/Lomap/issues?q=is%3Aopen). The initial OM listing hit a rate limit. The paginated search result independently covered all 404 distinct records, with no incomplete-results flag.

Searches included command names, function names and mechanism terms such as Bennett, time clipping, reference imaging, donor roles, combination rule, constraints, offsets, cyclic peptide, ion cutoff, multiple forces, periodic exceptions and softcore. Similar reports are linked where they could affect classification. Comments, closed discussions and reports outside these trackers can contain prior observations. No upstream report or PR was created.

### Reproduction inputs

* **DPDP** uses CT [topology](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/test/DPDP.parm7) and [trajectory](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/test/DPDP.nc), 332 atoms and 100 frames. Read Cartesian coordinates as float64 and divide Å by ten for GROMACS.
* **TZ2** uses CT [topology](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/test/tz2.ortho.parm7) and [trajectory](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/test/tz2.ortho.nc), ten frames of a solvated peptide, residues 1–13, with 1,691 waters.
* **A3G** uses the first 33 atoms of PE [Ala₃ coordinates](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/test/files/ala3.solv.gro) and the protein molecule from [its topology](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/test/files/ala3.solv.top). Retain the force-field includes and set the molecule list to `Protein 1`. Translate atom 1 to (3.95, 2, 2) in a 4 nm cube. Use the original internal geometry. Wrap by component modulo 4 when indicated.
* **A3P** uses PE [Ala₃ PDB](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/test/files/ala_ala_ala.pdb) with `amber14-all.xml`, adding `amber14/tip3p.xml` for solvation. Unless specified, leave the coordinates as stored.

### Reading the comparisons

Each fix is a proposed correction inferred from the numerical and source evidence. No patch was applied or validated here. The largest differences in instantaneous energy reflect missing exclusions, lost bonded terms or initial overlaps. For free-energy comparisons the reversal and time-window checks directly test the estimator on the exact same desired sample set.

## 2. Results classified as `verified_discrepancy`

A second remote HEAD check matched every pinned SHA. All M cards refer to the default-branch SHA of the named repository. The same numerical failures were also observed in the installed GM, CT and PE versions. Application tests in OM were repeated on both installed versions. OF and OT results refer to the upstream source on the common evaluator.

| ID | Suite | Workflow | Severity | Principles | mechanism_family | Observed difference |
|---|---|---|---|---|---|---|
| M01 | GM | BAR root interval | HIGH | P2, P4 | `M3_typo_lut` | +7.2550155 vs −0.3783611 kJ/mol |
| M02 | PE | Peptide constraints and exclusions | CRITICAL | P1, P4 | `M3_typo_lut` | 0 of 3 constraints and 9 lost exclusions |
| M03 | OF | Hybrid force collection | CRITICAL | P1, P3 | `M1_state_order` | 1 of 33 harmonic terms retained |
| M04 | PE | GROMOS combination rule 1 | CRITICAL | P1, P4 | `M3_typo_lut` | Near-zero vs −206.895 force on methane |
| M05 | OT | Alchemical 1–4 imaging | HIGH | P1, P3, P4 | `M1_state_order` | −4.663998 kJ/mol upon wrapping |
| M06 | GM | BAR equilibration filtering | HIGH | P3, P4 | `M1_state_order` | +0.7460412 vs −0.3333874 kJ/mol |
| M07 | OM | Split nonbonded offsets | HIGH | P3, P2 | `M1_state_order` | −2.073525 or −0.544953 kJ/mol error |
| M08 | GM | Fitted fluctuation reference | HIGH | P3, P4 | `M1_state_order` | Maximum deviation 2.6947 vs 0.0531 nm |
| M09 | CT | Native contacts across a box face | HIGH | P3, P2 | `M1_state_order` | 0 vs 18 native contacts |
| M10 | CT | Mixed hydrogen-bond masks | HIGH | P2, P3 | `M3_typo_lut` | 2 vs 47 bond occurrences |
| M11 | CT | Solvent preceding a peptide | HIGH | P3 | `M1_state_order` | 0 vs 5 intrapeptide hydrogen bonds |
| M12 | CT | Solvent donor direction | MEDIUM-HIGH | P2 | `M3_typo_lut` | 266 vs 154 water-donor occurrences |
| M13 | GM | Distance-based clustering | HIGH | P3, P2 | `M1_state_order` | 5 vs 2 clusters at 0.10 nm |
| M14 | OM | Cyclic peptide serialization | HIGH | P1 | `M3_typo_lut` | 24 → 23 heavy-atom bonds |
| M15 | OM | Fixed-count box construction | HIGH | P4, P2 | `M1_state_order` | Minimum periodic O–O distance 0.14320 nm |
| M16 | OM | Ion placement across box faces | MEDIUM-HIGH | P4, P3 | `M1_state_order` | 0.17741 nm Cl–Cl vs 0.50 nm cutoff |

### Shared BAR reference for M01 and M06

For each direction make a two-column XVG file of time and work in kJ/mol. For A use `@ subtitle "T = 300 (K) lambda = 0"` and `@ s0 legend "DH to 1"`. Swap the state numbers for B. Run `gmx bar -f … -prec 7`. Use the indicated time flags only for M06. For the equal sample counts here, solve the following residual with Brent's method on [−80, 80] in kJ/mol using $RT=0.008314462618\times300$.

$$
g(D)=\sum_i \operatorname{expit}((D-F_i)/RT)
-\sum_j \operatorname{expit}((-D-R_j)/RT)=0 .
$$

Here $F=U_B-U_A$ on A configurations and $R=U_A-U_B$ on B configurations. The constructed harmonic windows use actual peptide distances to test the estimator. They are deliberately controlled work sets and carry no equilibrium or convergence interpretation.

### M01 · BAR root interval

**GM · HIGH · P2, P4 · `M3_typo_lut`**  
[`src/gromacs/gmxana/gmx_bar.cpp:1651-1658`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_bar.cpp#L1651-1658) · [`src/gromacs/gmxana/gmx_bar.cpp:1683-1707`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_bar.cpp#L1683-1707) · [`src/gromacs/gmxana/gmx_bar.cpp:1730-1761`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_bar.cpp#L1730-1761)

**Test.** Sort the DPDP frames by the Cα distance of residues 5 and 8, atom indices 63 and 102. Use the lowest 30 for A and highest 30 for B. In each set assign times 0–29. Compute $U_B-U_A=500[(r-0.705)^2-(r-0.585)^2]$. The smallest forward and reverse works are 7.255015455 and 7.333065677.

**Result.** The root is −0.378361065. GM returns **+7.2550155**, again +7.2550155 after swapping the two work arrays. The reversed reference is +0.378361065. A symmetric check with $r_A=0.40+0.02\sin(2\pi i/30)$, $r_B=r_A+0.07$ and force constant 2,000 about 0.40 and 0.47 gives +2.1153387 in either direction against zero.

**Mechanism and impact.** The bisection interval pools forward and reverse work with the same sign even though the residual reverses the second contribution. With positive work in both directions the true root can fall outside it. The reported value then follows an extreme observation, invalidating reversal and potentially shifting a free-energy leg.

**Fix.** Bracket with forward and sign-reversed reverse works, include the sample-count shift and expand until the residual changes sign before bisecting.

### M02 · Peptide constraints and exclusions

**PE · CRITICAL · P1, P4 · `M3_typo_lut`**  
[`parmed/gromacs/gromacstop.py:403-418`](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/gromacs/gromacstop.py#L403-L418) · [`parmed/gromacs/gromacstop.py:449-471`](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/gromacs/gromacstop.py#L449-L471) · [`parmed/gromacs/gromacstop.py:514-521`](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/gromacs/gromacstop.py#L514-L521)

**Test.** In A3G replace the first three N–H bonds 1–2, 1–3 and 1–4 by function-1 `[ constraints ]` rows of length 0.101. Keep angles, torsions and pairs. Compare `load_file(...).createSystem(nonbondedMethod=NoCutoff, removeCMMotion=False)` with the original and compare GM single-point energies on the same structure, with continuation enabled.

**Result.** PE creates **zero constraints** and reduces nonbonded exceptions from 163 to 154. The lost pairs comprise three N–H, three H–H and three H–Cα contacts. Summing their unscaled Coulomb and mixed LJ energies gives **+23,640.442706**. Removing 0.002881 of N–H stretch predicts the observed +23,640.439825 change, from 5.301209 to 23,645.741035. Native GM changes from −2.805054 to −2.807861. Compare differences within each engine because absolute energy conventions differ.

**Mechanism and impact.** The section dispatch handles SETTLE and explicit exclusions but silently skips ordinary constraint records. The missing links also change which neighbors interact. The parser reports `unknown_functional=False`. An unrelated zero-period torsion warning occurred for both PE systems. [PE #1313](https://github.com/ParmEd/ParmEd/issues/1313) concerns rewriting crystal-water constraints as SETTLE.

**Fix.** Retain constraint lengths and function-specific exclusion connectivity, or reject the conversion before emitting an incomplete system.

### M03 · Hybrid force collection

**OF · CRITICAL · P1, P3 · `M1_state_order`**  
[`src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py:517-522`](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py#L517-L522) · [`src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py:1247-1257`](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py#L1247-L1257)

**Test.** Make two A3P systems with `NoCutoff` and no center-of-mass remover. Add a Cα restraint on indices 4 and 24 with $k=1000$, target 0.60 in A and 0.65 in B. Map all 33 atoms identically as core in `HybridTopologyFactory`. Set every lambda parameter to 0 or 1. Repeat with the same restraint appended to the existing bond force and then in a separate `HarmonicBondForce` added last.

**Result.** Separate forces leave **1 of 33** bond terms in the hybrid. A gives 32.673344005 vs 50.761539649 and B gives 27.249595560 vs 45.337791204. At both endpoints the missing $\sum k_b(r_b-r_{0b})^2/2$ is 18.088195644 and the maximum component force difference is 1,038.988585. Merging the forces restores both endpoints. The same pattern occurred with separate ordinary and Urey–Bradley forces in a supplementary four-carbon model. Three 1.5 Å bonds with AMBER-style $K=300$ kcal/mol/Å² had lengths 1.6, 1.5 and 1.5 Å. Losing their stretch term removed 12.552000 kJ/mol.

**Mechanism and impact.** A dictionary keyed by class keeps only the last instance. An independently added restraint can remove the peptide's stretching forces. The two equal deficits at one geometry do not imply cancellation across ensembles. [OT #296](https://github.com/choderalab/openmmtools/issues/296) concerns a separate factory in another repository.

**Fix.** Collect all forces per class and merge compatible term lists with their settings, rejecting unsupported multiplicity explicitly.

### M04 · GROMOS combination rule 1

**PE · CRITICAL · P1, P4 · `M3_typo_lut`**  
[`parmed/gromacs/gromacstop.py:446-448`](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/gromacs/gromacstop.py#L446-L448) · [`parmed/gromacs/gromacstop.py:854-863`](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/gromacs/gromacstop.py#L854-L863) · [`share/top/gromos54a7.ff/ffnonbonded.itp:187`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/share/top/gromos54a7.ff/ffnonbonded.itp#L187)

**Test.** Use one GROMOS 54A7 united-atom methane and one SPC water at C–O separation 0.320. Set `[ defaults ] 1 1 no 1 1`. Give CH4 and OW the respective $(C_6,C_{12})$ values (0.01317904, 3.4363044×10⁻⁵) and (0.0026173456, 2.634129×10⁻⁶), with zero LJ on water H. Use SPC SETTLE and intrawater exclusions. Methane is neutral. No explicit cross override is needed.

**Result.** Geometric mixing yields $(0.005873168,9.514026\times10^{-6})$. Hence $C_{12}/r^{12}-C_6/r^6=2.782288184$. GM with no potential shift gives 2.782289. PE → OpenMM gives 8.68×10⁻⁸ total and essentially zero methane force, **+2.73×10⁻¹⁴ vs −206.894818** along the C→O axis. The force isolates the cross term from residual water geometry energy.

**Mechanism and impact.** The parser selects geometric mixing but reads the two coefficient fields as σ and ε. This removes most of the short-range repulsion in this hydration contact. [PE #1168](https://github.com/ParmEd/ParmEd/issues/1168) concerns explicit `[ pairs ]` with exclusions. This test has neither intermolecular pair records nor cross exclusions.

**Fix.** For positive coefficients compute $\sigma=(C_{12}/C_6)^{1/6}$ and $\epsilon=C_6^2/(4C_{12})$ before unit conversion, preserving zero-interaction types.

### M05 · Alchemical 1–4 imaging

**OT · HIGH · P1, P3, P4 · `M1_state_order`**  
[`openmmtools/alchemy/alchemy.py:1842-1849`](https://github.com/choderalab/openmmtools/blob/f6fe77ad09a1122ffe87e29e5b76a4c2761b5be2/openmmtools/alchemy/alchemy.py#L1842-L1849) · [`openmmtools/alchemy/alchemy.py:1984-1997`](https://github.com/choderalab/openmmtools/blob/f6fe77ad09a1122ffe87e29e5b76a4c2761b5be2/openmmtools/alchemy/alchemy.py#L1984-L1997)

**Test.** Put A3P in a 3 nm cube with PME, 1 nm cutoff, dispersion correction off and no center-of-mass remover. Enable periodic bonded distances and `setExceptionsUsePeriodicBoundaryConditions(True)`. Use the default `AbsoluteAlchemicalFactory` with all atoms alchemical, all lambdas 1. Translate N₁ to (2.7, 1.5, 1.5) and compare whole and modulo-3 positions.

**Result.** The parent is 32.949073625 for both representations. The alchemical system gives 32.949073625 whole and **28.285075311 wrapped**. For the 16 affected LJ exceptions, summing $U_{14}(r_{raw})-U_{14}(r_{MIC})$ gives −4.663998314, matching the observed shift to 3×10⁻¹³. Maximum force component error is 192.411521.

**Mechanism and impact.** Exception LJ terms move into custom bonds with nonperiodic distances. Wrapped coordinates can therefore change a fully coupled endpoint. This requires a source system that explicitly enables periodic exceptions.

**Fix.** Propagate `getExceptionsUsePeriodicBoundaryConditions()` to each replacement exception bond force.

### M06 · BAR equilibration filtering

**GM · HIGH · P3, P4 · `M1_state_order`**  
[`src/gromacs/gmxana/gmx_bar.cpp:1272-1293`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_bar.cpp#L1272-1293) · [`src/gromacs/gmxana/gmx_bar.cpp:1720-1743`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_bar.cpp#L1720-1743)

**Test.** Measure DPDP Cα 6–9, indices 77 and 109. Set $h(r)=1000[(r-0.57)^2-(r-0.52)^2]$. Use $F=h$ on frames 0–29 and $R=-h$ on 30–59, both timestamped 100–129. Prepend ten pairs of ten-row files with consecutive times 0–99. In pair $j$, repeat $+h(r_{(j)})$ and $-h(r_{(j)})$, using the ten smallest distances in ascending order. Run `-b 100 -e 130`.

**Result.** The 30+30 retained values give **−0.333387413** by the reference and −0.3333874 in GM when pretrimmed. With the earlier files present GM returns **+0.7460412**. Independently retaining just one extra row from each earlier file gives +0.746041188. A symmetric 30-frame harmonic check gave 0.0000000 pretrimmed and 2.3978226 with ten preceding segments.

**Mechanism and impact.** The start index stores the last timestamp below the threshold. Each excluded restart segment can leak one observation, so the estimate changes with file partitioning.

**Fix.** Select the first index with $t\ge b$ and discard empty half-open ranges, including segments entirely before the start.

### M07 · Split nonbonded offsets

**OM · HIGH · P3, P2 · `M1_state_order`**  
[`platforms/reference/src/ReferenceKernels.cpp:925-939`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/platforms/reference/src/ReferenceKernels.cpp#L925-L939) · [`platforms/reference/src/ReferenceKernels.cpp:1136-1145`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/platforms/reference/src/ReferenceKernels.cpp#L1136-L1145)

**Test.** Serialize the A3P `NoCutoff` system, then load it in the upstream C++ driver. For atom 0, $q=0.1414$ and $\epsilon=0.71128$. At λ=1 add one `NonbondedForce` particle parameter offset $(-q,0,-\epsilon)$ or split it into charge and well-depth offsets on the same particle and global parameter. Keep exceptions fixed.

**Result.** Reference gives 44.472233426 jointly, **42.398708679** for charge then ε and **43.927280734** in reverse order. Directly summing over ordinary pairs of atom 0 gives residual Coulomb −2.073524746 and LJ −0.544952691, respectively. The optimized CPU backend gives 44.472292258 in all three cases. A separate 0.50 nm opposite-ion test also showed the ordering effect in 8.4 and 8.6.1.

**Mechanism and impact.** The Reference map overwrites the previous entry for the same parameter and particle. This can change endpoint energies when independent code registers charge and steric changes under one λ. Single combined offsets were stable.

**Fix.** Sum vector offsets per key or retain every record through initialization and updates.

### M08 · Fitted fluctuation reference

**GM · HIGH · P3, P4 · `M1_state_order`**  
[`src/gromacs/gmxana/gmx_rmsf.cpp:358-382`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_rmsf.cpp#L358-382) · [`src/gromacs/gmxana/gmx_rmsf.cpp:399-408`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_rmsf.cpp#L399-408)

**Test.** For A3G rotate all atoms after C₂ about the Cα₂→C₂ axis by +25° to form frame two. Round both frames to 0.001 nm and wrap them. Generate two TPR references with `grompp` from the same first structure, whole and wrapped. Run `gmx rmsf -s ref.tpr -f series.gro -o fl.xvg -od dev.xvg -xvg none` on System with default fitting.

**Result.** A mass-weighted, proper-rotation Kabsch fit of reconstructed coordinates gives mean per-atom RMSF 0.01844119 and maximum reference deviation 0.05306258. GM with the whole reference gives 0.01844545 and 0.0531. Changing only the reference image gives **0.02525758 and 2.6947**. Fitting whole frames to the split target independently gives 0.02525552 and 2.69465290.

**Mechanism and impact.** Frame reconstruction precedes fitting, but the target is centered while split. This biases flexibility profiles and can introduce box-scale apparent displacement in an intact peptide.

**Fix.** Reconstruct the reference with its own topology and box before centering and fitting.

### M09 · Native contacts across a box face

**CT · HIGH · P3, P2 · `M1_state_order`**  
[`src/Action_NativeContacts.cpp:456-461`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_NativeContacts.cpp#L456-L461) · [`src/Action_NativeContacts.cpp:542-548`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_NativeContacts.cpp#L542-L548) · [`src/ImageOption.h:30-39`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/ImageOption.h#L30-L39)

**Test.** Take the TZ2 peptide from frame 0. For the non-H atoms of Ser1 and Trp11, center the midpoint of the two mean x coordinates on the x=40 Å face. Wrap all coordinates into a 40 Å cube and write a PDB with CRYST1. Use this file for topology, reference and trajectory. Compare `nativecontacts :1&!@H= :11&!@H= reference distance 4.5 mindist` with `first`.

**Result.** Direct enumeration gives zero raw and **18 minimum-image contacts**. `reference` calls all 18 nonnative. `first` calls all 18 native. Both report the same 3.1390 Å minimum. A frame thus loses its own native contacts solely through the reference-loading path.

**Mechanism and impact.** Explicit reference setup enables imaging but resets the image type to none. The first-frame path sets the type before counting. [CT #640](https://github.com/Amber-MD/cpptraj/issues/640) concerns contact-map output.

**Fix.** Select the image type from the reference box before calling `DetermineNativeContacts`.

### Hydrogen-bond counting reference for M10–M12

For each frame enumerate bonded donor–H pairs and all selected acceptors. Count D–A distances ≤3.0 Å and D–H–A angles ≥135°. No image correction was requested. There are no threshold ties affecting these results. A count summed over frames refers to bond occurrences. The comparison uses the program's own F/O/N eligibility convention, without assuming a protonation model. [CT #392](https://github.com/Amber-MD/cpptraj/issues/392) lists enhancements and does not identify the following counting errors.

### M10 · Mixed hydrogen-bond masks

**CT · HIGH · P2, P3 · `M3_typo_lut`**  
[`src/Action_HydrogenBond.cpp:465-470`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L465-L470) · [`src/Action_HydrogenBond.cpp:512-515`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L512-L515) · [`src/Action_HydrogenBond.cpp:989-1019`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L989-L1019)

**Test.** On all 100 DPDP frames, run `hbond Mix donormask @N,NZ,NE2,OG,OG1,OH acceptormask @OG,OG1,OH`. Repeat with only `@N,NZ,NE2` in the donor mask.

**Result.** The independent enumeration counts 45 nitrogen-donor and two hydroxyl-donor occurrences. CT gives all 45 when restricted to nitrogen donors. Adding the hydroxyl donors drops the total to **2 instead of 47**, with errors in 39 frames. Every mixed-mask frame matches the hydroxyl-only subtotal.

**Mechanism and impact.** Donor-only sites follow dual-role sites in the vector. The loop visits only later dual-role partners, missing donor-only → dual-role pairs. Expanding the donor mask can erase real peptide hydrogen bonds.

**Fix.** Enumerate donor-only × dual-role pairs in the allowed direction in addition to the dual-role triangular loop.

### M11 · Solvent preceding a peptide

**CT · HIGH · P3 · `M1_state_order`**  
[`src/Action_HydrogenBond.cpp:474-499`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L474-L499) · [`src/Action_HydrogenBond.cpp:503-510`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L503-L510)

**Test.** Export TZ2 frame 0 with peptide residues 1–13 and water 14 as separate chains with TER. Keep the atom names, bonds inferred from the same coordinates and relative peptide order. Place the water first or last in the file. Compare `hbond All` and `hbond Sol !:WAT`.

**Result.** Geometry gives five solute hydrogen bonds. Default CT reports **0 with water first and 5 with water last**. Explicit solvent exclusion restores five in either order. With water first the default selector detects zero dual-role sites, compared with 23 for the explicit solute mask.

**Mechanism and impact.** The selection iterator advances only inside the nonsolvent block, so it can remain on a skipped solvent atom and miss later peptide donors. This is relevant to files with crystallographic water before a chain.

**Fix.** Consume each matching mask index before skipping solvent or construct the iterator from a solvent-filtered mask.

### M12 · Solvent donor direction

**CT · MEDIUM-HIGH · P2 · `M3_typo_lut`**  
[`src/Action_HydrogenBond.cpp:619-627`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L619-L627) · [`src/Action_HydrogenBond.cpp:1063-1087`](https://github.com/Amber-MD/cpptraj/blob/8879402e8c48e97bd2ceff9d156b277284622d34/src/Action_HydrogenBond.cpp#L1063-L1087)

**Test.** On all ten TZ2 frames compare `hbond W :1-13 solventdonor :WAT@O`, the corresponding `solventacceptor` selection and both together. Use the UV column and check donor direction in the averages.

**Result.** Water→peptide gives 154 events by geometry and peptide→water gives 112. **Donor-only CT reports 266**, identical frame by frame to the combined mask. Acceptor-only gives the expected 112. In frame 1 the two directional counts are 16 and 11, and the donor-only output is 27.

**Mechanism and impact.** The solvent site stores its hydrogens but loses the acceptor permission. The loop then allows every solvent donor to accept. Direction-specific hydration counts rise by 72.7% in this sample.

**Fix.** Store donor and acceptor flags separately and guard each direction by the corresponding flag.

### M13 · Distance-based clustering

**GM · HIGH · P3, P2 · `M1_state_order`**  
[`src/gromacs/gmxana/gmx_cluster.cpp:1143-1175`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_cluster.cpp#L1143-1175) · [`src/gromacs/gmxana/gmx_cluster.cpp:1286-1305`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/gmxana/gmx_cluster.cpp#L1286-1305)

**Test.** Take DPDP frames 0, 5, …, 95. Round coordinates to 0.001 nm and write GRO frames with a 6 nm cube. Select the same 20 Cα atoms for analysis in `gmx cluster -nopbc -dista -method linkage -cutoff 0.10 -cl representatives.gro`. Change only the output selection from Cα to all 332 atoms.

**Result.** For each frame pair take the RMS difference over the 190 unique Cα distances and compute connected components under the cutoff. The mean is 0.113684119 nm with **2 clusters**. GM matches with Cα output. All-atom output gives **0.188128 nm and 5 clusters**, matching the independent all-atom calculation of 0.188130175 and five. At 0.07 nm the same change produces 2 vs 20 clusters.

**Mechanism and impact.** The trajectory buffer uses the union of analysis and output atoms. The distance-matrix calculation consumes this entire union. Requesting more atoms in representative structures thus changes the inferred populations. [GM !2907](https://gitlab.com/gromacs/gromacs/-/merge_requests/2907) is a general reimplementation.

**Fix.** Compute distance matrices only on coordinates selected by `fitidx[0:ifsize]` and retain the union for writing.

### M14 · Cyclic peptide serialization

**OM · HIGH · P1 · `M3_typo_lut`**  
[`wrappers/python/openmm/app/pdbfile.py:172-195`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/pdbfile.py#L172-L195) · [`wrappers/python/openmm/app/pdbfile.py:416-424`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/pdbfile.py#L416-L424) · [`wrappers/python/openmm/app/pdbxfile.py:369-377`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/pdbxfile.py#L369-L377)

**Test.** Build cyclo(Gly)₆ with RDKit from `N1CC(=O)` + four copies of `NCC(=O)` + `NCC1=O`. Add hydrogens, embed with seed 42, optimize with MMFF up to 2,000 iterations and remove H. Write the 24 heavy atoms as six standard GLY residues in N, CA, C, O order with reciprocal CONECT for serials 1 and 23. Read, write and reread using `PDBFile`.

**Result.** The N–C closure is 0.137891334 nm. Input contains **24 bonds**, including the closure. Output has no CONECT, and the reread topology contains **23 bonds** with exactly (1,23) missing. The PDBx writer also emits zero `_struct_conn` fields for this topology. The PDBx observation is writer-only.

**Mechanism and impact.** The writer assumes standard residue pairs are reconstructible except for disulfides. Losing the closure changes the heavy-atom graph and can alter terminal preparation. [OM #3276](https://github.com/openmm/openmm/issues/3276) covers patched CHARMM caps and [#4844](https://github.com/openmm/openmm/issues/4844) proposes explicit bond records. Neither describes this head-to-tail closure test.

**Fix.** Serialize every input bond absent from the graph that standard connectivity rules would regenerate.

### M15 · Fixed-count box construction

**OM · HIGH · P4, P2 · `M1_state_order`**  
[`wrappers/python/openmm/app/modeller.py:485-487`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/modeller.py#L485-L487) · [`wrappers/python/openmm/app/modeller.py:616-636`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/modeller.py#L616-L636) · [`wrappers/python/openmm/app/modeller.py:648-651`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/modeller.py#L648-L651)

**Test.** For each shape reset Python's random seed to 42. Solvate A3P using `numAdded=2000` and 0.15 M NaCl. For each O, search all O positions in the 26 adjacent images. Compare with ordinary nonperiodic nearest neighbors and the 0.17683 nm edge filter used by the alternate box-size path. Each box contains 1,990 waters and five NaCl pairs.

| Shape | Volume, nm³ | Shortest image O–O, nm | O sites below 0.17683 nm | Initial salt molarity |
|---|---:|---:|---:|---:|
| Cube | 66.69620 | 0.143204 | 18 | 0.12449 |
| Rhombic dodecahedron | 93.52281 | 0.170539 | 4 | 0.08878 |
| Truncated octahedron | 83.98435 | 0.158506 | 2 | 0.09886 |

**Result.** The raw nearest O–O is 0.247046 nm for all three boxes. The closest cubic image pair alone contributes **32,446.58 kJ/mol** of TIP3P LJ repulsion, using σ=0.3150752406575124 and ε=0.635968. Site counts count both ends. Molarity is $5/(0.602214076\,|\det B|)$. The ion-count routine uses a bulk-water approximation. The concentration values describe the starting volume only.

**Mechanism and impact.** The fixed-count branch trims a Cartesian selection, resizes from its largest span plus 0.1 nm and skips the final periodic clash filter. This can put severe overlaps into the first minimization. The evidence concerns initial conditions, with no claim of a persistent NPT density bias.

**Fix.** Recheck minimum-image separations in the final cell and refill rejected sites under the same periodic criterion until the requested count is met.

### M16 · Ion placement across box faces

**OM · MEDIUM-HIGH · P4, P3 · `M1_state_order`**  
[`wrappers/python/openmm/app/modeller.py:368-389`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/modeller.py#L368-L389) · [`wrappers/python/openmm/app/modeller.py:676-680`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/modeller.py#L676-L680) · [`wrappers/python/openmm/app/data/amber14/tip3p.xml:268`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/data/amber14/tip3p.xml#L268)

**Test.** Independently of M15, use a fixed 4 nm cube, A3P, TIP3P and 0.15 M NaCl. Run the upstream application 100 times with Python seeds 0–99. Inspect all 66 pairs of the 12 added ions in each box. The default internal ion cutoff is 0.50 nm.

**Result.** **10/100** starts violate the periodic cutoff, for seeds 3, 9, 10, 26, 44, 51, 60, 69, 88 and 98. At seed 69 the two chloride coordinates are (−1.55565, 0.80445, −1.63515) and (2.30055, 0.74585, −1.72095). The raw distance is 3.857600 nm, the minimum image **0.177409 nm**, and the raw minimum over all pairs 1.092685 nm. The Cl–Cl LJ term alone is 39,646.36 kJ/mol. OM 8.6.1 reproduces seed 69. In 8.4, seed 61 gives a 0.335274 nm Na–Cl pair.

**Mechanism and impact.** The rejection check uses unwrapped Cartesian separation. Across a box face it can accept pairs that violate the initial ion-spacing rule. The frequency is specific to this geometry and these seeds.

**Fix.** Apply the final periodic cell's minimum-image metric in the ion rejection test.

## 3. Results classified as `known_upstream_issue`

### K01 · OM Reference misses an in-cutoff triclinic pair

**HIGH · P4, P3 · `M1_state_order`** · [OM #5612](https://github.com/openmm/openmm/issues/5612) and [PR #5630](https://github.com/openmm/openmm/pull/5630) · [`platforms/reference/src/SimTKReference/ReferenceNeighborList.cpp:166-204`](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/platforms/reference/src/SimTKReference/ReferenceNeighborList.cpp#L166-L204)

Use the reported two-ion geometry with charges +1 and −1, zero ε, `CutoffPeriodic`, cutoff 0.927 and dielectric 78.3. The box rows are (2.952,0,0), (−1.476,2.556506992,0) and (0,0,2.06084). Place the ions at (−0.1904,2.0156,0.6248) and (−0.2014,1.2404,0.7755). The nearest-image distance is 0.789788915.

The reaction-field formula $-138.935457644[1/r+(\epsilon_r-1)r^2/((2\epsilon_r+1)r_c^3)-3\epsilon_r/((2\epsilon_r+1)r_c)]$ gives **−5.886924564**. Upstream Reference returned zero energy and zero force. CPU gave −5.886938572. The release checks also gave zero on Reference. Missing a voxel image can remove a physical neighbor. Enumerate all intersecting translated windows and use a nonnegative modulo. This reproduces a published diagnostic pair.

### K02 · OF default Gapsys steric continuation

**HIGH · P2, P4 · `M3_typo_lut`** · [OF #886](https://github.com/OpenFreeEnergy/openfe/issues/886) · [`src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py:988-996`](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py#L988-L996) · [`src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py:2232-2238`](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py#L2232-L2238)

Use the factory's default v2 path on an uncharged disappearing carbon and an environment carbon, σ=0.34, ε=0.5, separation 0.20. A mapped inert core particle at (0,0.4,0) has zero ε. The environment is at the origin and the disappearing atom at (0.2,0,0). Map the core and environment identically. Set `lambda_sterics_delete` to λ. For the matched GM calculation use `couple-lambda0=vdw`, `couple-lambda1=none`, `sc-function=gapsys`, α=0.85 and no LJ shift.

For $L=0.85\sigma[(26/7)\lambda]^{1/6}$, $d=r-L$, let $U$ be LJ scaled by $1-\lambda$. Below L, linear continuation of the radial force gives $U(L)+U'(L)d+U''(L)d^2/2$. See the [GROMACS free-energy equations](https://manual.gromacs.org/current/reference-manual/functions/free-energy-interactions.html) and [CPU implementation](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/nbnxm/softcore_functions.h#L213-276).

| λ | OF energy | Analytical energy | GM energy | OF radial force | Analytical force |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 1116.96934 | 1116.96934 | 1116.96838 | 68466.41433 | 68466.41433 |
| 0.5 | 6.943245 | 24.803130 | 24.803146 | 55.578619 | 352.231025 |
| 0.8 | 0.724125 | 3.773461 | 3.773459 | 5.559803 | 47.183945 |

OF substitutes the cutoff force for the required curvature in the quadratic term, changing the intermediate-state Hamiltonian in close contacts. Use the derivative-matched quadratic above in the ordinary and exception expressions. Only the ordinary pair was measured here. This test does not show a biased exact endpoint difference.

## 4. Result classified as `resolved_on_main`

### R01 · GM CPU free-energy shift virial

**HIGH · P3, P4 · `M1_state_order`** · [GM #5730](https://gitlab.com/gromacs/gromacs/-/issues/5730) · [fix 028c78a8](https://gitlab.com/gromacs/gromacs/-/commit/028c78a8aefdc2d532f3b104e594fb2cd76c89a5) · [`src/gromacs/mdtypes/threaded_force_buffer.cpp:381-393`](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/mdtypes/threaded_force_buffer.cpp#L381-393)

Place two neutral carbon sites at (0.2,1,1) and (2.8,1,1) in a 3 nm cube, σ=0.34 and ε=0.35. Use zero velocities, `nsteps=0`, continuation, 1 nm cutoffs, `vdw-modifier=none` and a single CPU thread. Compare the ordinary interaction to a fully coupled solute at λ=0 using `free-energy=yes`, `vdw-lambdas=0 1`, `couple-lambda0=vdw`, `couple-lambda1=none` and `sc-alpha=0.5`. Read Potential and Pressure with `gmx energy`.

All four energies are −0.328871. With $q=(0.34/0.4)^6$, $P=16.60539067\times24\epsilon q(2q-1)/(3V)=-0.159574609$ bar. **2026.4 gives +1.037236 bar for FEP** and −0.159575 for the ordinary pair. Main gives −0.159575 for both. The fix includes the first requested thread buffer in the shift-virial reduction. The remaining open ticket does not override the successful main-branch comparison.

**Peptide replication.** In a second calculation translate A3G atom 1 to (0.24,2,2). Add a neutral, 16.043 Da single-site methane at (−0.20,2,2) with the same LJ parameters as the pair above. Wrap into the 4 nm cube. Couple only methane. Across the face, 2026.4 reports 139.432327 bar with FEP vs 136.876678 bar without it. Translating both molecules by +2 nm in x brings them to 136.876541 and 136.876495 bar, respectively. Main gives 136.876663 bar for both across the face and agreement within 0.00013 bar after translation. The absolute pressures describe a single unrelaxed configuration. The diagnostic is invariance to the translation and coupling representation.

## 5. Baselines classified as `verified_clean_control`

| ID | Suite and tested path | Independent comparison and acceptance |
|---|---|---|
| C01 | GM [distance](https://gitlab.com/gromacs/gromacs/-/blob/4961ceb5c5894a85ac7543503f9db1453b863975/src/gromacs/trajectoryanalysis/modules/distance.cpp#L350-357) | Use the 20 rounded DPDP frames from M13 and `-nopbc -normpbc -select "atomnr 64 plus atomnr 103" -oall`. Mean 0.637800 vs 0.637824273 nm by Euclidean norm. Maximum error 0.000463624 nm is below half a 0.001 nm output unit on 2026.4 and main. |
| C02 | OM [hydrogen mass repartitioning](https://github.com/openmm/openmm/blob/08dbd565f07016cd52329d76dba63c5444b2cae0/wrappers/python/openmm/app/forcefield.py#L1341-L1350) | Solvate A3P in a 2.4 nm cube. Compare `constraints=HBonds, rigidWater=True` before and after `hydrogenMass=3 Da`. All 17 peptide H masses and their parent debits matched bond-by-bond. Total mass stayed 7,635.554164 Da for 1,266 particles. Maximum water mass change 0 Da. Both systems had 1,250 constraints. |
| C03 | AmberTools → PE [createSystem](https://github.com/ParmEd/ParmEd/blob/ea32b47be30766c692d3079ee461cd0e7ad04374/parmed/structure.py#L2014-L2026) → OM | Build `sequence { ACE ALA NME }` with LEaP ff14SB, 22 atoms and 21 bonds. SANDER 24 single point with `imin=1, maxcyc=0, ntb=0, igb=0, cut=999, ntc=1, ntf=1`. PE master on Reference gave bond, angle and torsion terms 0.0205983, 0.3619940, 9.6439991 kcal/mol vs 0.0206, 0.3620, 9.6440. Direct 1–4 LJ and Coulomb sums gave 5.0156917 and 48.9354638 vs 5.0157 and 48.9355. All round correctly. |
| C04 | OF [hybrid endpoints](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py#L1230-L1257) | M03 with the restraint in the existing force. The hybrid has 33 terms. A and B absolute energy errors were 2.56×10⁻¹³ and 2.42×10⁻¹³. The maximum force component error was 7.96×10⁻¹³, below 10⁻⁹ in both comparisons. |

For C03, the total from Reference was −13.33514555 kcal/mol. Replacing the OpenMM Coulomb prefactor with Amber's $18.2223^2$ in Å and kcal/mol changes the total by +0.00107977 to −13.33406578, consistent with SANDER's printed −13.334. The prefactor accounts for the difference in the total energy.

**Additional scope check, excluded from the four control counts.** A 0.2 Å translation of an explicit-H toluene conformer preserved GU pair distances. LO gave $e^{-0.2}=0.818731$ for a six-heavy-atom core and 1 for the complete seven-heavy-atom core. KA [documents an unnormalized displacement](https://github.com/OpenFreeEnergy/kartograf/blob/f5db61f5feff141d4ce7dbf979754ac1f3e7f6de/src/kartograf/mapping_metrics/metric_mapping_rmsd.py#L26-L45), which gave 0.489898, 0.529150 and 0.774597 Å over 6, 7 and 15 sites. Those values equal $0.2\sqrt{N}$. We did not classify that documented convention as a new discrepancy.

## 6. Cleanup and reproducibility boundary

The dedicated remote evaluation tree was deleted in full, including the temporary checkouts, build products, scripts, dependencies and test data. A separate SSH session confirmed at 06:42:18 UTC on 31 December 2026 that neither the directory nor a symbolic link remained. The pinned inputs, numerical recipes and results above are the reproducibility record.
