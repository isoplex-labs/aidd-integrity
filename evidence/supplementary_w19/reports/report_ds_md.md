# When molecular simulation workflows change the scientific decision

**CPU-only paired evaluation · 31 December 2026**

Equilibration filtering shifted relative hydration estimates without changing the four-solute ordering. In six selected low-overlap comparisons, the forward estimate had the opposite sign from the independent Bennett root. Changing the requested representative atoms reduced the leading Trp-cage cluster from 151 to 27 frames at 0.07 nm. A contact screen using the default pair list missed all ten protein interfaces. Two separately triggered topology errors disrupted Ala₃ in water, including one run that completed with 22 of 32 covalent distances above 3 Å.

These are finite-input effects under specified conditions. The study measures changes in numerical estimates, assignments and trajectory integrity. It does not establish equilibrium affinities, a population frequency of software defects or experimental binding labels. Each comparison holds the input observations or starting state fixed. Differences are tested arm minus control unless stated otherwise.

## 2A · Alchemical free energies

### NC-373 · Restart files and hydration ranking

We ran 36 independent 100 ps GROMACS windows in TIP3P water, 3.6 ns in total. A common fully coupled minimum per solute supplied the coordinates. Each state received fresh velocities. The first 10 ps of methanol and ethanol gave −18.752 and −20.889 kJ/mol, respectively. Their order reversed in the production interval. This time dependence illustrates the sampling limitation. All file comparisons below reuse the same observations.

We split each original work series into 1, 5, 10 or 20 contiguous equal files, preserving timestamps and XVG legends. The ten-file case used `part00` through `part09`. Each window was simulated continuously. Partitioning only the files isolates the analysis effect from any change in dynamics. Of the 200 samples at 0.5 ps intervals in [0, 100) ps, the last 100 form the pretrimmed control. The raw endpoint at 100 ps remains in the JSON. We used [`gmx bar`](https://manual.gromacs.org/current/onlinehelp/gmx-bar.html) with seven decimal places. Hydration is the negative sum of adjacent decoupling increments. Relative hydration is the second solute minus the first.

**Ten files per state.** Energies are in kJ/mol. Each shift column gives kJ/mol followed by kcal/mol. An explicit end beyond the final record isolates the start filter.

| Solute | Waters | States | Trimmed | `-b 50` | Shift | Shift with `-b 50 -e 101` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Methane | 389 | 7 | 8.1308673 | 8.1245862 | -0.006281 / -0.001501 | -0.110873 / -0.026499 |
| Ethane | 388 | 7 | 9.3574478 | 9.2371771 | -0.120271 / -0.028745 | +0.003268 / +0.000781 |
| Methanol | 390 | 11 | -19.4847334 | -19.4576611 | +0.027072 / +0.006470 | +0.093873 / +0.022436 |
| Ethanol | 387 | 11 | -16.6409317 | -16.8631983 | -0.222267 / -0.053123 | -0.130934 / -0.031294 |

| Solute contrast | Trimmed ΔΔG | `-b 50` ΔΔG | Shift in kJ/mol / kcal/mol |
| --- | ---: | ---: | ---: |
| methane → ethane | 1.2265805 | 1.1125909 | -0.113990 / -0.027244 |
| methane → methanol | -27.6156007 | -27.5822473 | +0.033353 / +0.007972 |
| methane → ethanol | -24.7717990 | -24.9877845 | -0.215985 / -0.051622 |
| ethane → methanol | -28.8421812 | -28.6948382 | +0.147343 / +0.035216 |
| ethane → ethanol | -25.9983795 | -26.1003754 | -0.101996 / -0.024378 |
| methanol → ethanol | 2.8438017 | 2.5944628 | -0.249339 / -0.059593 |

**Partition dependence.** Each maximum is over six contrasts. Both filters preserved methanol < ethanol < methane < ethane in all four partitions. No contrast changed sign. Error magnitude varied nonmonotonically.

| Files per state | Extra pre-cutoff rows per state | Max absolute ΔΔG shift, `-b` only, kJ/mol / kcal/mol | Max with explicit end, kJ/mol / kcal/mol |
| --- | ---: | ---: | ---: |
| 1 | 1 | 0.457077 / 0.109244 | 0.251442 / 0.060096 |
| 5 | 3 | 0.439857 / 0.105128 | 0.279379 / 0.066773 |
| 10 | 5 | 0.249339 / 0.059593 | 0.224808 / 0.053730 |
| 20 | 10 | 0.264616 / 0.063245 | 0.262217 / 0.062671 |

An independent SciPy Brent solve matched every pretrimmed total within 6.2 × 10⁻⁸ kJ/mol. Retaining the final sub-threshold observation in each file containing early data reproduced the explicit-end results. The `-b`-only results additionally matched omission of the final 99.5 ps row. The largest reconstruction error across 32 totals was 5.3 × 10⁻⁸ kJ/mol. Row inclusion is inferred from numerical agreement. Pretrimming by timestamp avoids both effects.

### NC-368 · Direction reversal at low overlap

We screened all 152 within-solute state pairs. Thirty-five had strictly positive work in both directions on [50, 100) ps. We report all five for which both maxima were below 10,000 kJ/mol, a post hoc bound to exclude extreme insertion energies. One separate DPDP control uses conformations selected by distance. The tests diagnose the solver under poor overlap. Mean forward Fermi weights at the five solvent roots ranged from 1.46 × 10⁻¹⁵ to 0.0141. These low overlaps make the physical free-energy estimates unreliable.

For equal counts we solved Σ σ((x − Fᵢ)/RT) = Σ σ((−x − Rᵢ)/RT), with σ the logistic function, F and R the opposing work samples, and T = 300 K. We then exchanged the work arrays and reran both solvers. The independent roots reversed within 2.5 × 10⁻¹⁴ kJ/mol. Each forward GROMACS value had the wrong sign and coincided with the smallest pooled work to the printed precision. The five solvent reverse estimates agreed with their independent roots to within 1.1 × 10⁻⁸ kcal/mol.

**Reversal results.** State IDs are zero-based. The first five numeric columns are kJ/mol. Closure is the absolute sum of forward and reverse estimates. Errors are absolute kcal/mol.

| Pair | Root F | Root R | GROMACS F | GROMACS R | Closure | Error F / R |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ethane 1→6 | -76.2001832 | 76.2001832 | 1.3674133 | 76.2001832 | 77.5675965 | 18.539100 / 0.000000 |
| methanol 5→8 | -4.5956615 | 4.5956615 | 1.7733960 | 4.5956615 | 6.3690575 | 1.522241 / 0.000000 |
| methanol 5→9 | -11.6801660 | 11.6801660 | 3.8424072 | 11.6801660 | 15.5225732 | 3.709984 / 0.000000 |
| ethanol 5→9 | -21.3830340 | 21.3830340 | 0.9537802 | 21.3830340 | 22.3368142 | 5.338627 / 0.000000 |
| ethanol 5→10 | -45.6647007 | 45.6647007 | 4.4226570 | 45.6647007 | 50.0873577 | 11.971166 / 0.000000 |
| DPDP restraint | -0.3783611 | 0.3783611 | 7.2550155 | 7.2550155 | 14.5100310 | 1.824421 / 1.643560 |

For DPDP we sorted 100 frames by Cα distance r between zero-based atoms 63 and 102, taking the lowest and highest 30. The forward harmonic work was 500[(r − 0.705)² − (r − 0.585)²] kJ/mol for r in nm. Reverse work used the opposite sign on the high-distance set. These are selected conformations, separate from the five directly sampled solvent comparisons. Closure here tests algebraic reversibility on identical data.

## 2B · Populations and flexibility in explicit water

### NC-380 · Specifying the representative structure

We used [single linkage with `gmx cluster -dista`](https://manual.gromacs.org/current/onlinehelp/gmx-cluster.html) on atom-wrapped trajectories. Both arms selected Cα for analysis. Only `-cl` output changed from Cα to all protein atoms, including hydrogens. Trp-cage contributed 151 frames at 0–300 ps and Ala₅ contributed 200 at 0–398 ps. The arrows show Cα output → all-protein output. Representative distances are proper-rotation Cα RMSDs.

| System | Cutoff (nm) | Clusters | Largest share (%) | Change (pp) | Top-cluster medoids (ps) | Top-cluster RMSD (Å) | Label 1 RMSD (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1L2Y | 0.07 | 1 → 11 | 100.00 → 17.88 | -82.12 | 264 → 110 | 0.6075 | 0.8824 |
| 1L2Y | 0.10 | 1 → 1 | 100.00 → 100.00 | +0.00 | 264 → 92 | 0.6603 | 0.6603 |
| 1L2Y | 0.12 | 1 → 1 | 100.00 → 100.00 | +0.00 | 264 → 92 | 0.6603 | 0.6603 |
| 1L2Y | 0.15 | 1 → 1 | 100.00 → 100.00 | +0.00 | 264 → 92 | 0.6603 | 0.6603 |
| Ala5 | 0.07 | 1 → 1 | 100.00 → 100.00 | +0.00 | 250 → 160 | 0.7153 | 0.7153 |
| Ala5 | 0.10 | 1 → 1 | 100.00 → 100.00 | +0.00 | 250 → 160 | 0.7153 | 0.7153 |
| Ala5 | 0.12 | 1 → 1 | 100.00 → 100.00 | +0.00 | 250 → 160 | 0.7153 | 0.7153 |
| Ala5 | 0.15 | 1 → 1 | 100.00 → 100.00 | +0.00 | 250 → 160 | 0.7153 | 0.7153 |

Label 1 and the largest cluster differed for Trp-cage at 0.07 nm. All-protein output gave label 1 a single frame at 0 ps (0.66%), while label 6 contained 27 frames with a 110 ps medoid. The Cα control selected 264 ps. Independent connected components from the RMS differences of unique interatomic distances reproduced all 16 partitions using the respective output atom sets. Mean pairwise distance RMSD changed from 0.07257 to 0.12112 nm for Trp-cage and 0.04602 to 0.09663 nm for Ala₅.

### NC-375 · The fitted reference image

We translated the first-frame Cα centroid to the x face, rounded coordinates and box lengths to 0.001 nm and used the same wrapped trajectory for both `gmx rmsf -res` runs. Only the TPR reference changed between a whole and atom-wrapped representation. Cα Kabsch fits of reconstructed frames to each target matched the printed RMSFs within 0.00005 nm. Percentage change is 100 × (wrapped / whole − 1).

| System | Mean RMSF (nm) | Mean shift | Residue range | Spearman ρ | Top 5 overlap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1L2Y | 0.068435 → 0.071205 | +4.05% | PRO19 -5.82% to LEU7 +15.70% | 0.9891 | 5/5 |
| Ala5 | 0.095800 → 0.086940 | -9.25% | ALA3 -41.11% to ALA1 +55.74% | -0.6000 | 5/5 |

Trp-cage retained Ser20, Asn1, Gly15, Pro17 and Ser14 in its top five. Gly15 overtook Asn1. Ala₅ changed its leader from Ala3 to Ala1. Its top-five overlap is guaranteed by chain length. All 25 residue measurements are in the [GROMACS table](../ds_gmx_bar_cluster_rmsf.csv).

## 2C · Screening protein interfaces

### NC-387 · Pair enumeration in MDTraj

The [MDTraj implementation](https://mdtraj.readthedocs.io/en/latest/_modules/mdtraj/geometry/contact.html) restricts `contacts='all'` to same-chain candidates. On the ten structures it returned 10,146 intrachain hits and **zero interchain candidates**. Explicit enumeration found 817 residue contacts among 447,143 cross-chain pairs. Of these, 563 contacts joined the specified partners. An independent heavy-atom KD-tree reproduced the complete pair sets.

Interface recall was **0/817 (0.0%)** across all chains and **0/563 (0.0%)** for designated partners. A screen calling a structure bound when at least one specified partner contact is present would therefore switch from 10/10 positive to 0/10. The classification rule belongs to the screen. MDTraj supplies distances and pair indices. No negative cohort was evaluated.

We used downloaded PDB coordinates, ATOM records with blank or A alternate locations, author chain IDs and no lattice images. Contacts require a closest heavy-atom distance strictly below 0.45 nm. The all-chain count includes other interfaces and repeated complexes in the deposited coordinates. The partner column narrows that denominator. The [cohort CSV](../ds_mdtraj_10complexes_interface.csv) records the full SHA-256 of every original file.

| PDB | Partners | All interchain | Partner contacts | Default interchain | SHA-256 prefix |
| --- | ---: | ---: | ---: | ---: | ---: |
| [1ACB](https://www.rcsb.org/structure/1ACB) | E/I | 52 | 52 | 0 | `d753d0b47ecf` |
| [1VFB](https://www.rcsb.org/structure/1VFB) | AB/C | 86 | 39 | 0 | `e95e6f68eb94` |
| [2PTC](https://www.rcsb.org/structure/2PTC) | E/I | 53 | 53 | 0 | `0b3880b05cfb` |
| [4HHB](https://www.rcsb.org/structure/4HHB) | AB/CD | 164 | 66 | 0 | `abf382e0fd84` |
| [1A22](https://www.rcsb.org/structure/1A22) | A/B | 75 | 75 | 0 | `2badf46c7244` |
| [1BRS](https://www.rcsb.org/structure/1BRS) | A/D | 152 | 43 | 0 | `0076aae54252` |
| [1CGI](https://www.rcsb.org/structure/1CGI) | E/I | 72 | 72 | 0 | `c3299f16d91f` |
| [1PPF](https://www.rcsb.org/structure/1PPF) | E/I | 46 | 46 | 0 | `944310bd32be` |
| [1STF](https://www.rcsb.org/structure/1STF) | E/I | 55 | 55 | 0 | `81feb80eb5b1` |
| [2SIC](https://www.rcsb.org/structure/2SIC) | E/I | 62 | 62 | 0 | `c7ad72ffaebd` |

The ten-complex cohort uses 1STF and 2SIC as additional multi-chain examples. A separate ligand check on [1BJU](https://www.rcsb.org/structure/1BJU) used GP6, chain A residue 910. Explicit pairing with 223 protein residues yielded 17 contacts, independently confirmed. The default list included zero ligand candidates. This case has a different selection criterion because the ligand lacks a protein Cα.

### NC-376 · Native-contact assignment across a periodic face

[`nativecontacts`](https://amberhub.chpc.utah.edu/nativecontacts/) used the identical first frame through `first` or a loaded `reference`. We compared heavy-atom contacts within 4.5 Å, with imaging enabled. For TZ2 we split Ser1 and Trp11 across the x face. For DPDP and 2PTC we selected the nonlocal or interchain pair with the most heavy-atom contacts among those that could be fully separated by an axis-aligned face through the midpoint of the two heavy-atom centroids. This deliberately targets boundary contacts. Residues below use one-based topology order. An occurrence means one native atom pair present in one frame.

| System and selection | Frames | First frame, first → reference | Occurrences, first → reference | Reference recall |
| --- | ---: | ---: | ---: | ---: |
| TZ2 1 SER / 11 TRP | 10 | 18 → 0 | 168 → 0 | 0.000% |
| DPDP 12 THR / 19 ILE | 100 | 17 → 0 | 1362 → 0 | 0.000% |
| 2PTC 22 TYR / 242 ILE | 51 | 16 → 0 | 692 → 0 | 0.000% |
| 2PTC full E/I | 51 | 312 → 267 | 11856 → 10174 | 85.813% |

The three targeted pairs lost all 2,222 occurrences. The complete 2PTC interface lost 1,682 of 11,856. Independent minimum-image enumeration matched `first` frame by frame. The two modes agreed for every whole-coordinate control, recovering 100% of native occurrences. The sum of native and nonnative contacts was conserved under the switch.

### NC-377 · Mixed hydrogen-bond masks

We enumerated each bonded donor–hydrogen pair against hydroxyl acceptors with minimum-image geometry, donor–acceptor distance below 3.0 Å and D–H–A angle above 135°. Nitrogen donors were `N,NZ,NE2`. Hydroxyl donors and acceptors were `OG,OG1,OH`. The mixed run used their donor union with `image`. The table reports all solute sites. Frame occupancy counts frames with at least one qualifying event.

| System | Independent events | Split masks, wrapped | Mixed, wrapped | Event loss vs independent | Occupied frames, independent → mixed | Frames with count error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| TZ2 | 0 | 0 | 0 | undefined | 0 → 0 of 10 | 0 |
| DPDP | 47 | 45 | 2 | 95.7447% | 41 → 2 of 100 | 39 |
| 2PTC | 250 | 248 | 43 | 82.8000% | 51 → 39 of 51 | 51 |

The mixed count equalled the hydroxyl-only count in every frame. On whole coordinates, split masks recovered all 47 DPDP and 250 2PTC events. Wrapped split masks missed two nitrogen events in each system. Against those same-image split controls, mixing lost 95.5556% and 82.6613%, respectively. TZ2 had no eligible events for these masks. [Native-contact and hydrogen-bond tables](../ds_cpptraj_contacts_hbonds.csv) preserve both controls.

## 2D · Topology conversion and trajectory integrity

Each Ala₃ pair started from identical positions and velocities. We used OpenMM LangevinMiddle at 300 K, 1 ps⁻¹ friction and 1 fs steps, with 10 ps planned per arm. Isolated peptide runs used the Reference platform and seeds 369, 370 and 371. Periodic water runs used the CPU platform and seed 369. Velocity seeds were the corresponding integrator seeds plus 500. We projected common starting states on the clean constraints. Solvated pairs also shared a clean-system minimization of up to 200 iterations.

A failure flag marks an original covalent distance above 3.0 Å. Affected atoms are the distinct endpoints of those edges. We also counted atoms displaced by more than 3.0 Å after a heavy-atom fit. Distances in evolving trajectories use continuous coordinates. In these fixed-topology simulations a threshold crossing indicates geometric disintegration. It cannot establish a chemical reaction.

**Explicit water.** The table gives the last finite time, peak observed kinetic temperature, maximum observed N–H length, and last-frame structural metrics. RMSD is the heavy-atom deviation from the common start. Energies and temperatures refer to the complete system.

| Tool | Topology | Last ps | Peak K | N–H (Å) | Edges >3 Å | Affected atoms | RMSD (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ParmEd | intact | 10.000 | 319.2 | 1.108 | 0/32 | 0/33 | 0.353 |
| ParmEd | dropped | 0.005 | 76452.2 | 48.602 | 3/32 | 4/33 | 0.764 |
| OpenFE | merged | 10.000 | 323.3 | 1.090 | 0/32 | 0/33 | 1.043 |
| OpenFE | separate | 10.000 | 405.3 | 12.453 | 22/32 | 27/33 | 8.562 |

### NC-369 · ParmEd constraints and exclusions

We replaced the three N-terminal N–H stretches in the GROMACS input with function-1 constraints of 0.101 nm. ParmEd 4.3.1 produced zero peptide constraints and 154 nonbonded exceptions. It warned about nine atypical pair records. The control preserved the original exclusion graph, zeroed the three stretch constants and imposed the constraints, giving 163 exceptions. OpenMM’s GROMACS reader independently reproduced the control energy to within 10⁻⁸ kJ/mol on the isolated input.

On the unprojected isolated coordinates the potential rose from 5.298329 to 23,645.741035 kJ/mol, a **+23,640.442706 kJ/mol** jump. After projection the paired jump was +23,694.893770 kJ/mol. All three isolated trials crossed 3 Å after one step, reaching 10.517–10.519 Å for a terminal N–H and 3.203 × 10⁶ K. Controls held terminal N–H at 1.010 Å. The trajectories with dropped constraints produced extreme finite numbers thereafter. Their later magnitudes are numerical failure diagnostics with no physical interpretation.

In 686 SPC/E waters the initial CPU potential difference was **+23,634.046295 kJ/mol**. A terminal N–H reached 10.580 Å at 1 fs. Its maximum reached 48.602 Å by 5 fs, when the paired heavy-atom RMSD was 0.763 Å. OpenMM reported a NaN coordinate at 6 fs. The affected arm has no 10 ps endpoint.

### NC-370 · OpenFE force collection at λ = 0

We mapped all 33 peptide atoms as core in the upstream [HybridTopologyFactory](https://github.com/OpenFreeEnergy/openfe/blob/d0741e03a97fa49d55bf2d52a3b86a09d507850a/src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py), with water mapped as environment. A restraint joined zero-based Cα indices 4 and 24, with 1,000 kJ mol⁻¹ nm⁻² stiffness and endpoint targets 0.60 and 0.65 nm. All lambda parameters were zero. Appending a separate `HarmonicBondForce` left only the restraint. Merging it into the existing force retained all 32 covalent stretches plus the restraint. The isolated energy changed from 50.761540 to 32.673344 kJ/mol (−18.088196). The paired change in minimized water was −5.910977 kJ/mol. The merged endpoint agreed with the original system within 10⁻⁹ kJ/mol.

**Separate force.** Maxima are original covalent lengths. The last two columns are heavy-atom RMSD from the start and against the matched clean endpoint. All lengths are Å.

| Environment | Seed | First >3 Å (fs) | Max C–N | Max C–C | Max N–H | Start RMSD | Paired RMSD |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Isolated | 369 | 40 | 39.4448 | 50.1026 | 131.6569 | 41.3281 | 41.6382 |
| Isolated | 370 | 35 | 19.7615 | 76.3309 | 113.9709 | 40.4061 | 41.8542 |
| Isolated | 371 | 37 | 54.8004 | 58.1272 | 210.7614 | 54.8407 | 55.4788 |
| 466 TIP3P | 369 | 45 | 6.3926 | 14.8891 | 12.4532 | 8.5624 | 8.8990 |

All 33 atoms were incident to an over-threshold bond at the end of each isolated separate-force run. For isolated seed 369 the largest extensions above starting length were 38.106, 48.560 and 130.614 Å for C–N, C–C and N–H. In water, 27 atoms were incident to an over-threshold bond and 32 had moved more than 3 Å after alignment. Both solvated controls and all six isolated controls stayed below the covalent threshold at every observation.

The [trajectory CSV](../ds_parmed_openfe_md_divergence.csv) gives 16 arm-level records. Isolated extrema use every step. Solvent checks use every step through 100 fs and every 10 fs thereafter. Kinetic temperature is 2K divided by R(3N − number of constraints), without centre-of-mass removal. Solvent trajectories stop on a nonfinite state, temperature above 100,000 K or a covalent length above 100 Å. The ParmEd arm reached the nonfinite-state criterion first.

## Reproducibility and interpretation

- **Engines.** GROMACS 2026.4 mixed precision ran with nonbonded, PME, bonded and update work assigned to CPUs and GPU visibility disabled. OpenMM reported 8.4.0.dev-4768436. We used MDTraj 1.11.2, cpptraj V6.24.0, ParmEd 4.3.1, Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. The OpenFE test imported the pinned factory module directly with the upstream [OpenMMTools constant](https://github.com/choderalab/openmmtools/blob/f6fe77ad09a1122ffe87e29e5b76a4c2761b5be2/openmmtools/constants.py). Its scope ends at the hybrid system and endpoint dynamics.
- **Hydration model.** These are model hydration legs for neutral united-atom solutes, without a binding leg, long-range tail correction or experimental calibration. Each 2.30 nm cube used a 0.95 nm cutoff, reaction field with dielectric 78.3, velocity rescaling at 300 K, 2 fs integration and soft-core α = 0.5. Alcohol charges were removed in quarter steps, followed by the shared van der Waals schedule 0, 0.2, 0.4, 0.55, 0.70, 0.85 and 1. Short, correlated samples limit physical interpretation. The extra digits document numerical agreement.
- **Explicit-water proteins.** We used [1L2Y](https://www.rcsb.org/structure/1L2Y) model 1, LEaP-built Ala₅ and the [2PTC](https://www.rcsb.org/structure/2PTC) E/I dimer, retyped with Amber99SB-ILDN. The boxes contained 2,520, 1,711 and 18,529 TIP3P waters and 1, 0 and 14 chloride ions, respectively. Steepest descent preceded 300, 400 and 10 ps of 300 K NVT dynamics with 2 fs integration, hydrogen-bond constraints, velocity rescaling and PME. The dimer supplied 51 frames at 0.2 ps spacing, including initial relaxation. We stripped solvent for cpptraj, retained the periodic cells for 2PTC and TZ2 and assigned DPDP a 60 Å cube.
- **Paired inputs.** [cpptraj test data](https://github.com/Amber-MD/cpptraj/tree/8879402e8c48e97bd2ceff9d156b277284622d34/test) supplied TZ2 and DPDP. [ParmEd fixtures](https://github.com/ParmEd/ParmEd/tree/ea32b47be30766c692d3079ee461cd0e7ad04374/test/files) supplied `ala3.solv.gro` and `ala3.solv.top` for NC-369 and `ala_ala_ala.pdb` for NC-370. The latter used Amber14 and a 2.5 nm periodic cube for the solvent comparison. Both solvated OpenMM tests used a 0.9 nm periodic cutoff and dielectric 78.3.
- **Data.** The [structured results](../ds_md_fep_summary.json) retain source URLs and SHA-256 digests, site parameters, schedules, seeds, work arrays, cluster assignments, RMSF profiles, contact identities, frame counts, bond-length maxima and sampled trajectory diagnostics. The four CSV files linked above contain the paired tables. No existing environment or source repository was edited. No study data were posted externally.

**Cleanup verified.** The dedicated temporary working directory on a dedicated Linux x86-64 CPU workstation was deleted in full. A fresh SSH connection verified that neither a directory entry nor a symbolic link remained at 07:31:30 UTC on 31 December 2026. All five local data files matched their remote SHA-256 digests before deletion.
