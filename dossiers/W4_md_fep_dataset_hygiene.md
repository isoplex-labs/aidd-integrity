# W4 · Molecular identity, simulation settings and trajectory analysis

**Internal evidence dossier for the NCS study. Embargoed pending release.** [Results and replay instructions](../evidence/codex_w4/README.md) · [Public-data reproducer](../upstream_disclosures/MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py)

In CycPeptMPDB-4D, **100 of 5,160 records (1.938%)** pair a 2-naphthylalanine graph in the CSV with a 1-naphthylalanine graph in both solvent ensembles. All 100 pass heavy-atom count and molecular formula checks. An additional three peptides have extra hydrogen atoms in the coordinates. This audit identifies conflicting representations. It cannot determine which isomer was assayed or establish publication priority.

## 1 · CycPeptMPDB-4D

### Scope and provenance

We audited [Zenodo record 21274695](https://zenodo.org/records/21274695) against its own CSV. Both MD5 digests matched the published files. The [full report](../evidence/codex_w4/w4_cycpeptmpdb4d_full_errata.json) also records SHA-256 hashes. The release notes describe earlier D/L repairs involving BHF and TNH. The difference reported here changes the attachment position on a fused aromatic ring.

The archive contains 30,967 regular members. Reading every member through `zipfile` checked CRCs. The embedded and standalone CSVs are byte-identical. Each of 5,160 distinct IDs links to two 100-model trajectories, two representatives and two nonempty cluster logs. All 10,320 representatives match their declared trajectory model exactly at deposited precision. The **1,032,000 trajectory frames** are the primary observations. The additional 10,320 representative models repeat coordinates. Six separate chloroform trajectories contribute another 606 models, with no corresponding CSV join key. Their geometry is reported separately.

### What differed

| CSV source | IDs | Heavy graph differs | H count differs | PAMPA at −10 | Rows in discordant duplicate groups |
|---|---:|---:|---:|---:|---:|
| 2015_Wang | 62 | 0 | 3 | 8 | 2 |
| 2016_Furukawa | 688 | 100 | 0 | 8 | 36 |
| 2018_Naylor | 54 | 0 | 0 | 0 | 2 |
| 2020_Townsend | 2,960 | 0 | 0 | 199 | 0 |
| 2021_Kelly | 1,396 | 0 | 0 | 0 | 0 |
| **Total** | **5,160** | **100** | **3** | **215** | **40** |

The two structural categories are disjoint. Label flags can overlap them. All 100 graph differences occur in the [2016 Furukawa series](https://doi.org/10.1021/acs.jmedchem.6b01246), affecting 14.535% of its 688 entries. In both solvents, each of the 100 has the same discrepancy in all 100 trajectory models and in its representative. [Every flagged ID, original SMILES and tested alternative](../evidence/codex_w4/w4_cycpeptmpdb4d_mismatches.csv) is available alongside the [5,160-row denominator](../evidence/codex_w4/w4_cycpeptmpdb4d_entries.csv).

The exact 100-ID set can also be reconstructed as `1160 + 40k + j` for integers `k = 0,…,9` and `j ∈ {0,3,6,7,8,9,10,11,12,13}`. We verified set equality against the flagged rows. The formula is a compact index derived after the audit.

| Public ID | CSV formula | Both PDB formulas | Discriminating observation |
|---|---|---|---|
| 1160 | C40H58N6O7 | C40H58N6O7 | Nearest naphthalene fusion atom is two ring edges from the CSV attachment, one from the PDB attachment. |
| 1533 | C53H69N9O7 | C53H69N9O7 | Replacing only the 2-Nal attachment with 1-Nal reconciles the whole graph. |
| 1076, 1077 | C44H54N8O7 | C44H55N8O7 | One extra H on the Lys side-chain nitrogen at residue 2. |
| 1093 | C40H65N17O6 | C40H69N17O6 | One extra H on each of three Arg side chains and one on Lys. |

The last three are consistent with a protonation-state difference relative to a neutral SMILES. Formal charge is absent from the PDB records. The evidence does not justify assigning a measured net charge, changing an assay value or relabelling the 100 peptides without checking original chemical records.

### How the structures were checked

1. Parse fixed PDB fields, test identical atom identities and order across every model, and recover blank elements from the archive's organic atom names. This fallback was needed in 7,548 of the 20,640 linked PDB files. The rule agrees with all populated element fields. Every CSV heavy-atom count matches both solvents.
2. Infer a persistent graph separately for water and hexane. Require a strict majority of models below 1.90 Å for heavy pairs, 2.00 Å for pairs involving Cl or ancillary S, and 1.25 Å for X–H. Each H must have one partner. Recheck each heavy adjacency in every model. There were zero frame disagreements. The narrowest margins to the heavy-pair thresholds were 0.128 Å on the bonded side and 0.111 Å on the nonbonded side.
3. Compare elements and edges without assigning PDB bond order or charge. Match all vertices with equal edge counts and enumerate graph automorphisms. Only on a failed match, test the single substitution `Cc2ccc3ccccc3c2` → `Cc2cccc3ccccc23`. All 100 matched this alternate graph. The SMILES in the mismatch table are hypotheses for testing.
4. As a second check, run RDKit `DetermineConnectivity` on the representative XYZ coordinates without a bond template. All 10,320 indexed heavy-edge sets agree with the persistent graphs. For the 10,314 formula-matched representatives, assign bond orders under charge zero and compare canonical isomeric SMILES. **10,114 match the CSV and 200 match the 1-Nal alternative**. The six hydrogen-count exceptions received an adjacency check only in this second method.
5. Test signed tetrahedral volumes in RDKit neighbor order. Cross-check each representative with `AssignStereochemistryFrom3D`. Across the 5,060 isomorphic records, 34,825 specified centers yielded 7,034,650 center-model checks with no inversion. The 100 alternate graphs contributed 400 centers and another 80,800 checks with no inversion, conditional on the alternate graph. No mapping choice changed the verdict. No E/Z bond was specified in the CSV. E/Z disagreement is therefore **not estimable**. RDKit marked three possible unspecified double bonds on ID 1093.
6. Screen every atom pair for distances below 0.8 Å and every inferred covalent edge for distances above 2.0 Å. The minimum pair distance was 0.9463 Å, the longest bond 1.8724 Å and the longest ring bond 1.7183 Å. There were no threshold violations, including 36,923,176 ring-edge checks. This screen tests deposited geometry and does not validate the undistributed simulation topology or force parameters.

### Label consequences

The [dataset paper](https://doi.org/10.1038/s41597-026-07984-9) selected five PAMPA studies. The distributed table has one nonmissing PAMPA column and no Caco-2, MDCK or RRCK columns. There is no observed cross-assay mixing in this release. Within-PAMPA conditions may still differ.

Exactly **215/5,160 (4.1667%)** values are literal `-10.0`. The [parent database](https://doi.org/10.1021/acs.jcim.2c01573) uses this floor for measurements unavailable because of detection limits or similar circumstances. The per-record limits are absent here. Preserve a floor indicator and report a sensitivity analysis before treating those values as exact observations.

Both literal and canonical isomeric SMILES give 5,140 unique structures. All 20 repeated pairs have unequal labels. Their absolute differences span 0.01–0.74 log units. Four span at least 0.50. At an illustrative threshold of PAMPA ≥ −6, three pairs change class across measurements, IDs 1056/2328, 1277/1583 and 1418/1581. Keep each repeated structure in one data split and retain its measurement provenance. Disagreement alone does not establish a transcription error.

## 2 · OpenMM 8.4 precision on 1UBQ

[Measured energies](../evidence/codex_w4/w4_openmm_nve_trace.csv) · [All three starting states](../evidence/codex_w4/w4_1ubq_matched_starts.csv) · [Timings, parameters and fitted results](../evidence/codex_w4/w4_md_precision_pbc_pme.json)

The [ubiquitin structure](https://www.rcsb.org/structure/1UBQ) was prepared with Amber ff14SB, 5,337 explicit TIP3P waters, a cubic 5.6754 nm cell and no hydrogen mass repartitioning. The system had 17,242 particles, rigid water, constraints on bonds to H, a 1.0 nm cutoff and PME with a 48³ mesh for all nine runs. The fresh run has a different system construction from the imported Tier-1 benchmark below. Absolute rates should only be compared within a panel.

After minimization, three independently seeded 20 ps mixed-precision NVT runs at 300 K provided matched starts. For each replicate the three precision modes received identical position and velocity arrays, verified by SHA-256. Single precision rounded those inputs on storage by up to 2.38e-7 nm for coordinates. A 500-step warmup was discarded and the state restored before timing. Production used a 1 fs Verlet step, constraint tolerance 10⁻⁶, deterministic CUDA forces, fixed volume and no thermostat, barostat or center-of-mass removal. Mode order rotated between replicates.

| Precision | Signed slopes by replicate (kJ/mol/ns) | Median absolute slope | RMS about mean (kJ/mol) | Detrended RMS (kJ/mol) | ns/day |
|---|---|---:|---:|---:|---:|
| single | +2179.63, +2148.67, +2092.10 | 2148.67 | 31.288 | 3.642 | 606.94 |
| mixed | +4.78, +26.32, +17.01 | 17.01 | 3.727 | 3.727 | 536.49 |
| double | −28.07, +48.30, −11.98 | 28.07 | 3.788 | 3.775 | 33.01 |

Each 50 ps run provides 501 observations inclusive of time zero. We fit total energy against time in ns by ordinary least squares. Slopes retain their signs. RMS values and throughput are medians across three runs. Each throughput includes synchronous energy queries every 100 steps and excludes compilation, warmup and file writes. Hardware was NVIDIA RTX PRO 5000 72GB Blackwell, with OpenMM 8.4.0.post2.

Mixed precision retained **88.4%** of single-precision throughput and ran **16.25×** as fast as double precision. The median absolute single-precision drift was **126.3×** the mixed-precision value. Removing the linear trend reduced the single-precision RMS from 31.29 to 3.64 kJ/mol. Both mixed and double precision had an RMS near 3.8 kJ/mol before detrending. The short trajectories support a configuration-specific comparison. They cannot establish long-time equivalence or a general speed guarantee.

## 3 · 3HTB periodic images and the single-contact control

[Coordinate subset](../evidence/codex_w4/w4_3htb_frames.json) · [Per-frame distances, ligand RMSD and energies](../evidence/codex_w4/w4_3htb_pbc_trace.csv) · [OpenMM experiment](../upstream_disclosures/MRE-W4_openmm.py)

We retained the ten JZ4 heavy atoms from [3HTB](https://www.rcsb.org/structure/3HTB), reconstructed the unresolved terminal Leu164, removed other heterogens and used GAFF 2.2.20 with AM1-BCC for 2-propylphenol. The ff14SB system contained 10,475 TIP3P waters and six chloride ions, 34,086 particles in all. We recorded 51 frames from an unrestrained 25 ps Langevin NVT trajectory at 300 K with a 1 fs step. This is a measurement stress test and does not estimate ligand residence time.

**Image choice.** We replayed the same physical coordinates at a fixed cell origin selected after the simulation. One face bisects the range swept by the ligand center on the axis of greatest receptor–ligand center separation. OpenMM wrapped whole molecules with `enforcePeriodicBox=True`. This produced 11 relative image transitions in a 70.933 Å cell. The origin choice deliberately exposes wrapping. It does not impose an unbinding motion.

For the raw measure, we fit the 163 observed protein Cα atoms to the crystal reference and applied that transform to JZ4 without any ligand fit. For the corrected measure, we first moved the whole ligand to the image nearest the pocket centroid. Between 10.0 and 10.5 ps, the raw RMSD jumped from 0.800 to 70.760 Å while the imaged RMSD changed from 0.800 to 0.638 Å. The peak occurred at time zero, where the raw ligand RMSD reached **70.762 Å**, compared with **0.282 Å** for that same imaged frame. Across 51 frames, 11 raw values exceeded 40 Å and 51 imaged values were below 2 Å. The imaged median and maximum were 0.633 and 1.302 Å. The maximum difference from the original continuous-coordinate RMSD was 2.26e-8 Å.

**Occupancy.** We fixed the pocket to the 14 protein residues within 4.5 Å of a native ligand heavy atom before analysis. We computed minimum-image heavy-atom distances per residue. MDTraj `compute_distances(periodic=True)` agreed within 6.22e-6 Å. That option applies to pair distances. RMSD requires explicit imaging followed by receptor alignment. The second half starts at zero-based frame 25 and includes 26 frames. A residue counts when its occupancy is at least 50%. At least two such residues are required by the [study contract](../src/aidd_integrity/contracts/md_audit_contract.py).

| Coordinates | Second-half frames | Union-min occupancy | Residues ≥50% | Core gate |
|---|---:|---:|---:|---|
| MD, raw | 26 | 80.8% | 13 | Pass |
| MD, periodic | 26 | 100.0% | 14 | Pass |
| Translated control, periodic | 1 | 100% | 1 | Fail |

At time zero, raw coordinates registered zero contacts, whereas the periodic calculation recovered all 14. An un-imaged starting gate would have rejected the native complex.

The separate negative control pairs the native crystal geometry with a single frame in which we translated JZ4 by 17.0 Å. Only Tyr88 remained within the cutoff, at 3.680 Å. The next closest residue was Arg96 at 5.102 Å. The union test counted that one contact, while both the two-residue starting gate and the second-half gate rejected the displaced geometry. This one-frame denominator demonstrates a logical counterexample. The displaced frame is excluded from the MD statistics and provides no estimate of false-positive prevalence.

## 4 · GROMACS throughput under observed PME settings

The [worker records](../evidence/tier1_public/md_workers.csv), [launch summaries](../evidence/tier1_public/summary.csv) and [paired observations](../evidence/tier1_public/paired.csv) passed their supplied SHA-256 checks. The [recomputed table](../evidence/codex_w4/w4_gromacs_pme.csv) separates worker trajectories from aggregate launches. The study identifies the engine as GROMACS 2026.4 and the concurrent configuration as MPS. A separate version check confirmed the installed binary. The imported GROMACS rows do not themselves encode a version.

| 1UBQ configuration | Launches | Workers total | Median ns/day | IQR ns/day | Wh/ns |
|---|---:|---:|---:|---:|---:|
| Auto PME, one worker | 5 | 5 | 896.53 | 10.21 | 6.301 |
| Auto PME, four workers | 5 | 20 | 1,244.59 | 233.45 | 6.512 |
| Fixed PME, four workers | 5 | 20 | 1,490.77 | 4.25 | 5.560 |

All 50 automatic trajectories across concurrency levels began at 72³ and 1.000 nm. Twenty-five retained those settings at the endpoint. The others ended at 64³ / 1.064 nm (12), 60³ / 1.135 nm (7) or 52³ / 1.310 nm (6). These are four observed pairs. Every four-worker automatic launch ended with multiple pairs. All five four-worker fixed launches retained one pair. The [GROMACS manual](https://manual.gromacs.org/current/user-guide/mdrun-performance.html) documents Coulomb cutoff and mesh adjustment for load balancing. Endpoint heterogeneity limits reproducibility of settings. It does not by itself demonstrate biased energies or a force-field failure.

**The denominator matters.** Both recorded endpoints show 72³ / 1.0 nm for 50 fixed GROMACS workers and 30 more with CUDA graphs, giving 80/80. The other 30 fixed records are OpenMM with mesh side 72 and no reported cutoff. The combined end mesh is 72 in 110/110. A joint mesh and cutoff claim for all 110 is unsupported. The headline fixed four-worker throughput belongs to the 20-worker, five-launch subset without CUDA graphs.

Across five matched launches, the median throughput ratio is **1.66057×** against a single automatic worker and **1.20005×** against four automatic workers. Divide each reported Wh value by the corresponding simulated volume, 0.2 ns per worker per launch. Relative Wh/ns changes are **−11.7646%** and **−14.6222%**, respectively. The latter comparison holds concurrency fixed. These energy changes are ratios of summarized measurements. They do not estimate paired energy uncertainty.

## 5 · OpenFE validation and charge bookkeeping

The [source checkout](https://github.com/OpenFreeEnergy/openfe/tree/d0741e03a97fa49d55bf2d52a3b86a09d507850a) and [structured audit](../evidence/codex_w4/w4_openfe_audit.json) distinguish direct use of the relative hybrid topology protocol from the RBFE network planner. We constructed solvent legs on CPU and inspected the hybrid systems with `dry=True`. We did not propagate alchemical trajectories or estimate free energies.

### Ten charge-changing pairs

We used the deposited [OpenFE Industry Benchmarks 2024 charge-change networks](https://github.com/OpenFreeEnergy/IndustryBenchmarks2024/tree/28bc504031c6096d9da99bb2668a5969ed1308d4/industry_benchmarks/input_structures/prepared_structures/charge_annihilation_set), derived from [Ross et al.](https://doi.org/10.1038/s42004-023-01019-9). Of 66 edges in 12 series, 24 linked a neutral and a singly charged ligand. Ten series qualified. PTP1B and thrombin had no eligible neutral endpoint. For each eligible series we chose the edge with the largest heavy-atom mapping, breaking ties by signed charge and then ligand names. We retained the public atom map, inverting its direction when needed. The charge-state selection and map ranking precede all protocol tests.

| Series | Neutral → charged fixture | Ligand ΔQ (e) | Mapped heavy atoms |
|---|---|---:|---:|
| CDK2 | 34 → 39charg | −1 | 27 |
| DLK | 18 → 17charg | +1 | 24 |
| EGFR | 21 → 27chargR | +1 | 37 |
| EPHX2 | 33 → 47charg | −1 | 25 |
| IRAK4 S2 | 14 → 17charg | +1 | 32 |
| IRAK4 S3 | 27 → 19charg | +1 | 29 |
| ITK | 17 → 1charg | +1 | 31 |
| JAK1 | 17 → 16charg | +1 | 19 |
| JNK1 | 6a → 19b_charg | −1 | 16 |
| TYK2 | jmc_31 → jmc_32charg | −1 | 26 |

Each SDF atom sequence and indexed bond set matched its GraphML node. Six transformations end with a cationic nitrogen, four with a carboxylate. Values above are B minus A. OpenFE reports A minus B. The primary network control supplied the deposited GraphML partial charges, with atom-wise vectors checked against the SDF formal totals and kept fixed via [the charge-assignment path](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/hybridtop_units.py#L226-L235). With freshly generated AM1-BCC charges, the direct and planner setups reproduced all 20 endpoint charge and water-count results. These tests concern setup on the audited revision. They do not evaluate free energies from the earlier campaign.

| Construction route | Protocol DAGs | Explicit correction | Windows × production | Charge outcome |
|---|---:|---:|---|---|
| Direct settings | 10/10 | Off | 11 × 5 ns | 10 warnings, zero alchemical waters, ΔQ = ±1 e in 10 hybrid systems |
| Manual correction | 10/10 | On | 11 × 5 ns | One alchemical water per hybrid system, both endpoints neutral in all 10 |
| RBFE planner | 10/10 | On | 22 × 20 ns | One alchemical water per hybrid system, both endpoints neutral in all 10 |

[The field default](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/equil_rfe_settings.py#L85) is false. [The validator](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/hybridtop_protocols.py#L544-L553) warns and returns when a nonzero change lacks correction. The [RBFE planner](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/setup/alchemical_network_planner/relative_alchemical_network_planner.py#L321-L333) calls [adaptive settings](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/hybridtop_protocols.py#L188-L201), which enable correction. We verified [the setup branch](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/hybridtop_units.py#L604-L618) by counting selected waters and summing the OpenMM nonbonded charges with all electrostatic offsets at 0 and 1. Check the instantiated protocol and charge budget before production. A field default alone does not predict the planned transformation.

Ten additional software-fixture controls gave the same charge outcomes. These paired benzene, toluene, phenol and benzaldehyde with benzoate or anilinium, plus CDK8 ligands 41 and 30 with ligand 40. The JSON keeps these controls separate from the primary ten deposited edges.

### Stereochemistry and mapping

The [central-atom helper](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/restraint_utils/geometry/utils.py#L157) accepted both the defined CDK8 ligand 30 and its stereo-erased graph, returning zero-based index 9. Strict OpenFF conversion rejected the erased graph at stereocenter 21 with `UndefinedStereochemistryError`. This establishes permissive behavior in that helper only.

A constructed S→R control reflected the hydroxyl and hydrogen across the local carbon plane. Lomap 3.3.0.post1 defaults to `threed=True`. Default Lomap, explicit `threed=False`, 3D Lomap with element changes disabled, and default Kartograf each mapped 29/30 heavy atoms without mapping the complete stereocenter neighborhood. We did not reproduce complete stereo collapse in this control. [Issue 1202](https://github.com/OpenFreeEnergy/openfe/issues/1202) discusses mapping as a possible cause and also records use of `threed=True`.

On the PFKFB3 47→46 pair, the default Lomap and Kartograf mappings passed the [bond check](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/src/openfe/protocols/openmm_rfe/hybridtop_protocols.py#L317-L364). Enabling Kartograf bond breaks mapped 29 heavy atoms and introduced the same broken edge, 16–27, as the upstream negative fixture. OpenFE rejected both. Record the map and test both bond directions before accepting a transformation.

### Version boundary

The [dependency declarations](https://github.com/OpenFreeEnergy/openfe/blob/d0741e0/pyproject.toml#L35-L63) include `openmm!=8.1,!=8.3,>=8,<8.5`, `openmmtools~=0.26.0` and `rdkit<2026.3`. Under PEP 440 the OpenMM specifier admits 8.3.1 even though the adjacent comment says it should be omitted. The tested packages were OpenMM 8.4.0.post2 and OpenMMTools 0.26.1.post1. Against RDKit 2025.9.6 and an isolated override to 2026.9.3, each environment passed the same 16 protocol tests and 289 geometry and mapping tests. All structured probe results agreed apart from dependency metadata.

RDKit 2026.9.3 is outside the declared range. No runtime or ABI failure appeared in these cases. [The associated pin change](https://github.com/OpenFreeEnergy/openfe/pull/2068) does not establish failures for all later versions. We used an explicit pin for the withdrawn openmmforcefields 0.15.1 distribution, whose metadata lacked the GAFF extra, and supplied the dependencies separately. This limits conclusions about clean installation through an unconstrained resolver.

