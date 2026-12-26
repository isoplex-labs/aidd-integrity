# Embargoed until preprint

**Local research materials only.** The embargo covers every minimal reproducible example (MRE), draft patch and supporting output in this directory, including additions made after this index. Keep these materials local until the preprint is public and the study leads authorize coordinated disclosure. Do not open upstream issues or pull requests, push branches, send reports or upload the capsule during the embargo.

The offline capsule checks archived evidence. It does not execute the examples below. Some examples require specific upstream checkouts, licensed model files or accelerator environments. Review the source, version, fixture, expected control and disclosure scope before any future release.

## Local index

| Example | Reproduction scope |
|---|---|
| [Inductor reductions](MRE-01_pytorch_inductor_scatter_xmask.py) | Single-slot scatter, padded lanes and the guarded control |
| [AlphaFold 3 evaluator](MRE-02_alphafold3_chiral_phosphorus_eval.py) | Phosphorus stereochemistry in an inverted control |
| [FairChem UMA](MRE-03_fairchem_uma_charge_spin_parity.py) | Electron parity and missing charge metadata |
| [MACE-OFF23 energy resolution](MRE-04_mace_off23_fp32_mantissa_exhaustion.py) | Solvent load and FP32 spacing |
| [LigandMPNN parsing](MRE-05_ligandmpnn_silent_ligand_drop.py) | Missing ligand context during input parsing |
| [Boltz-2 batch ordering](MRE-W1_boltz2_batch_rng_and_stereo.py) | Fixed-seed single-input and batch outputs, ranked poses and stereo checks |
| [Chai-1 mmCIF](MRE-W1_chai1_mmcif.py) | Ligand extraction and identity checks on exported structures |
| [OpenFold3 and cuEquivariance](MRE-W1_cueq_dbias.py) | Padding controls for attention bias gradients |
| [Chemical identity](MRE-W2_chemical_identity.py) | Chemical file conversions and isomer controls |
| [Panel report](MRE-W2_panel_report.py) | Aggregation of chemical identity and pose control results |
| [Pose validation](MRE-W2_pose_controls.py) | Prospective versus reference-aware checks |
| [Screening statistics](MRE-W2_screening_statistics.py) | Fixed-library replays, pairwise contrasts and uncertainty |
| [Structural metadata](MRE-W2_structural_orchestration.py) | LigandMPNN, BindCraft, Protenix and ipSAE metadata controls |
| [Macrocycle replay](MRE-W2_unidock_macrocycle_and_seams.py) | Uni-Dock and Vina macrocycle controls on 3HTB |
| [MACE-OFF23 FP64 reduction](MRE-W3_mace_off23_fp64e0_fix.py) | Atomic-reference precision under a single-graph implementation |
| [Inductor non-cancellation](MRE-W3_inductor_modular_carry.py) | Dynamic-shape shift and reduction controls on paired tensor lengths |
| [UMA and quantum chemistry](MRE-W3_uma_qm.py) | Charge-state metadata and an independent FP64 comparison |
| [CycPeptMPDB-4D and imaging](MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py) | Molecular graph checks and periodic distance analysis |
| [OpenFE setup](MRE-W4_openfe.py) | Input checks and optional dry setup |
| [OpenMM](MRE-W4_openmm.py) | Public 1UBQ and 3HTB simulation controls |
| [Simulation evidence assembly](MRE-W4_evidence.py) | PME grid, cutoff and energy summaries from archived worker records |
| [MACE-OMOL-0](MRE-W6_mace_omol_fp64e0_and_charge.py) | Charge and spin inputs, embedding-aware energy reconstruction and fixed-start dynamics |
| [AIMNet2](MRE-W6_aimnet2_audit.py) | Charge reuse, multiplicity controls, solvent energy resolution and dynamics |
| [GPU4PySCF](MRE-W6_gpu4pyscf_stream_and_ranking.py) | Isolated stream trials, analytical gradients, repeated solves and paired electronic energies |
| [Chemprop v2](MRE-W7_chemprop_v2_stereo_and_order.py) | Matched stereopairs, equivalent SMILES, descriptor regression, runtime and row handling |
| [OpenFF and NAGL](MRE-W7_openff_nagl_charges.py) | Charge conservation, atom mapping, conformer selection, AmberTools comparisons and tensor inference |
| [MDAnalysis and ProLIF](MRE-W7_mdanalysis_prolif_seams.py) | Matched 3HTB pose conversions, topology readers, periodic imaging and per-frame interaction replay |
| [LIT-PCBA enrichment](MRE-W8_litpcba_unidock_enrichment.py) | Frozen assay panels, Uni-Dock replicates, true-active turnover, ring closure and Vina checks |
| [Cognate enantiomers](MRE-W8_cognate_eutomer_distomer.py) | Same-assay IC50 pairs, crystallographic identity, Boltz-2 sampling, selective retries and affinity-head replay |
| [Foundry integrity](MRE-W8_foundry_rfd3_rf3_audit.py) | RFD3 residue indexing, fixed-input round trips, RF3 ligand stereo and numerical controls |
| [Metalloprotein affinity](MRE-W9_metalloprotein_affinity_blindness.py) | Cofactor omission, Boltz-2 crop and pair masks, coordinate interventions and crystal-site checks |
| [Covalent adduct integrity](MRE-W9_covalent_bond_integrity.py) | Six drugs, bond endpoints, stereochemistry across inference stages and exported connectivity |
| [Clinical resistance comparisons](MRE-W9_clinical_resistance_memorization.py) | Reference and mutant poses, measured potency shifts, drug order and local strain controls |
| [Force-field and topology conversion](MRE-W10_ff_parmed_interchange_audit.py) | ff19SB CMAP assignments, Sage energy and force parity, explicit zero charges and repeated GAFF2 parameter selection |
| [OpenFE mapping and GROMACS](MRE-W10_openfe_mapping_and_lincs.py) | Public receptor and mapping inputs, hybrid stereochemistry, mass repartitioning, initial velocities and LINCS traces |
| [LIT-PCBA and TDC](MRE-W10_litpcba_tdc_hygiene.py) | Opposite labels, duplicate-weight docking scores, fixed test sets and train-only overlap removal |
| [GNINA rescoring](MRE-W11_gnina_pdbqt_litpcba_seam.py) | Frozen pose formats, assay hits, explicit neutral charges, stereopairs and reproducibility |
| [Antibody interfaces and precision](MRE-W11_abag_decoy_and_precision_pareto.py) | Crystal contacts, swapped partners, confidence screening, matched precision runs and measured fallback |
| [Linked 5-stage PKM2 campaign](MRE-W12_linked_campaign_replay.py) | Single-cohort 120-compound wet-lab PKM2 replay across Uni-Dock, GNINA/ProLIF, Boltz-2, MACE-OMOL and GROMACS |
| [Prospective safety boundaries](MRE-W13_prospective_boundaries.py) | Pre-registered 480-point Ncrit blind test, 25-ligand 12x6 cross-seam matrix, probe overhead scaling and Regime III replay |
| [Cross-hardware verification](MRE-W15_cross_hardware_replay.py) | Phase 1 Turing `sm_75` × CPU × Blackwell `sm_120` offline verifier and reusable replay wrapper (`Inductor` version parity, `MACE`/`AIMNet2` precision & FP16 overflow, `Boltz-2 FP32`, `OpenMM 1UBQ`, `GPU4PySCF` streams) |

The [finding ledger](../evidence/findings_ledger.json) and [audit dossiers](../dossiers/) describe the underlying observations. An index entry identifies an experiment. It does not establish that an upstream project has confirmed a defect.
