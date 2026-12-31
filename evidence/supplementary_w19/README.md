# Supplementary Empirical Evidence W19 — Round-6 End-to-End Downstream Decision Impact & Public Code Exposure Census

This directory archives reproducible, CPU-only paired counterfactual experimental datasets and read-only public GitHub code exposure census tables quantifying how the Round-6 high-impact silent failures (`NC-355`–`NC-414`, `ISS-54`–`ISS-55`) alter downstream drug-discovery screening, stereochemical ranking, free-energy estimation, structural retrieval, contact/trajectory analysis, and ADMET evaluation decisions.

All checksums are verified in [`SHA256SUMS`](SHA256SUMS). Consolidated summary tables live in [`../tables/TABLE_19_R6_DOWNSTREAM_DECISION_IMPACT.md`](../tables/TABLE_19_R6_DOWNSTREAM_DECISION_IMPACT.md) and [`../tables/table_19_r6_downstream_summary.csv`](../tables/table_19_r6_downstream_summary.csv), and the full analytical narrative lives in [`../../dossiers/W19_round6_downstream_decision_impact.md`](../../dossiers/W19_round6_downstream_decision_impact.md).

## 0. Complete Per-Chain Technical Reports (`reports/`)
- [`reports/report_ds_chem.md`](reports/report_ds_chem.md): Full paired CPU report on `PyMOL` & `RDKit` ligand preparation, docking (`1M17`), `ProLIF` (`3WIP`), and 525-drug Lipinski/Crippen screening (`NC-357`, `NC-359`, `NC-360`, `NC-385`, `NC-386`, `NC-389`).
- [`reports/report_ds_md.md`](reports/report_ds_md.md): Full paired CPU report on explicit-water `GROMACS 2026.4` `gmx bar`/`cluster`/`rmsf`, `MDTraj` 10-complex interface recall, `cpptraj` contacts/H-bonds, and `ParmEd`/`OpenFE` `OpenMM` dynamics (`NC-368`, `NC-369`, `NC-370`, `NC-373`, `NC-375`, `NC-376`, `NC-377`, `NC-380`, `NC-387`).
- [`reports/report_ds_struct.md`](reports/report_ds_struct.md): Full paired CPU report on `Foldseek`, `MMseqs2`, and `mkdssp` across 90 PDB entries and 20 Pfam-A families, including exact integer SOS TM-score certificate verification (`NC-355`, `NC-356`, `NC-358`, `NC-362`, `NC-363`, `NC-364`, `NC-366`).
- [`reports/report_ds_cofold_prevalence.md`](reports/report_ds_cofold_prevalence.md): Full paired CPU report on `Boltz-2`, `RF3`, `Protenix`, `OpenFold3`, `Chemprop v2`, and the 14-query / 555-repository read-only public GitHub code exposure census (`NC-401`, `NC-403`–`NC-407`, `NC-409`, `NC-410`, `NC-412`–`NC-414`, `ISS-54`–`ISS-55`).

## 1. Chemical Representation, Docking & Descriptor Screening (`PyMOL` / `RDKit`)
- `ds_pymol_chiral_alkyne_quat.csv` (85 rows): Paired `PyMOL` 2D SDF stereo wipe (`NC-357`, 30 stereodefined FDA Orange Book drugs), CIF/PDB alkyne/nitrile `h_add` (`NC-359`, 15 drugs + EGFR–erlotinib `1M17` crystal & 3-seed Vina redocking + ProLIF), and heavy-atom MOL2 permanent cations (`NC-360`, 12 cations + `3WIP` 9-copy acetylcholine `CationPi` screen).
- `ds_rdkit_assign_tautomer_crippen.csv` (581 rows: 525 distinct drug structures + 56 clinical tautomer challenge inputs): Paired `RDKit 2026.09.3` `AssignBondOrdersFromTemplate` radical cascade into MMFF94/Meeko/OpenFF/ProLIF (`NC-385`, 193 amines + 138 Dimorphite-DL pH 7.4 subset), `TautomerEnumerator.Canonicalize()` stale descriptor cache (`NC-386`), and `Crippen` `includeHs` call-order Lipinski/Top-50 corruption (`NC-389`).
- `ds_pymol_rdkit_summary.json`: Full-precision summaries, provenance digests, individual compound records, Vina components, and interaction fingerprints.

## 2. Explicit-Solvent Molecular Dynamics, Alchemical Free Energy & Trajectory Analysis (`GROMACS` / `OpenMM` / `MDTraj` / `cpptraj` / `ParmEd` / `OpenFE`)
- `ds_gmx_bar_cluster_rmsf.csv`: Paired `GROMACS 2026.4` multi-file `gmx bar -b` hydration shifts (`NC-373`, 36 explicit TIP3P windows, 3.6 ns), low-overlap forward/reverse BAR sign reversals (`NC-368`, 6 pairs), explicit-water `1L2Y`/`Ala5` `gmx cluster -dista` output-group sensitivity (`NC-380`), and wrapped-TPR `gmx rmsf -res` shifts (`NC-375`).
- `ds_mdtraj_10complexes_interface.csv`: `MDTraj 1.11.2` `compute_contacts(contacts='all')` vs explicit cross-chain contact recall across 10 multi-chain RCSB complexes (`NC-387`) plus `1BJU` ligand contact check.
- `ds_cpptraj_contacts_hbonds.csv`: `AmberTools cpptraj 6.24` periodic-boundary `nativecontacts reference` recall (`NC-376`) and mixed-mask `hbond` event loss (`NC-377`) across `TZ2`, `DPDP`, and explicit-water `2PTC`.
- `ds_parmed_openfe_md_divergence.csv`: Explicit-water and isolated `OpenMM` `Ala3` MD divergence under `ParmEd` dropped constraints (`NC-369`) and `OpenFE` separate `HarmonicBondForce` at lambda=0 (`NC-370`).
- `ds_md_fep_summary.json`: Complete work arrays, cluster partitions, RMSF profiles, contact sets, and trajectory diagnostics.

## 3. Structural Retrieval, Alignment Scoring & Secondary-Structure Assignment (`Foldseek` / `MMseqs2` / `mkdssp`)
- `ds_foldseek_multimer_20complexes.csv`: Default zero-fill vs enabled multimer scoring across 20 RCSB complexes (`NC-355`).
- `ds_foldseek_exact_rmsd_pairs.csv`: 180 paired comparisons (100 experimental + 80 constructed perturbations) quantifying `--exact-tmscore 1` RMSD underestimation and 2 Å / 3 Å cutoff false passes (`NC-358`).
- `ds_foldseek_short_peptides_20.csv` & `tm_certificates.json`: 20 real NMR short-peptide pairs (17–35 aa) with exact integer sum-of-squares upper bounds and rational lower bounds (`NC-362`).
- `ds_foldseek_multimer_partial_10.csv`: 10 asymmetric partial-chain complex queries contrasting exported `qchaintms` one-sided false passes against built-in CLI `--chain-tm-threshold` (`NC-363`).
- `ds_altloc_15structures_foldseek_dssp.csv`: Line-multiset-identical altloc row reversals across 15 high-resolution RCSB mmCIFs (`2,567` residues) for `Foldseek` 3Di tokens (`NC-364`) and `mkdssp 4.6.1` dihedrals/labels (`NC-366`).
- `ds_mmseqs_msa2profile_truncation.csv`: `MMseqs2 msa2profile --msa-type 1` C-terminal column sensitivity and held-out 20/35/50-residue homolog recall across 20 Pfam-A seed families (`NC-356`).
- `structure_manifest.csv` & `ds_struct_search_summary.json`: RCSB accession/hash manifest and aggregated summary statistics (sanitized for host-agnostic public archiving).
- Additional per-experiment raw structural JSON archives linked from `reports/report_ds_struct.md`: `multimer_raw.json`, `multimer_partial_raw.json`, `b_raw.json`, `bx_raw.json`, `ci_raw.json`, `altloc_raw.json`, `pfam_inputs.json`, `mmseqs_raw.json`, and `commands.json`.

## 4. Co-Folding, ADMET Evaluation & Public GitHub Code Exposure Census (`Boltz-2` / `RF3` / `Protenix` / `OpenFold3` / `Chemprop v2`)
- `ds_boltz2_rf3_protenix_impact.csv`: `Boltz-2` SMILES metal-ion mistyping across 10 metalloproteins + 10 FDA drug salts into RDKit/ProLIF/OpenMM (`NC-401`), 12-complex batch-padding interface pLDDT ranking (`NC-406`), `RF3` residue-key misindexing (`NC-403`), directional PAE min-vs-mean screen (`NC-404`), monomer/non-protein ipTM controls (`NC-407`/`NC-409`), `Protenix` unframed-ligand `NaN` drops (`NC-405`), and `OpenFold3` ligand chain-ID swap (`NC-410`).
- `ds_chemprop_downstream_metrics.csv`: `Chemprop v2` `PlattCalibrator` in-place label mutation across 12 Tox21 endpoints (`NC-413`), 20-seed overlapping iterator omission/duplication (`NC-414`), conformal rank off-by-one width inflation (`NC-412`), and NaN-sampler/flattened-R² controls (`ISS-54`/`ISS-55`).
- `ds_r6_github_exposure_census.csv`: Read-only GitHub REST code-search census across 14 queries (`555` distinct public non-fork repositories reviewed, `318` classifiable, `152` matching target patterns, with Wilson 95% CIs).
- `ds_cofold_and_prevalence_summary.json`: Complete provenance, per-complex/per-endpoint arrays, and hashed repository adjudication records.
