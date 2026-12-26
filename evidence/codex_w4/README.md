# W4 evidence and reproduction

The [dossier](../../dossiers/W4_md_fep_dataset_hygiene.md) separates observations, constructed controls and limits. All inputs are public. Upstream disclosure remains embargoed.

| Artifact | Unit of observation |
|---|---|
| [Dataset summary](w4_cycpeptmpdb4d_full_errata.json) | One public peptide ID, with separate water, hexane and auxiliary chloroform coverage |
| [Complete table](w4_cycpeptmpdb4d_entries.csv) · [Flagged structures](w4_cycpeptmpdb4d_mismatches.csv) | 5,160 IDs and the 103-ID structural subset. Overlapping flags are pipe-delimited. Label conflicts are separate columns. |
| [MD results](w4_md_precision_pbc_pme.json) · [NVE traces](w4_openmm_nve_trace.csv) | Nine matched trajectories, 501 energy samples per trajectory. Time in ps and energy in kJ/mol |
| [Matched starting states](w4_1ubq_matched_starts.csv) | One row per replicate and zero-based OpenMM particle, with positions in nm and velocities in nm/ps |
| [3HTB coordinates](w4_3htb_frames.json) · [3HTB trace](w4_3htb_pbc_trace.csv) | Native heavy atoms, selected imaged coordinates, image offsets and 51 observations. Distances in Å |
| [PME table](w4_gromacs_pme.csv) | One row per engine, series and concurrency level. Each rate summarizes entire launches. |
| [OpenFE audit](w4_openfe_audit.json) | Version constraints, two test environments, 10 public network edges, 10 fixture controls, endpoint charges and atom maps |
| [Replay scripts](../../upstream_disclosures/) | Files named `MRE-W4_*.py` |

## Offline checks

Run from the repository root with Python 3.11 or later and NumPy. The check recomputes regressions, occupancy, the paired PME speedups and energy ratios, reconciles the entry and mismatch tables, and calls the repository's L5 contracts. The frame replay needs no MD engine. The check also verifies the six position and velocity array hashes after parsing decimal CSV values.

```sh
export PYTHONDONTWRITEBYTECODE=1
S=upstream_disclosures
E=evidence/codex_w4
python3 "$S/MRE-W4_evidence.py" verify evidence/tier1_public "$E"
python3 "$S/MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py" pbc "$E/w4_3htb_frames.json"
python3 scripts/audit_firewall.py
```

## Reconstruct CycPeptMPDB-4D

Set `DATA` to the directory containing the unmodified CSV and ZIP from [Zenodo 21274695](https://zenodo.org/records/21274695). Set `WORK` to a writable scratch directory and `OUT` to a fresh results directory. Leave assertions enabled. The dataset run used Python 3.12.13, RDKit 2026.9.3, NumPy 2.5.5 and SciPy 1.18.1. Individual ZIP members are decompressed in memory.

```sh
python3 "$S/MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py" entry "$DATA" 1533
python3 "$S/MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py" audit "$DATA" "$OUT" --jobs 12
```

For ID 1533 expect the same formula, a failed heavy-graph comparison, an exact 1-Nal alternative match and fusion distances of 2 and 1 in both solvents. ID 1076 illustrates the separate hydrogen-count discrepancy. A `null` E/Z result reports that no E/Z target was specified. The script checks this release's schema, fixed-width PDB records and expected joins. It stops on an unresolved graph so a future release cannot silently inherit this classification.

## Recreate the OpenFE controls

Use a read-only checkout at `d0741e03a97fa49d55bf2d52a3b86a09d507850a`. Set `OPENFE` to its absolute root. Install the source package metadata and the dependencies in `reproduction.dependencies` from [the audit](w4_openfe_audit.json) into a disposable Python 3.12 environment. The installation used an explicit openmmforcefields 0.15.1 pin and separately supplied AmberTools, ParmEd and TinyDB. The published dependency metadata for that release is incomplete. The tests and probes load Python code from the checkout.

Set `CHARGE_SET` to the [prepared charge-annihilation directory](https://github.com/OpenFreeEnergy/IndustryBenchmarks2024/tree/28bc504031c6096d9da99bb2668a5969ed1308d4/industry_benchmarks/input_structures/prepared_structures/charge_annihilation_set) at the linked revision. Only `ligands.sdf` and `ligand_network.graphml` from each of the 12 series are needed. The report lists the file hashes, eligible edge counts and selected atom maps. The original benchmark is described by [Ross et al.](https://doi.org/10.1038/s42004-023-01019-9).

Use `RDKIT_OVERRIDE` for a separate directory containing only the 2026.9.3 RDKit package, its native libraries and distribution metadata. Keep all other dependencies fixed. No alchemical sampling is performed.

```sh
CUDA_VISIBLE_DEVICES="" PYTHONPATH="$OPENFE/src" python3 "$S/MRE-W4_openfe.py" \
  "$OPENFE" "$WORK/baseline" --benchmarks "$CHARGE_SET" --dry-setup --upstream-tests
CUDA_VISIBLE_DEVICES="" PYTHONPATH="$RDKIT_OVERRIDE:$OPENFE/src" python3 "$S/MRE-W4_openfe.py" \
  "$OPENFE" "$WORK/outside" --benchmarks "$CHARGE_SET" --dry-setup --upstream-tests
CUDA_VISIBLE_DEVICES="" PYTHONPATH="$OPENFE/src" python3 "$S/MRE-W4_openfe.py" \
  "$OPENFE" "$WORK/baseline" --benchmarks "$CHARGE_SET" --published-charges
CUDA_VISIBLE_DEVICES="" PYTHONPATH="$RDKIT_OVERRIDE:$OPENFE/src" python3 "$S/MRE-W4_openfe.py" \
  "$OPENFE" "$WORK/outside" --benchmarks "$CHARGE_SET" --published-charges
python3 "$S/MRE-W4_evidence.py" openfe "$WORK" "$OUT"
```

The two output directories must be siblings named `baseline` and `outside`. The compiler checks that both structured reports agree except for RDKit metadata. The tests use public fixtures from the checkout. The stereo controls erase stereo or reflect one substituent at a known center. The primary set uses 10 deposited edges, oriented neutral to charged. The 10 separate controls recombine existing molecules from the OpenFE software tests.

## Repeat OpenMM and the Tier-1 analysis

Set `INPUT` to a directory with [1UBQ.pdb](https://files.rcsb.org/download/1UBQ.pdb) and [3HTB.pdb](https://files.rcsb.org/download/3HTB.pdb). The script checks both file hashes. Use the preparation versions in the MD JSON with PDBFixer 1.12.0 and the OpenFE dependencies above. The CUDA phase needs OpenMM 8.4.0.post2 and NumPy. Set `MD_PYTHON` to that interpreter. Run preparation and analysis on CPU. Only run the CUDA command inside a single-device allocation. Release the allocation when that command ends, including on failure.

```sh
export OPENMM_CPU_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
CUDA_VISIBLE_DEVICES="" python3 "$S/MRE-W4_openmm.py" prepare "$INPUT" "$WORK/md"
# Execute only in the allocated environment with CUDA_VISIBLE_DEVICES assigned.
"$MD_PYTHON" "$S/MRE-W4_openmm.py" run "$WORK/md" "$OUT"
# Continue on CPU after release.
CUDA_VISIBLE_DEVICES="" python3 "$S/MRE-W4_openmm.py" analyze "$WORK/md" "$OUT"
python3 "$S/MRE-W4_evidence.py" combine evidence/tier1_public "$OUT"
python3 "$S/MRE-W4_evidence.py" verify evidence/tier1_public "$OUT"
```

To restore the exact 1UBQ system and all three post-equilibration states on CPU, use the original PDB and OpenMM 8.4.0.post2. The command writes a system XML and one NPZ file per replicate. It verifies the serialized system and all six input arrays against the run hashes.

```sh
CUDA_VISIBLE_DEVICES="" "$MD_PYTHON" "$S/MRE-W4_openmm.py" restore "$INPUT" "$E" "$WORK/restored"
```

Run `MRE-W4_evidence.py pme evidence/tier1_public "$OUT"` for the PME table alone. Its two fixed-grid GROMACS series contribute 80 records. Thirty additional OpenMM rows report only the final mesh. The scripts read the original Tier-1 tables and verify their supplied checksums.

Fresh preparation and dynamics can vary with the platform, including minimization, hydration, trajectories and timings. The paired runs share exactly the same input arrays within each replicate. SHA-256 identifiers, seeds, runtime properties, raw energies and the 3HTB coordinate subset support independent checks without requiring bitwise identity across reruns. The cell origin was chosen after NVT to expose a periodic image transition. The single peripheral contact is a separate translated crystal frame.

