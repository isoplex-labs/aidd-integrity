# BUG-07: Silent Structural & Chemical Pipeline Dropouts in LigandMPNN, BindCraft, and OpenFE

**Severity**: `HIGH` (L3/L4/L5 Cross-Tool Interoperability & Silent Input Corruption)  
**Affected Stacks**: `LigandMPNN` (`26ec57a`), `BindCraft` (`7713aa0`, 2026-09-21), `OpenFE` (`d0741e0`, 2026-12-18)  
**Evidence Files**: [wave3_static_scan_rfd3_bc_lmpnn_ofe.json](file:///Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/evidence/tier2_probes/wave3_static_scan_rfd3_bc_lmpnn_ofe.json)

---

## 1. Executive Summary (Results First)

Across three flagship 2025–2026 inverse-folding, binder-design, and alchemical free-energy pipelines, silent fallback clauses and hardcoded structural assumptions erase small-molecule ligands, score wrong chains on multi-chain targets, or bypass stereochemical/electrostatic validity without raising an error:

| Pipeline | Exact Source Location | Failure Mechanism | Downstream Consequence |
|---|---|---|---|
| **LigandMPNN** | `data_utils.py:781-789, 833-851` | Bare `except:` around `other_atoms.getElements()` + early `atoms.select("chain ...")` filter before `other_atoms` extraction | Missing PDB element columns (77–78) or passing `chains=["A"]` silently zeroes out `Y_m = [0]` — running **blind ProteinMPNN** with zero warning |
| **BindCraft** | `bindcraft.py:131`, `pyrosetta_utils.py:20,26,160`, `colabdesign_utils.py:108,353` | Hardcoded `binder_chain = "B"`, `interface = "A_B"`, `design_chains = "A," + binder_chain`, `chain_id.split(',')[0]` | On heterodimeric / antibody / multi-chain targets (`A,B`), scores target-vs-target interface or mutates wrong chain |
| **OpenFE** | `restraint_utils/geometry/utils.py:157`, `equil_rfe_settings.py:85`, `pyproject.toml:49,63` | `OFFMol(rdmol, allow_undefined_stereo=True)`; `explicit_charge_correction: bool = False` default; brittle `openmm!=8.1,!=8.3,<8.5` & `rdkit<2026.3` pins | Accepts undefined ligand stereocenters in restraint selection; omits alchemical counterion correction by default on charge-changing perturbations; environment fractures against late-2026 RDKit/OpenMM |

---

## 2. Primary Source Audits

### 2.1 LigandMPNN (`data_utils.py:781-851`)
```python
    if chains:
        str_out = ""
        for item in chains:
            str_out += " chain " + item + " or"
        atoms = atoms.select(str_out[1:-3])
    ...
    other_atoms = atoms.select("not protein and not water")
    ...
    try:
        Y = np.array(other_atoms.getCoords(), dtype=np.float32)
        Y_t = list(other_atoms.getElements())
        Y_t = np.array(
            [element_dict[y_t.upper()] if y_t.upper() in element_list else 0 for y_t in Y_t],
            dtype=np.int32,
        )
        Y_m = (Y_t != 1) * (Y_t != 0)
        Y = Y[Y_m, :]
        Y_t = Y_t[Y_m]
        Y_m = Y_m[Y_m]
    except:
        Y = np.zeros([1, 3], np.float32)
        Y_t = np.zeros([1], np.int32)
        Y_m = np.zeros([1], np.int32)
```
Two silent failure paths occur in standard docking-to-LigandMPNN workflows:
1. **Blank PDB element column (77–78)**: Docking tools (`AutoDock Vina`, `Uni-Dock` PDBQT→PDB scripts, legacy Rosetta outputs) frequently omit columns 77–78. When `other_atoms.getElements()` yields empty strings `""`, every ligand atom maps to `Y_t = 0`, `Y_m` becomes all-`False`, and `Y` collapses to shape `(0, 3)` (or raises inside `try` and falls into bare `except:`, setting `Y_m = [0]`). No warning or exception is emitted; the model silently ignores the small-molecule ligand.
2. **Protein chain subsetting**: Specifying `chains=["A"]` to restrict protein design simultaneously drops any ligand residing on chain `B`, `L`, or `X` before `other_atoms` is selected, again falling silently into `except:` with `Y_m = [0]`.
3. **Output element truncation (`data_utils.py:452`)**: `element_name_list += [AA[:1] for AA in list(tmp)]` takes only the first character of each protein atom name when writing PDB outputs, breaking 2-letter non-canonical protein elements such as `SE` (selenomethionine).

### 2.2 BindCraft (`bindcraft.py:131`, `pyrosetta_utils.py:20-26, 159-161`, `colabdesign_utils.py:108, 353`)
- `bindcraft.py:131`: `# define binder chain, placeholder in case multi-chain parsing in ColabDesign gets changed` followed by hardcoded `binder_chain = "B"`.
- `pyrosetta_utils.py:26`: hardcoded `interface = "A_B"` inside `score_interface(pdb_file, binder_chain="B")` — even if a caller passes `binder_chain="C"`, `InterfaceAnalyzerMover` still evaluates `"A_B"`.
- `colabdesign_utils.py:108`: hardcoded `'B'` in `calc_ss_percentage(model_pdb_path, advanced_settings, 'B')`.
- `colabdesign_utils.py:353`: hardcoded `design_chains = 'A,' + binder_chain` in `mpnn_gen_sequence`, omitting additional target chains (`C, D, ...`) from steric context during MPNN sequence redesign.
- `pyrosetta_utils.py:159-161`: `reference_chain_id = reference_chain_id.split(',')[0]` silently discards all chains after the first comma during RMSD alignment.

### 2.3 OpenFE (`d0741e0`, 2026-12-18)
- `restraint_utils/geometry/utils.py:157`: `offmol = OFFMol(rdmol, allow_undefined_stereo=True)` explicitly suppresses undefined-stereochemistry validation when selecting Boresch restraint host/guest anchor atoms.
- `equil_rfe_settings.py:85`: `explicit_charge_correction: bool = False` by default — net-charge-changing relative FEP edges (common in lead optimization, e.g., neutral ↔ protonated amine or carboxylic acid) silently incur uncompensated PME Ewald finite-size artifacts unless users manually opt in.
- `pyproject.toml:49,63`: Upstream pins `"openmm!=8.1,!=8.3,>=8,<8.5"` (citing `openmm/pull/5069`) and `"rdkit<2026.3"` (citing `openfe/issues/2067`), confirming active ABI/chemistry breakage across late-2026 scientific Python releases.

---

## 3. Clean Engineering Contrasts (Honest Reporting)
Not all late-2026 tools exhibit these defects:
- **`RFdiffusion3` (`foundry` `9bb95da`, 2026-12-16)** explicitly implements a deterministic CPU-keyed RNG contract (`stable_seed` in `batched_sampler.py:9-47`), wraps SVD in `with torch.amp.autocast(..., enabled=False):` (`batched_sampler.py:76`), and sorts bonds deterministically (`input_parsing.py:1386`).
- **`Protenix 2.0.0` (`85767b8`)** passes clean sample-index/B-factor consistency checks in `runner/dumper.py:223-235` (no `BoltzGen` sample-swap desync).
- **`AutoDock Vina 1.2.7`** achieves `5/5` bit-exact reproducibility across `cpu=1` and `cpu=8` (`-5.606 kcal/mol`), contrasting with `Uni-Dock`'s `OMP` race.

---

## 4. Contract Enforcement
- `aidd-integrity` `MetadataGuard` + `StereoVerifier` enforce:
  1. Non-zero parsed ligand heavy-atom assertion (`n_ligand_atoms_parsed == n_expected_ligand_heavy_atoms`) before inverse folding.
  2. Explicit chain-manifest validation rejecting hardcoded `A_B` assumptions on multi-chain targets.
  3. Mandatory stereochemical completeness (`allow_undefined_stereo=False`) and net-charge-change audit (`ΔQ != 0 => require explicit_charge_correction=True`) prior to alchemical FEP execution.
