> **Archival Curation Note**: Mapped into `../native_core_candidates_r8.csv` and `Supplementary Data S1/S2` as **12 active `HEAD`-unfixed items (`NC-490`–`NC-501`: PyG P01/P02, DeePMD-kit P05/P06, BioNeMo P07/P08, MatterSim P10/P11, PLINDER P12/P13, OpenADMET P15/P16)**, **4 open-issue/PR controls (`ISS-59` deepmd-kit#6275, `ISS-60` openadmet-models#516, `ISS-61` mattersim#200, `ISS-62` mattersim#182)**, and **5 verified clean controls (`NEG-122`–`NEG-126`)**. The AST-only `packing.py` diagnostic (Section 6) and convention/file-boundary items `P03`, `P04`, `P09`, `P14` were conservatively excluded from `live_hit`.

# Scientific fidelity in six molecular machine-learning packages

**CPU replication study · 31 December 2026 · Analysis report**

Sixteen reproducible discrepancies had no matching open issue or pull request in the search described below. Four more had public upstream records. Five control experiments covered all six packages. Every reported comparison completed with **exit code 0**.

The most consequential results concerned molecular identity, the independence of validation sets and the meaning of physical labels. In the specified stereochemical subset, 26 of 44 molecules changed configuration after graph reconstruction. In the scaffold split, 15 of 30 validation molecules shared a scaffold with training at seed 42. In the water-dimer experiment, changing the number of preprocessing workers changed both the training energy and the graph. These are test-specific measurements. The sampling design does not support package-wide defect rates or rankings.

## 1. Source and evidence record

Each entry below identifies the repository used by the corresponding cards. The CPU host queried each supplied URL with `git ls-remote --symref … HEAD`. The symbolic branch, advertised SHA and clean checkout matched for all six repositories, including a second check after the CPU runs. Source links in the cards pin the exact revision. Counts in the last column refer to open GitHub records searched, including unrelated work.

| Package | Supplied upstream | Default branch | Verified commit | Issues / PRs |
|---|---|---|---|---:|
| PyG | [pyg-team/pytorch_geometric](https://github.com/pyg-team/pytorch_geometric) | `master` | [`45d0d08c62e787291af7cb2e107930795e44481f`](https://github.com/pyg-team/pytorch_geometric/commit/45d0d08c62e787291af7cb2e107930795e44481f) | 999 / 501 |
| DeePMD-kit v3 | [deepmodeling/deepmd-kit](https://github.com/deepmodeling/deepmd-kit) | `master` | [`ff78ea25652927d55a888ba6c433073aba02a125`](https://github.com/deepmodeling/deepmd-kit/commit/ff78ea25652927d55a888ba6c433073aba02a125) | 142 / 102 |
| BioNeMo | [NVIDIA/bionemo-framework](https://github.com/NVIDIA/bionemo-framework) | `main` | [`76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/commit/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7) | 36 / 220 |
| MatterSim | [microsoft/mattersim](https://github.com/microsoft/mattersim) | `main` | [`65aab86a76f60bce5802f749ca99d5b0dab81a0c`](https://github.com/microsoft/mattersim/commit/65aab86a76f60bce5802f749ca99d5b0dab81a0c) | 6 / 16 |
| PLINDER | [plinder-org/plinder](https://github.com/plinder-org/plinder) | `main` | [`177c0bdaf12e909e16c3db602ba0c9b4794c88c1`](https://github.com/plinder-org/plinder/commit/177c0bdaf12e909e16c3db602ba0c9b4794c88c1) | 5 / 3 |
| OpenADMET-Models | [OpenADMET/openadmet-models](https://github.com/OpenADMET/openadmet-models) | `main` | [`82d02c53ad550094014746cc64e5573f76e69a18`](https://github.com/OpenADMET/openadmet-models/commit/82d02c53ad550094014746cc64e5573f76e69a18) | 104 / 1 |

The supplied NVIDIA address resolves to [NVIDIA-BioNeMo/bionemo-recipes](https://github.com/NVIDIA-BioNeMo/bionemo-recipes). Both Git addresses advertised the same commit. The tracker search used the canonical name. Findings apply to the code present at that revision, including the ESM2 sparse-autoencoder recipe.

**Tracker classification.** The read-only census used `gh search issues --repo OWNER/REPO --state open --include-prs --limit 1000 --json number,isPullRequest,title,body,url`. PyG exceeded the result cap, so disjoint creation-date windows before and from 1 January 2024 yielded 832 and 668 records. We searched the returned titles and bodies for the terms given in the cards, then inspected potential matches. Additional symbol searches used `--match title,body,comments`. NVIDIA’s issue-only count was cross-checked with `gh issue list`. No issue, PR or comment was submitted.

- `verified_discrepancy` denotes a reproducible difference from the stated scientific reference and no matching open record found on the search date. This search is a snapshot. It cannot establish historical novelty or exclude a change buried in a broader PR. The count includes conditional representation limits, identified explicitly.
- `known_upstream_issue` requires a reproduced effect and a matching open record. Related symptoms in two backends or multiple consequences of one control flow count once.
- `verified_clean_control` denotes agreement on the specified test, with no inference about untested inputs. Generic warnings about experimental execution modes, checkpoint metadata or file formats are disclosed where relevant. No counted discrepancy prompted a warning identifying the measured numerical error or specific lost record.

**Design.** These are targeted counterexamples with paired perturbations and independent references. The CPU jobs set `CUDA_VISIBLE_DEVICES=""` and used one OpenMP, MKL and OpenBLAS thread per process. Locally initialized networks test invariance, derivatives and data handling. Their numerical predictions have no interpretation as experimental binding energies or model accuracy. No pretrained checkpoint was downloaded. The read-only base installations and source checkouts were kept separate from temporary outputs.

**Data.** “ACEH” refers to [`openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv:1-2`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv#L1-L2) (5,404 rows). “CYP” refers to [`openadmet/models/tests/integration/test_data/cyp_multitask.csv:1-2`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/tests/integration/test_data/cyp_multitask.csv#L1-L2). Prefixes use file order after the CSV header. Indices in code and atom identities are zero-based. PLINDER structures and sequences are the repository’s [versioned test fixtures](https://github.com/plinder-org/plinder/tree/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/tests/test_data), which can differ from deposited files. Synthetic labels, imposed translations and simulated predictions are marked below. All proposed repairs are sketches.

## 2. Executive summary

The 16 `verified_discrepancy` entries include 4 for PyG, 2 for DeePMD-kit, 3 for BioNeMo, 2 for MatterSim, 2 for PLINDER and 3 for OpenADMET. Section 4 separately lists four effects with matching upstream records.

| ID | Package | Measurement | Observed | Reference |
|---|---|---|---|---|
| [P01](#p01) | PyG | Changed tetrahedral assignments | 52 of 325 | 0 |
| [P02](#p02) | PyG | Distinct direct InChIKeys for an E/Z pair | 1 | 2 |
| [P03](#p03) | PyG | Recovered exact mass of sodium iodide-131 | 149.89424228 Da | 153.89589388 Da |
| [P04](#p04) | PyG | MoleculeNet rows without final newline | 1 | 2 |
| [P05](#p05) | DeePMD-kit | Energy spread for two equivalent type maps | 0.01978392 eV/atom | 0 |
| [P06](#p06) | DeePMD-kit | O and H neighbor slots under a saturated cap | `[-1,1]` | `[3,1]` under separate caps |
| [P07](#p07) | BioNeMo | Proteins retained across shard batches | 4 | 6 |
| [P08](#p08) | BioNeMo | Parseable proteins after reservoir sampling | 2 | 3 |
| [P09](#p09) | BioNeMo | Length-stratified sample size | 2 | 4 requested |
| [P10](#p10) | MatterSim | Dimer label and directed edges with one process | −28.0 eV, 30 | −28.2 eV, 16 |
| [P11](#p11) | MatterSim | Caller’s direct O–H distance after threading | 25.97375 Å | 0.95756 Å |
| [P12](#p12) | PLINDER | Maximum cross-set ECFP4 score for aspirin | 46 | 67 on a 0–100 scale |
| [P13](#p13) | PLINDER | Recovered formal charge of 2Y4I MG | 0 | +2 |
| [P14](#p14) | OpenADMET | Test rows in 41 equal pairs | 32 | 16 nearest feasible to 20% |
| [P15](#p15) | OpenADMET | Validation rows with a training scaffold | 15/30 | 0 under group separation |
| [P16](#p16) | OpenADMET | Mean five-fold relative absolute error | −0.99354629 | +0.99354629 |

## 3. Technical cards for `verified_discrepancy`

Each card inherits the upstream URL and full SHA in Section 1. Reproduction links point to the exact CPU programs in the appendix. A successful return only establishes that the package produced a result. The comparison establishes its scientific interpretation.

<a id="p01"></a>
### P01 · PyG changes tetrahedral stereochemistry at ring closures

**CPU evidence** · [`stereo_set.py`](#run-stereo_set) · exit 0. In the first 500 ACEH rows, 44 SMILES contained `@` and no slash or backslash. Compare RDKit’s assigned chiral centers before and after `to_rdmol(from_smiles(s))`, keeping atom indices fixed. All 44 non-isomeric canonical SMILES agreed. **26 molecules changed at least one assignment**, affecting 52 of 325 assigned centers. In row 73, `FWWLAYKDELTERB-XHVUHYHXSA-N`, atom 21 changed from S to R. Its neighbors changed order from `[20,22,23,15]` to `[15,20,22,23]`.

**Mechanism.** [`torch_geometric/utils/smiles.py:93-108`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L93-L108) stores the local chiral tag. [`torch_geometric/utils/smiles.py:110-131`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L110-L131) sorts directed edges. [`torch_geometric/utils/smiles.py:187-208`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L187-L208) reuses the tag and adds each undirected bond once in the new order. The example moves one neighbor across three positions, an odd permutation. A tetrahedral tag needs the parity correction $s'=s\,\mathrm{sgn}(\pi)$ to preserve the physical configuration.

**Consequence and repair.** A reconstructed ligand may be a different diastereomer despite matching connectivity. Preserve the original neighbor order or its parity, correct the tag after bond construction, then compare every assigned center against RDKit. The measured fraction is conditional on the specified subset.

**Tracker terms** · `chirality`, `stereo`, `to_rdmol`. [PR #10167](https://github.com/pyg-team/pytorch_geometric/pull/10167) concerns a hybridization category.

<a id="p02"></a>
### P02 · PyG loses the controlling atoms of a stereogenic double bond

**CPU evidence** · [`stereo_set.py`](#run-stereo_set) · exit 0. For the Z and E isomers of the tamoxifen scaffold, RDKit gives the ordered quadruple `[22,2,3,10]`. The reconstructed molecules both give `[3,2,3,2]`. Only two distinct atoms remain. Both stereo enums and the isomeric SMILES still distinguish the inputs, so a text-only round trip misses this effect.

| Isomer | RDKit InChIKey before conversion | Direct key of reconstructed RDKit molecule |
|---|---|---|
| Z | `NKANXQFJJICGDU-QPLCGJKRSA-N` | `NKANXQFJJICGDU-UHFFFAOYSA-N` |
| E | `NKANXQFJJICGDU-OCEACIFDSA-N` | `NKANXQFJJICGDU-UHFFFAOYSA-N` |

**Mechanism.** [`torch_geometric/utils/smiles.py:111-121`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L111-L121) stores the bond stereo enum without its defining outer atoms. [`torch_geometric/utils/smiles.py:207-215`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L207-L215) calls `SetStereoAtoms(dst, src)` with the endpoints of the double bond. The chemical reference is an adjacent substituent on each side, giving four distinct indices.

**Consequence and repair.** InChI-based registration can collapse stereoisomers. Save the two substituent indices, remap them under graph permutations and reverse them when the bond direction changes. Set stereo after all adjacent bonds exist. Verify direct InChIKeys as well as SMILES.

**Tracker terms** · `SetStereoAtoms`, `stereochemistry`, `to_rdmol`, `InChI`.

<a id="p03"></a>
### P03 · PyG graph tensors erase an isotope label

**CPU evidence** · [`isotope.py`](#run-isotope) · exit 0. The inputs `[Na+].[131I-]` and `[Na+].[I-]` give equal `x`, `edge_index` and `edge_attr` tensors. RDKit returns an exact molecular weight of 153.89589388 Da for the labeled salt. Rebuilding it yields `[I-].[Na+]` and 149.89424228 Da, a loss of **4.00165160 Da**. Both ions retain their charges.

**Mechanism.** [`torch_geometric/utils/smiles.py:93-108`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L93-L108) encodes atomic number and formal charge among nine features but has no isotope field. [`torch_geometric/utils/smiles.py:187-197`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L187-L197) reconstructs atoms without `SetIsotope`. The original text survives in `data.smiles` at [`torch_geometric/utils/smiles.py:162-164`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L162-L164). This is a limitation of the tensor representation and inverse conversion.

**Consequence and repair.** Tensor-only deduplication and mass-sensitive features cannot resolve this tracer from the unlabeled salt. Carry an optional atom-aligned isotope vector, using zero for unspecified mass number. Restore explicit isotopes before sanitization.

**Tracker terms** · `isotope`, `isotopic`, `from_smiles`.

<a id="p04"></a>
### P04 · MoleculeNet discards a valid final measurement

**CPU evidence** · [`molecule.py`](#run-molecule) · exit 0. The HIV-format fixture has aspirin and acetaminophen with artificial binary labels 0 and 1. Python’s CSV reader sees two rows with or without a terminating newline. Using fresh processing directories, `MoleculeNet` returns labels `[0]` without it and `[0,1]` with it. The observed positive fraction changes from ½ to 0. This tests the reader with a controlled export. It makes no claim about the labels or terminator in the distributed HIV dataset.

**Mechanism.** In [`torch_geometric/datasets/molecule_net.py:192-209`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/datasets/molecule_net.py#L192-L209), `split('\n')[1:-1]` unconditionally removes the final element. Without an ending line break that element is data. A final terminator is optional in [RFC 4180, section 2](https://www.rfc-editor.org/rfc/rfc4180#section-2).

**Consequence and repair.** An ordered export can lose the newest observation or a rare class member. Use `csv.reader`, skip the header once and iterate over nonempty records to EOF.

**Tracker terms** · `MoleculeNet`, `last row`, `last line`, `newline`, `CSV`.

<a id="p05"></a>
### P05 · DeePMD-kit reports ensemble spread for an equivalent relabeling of water

**CPU evidence** · [`devi.py`](#run-devi) · exit 0. A seeded double-precision `se_atten` model with type map `[O,H]` was saved, then relabeled through `change_type_map([H,O])` and saved again. For one OHH geometry, separate evaluations with `[0,1,1]` and `[1,0,0]` agreed to 0 eV in energy and $8.68\times10^{-19}$ in maximum absolute force and virial differences in their respective units. The direct `calc_model_devi` call, supplied the first map’s IDs, instead reported maximum force deviation **0.00078867473 eV/Å** and energy deviation **0.01978392414 eV/atom**. Both should vanish to roundoff for the same physical model.

**Mechanism.** [`deepmd/infer/model_devi.py:306-314`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/infer/model_devi.py#L306-L314) sends the same integer array to every member. The second member therefore evaluates HOO. [`deepmd/infer/model_devi.py:333-344`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/infer/model_devi.py#L333-L344) aggregates the inconsistent predictions. For two members the population standard deviation of per-atom energies is $|E_1-E_2|/(2N)$. The higher-level `make_model_devi` already rejects unequal maps at [`deepmd/infer/model_devi.py:410-413`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/infer/model_devi.py#L410-L413). The discrepancy applies to the directly callable Python function.

**Consequence and repair.** Ensemble disagreement can reflect a species permutation and trigger spurious acquisition. Share the higher-level guard or convert every nonnegative ID via the first model’s symbol and each member’s own map. Preserve negative padding IDs. The checkpoint loader logged missing exclusion-mask keys for the tiny models. The direct equivalence test used the same reloaded objects.

**Tracker terms** · `calc_model_devi`, `different type map`, `type order`, `type_map`. [PR #6299](https://github.com/deepmodeling/deepmd-kit/pull/6299) concerns charge and spin forwarding.

<a id="p06"></a>
### P06 · DeePMD-kit leaves an oxygen slot empty under a saturated neighbor cap

**CPU evidence** · [`nlist.py`](#run-nlist) · exit 0. For the first oxygen of a water dimer, set the cutoff to 3.1 Å, `distinguish_types=True` and `sel=[1,1]` in O,H order. The nearest O is atom 3 at 2.78 Å and the nearest H is atom 1 at 0.957 Å. Independent type-specific sorting gives `[3,1]`. The PyTorch and NumPy implementations both return **`[-1,1]`**.

**Mechanism.** The per-type parameter description and the global cap coexist in [`deepmd/pt/utils/nlist.py:71-96`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt/utils/nlist.py#L71-L96). PyTorch takes the nearest $\sum_t s_t$ real candidates before species selection at [`deepmd/pt/utils/nlist.py:132-149`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt/utils/nlist.py#L132-L149) and [`deepmd/pt/utils/nlist.py:192-197`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt/utils/nlist.py#L192-L197), then filters at [`deepmd/pt/utils/nlist.py:313-336`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt/utils/nlist.py#L313-L336). NumPy truncates at [`deepmd/dpmodel/neighbor/nlist.py:221-228`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/dpmodel/neighbor/nlist.py#L221-L228) before [`deepmd/dpmodel/neighbor/nlist.py:261-262`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/dpmodel/neighbor/nlist.py#L261-L262) and [`deepmd/dpmodel/neighbor/nlist.py:277-296`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/dpmodel/neighbor/nlist.py#L277-L296). Here both first candidates are H. Filtering cannot recover the omitted O.

**Scope and repair.** This is a discrepancy against independent per-species quotas. It occurs when an abundant type overflows its allowance. The documented historical global truncation explains the behavior. The result does not establish a failure for adequately sized lists. A rare contact can vanish even with a free slot. For separate quotas, compute $`\operatorname{nearest}_{s_t}\{j:Z_j=t,\ 0<r_{ij}<r_c\}`$ for each type before concatenation. If global truncation is intended, report saturation and distinguish the two policies.

**Tracker terms** · `nlist_distinguish_types`, `nsel`, `per-type`, `neighbor selection`. [PR #6145](https://github.com/deepmodeling/deepmd-kit/pull/6145) addresses grouping performance.

<a id="p07"></a>
### P07 · BioNeMo loses records at FASTA shard boundaries

**CPU evidence** · [`fasta.py`](#run-fasta) · exit 0. We deduplicated the PLINDER FASTA fixtures by sequence in sorted path order. Records p1–p6 come from 1FBH, 1FBZ, 19HC, 1AVD, 2Y4I and 8BCH, with lengths 335, 104, 292, 128, 395 and 1,747 residues. Two records per shard imply `[1,2] [3,4] [5,6]`. Re-parsing all output files with Biopython gave the following memberships.

| Concurrent file limit | Shard 0 | Shard 1 | Shard 2 | Retained |
|---:|---|---|---|---:|
| 1 | 1 | 3 | 5, 6 | 4/6 |
| 3 | 1 | 2, 3 | 4, 5, 6 | 6/6 |

**Mechanism.** [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py:67-81`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py#L67-L81) batches file handles. In [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py:85-111`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py#L85-L111), one-based record $i$ is collected for $\lfloor(i-1)/k\rfloor$ but flushed on the next header to $\lfloor i/k\rfloor$. An exact multiple of $k$ moves to the next shard or disappears if that file is closed. The EOF flush uses the correct index.

**Consequence and repair.** Sample membership can depend on the file-handle budget, including on large exports that span default batches. Use one zero-based record index for collection and every flush. Assert that output ID multisets equal the input and that each shard respects its bound.

**Tracker terms** · `shard_fasta`, `proteins_per_shard`, `max_open_files`, `FASTA`.

<a id="p08"></a>
### P08 · BioNeMo merges two sampled proteins into one record

**CPU evidence** · [`sampling.py`](#run-sampling) after [`fasta.py`](#run-fasta) · exit 0. For p1–p4, seed 2 and a reservoir of three, the function reported three writes in both runs. With a final LF, Biopython read `p4(128), p2(104), p3(292)`. Without it, Biopython read **`p4(235), p3(292)`**. The three extra characters in $128+3+104$ are the embedded header `>p2`.

**Mechanism.** [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py:164-195`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py#L164-L195) keeps the original line terminators and permits the final record to replace an earlier reservoir slot. [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py:198-203`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py#L198-L203) writes the stored sequence followed directly by the next header. The input’s last record can now be an interior record without a separator.

**Consequence and repair.** One embedding can receive a chimeric string and another protein can disappear. Write each retained sequence as `sequence.rstrip("\r\n") + "\n"` or use a record-aware FASTA writer. Compare sampled identifiers and residue strings after parsing.

**Tracker terms** · `sample_proteins_from_fasta`, `reservoir`, `FASTA`, `newline`.

<a id="p09"></a>
### P09 · BioNeMo returns half the requested stratified sample

**CPU evidence** · [`bios.py`](#run-bios) after [`fasta.py`](#run-fasta) · exit 0. `sample_sequences(records, 4, seed=2, stratify_by_length=True)` returned only `p1,p6` from six distinct sequences. Four equal-width bins spanning 104–1,747 residues have populations `[5,0,0,1]`. Sampling without replacement can supply four records, with feasible allocation `[3,0,0,1]` if the long sequence is retained.

**Mechanism.** [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py:359-403`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/fasta.py#L359-L403) assigns one slot per bin and computes $\sum_b\min(q_b,n_b)=2$. It never reallocates either unused slot. The discrepancy is with the requested cardinality. Exact uniformity across empty bins is impossible.

**Consequence and repair.** The single long protein occupies 50% of the returned sample, twice its share in the feasible four-record design. Reassign missing slots across bins with spare capacity or explicitly report that strict quotas preclude the requested size. Test sparse length distributions separately from ordinary unstratified sampling.

**Tracker terms** · `sample_sequences`, `stratify_by_length`, `length bin`.

<a id="p10"></a>
### P10 · MatterSim multiprocessing substitutes labels and cutoffs

**CPU evidence** · [`worker_water.py`](#run-worker_water) · exit 0. A water dimer in a 16 Å cube carries a single-point ASE label of −28 eV and zero stress. We deliberately pass different training targets, −28.2 eV and the identity stress tensor in GPa, with two- and three-body cutoffs of 2.5 and 2.0 Å. Only `multiprocessing` changes.

| Path | Energy (eV) | Stress xx (GPa) | Directed edges | Ordered triplets |
|---|---:|---:|---:|---:|
| Serial | −28.20000076 | 1 | 16 | 30 |
| One process | −28.00000000 | 0 | 30 | 104 |
| Explicit targets and SciPy distances | −28.2 | 1 | 16 | 30 |

**Mechanism.** [`src/mattersim/datasets/utils/build.py:90-96`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/build.py#L90-L96) passes the supplied targets. [`src/mattersim/datasets/utils/build.py:117-130`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/build.py#L117-L130) sends only structures and a constant to the worker. [`src/mattersim/datasets/utils/build.py:147-159`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/build.py#L147-L159) constructs a default converter and reads labels back from ASE. The default 5 and 4 Å radii independently give 30 edges and 104 triplets. For $k_i$ short neighbors the count is $\sum_i k_i(k_i-1)$. The experimental-mode warning gives no notice of the substitutions.

**Consequence and repair.** A training set can silently revert to uncorrected energies and a different interaction neighborhood. Send the same converter settings and slices of all explicit labels to each worker. Verify graph counts and labels against the serial path.

**Tracker terms** · `multiprocess_data`, `build_dataloader`, `cutoff`, `training labels`.

<a id="p11"></a>
### P11 · MatterSim threaded preprocessing changes the caller’s molecular coordinates

**CPU evidence** · [`thread.py`](#run-thread) · exit 0. Isolated water starts with all PBC flags false and a direct O–H separation of 0.95756410 Å. After serial loading, the original ASE object is unchanged. After `multithreading=1` the caller’s object has all flags true, a 26.1972 Å cubic cell and a direct O–H separation of **25.97374753 Å**. ASE marks `cell`, `pbc` and `positions` as changed. The minimum-image separation remains 0.95756410 Å.

**Mechanism.** [`src/mattersim/datasets/utils/build.py:90-107`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/build.py#L90-L107) copies serial inputs but sends the original objects to the thread pool. [`src/mattersim/datasets/utils/converter.py:181-209`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/converter.py#L181-L209) sets the artificial cell and periodic flags. [`src/mattersim/datasets/utils/converter.py:216-218`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/converter.py#L216-L218) wraps the negative hydrogen coordinate into the cell. The warnings identify experimental threading and internal supercell construction. They do not disclose mutation of the caller’s structure.

**Consequence and repair.** Reusing the object for an unwrapped distance, molecular export or cached single-point label can corrupt the next analysis. This test measures a state side effect, with intact minimum-image geometry. Copy each structure before threaded conversion and verify that the input arrays and calculator state are preserved.

**Tracker terms** · `multithreading`, `build_dataloader`, `mutate`, `copy`. [PR #182](https://github.com/microsoft/mattersim/pull/182) addresses the mixed-periodicity graph in K03.

<a id="p12"></a>
### P12 · PLINDER assigns the nearest chemical neighbor to the wrong system

**CPU evidence** · [`cross.py`](#run-cross) · exit 0. A miniature release stores RDKit radius-2, 1,024-bit Morgan Tanimoto scores rounded to percent. A is aspirin, B methyl salicylate, C salicylic acid and D methyl acetylsalicylate. SQL input includes the stated pairs only. For disjoint sets, the reference is $M(q)=\max_{t\in T}100\,|F_q\cap F_t|/|F_q\cup F_t|$, mapped back to the query system.

| Query vs target | Stored pairs | Returned systems and scores | Independent maximum |
|---|---|---|---|
| C vs A | A–C | A 46 | C 46 |
| A, B vs C | A–C, B–C | B 52 | A 46, B 52 |
| A vs C, D | A–C, A–D | A 46 | A 67 |

Exchanging only the numerical IDs of C and D changed the last answer from 46 to 67.

**Mechanism.** [`src/plinder/core/scores/ligand.py:141-167`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/core/scores/ligand.py#L141-L167) accepts both orientations. [`src/plinder/core/scores/ligand.py:85-92`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/core/scores/ligand.py#L85-L92) groups by the member of the **target** set, then [`src/plinder/core/scores/ligand.py:93-112`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/core/scores/ligand.py#L93-L112) maps the stored query column and keeps the first system occurrence. The upstream [single-pair test](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/tests/core/test_core_scores.py#L572-L610) establishes the query-side mapping convention.

**Consequence and repair.** A split screen using a 60% exclusion threshold would miss A’s 67% neighbor. Orient every row by query-set membership before grouping. Map query ligand IDs to systems and take the maximum again per system. Test reversed rows, multiple targets and ID permutations.

**Tracker terms** · `cross_ligand_chemical_similarity`, `Tanimoto`, `ligand_scores`, `idxmax`.

<a id="p13"></a>
### P13 · PLINDER converts a magnesium ion into neutral magnesium hydride

**CPU evidence** · [`mg.py`](#run-mg) and [`mg2.py`](#run-mg2) · exit 0. The repository’s [2Y4I](https://www.rcsb.org/structure/2Y4I) ATP–MG system lacks the optional atom-site formal-charge column. After `prepare_prediction`, RDKit reads chain `1.F` as **`[MgH2]`**, formula `H2Mg`, formal charge 0. The [RCSB MG component](https://www.rcsb.org/ligand/MG) and Biotite’s CCD entry both specify +2. Adding only a charge column with 2 on that ion and unknowns elsewhere yields `[Mg+2]`. The two hydrogens are inferred by valence handling, with no new measured hydrogen coordinates.

**Mechanism.** [`src/plinder/eval/inputs.py:187-193`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/eval/inputs.py#L187-L193) and [`src/plinder/eval/inputs.py:227-235`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/eval/inputs.py#L227-L235) load and save the ligand. [`src/plinder/data/annotations/cif_utils.py:411-431`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/data/annotations/cif_utils.py#L411-L431) requests charge only if the field exists. [`src/plinder/data/annotations/cif_utils.py:1309-1339`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/data/annotations/cif_utils.py#L1309-L1339) accepts a bondless singleton and passes it to RDKit without recovering a missing ionic charge. [`src/plinder/data/annotations/save_utils.py:124-145`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/data/annotations/save_utils.py#L124-L145) emits the molecule.

**Consequence and repair.** Ion classification, ligand matching and charge-sensitive checks can receive the wrong species. For a verified monatomic CCD ion with missing charge, recover the unique CCD charge and suppress implicit H. Respect explicit annotations and flag ambiguity. The result concerns a charge-incomplete fixture, with no claim that all deposited 2Y4I files omit the field.

**Tracker terms** · `prepare_prediction`, `formal_charge`, `magnesium`, `metal identity`. [PR #139](https://github.com/plinder-org/plinder/pull/139) describes metal identity in interaction annotations. Its published description does not identify this mmCIF-to-SDF charge loss.

<a id="p14"></a>
### P14 · OpenADMET passes a molecule count as a scaffold count

**CPU evidence** · [`split2.py`](#run-split2) · exit 0. The first 300 ACEH molecules give 188 groups under the exact `splito` scaffold key. At a test fraction of 0.20, seed 42, the requested 60 rows produce **60 groups and 83 rows**. Passing the fraction directly to `GroupShuffleSplit` gives 38 groups and 60 rows on this seed. The integer-60 group reference reproduced the package’s exact test indices on all five seeds.

To remove group-size imbalance as an explanation, keep the first two rows of every scaffold represented at least twice. That yields 41 groups of two. The default splitter selects 16 groups and **32/82 rows (39.0%)**. Eight groups give 16/82, the nearest attainable count to 16.4 rows. Even rounding upward to nine groups would give only 18 rows.

**Mechanism.** The API defines fractions of observations at [`openadmet/models/split/split_base.py:42-52`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/split_base.py#L42-L52). [`openadmet/models/split/scaffold.py:68-77`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/scaffold.py#L68-L77) passes `int(test_size*N)` to `splito.ScaffoldSplit`, whose [GroupShuffleSplit backend](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupShuffleSplit.html) interprets integer sizes in units of groups. [`openadmet/models/split/scaffold.py:46-56`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/scaffold.py#L46-L56) has the analogous validation-only expression.

**Consequence and repair.** The effective training budget depends on scaffold multiplicity. Choose intact groups to minimize the absolute error in held-out row count. Pass a fraction directly if the intended quantity is the fraction of groups and state that convention.

**Tracker terms** · `ScaffoldSplitter`, `GroupShuffleSplit`, `test_size`. [Issue #557](https://github.com/OpenADMET/openadmet-models/issues/557) concerns worker count.

<a id="p15"></a>
### P15 · OpenADMET’s second split breaks scaffold separation

**CPU evidence** · [`split2.py`](#run-split2) · exit 0. For the same 300 molecules, use fractions 0.70/0.10/0.20. Independently reconstruct the actual scaffold key on every row and intersect group sets. In a scaffold-disjoint validation design this intersection is empty.

| Seed | Train / validation / test rows | Shared train–validation scaffolds | Validation molecules with a training scaffold | Shared train–test scaffolds |
|---:|---|---:|---:|---:|
| 42 | 187 / 30 / 83 | 12 | 15 | 0 |
| 1 | 191 / 30 / 79 | 11 | 18 | 0 |
| 2 | 178 / 30 / 92 | 9 | 15 | 0 |
| 3 | 171 / 30 / 99 | 15 | 20 | 0 |
| 4 | 182 / 30 / 88 | 9 | 13 | 0 |

**Mechanism.** After the first grouped split, [`openadmet/models/split/scaffold.py:91-100`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/scaffold.py#L91-L100) uses ordinary row-level `train_test_split` for validation. This failure is independent of the outer fraction calculation in P14.

**Consequence and repair.** Hyperparameter selection can reward interpolation within a training series. No test-set contamination was observed under the splitter’s own key. Allocate all three subsets by group or reuse the original keys on the retained subset. Assert all three pairwise intersections are empty. The five runs reuse molecules and are not independent replicates for a confidence interval.

**Tracker terms** · `ScaffoldSplitter`, `validation`, `leakage`. [Issue #458](https://github.com/OpenADMET/openadmet-models/issues/458) requests exposing group IDs to cross-validation. This test exercises the three-way holdout itself.

<a id="p16"></a>
### P16 · OpenADMET reports negative relative absolute error

**CPU evidence** · [`cv.py`](#run-cv) · exit 0. Use the first 120 ACEH pChEMBL means, SMILES length as a single diagnostic feature, Ridge regression, five folds, one repeat and seed 42. Refit a fresh estimator on each identical training fold. Evaluate the held-out predictions directly with

$$
\mathrm{RAE}=\frac{\sum_i |y_i-\hat y_i|}{\sum_i|y_i-\bar y|}.
$$

The five reported values were −1.015568, −1.000842, −1.002526, −0.943537 and −1.005258. Direct computation gave the opposite sign in every fold. The reported mean was **−0.993546294**, versus **+0.993546294**. Four reference folds exceeded the mean-predictor baseline of one.

**Mechanism.** [`openadmet/models/eval/regression.py:17-44`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/regression.py#L17-L44) defines a nonnegative loss. [`openadmet/models/eval/cross_validation.py:141-152`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/cross_validation.py#L141-L152) uses `greater_is_better=False`, so [scikit-learn negates the loss](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.make_scorer.html). [`openadmet/models/eval/cross_validation.py:297-307`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/cross_validation.py#L297-L307) removes the scorer prefix and [`openadmet/models/eval/cross_validation.py:314-332`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/cross_validation.py#L314-L332) reports signed values and their mean as RAE.

**Consequence and repair.** Minimizing the reported value reverses a comparison and invalidates the threshold of one. Negate the fold scores once on extraction before computing summaries and interval endpoints. Check agreement with the ordinary regression evaluator.

**Tracker terms** · `relative_absolute_error`, `RAE`, `greater_is_better`, `negative score`.

## 4. Reproduced `known_upstream_issue` items

These four cases are excluded from the sixteen above. Each comparison returned exit code 0.

### K01 · DeePMD-kit loses periodic neighbors in a left-handed basis

[Issue #6275](https://github.com/deepmodeling/deepmd-kit/issues/6275) and [PR #6276](https://github.com/deepmodeling/deepmd-kit/pull/6276) · [`pbc.py`](#run-pbc).

For OHH straddling a triclinic boundary, swapping the first two basis vectors changes the determinant from +216 to −216 Å³ while preserving the lattice. Enumerating all 27 adjacent translations gives six directed edges below 2 Å in either basis. Both PyTorch and NumPy gave **6 → 2**, losing all four edges involving the boundary-crossing hydrogen.

[`deepmd/pt_expt/neighbor/region.py:71-79`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt_expt/neighbor/region.py#L71-L79) and [`deepmd/dpmodel/neighbor/region.py:105-114`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/dpmodel/neighbor/region.py#L105-L114) use signed volume for face heights. [`deepmd/pt/utils/nlist.py:473-486`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/pt/utils/nlist.py#L473-L486) and [`deepmd/dpmodel/neighbor/nlist.py:528-535`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/dpmodel/neighbor/nlist.py#L528-L535) form image counts by rounding $r_c/h$ upward, giving zero here for negative heights. Use $h_a=|\det H|/\|b\times c\|$ and cyclic permutations. Missing images change the local chemical environment even when the physical lattice is unchanged.

### K02 · MatterSim reverses stress when two lattice vectors are exchanged

[PR #200](https://github.com/microsoft/mattersim/pull/200) · [`mat.py`](#run-mat).

On the same water geometry before and after the basis exchange, the x force stayed at −0.00514127 eV/Å. The reported $\sigma_{xx}$ changed from +0.00012314731 to **−0.00012314731 eV/Å³**. The energy-strain derivative was **+0.00012315506** in both bases at strain step 0.001 and +0.00012313003 at 0.002.

[`src/mattersim/forcefield/potential.py:791-813`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/forcefield/potential.py#L791-L813) uses signed determinant for volume, and [`src/mattersim/forcefield/potential.py:840-866`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/forcefield/potential.py#L840-L866) divides the strain gradient by it. Use $|\det H|$ with the ASE stress convention. A sign flip can reverse a lattice-relaxation update.

### K03 · MatterSim wraps a nonperiodic slab coordinate

[PR #182](https://github.com/microsoft/mattersim/pull/182) · [`slab.py`](#run-slab).

For water in a 9 × 9 × 10 Å cell with PBC on x and y only, one H has $z=-0.727$ Å. The legacy converter returned **2 edges and 0 triplets**. ASE gave **6 and 6** at the 5 and 4 Å radii. [`src/mattersim/datasets/utils/converter.py:216-218`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/datasets/utils/converter.py#L216-L218) applies modulo one to all fractional components, moving that H to 9.273 Å on a nonperiodic axis. This displacement removes actual O–H contacts in the tested geometry. Use axis-aware wrapping. The converter emits a deprecation warning and the [calculator’s loader path](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/forcefield/potential.py#L1345-L1361) can use it.

### K04 · OpenADMET isotonic calibration violates scale equivariance

[Issue #516](https://github.com/OpenADMET/openadmet-models/issues/516) · [`calib.py`](#run-calib).

Three Ridge committee members trained on overlapping 100-row ACEH windows starting at rows 0, 30 and 60, using heavy-atom count, polar surface area and ring count. Calibration used rows 160–259 and evaluation used rows 260–299. Rescale every response by ten and repeat. The median raw spread scaled from 0.11706664 to 1.17066637. The calibrated median changed from **0.98841749 to 1.00000000**, versus **9.88417493** required for a standard deviation under this unit change. The maximum discrepancy over 40 test rows was 8.99049 rescaled units.

[`openadmet/models/active_learning/committee.py:92-113`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/active_learning/committee.py#L92-L113) fits a coverage-proportion map. [`openadmet/models/active_learning/committee.py:202-210`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/active_learning/committee.py#L202-L210) and [`openadmet/models/active_learning/committee.py:396-400`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/active_learning/committee.py#L396-L400) apply it to dimensional standard deviations. Uncertainty-based acquisition can saturate at the domain boundary. Apply the map to coverage levels when constructing intervals, or fit a positive scale factor if the required output is a standard deviation.

## 5. Five `verified_clean_control` experiments

### NEG01 · PyG preserves ordinary chemical graphs and batch isolation

[`pg_control.py`](#run-pg_control) and [`dim.py`](#run-dim) · exit 0 · [`torch_geometric/utils/smiles.py:184-231`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/smiles.py#L184-L231), [`torch_geometric/utils/_to_dense_batch.py:11-38`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/utils/_to_dense_batch.py#L11-L38), [`torch_geometric/nn/models/schnet.py:270-310`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/nn/models/schnet.py#L270-L310), [`torch_geometric/nn/models/dimenet.py:672-725`](https://github.com/pyg-team/pytorch_geometric/blob/45d0d08c62e787291af7cb2e107930795e44481f/torch_geometric/nn/models/dimenet.py#L672-L725).

Aspirin, levodopa and sodium acetate returned identical RDKit canonical isomeric SMILES. The dense mask contained 13, 14 and 5 atoms. Sums of atomic numbers from dense tensors, scatter and global addition all equaled the RDKit totals **86, 93, 39**. Two spatially coincident waters in separate graphs produced 8 radius edges at 1.1 Å and 12 directed two-nearest-neighbor edges. Both edge sets exactly matched a SciPy distance calculation with within-batch filtering.

SchNet returned 1.0053871943330874 for one water and agreed within $10^{-15}$ for each copy in a batch. A DimeNet++ model with nonzero output initialization gave −0.17034217408738372, changing by less than $10^{-15}$ after a rigid rotation and translation or batching. These are invariance checks in model output units.

### NEG02 · DeePMD-kit and MatterSim agree with energy derivatives in right-handed cells

[`dp.py`](#run-dp) and [`mat.py`](#run-mat) · exit 0 · [`deepmd/calculator.py:371-410`](https://github.com/deepmodeling/deepmd-kit/blob/ff78ea25652927d55a888ba6c433073aba02a125/deepmd/calculator.py#L371-L410), [`src/mattersim/forcefield/potential.py:791-866`](https://github.com/microsoft/mattersim/blob/65aab86a76f60bce5802f749ca99d5b0dab81a0c/src/mattersim/forcefield/potential.py#L791-L866).

For triclinic periodic OHH we used $F_{1x}=[E(x-h)-E(x+h)]/(2h)$ and $\sigma_{xx}=[E(+\epsilon)-E(-\epsilon)]/(2\epsilon V)$, applying $H'=H\,\mathrm{diag}(1+\epsilon,1,1)$ with fractional positions fixed. Within each engine the same calculator was reused with copied and displaced structures. Force units are eV/Å and stress units are eV/Å³. $h$ is in Å and strain is dimensionless.

| Engine | $h=\epsilon$ numerically | Force | Force by FD | Stress xx | Stress by FD | Net force norm |
|---|---:|---:|---:|---:|---:|---:|
| DeePMD `DP`, float64 | 0.00001 | −0.004749336056 | −0.004749336055 | 0.000038483799 | 0.000038483799 | $8.94\times10^{-19}$ |
| MatterSim, float32 | 0.001 | −0.00514127035 | −0.00514462590 | 0.00012314731 | 0.00012315506 | 0 |

At a second step of 0.000005 the DeePMD force discrepancy remained below $10^{-11}$ eV/Å. Translating atom 1 by the second lattice vector changed its computed energy by 0 eV. The small DeePMD checkpoint emitted a missing exclusion-mask key warning. At step 0.002 MatterSim’s force reference was −0.00513903797 and stress reference was 0.00012313003. Both MatterSim steps agree with the analytic values to better than 0.1% here. These comparisons cover the tested components and do not certify all forces or stresses.

### NEG03 · BioNeMo preserves active residues and padding in the ESM2 dataset

[`bios.py`](#run-bios) · exit 0 · [`interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/dataset.py:43-60`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/interpretability/sparse_autoencoders/recipes/esm2/src/esm2_sae/data/dataset.py#L43-L60).

The bundled ESM2 fast tokenizer and `ProteinDataset` received the first 7 and 11 residues of the [1AVD](https://www.rcsb.org/structure/1AVD) avidin chain at maximum length 16. The decoded interiors were exactly `ARKCSLT` and `ARKCSLTGKWT`. Attention-mask sums were **9 and 13**, matching the two sequences plus two special tokens each. All seven and three inactive slots, respectively, held the tokenizer’s pad ID. This control ends at the dataset output.

### NEG04 · PLINDER preserves ligand geometry, symmetry, contacts and steric rejection

[`pl_neg.py`](#run-pl_neg), [`pose.py`](#run-pose), [`pose_shift.py`](#run-pose_shift) and [`pb.py`](#run-pb) · exit 0 · [`src/plinder/eval/commands.py:46-89`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/eval/commands.py#L46-L89), [`src/plinder/eval/commands.py:92-147`](https://github.com/plinder-org/plinder/blob/177c0bdaf12e909e16c3db602ba0c9b4794c88c1/src/plinder/eval/commands.py#L92-L147).

For the 1AVD avidin–biotin fixture, `prepare_prediction` recovered 16 ligand heavy atoms and 1,928 receptor atoms. The direct mmCIF-to-SDF RMSD was 0 Å. The model and reference used the same prepared receptor. OpenStructure ran in fault-tolerant mode because the fixture lacked complete entity/sequence metadata for chain `2.A`. It fell back to sequence identity for chain grouping. Both chains mapped to themselves and ligand coverage was 1.

| Biotin perturbation | OST binding-site RMSD (Å) | RDKit symmetry-aware RMSD (Å) | Contact count | OST lDDT-PLI | Independent score |
|---|---:|---:|---:|---:|---:|
| None | 0.00000103 | 0 | 595 | 1 | 1 |
| Translate x by 0.3 Å | 0.29999992 | 0.3 | 629 | 1 | 1 |
| Translate x by 1.4 Å | 1.39999974 | 1.4 | 718 | 0.73467964 | 0.73467967 |
| Exchange terminal O positions | 0.00000103 | 0 | 595 | 1 | 1 after symmetry mapping |

The uncorrected atom-order RMSD for the O exchange was 0.79349008 Å. The binding-site backbone RMSD was approximately $1.28\times10^{-6}$ Å and lDDT-LP was 1. For the translations, SciPy enumerated ligand–receptor pairs with either distance below 6 Å. For each pair the reference averages $\mathbf1(|d'-d|<t)$ over $t=0.5,1,2,4$ Å and then over all pairs. Restoring the O permutation recovers the original reference distances.

A separate perturbation brought the closest ligand atom onto its closest receptor partner. The independent minimum distance fell from 2.474309 Å to $9.25\times10^{-7}$ Å after serialization. The PoseBusters protein-distance and volume-overlap checks both switched from pass to fail. Reported protein pair clashes rose from **0 to 27**. The independent test establishes the overlap and rejection, without assuming a particular count for all radii.

### NEG05 · OpenADMET recovers masked regression and rank metrics, AUROC and cluster separation

[`reg.py`](#run-reg), [`rmse.py`](#run-rmse) and [`cluster.py`](#run-cluster) · exit 0 · [`openadmet/models/eval/regression.py:191-212`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/regression.py#L191-L212), [`openadmet/models/eval/uncertainty.py:143-161`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/uncertainty.py#L143-L161), [`openadmet/models/eval/classification.py:112-144`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/eval/classification.py#L112-L144), [`openadmet/models/split/cluster.py:70-78`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/cluster.py#L70-L78), [`openadmet/models/split/cluster.py:143-173`](https://github.com/OpenADMET/openadmet-models/blob/82d02c53ad550094014746cc64e5573f76e69a18/openadmet/models/split/cluster.py#L143-L173).

Use the first 400 CYP rows. For a finite label $y_{it}$, set $\hat y_{it}=y_{it}+0.35\cos(i)$ and impute 5 before adding the same offset at missing labels. This deterministic construction tests each task’s own mask. RMSE came from `UncertaintyMetrics` with a constant 0.3 spread. The remaining point statistics came from `RegressionMetrics`.

| Target | Finite labels | MSE | RMSE | MAE | $R^2$ | Spearman ρ | Kendall τ-b |
|---|---:|---:|---:|---:|---:|---:|---:|
| CYP3A4 | 272 | 0.06153419 | 0.24806086 | 0.22498898 | 0.85893322 | 0.89624140 | 0.73311240 |
| CYP2C9 | 167 | 0.06120004 | 0.24738641 | 0.22330653 | 0.85251089 | 0.89701273 | 0.73178067 |

The five `RegressionMetrics` values differed from NumPy and SciPy by at most $1.12\times10^{-16}$ on either task. RMSE agrees with the square root of the masked mean squared residual at the displayed precision. On CYP2C9, binarize at the observed median and score with $\operatorname{logistic}(\hat y-6)$. AUROC **0.9417433831990794** exactly matched the proportion of positive–negative pairs correctly ordered, counting ties as half. The 24 bootstrap resamples serve only to exercise the interface. No interval-coverage claim follows.

As a partition check, Butina clustering of the first 300 ACEH rows gave 77 clusters and 210/29/61 rows. All three cluster-set intersections were empty. Every row ID appeared exactly once with its original SMILES. The size warning correctly flagged the one-row deviations. This control tests group integrity separately from P14–P15.

## 6. Scope and reproducibility

**Boundary of inference.** The most direct evidence concerns exact identity, row or group membership, finite differences and dimensionless statistics. P03 and P06 test the information retained by a particular feature schema and a quota policy. P09 assumes a fixed requested sample count with redistribution. P11 concerns downstream reuse of a caller-owned object. Which of these limits matters depends on the workflow. Neither clinical activity nor production model quality was estimated. The split module at this revision exposed shuffle, scaffold, perimeter, maximum-dissimilarity and cluster classes. We did not identify a dedicated temporal splitter there. No result is claimed for temporal splitting, GPU execution, MolMIM inference or every module in the six repositories.

**Separate ESM2 packing diagnostic, excluded from the count.** [`packing.py`](#run-packing) completed with exit 0 on the unedited definitions of the CPU collator and two helper functions extracted by Python’s AST. The full module imports Transformer Engine and was not run end to end. For effective lengths 9 and 13, unpadded inputs gave 22 tokens and cumulative offsets `[0,9,22]`. Right padding each input to 16 gave 22 tokens but offsets `[0,16,32]` and 32 position IDs. [`models/esm2/collator.py:162-177`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/models/esm2/collator.py#L162-L177) filters token tensors using the attention mask. [`models/esm2/collator.py:706-728`](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/76c5c68bd73ca4cd2eae973c0bd6ad24b8cc8db7/models/esm2/collator.py#L706-L728) derives metadata from raw lengths. Computing offsets and positions from the same active-token mask would reconcile them. An invalid boundary can mix sequence metadata, but no downstream attention output was measured. Searches for `DataCollatorWithFlattening`, `cu_seq_lens` and `padding` found [PR #1765](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/pull/1765) about context-parallel divisibility and [issue #1561](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/issues/1561) about throughput accounting. Neither describes this exact input case.

**Software.** Python 3.12.13, PyTorch 2.11.0 on CPU, pyg-lib 0.7.0, torch-scatter 2.1.2 and torch-sparse 0.6.18 CPU wheels, NumPy 2.3.5, SciPy 1.18.1, RDKit 2026.09.3, ASE 3.30.0, Biopython 1.89, Biotite 2.0.0, Transformers 4.57.3, pandas 3.1.2, PyArrow 27.0.0, scikit-learn 1.10.0, splito 0.1.4, datamol 0.13.0, uncertainty-toolbox 0.1.1, PoseBusters 0.7.1 and OpenStructure 2.12.0. The Butina run used the [dependency revision pinned by OpenADMET](https://github.com/PatWalters/useful_rdkit_utils/tree/1057ec09a6d55768ecbfa0bfe4f0d3ef3f20163f). For OpenStructure a headless launcher omitted GUI, graphics and image imports and dispatched the original comparison action. No scoring code was changed.

**Replay.** The appendix gives the final scripts in dependency order. In a new disposable run directory, make the six pinned repositories available to Python, including the ESM2 recipe’s `src` tree, MatterSim’s compiled CPU extension and the PyG CPU extensions. For fixtures, `sources` in the code denotes a portable collection of checkout names. The three names used there are `openadmet-models`, `plinder` and `bionemo-framework`. Make OpenStructure’s `ost` command available for the two comparison scripts. Use a fresh Python process per script and keep the working directory common. Run `fasta.py` before `sampling.py` and `bios.py`. Keep `mg.py` and `pl_neg.py` importable by their companion scripts. The checkouts need only read access. The scripts create small output files in the run directory.

The following optional driver extracts the program blocks from this report and runs them in order. It uses exclusive creation to avoid overwriting an existing program. It presumes the pinned source and dependency setup just described. The final replication exercised each listed program individually, with return codes recorded by the launcher.

~~~python
import os, re, subprocess, sys
from pathlib import Path

env = os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1",
           OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           DP_INTRA_OP_PARALLELISM_THREADS="1", DP_INTER_OP_PARALLELISM_THREADS="1",
           LOKY_MAX_CPU_COUNT="2", HF_HUB_OFFLINE="1", WANDB_MODE="disabled",
           MPLBACKEND="Agg")
report = Path(sys.argv[1]).read_text(encoding="utf-8")
blocks = re.findall(r"<!-- cpu-program ([a-z0-9_]+\.py) -->\n~~~python\n(.*?)\n~~~", report, re.S)
assert len(blocks) == 30
for name, code in blocks:
    with open(name, "x", encoding="utf-8") as out:
        out.write(code + "\n")
    subprocess.run([sys.executable, name], check=True, env=env)
~~~

## 7. Cleanup record

**Removed and verified absent.** The designated remote workspace `$WORKDIR` was cleared during concurrent work after the measurements were captured. It was already absent when this run reached cleanup. The final idempotent removal returned 0. A separate fresh SSH connection with connection sharing disabled checked `test ! -e "$workdir" && test ! -L "$workdir"` against the requested location. Both tests passed with exit code 0 at **2026-12-31 10:13:55 UTC** on the remote clock. No directory entry or dangling symlink remained.

## Appendix. CPU reproduction programs

Each disclosure contains the program used for the indicated comparisons. The exit code is the interpreter’s status, independent of the observed scientific difference.

<a id="run-stereo_set"></a>
<details>
<summary><strong>stereo_set.py</strong> · P01, P02 · exit 0</summary>

<!-- cpu-program stereo_set.py -->
~~~python
import pandas as pd, numpy as np, torch
from rdkit import Chem
from torch_geometric.utils import from_smiles,to_rdmol,to_smiles
x=pd.read_csv('sources/openadmet-models/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv')
y=x.iloc[:500]
z=y[y.OPENADMET_SMILES.str.contains('@') & ~y.OPENADMET_SMILES.str.contains(r'[/\\]')]
print(len(x),len(z))
n=k=t=0
for i,s in z.OPENADMET_SMILES.items():
 a=Chem.MolFromSmiles(s)
 b=to_rdmol(from_smiles(s))
 def tags(m): return dict(Chem.FindMolChiralCenters(m,force=True,includeUnassigned=False))
 ta,tb=map(tags,(a,b))
 bad=[j for j in ta if j in tb and ta[j]!=tb[j]]
 if bad:
  if not n:
   j=bad[0]
   print(i,x.iloc[i].OPENADMET_INCHIKEY,s,ta,tb,j,[[v.GetIdx() for v in m.GetAtomWithIdx(j).GetNeighbors()] for m in [a,b]])
  n+=1;k+=len(bad)
 t+=len(ta)
 assert Chem.MolToSmiles(a,False)==Chem.MolToSmiles(b,False)
print('molecules/centers/total',n,k,t)
for s in [r'CC/C(=C(\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1',r'CC/C(=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1']:
 for m in [Chem.MolFromSmiles(s),to_rdmol(from_smiles(s))]:
  b=m.GetBondBetweenAtoms(2,3)
  i,j=b.GetStereoAtoms()
  print(str(b.GetStereo()),[i,2,3,j],len({i,2,3,j}),Chem.MolToSmiles(m),Chem.MolToInchiKey(m))
~~~

</details>

<a id="run-isotope"></a>
<details>
<summary><strong>isotope.py</strong> · P03 · exit 0</summary>

<!-- cpu-program isotope.py -->
~~~python
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt as mass
from torch_geometric.utils import from_smiles,to_rdmol
import torch
s='[Na+].[131I-]'
d=from_smiles(s)
stable=from_smiles('[Na+].[I-]')
print(torch.equal(d.x,stable.x),torch.equal(d.edge_index,stable.edge_index),torch.equal(d.edge_attr,stable.edge_attr))
for m in [Chem.MolFromSmiles(s),to_rdmol(d)]: print(Chem.MolToSmiles(m),mass(m))
~~~

</details>

<a id="run-molecule"></a>
<details>
<summary><strong>molecule.py</strong> · P04 · exit 0</summary>

<!-- cpu-program molecule.py -->
~~~python
from pathlib import Path
from tempfile import TemporaryDirectory
from torch_geometric.datasets import MoleculeNet
import csv,io
text='smiles,activity,HIV_active\nCC(=O)Oc1ccccc1C(=O)O,CI,0\nCC(=O)Nc1ccc(O)cc1,CA,1'
for end in ['', '\n']:
 with TemporaryDirectory() as d:
  p=Path(d)/'hiv/raw/HIV.csv'
  p.parent.mkdir(parents=True)
  p.write_text(text+end)
  ds=MoleculeNet(d,'HIV')
  print(len(list(csv.DictReader(io.StringIO(p.read_text())))),len(ds),[float(g.y.item()) for g in ds])
~~~

</details>

<a id="run-devi"></a>
<details>
<summary><strong>devi.py</strong> · P05 · exit 0</summary>

<!-- cpu-program devi.py -->
~~~python
import copy,numpy as np,torch
from deepmd.pt.model.model import get_model
from deepmd.pt.train.wrapper import ModelWrapper
from deepmd.infer.deep_pot import DeepPot
from deepmd.infer.model_devi import calc_model_devi
torch.manual_seed(19)
cfg=dict(type_map=['O','H'],descriptor=dict(type='se_atten',sel=20,rcut_smth=.5,
 rcut=4.,neuron=[6,12,24],axis_neuron=4,attn=16,attn_layer=1,attn_dotr=True,
 attn_mask=False,type_one_side=True,set_davg_zero=True,seed=1),
 fitting_net=dict(neuron=[8,8],resnet_dt=True,seed=1))
m=get_model(copy.deepcopy(cfg)).double()
def checkpoint(path):
 torch.save(ModelWrapper(m,model_params=copy.deepcopy(cfg)).state_dict(),path)
 return DeepPot(path)
a=checkpoint('one.pt')
cfg['type_map']=['H','O']
m.change_type_map(cfg['type_map'])
b=checkpoint('two.pt')
x=np.array([[[0.,0,0],[.9572,0,0],[-.24,.927,0]]])
t=np.array([0,1,1])
first=a.eval(x,None,t)
second=b.eval(x,None,1-t)
print(a.get_type_map(),b.get_type_map())
print('remapped max differences E F V',*[float(abs(v-w).max()) for v,w in zip(first,second)])
print('devi maxF E',calc_model_devi(x,None,t,[a,b])[0,[4,7]].tolist())
~~~

</details>

<a id="run-nlist"></a>
<details>
<summary><strong>nlist.py</strong> · P06 · exit 0</summary>

<!-- cpu-program nlist.py -->
~~~python
import numpy as np,torch
from deepmd.pt.utils.nlist import build_neighbor_list as pt
from deepmd.dpmodel.neighbor.nlist import build_neighbor_list as dp
xyz=np.array([[0.,0,0],[.957,0.,0],[-.24,.927,0],[2.78,0,0],[2.54,.927,0],[3.737,0,0]])
t=np.array([[0,1,1,0,1,1]])
x=xyz.reshape(1,-1)
for f in [dp,pt]:
 a,b=(x,t) if f is dp else (torch.tensor(x),torch.tensor(t))
 print(f.__module__,f(a,b,6,3.1,[1,1],distinguish_types=True)[0,0].tolist())
dist=np.linalg.norm(xyz-xyz[0],axis=1)
print('nearest', [next(int(i) for i in dist.argsort() if 0<dist[i]<3.1 and t[0,i]==k) for k in [0,1]])
~~~

</details>

<a id="run-fasta"></a>
<details>
<summary><strong>fasta.py</strong> · P07 · exit 0</summary>

<!-- cpu-program fasta.py -->
~~~python
from esm2_sae.data.fasta import shard_fasta
from pathlib import Path
from Bio import SeqIO
import contextlib,io
root=Path('sources/plinder/tests/test_data')
seqs=list(dict.fromkeys(str(x.seq) for p in sorted(root.glob('*/**/sequences.fasta')) for x in SeqIO.parse(p,'fasta')))[:6]
f=Path('batch.fa')
f.write_text(''.join(f'>p{i}\n{s}\n' for i,s in enumerate(seqs,1)))
for limit in [1,3]:
 out=Path(f'shards{limit}')
 with contextlib.redirect_stdout(io.StringIO()):
  n=shard_fasta(f,out,proteins_per_shard=2,max_open_files=limit)
 print(limit,[[x.id for x in SeqIO.parse(out/f'shard_{i}.fasta','fasta')] for i in range(n)])
~~~

</details>

<a id="run-sampling"></a>
<details>
<summary><strong>sampling.py</strong> · P08 · exit 0</summary>

<!-- cpu-program sampling.py -->
~~~python
from esm2_sae.data.fasta import sample_proteins_from_fasta as sample
from pathlib import Path
from Bio import SeqIO
import random
seqs=[str(x.seq) for x in SeqIO.parse("batch.fa","fasta")][:4]
text="\n".join(f">p{i}\n{s}" for i,s in enumerate(seqs,1))
for end in ['', '\n']:
 Path('pool.fa').write_text(text+end)
 random.seed(2)
 sample('pool.fa','sample.fa',3)
 print([(r.id,len(r.seq)) for r in SeqIO.parse('sample.fa','fasta')])
~~~

</details>

<a id="run-bios"></a>
<details>
<summary><strong>bios.py</strong> · P09, NEG03 · exit 0</summary>

<!-- cpu-program bios.py -->
~~~python
from esm2_sae.data.fasta import read_fasta, sample_sequences
from esm2_sae.data.dataset import ProteinDataset
from transformers import PreTrainedTokenizerFast
from Bio import SeqIO
from pathlib import Path
paths=sorted(Path('sources/plinder/tests/test_data').glob('*/**/sequences.fasta'))
seqs=[(p.parent.name, str(x.seq)) for p in paths for x in SeqIO.parse(p,'fasta')]
print([(s[:4],len(x)) for s,x in seqs])
records=read_fasta('batch.fa')
print('stratified',len(records),[x.length for x in records],[x.id for x in sample_sequences(records,4,seed=2,stratify_by_length=True)])
t=PreTrainedTokenizerFast.from_pretrained('sources/bionemo-framework/models/esm2/esm_fast_tokenizer')
seq=str(SeqIO.read('sources/plinder/tests/test_data/reconstructed_systems/1avd__1__1.A__1.C/sequences.fasta','fasta').seq)
ds=ProteinDataset([seq[:7],seq[:11]],t,max_length=16)
for r in ds:
 active=r['input_ids'][r['attention_mask'].bool()]
 print(r['sequence'],active.tolist(),''.join(t.convert_ids_to_tokens(active[1:-1])),r['attention_mask'].sum().item(),(r['input_ids'][~r['attention_mask'].bool()]==t.pad_token_id).all().item())
~~~

</details>

<a id="run-worker_water"></a>
<details>
<summary><strong>worker_water.py</strong> · P10 · exit 0</summary>

<!-- cpu-program worker_water.py -->
~~~python
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from mattersim.datasets.utils.build import build_dataloader
import numpy as np
from scipy.spatial.distance import cdist
a=Atoms('OH2OH2',positions=[[0.,0,0],[.9572,0,0],[-.24,.927,0],[2.9,0,0],[3.8572,0,0],[2.66,.927,0]],cell=[16,16,16],pbc=True)
a.positions+=4
a.calc=SinglePointCalculator(a,energy=-28.,forces=np.zeros((6,3)),stress=np.zeros(6))
for n in (0,1):
 b=next(iter(build_dataloader([a],energies=[-28.2],forces=[np.zeros((6,3))],stresses=[np.eye(3)],cutoff=2.5,threebody_cutoff=2.0,multiprocessing=n)))
 print(n,b.energy.item(),b.stress[0,0,0].item(),b.num_bonds.item(),b.num_three_body.item())
d=cdist(a.positions,a.positions);np.fill_diagonal(d,np.inf)
for r,t in [(2.5,2.),(5.,4.)]:
 k=(d<t).sum(1);print(r,t,(d<r).sum(),k@(k-1))
~~~

</details>

<a id="run-thread"></a>
<details>
<summary><strong>thread.py</strong> · P11 · exit 0</summary>

<!-- cpu-program thread.py -->
~~~python
from ase import Atoms
from mattersim.datasets.utils.build import build_dataloader
from ase.calculators.singlepoint import SinglePointCalculator
import numpy as np
for n in (0,1):
 a=Atoms('OH2',positions=[[0.,0,0],[.9572,0,0],[-.24,.927,0]],pbc=False)
 a.calc=SinglePointCalculator(a,energy=-14.)
 print('initial',n,a.get_distance(0,2),a.pbc,a.cell.lengths(),a.calc.check_state(a))
 b=next(iter(build_dataloader([a],only_inference=True,multithreading=n)))
 print('caller',a.get_distance(0,2),a.pbc,a.cell.lengths(),a.calc.check_state(a),a.get_distance(0,2,mic=True))
~~~

</details>

<a id="run-cross"></a>
<details>
<summary><strong>cross.py</strong> · P12 · exit 0</summary>

<!-- cpu-program cross.py -->
~~~python
import pandas as pd
from pathlib import Path
from plinder.core.release import PlinderRelease
from plinder.core.scores import cross_ligand_chemical_similarity as cross
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator as fg
r=PlinderRelease(data_dir=Path('mini'))
s=r.path('ligand_scores')
s.mkdir(parents=True,exist_ok=True)
r.path('annotation_table').parent.mkdir(parents=True,exist_ok=True)
metric='tanimoto_similarity_ecfp4_1024'
f=fg.GetMorganGenerator(radius=2,fpSize=1024)
m=['CC(=O)Oc1ccccc1C(=O)O','COC(=O)c1ccccc1O','O=C(O)c1ccccc1O','COC(=O)c1ccccc1OC(C)=O']
fps=[f.GetFingerprint(Chem.MolFromSmiles(v)) for v in m]
def run(ids,qs,ts,rows):
 pd.DataFrame(dict(system_id=ids,ligand_smiles_id=range(4))).to_parquet(r.path('annotation_table'))
 values=[(a,b,round(100*DataStructs.TanimotoSimilarity(fps[a],fps[b]))) for a,b in rows]
 pd.DataFrame(values,columns=['query_ligand_id','target_ligand_id',metric]).to_parquet(s/'part.parquet')
 actual=cross(query_ligands=qs,target_ligands=ts,release=r).set_index('system_id')[metric].to_dict()
 expected={}
 for i,j,v in values:
  q=ids[i if i in qs else j]
  expected[q]=max(expected.get(q,0),v)
 print(values,actual,expected)
run(['A','B','C','D'],[2],[0],[(0,2)])
run(['A','B','C','D'],[0,1],[2],[(0,2),(1,2)])
run(['A','B','C','D'],[0],[2,3],[(0,2),(0,3)])
m[2],m[3]=m[3],m[2]
fps[2],fps[3]=fps[3],fps[2]
run(['A','B','D','C'],[0],[2,3],[(0,2),(0,3)])
~~~

</details>

<a id="run-mg"></a>
<details>
<summary><strong>mg.py</strong> · P13 input · exit 0</summary>

<!-- cpu-program mg.py -->
~~~python
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from plinder.eval.inputs import prepare_prediction
from biotite.structure.info import residue
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
p=next(Path('sources/plinder/tests/test_data/system_instance_dataframe').rglob('2Y4I*/system.cif'))
d=MMCIF2Dict(str(p))
print('charge field', '_atom_site.pdbx_formal_charge' in d)
x=prepare_prediction(p,Path('mg'))
a=Chem.MolFromMolFile(str(x.ligands['1.F']))
print('SDF',Chem.MolToSmiles(a),Chem.GetFormalCharge(a),CalcMolFormula(a))
print('CCD',residue('MG').charge.tolist(),residue('MG').element.tolist())
~~~

</details>

<a id="run-mg2"></a>
<details>
<summary><strong>mg2.py</strong> · P13 · exit 0</summary>

<!-- cpu-program mg2.py -->
~~~python
from mg import *
import biotite.structure.io.pdbx as pdbx
c=pdbx.CIFFile.read(p)
a=next(iter(c.values()))['atom_site']
a['pdbx_formal_charge']=['2' if s=='1.F' else '?' for s in a['label_asym_id'].as_array(str)]
c.write('annotated.cif')
xx=prepare_prediction(Path('annotated.cif'),Path('annotated'))
m=Chem.MolFromMolFile(str(xx.ligands['1.F']))
print('explicit charge',Chem.MolToSmiles(m),Chem.GetFormalCharge(m))
~~~

</details>

<a id="run-split2"></a>
<details>
<summary><strong>split2.py</strong> · P14, P15 · exit 0</summary>

<!-- cpu-program split2.py -->
~~~python
import pandas as pd,numpy as np
from splito._scaffold_split import get_scaffold
from openadmet.models.split.scaffold import ScaffoldSplitter
from sklearn.model_selection import GroupShuffleSplit
d=pd.read_csv('sources/openadmet-models/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv').iloc[:300]
x=d.OPENADMET_SMILES.to_numpy()
g=np.array(list(map(get_scaffold,x)))
print('groups',len(set(g)))
for seed in (42,1,2,3,4):
 sp=ScaffoldSplitter(train_size=.7,val_size=.1,test_size=.2,random_seed=seed)
 a,b,c,i,j,k,_=sp.split(x,np.arange(len(x)))
 _,t=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=seed).split(x,groups=g))
 _,u=next(GroupShuffleSplit(n_splits=1,test_size=60,random_state=seed).split(x,groups=g))
 print(seed,len(a),len(b),len(c),len(set(g[k])),len(set(g[t])),len(t),np.array_equal(k,u),len(set(g[i])&set(g[j])),sum(s in set(g[i]) for s in g[j]),len(set(g[i])&set(g[k])))
from collections import defaultdict
dct=defaultdict(list)
for ii,s in enumerate(g): dct[s].append(ii)
idx=np.array([n for ids in dct.values() if len(ids)>=2 for n in ids[:2]])
a,b,c,*_=ScaffoldSplitter().split(x[idx],y=idx)
print('balanced',len(idx),len(set(g[idx])),len(a),len(c))
~~~

</details>

<a id="run-cv"></a>
<details>
<summary><strong>cv.py</strong> · P16 · exit 0</summary>

<!-- cpu-program cv.py -->
~~~python
from openadmet.models.eval.cross_validation import SKLearnRepeatedKFoldCrossValidation as CV,repeated_group_k_fold
from types import SimpleNamespace
from sklearn.linear_model import Ridge
from sklearn.base import clone
import pandas as pd,numpy as np
d=pd.read_csv('sources/openadmet-models/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv').iloc[:120]
X=d.OPENADMET_SMILES.str.len().to_numpy(dtype=float)[:,None]
y=d.pchembl_value_mean.to_numpy()
model=SimpleNamespace(estimator=Ridge())
pred=model.estimator.fit(X,y).predict(X)
cv=CV()
v=cv.evaluate(model=model,X_train=X,y_train=y,y_true=y,y_pred=pred,X_all=X,y_all=y)['task_0']
ref=[]
for a,b in zip(*repeated_group_k_fold(X,y,np.arange(len(y)),5,1,42)):
 p=clone(model.estimator).fit(X[a],y[a]).predict(X[b])
 ref.append(np.abs(y[b]-p).sum()/np.abs(y[b]-y[b].mean()).sum())
print('RAE',v['rae']['value'],v['rae']['mean'],np.mean(ref),ref)
~~~

</details>

<a id="run-pbc"></a>
<details>
<summary><strong>pbc.py</strong> · K01 · exit 0</summary>

<!-- cpu-program pbc.py -->
~~~python
import numpy as np,torch,itertools
from deepmd.pt.utils.nlist import extend_input_and_build_neighbor_list as pt
from deepmd.dpmodel.neighbor.nlist import extend_input_and_build_neighbor_list as dp
x=np.array([[.3,1.,1.],[5.3428,1.,1.],[.54,1.927,1.]])
t=np.array([[0,1,1]])
H=np.array([[6.,0,0],[.7,6.,0],[.3,.4,6.]])
for h in (H,H[[1,0,2]]):
 edges=sorted((i,j) for i,j in itertools.permutations(range(3),2) if min(np.linalg.norm(x[i]-x[j]+k@h) for k in np.array(list(itertools.product(range(-1,2),repeat=3))))<2.)
 print('ref',np.linalg.det(h),edges)
 for f in [pt,dp]:
  c,z,b=x.reshape(1,-1),t,h.reshape(1,9)
  if f==pt:c,z,b=map(torch.tensor,(c,z,b))
  coords,_,m,n=f(c,z,2.,[8],mixed_types=True,box=b)
  print(f.__module__,[(i,int(m[0,k])) for i,row in enumerate(n[0]) for k in row if k>=0])
~~~

</details>

<a id="run-mat"></a>
<details>
<summary><strong>mat.py</strong> · K02, NEG02 · exit 0</summary>

<!-- cpu-program mat.py -->
~~~python
import torch,numpy as np
from ase import Atoms
from mattersim.forcefield.potential import Potential,MatterSimCalculator,M3Gnet
torch.manual_seed(7)
pot=Potential(M3Gnet(num_blocks=2,units=32,device='cpu'),device='cpu')
calc=MatterSimCalculator(potential=pot,device='cpu')
a=Atoms('OH2',positions=[[1.,1.,1.],[1.9572,1,1],[.76,1.927,1]],cell=[[5.4,0,0],[.9,5.3,0],[.5,.4,5.2]],pbc=True)
a.calc=calc
def fd(a,h):
 def energy(dx=0.,eps=0.):
  b=a.copy()
  b.positions[1,0]+=dx
  b.set_cell(b.cell.array@np.diag([1+eps,1.,1.]),scale_atoms=True)
  b.calc=a.calc
  return float(b.get_potential_energy())
 f=a.get_forces()
 s=a.get_stress()
 ref_f=(energy(-h)-energy(h))/(2*h)
 ref_s=(energy(eps=h)-energy(eps=-h))/(2*h*a.get_volume())
 print('Fx,FD',float(f[1,0]),ref_f,'Sxx,FD',float(s[0]),ref_s,'net',float(np.linalg.norm(f.sum(0))))
fd(a,1e-3)
fd(a,2e-3)
a.set_cell(a.cell.array[[1,0,2]])
fd(a,1e-3)
fd(a,2e-3)
~~~

</details>

<a id="run-slab"></a>
<details>
<summary><strong>slab.py</strong> · K03 · exit 0</summary>

<!-- cpu-program slab.py -->
~~~python
import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list
from mattersim.datasets.utils.converter import GraphConverter
a=Atoms('OH2',positions=[[1.,1.,.2],[1.9572,1.,.2],[.76,1.,-.727]],
        cell=[9,9,10],pbc=[True,True,False])
i=neighbor_list('i',a,5.)
n=np.bincount(neighbor_list('i',a,4.),minlength=3)
b=GraphConverter().convert(a.copy())
print('edges triples',b.num_bonds,b.num_three_body,'reference',len(i),int(n@(n-1)))
~~~

</details>

<a id="run-calib"></a>
<details>
<summary><strong>calib.py</strong> · K04 · exit 0</summary>

<!-- cpu-program calib.py -->
~~~python
import numpy as np,pandas as pd
from openadmet.models.active_learning.committee import CommitteeRegressor
from openadmet.models.eval.uncertainty import UncertaintyMetrics
from sklearn.linear_model import Ridge
from sklearn.multioutput import MultiOutputRegressor
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
x=pd.read_csv('sources/openadmet-models/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv').iloc[:300]
m=[Chem.MolFromSmiles(s) for s in x.OPENADMET_SMILES]
X=np.array([[a.GetNumHeavyAtoms(),rdMolDescriptors.CalcTPSA(a),rdMolDescriptors.CalcNumRings(a)] for a in m])
y=x.pchembl_value_mean.to_numpy()[:,None]
for scale in (1.,10.):
 models=[MultiOutputRegressor(Ridge(alpha=1.)).fit(X[k:k+100],scale*y[k:k+100]) for k in (0,30,60)]
 c=CommitteeRegressor.from_models(models)
 p,s=c.predict(X[160:],return_std=True)
 print('shapes',p.shape,s.shape)
 c.calibrate_uncertainty(X[160:260],scale*y[160:260])
 mu,t=c.predict(X[260:],return_std=True)
 print(scale,'raw',np.median(s[-40:]),'reported',np.median(t),'ratios',t[:3].ravel())
 if scale==1:
  a=t.copy()
 else: print('max unit discrepancy',np.max(abs(t-10*a)))
~~~

</details>

<a id="run-pg_control"></a>
<details>
<summary><strong>pg_control.py</strong> · NEG01 · exit 0</summary>

<!-- cpu-program pg_control.py -->
~~~python
import torch
import numpy as np
from torch_geometric.utils import from_smiles,to_rdmol,to_dense_batch,scatter
from torch_geometric.nn import radius_graph, knn_graph,global_add_pool,SchNet
from torch_geometric.data import Batch
from rdkit import Chem
from scipy.spatial.distance import cdist
s=['CC(=O)Oc1ccccc1C(=O)O','N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O','CC(=O)[O-].[Na+]']
ms=list(map(Chem.MolFromSmiles,s))
gs=list(map(from_smiles,s))
print([Chem.MolToSmiles(to_rdmol(g))==Chem.MolToSmiles(m) for g,m in zip(gs,ms)])
b=Batch.from_data_list(gs)
z=b.x[:,:1]
v,mask=to_dense_batch(z,b.batch)
print(mask.sum(1).tolist(),v.sum(1).view(-1).tolist(),scatter(z,b.batch,dim=0,reduce='sum').flatten().tolist(),global_add_pool(z,b.batch).flatten().tolist(),[sum(a.GetAtomicNum() for a in m.GetAtoms()) for m in ms])
p=torch.tensor([[0.,0,0],[.9572,0,0],[-.24,.927,0]],dtype=torch.float64).repeat(2,1)
batch=torch.arange(2).repeat_interleave(3)
d=cdist(p,p)
for edges,r in [(radius_graph(p,1.1,batch),1.1),(knn_graph(p,2,batch),2.)]:
 ref={(i,j) for i in range(6) for j in range(6) if i!=j and i//3==j//3 and d[i,j]<r}
 print(len(ref),len(ref.symmetric_difference(map(tuple,edges.T.tolist()))))
torch.manual_seed(7)
m=SchNet(hidden_channels=32,num_filters=32,num_interactions=2,num_gaussians=16,cutoff=4.).double().eval()
z=torch.tensor([8,1,1]*2)
print(m(z,p,batch).tolist(),m(z[:3],p[:3]).tolist())
~~~

</details>

<a id="run-dim"></a>
<details>
<summary><strong>dim.py</strong> · NEG01 · exit 0</summary>

<!-- cpu-program dim.py -->
~~~python
import torch, numpy as np
from torch_geometric.nn.models.dimenet import DimeNetPlusPlus
torch.manual_seed(15)
m=DimeNetPlusPlus(16,1,1,8,4,16,3,4,cutoff=4.,output_initializer='glorot_orthogonal').double().eval()
z=torch.tensor([8,1,1])
x=torch.tensor([[0.,0,0],[.9572,0,0],[-.24,.927,0]],dtype=torch.float64)
R=torch.tensor([[0.,1,0],[-1,0.,0],[0,0,1.]],dtype=x.dtype)
print(m(z,x).detach().tolist(),m(z,x@R+2.).detach().tolist(),m(z.repeat(2),x.repeat(2,1),torch.arange(2).repeat_interleave(3)).detach().tolist())
~~~

</details>

<a id="run-dp"></a>
<details>
<summary><strong>dp.py</strong> · NEG02 · exit 0</summary>

<!-- cpu-program dp.py -->
~~~python
import copy, torch, numpy as np
from ase import Atoms
from deepmd.pt.model.model import get_model
from deepmd.pt.train.wrapper import ModelWrapper
from deepmd.calculator import DP
torch.manual_seed(17)
cfg=dict(type_map=['O','H'],descriptor=dict(type='se_e2_a',sel=[12,16],
 rcut_smth=.5,rcut=4.,neuron=[6,12],axis_neuron=4,seed=1),
 fitting_net=dict(neuron=[8,8],resnet_dt=True,seed=1))
model=get_model(copy.deepcopy(cfg)).double()
torch.save(ModelWrapper(model,model_params=cfg).state_dict(),'water.pt')
calc=DP(model='water.pt',nlist_backend='native')
a=Atoms('OH2',positions=[[.3,1,1],[1.2572,1,1],[.06,1.927,1]],cell=[[5.,0,0],[1.,5.,0],[.3,.7,5.]],pbc=True)
a.calc=calc
def fd(a,h):
 def energy(dx=0.,eps=0.):
  b=a.copy()
  b.positions[1,0]+=dx
  b.set_cell(b.cell.array@np.diag([1+eps,1.,1.]),scale_atoms=True)
  b.calc=a.calc
  return float(b.get_potential_energy())
 f=a.get_forces()
 s=a.get_stress()
 ref_f=(energy(-h)-energy(h))/(2*h)
 ref_s=(energy(eps=h)-energy(eps=-h))/(2*h*a.get_volume())
 print('Fx,FD',float(f[1,0]),ref_f,'Sxx,FD',float(s[0]),ref_s,'net',float(np.linalg.norm(f.sum(0))))
fd(a,1e-5)
fd(a,5e-6)
e=a.get_potential_energy()
a.positions[1]+=a.cell[1]
print('image delta',float(a.get_potential_energy()-e))
~~~

</details>

<a id="run-pl_neg"></a>
<details>
<summary><strong>pl_neg.py</strong> · NEG04 input · exit 0</summary>

<!-- cpu-program pl_neg.py -->
~~~python
from pathlib import Path
from plinder.eval.inputs import prepare_prediction
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
s=Path('sources/plinder/tests/test_data/reconstructed_systems/1avd__1__1.A_2.A__1.D')
p=prepare_prediction(s/'system.cif',Path('avi'))
m=Chem.MolFromMolFile(str(p.ligands['1.D']))
ref=Chem.MolFromMolFile(str(s/'ligand_files/1.D.sdf'))
d=MMCIF2Dict(str(s/'system.cif'))
x=np.array([d['_atom_site.Cartn_'+c] for c in 'xyz'],float).T
x=x[np.array(d['_atom_site.label_asym_id'])=='1.D']
print(Chem.MolToSmiles(m),len(x),m.GetNumHeavyAtoms(),p.receptor_molecule.GetNumAtoms())
print('Cartesian RMSD',np.sqrt(np.mean(np.sum((x-m.GetConformer().GetPositions())**2,axis=1))))
print('RDKit CalcRMS',rdMolAlign.CalcRMS(m,ref))
~~~

</details>

<a id="run-pose"></a>
<details>
<summary><strong>pose.py</strong> · NEG04 · exit 0</summary>

<!-- cpu-program pose.py -->
~~~python
from pl_neg import *
from plinder.eval.commands import run_openstructure
from scipy.spatial.distance import cdist
coords=m.GetConformer().GetPositions()
def run(name,xyz):
 for k,x in enumerate(xyz):m.GetConformer().SetAtomPosition(k,x)
 f=Path(name+'.sdf')
 Chem.MolToMolFile(m,str(f))
 res=run_openstructure(p.receptor,p.receptor,Path(name+'.json'),action='compare-ligand-structures',options=['-ft','--model-ligands',str(f),'--reference-ligands',str(s/'ligand_files/1.D.sdf')],executable='ost')
 for metric in ['rmsd','lddt_pli']:print(name,metric,str(res[metric]['assigned_scores'])[:480])
 print('rdkit',rdMolAlign.CalcRMS(m,ref),'order',np.sqrt(np.mean(np.sum((xyz-coords)**2,axis=-1))))
run('asis',coords)
run('translated',coords+[.3,0,0])
print(m.GetSubstructMatches(Chem.MolFromSmarts('O=C-O')))
swap=coords.copy()
i,_,j=m.GetSubstructMatch(Chem.MolFromSmarts('O=C-O'))
swap[[i,j]]=swap[[j,i]]
run('swapped',swap)
~~~

</details>

<a id="run-pose_shift"></a>
<details>
<summary><strong>pose_shift.py</strong> · NEG04 · exit 0</summary>

<!-- cpu-program pose_shift.py -->
~~~python
from pl_neg import *
from plinder.eval.commands import run_openstructure
from scipy.spatial.distance import cdist
coords=m.GetConformer().GetPositions()
def run(name,xyz):
 for k,x in enumerate(xyz):m.GetConformer().SetAtomPosition(k,x)
 f=Path(name+'.sdf')
 Chem.MolToMolFile(m,str(f))
 res=run_openstructure(p.receptor,p.receptor,Path(name+'.json'),action='compare-ligand-structures',options=['-ft','--model-ligands',str(f),'--reference-ligands',str(s/'ligand_files/1.D.sdf')],executable='ost')
 for metric in ['rmsd','lddt_pli']:print(name,metric,str(res[metric]['assigned_scores'])[:480])
 print('rdkit',rdMolAlign.CalcRMS(m,ref),'order',np.sqrt(np.mean(np.sum((xyz-coords)**2,axis=-1))))
rec=p.receptor_molecule.GetConformer().GetPositions()
d=cdist(coords,rec)
for dx in [0.,.3,1.4]:
 d1=cdist(coords+[dx,0,0],rec)
 mask=(d<6)|(d1<6)
 refscore=np.mean(np.abs(d1-d)[mask,None]<[.5,1,2,4])
 print('analytical',dx,mask.sum(),refscore)
run('offset',coords+[1.4,0,0])
~~~

</details>

<a id="run-pb"></a>
<details>
<summary><strong>pb.py</strong> · NEG04 · exit 0</summary>

<!-- cpu-program pb.py -->
~~~python
from pathlib import Path
from plinder.eval.inputs import prepare_prediction
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
s=Path('sources/plinder/tests/test_data/reconstructed_systems/1avd__1__1.A_2.A__1.D')
p=prepare_prediction(s/'system.cif',Path('avi'))
m=Chem.MolFromMolFile(str(p.ligands['1.D']))
ref=Chem.MolFromMolFile(str(s/'ligand_files/1.D.sdf'))
d=MMCIF2Dict(str(s/'system.cif'))
x=np.array([d['_atom_site.Cartn_'+c] for c in 'xyz'],float).T
x=x[np.array(d['_atom_site.label_asym_id'])=='1.D']
print(Chem.MolToSmiles(m),len(x),m.GetNumHeavyAtoms(),p.receptor_molecule.GetNumAtoms())
print('Cartesian RMSD',np.sqrt(np.mean(np.sum((x-m.GetConformer().GetPositions())**2,axis=1))))
print('RDKit CalcRMS',rdMolAlign.CalcRMS(m,ref))
from plinder.eval.commands import run_posebusters
from scipy.spatial.distance import cdist
q=p.receptor_molecule.GetConformer().GetPositions()
v=m.GetConformer().GetPositions()
i,j=np.unravel_index(cdist(v,q).argmin(),(len(v),len(q)))
f=Path('clash.sdf')
for k,x in enumerate(v+q[j]-v[i]):m.GetConformer().SetAtomPosition(k,x)
Chem.MolToMolFile(m,str(f))
r=run_posebusters([p.ligands['1.D'],f],p.receptor_molecule,Path('pb.csv'),full_report=True)
print([cdist(Chem.MolFromMolFile(str(file)).GetConformer().GetPositions(),q).min() for file in [p.ligands['1.D'],f]])
print(r.filter(regex='distance|clash|overlap').T.to_string()[:1350])
~~~

</details>

<a id="run-reg"></a>
<details>
<summary><strong>reg.py</strong> · NEG05 · exit 0</summary>

<!-- cpu-program reg.py -->
~~~python
from openadmet.models.eval.regression import RegressionMetrics
from openadmet.models.eval.classification import ClassificationMetrics
import pandas as pd,numpy as np
from scipy.stats import spearmanr,kendalltau
np.random.seed(27)
x=pd.read_csv('sources/openadmet-models/openadmet/models/tests/integration/test_data/cyp_multitask.csv').iloc[:400]
a=x.iloc[:,2:4].to_numpy()
p=np.where(np.isfinite(a),a,5.)+.35*np.cos(np.arange(len(a))[:,None])
v=RegressionMetrics(n_resamples=24).evaluate(y_true=a,y_pred=p)
for i in range(2):
 ok=np.isfinite(a[:,i])
 y,f=a[ok,i],p[ok,i]
 r=np.array([np.mean((y-f)**2),np.mean(abs(y-f)),1-sum((y-f)**2)/sum((y-y.mean())**2),spearmanr(y,f).statistic,kendalltau(y,f).statistic])
 val=np.array([v[f'task_{i}'][k]['value'] for k in ['mse','mae','r2','spearmanr','ktau']])
 print(len(y),val.tolist(),'maxdiff',float(abs(r-val).max()))
z=(y>=np.median(y)).astype(int)
q=1/(1+np.exp(6-f))
auc=ClassificationMetrics(n_resamples=24).evaluate(y_true=z,y_pred=np.c_[1-q,q])['roc_auc']['value']
diff=q[z==1,None]-q[z==0]
print(auc,np.mean((diff>0)+.5*(diff==0)))
~~~

</details>

<a id="run-rmse"></a>
<details>
<summary><strong>rmse.py</strong> · NEG05 · exit 0</summary>

<!-- cpu-program rmse.py -->
~~~python
from openadmet.models.eval.uncertainty import UncertaintyMetrics
import pandas as pd,numpy as np
x=pd.read_csv('sources/openadmet-models/openadmet/models/tests/integration/test_data/cyp_multitask.csv').iloc[:400]
y=x.iloc[:,2:4].to_numpy()
p=np.where(np.isfinite(y),y,5.)+.35*np.cos(np.arange(len(y))[:,None])
u=UncertaintyMetrics()
u.evaluate(y_true=y,y_pred=p,y_std=np.ones_like(p)*.3)
print(u.report(),np.sqrt(np.nanmean((y-p)**2,axis=0)))
~~~

</details>

<a id="run-cluster"></a>
<details>
<summary><strong>cluster.py</strong> · NEG05 · exit 0</summary>

<!-- cpu-program cluster.py -->
~~~python
from openadmet.models.split.cluster import ClusterSplitter
import pandas as pd,numpy as np
x=pd.read_csv('sources/openadmet-models/openadmet/models/tests/unit/test_data/ACEH_chembl_pchembl.csv').OPENADMET_SMILES.to_numpy()[:300]
a,b,c,i,j,k,g=ClusterSplitter(method='butina',train_size=.7,val_size=.1,test_size=.2,random_seed=42).split(x,np.arange(len(x)))
print('cluster n',len(set(g)),len(i),len(j),len(k),len(set(g[i])&set(g[j])),len(set(g[i])&set(g[k])),len(set(g[j])&set(g[k])))
print('IDs conserved',np.array_equal(np.sort(np.r_[i,j,k]),np.arange(len(x))),all(np.array_equal(x[ii],v) for ii,v in [(i,a),(j,b),(k,c)]))
~~~

</details>

<a id="run-packing"></a>
<details>
<summary><strong>packing.py</strong> · Scope note · exit 0</summary>

<!-- cpu-program packing.py -->
~~~python
from typing import Any
from pathlib import Path
import torch
from transformers import PreTrainedTokenizerFast,DataCollatorForLanguageModeling
from Bio import SeqIO
root=Path('sources/bionemo-framework/models/esm2')
src=(root/'collator.py').read_text()
import ast,logging
from dataclasses import dataclass
tree=ast.parse(src)
keep={'DataCollatorWithFlattening','_pt_flatten_collate','_pt_pad_to_multiple_of'}
tree.body=[n for n in tree.body if getattr(n,'name',None) in keep]
exec(compile(tree,str(root/'collator.py'),'exec'))
t=PreTrainedTokenizerFast.from_pretrained(str(root/'esm_fast_tokenizer'))
seq=str(SeqIO.read('sources/plinder/tests/test_data/reconstructed_systems/1avd__1__1.A__1.C/sequences.fasta','fasta').seq)
torch.manual_seed(3)
mlm=DataCollatorForLanguageModeling(t,mlm_probability=.15)
for pad in [False,'max_length']:
 features=[dict(t(s,padding=pad,max_length=16 if pad else None)) for s in [seq[:7],seq[:11]]]
 batch=DataCollatorWithFlattening(mlm,return_position_ids=True)(features)
 print(pad,[sum(f['attention_mask']) for f in features],batch['input_ids'].numel(),batch['cu_seq_lens_q'].tolist(),batch['position_ids'].numel())
~~~

</details>

