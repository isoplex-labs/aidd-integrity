> **Archival Curation Note**: This raw technical report preserves all 18 initially reproduced items (`A01`–`A18`), 8 open-issue controls (`ISS-48`–`ISS-55`), 1 installed-vs-HEAD control (`INST-15`), and 4 negative controls (`NEG-82`–`NEG-85`). During final Round-6 registry curation into `../native_core_candidates_r6.csv` and `Supplementary Data S1`, four convention-boundary items (`A07`, `A09`, `A11`, `A13`) were conservatively excluded to prevent inflation, leaving **14 curated active items (`NC-401`–`NC-414`)**.

# Numerical fidelity in biomolecular co-folding, structure export and molecular machine learning

**CPU analysis • 31 December 2026 • upstream source snapshot**

Across eight public repositories, **18 discrepancies** reproduced on their current default branches without a matching open report in the tracker search. Eight additional results matched open issues or pull requests. One behavior reproduced in the installed release and was already corrected upstream. Four positive controls passed.

The strongest evidence for information loss comes from exported elements and residue identifiers. Two tests changed only padding or ligand IDs and recorded a change in confidence scores. In a separate data-loading test, a second iterator caused the first to miss five of 20 molecules. These are measurements of individual software operations. Their frequency in published predictions and their effect on biological accuracy remain unknown.

| Classification | Count | Reading guide |
|---|---:|---|
| `verified_discrepancy` | 18 | A01–A18. Eight HIGH, eight MEDIUM-HIGH, two MEDIUM |
| `known_upstream_issue` | 8 | K01–K08. Each reproduces at the pinned revision |
| `resolved_on_main` | 1 | R01. Paired installed-release and upstream executions |
| `verified_clean_control` | 4 | C01–C04. Reference agreement on the specified inputs |

**Interpretation for analysis.** A07 is a strict-versus-inclusive documentation boundary. A09 assumes a query-bearing alignment, A11 assumes wrapped FASTA-style records and A13 uses equal weight per distinct partner. Report these four separately in a sensitivity analysis. Excluding them leaves 14 observations. A05 compares the summary to the model’s directional loss domain. A08 compares to the package’s monomer fallback. The remaining scope qualifications appear with the measurements below.

## 1. Audited repositories and evidence standard

Each source revision is the shallow checkout HEAD, independently matched to the public remote’s symbolic HEAD and branch reference. The two RosettaCommons repositories published `production` as their default branch and exposed no `main` ref. Their findings refer to that default. All eight checkout hashes and clean working trees were checked again after the assays. Source links below pin the full commit and inclusive line numbers.

| Repository | Default branch | Verified commit SHA | Open issues | Open PRs |
|---|---|---|---:|---:|
| [aqlaboratory/openfold-3](https://github.com/aqlaboratory/openfold-3) | `main` | [`914f5877c2bbd93f4edfb35d9dfab51319f2611d`](https://github.com/aqlaboratory/openfold-3/commit/914f5877c2bbd93f4edfb35d9dfab51319f2611d) | [29](https://github.com/aqlaboratory/openfold-3/issues?q=is%3Aissue+is%3Aopen) | [52](https://github.com/aqlaboratory/openfold-3/pulls?q=is%3Apr+is%3Aopen) |
| [bytedance/Protenix](https://github.com/bytedance/Protenix) | `main` | [`85767b811c40ed46e73a9b39519cf6bfca8701ba`](https://github.com/bytedance/Protenix/commit/85767b811c40ed46e73a9b39519cf6bfca8701ba) | [131](https://github.com/bytedance/Protenix/issues?q=is%3Aissue+is%3Aopen) | [38](https://github.com/bytedance/Protenix/pulls?q=is%3Apr+is%3Aopen) |
| [jwohlwend/boltz](https://github.com/jwohlwend/boltz) | `main` | [`b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`](https://github.com/jwohlwend/boltz/commit/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc) | [98](https://github.com/jwohlwend/boltz/issues?q=is%3Aissue+is%3Aopen) | [92](https://github.com/jwohlwend/boltz/pulls?q=is%3Apr+is%3Aopen) |
| [HannesStark/boltzgen](https://github.com/HannesStark/boltzgen) | `main` | [`28419560bb0edb17f5731de9942218f32e8f0cf2`](https://github.com/HannesStark/boltzgen/commit/28419560bb0edb17f5731de9942218f32e8f0cf2) | [115](https://github.com/HannesStark/boltzgen/issues?q=is%3Aissue+is%3Aopen) | [23](https://github.com/HannesStark/boltzgen/pulls?q=is%3Apr+is%3Aopen) |
| [RosettaCommons/foundry](https://github.com/RosettaCommons/foundry) | `production` | [`9bb95da2defaf4c690d18b5e710d59fb17ae1f1b`](https://github.com/RosettaCommons/foundry/commit/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b) | [86](https://github.com/RosettaCommons/foundry/issues?q=is%3Aissue+is%3Aopen) | [18](https://github.com/RosettaCommons/foundry/pulls?q=is%3Apr+is%3Aopen) |
| [RosettaCommons/atomworks](https://github.com/RosettaCommons/atomworks) | `production` | [`8cdf99a39429ccb0ee31aeb3520ffc68e50149e2`](https://github.com/RosettaCommons/atomworks/commit/8cdf99a39429ccb0ee31aeb3520ffc68e50149e2) | [11](https://github.com/RosettaCommons/atomworks/issues?q=is%3Aissue+is%3Aopen) | [2](https://github.com/RosettaCommons/atomworks/pulls?q=is%3Apr+is%3Aopen) |
| [chaidiscovery/chai-lab](https://github.com/chaidiscovery/chai-lab) | `main` | [`27e6055bed9e2abeb455674108aaec453a42d84e`](https://github.com/chaidiscovery/chai-lab/commit/27e6055bed9e2abeb455674108aaec453a42d84e) | [89](https://github.com/chaidiscovery/chai-lab/issues?q=is%3Aissue+is%3Aopen) | [14](https://github.com/chaidiscovery/chai-lab/pulls?q=is%3Apr+is%3Aopen) |
| [chemprop/chemprop](https://github.com/chemprop/chemprop) | `main` | [`3d235b22d1360ea94b3bac3427402c4baa820627`](https://github.com/chemprop/chemprop/commit/3d235b22d1360ea94b3bac3427402c4baa820627) | [12](https://github.com/chemprop/chemprop/issues?q=is%3Aissue+is%3Aopen) | [25](https://github.com/chemprop/chemprop/pulls?q=is%3Apr+is%3Aopen) |
| **Total** | | | **571** | **264** |

The requested [boltz-community/boltz](https://github.com/boltz-community/boltz) endpoint returned HTTP 404 publicly and anonymous Git could not yield a verifiable head. It contributes no counts, findings or claims about equivalence to the audited Boltz repository.

**Tracker search.** The public GitHub issues endpoint was read with `state=open`, 100 entries per page, through the last page for each repository. Responses were dated 06:14:36–06:15:02 UTC on 31 December 2026. The 835 unique repository and number pairs include PRs, separated by the API’s pull-request marker. Searches covered titles and bodies for the affected symbols, data types and failure descriptions, including element names, CCD types, chain and token IDs, frame masks, PAE, pTM, ipTM, ranking, clashes, padding, A3M, pairing, disorder, calibration, iterator state and NaNs. Related hits were checked against the trigger and changed field. Links in the table show the live trackers, whose counts can change. The search cannot exclude mentions only in comments, diffs, closed discussions or nonpublic work. No issue or PR was opened. Previously catalogued locations and mechanisms in `dedup_ai_cofold_design.txt` were excluded from the finding set.

**Counting rule.** A finding requires a successful CPU invocation, an explicit reference and an observed difference. Shared mechanisms across formats are grouped in A01. Separate fields or independent triggers have separate cards. K01 records the tracked Protenix counterpart to A13 and R01 concerns a different format from the remaining BoltzGen failure. The counts describe observations. They cannot estimate independent failure probabilities. A passing control applies only to the named output.

**Evidence and scope.** The assays exercised source modules on deposited structures, CCD components, SMILES and molecular datasets. Controlled logits and small, explicit masks isolate confidence arithmetic. Perturbations, translations and artificial alignment rows are labeled in the relevant cards. No trained model, accelerator, large weights or live MSA service was used. No end-to-end inference accuracy, affinity shifts, generated designs, ADMET performance or prevalence estimates are inferred. The tested paths are selective. In particular, these results do not establish correctness of untested constraint, cropping, design or refolding paths. Proposed fixes are untested one-line recommendations. Existing environments and source files were left unchanged.

**Study labels.** P1 is lossless cross-tool transfer. P2 is model and scoring alignment. P3 is independence from state, ordering or concurrency. P4 is numerical resolution, units or conservation. `M1_state_order` covers shared state, representation order and padding dependence. `M3_typo_lut` is the supplied category used for deterministic mapping, axis, predicate, index and reduction errors. This broader use records the actual operation in each card without inferring that a literal typo occurred. HIGH denotes loss of identity or coverage, loss of a complete directional summary, or a substantial score change on the tested path. MEDIUM-HIGH denotes a material conditional metric, feature or state effect. MEDIUM denotes narrower input compatibility or reporting effects. Severity reflects the demonstrated consequence when triggered, without a frequency estimate.

**How to read the results.** Each assay link points to the exact Python block in the appendix. All reported runs exited with code 0. Discrete outputs are compared exactly. Displayed floating-point scores retain the measured precision in the cards, with short rounded values in the table. Zero-based bin and array indices are used unless marked otherwise. Structural residue IDs retain their source numbering.

## 2. Discrepancies without a matching open issue or PR

The table gives the short form of each mechanism family. The cards record the full `mechanism_family` and `severity` alongside the study principles.

| ID | Package | Finding | Observed comparison | Principle | Severity | Family |
|---|---|---|---|---|---|---|
| [A01](#a01) | Boltz-2 and BoltzGen | SMILES metal ions acquire protein element symbols | 3/44 wrong in each Boltz-2 format, 3/29 in BoltzGen PDB | P1 | HIGH | M3 |
| [A02](#a02) | OpenFold3 | D amino acids and glycine exported as L-peptide components | 3/5 component types disagree with the CCD | P1 | HIGH | M3 |
| [A03](#a03) | Foundry RF3 | Confidence residue IDs follow the global token counter | 24/24 DNA and 76/76 protein IDs disagree | P1 | HIGH | M3 |
| [A04](#a04) | Foundry RF3 | Chain-pair PAE collapses two alignment directions | Mean [4.50, null] vs [0.75, 8.25] Å | P1, P2 | HIGH | M3 |
| [A05](#a05) | Protenix | PAE summary discards valid targets without local frames | 306 finite values at 6.25 Å yield two NaNs | P2 | HIGH | M3 |
| [A06](#a06) | Boltz-2 | Masked padding changes interface pLDDT | 0.89973605 → 0.81932640 with two pads | P3, P2 | HIGH | M1 |
| [A07](#a07) | Chai-1 | Exactly 100 clashes trigger the documented above-100 penalty | −99.12050 vs +0.87950 at equality | P2, P4 | HIGH | M3 |
| [A08](#a08) | Foundry RF3 | A numeric zero bypasses the monomer pTM fallback | 0.13044413 vs 0.65222067 | P2 | MEDIUM-HIGH | M3 |
| [A09](#a09) | Protenix | A stale query of the right width can control a variant’s profile | I44A profile [A, I] = [0, 1] vs [1, 0] | P1, P2 | MEDIUM-HIGH | M3 |
| [A10](#a10) | Protenix | Species-bearing headers cause a second paired query row | 2/3 query rows vs 1/2 for generic headers | P3, P2 | MEDIUM-HIGH | M1 |
| [A11](#a11) | Boltz-2 | Wrapping a FASTA-style A3M changes alignment dimensions | 2 × 76 becomes 3 × 38 | P1 | MEDIUM | M3 |
| [A12](#a12) | Foundry RF3 | A DNA duplex receives a protein–protein interface score | 0 eligible protein pairs, reported ipTM 0.107113674 | P2 | MEDIUM-HIGH | M3 |
| [A13](#a13) | OpenFold3 | Partner multiplicity changes the ligand’s mean ipTM | HEM 0.74822545 vs equal-partner 0.63247289 | P2 | MEDIUM-HIGH | M3 |
| [A14](#a14) | OpenFold3 | Renumbering two ligands changes their single reported pair score | 0.64476043 → 0.33474079 for the same pair | P3 | MEDIUM | M1 |
| [A15](#a15) | OpenFold3 | Disorder scoring overwrites the caller’s structure | 602 resolved atoms → 0, residual displacement 5 or 0 Å | P3 | MEDIUM-HIGH | M1 |
| [A16](#a16) | Chemprop v2 | Conformal calibration selects the next larger order statistic | 19th score 4.62, returned maximum 4.71 | P4 | MEDIUM-HIGH | M3 |
| [A17](#a17) | Chemprop v2 | Platt fitting modifies the caller’s observed labels | 106/106 finite labels changed | P3 | MEDIUM-HIGH | M1 |
| [A18](#a18) | Chemprop v2 | Overlapping data-loader iterators drop and repeat molecules | 15 unique indices for 20 returned examples | P3 | HIGH | M1 |

<a id="a01"></a>

### A01 · Boltz-2 and BoltzGen — SMILES metal ions acquire protein element symbols

`verified_discrepancy` · P1 · **HIGH** · `M3_typo_lut` · [`bolt`](#run-bolt) + [`bgtest`](#run-bgtest) · CPU exit 0

**Source** · [`src/boltz/data/parse/schema.py:1242-1250`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/schema.py#L1242-L1250) · [`src/boltz/data/const.py:652-668`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/const.py#L652-L668) · [`src/boltz/data/const.py:833`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/const.py#L833) · [`src/boltz/data/write/mmcif.py:167-178`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/mmcif.py#L167-L178) · [`src/boltz/data/write/pdb.py:71-84`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/pdb.py#L71-L84) · [`src/boltzgen/data/write/pdb.py:78-91`](https://github.com/HannesStark/boltzgen/blob/28419560bb0edb17f5731de9942218f32e8f0cf2/src/boltzgen/data/write/pdb.py#L78-L91)

**Test and reference**  Parse four monatomic ions, sodium acetylsalicylate, acetaminophen and stereospecified ibuprofen. Tokenize the 44 Boltz-2 heavy atoms and export both formats. Run the BoltzGen design specification parser on the first six inputs (29 atoms). Compare Gemmi’s `_atom_site.type_symbol` and PDB columns 77–78 to RDKit symbols in input order, ignoring case.

**Measured**  At zero-based indices 0, 1 and 4 the reference is `[Na, Ca, Na]`. Boltz-2 writes `[N, C, N]` in both formats. BoltzGen PDB shows the same three substitutions. Its current mmCIF passes (R01). Boltz-2’s in-memory RDKit charges for the isolated ions are +1, +2, +2 and +2.

**Impact and limits**  Removing digits from generated `LIG` atom names exposes protein defaults for `NA` and `CA`. A reader that trusts these fields can assign the wrong element to ions or a salt counterion. This test concerns the export boundary. [Boltz PR #775](https://github.com/jwohlwend/boltz/pull/775) addresses atom numbering and length.

**Proposed fix**  Carry the source atomic number into both writers, or use a ligand-aware symbol lookup for generated SMILES components.

<a id="a02"></a>

### A02 · OpenFold3 — D amino acids and glycine exported as L-peptide components

`verified_discrepancy` · P1 · **HIGH** · `M3_typo_lut` · [`ofcif`](#run-ofcif) · CPU exit 0

**Source** · [`openfold3/core/data/resources/residues.py:35-39`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/resources/residues.py#L35-L39) · [`openfold3/core/data/primitives/structure/metadata.py:570-585`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/primitives/structure/metadata.py#L570-L585) · [`openfold3/core/data/io/structure/cif.py:357-361`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/io/structure/cif.py#L357-L361)

**Test and reference**  Build five separate heavy-atom components from the Biotite CCD. Use the package’s molecule-type mapping, call `write_structure` and read `_chem_comp.type` by component ID with Gemmi. Compare case-insensitively against the original [CCD type field](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_chem_comp.type.html).

**Measured**  ALA and SEP retain `L-PEPTIDE LINKING`. DAL and DLY start as `D-PEPTIDE LINKING`, GLY as `PEPTIDE LINKING`. The export gives all five `L-peptide linking`. Both D components lose their explicit D annotation.

**Impact and limits**  The writer expands one coarse protein category to a single stereospecific class. A downstream dictionary builder can infer incorrect polymer metadata. The observation establishes a label change only. No coordinate inversion was measured.

**Proposed fix**  Write the original per-component CCD type, preserving neutral peptide typing when no handedness is specified.

<a id="a03"></a>

### A03 · Foundry RF3 — Confidence residue IDs follow the global token counter

`verified_discrepancy` · P1 · **HIGH** · `M3_typo_lut` · [`found`](#run-found) · CPU exit 0

**Source** · [`models/rf3/src/rf3/utils/predicted_error.py:368-373`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L368-L373) · [`models/rf3/src/rf3/utils/predicted_error.py:392-398`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L392-L398) · [`models/rf3/src/rf3/inference_engines/rf3.py:661-679`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/inference_engines/rf3.py#L661-L679) · [`src/atomworks/io/utils/io_utils.py:253-269`](https://github.com/RosettaCommons/atomworks/blob/8cdf99a39429ccb0ee31aeb3520ffc68e50149e2/src/atomworks/io/utils/io_utils.py#L253-L269)

**Test and reference**  Load the first model of 1BNA and 1UBQ through AtomWorks. Retain non-hetero atoms and take the first atom of each residue as the reference key. Supply one token per residue, actual atom counts and controlled confidence logits to `compile_af3_style_confidence_outputs`.

**Measured**  1BNA’s within-chain residue IDs are A1–12 and B1–12. The full confidence object gives A0–11 and B12–23. B1 becomes B12. For 1UBQ, IDs 1–76 become 0–75. Atom counts still agree (486 and 602). Adding one globally cannot recover the second DNA chain.

**Impact and limits**  The [AF3-style confidence fields](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md) can misdirect a join from PAE rows to chain/residue keys. The discrepancy appears after structure loading, independently of author versus label numbering.

**Proposed fix**  Index the structure’s residue IDs through the token-to-residue mapping and repeat the residue ID for each token of a split residue.

<a id="a04"></a>

### A04 · Foundry RF3 — Chain-pair PAE collapses two alignment directions

`verified_discrepancy` · P1, P2 · **HIGH** · `M3_typo_lut` · [`found`](#run-found) · CPU exit 0

**Source** · [`models/rf3/src/rf3/metrics/metric_utils.py:105-116`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/metric_utils.py#L105-L116) · [`models/rf3/src/rf3/utils/predicted_error.py:309-321`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L309-L321) · [`models/rf3/src/rf3/utils/predicted_error.py:349-357`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L349-L357)

**Test and reference**  On 1BNA concentrate the 64-bin PAE distributions at bin 1 for A→B and bin 16 for B→A. Independently reduce the two 12 × 12 blocks of the returned token matrix. The arrow denotes the frame chain followed by the evaluated chain, following the [AF3 definition](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md).

**Measured**  Each block is constant, so the ordered means and minima must both be `[0.75, 8.25]` Å. RF3 reports `chain_pair_pae_min` as `[0.75, null]` and `chain_pair_pae` as `[4.50, null]` in that order. The full matrix preserves both values.

**Impact and limits**  One unordered interface mask pools 288 entries, then the writer fills only one triangle. A chain-oriented quality screen loses the less confident direction. The AF3 comparison applies directly to the minimum. The mean is an RF3 extension tested under the same ordered convention.

**Proposed fix**  Reduce each ordered block separately using `(chain[:,None] == i) & (chain[None,:] == j)`.

<a id="a05"></a>

### A05 · Protenix — PAE summary discards valid targets without local frames

`verified_discrepancy` · P2 · **HIGH** · `M3_typo_lut` · [`pxfull`](#run-pxfull) + [`scores`](#run-scores) · CPU exit 0

**Source** · [`protenix/model/sample_confidence.py:152-158`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/sample_confidence.py#L152-L158) · [`protenix/model/sample_confidence.py:706-735`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/sample_confidence.py#L706-L735) · [`protenix/model/loss.py:883-904`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/loss.py#L883-L904) · [`protenix/model/loss.py:990-998`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/loss.py#L990-L998)

**Test and reference**  Use 1MBO protein, HEM and OXY coordinates (1,272 atoms), 153 protein tokens, 43 heme atom tokens and 2 oxygen atom tokens. Supply 196 frame-bearing tokens. Run `_compute_full_data_and_summary` with controlled bin 12 for protein→OXY. Independently reduce entries having a valid frame on the row and a present target on the column, as in the directional loss.

**Measured**  The full output contains 153 × 2 finite entries, all 6.25 Å. The chain-pair minimum and mean are both `NaN` instead of 6.25 Å. The reverse direction genuinely lacks a frame. All contact weights in the comparison are one.

**Impact and limits**  Requiring a frame on both axes erases the entire protein→OXY block, so a summary-only filter cannot use it. This is a disagreement with the loss domain. [Issue #410](https://github.com/bytedance/Protenix/issues/410) and [PR #412](https://github.com/bytedance/Protenix/pull/412) concern a single valid index equal to zero. Here the validity mask itself removes 306 entries.

**Proposed fix**  Use `has_frame[:,None] & valid_target[None,:]` for directional PAE and test the number of retained entries explicitly.

<a id="a06"></a>

### A06 · Boltz-2 — Masked padding changes interface pLDDT

`verified_discrepancy` · P3, P2 · **HIGH** · `M1_state_order` · [`boltpad`](#run-boltpad) · CPU exit 0

**Source** · [`src/boltz/model/modules/confidencev2.py:190-198`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/confidencev2.py#L190-L198) · [`src/boltz/model/modules/confidencev2.py:327-351`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/confidencev2.py#L327-L351)

**Test and reference**  Take N, Cα and C from 1A3N chains A and B (141 + 145 residues). Translate B residue 21’s Cα to the origin by a common shift. Set the pLDDT readout in `ConfidenceHeads` to identity. Assign 0.21 to the 10 non-interface B tokens within 8 Å of the origin, 0.91 elsewhere. Compare identical real inputs with zero and two fully masked, zero-position token rows of chain ID 0.

**Measured**  NumPy finds 44 tokens with at least one real inter-chain neighbor. Weighting interface tokens by 10 and others by 1 gives 0.8997360703812317. `complex_iplddt` is 0.8997360467910767 unpadded and 0.8193264007568359 padded (Δ = −0.0804096460342407). pTM and ipTM each remain 0.26817092299461365.

**Impact and limits**  Padding is excluded from the final sum but contributes neighbors to the preceding contact maximum. Batch shape can change a reported interface score for fixed coordinates and fixed logits. A change in sample ranking was not tested.

**Proposed fix**  Intersect the contact matrix with both token validity axes before reducing over neighbors.

<a id="a07"></a>

### A07 · Chai-1 — Exactly 100 clashes trigger the documented above-100 penalty

`verified_discrepancy` · P2, P4 · **HIGH** · `M3_typo_lut` · [`chclash`](#run-chclash) · CPU exit 0

**Source** · [`chai_lab/ranking/clashes.py:49-83`](https://github.com/chaidiscovery/chai-lab/blob/27e6055bed9e2abeb455674108aaec453a42d84e/chai_lab/ranking/clashes.py#L49-L83) · [`chai_lab/ranking/rank.py:94-99`](https://github.com/chaidiscovery/chai-lab/blob/27e6055bed9e2abeb455674108aaec453a42d84e/chai_lab/ranking/rank.py#L94-L99)

**Test and reference**  Use 1A3N polymer chains A and B (1,069 and 1,116 atoms). Rigidly translate B by 0.4460000000000003 times the centroid difference A − B to exercise the exact boundary. Count all A–B distances below 1.1 Å in NumPy. Call `rank` with fixed PAE bin 3.

**Measured**  Both implementations count 100 pairs. The ratio 100/1,069 ≈ 0.09355 is below 0.5. Under the docstring’s strict inequality, pTM 0.9267440438 and ipTM 0.8676941991 give 0.8795042037963867. The inclusive comparison gives −99.12049865722656, one 100-point penalty within float32 rounding.

**Impact and limits**  At equality, documentation and implementation give opposite decisions. Severity reflects the rank discontinuity conditional on this exact count. The collision was constructed by moving the deposited chains. [PR #420](https://github.com/chaidiscovery/chai-lab/pull/420) concerns other ranking code.

**Proposed fix**  Use `>` for the documented threshold, or explicitly specify inclusive cutoffs and test equality if that is the intended rule.

<a id="a08"></a>

### A08 · Foundry RF3 — A numeric zero bypasses the monomer pTM fallback

`verified_discrepancy` · P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`rfscore`](#run-rfscore) · CPU exit 0

**Source** · [`models/rf3/src/rf3/metrics/predicted_error.py:34-37`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/predicted_error.py#L34-L37) · [`models/rf3/src/rf3/metrics/predicted_error.py:94-96`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/predicted_error.py#L94-L96) · [`models/rf3/src/rf3/metrics/predicted_error.py:115-117`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/predicted_error.py#L115-L117) · [`models/rf3/src/rf3/inference_engines/rf3.py:84-100`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/inference_engines/rf3.py#L84-L100) · [`models/rf3/src/rf3/inference_engines/rf3.py:690-713`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/inference_engines/rf3.py#L690-L713)

**Test and reference**  Pass the 76 single-chain 1UBQ tokens with PAE concentrated at 2.25 Å to `MetricManager`, `ComputeIPTM` and `ComputePTM`. Follow the inference handoff to `compute_ranking_score` with the clash flag false. Apply the independent monomer kernel defined in C02.

**Measured**  The manager supplies ipTM = 0.0 and pTM = 0.6522206664085388. The score is 0.13044413328170776. Passing the documented absent-interface sentinel `None` returns 0.6522206664085388, within 6 × 10⁻⁸ of the independent 0.6522206070964884.

**Impact and limits**  An undefined interface behaves like an interface of zero quality. Absolute score cutoffs can reject monomers. Rescaling all clash-free monomers equally preserves their relative order.

**Proposed fix**  Pass `None` for ipTM when there is only one chain, preserving genuine zeros for multichain inputs.

<a id="a09"></a>

### A09 · Protenix — A stale query of the right width can control a variant’s profile

`verified_discrepancy` · P1, P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`msa_check`](#run-msa_check) · CPU exit 0

**Source** · [`protenix/data/msa/msa_utils.py:153-166`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_utils.py#L153-L166) · [`protenix/data/msa/msa_featurizer.py:203-214`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_featurizer.py#L203-L214) · [`protenix/data/msa/msa_featurizer.py:238-248`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_featurizer.py#L238-L248) · [`protenix/data/msa/msa_featurizer.py:655-673`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_featurizer.py#L655-L673)

**Test and reference**  Use the 76-residue 1UBQ sequence and an I44A query. Supply a one-record unpaired A3M from the original query to `InferenceMSAFeaturizer.make_msa_feature`. Repeat with the same alignment updated to I44A. The center-atom array supplies only chain and residue mapping. Reference frequencies are direct counts in the intended one-record variant alignment.

**Measured**  Both outputs have shape 2 × 76. At position 44 the stale input gives MSA IDs `[0, 9]` and profile `[0, 1]` for Ala and Ile. With the updated row these are `[0, 0]` and `[1, 0]`. The separate query row remains Ala in both runs.

**Impact and limits**  Polymer verification checks width so that query-free alignments remain allowed. A stale file explicitly meant to contain the query therefore passes silently. The impact is conditional on that file contract. A deliberate wild-type homolog in a query-free alignment would be valid. [#401](https://github.com/bytedance/Protenix/issues/401) concerns unequal widths and [#371](https://github.com/bytedance/Protenix/pull/371) addresses a service workflow.

**Proposed fix**  Distinguish query-bearing and query-free inputs explicitly and compare aligned residue IDs against the supplied query in the first mode.

<a id="a10"></a>

### A10 · Protenix — Species-bearing headers cause a second paired query row

`verified_discrepancy` · P3, P2 · **MEDIUM-HIGH** · `M1_state_order` · [`msa_check`](#run-msa_check) · CPU exit 0

**Source** · [`protenix/data/msa/msa_utils.py:334-349`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_utils.py#L334-L349) · [`protenix/data/msa/msa_utils.py:352-371`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_utils.py#L352-L371) · [`protenix/data/msa/msa_featurizer.py:655-673`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_featurizer.py#L655-L673)

**Test and reference**  Form paired alignments from the two 1A3N globin chains and one artificial alternate pair with terminal Ala substitutions. Keep sequence data fixed. Change only the two query descriptions from generic `query` to UniProt-style `HBA_HUMAN` and `HBB_HUMAN`. Enumerate unique concatenated pairs directly.

**Measured**  Both inputs encode exactly two distinct 286-column pairs. Generic headers give 2 × 286 with one query. Species-bearing headers give 3 × 286 with two identical query rows. Raw query multiplicity rises from 1/2 to 2/3.

**Impact and limits**  The pairing engine prepends row zero and can select it again from species groups. This changes the rows available to subsequent sampling. The synthetic alternate labels test pairing logic only. [#368](https://github.com/bytedance/Protenix/issues/368) covers duplicated FASTA headers in the ColabFold workflow.

**Proposed fix**  Exclude the reserved query row from species grouping before adding the unique paired query.

<a id="a11"></a>

### A11 · Boltz-2 — Wrapping a FASTA-style A3M changes alignment dimensions

`verified_discrepancy` · P1 · **MEDIUM** · `M3_typo_lut` · [`bolt`](#run-bolt) · CPU exit 0

**Source** · [`src/boltz/data/parse/a3m.py:39-64`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/a3m.py#L39-L64) · [`src/boltz/data/parse/a3m.py:81-91`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/a3m.py#L81-L91) · [`src/boltz/data/parse/a3m.py:104-133`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/a3m.py#L104-L133) · [`docs/prediction.md:76`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md#L76)

**Test and reference**  Write two aligned records, 1UBQ and I44A, first as 76-character lines and then wrapped at 38 characters without changing either header or any residue. Parse each with `parse_a3m` and, independently, Biopython `SeqIO` in FASTA mode. These records have neither gaps nor inserts.

**Measured**  Biopython reads two 76-residue sequences in both files. Boltz-2 reads 2 × 76 unwrapped and 3 × 38 wrapped. The two identical first halves are deduplicated and the different second halves are retained separately.

**Impact and limits**  This is a record-boundary compatibility result for FASTA-style wrapped input. Some A3M producers use one line per record exclusively. The measured result ends at the parser, so a later shape check may still reject it.

**Proposed fix**  Concatenate sequence lines within each header before deduplication, or reject wrapped records explicitly.

<a id="a12"></a>

### A12 · Foundry RF3 — A DNA duplex receives a protein–protein interface score

`verified_discrepancy` · P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`rfscore`](#run-rfscore) · CPU exit 0

**Source** · [`models/rf3/src/rf3/metrics/predicted_error.py:76-79`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/predicted_error.py#L76-L79) · [`models/rf3/src/rf3/metrics/predicted_error.py:98-113`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/metrics/predicted_error.py#L98-L113) · [`src/atomworks/ml/transforms/encoding.py:633-661`](https://github.com/RosettaCommons/atomworks/blob/8cdf99a39429ccb0ee31aeb3520ffc68e50149e2/src/atomworks/ml/transforms/encoding.py#L633-L661)

**Test and reference**  Load 1BNA with AtomWorks. Classify the residue starts using Biotite’s nucleotide and amino acid filters. Supply chain IDs and the corresponding ligand mask to RF3’s metric manager with fixed PAE bin 4. Count inter-chain pairs with an amino acid on both ends.

**Measured**  There are 24 nucleotide tokens, zero amino acids, zero small-molecule ligands and zero eligible protein–protein pairs. `iptm_protein_protein_0` is 0.107113674, equal to the duplex-wide ipTM. Both absent ligand categories use 0.0.

**Impact and limits**  Treating every non-ligand token as protein mislabels nucleic-acid interfaces in the stratified metric. An empty category has no defined score, or would use the same zero sentinel as the other empty categories. This test concerns metric-manager output.

**Proposed fix**  Pass an explicit protein mask and require both tokens to be protein for the protein–protein subset.

<a id="a13"></a>

### A13 · OpenFold3 — Partner multiplicity changes the ligand’s mean ipTM

`verified_discrepancy` · P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`scores`](#run-scores) · CPU exit 0

**Source** · [`openfold3/core/metrics/sample_ranking.py:255-272`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L255-L272) · [`openfold3/core/metrics/sample_ranking.py:284-301`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L284-L301) · [`openfold3/core/metrics/sample_ranking.py:308-311`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L308-L311)

**Test and reference**  Use the 1MBO token counts A = 153, HEM = 43 and OXY = 2. A and HEM have frames, OXY has none. Set the A–HEM, A–OXY and HEM–OXY bin indices to 1, 12 and 6. Calculate each symmetric pair score independently with the C02 kernel using the pair token count. For this analysis each distinct eligible partner has one vote.

**Measured**  The two HEM scores are 0.9797303855815379 and 0.28521539245597743. Their mean is 0.6324728890187576. The A–HEM `bespoke_iptm` is 0.7482254505157471, consistent with `(2 × A–HEM + HEM–OXY) / 3` to float32 precision.

**Impact and limits**  The same symmetric value is inserted in both directions, with separate frame masks. The framed protein acquires twice the weight of OXY. This measures a difference from the specified equal-partner convention. A direction-weighted convention would answer a different question. Protenix’s corresponding case is tracked separately in K01.

**Proposed fix**  Include each symmetric pair once if either chain has a frame, then divide by the number of eligible partners.

<a id="a14"></a>

### A14 · OpenFold3 — Renumbering two ligands changes their single reported pair score

`verified_discrepancy` · P3 · **MEDIUM** · `M1_state_order` · [`scores`](#run-scores) · CPU exit 0

**Source** · [`openfold3/core/metrics/sample_ranking.py:303-325`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L303-L325)

**Test and reference**  Use 1MBO A, HEM and SO4 (153, 43 and 5 tokens). Give all tokens frames, avoiding the unequal multiplicities of A13. Hold logits and token order fixed and exchange only the integer IDs of HEM and SO4. Compare the single upper-triangle entry for the same physical pair.

**Measured**  The underlying HEM–SO4 pair ipTM is 0.30979037284851074 both times. The bespoke score changes from 0.6447604298591614 to 0.3347407877445221, an absolute change of 0.3100196421146393 against an invariant reference change of zero.

**Impact and limits**  The first ligand’s chain mean wins and only the upper triangle is retained. An unordered output then depends on arbitrary IDs. A symmetric mean would give 0.4897505463173567 here. Invariance is the reference requirement, independent of which symmetric rule is adopted.

**Proposed fix**  Emit both labeled directions or use the symmetric mean of the two chain scores when both partners are ligands.

<a id="a15"></a>

### A15 · OpenFold3 — Disorder scoring overwrites the caller’s structure

`verified_discrepancy` · P3 · **MEDIUM-HIGH** · `M1_state_order` · [`state`](#run-state) · CPU exit 0

**Source** · [`openfold3/core/metrics/rasa.py:492-517`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/rasa.py#L492-L517) · [`openfold3/core/metrics/sample_ranking.py:91-94`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L91-L94)

**Test and reference**  Snapshot the 602 non-hetero 1UBQ atoms with all resolution flags true. Run `compute_disorder` on the coordinates and a rigid translation by (3, 4, 0) Å. Reset the structure and reverse sample order. Compare after each call to the pre-call copy, without superposition.

**Measured**  The result vector is `[0, 0]` in both orders. The caller retains 0/602 resolved atoms after each call. Its root-mean-square atomic displacement is 5.0 Å with the translated sample last and 0.0 Å with the original last. A read-only score would preserve 602 flags and zero displacement.

**Impact and limits**  The scorer sets every resolution flag to false and stores each sample’s coordinates on the shared array. Reusing that object for further scoring or export exposes last-sample state. This test did not show a change in the returned disorder score.

**Proposed fix**  Use `atom_array = batch["atom_array"].copy()` before editing annotations or coordinates.

<a id="a16"></a>

### A16 · Chemprop v2 — Conformal calibration selects the next larger order statistic

`verified_discrepancy` · P4 · **MEDIUM-HIGH** · `M3_typo_lut` · [`chem`](#run-chem) · CPU exit 0

**Source** · [`chemprop/uncertainty/calibrator.py:277-292`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/uncertainty/calibrator.py#L277-L292) · [`chemprop/uncertainty/calibrator.py:297-311`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/uncertainty/calibrator.py#L297-L311)

**Test and reference**  Use the first 20 molecules and `logSolubility` labels from `tests/data/regression.csv`, prediction −3, initial half-width 0.25 and α = 0.1. Sort the 20 scores `abs(y + 3) − 0.25`. The finite-sample [conformal order statistic](https://arxiv.org/abs/1905.03222) is one-based k = ceil(21 × 0.9) = 19.

**Measured**  Sorted positions 19 and 20 are 4.62 and 4.71. `RegressionConformalCalibrator` returns 4.710000038146973. The resulting half-width is 4.960000038146973 versus 4.87 in the input target units.

**Impact and limits**  Applying the `higher` quantile rule at k/n yields zero-based index ceil(19 × 19/20) = 19. This adds one rank and widens the example interval by 0.18 across both ends. No empirical coverage deficit is inferred.

**Proposed fix**  Select `calibration_scores.kthvalue(k).values` for 1 ≤ k ≤ n and handle the unattainable-coverage case explicitly.

<a id="a17"></a>

### A17 · Chemprop v2 — Platt fitting modifies the caller’s observed labels

`verified_discrepancy` · P3 · **MEDIUM-HIGH** · `M1_state_order` · [`chem`](#run-chem) · CPU exit 0

**Source** · [`chemprop/uncertainty/calibrator.py:372-382`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/uncertainty/calibrator.py#L372-L382)

**Test and reference**  Take the first three endpoints and first 40 molecules from `tests/data/classification.csv` in float32. Save a clone. Fit `PlattCalibrator` with the remaining 460 training rows for smoothing and a deterministic probability ramp from 0.15 to 0.85. Compare only the originally finite entries.

**Measured**  All 106 observed labels change. Their mean moves from 0.056603774428367615 to 0.05804641172289848. The largest absolute change is 0.017241358757019043 versus a reference change of zero. One row moves from `[0, 0, 1]` to approximately `[0.0024, 0.0025, 0.9828]`.

**Impact and limits**  On a float32 input the type conversion can return the same storage. In-place smoothing then leaks into later metrics or calibrators that reuse the labels. The intended internal smoothing itself is outside the discrepancy.

**Proposed fix**  Use `targets = targets.float().clone()` before smoothing.

<a id="a18"></a>

### A18 · Chemprop v2 — Overlapping data-loader iterators drop and repeat molecules

`verified_discrepancy` · P3 · **HIGH** · `M1_state_order` · [`chem`](#run-chem) · CPU exit 0

**Source** · [`chemprop/data/samplers.py:16-23`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/data/samplers.py#L16-L23) · [`chemprop/data/dataloader.py:61-65`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/data/dataloader.py#L61-L65)

**Test and reference**  Build a `MoleculeDataset` from the first 20 regression SMILES with source row IDs as labels. Use `build_dataloader` with batch size 4, seed 101, shuffle enabled and zero workers. Read two batches, consume one batch from a second iterator on the same loader, then finish the first. Repeat at sampler level. The independent invariant is a permutation of 0 through 19.

**Measured**  The first iterator returns `[17,2,12,3,1,9,7,0,19,13,6,14,2,0,16,12,11,1,5,9]`. Only 15 rows are distinct. Rows 4, 8, 10, 15 and 18 are missing. An uninterrupted seeded pass contains all 20.

**Impact and limits**  Both iterators reference one NumPy index array. The next shuffle changes the unfinished first pass. Nested inspections can change training or evaluation coverage even with a fixed seed and a single process. Sequential completed epochs are outside this trigger.

**Proposed fix**  Return `iter(self.idxs.copy())` after shuffling so active iterators own independent snapshots.

## 3. Known upstream issues and pull requests

### K01 · Protenix — Unequal partner weights in chain ipTM

`known_upstream_issue` · P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`scores`](#run-scores) + [`pxfull`](#run-pxfull) · CPU exit 0

[Issue #395](https://github.com/bytedance/Protenix/issues/395) · [PR #396](https://github.com/bytedance/Protenix/pull/396)

**Source** · [`protenix/model/sample_confidence.py:559-574`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/sample_confidence.py#L559-L574)

On A13’s 1MBO A–HEM–OXY test, `chain_iptm` for HEM is 0.7482254505157471 against the two-partner mean 0.6324728890187576. The protein’s contribution is counted twice. This changes ligand-specific comparisons when partners differ in frame availability.

**Proposed fix**  Count each eligible symmetric partner once.

### K02 · Protenix — An insertion gap increments the deletion feature

`known_upstream_issue` · P1 · **MEDIUM** · `M3_typo_lut` · [`msa_check`](#run-msa_check) · CPU exit 0

[Issue #399](https://github.com/bytedance/Protenix/issues/399) · [PR #400](https://github.com/bytedance/Protenix/pull/400)

**Source** · [`protenix/data/msa/msa_utils.py:107-118`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/data/msa/msa_utils.py#L107-L118)

After residue 10 of 1UBQ, insert `a.` in a second A3M record. `MSACore.sequences_to_array` returns 2 at column index 10. The record contains one lowercase inserted amino acid and one gap in an insertion column, so the count is 1. The feature exaggerates insertion length.

**Proposed fix**  Ignore `.` when counting inserted residues.

### K03 · Boltz-2 — Grouping by sequence overwrites per-chain cyclicity

`known_upstream_issue` · P1, P3 · **HIGH** · `M1_state_order` · [`bknown`](#run-bknown) · CPU exit 0

[PR #728](https://github.com/jwohlwend/boltz/pull/728)

**Source** · [`src/boltz/data/parse/schema.py:1036-1037`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/schema.py#L1036-L1037) · [`src/boltz/data/parse/schema.py:1159-1181`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/schema.py#L1159-L1181) · [`src/boltz/data/parse/schema.py:1301-1308`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/parse/schema.py#L1301-L1308)

Supply identical 76-residue 1UBQ sequences with A linear and B cyclic. This is a topology fixture using a real sequence and an RDKit residue cache. The schema requires periods `(A=0, B=76)`. With A first, both periods are 0. With B first, both are 76. Parsing order controls the topology feature for the second copy.

**Proposed fix**  Include cyclicity and modification identity in the entity grouping key.

### K04 · Boltz-2 — Template direction normalization acts on a singleton axis

`known_upstream_issue` · P1, P4 · **HIGH** · `M3_typo_lut` · [`template`](#run-template) · CPU exit 0

[Issue #747](https://github.com/jwohlwend/boltz/issues/747) · [PR #750](https://github.com/jwohlwend/boltz/pull/750)

**Source** · [`src/boltz/model/modules/trunkv2.py:470-480`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/trunkv2.py#L470-L480)

Parse 1UBQ mmCIF and a water-stripped PDB derived from it. Each yields 76 valid frames with maximum Cα component error 1.862 × 10⁻⁶ Å. Capture the direction channels before `TemplateV2Module.a_proj` with no trunk blocks. For both formats 5,700/5,700 off-diagonal vectors differ from unit norm by more than 10⁻⁴. Pair (0,1) gives `[−1,1,1]`, norm 1.7320508, versus the independently rotated and normalized `[−0.30671291,0.91419,0.26492231]`. Axis-wise sign replacement discards angular information.

**Proposed fix**  Take the vector norm across the length-three coordinate axis (`dim=-2`) before squeezing.

### K05 · Chai-1 — Monomer aggregate score uses a zero interface term

`known_upstream_issue` · P2 · **MEDIUM-HIGH** · `M3_typo_lut` · [`chclash`](#run-chclash) · CPU exit 0

[PR #431](https://github.com/chaidiscovery/chai-lab/pull/431)

**Source** · [`chai_lab/ranking/rank.py:94-99`](https://github.com/chaidiscovery/chai-lab/blob/27e6055bed9e2abeb455674108aaec453a42d84e/chai_lab/ranking/rank.py#L94-L99)

Run `rank` on 1A3N chain A alone with fixed PAE bin 3 and no inter-chain clashes. There is no interface. The monomer pTM reference is 0.8642983436584473, while the aggregate is 0.17285966873168945, exactly one fifth to rounding. Absolute confidence cutoffs shift.

**Proposed fix**  Use pTM alone when the input contains one chain.

### K06 · Foundry RF3 — The chain pTM field holds mean pLDDT

`known_upstream_issue` · P2 · **HIGH** · `M3_typo_lut` · [`found`](#run-found) + [`rfscore`](#run-rfscore) · CPU exit 0

[Issue #432](https://github.com/RosettaCommons/foundry/issues/432)

**Source** · [`models/rf3/src/rf3/utils/predicted_error.py:295-300`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L295-L300) · [`models/rf3/src/rf3/utils/predicted_error.py:378-381`](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L378-L381)

For 1UBQ give all real atoms pLDDT bin 40 of 50 and tokens PAE bin 4 of 64. The exported `chain_ptm` is `[0.81]`, matching the mean pLDDT. The independent pTM kernel gives 0.6522206070964884, which should round to `[0.65]`. A chain-level global accuracy filter reads a local metric.

**Proposed fix**  Compute pTM from the within-chain PAE distribution before rounding.

### K07 · Chemprop v2 — Missing targets inflate the positive class

`known_upstream_issue` · P2 · **HIGH** · `M3_typo_lut` · [`chem`](#run-chem) · CPU exit 0

[PR #1448](https://github.com/chemprop/chemprop/pull/1448)

**Source** · [`chemprop/data/samplers.py:48-54`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/data/samplers.py#L48-L54)

On all 500 rows of `classification.csv`, 185 have at least one observed positive label and none have all tasks missing. `ClassBalanceSampler` treats 341 as positive, 156 extra. Balanced epoch length is 318 versus `2 × min(185,315) = 370`. Truth-value reduction counts NaN as true.

**Proposed fix**  Use `np.any(np.isfinite(Y) & (Y == 1), axis=1)` and treat entirely unlabeled rows separately.

### K08 · Chemprop v2 — Pooled multi-task R² rewards differences between endpoints

`known_upstream_issue` · P2 · **HIGH** · `M3_typo_lut` · [`chem`](#run-chem) · CPU exit 0

[PR #1431](https://github.com/chemprop/chemprop/pull/1431)

**Source** · [`chemprop/nn/metrics.py:184-199`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/nn/metrics.py#L184-L199)

Predict each column’s mean for `homo` and `gap` on 499 molecules in `regression/mol_multitask.csv`. `R2Score` returns 0.9722861647605896. Independent within-task residual and total sums of squares give −1.1920929 × 10⁻⁷ and +1.1920929 × 10⁻⁷, mean zero. Flattening tasks makes a constant-per-task baseline appear strongly predictive.

**Proposed fix**  Maintain separate finite-label sums per task and average defined task R² values.

## 4. Resolved on the current upstream branch

### R01 · BoltzGen — SMILES element identities recovered in mmCIF

`resolved_on_main` · P1 · **HIGH** · `M3_typo_lut` · [`bgtest`](#run-bgtest) · CPU exit 0

**Source** · [`src/boltzgen/data/parse/schema.py:1155-1164`](https://github.com/HannesStark/boltzgen/blob/28419560bb0edb17f5731de9942218f32e8f0cf2/src/boltzgen/data/parse/schema.py#L1155-L1164) · [`src/boltzgen/data/data.py:289-305`](https://github.com/HannesStark/boltzgen/blob/28419560bb0edb17f5731de9942218f32e8f0cf2/src/boltzgen/data/data.py#L289-L305) · [`src/boltzgen/data/write/mmcif.py:158-175`](https://github.com/HannesStark/boltzgen/blob/28419560bb0edb17f5731de9942218f32e8f0cf2/src/boltzgen/data/write/mmcif.py#L158-L175)

Run the identical six-ligand parser and writer in separate processes against installed BoltzGen 0.3.2 and the pinned upstream checkout. At heavy-atom positions 0–4, RDKit gives `[Na, Ca, Mg, Zn, Na]`. The installed mmCIF gives `[N, C, X, X, N]` (5/29 mismatches). Upstream gives the expected five elements and 0/29 mismatches. The newer helper recognizes SMILES component names and retains valid element prefixes. The confirmed resolution is specific to mmCIF. The current PDB writer remains affected in A01.

**Upstream remedy**  Keep the ligand-aware `elem_from_name` branch and use it consistently in the PDB path.

## 5. Clean controls

### C01 · OpenFold3 — Annotated SDF round trip preserves the tested chemistry

`verified_clean_control` · P1 · [`ofcif`](#run-ofcif) · CPU exit 0

**Source** · [`openfold3/core/data/primitives/structure/query.py:519-550`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/primitives/structure/query.py#L519-L550) · [`openfold3/core/data/io/structure/mol.py:47-82`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/io/structure/mol.py#L47-L82) · [`openfold3/core/data/io/structure/mol.py:85-123`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/data/io/structure/mol.py#L85-L123)

Use chiral ibuprofenate, choline and sodium acetylsalicylate with seed 102. All three canonical isomeric SMILES after OpenFold3 construction, annotated SDF write and read match direct RDKit parsing. Structure and reread charges are `[−1, +1, 0]` and heavy-atom counts are `[15, 7, 14]`. This checks the specified stereo center and the disconnected salt on these inputs.

### C02 · Protenix and OpenFold3 — Global pTM agrees with independent bin arithmetic

`verified_clean_control` · P2, P4 · [`scores`](#run-scores) · CPU exit 0

**Source** · [`protenix/model/sample_confidence.py:448-471`](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/sample_confidence.py#L448-L471) · [`openfold3/core/metrics/confidence.py:130-155`](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/confidence.py#L130-L155)

For the A05 198-token 1MBO fixture, set the within-chain bin to 2 and the cross-chain bins to 1, 12 and 6. Define `d₀(n) = 1.24 × (max(n,19) − 15)^(1/3) − 1.8`, `cₖ = (k + 0.5)/2 Å` and `K(n,k) = 1 / (1 + (cₖ/d₀)²)`. For concentrated logits take the mean of K over all target columns for each framed row, then the maximum over those rows. The independent float64 result is 0.9699883341542699. Both packages return 0.9699883460998535, absolute error 1.195 × 10⁻⁸.

### C03 · Boltz-2 — Ligand pLDDT scale and residue averages survive mmCIF export

`verified_clean_control` · P1, P4 · [`bolt`](#run-bolt) · CPU exit 0

**Source** · [`src/boltz/data/write/mmcif.py:190-222`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/mmcif.py#L190-L222) · [`src/boltz/data/write/mmcif.py:232-292`](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/mmcif.py#L232-L292)

Feed token values 0.42 through 0.85 in steps of 0.01 to the seven-ligand A01 input. Gemmi reads all 44 B factors as 42 through 85. The seven local QA values `[42,43,44,45,52.5,65,78]` agree with independent means using RDKit atom counts. Both maximum absolute errors are zero at written precision.

### C04 · Chemprop v2 — Finite-label masking, scaling and bond features agree

`verified_clean_control` · P1, P2, P4 · [`chem`](#run-chem) · CPU exit 0

**Source** · [`chemprop/data/datasets.py:138-155`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/data/datasets.py#L138-L155) · [`chemprop/nn/transforms.py:45-51`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/nn/transforms.py#L45-L51) · [`chemprop/models/model.py:152-157`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/models/model.py#L152-L157) · [`chemprop/featurizers/bond.py:63-85`](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/featurizers/bond.py#L63-L85)

On the first 40 `homo`/`gap` rows, mask every fourth first-column value and every seventh second-column value starting at index 2. There are 64 observed and 16 missing values. The largest standardized difference from NumPy’s per-column population z-score is 8.882 × 10⁻¹⁶. Inverse scaling has zero finite-value error and zero mask mismatches. Separately, on A17’s 106 observed and 14 missing classification labels the normal training sanitation (`isfinite`, then `nan_to_num`) gives MSE 0.299975723028183, identical to direct finite indexing. For 296 bonds from 20 solubility molecules, single/double/triple/aromatic counts are 165/12/2/117 with zero type, conjugation or ring mismatches against direct RDKit queries.

## 6. Cleanup confirmation

The designated remote evaluation directory was removed in full on 31 December 2026 at 06:46:09 UTC, including temporary checkouts, dependencies, scripts, input copies, caches and outputs. A separate SSH session at 06:46:14 UTC confirmed that neither a directory entry nor a symbolic link remained at the designated location. The reproducible code and numerical comparisons are retained in this report.

## Appendix. Reproduction materials

### Input provenance

Use the first coordinate model of each uncompressed PDBx/mmCIF file with its uppercase accession and `.cif` extension. SHA-256 identifies the exact files used. The PDB input to the template check is generated from the matched mmCIF so that differences in deposition versions cannot affect that comparison.

| Structure | Use | SHA-256 of mmCIF |
|---|---|---|
| [1UBQ](https://www.rcsb.org/structure/1UBQ) | Ubiquitin, monomer, template and alignment | `056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6` |
| [1MBO](https://www.rcsb.org/structure/1MBO) | Myoglobin and ligand token counts, coordinates | `74e4c55124cda768796f3f448a442365c2a111ddfa90dd052b3516b30898d496` |
| [1A3N](https://www.rcsb.org/structure/1A3N) | Hemoglobin A/B geometry, sequence and boundaries | `7cd2eb16d3469a3ef32864f33ee2ca09258b1b1fff2c1c83214b9af3087f93dd` |
| [1BNA](https://www.rcsb.org/structure/1BNA) | Duplex DNA and chain-specific reductions | `76d550f32963de46f4f3c63caacb530f91a24f333fbc4312766d240b14e8cf30` |

Chemprop’s [solubility](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/regression.csv), [classification](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/classification.csv) and [multi-task regression](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/regression/mol_multitask.csv) tables come from the pinned source tree. The first three classification endpoints are NR-AR, NR-AR-LBD and NR-AhR. SMILES, CCD identifiers, masks and synthetic perturbations are literal inputs to the code below. The two topology and template blocks use named RDKit amino-acid references with 2D ideal conformers to avoid a separate reference database. K04 compares against the experimental Cα coordinates.

### Runtime and procedure

The CPU was an AMD EPYC 9K65. All final invocations used CPython 3.12.13 and PyTorch 2.11.0+cu128 with CUDA devices hidden and tensors on CPU. Use a clean writable working directory outside the source trees. Put the four input files there. The only relative checkout name required by the code is `cp` for the pinned Chemprop source and its test tables. Other output filenames are disposable relative files. Set the following before starting the interpreter.

```sh
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HF_HUB_OFFLINE=1 AWS_EC2_METADATA_DISABLED=true
```

| Assays | Numerical and parsing dependencies used |
|---|---|
| `ofcif`, `msa_check`, `scores`, `pxfull`, `state`, `bgtest` | NumPy 2.0.2, SciPy 1.18.1, RDKit 2026.9.3, Biotite 1.8.0, Gemmi 0.7.5 |
| `bolt`, `boltpad`, `bknown`, `template` | NumPy 1.26.4, RDKit 2026.9.3, Gemmi 0.6.5, ModelCIF 1.2, Biopython 1.89 |
| `found`, `rfscore` | NumPy 2.0.2, SciPy 1.18.1, Biotite 2.0.0, RDKit 2026.9.2, Gemmi 0.7.5 |
| `chclash` | NumPy 1.26.4, Gemmi 0.6.7 |
| `chem` | NumPy 2.0.2, pandas 3.1.2, RDKit and cuik-molmaker-pin 2026.9.2, scikit-learn 1.10.0 |

Use the package dependencies appropriate to each source revision and keep the NumPy and SciPy versions paired. The table lists principal dependency versions. Transitive dependencies are omitted. Put the corresponding source imports ahead of installed package copies. Use the repository root for OpenFold3, Protenix, Chai-1 and Chemprop, the repository’s `src` directory for Boltz, BoltzGen and AtomWorks, and Foundry’s `models/rf3/src` and `src` directories for RF3. The alignment and cross-tool scoring blocks require both OpenFold3 and Protenix.

Run each Python block in a fresh process with `python -B` and the working directory above. For R01, repeat `bgtest` in another process importing installed BoltzGen 0.3.2 with the checkout excluded. The final set comprises 14 distinct blocks and 15 successful invocations. The scripts print measurements for comparison with the cards. Temporary dependency ordering was corrected after a NumPy/SciPy import conflict during replay. All affected blocks were rerun successfully with the versions above. A zero exit alone is not a passing scientific comparison. Some blocks also print auxiliary values that do not contribute additional cases.

### Executed Python

<a id="run-ofcif"></a>

#### ofcif · OpenFold3 component metadata and SDF

<details>
<summary>Show Python</summary>

```python
import biotite.structure as st, biotite.structure.info as info, numpy as np, gemmi, random
from openfold3.core.data.io.structure.cif import write_structure
from openfold3.core.data.primitives.structure.query import structure_with_ref_mol_from_smiles
from openfold3.core.data.resources.residues import CHEM_COMP_TYPE_TO_MOLECULE_TYPE as lut
from rdkit import Chem
from openfold3.core.data.io.structure.mol import write_annotated_sdf, read_single_annotated_sdf
a = []
for i, code in enumerate(['ALA', 'DAL', 'GLY', 'DLY', 'SEP']):
    x = info.residue(code)
    x = x[x.element != 'H']
    typ = info.get_from_ccd('chem_comp', code, 'type').as_item()
    print('ref', code, typ, len(x))
    x.chain_id[:] = chr(65 + i)
    x.set_annotation('entity_id', np.repeat(str(i + 1), len(x)))
    x.set_annotation('molecule_type_id', np.repeat(lut[typ.upper()], len(x)))
    a.append(x)
a = st.concatenate(a)
write_structure(a, 'out.cif')
b = gemmi.cif.read_file('out.cif').sole_block()
print('OF cif', list(zip(b.find_values('_chem_comp.id'), b.find_values('_chem_comp.type'))))
for i, s in enumerate(['CC(C)Cc1ccc([C@@H](C)C(=O)[O-])cc1', 'C[N+](C)(C)CCO', '[Na+].CC(=O)Oc1ccccc1C(=O)[O-]']):
    r = structure_with_ref_mol_from_smiles(s, 'X', rng=random.Random(102))
    ref = r.processed_reference_mols[0].mol
    write_annotated_sdf(ref, 'm.sdf')
    m = read_single_annotated_sdf('m.sdf')
    print('OF SDF', i, Chem.MolToSmiles(m), Chem.MolToSmiles(Chem.MolFromSmiles(s)), r.atom_array.charge.sum(), Chem.GetFormalCharge(m), len(r.atom_array), m.GetNumAtoms())
```

</details>

<a id="run-bolt"></a>

#### bolt · Boltz-2 A3M, SMILES and writer

<details>
<summary>Show Python</summary>

```python
from pathlib import Path
import gemmi, numpy as np, torch
from rdkit import Chem
from boltz.data.parse.schema import parse_boltz_schema
from boltz.data.parse.a3m import parse_a3m
from boltz.data.write.mmcif import to_mmcif
from boltz.data.write.pdb import to_pdb
from boltz.data.tokenize.boltz2 import tokenize_structure
from boltz.data import const
q = gemmi.one_letter_code([r.name for r in gemmi.read_structure('1UBQ.cif')[0][0].get_polymer()])
p = Path('ubq.a3m')
for w in [76, 38]:
    p.write_text(''.join(('>' + str(i) + '\n' + '\n'.join((x[j:j + w] for j in range(0, len(x), w))) + '\n' for i, x in enumerate([q, q[:43] + 'A' + q[44:]]))))
    m = parse_a3m(p, None)
    from Bio import SeqIO
    print('fasta sizes', [len(rec.seq) for rec in SeqIO.parse(p, 'fasta')])
    print('A3M', w, len(m.sequences), m.sequences.tolist())
smis = ['[Na+]', '[Ca+2]', '[Mg+2]', '[Zn+2]', '[Na+].CC(=O)Oc1ccccc1C(=O)[O-]', 'CC(=O)Nc1ccc(O)cc1', 'CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1']
t = parse_boltz_schema('ions', dict(version=1, sequences=[dict(ligand=dict(id=chr(i + 65), smiles=s)) for i, s in enumerate(smis)]), {}, boltz_2=True)
s = t.structure
tok, _ = tokenize_structure(s)
print('tokens', len(tok), s.residues['name'])
scores = (torch.arange(len(tok), device='cpu') + 42) / 100
cif = to_mmcif(s, scores, boltz2=True)
pdb = to_pdb(s, scores, boltz2=True)
bl = gemmi.cif.read_string(cif).sole_block()
symbols = list(bl.find_values('_atom_site.type_symbol'))
pdbsym = [x[76:78].strip() for x in pdb.splitlines() if x.startswith('HETATM')]
ref = [a.GetSymbol().upper() for sm in smis for a in Chem.MolFromSmiles(sm).GetAtoms()]
print('types', len(symbols), len(pdbsym), len(ref), [(i, a, b, c) for i, (a, b, c) in enumerate(zip(ref, symbols, pdbsym)) if a != b or a != c])
print('b', max(abs(np.array(list(bl.find_values('_atom_site.B_iso_or_equiv')), float) - np.arange(42, len(tok) + 42))))
print('qa', list(bl.find_values('_ma_qa_metric_local.metric_value')))
print('symbols RDKit', [(i, Chem.MolToSmiles(m), sum((a.GetFormalCharge() for a in m.GetAtoms()))) for i, m in t.extra_mols.items()])
print('bond histogram', np.unique(s.bonds['type'], return_counts=True), const.bond_type_ids)
edges = np.cumsum([0] + [Chem.MolFromSmiles(x).GetNumAtoms() for x in smis])
expected = [np.arange(i+42, j+42).mean() for i,j in zip(edges, edges[1:])]
qa = np.array(list(bl.find_values('_ma_qa_metric_local.metric_value')), float)
print('max error by group', np.max(abs(qa-expected)))
```

</details>

<a id="run-bgtest"></a>

#### bgtest · BoltzGen export on both revisions

<details>
<summary>Show Python</summary>

```python
import gemmi
from pathlib import Path
from boltzgen.data.parse.schema import YamlDesignParser
from boltzgen.data.write.mmcif import to_mmcif
from boltzgen.data.write.pdb import to_pdb
from rdkit import Chem
p = YamlDesignParser(Path('.'))
smis = ['[Na+]', '[Ca+2]', '[Mg+2]', '[Zn+2]', '[Na+].CC(=O)Oc1ccccc1C(=O)[O-]', 'CC(=O)Nc1ccc(O)cc1']
s = p.parse_boltzgen_schema('ligs', {'entities': [{'ligand': {'id': chr(65 + i), 'smiles': sm}} for i, sm in enumerate(smis)]}, {}, Path('.')).structure
print(s.residues['name'], len(s.atoms))
cif = to_mmcif(s)
pdb = to_pdb(s)
els = [e.upper() for e in gemmi.cif.read_string(cif).sole_block().find_values('_atom_site.type_symbol')]
pels = [x[76:78].strip().upper() for x in pdb.splitlines() if x.startswith('HETATM')]
ref = [a.GetSymbol().upper() for sm in smis for a in Chem.MolFromSmiles(sm).GetAtoms()]
print(len(els), len(pels), len(ref), [(i, a, b, c) for i, (a, b, c) in enumerate(zip(ref, els, pels)) if a != b or a != c])
```

</details>

<a id="run-found"></a>

#### found · RF3 confidence output

<details>
<summary>Show Python</summary>

```python
import torch as t, numpy as np
from omegaconf import OmegaConf
from atomworks.io.utils.io_utils import get_structure
from biotite.structure.io.pdbx import CIFFile
from biotite.structure import get_residue_starts
from rf3.utils.predicted_error import compile_af3_style_confidence_outputs as compile_out
cfg = OmegaConf.create({k: dict(n_bins=b, max_value=m) for k, b, m in [('plddt', 50, 1.0), ('pde', 64, 32.0), ('pae', 64, 32.0)]})
for code in ['1BNA', '1UBQ']:
    a = get_structure(CIFFile.read(code + '.cif'), model=1)
    a = a[~a.hetero]
    starts = get_residue_starts(a)
    key = a.chain_id[starts]
    count = np.diff(np.r_[starts, len(a)])
    m = t.arange(23)[None] < t.tensor(count)[:, None]
    n = len(key)
    p = t.full((1, n, n, 64), -80.0)
    p[:, :, :, 4] = 0
    if code == '1BNA':
        p[:, :12, 12:, 4] = -80.0
        p[:, :12, 12:, 1] = 0
        p[:, 12:, :12, 4] = -80.0
        p[:, 12:, :12, 16] = 0
    l = t.full((1, n, 23, 50), -80.0)
    l[:, :, :, 40] = 0
    res = compile_out(l.flatten(2), p, t.zeros_like(p), key, m, a, cfg)
    c = res['confidences']
    print(code, len(a), len(c['atom_plddts']), res['summary_confidences'])
    print('token ids', key[:15], a.res_id[starts][:15], c['token_res_ids'][:15], np.sum(c['token_res_ids'] != a.res_id[starts]))
    if code == '1BNA':
        M = np.array(c['pae'])
        print('direct PAE', M[:12, 12:].mean(), M[12:, :12].mean())
    else:
        print('pTM reference', 1 / (1 + (2.25 / (1.24 * (n - 15) ** (1 / 3) - 1.8)) ** 2))
```

</details>

<a id="run-pxfull"></a>

#### pxfull · Protenix full confidence summary

<details>
<summary>Show Python</summary>

```python
import torch as t, gemmi
from ml_collections import ConfigDict
from protenix.model.sample_confidence import _compute_full_data_and_summary
a = gemmi.read_structure('1MBO.cif')[0][0]
poly = list(a.get_polymer())
non = [r for r in a.get_ligands() if r.name in ('HEM', 'OXY')]
coords = t.tensor([at.pos.tolist() for r in poly + non for at in r])[None]
n = len(poly)
m = coords.shape[1]
idx = t.repeat_interleave(t.arange(n), t.tensor([len(r) for r in poly]))
idx = t.cat([idx, t.arange(n, n + m - len(idx))])
ids = t.repeat_interleave(t.arange(3), t.tensor([n] + [len(r) for r in non]))
N = len(ids)
bins = t.tensor([[2, 1, 12], [1, 2, 6], [12, 6, 2]])[ids[:, None], ids[None, :]]
log = t.full((1, N, N, 64), -80.0).scatter_(-1, bins[None, :, :, None], 0.0)
u = {'min_bin': 0.0, 'max_bin': 32.0, 'no_bins': 64}
cfg = ConfigDict(dict(metrics=dict(clash=dict(af3_clash_threshold=1.1)), loss=dict(pae=u, pde=u, plddt=dict(min_bin=0.0, max_bin=1.0, no_bins=50))))
s, d = _compute_full_data_and_summary(cfg, log, t.zeros(1, m, 50), t.zeros_like(log), t.ones(N, N), ids, ids != 2, coords, idx, (idx < n).long(), 3, return_full_data=True)
print('PXsummary', coords.shape, ids.shape, 'ptm', s[0]['ptm'], 'chain iptm', s[0]['chain_iptm'], 'frame mask', d[0]['token_has_frame'].sum())
for k in ['chain_pair_pae_min', 'chain_pair_pae_mean']:
    print(k, s[0][k].tolist())
print('pae-full', d[0]['token_pair_pae'][:n, -2:].shape, d[0]['token_pair_pae'][:n, -2:].unique())
```

</details>

<a id="run-boltpad"></a>

#### boltpad · Boltz-2 masked neighbors

<details>
<summary>Show Python</summary>

```python
import torch as t, numpy as np, gemmi
from boltz.model.modules.confidencev2 import ConfidenceHeads
from boltz.data import const
a, b = [list(c.get_polymer()) for c in list(gemmi.read_structure('1A3N.cif')[0])[:2]]
na = len(a)
n = na + len(b)
xyz = t.tensor([[r[k][0].pos.tolist() for k in ['N', 'CA', 'C']] for r in a + b])
xyz -= xyz[na + 20, 1].clone()
rep = xyz[:, 1].numpy()
dd = np.linalg.norm(rep[:, None] - rep[None, :], axis=2)
inter = np.zeros(n, bool)
inter[:na] = (dd[:na, na:] < 8).any(1)
inter[na:] = (dd[na:, :na] < 8).any(1)
near = (np.linalg.norm(rep, axis=1) < 8) & ~inter & (np.arange(n) >= na)
v = np.where(near, 0.21, 0.91)
print('n', na, n, 'inter', inter.sum(), 'near', near.sum(), 'reference', np.average(v, weights=np.where(inter, 10, 1)))
t.manual_seed(77)
model = ConfidenceHeads(50, 2).eval()
with t.no_grad():
    model.to_plddt_logits.weight.copy_(t.eye(50))
    for pad in [0, 2]:
        N = n + pad
        s = t.full((1, N, 50), -80.0)
        s[0, t.arange(n), t.tensor(np.where(near, 10, 45))] = 0.0
        ids = t.tensor([[0] * na + [1] * len(b) + [0] * pad])
        zero = t.zeros((1, N, N, 2))
        f = {'mol_type': t.full_like(ids, const.chain_type_ids['PROTEIN']), 'asym_id': ids, 'token_pad_mask': (t.arange(N) < n)[None].float(), 'atom_pad_mask': t.ones(1, 3 * n), 'atom_to_token': t.eye(N)[:n].repeat_interleave(3, 0)[None], 'frames_idx': t.cat([t.arange(n * 3).reshape(n, 3), t.zeros(pad, 3, dtype=t.long)])[None]}
        x = xyz.reshape(1, -1, 3)
        repmask = t.eye(N)[:, :n].repeat_interleave(3, dim=-1)
        repmask[:, ::3] = 0
        repmask[:, 2::3] = 0
        ca = repmask[None] @ x
        o = model(s, zero, x, t.cdist(ca, ca), f, t.zeros(1, N, N, 64))
        assert o['ptm'].item() > 0
        print('pad', pad, [(k, o[k].item()) for k in ['complex_iplddt', 'complex_plddt', 'ptm', 'iptm']])
```

</details>

<a id="run-chclash"></a>

#### chclash · Chai-1 aggregate ranking

<details>
<summary>Show Python</summary>

```python
import gemmi, numpy as np, torch as t
from chai_lab.ranking.rank import rank
from chai_lab.ranking.clashes import get_scores
s = gemmi.read_structure('1A3N.cif')[0]
chains = [c.get_polymer() for c in list(s)[:2]]
A, B = [np.array([a.pos.tolist() for r in c for a in r]) for c in chains]
ca, cb = (A.mean(0), B.mean(0))
mapper = [t.repeat_interleave(t.arange(len(c)), t.tensor([len(r) for r in c])) for c in chains]

def test(a, b, delta):
    x = np.concatenate([a, b])
    ids = t.tensor([1] * len(a) + [2] * len(b))[None]
    ii = t.cat([mapper[0], mapper[1] + len(chains[0])]) if len(b) else mapper[0]
    N = int(ii.max()) + 1
    ac = t.tensor(x[None], dtype=t.float32)
    mask = t.ones_like(ids, dtype=t.bool)
    cid = t.tensor([[1] * len(chains[0]) + [2] * (N - len(chains[0]))])
    p = t.full((1, N, N, 64), -40.0)
    p[:, :, :, 3] = 0
    score = rank(ac, mask, ii[None], cid.bool(), cid, t.zeros_like(cid), cid.bool(), t.zeros(1, len(x), 50), (t.arange(50) + 0.5) / 50, p, (t.arange(64) + 0.5) / 2)
    pt = score.ptm_scores
    h = int(score.clash_scores.total_inter_chain_clashes)
    expect = 0.2 * pt.complex_ptm + 0.8 * pt.interface_ptm if len(b) else pt.complex_ptm
    print('test', len(a), len(b), delta, 'contacts', h, 'ptm', pt.complex_ptm.item(), 'iptm', pt.interface_ptm.item(), 'reported', score.aggregate_score.item(), 'expected', expect.item())
test(A, B[:0], None)
frac = 0.4460000000000003
delta = frac * (ca - cb)
test(A, B + delta, delta)
print('independent contacts', (np.linalg.norm(A[:,None]-(B+delta)[None],axis=2)<1.1).sum())
```

</details>

<a id="run-rfscore"></a>

#### rfscore · RF3 metric manager and ranking

<details>
<summary>Show Python</summary>

```python
import torch as t, numpy as np
from atomworks.io.utils.io_utils import get_structure
from biotite.structure.io.pdbx import CIFFile
from biotite.structure import get_residue_starts, filter_nucleotides, filter_amino_acids
from rf3.metrics.predicted_error import ComputeIPTM, ComputePTM
for code in ['1BNA', '1UBQ']:
    a = get_structure(CIFFile.read(code + '.cif'), model=1)
    a = a[~a.hetero]
    a = a[get_residue_starts(a)]
    ids = t.tensor(np.unique(a.chain_id, return_inverse=True)[1])
    n = len(ids)
    dna = filter_nucleotides(a)
    protein = filter_amino_acids(a)
    lig = t.tensor(~(dna | protein))
    p = t.full((1, n, n, 64), -80.0)
    p[:, :, :, 4] = 0
    from rf3._core.metrics.metric import MetricManager
    result = MetricManager.from_metrics({'ptm': ComputePTM(), 'iptm': ComputeIPTM()})(network_input={'f': {'asym_id': ids, 'is_ligand': lig}}, network_output={'pae': p})
    print('manager output', result)
    ip = ComputeIPTM().compute(p, ids, lig)
    pt = ComputePTM().compute(p, ids)
    print(code, 'nuc', dna.sum(), 'aa', protein.sum(), 'lig', lig.sum().item(), 'truthPPentries', np.sum(np.outer(protein, protein) & (a.chain_id[:, None] != a.chain_id[None])), 'iptm', ip, 'ptm', pt)
    if code == '1UBQ':
        from rf3.inference_engines.rf3 import compute_ranking_score
        print('rank', compute_ranking_score(float(ip['iptm_0']), float(pt['ptm_0']), False), compute_ranking_score(None, float(pt['ptm_0']), False))
```

</details>

<a id="run-msa_check"></a>

#### msa_check · Alignment features and pairing

<details>
<summary>Show Python</summary>

```python
import numpy as np, gemmi, biotite.structure as st
from protenix.data.msa.msa_featurizer import InferenceMSAFeaturizer as IM
from protenix.data.msa.msa_utils import MSACore, PROTEIN_CHAIN
from openfold3.core.data.io.sequence.msa import parse_a3m, parse_stockholm

def seq(p, c):
    return gemmi.one_letter_code([r.name for r in gemmi.read_structure(p + '.cif')[0][c].get_polymer()])

def make(seqs, us, ps):
    cs = []
    for i, q in enumerate(seqs):
        a = st.AtomArray(len(q))
        a.res_id = np.arange(1, len(q) + 1)
        a.chain_id[:] = chr(65 + i)
        a.set_annotation('centre_atom_mask', np.ones(len(q), int))
        a.set_annotation('asym_id_int', np.full(len(q), i))
        cs.append(a)
    arg = [dict(proteinChain=dict(sequence=q, count=1, unpairedMsa=u, pairedMsa=p)) for q, u, p in zip(seqs, us, ps)]
    return IM.make_msa_feature(arg, st.concatenate(cs))
q = seq('1UBQ', 0)
wt = '>1UBQ\n' + q + '\n'
print('wt', q)
mut = q[:43] + 'A' + q[44:]
d = make([mut], [wt], [''])
print('stale I44A', d['msa'].shape, d['msa'][:, 43], d['profile'][43, [0, 9]])
qc = make([mut], ['>1UBQ_I44A\n' + mut + '\n'], [''])
print('replaced query I44A', qc['msa'].shape, qc['msa'][:, 43], qc['profile'][43, [0, 9]])
d = make([q], [wt + '>hit\n' + mut + '\n'], [''])
print('single', d['msa'].shape, d['msa'][:, 43], d['profile'][43, [0, 9]])
a, b = [seq('1A3N', j) for j in [0, 1]]
# Header and alternate-row fixtures are synthetic pairing probes.
ps = ['>sp|P69905|HBA_HUMAN\n' + a + '\n>sp|P01942|HBA_MOUSE\n' + a[:-1] + 'A\n', '>sp|P68871|HBB_HUMAN\n' + b + '\n>sp|P02088|HBB_MOUSE\n' + b[:-1] + 'A\n']
for h in (ps, [x.replace(x.splitlines()[0], '>query') for x in ps]):
    d = make([a, b], ['', ''], h)
    print('paired', d['prot_paired_num_alignments'], d['msa'].shape, d['msa'][:, [len(a) - 1, -1]], 'exact copies', np.all(d['msa'] == d['msa'][0], axis=1).sum())
x = q[:10] + 'aa' + q[10:]
z = q[:10] + 'a.' + q[10:]
mx = MSACore.sequences_to_array([q, z], PROTEIN_CHAIN)
print('known399', mx[1][1, 10], 1)
m = parse_a3m(wt + '>hit\n' + x + '\n')
s = parse_stockholm('# STOCKHOLM 1.0\nq ' + q[:10] + '--' + q[10:] + '\nh ' + x + '\n//\n')
print('OF MSA', m.msa.shape, (m.msa != np.array([list(q)] * 2)).sum(), m.deletion_matrix[1, 10], m.deletion_matrix.sum(), np.array_equal(m.msa, s.msa), np.array_equal(m.deletion_matrix, s.deletion_matrix))
```

</details>

<a id="run-scores"></a>

#### scores · OpenFold3 and Protenix score arithmetic

<details>
<summary>Show Python</summary>

```python
import gemmi, torch as t, numpy as np, math
from openfold3.core.metrics import confidence as oc, sample_ranking as os
from protenix.model import sample_confidence as p
t.set_default_device('cpu')
st = gemmi.read_structure('1MBO.cif')
a = st[0][0]
lens = {r.name: len(r) for r in a.get_ligands()}
lens['A'] = len(a.get_polymer())

def kernel(n, k):
    return 1 / (1 + ((k * 0.5 + 0.25) / (1.24 * (max(19, n) - 15) ** (1 / 3) - 1.8)) ** 2)
for last in ['OXY', 'SO4']:
    names = ['A', 'HEM', last]
    ids = t.repeat_interleave(t.arange(3), t.tensor([lens[i] for i in names]))
    fr = ids.ne(2) if last == 'OXY' else t.ones_like(ids, dtype=t.bool)
    lig = ids != 0
    bins = t.tensor([[2, 1, 12], [1, 2, 6], [12, 6, 2]])[ids[:, None], ids[None, :]]
    logits = t.full((1, len(ids), len(ids), 64), -80.0).scatter_(-1, bins[None, :, :, None], 0.0)
    prob = logits.softmax(-1)
    ab, ac, bc = [kernel(lens[names[i]] + lens[names[j]], k) for i, j, k in [(0, 1, 1), (0, 2, 12), (1, 2, 6)]]
    ref = [(ab + ac) / 2, (ab + bc) / 2, (ac + bc) / 2]
    print(names, 'n', lens, 'ref', ab, ac, bc, 'means', ref, 'symmetricBC', sum(ref[1:]) / 2)
    for perm in [[0, 1, 2], [0, 2, 1]]:
        alt = t.tensor(perm)[ids]
        out = os.compute_chain_pair_iptm(dict(asym_id=alt + 1, is_ligand=lig, token_mask=t.ones_like(fr)), logits, fr[None], bin_min=0, bin_max=32, no_bins=64)
        print('OF', perm, {k: {j: s.item() for j, s in v.items()} for k, v in out.items()})
        pu = p.calculate_chain_based_ptm(prob, fr, alt, lig, 0, 32, 64)
        print('PX', perm, pu['chain_iptm'].tolist(), pu['chain_pair_iptm_global'][0, 1, 2].item())
    if last == 'OXY':
        pae = (bins * 0.5 + 0.25)[None]
        pp = p.calculate_chain_pair_pae(pae, ids, fr)
        print('PX directed', [(k, v[0, 0, 2].item()) for k, v in pp.items()], 'valid', pae[:, ids == 0][:, :, ids == 2].numel(), 'expected', pae[:, ids == 0][:, :, ids == 2].mean().item())
        target = np.array([[kernel(len(ids), int(k)) for k in row] for row in bins.numpy()])[fr.numpy()].mean(1).max()
        print('C OF PX pTM', target, oc.compute_ptm(logits, fr[None], 0, 32, 64, t.ones_like(fr)).item(), p.calculate_ptm(prob, fr, 0, 32, 64).item())
```

</details>

<a id="run-state"></a>

#### state · OpenFold3 caller state

<details>
<summary>Show Python</summary>

```python
import torch as t, numpy as np, biotite.structure.io.pdbx as pdbx
from openfold3.core.metrics.rasa import compute_disorder
a = pdbx.get_structure(pdbx.CIFFile.read('1UBQ.cif'), model=1)
a = a[~a.hetero]
n = len(a)
a.set_annotation('molecule_type_id', np.zeros(n, int))
a.set_annotation('atom_resolved_mask', np.ones(n, bool))
xyz = a.coord.copy()
p = t.from_numpy(xyz)
for order in [[p, p + t.tensor([3.0, 4.0, 0.0])], [p + t.tensor([3.0, 4.0, 0.0]), p]]:
    a.coord = xyz.copy()
    a.atom_resolved_mask = np.ones(n, bool)
    print('before', n, a.atom_resolved_mask.sum())
    d = compute_disorder({'atom_array': a}, {'atom_positions_predicted': t.stack(order)})
    print('out', d, 'diff', np.sqrt(((a.coord - xyz) ** 2).sum(1).mean()), 'after', a.atom_resolved_mask.sum())
```

</details>

<a id="run-chem"></a>

#### chem · Chemprop calibration, metrics, featurization and loading

<details>
<summary>Show Python</summary>

```python
from pathlib import Path
import chemprop
import torch as t, numpy as np, pandas as pd
from rdkit import Chem
from chemprop.uncertainty.calibrator import PlattCalibrator, RegressionConformalCalibrator
from chemprop.data.samplers import SeededSampler, ClassBalanceSampler
from chemprop.nn.metrics import MSE
from chemprop.featurizers.bond import MultiHotBondFeaturizer
tr = pd.read_csv('cp/tests/data/classification.csv')
reg = pd.read_csv('cp/tests/data/regression.csv').head(20)
mols = [Chem.MolFromSmiles(s) for s in reg.smiles]
print('dataset', len(tr), len(reg), 'valid', sum((x is not None for x in mols)))
y = t.tensor(reg.logSolubility.values[:, None], dtype=t.float32)
p = t.full_like(y, -3.0)
m = t.isfinite(y)
h = t.full_like(y, 0.25)
cal = RegressionConformalCalibrator(0.1).fit(p, h, y, m)
scores = np.sort((np.abs(y.numpy() + 3) - 0.25).ravel())
print('qhat', cal.qhats.item(), 'k=19 ref', scores[18], 'last2', scores[18:], 'half', cal.apply(h)[0].item())
y2 = t.tensor(tr.iloc[:40, 1:4].values, dtype=t.float32)
m2 = t.isfinite(y2)
before = y2.clone()
pred = t.linspace(0.15, 0.85, len(y2))[:, None].expand_as(y2).clone()
z = t.tensor(tr.iloc[40:, 1:4].values, dtype=t.float32)
pl = PlattCalibrator().fit(pred, y2, m2, z)
print('platt', m2.sum().item(), int((y2[m2] != before[m2]).sum()), 'drift', (y2[m2] - before[m2]).abs().max().item(), 'meandrift', y2[m2].mean().item(), before[m2].mean().item(), 'posneg', (z == 1).sum(0).tolist(), (z == 0).sum(0).tolist(), 'arg', before[0], y2[0])
ref = ((pred[m2] - before[m2]) ** 2).mean()
print('mse', ref.item(), MSE()(pred, before.nan_to_num(), m2).item())
s = SeededSampler(len(reg), 101)
it = iter(s)
first = [next(it) for _ in range(8)]
it2 = iter(s)
current = first + list(it)
print('sampler', current, 'unique', len(set(current)), 'missing', sorted(set(range(20)) - set(current)), 'ref', list(iter(SeededSampler(20, 101))))
b = tr.iloc[:, 1:].values
cb = ClassBalanceSampler(b)
print('class', len(cb.pos_idxs), np.sum((b == 1).any(1)), len(cb), np.isnan(b).all(1).sum())
bonds = [z for mol in mols for z in mol.GetBonds()]
ff = MultiHotBondFeaturizer()
U = np.stack([ff(x) for x in bonds])
bt = [1, 2, 3, 1.5]
V = np.array([[float(x.GetBondTypeAsDouble() == n) for n in bt] for x in bonds])
print('bond', U.shape, V.sum(0), np.sum(U[:, 1:5] != V), np.sum(U[:, 5] != [x.GetIsConjugated() for x in bonds]), np.sum(U[:, 6] != [x.IsInRing() for x in bonds]))
from chemprop.nn.metrics import R2Score
qm = pd.read_csv('cp/tests/data/regression/mol_multitask.csv')
u = t.tensor(qm[['homo', 'gap']].to_numpy(), dtype=t.float32)
v = u.nanmean(0).expand_as(u).clone()
print('R2', u.shape, R2Score()(v, u, t.isfinite(u)).item(), 'independent', (1 - ((v - u) ** 2).sum(0) / ((u - u.mean(0)) ** 2).sum(0)).tolist())
from chemprop.data import MoleculeDatapoint, MoleculeDataset, build_dataloader
from chemprop.nn.transforms import UnscaleTransform
Y = before.numpy()
ds = MoleculeDataset([MoleculeDatapoint.from_smi(s, y=row.copy()) for s, row in zip(tr.smiles[:40], Y)])
scaler = ds.normalize_targets()
restored = UnscaleTransform.from_standard_scaler(scaler).eval()(t.tensor(ds.Y, dtype=t.float32))
print('target-scale', int(m2.sum()), 'mask mismatch', int((m2 != restored.isfinite()).sum()), 'maxerr', (before - restored)[m2].abs().max().item())
ds20 = MoleculeDataset([MoleculeDatapoint.from_smi(s, y=np.array([i], dtype=np.float32)) for i, s in enumerate(reg.smiles)])
loader = build_dataloader(ds20, batch_size=4, num_workers=0, seed=101, shuffle=True)
itr = iter(loader)
taken = [next(itr).Y, next(itr).Y]
other = iter(loader)
next(other)
rows = t.cat(taken + [batch.Y for batch in itr]).flatten().int().tolist()
print('loader', rows, len(set(rows)))
print('control finite mask', int(m2.sum()), (before.nan_to_num()[m2]-before[m2]).abs().max().item())
# Regression round trip with a reproducible missingness pattern.
regy = u[:40].clone()
regy[::4,0] = float("nan")
regy[2::7,1] = float("nan")
valid = regy.isfinite()
qds = MoleculeDataset([MoleculeDatapoint.from_smi(s, y=row.numpy().copy()) for s,row in zip(qm.smiles[:40],regy)])
standard = qds.normalize_targets()
x = regy.numpy().astype(np.float64)
ref_z = (x-np.nanmean(x,axis=0))/np.nanstd(x,axis=0)
back = UnscaleTransform.from_standard_scaler(standard).eval()(t.tensor(qds.Y,dtype=t.float32))
print("reg-scale", valid.sum().item(), (back.isfinite()!=valid).sum().item(), np.nanmax(np.abs(qds.Y-ref_z)), (back-regy)[valid].abs().max().item())
```

</details>

<a id="run-bknown"></a>

#### bknown · Boltz-2 topology grouping

<details>
<summary>Show Python</summary>

```python
import gemmi, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from boltz.data.parse.schema import parse_boltz_schema
from boltz.data import const
from boltz.data.tokenize.boltz2 import tokenize_structure
from boltz.data.write.mmcif import to_mmcif
q = gemmi.one_letter_code([r.name for r in gemmi.read_structure('1UBQ.cif')[0][0].get_polymer()])
cache = {}
for letter in sorted(set(q)):
    m = Chem.MolFromSequence(letter)
    for a in m.GetAtoms():
        a.SetProp('name', a.GetPDBResidueInfo().GetName().strip())
    AllChem.Compute2DCoords(m)
    m.GetConformer().SetProp('name', 'Ideal')
    cache[const.prot_letter_to_token[letter]] = m
copies = [dict(protein={'id': k, 'sequence': q, 'cyclic': k == 'B'}) for k in 'AB']
for seq in [copies, copies[::-1]]:
    s = parse_boltz_schema('top', dict(version=1, sequences=seq), cache, boltz_2=True).structure
    print('topology', list(zip(s.chains['name'].tolist(), s.chains['cyclic_period'].tolist())))
```

</details>

<a id="run-template"></a>

#### template · Boltz-2 template geometry

<details>
<summary>Show Python</summary>

```python
import gemmi, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from boltz.data.parse.schema import parse_boltz_schema
from boltz.data import const
from boltz.data.tokenize.boltz2 import tokenize_structure
from boltz.data.write.mmcif import to_mmcif
q = gemmi.one_letter_code([r.name for r in gemmi.read_structure('1UBQ.cif')[0][0].get_polymer()])
cache = {}
for letter in sorted(set(q)):
    m = Chem.MolFromSequence(letter)
    for a in m.GetAtoms():
        a.SetProp('name', a.GetPDBResidueInfo().GetName().strip())
    AllChem.Compute2DCoords(m)
    m.GetConformer().SetProp('name', 'Ideal')
    cache[const.prot_letter_to_token[letter]] = m
import torch as t
from types import SimpleNamespace
from boltz.data.parse.pdb import parse_pdb
from boltz.data.parse.mmcif import parse_mmcif
from boltz.data.feature.featurizerv2 import compute_template_features
from boltz.model.modules.trunkv2 import TemplateV2Module
p = gemmi.read_structure('1UBQ.cif')
p.remove_waters()
p.write_pdb('ub.pdb')
ref = np.array([r['CA'][0].pos.tolist() for r in p[0][0].get_polymer()])
for fun, path in [(parse_mmcif, '1UBQ.cif'), (parse_pdb, 'ub.pdb')]:
    d = fun(path, mols=cache, compute_interfaces=False, use_assembly=False).data
    tok, _ = tokenize_structure(d)
    n = len(tok)
    print(path, n, tok['frame_mask'].sum(), np.max(np.abs(tok['center_coords'] - ref)))
    f = compute_template_features(SimpleNamespace(structure=d, tokens=tok), [dict(q_idx=i, pdb_id=1, token=v) for i, v in enumerate(tok)], n)
    feats = {k: v[None, None] for k, v in f.items()}
    m = TemplateV2Module(token_z=16, template_dim=16, template_blocks=0).eval()
    captured = []
    m.a_proj.register_forward_pre_hook(lambda mod, args: captured.append(args[0].detach()))
    with t.no_grad():
        m(t.zeros(1, n, n, 16), feats, t.ones(1, n, n))
    v = captured[0][0, 0, :, :, 39:42].numpy()
    delta = ref[:, None, :] - ref[None, :, :]
    R = f['template_frame_rot'].numpy()
    x = np.einsum('jik,aji->ajk', R, delta)
    u = x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-09)
    ids = ~np.eye(n, dtype=bool)
    print('unit', np.linalg.norm(v[0, 1]), v[0, 1], u[0, 1], np.sum(np.abs(np.linalg.norm(v[ids], axis=1) - 1) > 0.0001), ids.sum())
```

</details>
