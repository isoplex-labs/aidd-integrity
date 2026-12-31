# When scientific software changes a downstream decision

**Paired CPU analysis and public code survey · 31 December 2026**

A wrong element survived every RDKit PDB read yet removed every metal site from a geometry screen. Padding changed one of 66 pairwise rankings and left both shortlists intact. A directional PAE screen gave opposite decisions depending on whether it used a pooled minimum or a pooled mean. In Chemprop, label mutation changed the evaluation of identical predictions.

These are controlled tests of export, confidence summaries, selection and evaluation. The comparisons start from deposited coordinates or benchmark labels. No neural folding predictions, model weights, GPUs or experimental affinity measurements entered the study. GitHub results measure visible coding patterns in query-selected files. They do not estimate how often a scientific result is wrong.

## 4A · Metal identity, site detection and preparation

The [Boltz PDB writer](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/pdb.py#L68-L95) and [mmCIF writer](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/mmcif.py#L161-L186) assigned nitrogen to **12/12 Na** and carbon to **13/13 Ca** in each format (NC-401). The same 25 ions appeared twice. Only those 25 element fields differed from the atomic-number reference within each format. Geometry was unchanged.

| Endpoint | Atomic-number reference | Native Boltz-2 | Unit |
|---|---:|---:|---:|
| Mistyped metals | 0/25 (0%) | 25/25 (100%) | per format |
| Typed coordination sites retained | 15/15 (100%) | 0/15 (0%) | protein sites per format |
| ProLIF default sites | 11/15 | 0/15 | PDB, Ca supported |
| ProLIF Na/Ca sites | 15/15 | 0/15 | PDB, 60 → 0 contacts |
| RDKit read or sanitization failures | 0/20 | 0/20 | PDB |
| OpenMM raw system failures | 20/20 | 20/20 | per format |
| OpenMM ion-only failures | 0/10 | 10/10 | protein-derived systems per format |
| OpenMM protein preparation failures | 5/10 (50%) | 10/10 (100%) | per format, pH 7 |

**Protein panel.** [1BJU](https://www.rcsb.org/structure/1BJU) A (CA246), [2PTC](https://www.rcsb.org/structure/2PTC) E (CA462), [1AVX](https://www.rcsb.org/structure/1AVX) A (CA700), [1BZX](https://www.rcsb.org/structure/1BZX) E (CA700), [1CLL](https://www.rcsb.org/structure/1CLL) A (CA149, CA150, CA151, CA152), [1SMD](https://www.rcsb.org/structure/1SMD) A (CA497), [1SGT](https://www.rcsb.org/structure/1SGT) A (CA246), [1A2C](https://www.rcsb.org/structure/1A2C) H (NA626), [1D3D](https://www.rcsb.org/structure/1D3D) B (NA398, NA399), [1OYT](https://www.rcsb.org/structure/1OYT) H (NA601, CA701). Each system retained the coordinating protein chain and its Na/Ca sites. Other partners, waters and ligands were excluded. Native [1CA2](https://www.rcsb.org/structure/1CA2) contains zinc. [1A2C](https://www.rcsb.org/structure/1A2C) supplied the thrombin sodium site. Several structures share a fold, so these are repeated technical tests.

**Salt panel.** [alendronate sodium](https://pubchem.ncbi.nlm.nih.gov/compound/23681107), [atorvastatin calcium](https://pubchem.ncbi.nlm.nih.gov/compound/60822), [diclofenac sodium](https://pubchem.ncbi.nlm.nih.gov/compound/5018304), [fluvastatin sodium](https://pubchem.ncbi.nlm.nih.gov/compound/23679527), [ibuprofen sodium](https://pubchem.ncbi.nlm.nih.gov/compound/23690315), [naproxen sodium](https://pubchem.ncbi.nlm.nih.gov/compound/23681059), [pantoprazole sodium](https://pubchem.ncbi.nlm.nih.gov/compound/15008962), [pravastatin sodium](https://pubchem.ncbi.nlm.nih.gov/compound/16759173), [rosuvastatin calcium](https://pubchem.ncbi.nlm.nih.gov/compound/5282455), [warfarin sodium](https://pubchem.ncbi.nlm.nih.gov/compound/16204922). We matched ingredient names to non-discontinued records in the [FDA Orange Book](https://www.fda.gov/drugs/drug-approvals-and-databases/orange-book-data-files) and used [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) SMILES. Application numbers, compound identifiers and exact strings are in the JSON. ETKDGv3 coordinates (seed 401) with 30 Å fragment offsets prevented artificial proximity bonds. These disconnected salt fixtures contributed only to export and reader tests.

**Paired protocol.** We packed model-1 heavy atoms and SMILES-parsed ions at the deposited sites into Boltz StructureV2 arrays. Both native writer outputs were passed directly to OpenMM. The paired copies changed only the element column using the input atomic numbers. A typed site required at least two protein O, N or S atoms within 2.8 Å. RDKit read the PDBs directly. We also tested sanitization with and without proximity bonding. ProLIF MetalDonor used the proximity-bonded molecules at its 2.8 Å cutoff. Its default pattern omits Na. A second run set the metal pattern to `[Na,Ca]`.

OpenMM Modeller and ForceField used Amber14-all plus Amber14/TIP3P, NoCutoff and the CPU platform. Raw heavy-atom proteins lacked hydrogens and the salts lacked matching small-molecule templates. Removing protein atoms isolated template matching for the ions. In a separate whole-chain test, adding hydrogens at pH 7 before system creation rescued **1BJU, 2PTC, 1BZX, 1SGT and 1A2C** after correction. The remaining five still failed protein-template matching. Only five paired failures per format were attributable to the element change in this preparation protocol.

## 4B · One rank inversion, stable shortlists

We passed the same coordinates and controlled logits to [ConfidenceHeads](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/confidencev2.py#L315-L351) singly and as one 12-member batch padded to 414 tokens (NC-406). The batch added 11 interface tokens across five structures. **1BRS moved above 2PTC.** Spearman ρ fell from 1 to 0.993007 and Kendall τ from 1 to 0.969697. The drops were 0.006993 and 0.030303. Top-3 and top-5 Jaccard indices were both 1.000.

| PDB and chains | L | Extra interface tokens | Single | Padded | Absolute Δ | Rank |
|---|---:|---:|---:|---:|---:|---:|
| [1A3N](https://www.rcsb.org/structure/1A3N) AB | 286 | 2 | 0.83267707 | 0.83517921 | 0.00250214338 | 11 → 11 |
| [1HVR](https://www.rcsb.org/structure/1HVR) AB | 198 | 1 | 0.81134707 | 0.81265908 | 0.00131201744 | 12 → 12 |
| [1ACB](https://www.rcsb.org/structure/1ACB) EI | 304 | 0 | 0.85217106 | 0.85217106 | 0 | 10 → 10 |
| [2PTC](https://www.rcsb.org/structure/2PTC) EI | 281 | 0 | 0.86042649 | 0.86042643 | 5.96046448e-08 | 8 → 9 |
| [1BRS](https://www.rcsb.org/structure/1BRS) AD | 195 | 3 | 0.85765922 | 0.86153311 | 0.00387388468 | 9 → 8 |
| [1CGI](https://www.rcsb.org/structure/1CGI) EI | 301 | 0 | 0.86913973 | 0.86913985 | 1.1920929e-07 | 7 → 7 |
| [1PPF](https://www.rcsb.org/structure/1PPF) EI | 274 | 0 | 0.87831104 | 0.87831104 | 0 | 6 → 6 |
| [1VFB](https://www.rcsb.org/structure/1VFB) ABC | 352 | 2 | 0.87854028 | 0.87983322 | 0.00129294395 | 5 → 5 |
| [1A22](https://www.rcsb.org/structure/1A22) AB | 371 | 3 | 0.89256608 | 0.89389539 | 0.00132930279 | 4 → 4 |
| [1AHW](https://www.rcsb.org/structure/1AHW) BC | 414 | 0 | 0.90677714 | 0.90677714 | 0 | 3 → 3 |
| [1WEJ](https://www.rcsb.org/structure/1WEJ) HF | 327 | 0 | 0.92266470 | 0.92266476 | 5.96046448e-08 | 2 → 2 |
| [1JPS](https://www.rcsb.org/structure/1JPS) HT | 413 | 0 | 0.92307985 | 0.92307985 | 0 | 1 → 1 |

The unchanged top five were 1JPS, 1WEJ, 1AHW, 1A22 and 1VFB in order. A second run with targets spanning 0.835–0.845 inverted 1A3N and 1BRS, again with unit top-k Jaccard. Masking padded neighbour columns restored the primary single scores within 1.20 × 10⁻⁷. Changes at this scale also occurred without added neighbours and are consistent with float32 reductions.

Author-chain subsets keep the named antibody–antigen pairs within the length range. We selected the first coordinate model, removed alternate conformations and required N, Cα, C and the Boltz distance atom (Cβ, Cα for glycine). One residue each was omitted from 1A22 and 1WEJ. We centred on all retained heavy atoms without random translation. Real chain IDs started at zero. Padding used ID zero and the origin. Distances below 8 Å across chains defined the interface. Its weight was 10 versus 1 elsewhere.

In table order the interface targets increased linearly from 0.78 to 0.90. Core targets were 0.94. Residue perturbations were Gaussian (SD 0.012, NumPy seed 406), clipped after addition to [0.74, 0.965]. For bin j and target μ the logits were −0.5[(j + 0.5 − 50μ)/1.35]². We used the identity pLDDT projection and zero pair and distogram inputs. The ranking compares synthetic scores on different structures. It does not measure the stability of a learned same-target candidate list.

## 4C · What survives a confidence export?

**RF3 residue mapping (NC-403).** We ran the [confidence compiler](https://github.com/RosettaCommons/foundry/blob/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b/models/rf3/src/rf3/utils/predicted_error.py#L311-L397) and RF3Output.dump, reopened both files and checked atom order and coordinates. On all 10 systems, all **2,849/2,849** polymer row keys differed from their intended exported (chain, res_id). A literal lookup missed 1,491 keys (52.33%) and silently mapped 1,358 (47.67%) to other residues. The latter would survive a check for missing joins. Another 483 atom tokens from non-polymers all had incorrect IDs and are counted separately.

| System | Screened label chains | Polymer rows | Wrong existing key | Missing key | Ligand atom rows |
|---|---:|---:|---:|---:|---:|
| [1BNA](https://www.rcsb.org/structure/1BNA) | AB | 24 | 12 | 12 | 0 |
| [1AAY](https://www.rcsb.org/structure/1AAY) | AC | 107 | 77 | 30 | 3 |
| [2PTC](https://www.rcsb.org/structure/2PTC) | AB | 281 | 222 | 59 | 1 |
| [1MBO](https://www.rcsb.org/structure/1MBO) | AC | 153 | 152 | 1 | 45 |
| [1HHO](https://www.rcsb.org/structure/1HHO) | AB | 287 | 146 | 141 | 90 |
| [1BRS](https://www.rcsb.org/structure/1BRS) | AD | 195 | 105 | 90 | 0 |
| [4HHB](https://www.rcsb.org/structure/4HHB) | AB | 574 | 146 | 428 | 172 |
| [1ACB](https://www.rcsb.org/structure/1ACB) | AB | 304 | 236 | 68 | 0 |
| [1VFB](https://www.rcsb.org/structure/1VFB) | BC | 352 | 116 | 236 | 0 |
| [1A3N](https://www.rcsb.org/structure/1A3N) | AB | 572 | 146 | 426 | 172 |

The reference used AtomWorks label-chain identifiers, which can differ from author chains in 4A–B. We retained non-hetero heavy atoms, plus HEM, OXY, ZN and CA where present, and selected A/D for 1BRS. Each polymer residue supplied one row and each retained ligand atom supplied one row. The output used a global zero-based token counter. The panel includes a DNA duplex (1BNA), a protein–DNA complex (1AAY) and myoglobin with separate heme and O₂ chains (1MBO).

**Directional screen (NC-404).** Both directions had to pass ≤5 Å. The 30 constructed negatives combined ten chain pairs with three reverse errors. RF3 wrote a pooled upper triangle and a null reverse entry. Reading the populated entry as the decision gave **30/30 false passes by minimum and 0/30 by mean**. With equal-sized blocks the mean is (1 + reverse)/2. It exceeds 5 Å throughout the requested range.

| Directed PAE (Å) | RF3 minimum | RF3 mean | Pass by minimum | Pass by mean | Both directions pass |
|---|---:|---:|---:|---:|---:|
| 1 → 10 | 1 | 5.5 | 10/10 | 0/10 | 0/10 |
| 1 → 15 | 1 | 8.0 | 10/10 | 0/10 | 0/10 |
| 1 → 20 | 1 | 10.5 | 10/10 | 0/10 | 0/10 |
| 1 → 1 | 1 | 1.0 | 10/10 | 10/10 | 10/10 |
| 15 → 15 | 15 | 15.0 | 0/10 | 0/10 | 0/10 |

The final two rows are symmetric controls. Equal logits on adjacent half-ångström bins reproduced each integer exactly. We checked the exported full matrices before scoring the summaries. These are constructed screening decisions, conditional on the stated two-direction rule.

**Protenix (NC-405).** The [full summary function](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/protenix/model/sample_confidence.py#L667-L745) returned NaN for both minimum and mean in **16/16** protein-to-unframed-ligand blocks across ten structures. The full matrices retained 3,142 finite entries at 6.25 Å. All three framed heme controls remained finite at 0.75 Å. We supplied uniform contact weights and explicit frame flags, with protein backbone frames present and monoatomic or diatomic targets unframed. Only the source requires a frame for this directed reference.

| Unframed target | Coordinate chains | Lost blocks | Finite entries |
|---|---:|---:|---:|
| O₂ | 1MBO A, 1HHO A, 1U4H A | 3 | 964 |
| Zn | 1AAY A, 1CA2 A | 4 | 511 |
| Ca | 1CLL A, 2PTC E | 5 | 799 |
| Na | 1D3D B, 1A2C H | 3 | 752 |
| Mg | 1J1Y A | 1 | 116 |

**Additional controls.** RF3 MetricManager emitted numeric zero ipTM for ten isolated chains (nine from the panel plus 1UBQ). With no clash the ranking was 0.2 × pTM in all ten, an 80% reduction relative to the missing-interface fallback (NC-407). For 1UBQ it was 0.130444 versus 0.652221. With constant PAE bin 4, protein–protein ipTM was 0.107114 on 1BNA and 0.740196 on the polymer-only 1AAY assay, each with zero valid interchain protein–protein pairs (NC-409).

For the requested OpenFold3 scope we selected the Round-6 [ligand-pair scoring discrepancy](https://github.com/aqlaboratory/openfold-3/blob/914f5877c2bbd93f4edfb35d9dfab51319f2611d/openfold3/core/metrics/sample_ranking.py#L303-L329) (NC-410). Swapping only the integer chain IDs of heme and O₂ crossed an illustrative 0.5 cutoff in all three structures. Neither permutation defines a ground truth. Protein–heme, protein–O₂ and heme–O₂ logits peaked at bins 1, 12 and 6, respectively.

| System | Heme first | O₂ first | Absolute Δ |
|---|---:|---:|---:|
| 1MBO | 0.748225 | 0.320203 | 0.428022 |
| 1HHO | 0.747383 | 0.310771 | 0.436612 |
| 1U4H | 0.750154 | 0.344146 | 0.406009 |

## 4D · Chemprop evaluation and training coverage

**Label integrity (NC-413).** The [Platt calibrator](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/uncertainty/calibrator.py#L342-L418) changed **2,532/2,532** observed float32 labels when supplied with training targets. Predictions were identical when the fit received a disposable clone. All 201 positives disappeared under integer truncation. Scikit-learn rejected the mutated labels as continuous on **12/12** endpoints for both AUROC and average precision (AP). These strict deltas are undefined.

Chemprop BinaryAUROC and a separate TorchMetrics AP calculation after the same integer cast returned zero with no-positive warnings. Their mean changes were −0.642433 and −0.231125. Thresholding the two smoothed classes at 0.5 recovered the original AUROC and AP on every endpoint. The table gives the original rank metrics, then changes in the numerical losses and calibration error using the unrounded soft labels. A lower Brier score here cannot establish an improvement in the model.

| Endpoint | Valid | Positives | AUROC | AP | Δ Brier | Δ BCE | Δ ECE |
|---|---:|---:|---:|---:|---:|---:|---:|
| NR-AR | 242 | 10 | 0.555388 | 0.104970 | -0.009512 | -0.002547 | -0.001105 |
| NR-AR-LBD | 224 | 6 | 0.677370 | 0.062693 | -0.008094 | +0.002162 | -0.000105 |
| NR-AhR | 217 | 26 | 0.811116 | 0.455545 | -0.005228 | +0.009157 | +0.001321 |
| NR-Aromatase | 185 | 4 | 0.549724 | 0.108952 | -0.003373 | +0.015282 | -0.004160 |
| NR-ER | 207 | 22 | 0.563145 | 0.190064 | -0.006715 | +0.004481 | -0.002293 |
| NR-ER-LBD | 226 | 13 | 0.497472 | 0.101363 | -0.007940 | +0.001027 | -0.000358 |
| NR-PPAR-gamma | 206 | 13 | 0.688721 | 0.394996 | -0.014149 | -0.005380 | -0.005273 |
| SR-ARE | 178 | 24 | 0.664502 | 0.277393 | -0.007012 | +0.005336 | -0.001008 |
| SR-ATAD5 | 231 | 11 | 0.670248 | 0.216603 | -0.006337 | +0.004503 | +0.001017 |
| SR-HSE | 203 | 18 | 0.638288 | 0.187677 | -0.012474 | -0.004178 | -0.001407 |
| SR-MMP | 191 | 26 | 0.780186 | 0.459788 | -0.007592 | +0.007840 | -0.000132 |
| SR-p53 | 222 | 28 | 0.613034 | 0.213454 | -0.019682 | -0.013113 | -0.006879 |
| Macro | — | — | 0.642433 | 0.231125 | -0.009009 | +0.002048 | -0.001698 |

In file order, the first 250 molecules trained one logistic regression per endpoint on finite labels using 1,024-bit radius-2 Morgan fingerprints. The remaining 250 provided calibration labels and the post-fit integrity check. Canonical molecule overlap was zero. Reusing calibration labels isolates mutation and precludes a generalization claim. Brier is mean squared residual, BCE uses natural logs, and ECE uses ten equal-width bins weighted by sample count.

**Overlapping iterators (NC-414).** We used the first 100 canonically unique rows of the 500-row regression table with [Chemprop’s seeded sampler](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/data/samplers.py#L8-L34), shuffle on, ten molecules per batch and zero workers. After five batches we consumed one batch from a second iterator on the same loader and completed the first. For seeds 0–19 the interrupted pass omitted **25.25%** of molecules on average (23–28%) and duplicated the same percentage. It still made 100 draws. The independent control and second pass each covered all 100 molecules in every run. This result depends on overlap and shuffling.

**Conformal intervals (NC-412).** In each comparison the [calibrator](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/chemprop/uncertainty/calibrator.py#L262-L311) selected rank k + 1 instead of k = ⌈0.9(n + 1)⌉. Coverage changes below compare matched intervals on the same 198 held-out molecules. Width is in log-solubility units. A wider interval added at most two covered observations.

| n | Ranks | Reference width | Native width | Inflation | Reference hits | Native hits | Δ coverage (pp) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20 | 19 → 20 | 4.136844 | 4.220327 | 2.0180% | 158/198 | 159/198 | +0.5051 |
| 50 | 46 → 47 | 5.515735 | 5.968156 | 8.2024% | 183/198 | 185/198 | +1.0101 |
| 100 | 91 → 92 | 5.577063 | 5.968156 | 7.0125% | 185/198 | 185/198 | +0.0000 |
| 200 | 181 → 182 | 5.546735 | 5.577063 | 0.5468% | 184/198 | 185/198 | +0.5051 |

We kept the first occurrence of each canonical SMILES (498 total). A 128-tree random forest (seed 412, same fingerprints) used the first 100. The next 200 supplied nested calibration prefixes. The starting half-width was 0.25 and α was 0.1. The smallest calibration set produced 80.30% native coverage despite the wider interval. The CSV reports empirical shifts. The JSON also gives the theoretical marginal difference 100/(n + 1) percentage points under exchangeability without ties.

**Additional evaluation controls.** In ISS-54, 341/500 classification rows entered the positive pool versus 185 with any observed one. NaN truthiness added 156 rows and reduced balanced epoch length from 370 to 318. No row lacked every label. In ISS-55, per-endpoint mean predictions on 499 molecules gave macro R² numerically zero. Chemprop’s flattened R² was **0.972286** for HOMO and gap and **0.939344** for all 12 columns. A separate pooled calculation agreed. These tests assess aggregation on software fixtures, including molecular quantum properties. They do not establish ADMET performance.

## 4E · Public workflow exposure

The 14 searches covered **555** distinct public, non-fork repositories with files reviewed. **318** yielded classifiable calls across **333** repository–query pairs. We observed at least one requested pattern in **152** repositories. A pooled percentage would mix searches that specify a function with searches that distinguish its arguments.

The table follows W16. *Viewed* counts distinct eligible repositories whose files were examined through the stopping point. *N* counts repositories with a classifiable invocation. *Hits* counts the first classifiable file per repository and query when it contains the specified pattern. Query timestamps are UTC on 31 December 2026. The [census CSV](../ds_r6_github_exposure_census.csv) includes the exact query text, API totals, unclassifiable files and the hit count divided by all viewed repositories as a second denominator.

| Mechanism | Pattern | Start UTC | Viewed | N | Hits | Hits / N | Wilson 95% (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC-355 | Requested fields, no thresholds | 07:06:10 | 21 | 14 | 1 | 7.14% | 1.3–31.5 |
| NC-358 | Exact TM and RMSD | 07:06:26 | 24 | 13 | 4 | 30.77% | 12.7–57.6 |
| NC-373 | bar with -b | 07:06:42 | 27 | 6 | 2 | 33.33% | 9.7–70.0 |
| NC-373 | bar with -b, shell | 07:11:24 | 14 | 13 | 6 | 46.15% | 23.2–70.9 |
| NC-380 | cluster with -dista | 07:06:59 | 27 | 7 | 0 | 0.00% | 0.0–35.4 |
| NC-380 | cluster with -dista, shell | 07:11:40 | 24 | 20 | 0 | 0.00% | 0.0–16.1 |
| NC-387 | Contacts omitted or all | 07:07:17 | 63 | 45 | 19 | 42.22% | 29.0–56.7 |
| NC-385 | Template bond-order call | 07:07:37 | 64 | 45 | 45 | 100.00% | 92.1–100.0 |
| NC-386 | Enumerator canonicalization | 07:07:53 | 77 | 27 | 27 | 100.00% | 87.5–100.0 |
| NC-357/359/360 | Selected save or later h_add | 07:08:10 | 62 | 45 | 1 | 2.22% | 0.4–11.6 |
| NC-391 | Pressure truly omitted | 07:08:28 | 73 | 45 | 0 | 0.00% | 0.0–7.9 |
| NC-384 | Writer call, broad | 07:08:45 | 73 | 2 | 2 | 100.00% | 34.2–100.0 |
| NC-384 | Writer call, import query | 07:25:32 | 61 | 45 | 45 | 100.00% | 92.1–100.0 |
| NC-384 | Literal reduce_cell=True | 07:09:03 | 24 | 6 | 0 | 0.00% | 0.0–39.0 |

**Interpretation.** In MDTraj, 12 of 45 omitted the argument and seven explicitly selected `all`. Explicit pair arguments and other expressions did not count. For ASE entropy, 18/45 (40%) omitted the *keyword* but passed pressure positionally, and 27/45 used the keyword. None omitted the value. We excluded calls on HarmonicThermo even when the variable name was reused. In PyMOL the one match used a MOL2 default. A later `h_add` counted only within the same scope. In GROMACS `-dist` did not count as `-dista`.

The RDKit and ASE writer searches selected by function name. A confirmed invocation itself met the requested exposure definition, making the conditional 100% rates a consequence of selection. These figures show examples of use. Neither defective outputs nor a particular installed release can be inferred. The writer screen is broader than the literal cell-reduction screen. Dynamic expressions did not count as literal True.

**Sensitivity to file order.** A later file in one Foldseek repository omitted all three thresholds, while its first classifiable file explicitly set a threshold to zero. A later ASE file in one repository passed `reduce_cell=True` through an options dictionary. Including those later files would raise the respective counts from 1 to 2 of 14 and from 0 to 1 of 6. They are separate examples in the JSON and excluded from the primary W16 counts.

**Sampling and ethics.** Authenticated [GitHub REST code search](https://docs.github.com/en/rest/search/search#search-code) used GET only, best-match order, at most two 50-file pages, at least 6.85 s between search requests and a cap of 45 classifiable repositories per query. We filtered public non-forks by returned metadata, removed upstream owners and projects, obvious documents and identifiable vendored implementations, and deduplicated case-insensitive owner/repository names. We checked full file blobs against their Git hashes and adjudicated command arguments or Python calls by syntax and source review. No sampled workflow ran. No public interaction or external write occurred.

The code index, ranking, language filters, unresolved dynamic values, related projects and duplicate code limit inference. Small samples reflect the search window. Wilson intervals are descriptive, with no probability-sampling claim. The JSON preserves queries, page times, result ordinals, hashed repository identifiers, file digests, revision references, lines and verdicts. The same repository can contribute to multiple searches.

## Provenance and reproducibility

All five source revisions matched the supplied Round-6 inventory. Shallow source checkouts and added dependencies were isolated from existing installations. The checkout status was clean after execution. The remote CPU runs used hidden CUDA devices, one numerical thread and no model downloads.

| Source | Commit |
|---|---:|
| jwohlwend/boltz | [`b1ebfc46ecf5`](https://github.com/jwohlwend/boltz/commit/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc) |
| RosettaCommons/foundry | [`9bb95da2defa`](https://github.com/RosettaCommons/foundry/commit/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b) |
| bytedance/Protenix | [`85767b811c40`](https://github.com/bytedance/Protenix/commit/85767b811c40ed46e73a9b39519cf6bfca8701ba) |
| aqlaboratory/openfold-3 | [`914f5877c2bb`](https://github.com/aqlaboratory/openfold-3/commit/914f5877c2bbd93f4edfb35d9dfab51319f2611d) |
| chemprop/chemprop | [`3d235b22d136`](https://github.com/chemprop/chemprop/commit/3d235b22d1360ea94b3bac3427402c4baa820627) |

RF3 used its declared AtomWorks 3.0.x dependency (3.0.4, Biotite 1.6.0). The separate AtomWorks development checkout had an incompatible export signature and contributed no measurements. PyTorch 2.11.0 ran on CPU. Boltz used Gemmi 0.6.5 and RDKit 2026.9.3. Downstream readers used OpenMM 8.6.1, RDKit 2026.3.1 and ProLIF 2.2.3. Chemprop 2.3.1 used scikit-learn 1.6.1, TorchMetrics 1.9.0 and RDKit 2026.9.2.

Inputs came from the [RCSB coordinate service](https://www.rcsb.org/docs/programmatic-access/file-download-services-and-formats) and Chemprop’s pinned [classification](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/classification.csv), [solubility](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/regression.csv) and [multi-task](https://github.com/chemprop/chemprop/blob/3d235b22d1360ea94b3bac3427402c4baa820627/tests/data/regression/mol_multitask.csv) tables. The JSON includes all 30 coordinate-file digests, source commits, runtime versions, experimental settings, per-chain keys, per-endpoint label and prediction arrays, loader permutations, conformal predictions and source hashes. Tables round values for display. CSV deltas are observed minus reference. Empty values distinguish undefined quantities from zero through the notes column.

**Cleanup.** The dedicated temporary working directory on a dedicated Linux x86-64 CPU workstation was deleted completely. A fresh SSH session confirmed that neither the path nor a symlink remained at 2026-12-31T07:24:05Z (remote UTC clock). The six transferred result files matched their remote SHA-256 digests.

**Data files**

- [ds_boltz2_rf3_protenix_impact.csv](../ds_boltz2_rf3_protenix_impact.csv)
- [ds_chemprop_downstream_metrics.csv](../ds_chemprop_downstream_metrics.csv)
- [ds_cofold_and_prevalence_summary.json](../ds_cofold_and_prevalence_summary.json)
- [ds_r6_github_exposure_census.csv](../ds_r6_github_exposure_census.csv)
