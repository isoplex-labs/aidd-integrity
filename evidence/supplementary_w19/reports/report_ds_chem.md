# How molecular representation errors change downstream drug-screening decisions

**Paired CPU analysis · 31 December 2026**

The largest change in a screening decision came from descriptor call order. In a library of **525 distinct structures**, a hydrogen-excluding Crippen calculation followed by the default calculation let **all 43 compounds above LogP 5** pass. Reusing cached descriptors after tautomer canonicalization changed two classifications in opposite directions, leaving the overall pass count unchanged. In ligand preparation, successful file generation was a poor check on chemical identity. Meeko produced PDBQT for all 193 amine pairs, although the default branch created radicals in 186.

## Six paired comparisons

Each percentage uses the denominator shown. Signed differences are default minus reference. A positive Vina difference means a less favorable score. Fingerprint F1 compares sets of protein residue–interaction pairs.

| Workflow | Unfixed default | Clean or corrected reference | Downstream consequence |
|---|---|---|---|
| NC-357 · 2D SDF → 3D | 30/30 drugs lost assignments, 44/44 centers became `?` | 44/44 assignments retained, 0 inversions | 19/44 centers inverted (43.18%) in 15/30 drugs. Median shape Tanimoto 0.621 |
| NC-359 · CIF or PDB → hydrogen addition | 8/15 drugs (53.33%) per format had a triple bond reduced to single and a wrong formula | All 17 triple bonds retained in 15 drugs | EGFR–erlotinib F1 0.966. Vina −5.620 versus −5.827 kcal/mol, **Δ +0.207** |
| NC-360 · heavy-atom MOL2 | 12/12 changed from +1 to 0 e and failed strict valence checks | 12/12 carried +1 e | When valence checks were bypassed, 0 versus 9 acetylcholine cation–π contacts survived, F1 0. Restoring +1 recovered 9/9 |
| NC-385 · bond-order restoration | 186/193 amine drugs (96.37%) acquired radical electrons | 0/193 after matching the template's implicit-H flag | 131 additional strict OpenFF failures. Median absolute MMFF94 shift 15.51 kcal/mol. The pH 7.4 subset yielded 131/138 radicals (94.93%) |
| NC-386 · canonical tautomer | 44/69 changed inputs (63.77%) had an incorrect LogP, 35/69 (50.72%) an incorrect TPSA | Cold and forced recalculations agreed with the freshly parsed canonical graph | 2/69 LogP decisions flipped (2.90%), 0/69 TPSA flips. LogP Kendall τᵦ 0.8062 |
| NC-389 · Crippen call order | 525/525 LogP values changed, 0 compounds above 5 | 43/525 above 5 | 43 false passes (8.19%), 0 false fails. Top-50 Jaccard 0.3699, library τᵦ 0.6245 |

## Inputs and comparison design

The main library contains **70/70 OpenFF Interchange 0.5.5 MiniDrugBankTrimmed records and 455 additional PubChem structures**. We queried [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) for 473 curated names and matched ingredient names, including salts, to the [FDA Orange Book products file](https://www.fda.gov/drugs/drug-approvals-and-databases/orange-book-data-files). We excluded six unmatched names, nine ambiguous derivative, formulation or isotope matches and three duplicates. The OpenFF record took precedence for rosuvastatin, pitavastatin and cimetidine. RDKit reproduced the source InChIKeys before counterion removal. We used the largest heavy-atom fragment and one record per Standard InChIKey. The tables retain source identifiers and the tested SMILES.

The panel deliberately includes amines and tautomerizing drugs. Orange Book matching establishes ingredient provenance and can include discontinued products. The OpenFF subset has no blanket FDA designation. These paired fractions describe the tested structures and workflow settings. They do not estimate prevalence in an unselected drug library.

All six comparisons used separate molecules for the reference and default branches. An absolute discrepancy above 10⁻⁸ counted as numerical error. Rank calculations used values rounded to nine decimal places with ties retained. The screens were the **LogP ≤ 5 component** of Lipinski's rule and a **TPSA ≤ 90 Å² proxy** for BBB screening. Neither supplies a full oral-availability, BBB-permeability or clinical ADMET prediction.

## Ligand export, docking and interactions

### NC-357 · A missing stereolabel can yield a different stereoisomer

We selected 30 stereodefined Orange Book ingredients, including levalbuterol, levocetirizine, escitalopram and dexlansoprazole. This avoided treating arbitrary single enantiomers of racemic products as individually approved drugs. Every source passed RDKit parsing, complete center assignment and a clean 2D V2000 write/read check. PyMOL `cmd.load` and `cmd.save` preserved the non-stereochemical connectivity. We matched heavy atoms by element and coordinates, added H, and ran one ETKDGv3 `EmbedMolecule` call per arm with seed 20261231. We reassigned CIP from 3D coordinates after clearing stereo tags.

All 19 R↔S changes also reversed the determinant of the three corresponding heavy-atom vectors. **Nine of 21 single-center drugs** gave the opposite enantiomer. Three additional drugs inverted every measured center and three inverted only some centers, producing diastereomers. A stereochemistry-stripped control reproduced the per-drug inversion counts. Five additional paired seeds (11–15) yielded 15, 28, 18, 19 and 23 inversions out of 44, respectively, with zero clean inversions.

After a proper rotation and translation using corresponding heavy atoms, median RMSD was 1.063 Å and mean shape Tanimoto was 0.638. Conformational variation contributes to both metrics. The signed local geometry provides the direct inversion check.

### NC-359 · Alkynes and nitriles behaved differently

The FDA panel comprised eight alkyne and seven nitrile drugs. We used alogliptin in the FDA count because vildagliptin did not match the Orange Book extract. We also ran vildagliptin, whose nitrile and formula survived both formats. Substitution back to the requested named 15 leaves the rate at 8/15. Ethinyl estradiol and norethindrone are the ingredient names used for ethinylestradiol and norethisterone.

Each heavy-atom 3D SDF came from ETKDGv3 followed by MMFF94 optimization where parameterized. For each format independently we saved, reloaded, recorded orders, ran `cmd.h_add` and read the product through SDF. Both formats lost **8/8 C≡C bonds and 0/9 C≡N bonds**, or 8/17 triple bonds (47.06%). Each affected triple gained four H atoms. Seven molecules gained four H overall and norethindrone gained six because a C=C also became single. Seven gained none and none gained exactly two. All 15 exports in each format passed RDKit, MMFF94 and Meeko preparation.

**Crystal-pose rescoring.** We mapped the erlotinib template onto AQ4 A999 in [RCSB 1M17](https://www.rcsb.org/structure/1M17), retaining the observed heavy-atom coordinates. The exported formula changed from C₂₂H₂₃N₃O₄ to C₂₂H₂₇N₃O₄. Both export formats produced byte-identical ligand PDBQT. Meeko prepared the protein ATOM records, excluding solvent and other heteroatoms, with alternate location A preferred. We used its bonded residue templates for ProLIF, removing H counts used to cap completed inter-residue bonds. All 312 protein residues were retained.

Default ProLIF retained all 14 reference bits, including the Met769 H-bond, and added a Thr766 van der Waals contact. F1 was 28/29 even when both ligands had their H coordinates rebuilt by RDKit. The Vina intermolecular component was −9.234 kcal/mol for both arms. The +0.207 kcal/mol total shift tracked the changed torsional term. The unrelaxed ligand MMFF94 single-point difference was +178.30 kcal/mol. It includes changed composition, H placement and strain at fixed crystal coordinates and has no binding-free-energy interpretation.

**Independent redocking.** Vina used a rigid receptor, one CPU per run, a 24 Å cube centered on the crystal ligand heavy-atom centroid, exhaustiveness 8 and five requested poses. Each row compares the best pose in each arm. RMSD is symmetry-aware and measured in the receptor frame.

| Seed | Clean score | Export score | Δ kcal/mol | Paired F1 | Clean / export RMSD to crystal (Å) |
|---:|---:|---:|---:|---:|---:|
| 421 | −7.036 | −6.951 | +0.085 | 0.333 | 5.91 / 1.58 |
| 422 | −7.048 | −6.885 | +0.163 | 0.348 | 5.97 / 1.51 |
| 423 | −7.330 | −6.952 | +0.378 | 0.308 | 9.47 / 1.18 |

All three top-ranked clean poses missed the crystal geometry by over 5 Å. Pose search and selection therefore contribute to the low redocking F1. The crystal-pose comparison provides the more controlled estimate for this complex. Neither comparison supports a library-wide affinity claim.

### NC-360 · Strict rejection and charge-dependent contacts

The 12 requested permanent cations included ten tetraalkylammonium centers and two aromatic cations. We removed counterions, exported heavy atoms through PyMOL MOL2 and measured formal charge on **PyMOL reload**. Subsequent SDF transfer to RDKit failed strict sanitization for all 12. A direct third-party MOL2 reader can make different valence assignments.

For a separate diagnostic we allowed the invalid neutral N through a non-strict property update. The Gasteiger charge sum fell by 1.000 e in every pair. The mean change on the original N was −0.04155 e (median −0.02013 e). MMFF94 returned a +1 e sum in both arms and the central atom's MMFF charge did not change. These calculations describe how permissive consumers handle the graph. A strict workflow would have stopped.

We used [RCSB 3WIP](https://www.rcsb.org/structure/3WIP), which contains acetylcholine itself, and all nine resolved ACH copies (A, B, C, E, F, G, H, I and J). At fixed coordinates each clean copy had one Tyr192 `CationPi` bit. All nine disappeared on charge loss and reappeared when only the N charge was restored. [ProLIF](https://prolif.readthedocs.io/en/stable/source/modules/interaction-fingerprint.html) uses `CationPi` for a ligand cation facing a protein ring and `PiCation` for the reverse orientation. There were **zero reference `Cationic` salt bridges and zero reverse `PiCation` bits**, so neither has an estimable loss fraction. The nine sites are repeated observations in one structure.

## Standardization, preparation and screening

### NC-385 · Downstream tools differed in their handling of radicals

We screened uncharged parent templates for nonaromatic, neutral N bearing one or two H atoms and single bonds to carbon only, excluding carbon neighbors multiply bonded to heteroatoms. The broad test protonated all 240 such sites in 193 molecules as `[NH2+]` or `[NH3+]`, set `NoImplicit`, removed aromaticity and reduced bonds to single for a PDB-like target. The paired reference reset each targeted N's `SetNoImplicit` flag to the template value before calling the same `AssignBondOrdersFromTemplate` routine. No installed software was patched. Seven all-single-bond graphs matched directly and stayed protonated in both arms. The remaining 186 acquired 318 radical electrons in aggregate only in the default arm.

The broad test forces protonation even at weakly basic sites. To assess sensitivity, we used Dimorphite-DL at pH 7.4 (precision 0) to select consistently protonated amine sites and kept other groups unchanged. This gave 160 sites in 138 drugs, with 10 molecules requiring a subset of their sites. We did not measure solution microstate populations.

| Endpoint | All amines (193) | pH 7.4 subset (138) |
|---|---:|---:|
| Default / corrected radical-containing molecules | 186 / 0 | 131 / 0 |
| MMFF94 or Meeko hard failures, either arm | 0 | 0 |
| MMFF94 heavy-atom type changed | 145 (75.13%) | 85 (61.59%) |
| Absolute MMFF94 shift above 1 kcal/mol | 181 (93.78%) | 126 (91.30%) |
| Fewer PDBQT atoms and changed type multiset | 186 (96.37%) | 131 (94.93%) |
| Strict OpenFF failures, default / corrected | 188 / 57 | 133 / 50 |
| OpenFF failures allowing undefined stereo, default / corrected | 186 / 0 | 131 / 0 |
| ProLIF donor / acceptor / ionic site sets changed | 186 / 64 / 0 | 131 / 0 / 0 |

Both arms used the same ETKDG heavy-atom coordinates with H added separately. Mean and maximum absolute MMFF94 shifts were 25.49 and 260.28 kcal/mol across 193 pairs. Missing H atoms change the system size, so the energy difference is a preparation diagnostic. Strict OpenFF rejected the same 57 undefined-stereo inputs in both arms, with 131 additional radical failures (67.88% of 193). The two RDKit builds gave identical OpenFF status calls. ProLIF interaction SMARTS identified donor, acceptor and ionic atom types on explicit-H molecules without a receptor. Both restoration branches lost the starting cation typing for 186 inputs, explaining the zero paired ionic difference.

### NC-386 · Carried cache entries and numerical errors have different denominators

We calculated LogP and TPSA before `TautomerEnumerator.Canonicalize()`, then read both again on its result. Fresh parsing of the canonical SMILES, cold canonicalization and forced recalculation agreed to 10⁻⁸. Of 525 main inputs, 69 changed non-isomeric graph and 82 changed only isomeric annotation. We excluded the latter from the primary tautomer denominator. Both cache entries persisted in all 69 graph changes, but 25 pairs had numerically identical values for both descriptors.

The challenge set used one distinct, noncanonical input for each of 56 clinical drugs, including paracetamol enol, warfarin, barbiturates, nucleoside analogues and piroxicam. We selected the first lexicographically ordered distinct enumerated SMILES returning the same canonical non-isomeric graph, with the enol specified for paracetamol. These are constructed stress inputs. Ten drugs also contributed a changed main-library input. The combined 125 inputs represent 115 drugs, of which 93 had at least one erroneous descriptor. Default enumeration reached its transform limit for 7 of the 69 main changes and 3 of 56 challenges. The comparison concerns the actual returned graph.

| Inputs | Descriptor | Numerically stale | Mean / max absolute error | Spearman ρ | Kendall τᵦ | Flips |
|---|---|---:|---:|---:|---:|---:|
| Main changes | LogP | 44/69 (63.77%) | 0.4032 / 1.8850 | 0.9290 | 0.8062 | 2 |
| Main changes | TPSA (Å²) | 35/69 (50.72%) | 2.1022 / 10.47 | 0.9971 | 0.9698 | 0 |
| Challenge | LogP | 52/56 (92.86%) | 0.4251 / 1.3230 | 0.8735 | 0.7221 | 0 |
| Challenge | TPSA (Å²) | 49/56 (87.50%) | 2.8864 / 10.54 | 0.9973 | 0.9721 | 0 |
| Combined inputs | LogP | 96/125 (76.80%) | 0.4130 / 1.8850 | 0.9416 | 0.8067 | 2 |
| Combined inputs | TPSA (Å²) | 84/125 (67.20%) | 2.4535 / 10.54 | 0.9963 | 0.9608 | 0 |

Lurasidone falsely passed (4.2558 cached versus 5.5023 fresh). DrugBank_7124 falsely failed (5.1869 versus 3.3019). The full-library decision error was 2/525 (0.38%). No TPSA decision changed.

### NC-389 · The initial hydrogen setting changed the shortlist

For all 525 inputs, `MolLogP(m, includeHs=False)` followed by `MolLogP(m)` returned the first value twice. We compared the second value to a default calculation on a fresh molecule and verified it by forced recalculation. Mean, median and maximum absolute errors were **2.5664, 2.4282 and 9.8964** LogP units. DrugBank_4217 fell from 10.1111 to 0.2147. The largest cached value in the entire library was 4.7357.

The 43 false passes comprised 6/70 OpenFF records and 37/455 additional ingredients. Only 27 of the 50 highest-LogP structures remained on the shortlist, giving Jaccard 27/73. Full-library Spearman ρ was 0.8065 and Kendall τᵦ was 0.6245. Within the 27 shared entries, τᵦ was 0.5271. The JSON contains both ordered lists and every false pass.

## Reproducibility and files

CPU-only runs used Python 3.12.13 for the main pipeline, PyMOL Open-Source 3.2.0a0.post5937 (commit `410f884c40ea96ea9d99fa7779d2a888c3f14596`), RDKit 2026.09.3, Meeko 0.9.0, Vina 1.2.7, ProLIF 2.2.3, Dimorphite-DL 2.1.0, SciPy 1.18.1 and OpenFF Toolkit 0.19.1. OpenFF conversion was checked with RDKit 2026.03.1 and 2026.09.3. The JSON records installed component hashes, including the template routine, and input and table hashes.

| Input | SHA-256 |
|---|---|
| MiniDrugBankTrimmed.sdf | `911e602b1f1a4ccdfa44be9d0695ad3caeb242d5e0eb1e5ae3b59e3c8cad1bb3` |
| Orange Book products.txt | `b60a115e422b90ab934ae6c25fb519f4172d78eb47a2b363e828c4f666a3b5e2` |
| 1M17 PDB | `5b020cd186307d657de80611793554b074f6936a3443d33f81d9b1a58004962e` |
| 3WIP PDB | `a31016482c9312ad7226950b6ea4341a9b333f79aad96697f5299e462d5aa74e` |

- [Structured results](../ds_pymol_rdkit_summary.json) include full-precision summaries, individual records, top poses, Vina components, fingerprints and provenance.
- [PyMOL pairs](../ds_pymol_chiral_alkyne_quat.csv) contain 85 rows. Filter by `cohort` and `format` to separate panel results, crystals and the supplementary drug.
- [RDKit pairs](../ds_rdkit_assign_tautomer_crippen.csv) contain 525 main and 56 alternate rows. Amine results are on main rows. For the pH sensitivity analysis, `ph74_result` indicates reuse, exclusion or a separate `ph74_subset` record. Nested cells use JSON and atom indices start at zero.

Every populated CSV field was checked against the JSON. All three local file hashes matched the remote originals. The dedicated temporary working directory was removed in full. A fresh SSH connection confirmed that neither the directory nor a symlink remained at 07:22:15 UTC on 31 December 2026.
