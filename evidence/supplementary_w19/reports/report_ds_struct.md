# How numerical discrepancies change protein structure and profile search decisions

**Paired CPU evaluation · 90 PDB entries · 20 Pfam families · 31 December 2026**

All 20 known complexes were retrieved by Foldseek, yet every one failed the downstream interface screen under default scoring. In a separate set of 100 experimental structure pairs, the RMSD printed with **`--exact-tmscore 1`** accepted all 51 pairs that failed a 2 Å Kabsch test. The effect depended on how a score was used. An inflated query-chain TM-score produced ten false passes in a one-sided screen at 0.70, while Foldseek’s own chain threshold rejected all ten.

| Experiment | Reference decision | Evaluated decision | Paired consequence |
|---|---:|---:|---|
| 3A · Complex screen | 20/20 pass with metric computation enabled | 0/20 pass by default | 20 true positives lost |
| 3B · Experimental pairs, 2 Å | 51/100 fail by Kabsch | 0/100 fail in exact mode | 51 false passes |
| 3C(i) · Peptides, TM ≥ 0.80 | 8/20 pass by certified bounds | 18/20 pass by default | 10 false passes |
| 3C(ii) · Partial chain, TM ≥ 0.70 | 0/10 pass after query-length normalization | 10/10 pass on the exported field | 0/10 pass the actual CLI filter |
| 3D · Same atoms, reordered alternatives | 2,567 corresponding residues | 171 changed 3Di tokens | 35 DSSP labels changed |
| 3E · Held-out 20-residue tails | 13/20 hits with clean profiles | 8/20 hits with A3M profiles | 6 lost, 1 gained |

These are paired observations on selected cohorts. Repeated models, related proteins, overlapping terminal fragments and deliberate perturbations make the observations dependent. Percentages describe these panels. They do not estimate error prevalence across the PDB or Pfam.

## 3A · A metric-dependent loss of complex recall (NC-355)

Each [deposited coordinate file](https://www.rcsb.org/docs/programmatic-access/file-download-services) contained at least two protein chains and at least one interchain Cα distance strictly below 8 Å in model 1. The unit was an entry, with one self-search per condition. A complex passed if any returned assignment satisfied the screen. This tests known-positive retention after retrieval. It does not establish sensitivity to remote homologues or the biological relevance of a crystal contact.

| Readout | Default | `--multimer-tm-threshold 0.01` |
|---|---:|---:|
| Self-hit returned | 20/20 | 20/20 |
| Every row zero on all five requested metrics | 20/20 | 0/20 |
| Interface lDDT ≥ 0.50 | 0/20 | 20/20 |
| Query complex coverage ≥ 0.50 | 0/20 | 20/20 |
| Either criterion | **0%** | **100%** |

The five fields were `qcomplexcoverage`, `tcomplexcoverage`, `qchaintms`, `tchaintms` and `interfacelddt`. We checked every value in each chain list. With scoring enabled, identity assignments had query coverage 1.000 and interface lDDT 0.929–1.000. Thus the default zeros could remove valid hits even when the search itself succeeded. The threshold is an operational control in this build. Its general effect on nonidentical complexes was not tested.

**Cohort** 4HHB, 1A3N, 1HVR, 1ACB, 2PTC, 1BRS, 1CGI, 1PPF, 1VFB, 1A22, 1AHW, 1WEJ, 1JPS, 1DQJ, 1MLC, 1NCA, 1NSN, 1OSP, 1QFW and 1BVK. [Contact checks and hashes](../ds_foldseek_multimer_20complexes.csv) · [All reported assignments](../multimer_raw.json)

## 3B · RMSD-based validation (NC-358)

The primary cohort comprised 70 within-ensemble NMR pairs and 30 between-entry pairs. A separate stress test added 80 two-block perturbations. Both modes produced identical aligned residue indices in all 180 pairs. We fitted a proper rotation in float64 on paired Cα positions only, using the printed starts and CIGAR. A second fit with SciPy agreed within 3.45 × 10⁻¹³ Å. The default RMSD differed from Kabsch by at most 0.00483 Å.

**False passes / reference failures** count a reported RMSD at or below the cutoff among pairs whose Kabsch RMSD exceeded it.

| Cohort | Pairs | Default ≤2 Å | Exact ≤2 Å | Default ≤3 Å | Exact ≤3 Å |
|---|---:|---:|---:|---:|---:|
| Experimental, all | 100 | 0/51 | **51/51** | 0/31 | **31/31** |
| Experimental, 0.5–12 Å | 89 | 0/45 | 45/45 | 0/25 | 25/25 |
| Constructed, all | 80 | 0/60 | 60/60 | 0/50 | 50/50 |
| Combined, all | 180 | 0/111 | 111/111 | 0/81 | 81/81 |
| Combined, measured 4–12 Å | 52 | 0/52 | **52/52** | 0/52 | **52/52** |

The last row contains 13 experimental and 39 constructed pairs. Every exact-mode value in this interval was ≤0.7746 Å. For example, 1CLL A versus 1CFD A had 144 matched residues, a Kabsch RMSD of 10.829 Å and an exact-mode RMSD of 0.2742 Å. Subsets use unrounded measurements inclusive of both endpoints. Rounding coordinates to 0.001 Å put some constructed pairs just outside nominal endpoints. All observations remain in the data.

### The error depends on both length and displacement

Let $K$ be the numeric Kabsch RMSD in ångströms and $L$ the number of matched positions. The observed exact-mode output closely followed $\sqrt{K/L}$. Its mean absolute residual was 0.0000245 Å, compared with 0.251 Å for $K/\sqrt L$. Thus the proposed length-only fractional bias $1-1/\sqrt L$ describes the special case $K=1$. The empirical relation is specific to this build and the stated numeric units.

| Matched residues | Experimental + constructed | Mean underestimate | Min–max | Mean length-only prediction |
|---|---:|---:|---:|---:|
| 20–39 | 25 + 8 | 85.86% | 68.38–93.54% | 80.95% |
| 40–79 | 34 + 16 | 90.01% | 62.01–96.69% | 87.15% |
| 80–119 | 0 + 8 | 94.31% | 86.39–97.22% | 90.38% |
| 120–159 | 37 + 16 | 94.22% | 82.85–97.93% | 91.61% |
| 160–219 | 3 + 8 | 95.95% | 90.32–98.03% | 93.16% |
| 220–300 | 1 + 24 | 96.46% | 91.00–98.33% | 93.93% |
| **All** | **100 + 80** | **91.94%** | **62.01–98.33%** | |

Underestimation is $100(1-R_{\mathrm{reported}}/K)$ per pair. The mean was 90.22% for experimental pairs and 94.09% for constructed pairs. The upper length bins rely heavily on constructed structures.

**Sampling and reconstruction.** NMR comparisons used model 1 against models 2–6 of 1L2Y, 1D3Z, 2K39, 1G03, 2M8I, 1MYF, 1PIT, 1E0L, 1FSD, 1SSU, 1CFC, 1BHI, 1JRJ and 2PTL. Between-entry comparisons included globins, lysozyme, ubiquitin, adenylate kinase and calmodulin. We added conformationally diverse experimental pairs after the initial panel to increase coverage of large displacements. The [pair table](../ds_foldseek_exact_rmsd_pairs.csv) gives every accession, chain, model, slice, CIGAR and decision. The [initial](../b_raw.json) and [additional](../bx_raw.json) measurements include the aligned coordinates.

For stress tests, chain A of 1L2Y, 1CRN, 1UBQ, 1A2P, 1LYZ, 1MBO, 1AKE, 1TIM, 1B8O and the first 300 residues of 1US0 were divided at the midpoint. Opposite translations parallel to (1,2,3) were calibrated to full-chain RMSDs of 0.5, 1.5, 2.5, 4, 6, 8, 10 and 12 Å. The discontinuity can break backbone geometry. These are numerical stress tests, with no claim of physical accessibility.

## 3C · Which TM-score decisions changed?

### Short peptides (NC-362)

Models 2 and 3 were each compared with model 1 of chain A for 1E0Q, 1L2Y, 1RIJ, 1E0N, 1FSD, 1FME, 1PSV, 2M7T, 1JY4 and 2JOF. The 20 comparisons spanned 17–35 residues, all fully aligned. Mean query TM-score was 0.8689 by default and 0.7628 with exact scoring.

| TM cutoff | Default passes | Exact passes | Standard passes | False default passes / all | False passes / standard failures |
|---|---:|---:|---:|---:|---:|
| ≥0.50 | 20 | 20 | 20 | 0/20 (0%) | Undefined, no failures |
| ≥0.70 | 19 | 15 | 15 | 4/20 (20%) | 4/5 |
| ≥0.80 | 18 | 8 | 8 | 10/20 (50%) | 10/12 |

For each fixed correspondence we bounded the best attainable standard score over rigid transformations. Both bounds fell on the same side of each cutoff. Exact-mode decisions agreed with these bounds in all 60 comparisons. A method that discards a peptide as non-novel above 0.80 would discard ten additional peptides here. This is a threshold disagreement. Pairs drawn from one NMR ensemble already share sequence ancestry.

We used the [standard protein normalization](https://raw.githubusercontent.com/pylelab/USalign/master/param_set.h), $d_0=0.5$ Å through length 21 and $\max(0.5,1.24(L-15)^{1/3}-1.8)$ thereafter. The score is the sum of $1/(1+(d_i/d_0)^2)$ over matches divided by query length. Bounds concern the reported alignment only. [Scores and bounds](../ds_foldseek_short_peptides_20.csv) · [Aligned coordinates](../ci_raw.json) · [Integer certificates](../tm_certificates.json)

### Asymmetric complexes (NC-363)

We used contacting A/B pairs from 1TIM, 1GFL, 3SDH, 1IX9, 1AVW, 1A4F, 1HHO, 1AKE, 1AHW and 1MLC. The target retained both chains. The query kept B as an anchor and a 30–40-residue window of A selected for maximum interchain Cα contacts, with ties resolved by earliest start. We displaced that window 2.5–4.0 Å away from the centroid of B. Full target A lengths were 141–247 residues. These are constructed partial queries of deposited chain pairs.

Holding the returned complex transformation and CIGAR fixed, the mean query-chain score was **0.252** using query $d_0$ and **0.778** using target $d_0$. The latter reproduced the exported score to within 0.00051. Query-length normalization put all ten below 0.30. Target-normalized chain scores were 0.102–0.181.

| Threshold | Corrected query passes | Exported query-only false passes | Actual `--chain-tm-threshold` false passes | Full self-controls retained |
|---|---:|---:|---:|---:|
| 0.70 | 0/10 | **10/10** | **0/10** | 10/10 |
| 0.80 | 0/10 | **4/10** | **0/10** | 10/10 |

The one-sided effect is substantial. The proposed built-in filter failure did **not** reproduce under default coverage mode. The low target scores are consistent with rejection by a two-sided check. We obtained scores with the 0.01 multimer threshold and ran each chain threshold separately. [Constructs and decisions](../ds_foldseek_multimer_partial_10.csv) · [Transforms, distances and controls](../multimer_partial_raw.json)

## 3D · Alternative-conformer order changes structural annotations (NC-364, NC-366)

All 15 structures changed at least one 3Di token. Across structures the mean flip rate was **6.12%** and the maximum was **17.11%** in 1M40. Pooling residues gave 171/2,567 (6.66%). The largest absolute changes in bit score, RMSD and lDDT were 212 bits, 0.3523 Å and 0.0153.

| Self-search metric | Original against original | Original against reordered | Mean paired change |
|---|---:|---:|---:|
| Bits | 1,460.87 | 1,406.53 | −54.33 |
| RMSD (Å) | 0.00616 | 0.15575 | +0.14959 |
| lDDT | 1.00000 | 0.99603 | −0.00397 |

For [DSSP](https://github.com/PDB-REDO/dssp), **536/2,567 residues (20.88%)** changed by more than 1° in either φ or ψ, and **35/2,567 (1.36%)** changed by more than 30°. Corresponding unweighted structure means were 22.49% and 1.66%. No residue identifiers or angle availability changed. Seven structures had **35 label changes**. Of these, 33 involved H, E, T, S, B or G at either endpoint. The 28 starting in those classes comprised H 5, E 1, T 7, S 12, B 0 and G 3. Five more started in coil and two changed from polyproline II to coil.

| Entry | Å | Altloc residues | Residues | Δ3Di | >1° | >30° | Δlabel |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2VB1 | 0.65 | 57 | 129 | 22 | 48 | 2 | 2 |
| 1EJG | 0.54 | 17 | 46 | 1 | 7 | 1 | 0 |
| 1US0 | 0.66 | 79 | 313 | 33 | 83 | 3 | 5 |
| 1GCI | 0.78 | 22 | 269 | 7 | 10 | 3 | 2 |
| 1N55 | 0.83 | 33 | 249 | 10 | 8 | 2 | 0 |
| 1MC2 | 0.85 | 10 | 122 | 3 | 0 | 0 | 0 |
| 1M40 | 0.85 | 175 | 263 | 45 | 177 | 5 | 14 |
| 2O7A | 0.84 | 27 | 116 | 4 | 55 | 3 | 0 |
| 1RB9 | 0.92 | 11 | 52 | 3 | 8 | 2 | 0 |
| 1L9L | 0.92 | 10 | 74 | 1 | 0 | 0 | 0 |
| 1PQ7 | 0.80 | 15 | 224 | 10 | 26 | 0 | 2 |
| 1NWZ | 0.82 | 25 | 125 | 2 | 24 | 2 | 0 |
| 3NIR | 0.48 | 15 | 46 | 2 | 27 | 2 | 0 |
| 1IEE | 0.94 | 37 | 129 | 15 | 31 | 3 | 8 |
| 1IX9 | 0.90 | 41 | 410 | 13 | 32 | 7 | 2 |

1KTH and 1UCS had only three and six qualifying residues. We substituted 1IEE and 1IX9. We reversed the positions of nonblank alternate rows within each model, chain, residue number, insertion code, component and atom name. All other lines remained fixed. We verified exact equality of the line multisets and identical Foldseek primary sequences. Foldseek `createdb` and `easy-search` were run against both target versions. Per-entry bit scores sum across corresponding chains, while RMSD and lDDT average across chains. The 3Di comparison used full token strings. DSSP comparisons used author chain and residue identifiers, the smaller circular angle difference and strict cutoffs on the printed 0.1° grid. Undefined 360° values were excluded. This tests order sensitivity without assigning biological priority to either conformer.

[Per-entry changes and hashes](../ds_altloc_15structures_foldseek_dssp.csv) · [Residue-level angles, labels, tokens and hits](../altloc_raw.json)

## 3E · Terminal information loss in profile search (NC-356)

The two input encodings had **identical match columns** in all 20 families. All 2,475 output positions remained present. Across the last 30 positions of each profile, 593 responded to a change in the homologous rows of the clean alignment. Of these, **136 (22.93%)** showed no response in the A3M profile. The unresponsive A3M suffix spanned 5–12 positions, averaging 7.15. The mean consensus identity to the clean output was **91.81%** over the full profile and **75.83%** over its last 30 positions.

| Held-out tail | Clean recall | A3M recall | Paired losses / gains | Recall change | Median E-value ratio, A3M / clean |
|---|---:|---:|---:|---:|---:|
| 20 residues | 13/20 (65%) | 8/20 (40%) | 6 / 1 | −25 pp | 4.26× |
| 35 residues | 18/20 (90%) | 16/20 (80%) | 2 / 0 | −10 pp | 5.81× |
| 50 residues | 19/20 (95%) | 17/20 (85%) | 2 / 0 | −10 pp | 4.39× |

At each length the A3M E-value worsened in 17 families and improved in three. Recall used the default `mmseqs search` prefilter and E ≤ 10⁻³. A separate permissive search with `--prefilter-mode 2 -e 1000000` measured paired E-values for all targets, including missed hits. No value was imputed for a missing default hit. The database contained the final 20, 35 and 50 ungapped residues of each held-out Pfam domain, 60 sequences in total. These are nested domain tails. The small database and selected families limit extrapolation to proteome-scale retrieval.

**Input construction.** We selected 20 complete [Pfam-A seed](https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.seed.gz) Stockholm records with 60–198 query positions and 6–21 retained rows each. Query-gap residues in other rows became lowercase insertions. Each homolog had 5–25 inserted residues in total, including an internal run of at least five. The clean version stripped lowercase letters. We verified equality of every remaining row and excluded the held-out sequence by identifier and sequence. Each target came from the same family with 30–80% query identity over query positions. The archive transfer ended early after all selected records were complete. We re-read and verified the 20 record hashes. No whole-archive integrity or representativeness claim is made.

We ran [MMseqs2](https://github.com/soedinglab/MMseqs2/wiki) `tar2db --output-dbtype 11`, `msa2profile --msa-type 1` or `2`, `profile2consensus` and profile search. Removing lowercase residues while retaining type 1 gave the same position-specific scoring matrices (PSSMs) as clean type 2 for all 20 families. Primary profiles were generated one family per process, then collected into a common query database. A separate batched build differed in three A3M PSSMs and one consensus, with the same recall counts at all lengths.

**Column probe.** For each of the last 30 columns, we kept the query fixed and changed every non-gap homolog residue at that column to W, or to D if already W. We compared the entire printed `profile2pssm` matrix with the unmodified baseline. A lost response required a changed clean matrix and an unchanged A3M matrix. This operational measure includes the effect of profile weighting, filtering and score quantization. It cannot establish the exact internal parser boundary. Consensus changes are distances from the paired clean output, without an assumption that the consensus is the true ancestral sequence.

[Family accessions, hashes and hits](../ds_mmseqs_msa2profile_truncation.csv) · [Paired inputs and held-out sequences](../pfam_inputs.json) · [PSSMs and search rows](../mmseqs_raw.json)

## Reproducibility and scope

All computational work ran on CPU on a dedicated Linux x86-64 CPU workstation with `CUDA_VISIBLE_DEVICES=""`. [Foldseek](https://github.com/steineggerlab/foldseek) reported `1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`, MMseqs2 reported `7a7ac874432c0cfead8e46ed43b76ce36347c3a5` and mkdssp reported 4.6.1. The [summary](../ds_struct_search_summary.json) records executable SHA-256 digests, numerical dependencies and subgroup statistics. The [structure manifest](../structure_manifest.csv) gives direct source URLs, both compressed and decompressed hashes, methods, titles and chain lengths. [Command records](../commands.json) document the paired settings.

For 3B and 3C, coordinate exports retained the first available N, Cα, C, O and Cβ for each polymer residue with a Cα. Model numbers start at 1. Optional slice endpoints are zero-based and half-open. We used exhaustive search and a permissive E-value limit to retain assigned pairs in both scoring modes. One initial partial-complex query failed default retrieval, so all 3C(ii) conditions used identical permissive retrieval. The comparisons isolate scoring conditional on alignment. They do not measure discovery sensitivity. No tool source was patched. The NC identifiers denote the study hypotheses.

<details>
<summary>How the short-peptide cutoff certificates can be checked</summary>

Lower bounds use a feasible rigid placement from iteratively reweighted fits started at the full chain and five-residue windows. A rational quaternion rotation, translation and downward-rounded $d_0$ give a conservative score. Upper bounds use an upward-rounded $d_0$ and a sum-of-squares certificate for every rigid placement. The bound need only separate the cutoff. It need not equal the optimal score.

Center each chain, rotate the query by the stored pre-rotation, and scale both chains by the upper $d_0$. Write $(r,d)=Hv$ as two scalar-first quaternions with $r$ encoding rotation and $d=t r$ for a pure translation quaternion $t$. Then $K=2r^\top d=0$, $P=r^\top r$ and $D_i=P+\|r x_i-y_i r+d\|^2$ give each contribution $P/D_i$. The stored positive quadratic $Q$, quadratics $B_i,C_i$ and positive Gram matrices certify $B_iD_i - QP + KC_i \ge 0$ and $\sum_i B_i = n\,UQ$.

Dividing by $QD_i$ and summing proves a mean score at most $U$. The change of variables $H$ is nonsingular. SCS generated candidates. We checked coefficient identities and positive definiteness with integer arithmetic after rounding the coefficients, including a congruence to strict positive diagonal dominance.

In the certificate JSON divide scaled integers by `scale`. Quaternion rotations are stored as xyzw, normalized before use with row vectors. Quadratic coefficients use lexicographic degree-two monomials with repetition. Correct the final $B_i$ to enforce the sum identity. Expand the stored Gram upper triangles symmetrically in that monomial basis. For each lexicographic degree-four monomial, add its coefficient residual to the indicated `repair_pair` diagonal or split it equally between the two symmetric off-diagonal entries. The resulting rational matrices are the checked certificates. The lower-bound placement uses the original uncentered coordinates.

</details>

**Data handling.** The scope was scientific and numerical. Existing repositories and environments were left unchanged. Downloads, temporary executables and scripts were confined to an isolated temporary working directory. All 25 transferred tables and JSON files passed SHA-256 comparison. After removal, a fresh verification check confirmed that neither the directory nor a symbolic link remained at **07:22:34 UTC on 31 December 2026**.
