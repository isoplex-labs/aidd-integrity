# bioRxiv v1 Submission Package & Portal Metadata

## 1. Upload File Manifest (`manuscript/biorxiv_v1/`)

1. **Main Manuscript PDF (upload as Primary Manuscript PDF — Single PDF with embedded Figure 1 & Tables 1–3):**
   - `Manuscript_bioRxiv_v1.pdf` (compiled via `Tectonic 0.17.0` from `main_biorxiv_v1.tex` using `Isoplex Labs Technical Report Template v1.6`, `isoplex-report.cls`, and `isoplex-report.bst`)
2. **Supplementary Material Files (upload under Supplemental Material):**
   - `Supplementary_Information_bioRxiv_v1.pdf` — Complete pure-English Supplementary Information PDF (Methodological Notes, Dual-Dimension `6 × 19` Taxonomy Table, Supplementary Table S0 [`110` components], Supplementary Table S1 [`610` root-cause silent failures], Supplementary Table S2 [`146` verified positive/negative controls], and `[S1]–[S123]` Supplementary References)
   - `Supplementary_Data_0_Software_Inventory_110.csv` — Machine-readable Supplementary Data 0 (`110` evaluated packages, evaluators, and public benchmarks)
   - `Supplementary_Data_1_Silent_Failures_610.csv` — Machine-readable Supplementary Data 1 (`610` deduplicated silent-failure root causes)
   - `Supplementary_Data_2_Verified_Controls_146.csv` — Machine-readable Supplementary Data 2 (`146` verified baselines and clean negative controls)
3. **Standalone High-Resolution Figure (if requested separately by portal):**
   - `assets/fig1_atlas_overview.jpg` (and `../figures/atlas_ncs/out/fig1_atlas_overview.pdf`)

---

## 2. Copy-Paste Portal Metadata

- **Title:**
  `An atlas of silent failures in modern AI drug design toolchains`
- **Authors (in exact order):**
  1. `Jianyu Lin` — Affiliation: `Isoplex Labs` (Co-author)
  2. `Zhengwang Luo` — Affiliation: `Isoplex Labs` (Co-author)
  3. `Binbin Su` — Affiliation: `Isoplex Labs` (**Corresponding Author**)
- **Recommended bioRxiv Subject Category:**
  `Bioinformatics` (or `Biophysics` / `Pharmacology and Toxicology`)
- **Article Type:**
  `New Results`
- **Keywords:**
  `computational drug discovery; silent software failures; scientific reproducibility; all-atom co-folding; machine-learning interatomic potentials; molecular dynamics`

### Abstract (213 words — strictly within bioRxiv's 250-word limit)

Early-stage computational drug design routinely chains chemical standardization, molecular docking, all-atom biomolecular co-folding, protein design, machine-learning interatomic potentials and molecular dynamics into multi-package workflows whose outputs directly govern compound purchasing, chiral synthesis prioritization and ADMET model deployment. Here we evaluate 110 widely used open-source packages, structural evaluators and public benchmarks across five functional layers. Alongside 146 verified functional baselines and clean negative controls, we identify 610 distinct root-cause silent failures—executions that terminate normally without warnings while corrupting stereochemistry, physiological charge, free energies or candidate rankings—of which 529 remain unfixed on upstream development HEAD across 105 components. Ranked by severe-failure footprint and affected-tool prevalence, these defects form a two-level atlas of 6 categories and 19 recurring failure patterns. Translating this taxonomy into five solver-agnostic physical and algebraic invariant probes uncovered 40 previously unreported HEAD defects across untested package–pattern pairs. In realistic discovery settings, these silent distortions drop half of wet-lab actives during docking rescoring, degrade eutomer-over-distomer potency ranking below random guessing, quantize explicit-water energies into 1.44–4.90 kcal/mol steps that erase the ~1.36 kcal/mol (10-fold Kd) resolution required for lead optimization, and leak 50% of validation scaffolds into ADMET training sets. A census of 555 public repositories confirms widespread unguarded default usage, and conservative Monte Carlo modeling indicates potential direct waste on the order of ~$50,000 per early single-target campaign. Evaluations across five NVIDIA GPU architectures, multi-drug ablations and a five-stage wet-lab PKM2 funnel demonstrate that sub-millisecond pre-flight invariant checks and live runtime probes (<1 ms per molecule) eliminate cross-stage silent corruptions without throughput loss while delineating high-risk boundaries for multi-chain FP8 inference.

### Data and Code Availability Statement

All code, pre-flight invariant guards (`G1–G6`), live runtime probes (`aidd-integrity`), Supplementary Tables `S0–S2` (`Supplementary Data 0–2`), SHA-256 evidence manifests, and reproduction scripts are openly available at https://github.com/isoplex-labs/aidd-integrity.

### Competing Interests Statement

The authors are researchers at Isoplex Labs and declare no competing financial interests related to the evaluated open-source software packages.
