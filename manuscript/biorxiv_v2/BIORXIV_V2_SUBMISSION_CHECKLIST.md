# bioRxiv v2 / Nature Computational Science Submission Package & Portal Metadata

## 1. Upload File Manifest (`manuscript/biorxiv_v2/`)

1. **Main Manuscript PDF (Primary Manuscript PDF — Single PDF with embedded Main Figures 1–6, Extended Data Figures 1–2, Main Tables 1–3, and Extended Data Tables 1–2):**
   - `Manuscript_bioRxiv_v2.pdf` (compiled via `Tectonic` from `main_biorxiv_v2.tex` using unmodified `Isoplex Labs Technical Report Template v1.6`, `isoplex-report.cls`, and `isoplex-report.bst`)
2. **Supplementary Material Files (upload under Supplemental Material):**
   - `Supplementary_Information_bioRxiv_v2.pdf` — Complete pure-English Supplementary Information PDF (`Methodological Notes`, `6 × 19` Taxonomy Summary, Supplementary Table `S0` [`116` components], Supplementary Table `S1` [`647` root-cause silent failures], Supplementary Table `S2` [`170` verified baselines & negative controls], Supplementary Table `S3` [`W20` `141,710`-row counterfactuals + `356`-repo GitHub exposure census], `PKT-01`–`PKT-15` archival disclosure index, and `[S1]–[S129]` Supplementary References)
   - `Supplementary_Data_0_Software_Inventory_116.csv` — Machine-readable Supplementary Data 0 (`116` evaluated packages, evaluators, and public benchmarks; `0` CJK chars)
   - `Supplementary_Data_1_Silent_Failures_647.csv` — Machine-readable Supplementary Data 1 (`647` deduplicated silent-failure root causes; `0` CJK chars)
   - `Supplementary_Data_2_Verified_Controls_170.csv` — Machine-readable Supplementary Data 2 (`170` verified baselines and clean negative controls; `0` CJK chars)
3. **Standalone Publication-Grade Figures (183 mm, 600 DPI PNG & Vector PDF):**
   - `../figures/atlas_ncs_en/out/fig1_atlas_overview.{png,pdf}` through `fig6_ecosystem_and_remediation.{png,pdf}`
   - `../figures/atlas_ncs_en/out/ed_fig1_cost_and_overhead.{png,pdf}` and `ed_fig2_live_environment_audit.{png,pdf}`
4. **Revision & Sync Documentation:**
   - `V1_TO_V2_REVISION_SUMMARY.md`
   - `FIG1_V1_TO_V2_SYNC_GUIDE.md`

---

## 2. Copy-Paste Portal Metadata

- **Title:**
  `An atlas of silent failures in modern AI drug design toolchains`
- **Authors (in exact order):**
  1. `Jianyu Lin` — Affiliation: `Isoplex Labs` (Co-author)
  2. `Zhengwang Luo` — Affiliation: `Isoplex Labs` (Co-author)
  3. `Binbin Su` — Affiliation: `Isoplex Labs` (**Corresponding Author**)
- **Recommended Subject Category:**
  `Bioinformatics` (or `Biophysics` / `Pharmacology and Toxicology`)
- **Article Type:**
  `New Results` (bioRxiv) / `Analysis` (*Nature Computational Science*)
- **Keywords:**
  `computational drug discovery; silent software failures; scientific reproducibility; all-atom co-folding; generative chemistry; machine-learning interatomic potentials; molecular dynamics`

### Abstract (240 words — strictly within bioRxiv's 250-word limit)

Early-stage computational drug design routinely chains chemical standardization, molecular docking, generative chemistry, retrosynthesis, all-atom biomolecular co-folding, protein design, quantum chemistry, machine-learning interatomic potentials and molecular dynamics into multi-package workflows whose outputs directly govern compound purchasing, chiral synthesis prioritization and ADMET model deployment. Here we evaluate 116 widely used open-source packages, structural evaluators and public benchmarks across five functional layers. Alongside 170 verified functional baselines and clean negative controls, we identify 647 distinct root-cause silent failures—executions that terminate normally without warnings while corrupting stereochemistry, physiological charge, free energies or candidate rankings—of which 565 remain unfixed on upstream development HEAD across 111 components. Organized by severe-failure footprint and affected-tool prevalence, these defects form a two-level atlas of 6 categories and 19 recurring failure patterns. Translating this taxonomy into five solver-agnostic invariant probes uncovered 40 previously unreported HEAD defects across untested package–pattern pairs. In realistic discovery settings and 141,710 live paired counterfactual evaluations, these silent distortions drop half of wet-lab actives during docking rescoring, flip enantiomer rankings across PyTorch Geometric, REINVENT4 and Boltz-2, quantize explicit-water energies into 1.44–4.90 kcal/mol steps erasing 10-fold Kd lead-optimization resolution, and leak 52.5% of validation scaffolds in OpenADMET. Censuses across 896 distinct classified public repositories confirm widespread unguarded default usage. Evaluations across five NVIDIA GPUs, multi-drug ablations and a five-stage wet-lab PKM2 funnel demonstrate that sub-millisecond pre-flight invariant checks (aidd-integrity, <1 ms per molecule) eliminate cross-stage silent corruptions without throughput loss while delineating high-risk boundaries for multi-chain FP8 inference.

### Data and Code Availability Statement

All code, pre-flight invariant guards (`aidd-integrity v0.2.0`, `21` contracts + `--live` probes), Supplementary Tables `S0–S3` (`Supplementary Data 0–2`), `15` archival upstream disclosure packets (`upstream_disclosures/v2_patch_packets/`), SHA-256 evidence manifests, and one-command verifier (`scripts/verify_v2.py`) are openly available at https://github.com/isoplex-labs/aidd-integrity.

### Competing Interests Statement

The authors are researchers at Isoplex Labs and declare no competing financial interests related to the evaluated open-source software packages.
