# Revision Summary: `bioRxiv v1` → `bioRxiv v2` (*Nature Computational Science* Full Package)

This document summarizes all substantive additions and updates introduced in **`bioRxiv v2`** (`manuscript/biorxiv_v2/`) relative to the submitted **`bioRxiv v1`** preprint (`manuscript/biorxiv_v1/`, preserved untouched as the v1 archival record).

---

## 1. Major Scientific & Engineering Upgrades

1. **Supply-Chain Gap Closure (`110 → 116` Evaluated Components; `610 → 647` S1 Root Causes; `146 → 170` S2 Controls)**:
   - Completed live-executed, patch-verified CPU audits of six major active open-source ecosystems not yet covered in `v1`: **`REINVENT4` `4.9.34`** (`98816bf`, `NC-502`–`NC-509`, `6` controls), **`AiZynthFinder` `4.4.1`** (`21ff546`, `NC-510`–`NC-515`, `5` controls), **`Psi4` `1.11`** (`8c6431ac`, `NC-516`–`NC-518` + `ISS-63` tracking `psi4/psi4#3589`, `4` controls), **`JAX / XLA` `0.12.2`** (`8c650df5`, `NC-519`–`NC-521`, `3` controls including `18/18` clean sparse reductions), **`OpenDDE` `2.0.1`** (`41f404a`, `NC-522`–`NC-530`, `3` controls), and **`BioEmu-2` `0.1.0rc0`** (`c87387a`, `NC-531`–`NC-537`, `3` controls).
   - Every Round-9 record was reproduced end-to-end (`exit 0`, zero AST-only findings), checked against both open GitHub issues and pull requests (`gh issue list --state all` + `gh pr list --state all`), and verified via isolated source-copy patches.

2. **W20 Paired Downstream Counterfactual Decision-Impact Benchmarks (`141,710` Live Rows across `6` Modules, `24` Round-8 `NC` IDs)**:
   - Quantified concrete decision shifts alongside explicit non-flipping controls across `PyTorch Geometric` (`24/198` FDA chiral drugs, `30/30` `E/Z` pairs, `D3` top-10 `158.5×` swap, `7/14` `3PBL` docking flips), `OpenADMET-Models` / `scikit-fingerprints` (`52.5%` validation scaffold leakage, negative CV RAE selecting `Dummy`, `14/14` OOD misses, and honest common-refit control), `LAMMPS` (`r-RESPA` `-5.24 pp` *gauche* shift, `λ=0.5` Ewald BAR `-6.90 kcal/mol`, Class II restart `+8.32 kcal/mol`, and honest endpoint-canceling full `0→1` Ewald control), `gufe` / `cinnabar` (`7/7` `Fe(II)→+3` complexes, `12/12` identical-model `p=0` false significance, `60/113` replicate cycle-closure flips), `PLINDER` / `openmm-ml` (`52/52` neutralized divalent ions, `65/322` under-reported test leaks, `-3.59 kcal/mol` solvated `ANI-1ccx` peptide TI shift, `94/200` boundary link-atom spikes), and `deeptime` / `MatterSim` / `NequIP` / `Orb` (`15/16` clinical drug conformer flips in `MatterSim`, `8/16` in `NequIP`, `0` cache error on official `OrbMol-v2`).

3. **Expanded Public GitHub Default Exposure Census (`268` `W16` + `318` Classified `W19` + `352` Inspected `W20` Repos, Exact Inclusion-Exclusion Union = `896` Distinct Classified Repositories)**:
   - Added `18` read-only single-term GitHub code-search queries across `356` sampled public repositories (`352` inspected; `9` overlapping with `W19`'s `318` classified hashes), confirming `42.3%–100.0%` unguarded default usage across `PyG`, `openmm-ml`, `Orb`, `MatterSim`, `NequIP` (`39/39 = 100%`), `e3nn`, `cinnabar`, `gufe`, `PLINDER`, `deeptime`, `scikit-fingerprints`, `OpenADMET` and `LAMMPS`.

4. **Complete Zero-RNG, Direct-Evidence *Nature Computational Science* (`Analysis`) Visual Suite & `v1` Erratum Notes**:
   - Upgraded from the single-figure `bioRxiv v1` rapid preprint to a full pure-English `183 mm` (`600 DPI` PNG + Vector PDF) multi-figure submission suite (**Main Figures 1–6**, **Extended Data Figures 1–2**, **Main Tables 1–3**, **Extended Data Tables 1–2**): **Fig. 1a** reuses the top 428-px illustrated 4-scene raster from `manuscript/figures/fig1_atlas_overview.jpg` with a `v2` subtitle overlay correcting `1AHW` matched `sample 1` to `pLDDT = 85.4`, while all quantitative data panels (**Fig. 1b–d** through **Extended Data Fig. 2d**) load directly from archived `evidence/` and `registry/` files with zero RNG calls, zero analytic curve synthesis, build-time `open`-hook provenance verification, and machine-readable `panel_provenance_manifest.json`.
   - Corrected minor `v1` prose/metric attributions transparently in `v2`: `PDB 3NXU` is `CYP3A4` (`P08684`, ritonavir; `ΔRMSD = +4.33 Å`, `2.24 → 6.56 Å`) rather than `iNOS`; `Boltz-2` eutomer concordance is reported strictly on matched endpoints (`pIC50`: `50.0% [6/12] → 75.0% [9/12]`; `prob`: `41.7% [5/12] → 66.7% [8/12]`); `BTK C481S` distinguishes the `20.9×` experimental IC50 advantage from the `-1.00 ΔpIC50` (`~10.1×`) predicted inversion; `1AHW` separates matched `sample 1` (`64.3 Å` antigen-aligned `Fab` Cα centroid shift, `pLDDT = 85.4`) from the top-ranked `FP8` pose (`41.8 Å` DockQ LRMSD vs `FP32`, `pLDDT = 85.6`); and `Uni-Dock` `MTORC1` separates `batch = 64` (`1–4` top-25 actives) from `batch = 256` (`0–3`) while distinguishing `W8` pairwise median from `W18` pairwise mean `Jaccard`.

5. **`aidd-integrity v0.2.0` Pre-Flight SDK/CLI & Offline Top-15 Responsible Disclosure Packets**:
   - Added `8` new zero-dependency Round-8/9 offline guards (`21` total public contracts) plus `aidd-integrity audit-lammps`, `aidd-integrity audit-psi4`, and single-command offline verifier `scripts/verify_v2.py`.
   - Staged `15` archival, maintainer-ready responsible disclosure & minimal patch packets (`PKT-01`–`PKT-15`) offline under `upstream_disclosures/v2_patch_packets/`.

---

## 2. File Parity Comparison (`v1` Archived vs `v2` Current)

| Deliverable | `bioRxiv v1` (locked archive) | `bioRxiv v2` (current) |
| :--- | :--- | :--- |
| Main Manuscript PDF | `manuscript/biorxiv_v1/Manuscript_bioRxiv_v1.pdf` (`1` Fig, `3` Tables) | `manuscript/biorxiv_v2/Manuscript_bioRxiv_v2.pdf` (`6` Main Figs, `2` ED Figs, `3` Main Tables, `2` ED Tables) |
| Supplementary Information PDF | `manuscript/biorxiv_v1/Supplementary_Information_bioRxiv_v1.pdf` (`S0–S2`, `[S1]–[S123]`) | `manuscript/biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf` (`S0–S3`, W20 Census, `PKT-01..15`, `[S1]–[S129]`) |
| Machine-Readable Datasets | `Supplementary_Data_{0_110,1_610,2_146}.csv` | `Supplementary_Data_{0_116,1_647,2_170}.csv` (`0` CJK chars) |
| Figures Directory | `manuscript/biorxiv_v1/assets/fig1_atlas_overview.jpg` | `manuscript/figures/atlas_ncs_en/out/{fig1..fig6,ed_fig1..ed_fig2}.{png,pdf}` |
| Reference List | `[1]–[76]` | `[1]–[82]` (added `REINVENT4`, `AiZynthFinder`, `Psi4`, `JAX`, `OpenDDE`, `BioEmu-2`) |
