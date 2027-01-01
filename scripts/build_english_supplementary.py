#!/usr/bin/env python3
"""Compile 100% pure-English Supplementary Information and Supplementary Data 0-2 CSVs
from the canonical single-source registry (registry/master_silent_failures_registry.json).

Outputs:
  - manuscript/SUPPLEMENTARY_INFORMATION_EN.md
  - manuscript/biorxiv_v1/Supplementary_Data_0_Software_Inventory_110.csv
  - manuscript/biorxiv_v1/Supplementary_Data_1_Silent_Failures_610.csv
  - manuscript/biorxiv_v1/Supplementary_Data_2_Verified_Controls_146.csv

Strictly verifies zero CJK characters across all generated English files while preserving
exact numeric and record parity with registry/master_silent_failures_registry.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REG_JSON = ROOT / "registry" / "master_silent_failures_registry.json"
OUT_MD = ROOT / "manuscript" / "SUPPLEMENTARY_INFORMATION_EN.md"
BIORXIV_DIR = ROOT / "manuscript" / "biorxiv_v1"
OUT_S0 = BIORXIV_DIR / "Supplementary_Data_0_Software_Inventory_110.csv"
OUT_S1 = BIORXIV_DIR / "Supplementary_Data_1_Silent_Failures_610.csv"
OUT_S2 = BIORXIV_DIR / "Supplementary_Data_2_Verified_Controls_146.csv"

CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\u3000-\u303f\uff00-\uffef]")

LAYER_NAMES_EN = {
    "L1": "L1 · JIT & graphs (compiler kernels & equivariant tensor operators)",
    "L2": "L2 · Quantum & ML potentials (QM, tight-binding, MolSSI & MLIPs)",
    "L3": "L3 · Co-folding, design & structure search (all-atom co-folding, protein/antibody design & evaluators)",
    "L4": "L4 · Docking & cheminformatics (docking, chemical curation & molecular ML)",
    "L5": "L5 · MD, force fields & free energy (MD engines, topology converters, RBFE & public benchmarks)",
}

MACRO_EN = {
    "C1": (
        "Category 1 (C1) · Structure I/O & force-field conversion",
        "Silent alteration of chemical elements, bond orders, formal charges, stereocenters, or force-field parameters during fixed-width file parsing, automated structure standardization/repair, cross-engine parameter/unit conversion, or order-sensitive molecular graph featurization.",
    ),
    "C2": (
        "Category 2 (C2) · Cross-stage pose & physical-context mismatch",
        "Decoupled ligand conformations between structure generation and affinity scoring, loss of net charge, spin multiplicity, catalytic cofactors, cross-chain contacts, or explicit-hydrogen preconditions across interfaces, and alchemical force overwrites or thermodynamic solver sign/order inversions.",
    ),
    "C3": (
        "Category 3 (C3) · Concurrency, residual state & initialization order",
        "Irreproducible or order-dependent outputs caused by cross-sample descriptor/calculator cache contamination, in-place mutation of caller inputs, unsorted multithreaded ingestion races, shared batch PRNG streams, uninitialized stack memory, unsynchronized GPU streams, or inverted MD startup order.",
    ),
    "C4": (
        "Category 4 (C4) · Low-precision arithmetic, graph compilation & numerical singularities",
        "Numerical distortion caused by equivariant rotation pole singularities, mis-scaled thermochemical defaults, explicit-water total baseline energies exceeding single-precision (FP32) mantissa resolution, unmasked graph-compiler scatter reductions with zero force error, or FP8 multi-chain interface detachment masked by dataset medians.",
    ),
    "C5": (
        "Category 5 (C5) · Evaluation metrics & benchmark hygiene",
        "Formula and dimensional errors in structural or statistical evaluation metrics, broken rigid-body SO(3) rotation invariance, mirror-blind structural search, stereochemical blind spots in unguarded reference-free QC, miscalibrated model self-confidence on non-binders and resistance mutants, scaffold-leaking data splitters, and corrupted public benchmark records.",
    ),
    "C6": (
        "Category 6 (C6) · Dependency pinning, release lag & upgrade regressions",
        "Supply-chain persistence of silent defects where upstream fixes are blocked by hard-pinned downstream dependencies or lagging PyPI/Conda releases, major-version refactors regress precision safeguards, or publicly tracked upstream issues and pull requests remain unmerged on HEAD.",
    ),
}

PATTERNS_EN = {
    "M01": "Pattern 1.1 · Fixed-column & non-standard field I/O",
    "M02": "Pattern 1.2 · Unphysical isomers & ionization states from auto-cleaning",
    "M03": "Pattern 1.3 · Force-field table, constraint & unit conversion loss",
    "M04": "Pattern 1.4 · Order-sensitive molecular graph & SMILES chirality",
    "M05": "Pattern 2.1 · Decoupled structure-generation & affinity-scoring poses",
    "M06": "Pattern 2.2 · Dropped charge, cofactor, inter-chain or PBC context",
    "M07": "Pattern 2.3 · Alchemical force overwrite, soft-core omission & solver flip",
    "M08": "Pattern 3.1 · Cross-sample cache leakage & in-place input mutation",
    "M09": "Pattern 3.2 · Thread race, shared batch RNG & batched neighbor bleed",
    "M10": "Pattern 3.3 · Uninitialized memory, negative-index wrap, async stream or init order",
    "M11": "Pattern 4.1 · Geometric, periodic-box, thermochemical & statistical singularities",
    "M12": "Pattern 4.2 · Explicit-solvent total energy exceeds FP32 mantissa",
    "M13": "Pattern 4.3 · Unmasked graph-compiler scatter sum (zero force error)",
    "M14": "Pattern 4.4 · FP8 multi-chain interface collapse hidden by dataset medians",
    "M15": "Pattern 5.1 · Flawed metric formula, broken SO(3) invariance or mirror blindness",
    "M16": "Pattern 5.2 · Reference-free stereochemical blind spot or zero-filled output",
    "M17": "Pattern 5.3 · Self-confidence miscalibration, split leakage & benchmark data errors",
    "M18": "Pattern 6.1 · Downstream dependency version pin or formal release lag",
    "M19": "Pattern 6.2 · Version-upgrade precision regression & unmerged open bugs",
}

SW_BASIS_EN = {
    "SW-01": "Universal deep-learning runtime and graph compiler substrate (>56M monthly PyPI downloads)",
    "SW-02": "Default tiled GPU reduction kernel compiler for PyTorch Inductor",
    "SW-03": "CUDA-accelerated equivariant tensor-product and triangle-attention kernel library (>320k monthly downloads)",
    "SW-04": "Higher-order equivariant message-passing foundation and organic ML interatomic potentials",
    "SW-05": "Neural network interatomic potential supporting neutral and charged organic molecules",
    "SW-06": "Standard PyTorch implementation of ANI small-molecule neural network potentials",
    "SW-07": "Meta universal machine-learning potential ecosystem for molecules and materials",
    "SW-08": "Foundational Python open-source ab initio electronic-structure and quantum-chemistry engine",
    "SW-09": "Official GPU-accelerated density-fitting DFT and nuclear-gradient engine for PySCF",
    "SW-10": "Universal Python interface for atomistic simulations across QM and MLIP backends (>8,000 citations)",
    "SW-11": "Grimme-group extended tight-binding semiempirical quantum-chemistry package",
    "SW-12": "Modular GFN1/GFN2-xTB tight-binding library backend",
    "SW-13": "Shared structure file I/O library across xTB, tblite, and DFT-D4",
    "SW-14": "Reference implementation of atomic-charge-dependent London dispersion corrections (DFT-D4)",
    "SW-15": "Modern Fortran/Python reference library for DFT-D3 dispersion corrections",
    "SW-16": "Autograd-compatible PyTorch implementation of DFT-D2/D3 dispersion corrections",
    "SW-17": "Standard translation-rotation internal-coordinate geometry optimizer (MolSSI / PySCF / OpenFF)",
    "SW-18": "Wavefront-propagation dihedral torsion scanner for OpenFF force-field parameterization",
    "SW-19": "MolSSI physical constants, QCSchema data models, and molecular alignment foundation",
    "SW-20": "MolSSI unified execution harness across quantum-chemistry and force-field packages",
    "SW-21": "Package-independent quantum-chemistry output parser and wavefunction converter",
    "SW-22": "Open Force Field graph neural network partial-charge assignment toolkit",
    "SW-23": "Landmark all-atom biomolecular complex co-folding model",
    "SW-24": "MIT-licensed all-atom co-folding and joint binding-affinity prediction model",
    "SW-25": "MIT-licensed all-atom generative protein and peptide binder design suite",
    "SW-26": "Multi-modal all-atom biomolecular co-folding model supporting single-sequence and restraint modes",
    "SW-27": "Open-source all-atom biomolecular complex structure prediction framework",
    "SW-28": "OpenFold Consortium trainable open-source all-atom biomolecular structure predictor",
    "SW-29": "High-throughput monomer and multimer protein structure prediction pipeline (>7,000 citations)",
    "SW-30": "RosettaCommons Foundry all-atom biomolecular co-folding engine",
    "SW-31": "RosettaCommons all-atom generative de novo protein and enzyme binder design engine",
    "SW-32": "Unified all-atom structure parsing, cleaning, and featurization backbone for Foundry (RF3 / RFD3)",
    "SW-33": "Standard deep-learning protein backbone inverse-folding sequence design model",
    "SW-34": "Explicit small-molecule, nucleic-acid, and metal context-conditioned sequence design model",
    "SW-35": "End-to-end automated de novo functional protein binder design and filtering pipeline",
    "SW-36": "Evolutionary-scale protein language models and multi-modal generative structure models",
    "SW-37": "Generative equilibrium protein conformational ensemble sampler",
    "SW-38": "Standard antibody and TCR variable-domain numbering tool (IMGT / Kabat / Chothia)",
    "SW-39": "Python antibody numbering and CDR regional segmentation API powering BioPhi",
    "SW-40": "Universal monomeric and oligomeric 3D macromolecular structural alignment reference",
    "SW-41": "Voronoi-tessellation binding-pocket detection and druggability scoring standard",
    "SW-42": "Community standard for protein-protein, nucleic-acid, and ligand interface quality (DockQ)",
    "SW-43": "Predicted-aligned-error (PAE) high-specificity interface scoring utility",
    "SW-44": "Most widely cited open-source small-molecule docking engine (>25,000 citations)",
    "SW-45": "Vina fork supporting custom empirical scoring terms and fast local minimization",
    "SW-46": "GPU-accelerated molecular docking engine for ultralarge virtual screening",
    "SW-47": "3D convolutional neural network molecular docking and rescoring suite",
    "SW-48": "Official AutoDock ligand and flexible-macrocycle topology preparation/restoration toolkit",
    "SW-49": "AutoDock-ecosystem ligand protonation, tautomer, and 3D conformer preparation package",
    "SW-50": "High-throughput physiological-pH small-molecule ionization enumeration standard",
    "SW-51": "MolProbity macromolecular and ligand hydrogen placement and flip optimization tool",
    "SW-52": "Universal chemical file format interconversion and protonation toolbox (>100 formats)",
    "SW-53": "Core open-source cheminformatics and molecular ML substrate (>6M monthly downloads)",
    "SW-54": "Official ChEMBL salt-stripping and chemical structure standardization pipeline",
    "SW-55": "High-level Pythonic RDKit curation wrapper widely used in molecular ML",
    "SW-56": "Unified molecular fingerprinting and pretrained representation featurization library",
    "SW-57": "Medicinal-chemistry structural alert, PAINS, and druglikeness filtering library",
    "SW-58": "Directed message-passing neural network framework for molecular and ADMET property prediction",
    "SW-59": "Open-source molecular machine-learning and MoleculeNet data-splitting platform",
    "SW-60": "Community physical and chemical validity referee for AI-docked and co-folded ligand poses",
    "SW-61": "3D structure-based generative pose strain, clash, and interaction evaluator",
    "SW-62": "Graph-isomorphism symmetry-corrected ligand RMSD library powering PoseBusters",
    "SW-63": "RDKit-based 3D protein-ligand and trajectory interaction fingerprint library",
    "SW-64": "Automated non-covalent protein-ligand interaction profiler",
    "SW-65": "Open Drug Discovery Toolkit for docking rescoring descriptors and interaction fingerprints",
    "SW-66": "High-performance explicit-solvent biomolecular MD engine",
    "SW-67": "GPU-accelerated MD engine supporting mixed precision and hybrid ML potentials",
    "SW-68": "Cross-engine enhanced-sampling and free-energy collective-variable library",
    "SW-69": "Standard GAFF/GAFF2 small-molecule typing, topology building, trajectory analysis, and MM/PBSA suite",
    "SW-70": "End-state MM/PB(GB)SA binding free-energy and alanine-scanning package for GROMACS",
    "SW-71": "Direct-chemical-perception small-molecule force-field toolkit and lossless cross-engine topology exporter",
    "SW-72": "Official OpenMM small-molecule force-field template generator (GAFF / Espaloma / OpenFF)",
    "SW-73": "Widely used AMBER-to-GROMACS/CHARMM small-molecule topology converter",
    "SW-74": "Cross-engine AMBER / GROMACS / CHARMM / OpenMM parameter and topology conversion library",
    "SW-75": "Standard OpenMM receptor missing-residue/heavy-atom repair and point-mutation preparation tool",
    "SW-76": "Biomolecular empirical pKa prediction, protonation assignment, and PQR electrostatics suite",
    "SW-77": "Initial simulation-box packing builder and command-line PDB manipulation utilities",
    "SW-78": "C solvent-accessible surface area library and modern crystallographic mmCIF/PDB toolkit",
    "SW-79": "Foundational Python MD trajectory and periodic-box geometric analysis libraries",
    "SW-80": "Core Python structural biology parsing, bonding, and normal-mode dynamics libraries",
    "SW-81": "15-pharma-validated open-source alchemical relative binding free energy platform and benchmark suite",
    "SW-82": "Multistate Bennett acceptance ratio (MBAR) and thermodynamic integration post-processing libraries",
    "SW-83": "Public experimental virtual-screening, 4D cyclic-peptide permeability, and ADMET benchmarks",
    "SW-84": "Widely adopted 3D biomolecular visualization, ligand editing, and structure export suite (>100,000 citations)",
    "SW-85": "3Di structural-alphabet high-throughput monomer and multimer protein structure search engine",
    "SW-86": "Ultrasensitive sequence search, clustering, and co-folding MSA/A3M generation suite",
    "SW-87": "Gold-standard protein secondary-structure hydrogen-bond and backbone geometry annotator (>30,000 citations)",
    "SW-88": "Flagship open-source classical, multi-timestep, and MLIP host MD engine (>45,000 citations)",
    "SW-89": "Official OpenFE maximum-likelihood network free-energy estimator and statistical comparison package",
    "SW-90": "Markov state modeling, TICA/VAMP, and transition-path kinetics library",
    "SW-91": "Official OpenMM bridge coupling machine-learning interatomic potentials with classical MM force fields",
    "SW-92": "Core O(3)/SO(3) equivariant tensor-product and spherical-harmonics neural network library",
    "SW-93": "E(3)-equivariant message-passing interatomic potential framework and ASE inference engine",
    "SW-94": "Equivariant Transformer interatomic potential framework with physical priors",
    "SW-95": "Scalable equivariant universal machine-learning interatomic potential package",
    "SW-96": "Graph-neural universal atomistic foundation potential suite and ASE calculator",
    "SW-97": "High-throughput molecular fingerprinting, scaffold/MaxMin splitting, and applicability-domain toolkit",
    "SW-98": "100%-robust molecular string representation encoder/decoder for generative chemistry",
    "SW-99": "Foundational graph neural network and molecular-graph construction library (>24,000 GitHub stars)",
    "SW-100": "Multi-backend deep potential MD and active-learning uncertainty platform",
    "SW-101": "NVIDIA open-source biomolecular foundation-model preprocessing, training, and inference framework",
    "SW-102": "Microsoft Research universal atomistic machine-learning interatomic potential",
    "SW-103": "Leakage-aware protein-ligand dataset splitting and co-folding evaluation infrastructure",
    "SW-104": "Multi-pharma open ADMET modeling, scaffold splitting, cross-validation, and calibration platform",
    "SW-105": "Baker-lab open-source de novo antibody and nanobody structure design pipeline",
    "SW-106": "OPIG fast antibody, nanobody, and TCR structure predictor (ABodyBuilder2)",
    "SW-107": "Merck open-source antibody humanization and humanness evaluation platform (Sapiens / OASis)",
    "SW-108": "ByteDance Seed open-source all-atom de novo protein binder design framework",
    "SW-109": "Apple ML Research lightweight flow-matching protein and complex folding framework",
    "SW-110": "Apache-2.0 open-source all-atom biomolecular co-folding framework",
    "SW-111": "AstraZeneca industrial generative chemistry platform for de novo, scaffold-decoration (LibInvent), linker (LinkInvent) and Mol2Mol optimization",
    "SW-112": "AstraZeneca open-source tree-search (MCTS / Retro*) computer-aided retrosynthesis planning engine",
    "SW-113": "Open-source C++/Python ab initio electronic-structure quantum-chemistry suite (HF/DFT/MP2/SAPT/DDX/QM-MM)",
    "SW-114": "Differentiable array transformation and XLA JIT compiler substrate powering AlphaFold 3, ColabFold and JAX-MD",
    "SW-115": "Open-source all-atom biomolecular co-folding and antibody-antigen structure prediction framework with TFG steering",
    "SW-116": "Microsoft Research all-atom generative biomolecular conformational ensemble and ligand-complex sampler",
}

CORE_EN = {
    "CS-P1-01": {
        "tool": "OpenBabel -> GNINA",
        "tested_version": "3.1.0-3.2.1 / 1.3.3",
        "stage": "Virtual screening & 3D CNN rescoring",
        "trigger": "Default community pipeline (92.9% public exposure)",
        "location": "PDBQT -> OpenBabel SDF V2000 atom cols 48-51 -> GNINA --score_only",
        "mechanism": "OpenBabel writes non-standard valence-override integers into SDF V2000 atom columns 48-51, causing downstream GNINA to alter N/O protonation and H-bond donor/acceptor states.",
        "impact": "Across 8 LIT-PCBA wet-lab targets (n=6,194): TP53 top-100 true actives drop from 8 to 4; 44.2% of ligands across 5 expansion targets suffer >0.05 CNNscore shifts (top-50 Jaccard down to 0.45); zeroing cols 48-51 alone eliminates 77.5%-100% of outliers and recovers 12/12 ESR1_ant actives.",
        "upstream": "Unfixed in OpenBabel 3.2.1",
        "guard": "Restore bond orders from original template via Meeko (25/25 lossless) or strip SDF V2000 columns 48-51 via sanitize_v2000_valence.",
    },
    "CS-P1-02": {
        "tool": "AutoDock Vina / Uni-Dock (.pdbqt macrocycle handoff)",
        "tested_version": "1.2.7 / 1.2.0",
        "stage": "Flexible macrocycle molecular docking",
        "trigger": "Lossy .pdbqt ring-opening without template closure check",
        "location": "PDBQT CG0/G0 flexible ring-break pseudoatom export -> untemplated downstream reader",
        "mechanism": "After .pdbqt macrocycle ring-breaking, absence of template ring-closure bond verification promotes unphysical open-chain artifacts to #1.",
        "impact": "In PDB 3HTB, clinical antitubercular rifampicin's 25-membered macrocycle opens across C30...C58 to 18.94 A as an open chain yet ranks #1; 6/6 macrocycles remain unclosed (>2.15 A) in Uni-Dock 1.2.0.",
        "upstream": "Uni-Dock 1.2.0 fixed -100 penalty score, but open-ring output remains unflagged",
        "guard": "Enforce heavy-atom graph isomorphism against input SMILES and ring-closure bond distance <= 1.85 A.",
    },
    "CS-P1-03": {
        "tool": "CONECT-less .pdb -> RDKit / ProLIF / MDAnalysis",
        "tested_version": "2026.09.3 / 2.2.3 / 2.11.0",
        "stage": "Protein-ligand interaction fingerprinting",
        "trigger": "Default heavy-atom PDB handoff",
        "location": "Docked ligand .pdb lacking explicit CONECT/bond-order records -> distance-based bond perception",
        "mechanism": "Legacy .pdb omits bond orders and formal charges; 3D distance-based hybridization guessing corrupts H-bond donors and stereogenic double bonds.",
        "impact": "18/50 drugs suffer altered chemical identity; 0/25 held-out blind ligands retain bond orders; ProLIF HBDonor recall drops to 0% across 11/11 donor complexes.",
        "upstream": "Inherent legacy format limitation across tools",
        "guard": "Disallow bondless .pdb ligand handoffs; pass ligands via SDF V3000 or apply charge-matched template bond-order assignment before IFP calculation.",
    },
    "CS-P1-04": {
        "tool": "ParmEd (AMBER ff19SB -> GROMACS .top)",
        "tested_version": "4.3.1",
        "stage": "Cross-engine force-field topology porting",
        "trigger": "Default save('topol.top') conversion",
        "location": "ParmEd GROMACS topology writer generic C-N-XC-C-N CMAP key merging (cf. Miletic et al. JCTC 2026)",
        "mechanism": "Collapses 13-14 amino-acid-specific backbone dihedral CMAP coupling tables in AMBER ff19SB into a single table.",
        "impact": "258/280 (92.1%) CMAP terms corrupted (+16.14 kcal/mol single-point error); in 10.0 ns explicit-water MD of ubiquitin (1UBQ), 12/74 residues shift mean psi >10 deg and beta-hairpin turn Gly10 flips by 119.4 deg.",
        "upstream": "Unfixed in ParmEd 4.3.1 default writer",
        "guard": "Run audit_gromacs_topology_cmap to detect and restore residue-specific CMAP tables or use native GROMACS amber19sb.ff.",
    },
    "CS-P1-05": {
        "tool": "FairChem UMA / MACE-OMOL-0 / AIMNet2 (ASE interface)",
        "tested_version": "UMA 1.x / OMOL 0.3.18 / AIMNet2 0.2.6",
        "stage": "Physiological-pH quantum & MLIP energetics",
        "trigger": "Default ASE Atoms calculator call (64.4% public exposure)",
        "location": "ASE Atoms.get_initial_charges() -> FAIRChemCalculator / MACECalculator info dict",
        "mechanism": "Calculators ignore formal charges stored on ASE Atoms unless non-standard info['charge']/['spin'] keys are populated, defaulting silently to Q=0 singlet.",
        "impact": "33/50 (66.0%) physiological pH 7.4 ionized FDA drugs are reset to Q=0, forcing 24/50 (48.0%) into unphysical odd-electron closed-shell singlets and inverting conformer rankings.",
        "upstream": "Current releases still ignore Atoms.get_initial_charges() by default",
        "guard": "Enforce explicit net-charge propagation and electron-count/spin-multiplicity parity checks (audit_charge_spin_parity) at calculator entry.",
    },
    "CS-P1-06": {
        "tool": "Chemprop",
        "tested_version": "2.3.1",
        "stage": "GNN ADMET property prediction",
        "trigger": "Default atom featurization on non-canonical equivalent SMILES",
        "location": "Chemprop v2 atom featurizer directly one-hot encoding local lexical RDKit ChiralType (CW/CCW)",
        "mechanism": "Local CW/CCW parity depends on SMILES atom-writing order rather than absolute 3D CIP R/S configuration, altering input tensors across equivalent SMILES.",
        "impact": "Across 50 chiral drugs x 5 equivalent SMILES (n=250), 132/250 (52.8%) change feature tensors; 25-drug MolLogP top-10 agreement drops to 16%; 11/20 atropisomer pairs collapse to identical features.",
        "upstream": "Unfixed in Chemprop 2.3.1",
        "guard": "Canonicalize isomeric SMILES via RDKit and inject absolute CIP R/S stereochemical descriptors prior to training and inference.",
    },
    "CS-P1-07": {
        "tool": "RFdiffusion3 (AtomWorks PDB vs mmCIF)",
        "tested_version": "0.1.0",
        "stage": "Hotspot-anchored de novo binder design",
        "trigger": "Identical contig string supplied with PDB versus mmCIF receptor file",
        "location": "PDB auth_seq_id versus mmCIF label_seq_id residue-index parsing divergence",
        "mechanism": "Passing .pdb slices target residues by author numbering whereas .cif slices by 1-based sequential label_seq_id without offset warning.",
        "impact": "Selects physically different target segments on 10/10 gapped or insertion-coded crystals, shifting hotspot centroids by up to 17.57 A.",
        "upstream": "Unfixed in RFdiffusion3 0.1.0",
        "guard": "Run audit_cif_vs_pdb_residue_indexing to map auth_seq_id explicitly with sequence-alignment verification.",
    },
    "CS-P1-08": {
        "tool": "LigandMPNN / BindCraft",
        "tested_version": "2025-2026 main branch",
        "stage": "Ligand-context inverse folding & binder filtering",
        "trigger": "PDB missing cols 77-78 element symbols or multi-chain target default chain grouping",
        "location": "LigandMPNN PDB element-column filter; BindCraft A_B vs AB_C contact tally",
        "mechanism": "Missing PDB element columns silently delete all ligand atoms so sequence design runs on an empty pocket; multi-chain target intra-target contacts are miscounted as binder contacts.",
        "impact": "LigandMPNN erases 10/10 -> 0/10 ligand atoms (pocket neighbors drop 52 -> 31); BindCraft counts 766 intra-target contacts while true binder interface contacts equal 0.",
        "upstream": "Unfixed in upstream default scripts",
        "guard": "Assert non-zero parsed ligand atom count (MetadataGuard) and explicitly partition target versus binder chain sets.",
    },
    "CS-P1-09": {
        "tool": "Boltz-2 / Chai-1 / Protenix (mmCIF covalent & 4-char atom export)",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0",
        "stage": "Covalent complex export & downstream handoff",
        "trigger": "Covalent ligand co-folding exported as mmCIF or converted to fixed-width PDB",
        "location": "_struct_conn cross-entity covalent serialization; Chai-1 4+ char ligand atom-name column shift in PDB",
        "mechanism": "Boltz-2 and Chai-1 apply covalent guidance internally but omit _struct_conn covalent bond records in exported mmCIF; Chai-1 4+ char atom names shift fixed-width PDB element columns.",
        "impact": "0/30 explicit cross-entity covalent records written by Boltz-2/Chai-1; Protenix ignores foreign bondedAtomPairs syntax; 30/30 Chai-1 fixed-width PDB exports suffer column shifts (recoverable from native mmCIF).",
        "upstream": "Dialect incompatibilities persist across packages",
        "guard": "Parse native mmCIF directly and run audit_covalent_cif_export to populate standard _struct_conn records.",
    },
    "CS-P1-10": {
        "tool": "OpenBabel (+0/-0 SMILES) & OpenFF NAGL / Dimorphite-DL",
        "tested_version": "OB 3.1.0-3.2.1 / NAGL 0.6.1.post3",
        "stage": "Protonation & partial-charge assignment",
        "trigger": "SMILES containing explicit [+0]/[-0] tags or cross-tool pH 7.4 handoff",
        "location": "OpenBabel SMILES [+0]/[-0] formal-charge parser; cross-tool pH 7.4 microstate handoff",
        "mechanism": "OpenBabel shifts valid [+0]/[-0] SMILES atoms by +/-1 e formal charge; divergent pH 7.4 protonation defaults assign conflicting net charges across stages.",
        "impact": "Explicit [+0]/[-0] shifts net charge by +/-1 e; divergent pH 7.4 microstates across 50-drug panel alter downstream electrostatic rankings.",
        "upstream": "Unfixed in OpenBabel 3.2.1",
        "guard": "Enforce a single canonical microstate manifest and lock total formal-charge invariants across stage handoffs.",
    },
    "CS-P2-01": {
        "tool": "Boltz-2 (structure generation vs affinity resampling)",
        "tested_version": "2.2.1",
        "stage": "All-atom co-folding & joint binding-affinity prediction",
        "trigger": "Joint affinity prediction with --use_potentials enabled (89.7% public unguided exposure)",
        "location": "Stage-1 diffusion structure generation (potentials ON) -> Stage-2 internal affinity coordinate resampling (potentials hard-coded OFF)",
        "mechanism": "Stage 1 outputs a stereochemically valid 3D structure under potential guidance, but Stage 2 internally resamples coordinates with guidance disabled, scoring mirror-flipped distomers.",
        "impact": "Across 12 experimental enantiomer pairs (n=120) and 6 covalent drugs (n=30): Stage 1 has 0/120 and 0/30 flips, whereas Stage 2 flips 72/120 (60.0%) enantiomers and 13/30 covalent drugs back to mirror isomers; default same-endpoint eutomer concordance is 50.0% (6/12, pIC50) and 41.7% (5/12, probability), lifted by locking Stage-1 poses to 75.0% (9/12, pIC50) and 66.7% (8/12, probability).",
        "upstream": "Unfixed in Boltz-2 2.2.1",
        "guard": "Run audit_stage1_stage2_consistency and lock verified Stage-1 3D ligand coordinates directly into affinity scoring.",
    },
    "CS-P2-02": {
        "tool": "Boltz-2 affinity head & PoseBusters dock (metallo/heme enzymes)",
        "tested_version": "Boltz-2 2.2.1 / PoseBusters 0.7.0-0.7.1",
        "stage": "Metalloenzyme & heme-target affinity scoring",
        "trigger": "Scoring catalytic metal/heme targets or omitting cofactor from receptor input",
        "location": "Boltz-2 affinity pair-attention mask (zeroing direct non-protein cofactor-ligand pairs) + cofactor-omitted clash QC",
        "mechanism": "The affinity module zeroes all direct cofactor-ligand pair weights; when heme is omitted from input, ligands collapse into the empty porphyrin cavity without protein clashes and receive inflated scores.",
        "impact": "Translating catalytic cofactors by 20 A across 11/11 metallo/heme complexes leaves 22/22 affinity heads bit-identical; in CYP3A4 (PDB 3NXU, ritonavir), omitting heme increases ligand RMSD from 2.24 A to 6.56 A (delta +4.33 A), passing PoseBusters dock (5/5) with 2.97x inflated predicted affinity.",
        "upstream": "Unfixed in Boltz-2 2.2.1",
        "guard": "Run pre-flight cofactor occupancy and non-zero pair-mask verification (audit_cofactor_and_affinity_mask; 3.8 us).",
    },
    "CS-P2-03": {
        "tool": "PoseBusters & AlphaFold 3 stereochemical evaluator",
        "tested_version": "PoseBusters 0.7.0 & 0.7.1 (2026-12-28) / AF3 chirality.py",
        "stage": "Prospective virtual screening & co-folding geometry QC",
        "trigger": "Reference-free prospective modes (--mol / dock; 43.9% public unguarded exposure)",
        "location": "PoseBusters mol/dock invoked without input-SMILES chirality cross-check; AF3 chirality.py hard-coded to C/S centers only",
        "mechanism": "Reference-based redock catches 100% of chirality flips, whereas reference-free --mol receives no target SMILES and validates local geometry only; AF3 chirality.py omits phosphorus stereocenters.",
        "impact": "PoseBusters 0.7.1 catches 21/21 inverted chiral ligands in redock mode but passes 21/21 (100%) in reference-free --mol mode; AF3 misses 5/5 chiral-phosphorus antiviral prodrugs (sofosbuvir, remdesivir) and 2/2 E/Z alkene inversions.",
        "upstream": "Scope boundary persists in PoseBusters 0.7.1 and AF3 evaluator",
        "guard": "Chain prospective reference-free geometry QC with input-SMILES signed tetrahedral volume (including chiral P) and E/Z double-bond parity checks.",
    },
    "CS-P2-04": {
        "tool": "Boltz-2 / Chai-1 / Protenix & ipSAE",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0 / ipSAE v4",
        "stage": "Antibody-antigen & de novo binder specificity triage",
        "trigger": "Filtering specificity via global ipTM >= 0.70 or running raw ipSAE on modified residues",
        "location": "Global interface ipTM self-consistency bias; raw ipSAE multi-atom modified-residue token compression shifting PAE rows by 160",
        "mechanism": "Global ipTM rewards internal geometric self-consistency on non-cognate interfaces; raw ipSAE misaligns PAE matrices when multi-atom modified residues are present.",
        "impact": "12/20 (60.0%) cross-paired non-cognate antibody-antigen decoys pass ipTM >= 0.70; raw ipSAE corrupts 23,387/23,736 PAE cells on modified structures; token-aligned and chain-order-corrected ipSAE >= 0.60 reduces decoy false passes 12-fold to 5.0% (1/20).",
        "upstream": "ipTM misuse remains widespread; ipSAE alignment patch pending upstream merge",
        "guard": "Use token-aligned, chain-order-invariant local contact scoring (ipSAE >= 0.60) calibrated against non-cognate decoy controls.",
    },
    "CS-P2-05": {
        "tool": "Boltz-2 / Chai-1 / Protenix (clinical kinase resistance mutants)",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0",
        "stage": "Next-generation inhibitor selection against resistance mutants",
        "trigger": "Ranking wild-type versus resistance-mutant drug potency directly from co-folding confidence or empirical affinity heads",
        "location": "Empirical affinity heads lacking covalent bond-formation free energy and solvent-reorganization thermodynamics",
        "mechanism": "Co-folding accommodates mutated side chains cleanly (pLDDT > 98, zero hard clashes) without memorizing wild-type coordinates, but empirical affinity heads miss covalent inactivation and resistance free-energy cliffs.",
        "impact": "Across 8 clinical kinase resistance pairs (0/120 hard clashes <2.2 A): on BTK C481S, resistant first-generation ibrutinib is ranked ~10x ahead of active pirtobrutinib (delta_pIC50 = -1.00 vs 20.9x experimental potency advantage for pirtobrutinib); KRAS Y96D order inverts; MET D1228V misses >2,500x fold-resistance cliff.",
        "upstream": "Inherent thermodynamic limitation of current co-folding scoring heads",
        "guard": "Do not sign off resistance-mutant potency rankings from co-folding scores alone; escalate clash-free poses to explicit-water RBFE or QM/MM covalent reaction profiling.",
    },
    "CS-P2-06": {
        "tool": "OpenFE / Lomap 2D atom mapping & direct protocol invocation",
        "tested_version": "OpenFE 1.13.2",
        "stage": "Alchemical relative binding free energy (RBFE) setup",
        "trigger": "Direct protocol execution bypassing high-level RBFE planner, or 2D mapping across near-planar stereocenters",
        "location": "Uncompensated net-charge change in direct protocol layer; p38/TNKS2 2D atom-mapper stereocenter inversion at lambda=0",
        "mechanism": "High-level RBFE planner neutralizes 10/10 charge-changing edges automatically, whereas direct protocol calls leave uncompensated net-charge endpoints; 2D Lomap mapping flips p38 state-A R->S chirality.",
        "impact": "10/10 direct charge-changing calls retain +/-1 e uncompensated charge shifts; 2D Lomap inverts p38 stereocenter across 60/60 frames (3D Kartograf preserves R).",
        "upstream": "Planner-versus-protocol contract gap persists in OpenFE 1.13.2",
        "guard": "Generate alchemical networks through the electroneutral planner and verify 3D absolute stereochemistry at both lambda=0 and lambda=1 endpoints.",
    },
    "CS-P3-01": {
        "tool": "Uni-Dock",
        "tested_version": "1.2.0",
        "stage": "Ultralarge GPU virtual screening",
        "trigger": "Default multithreaded ligand parsing (OMP_NUM_THREADS=6; 100.0% public exposure)",
        "location": "OpenMP concurrent ligand ingestion with commented-out queue sort, racing for GPU PRNG seed slots",
        "mechanism": "CPU thread-scheduling jitter alters ligand arrival order and per-molecule GPU search seeds, shuffling docked poses and top hit lists across identical reruns.",
        "impact": "Only 5.0% (361/7,168) of poses reproduce exactly on 3HTB (49.3% shift >2 A); across all 8 LIT-PCBA wet-lab targets, identical-command top-25 Jaccard drops to 0.39-0.74 (W8 t6_b64 5-run pairwise median 0.39-0.67; W18 4-run pairwise mean 0.51-0.74; MTORC1 top-25 true actives swing 1-4 across batch-64 reruns and 0-3 under batch-256; MAPK1 EF1% drops from 1.48 to 0).",
        "upstream": "Unfixed in Uni-Dock 1.2.0 default configuration",
        "guard": "Lock OMP_NUM_THREADS=1 with SHA-256-sorted manifests and fixed batch=64 to restore 100% bit-exact reproducibility across 8/8 LIT-PCBA targets; pairing with single-GPU 4x NVIDIA MPS on the independent PDB 3HTB batch-64 benchmark (CERT-UNIDOCK-OMP1-4XMPS) runs 2.66x faster and saves 57.6% GPU energy.",
    },
    "CS-P3-02": {
        "tool": "Boltz-2 / RoseTTAFold-3 / Protenix / BoltzGen",
        "tested_version": "Boltz-2 2.2.1 / RF3 1.0.0 / Protenix 2.0.0 / BoltzGen 0.3.2",
        "stage": "Batched 3D co-folding & generative binder design",
        "trigger": "Directory/manifest multi-ligand batching or default non-deterministic inference",
        "location": "Shared sequential global PRNG stream across batched inputs; BoltzGen CIF/CSV index & B-factor misalignment",
        "mechanism": "Under a fixed --seed, a ligand's predicted 3D binding mode depends on its ordinal slot within the input directory; BoltzGen summary CSV rows misalign against exported CIFs.",
        "impact": "In a 6-drug Boltz-2 batch, slot-1 remdesivir shifts 0.00 A whereas moving sofosbuvir to slot 3 jumps its pose by 10.39 A (centroid shift 9.18 A); reversing RF3 input order shifts 29/30 ligands >2 A and flips 5/6 target top-1 leads; BoltzGen misaligns 105/800 summary rows.",
        "upstream": "Default batch runners still advance a shared PRNG stream",
        "guard": "Derive isolated per-input PRNG seeds from canonical molecular graph hashes and verify cryptographic CIF-to-CSV binding.",
    },
    "CS-P3-03": {
        "tool": "AmberTools parmchk2",
        "tested_version": "24.8 & 26.0.0 (latest HEAD)",
        "stage": "Small-molecule force-field parameterization (GAFF2)",
        "trigger": "Passing documented -s gaff2 string flag on CLI (60.0% public exposure)",
        "location": "src/antechamber/parmchk2.c:5522,5742-5755 uninitialized stack buffer lowerstr[5] missing NUL terminator + glibc _dl_runtime_resolve_xsavec xmm4 residue",
        "mechanism": "Across 4 Linux x86_64 16-byte stack-ASLR alignment classes modulo 64, 1/4 hit addr%64==0x20 where dynamic-linker residue 'early_init' concatenates 'gaff2' into 'gaff2_init', failing string match and falling back silently to first-generation GAFF1.",
        "impact": "Across 2,368 runs on 74 distinguishable FDA drugs: 582/2,368 (24.58%, matching theoretical 1/4 = 25.00%) fall back silently to GAFF1; 55/74 shift single-point energy >1 kcal/mol (sirolimus -50.14 kcal/mol) and 69/1,200 conformer pairs invert rank (passing -p also locks empirical angle extrapolation to GAFF1; see NC-09).",
        "upstream": "Unfixed in AmberTools 24.8, 26.0.0, and AmberClassic HEAD",
        "guard": "Pass numeric flag parmchk2 -s 2 without -p (640/640 runs 100% deterministic; enforced by audit_parmchk2_cli_flags).",
    },
    "CS-P3-04": {
        "tool": "GROMACS (built-in HMR + gen-vel & automatic -tunepme)",
        "tested_version": "2026.4",
        "stage": "Explicit-water MD initialization & multi-replica GPU execution",
        "trigger": "Enabling mass-repartition-factor=3 with gen-vel=yes in .mdp; or concurrent GPU runs without -notunepme (95.0% exposure)",
        "location": "grompp samples 300 K Maxwell velocities using light H masses before multiplying H masses by 3; concurrent load perturbs dynamic PME grid tuning",
        "mechanism": "Inverted velocity-sampling versus mass-repartitioning order injects an instantaneous ~618 K kinetic-energy spike at step 0 (masked within 2 ps by thermostatting); concurrent -tunepme splits identical replicas across 4 distinct PME grids.",
        "impact": "12/12 built-in HMR trajectories start at 615-628 K; in 154,599-atom explicit-water PKM2 MD (verified under dimer-whole pbc nojump), active p027 peak RMSD rises to 5.79 vs 4.63 A and orthosteric active p043 terminal native-contact retention drops from 74.4% to 64.7%.",
        "upstream": "Unfixed in GROMACS 2026.4",
        "guard": "Enforce audit_gromacs_mdp_hmr: perform topology HMR offline before generating 300 K velocities and lock -notunepme under 4x MPS (1.68x faster).",
    },
    "CS-P3-05": {
        "tool": "AIMNet2ASE & GPU4PySCF & NVIDIA cuEquivariance",
        "tested_version": "AIMNet2 0.2.6 / GPU4PySCF 1.9.4 / cuEq 0.14.1",
        "stage": "High-throughput MLIPs, GPU DFT nuclear gradients & equivariant backprop",
        "trigger": "Reusing calculator instances across molecules, non-blocking CUDA stream post-SCF gradients, or sequence length crossing L=100->101",
        "location": "AIMNet2ASE cached charge tensor; GPU4PySCF unsynchronized non-blocking stream host read; cuEq L>100 atomic-reduction backward kernel",
        "mechanism": "Calculator reuse retains the first charged drug's net charge across subsequent neutral drugs; non-blocking GPU4PySCF reads host gradient memory before CUDA kernels finish; padding 1 mask token dispatches a nondeterministic cuEq backward kernel.",
        "impact": "AIMNet2 reuse contaminates 38/38 (100%) subsequent drugs; non-blocking GPU4PySCF gradients diverge by 1.76e3 to 1.06e8 Eh/Bohr across T4/A100/L4/Blackwell (4/4 exit 0 on A100); cuEq L=100->101 drifts dBias on 29-30/30 backward passes.",
        "upstream": "Present in current releases",
        "guard": "Reset or instantiate fresh calculator state per molecule (audit_mlip_calculator_state), enforce default synchronous CUDA streams in GPU4PySCF (0/104 flips), and audit deterministic kernel dispatch across sequence-length thresholds.",
    },
    "CS-P4-01": {
        "tool": "MACE-OFF23 & MACE-OMOL-0 (explicitly solvated FP32 / BF16)",
        "tested_version": "0.3.17 & 0.3.18",
        "stage": "Explicit-water drug MLIP energetics & NVE dynamics",
        "trigger": "Running FP32 or BF16 inference on >100-atom all-electron solvated drug systems",
        "location": "Direct accumulation of ~1.2e7 kcal/mol free-atom reference energies E0 (~960 atoms) with ~1 kcal/mol interaction energies in narrow float mantissas",
        "mechanism": "Ten-million-kcal/mol total baseline energy exhausts the 24-bit FP32 significand, expanding 1 ULP to 1.4413 kcal/mol and quantizing chemical energy changes into discrete steps; BF16 internal message passing breaches tolerance even below N_crit.",
        "impact": "In 300-water drug clusters, 480/480 NVE steps jump across 1.4413 kcal/mol plateaus (cluster MAE 6.23-10.89 kcal/mol, 39/40 >1 kcal/mol); across 480 pre-registered blind points on 6 unseen drugs, the full-forward 0.5 ULP bound has a 36.5% (114/312) false-safe rate due to inner BF16 (vs 0/312 for cast-only rounding); MACE 0.3.18 still breaches by 17.3 kcal/mol at 2,199 atoms on A100.",
        "upstream": "Partially mitigated in MACE 0.3.18 but still breaches on larger clusters; AIMNet2 native FP64 readout unaffected",
        "guard": "Enforce >= FP32 internal layers paired with split FP64 accumulation of un-narrowed E0 weights: 0 breaches across 47-2,199 atoms on 4 GPU generations while running 5.90x-23.62x faster than full FP64.",
    },
    "CS-P4-02": {
        "tool": "PyTorch Inductor / Triton single-slot graph scatter reduction",
        "tested_version": "PyTorch 2.11.0 / Triton 3.6.0 (patched in 2.14.1 / 3.8.0)",
        "stage": "Compiled molecular-graph neural network energy reductions",
        "trigger": "torch.compile lowering variable-size single-output-slot scatter_add_ / index_add_ / scatter_reduce_",
        "location": "Triton tiled (XBLOCK=128 or 256) single-slot reduction kernel omitting trailing boundary xmask (cf. AlignGuard & pytorch#178871)",
        "mechanism": "Unmasked out-of-bounds thread-block tail slots are summed into total molecular energy so separated host-guest energies fail to cancel monomer sums; because tail garbage has zero derivative w.r.t. coordinates, autograd force error is identically 0.0.",
        "impact": "Corrupts 8-13/20 host-guest binding energies with 0.0 maximum nuclear force error; architecture-specific autotuned block widths across T4/Blackwell, L4, and A100 corrupt different molecule subsets.",
        "upstream": "Fixed in PyTorch 2.14.1; pinned 2.8-2.11 production containers remain vulnerable",
        "guard": "Upgrade to PyTorch >= 2.14.1 or apply dual-slot padding guard (guarded_single_graph_scatter_sum; 60/60 exact cancellation).",
    },
    "CS-P4-03": {
        "tool": "Boltz-2 / BoltzGen / RF3 (multi-chain FP8 / BF16 diffusion)",
        "tested_version": "Boltz-2 2.2.1 / BoltzGen 0.3.2",
        "stage": "Low-precision multi-chain protein & therapeutic antibody-antigen co-folding",
        "trigger": "Enabling FP8 or BF16-medium quantized diffusion acceleration",
        "location": "Quantized denoising trajectory bifurcation + cross-GPU FP8 kernel non-interchangeability + reference-free confidence blind spot",
        "mechanism": "Dataset-wide median DockQ barely shifts, masking complete antibody-antigen interface detachment that still reports high self-confidence (pLDDT > 85); collapsed samples differ between Ada and Blackwell FP8 GPUs.",
        "impact": "Across 15 multi-chain complexes, median |delta DockQ| is 0.012, yet tissue factor-Fab 1AHW top-ranked FP8 pose shifts 41.83 A DockQ LRMSD vs FP32 (0/73 native contacts vs 64/73, pLDDT=85.6; matched sample-1 antigen-aligned Fab C-alpha centroid shift 64.33 A, pLDDT=85.4); Ada L4 vs Blackwell FP8 flips 9-10/15 top-1 poses; across 270 replays, any reference-free rule catching 11/11 collapses incurs >=43.6% (113/259) false alarms.",
        "upstream": "Fundamental low-precision quantization boundary on multi-chain interfaces",
        "guard": "Retain FP32 trunk on critical antibody/PPI epitope campaigns (0/75 cross-GPU top-1 flips) or mandate FP32 anchor spot-checks rather than standalone unanchored FP8 sign-off.",
    },
    "CS-P4-04": {
        "tool": "OpenMM (pure single precision vs default mixed / double)",
        "tested_version": "8.4",
        "stage": "Long-timescale classical MD integration",
        "trigger": "Explicitly selecting pure single precision instead of OpenMM's recommended mixed precision",
        "location": "FP32 coordinate and velocity integration accumulators",
        "mechanism": "Pure FP32 integration incurs two orders of magnitude higher NVE energy drift than mixed precision; GPU FP64 hardware ratios (A100 1:2 vs workstation 1:64) govern double-vs-mixed throughput.",
        "impact": "Ubiquitin NVE drift reaches ~2,131-2,166 kJ/(mol*ns) in pure single across 4 GPUs, whereas OpenMM default mixed cuts drift 126x to 2.66-24.98 kJ/(mol*ns) at 88%-98% speed; A100 pure double reaches 181.6 ns/day (5.5x faster than workstation double).",
        "upstream": "OpenMM already defaults to mixed; guards prevent user overrides to pure single",
        "guard": "Use mixed precision on 1:32/1:64 workstation GPUs and native double or mixed on 1:2 datacenter GPUs (A100).",
    },
    "CS-B0-01": {
        "tool": "OpenFE IndustryBenchmarks2024 (Thrombin receptor structure)",
        "tested_version": "2024-2026 published benchmark archive",
        "stage": "15-pharma consortium RBFE benchmark dataset",
        "trigger": "Using the published pre-prepared thrombin receptor PDB directly",
        "location": "Light-chain N-terminal insertion-code residue order inverted (1C-1B-1A-1 vs crystallographic 2ZFF order)",
        "mechanism": "Inverted residue ordering causes topology builders to connect 5 unphysical 4.99-7.06 A spanning peptide bonds; bulk solvent fluctuations mask total potential energy in 36,554-atom explicit-water MD while tearing disulfide-anchored CYS L1 out of place.",
        "impact": "Affects 11 ligands / 14 RBFE edges (+746,506 kJ/mol initial energy spike); after 500 ps explicit-water MD, total potential energy overlaps corrected topology (-572,939 vs -572,929 kJ/mol) while disulfide-anchored CYS L1 Calpha is displaced by 4.95 A (vs 0.56 A when restored to 2ZFF order).",
        "upstream": "Persists in static published benchmark files",
        "guard": "Scan consecutive receptor peptide C-N bond lengths pre-MD (flagging >2.0 A) and restore PDB 2ZFF residue ordering.",
    },
    "CS-B0-02": {
        "tool": "LIT-PCBA 15-target public virtual-screening benchmark",
        "tested_version": "Full 2,808,770-row public release",
        "stage": "Virtual screening & ML rescoring benchmark evaluation",
        "trigger": "Training or evaluating enrichment directly on raw active/inactive SMILES files",
        "location": "Identical canonical isomeric SMILES present simultaneously in actives.smi and inactives.smi within the same target",
        "mechanism": "Beyond cross-split near-duplicate analogs (SieveStack 2025, MolSCISSOR 2026), identical molecules carry directly contradictory active and inactive labels within the same target.",
        "impact": "92 canonical isomeric SMILES exhibit same-target contradictory active/inactive labels (including 6/13 [46.2%] reported actives in ESR1_ago), directly shifting early-enrichment denominators and EF1% scores.",
        "upstream": "Persists in raw static benchmark files",
        "guard": "Deduplicate by canonical isomeric InChIKey/SMILES per target and quarantine conflicting activity labels before evaluation.",
    },
    "CS-B0-03": {
        "tool": "CycPeptMPDB-4D cyclic-peptide conformational permeability database",
        "tested_version": "5,160 entries / 1,032,000 frames",
        "stage": "Macrocyclic peptide 3D/4D membrane-permeability modeling benchmark",
        "trigger": "Jointly training on CSV HELM/2D labels and paired 3D PDB conformational ensembles",
        "location": "CSV HELM chemical definition (2-naphthylalanine, 2-Nal) mismatched against 3D PDB coordinates (1-naphthylalanine, 1-Nal)",
        "mechanism": "Identical molecular formulas pass mass and atom-count checks, but the 3D aromatic attachment position is a regioisomer of the 2D sequence label (0 stereocenter flips across 7.035M checks).",
        "impact": "100 / 5,160 entries exhibit 2-Nal <-> 1-Nal regioisomer mismatches, alongside 3 hydrogen-count discrepancies, 20 duplicate-SMILES conflicts, and 215 censored -10.0 floor entries.",
        "upstream": "Complements 2026 2D errata; 3D ensembles require graph-isomorphism filtering",
        "guard": "Enforce heavy-atom graph isomorphism between CSV-reconstructed molecules and 3D PDB connectivity graphs upon dataset loading.",
    },
}

MECH_TAG_REPLACEMENTS = {
    "[状态顺序或参数覆盖]": "[State order or parameter overwrite]",
    "[未清空内存或越界访问]": "[Uninitialized memory or out-of-bounds access]",
    "[公式符号或索引偏差]": "[Formula sign, unit, or index defect]",
    "[数值边界或编译内核失真]": "[Numerical singularity or compiled-kernel distortion]",
}

TRIGGER_EN_MAP = {
    "默认/常规调用静默触发 (exit 0)": "Silent under default/standard invocation (exit 0)",
    "已装发行版触发 (上游已修或已登记)": "Triggered in installed release / pinned stack (fixed on HEAD or tracked upstream)",
    "静态源码/极端并发边界": "Extreme concurrency or static boundary condition",
}

CONTROL_TYPE_EN = {
    "底层内核实测清白阴性对照": "Verified clean native-kernel negative control",
    "跨栈正面工程标杆 / 校准基线": "Verified cross-stack positive engineering baseline",
}

STAGE_TOOL_EN = {
    "Boltz-2": "All-atom co-folding & potential guidance",
    "BoltzGen": "Generative de novo protein binder design",
    "Chai-1": "All-atom co-folding & restraint inference",
    "OpenFold3": "All-atom co-folding & template featurization",
    "Protenix": "All-atom co-folding & guidance",
    "RFdiffusion3": "De novo protein binder design & QC",
    "LigandMPNN": "Ligand-context sequence design",
    "IPSAE": "Interface PAE specificity scoring",
    "ipSAE": "Interface PAE specificity scoring",
    "RDKit": "Cheminformatics & 3D conformer embedding",
    "Meeko": "Docking ligand/macrocycle preparation",
    "OpenBabel": "Cross-format chemical file conversion",
    "ProLIF": "3D protein-ligand interaction fingerprinting",
    "OpenFF Toolkit": "Small-molecule typing & parameterization",
    "Chemprop": "GNN ADMET property prediction",
    "AutoDock Vina": "Molecular docking & local optimization",
    "Uni-Dock": "GPU molecular docking & virtual screening",
    "AutoDock Vina & Uni-Dock": "Flexible & macrocycle molecular docking",
    "GNINA": "3D-CNN & covalent molecular docking",
    "Reduce": "Macromolecular & ligand protonation",
    "GROMACS": "Explicit-solvent MD preprocessing & analysis",
    "OpenMM": "GPU MD force fields & integrators",
    "openmmforcefields & AmberTools parmchk2": "Small-molecule GAFF2 parameterization",
    "AmberTools cpptraj": "MD trajectory & periodic-cell analysis",
    "AmberTools respgen": "Quantum RESP charge fitting",
    "AmberTools tleap": "Force-field topology building & MOL2 export",
    "AmberTools antechamber": "Small-molecule charge & atom typing",
    "AmberTools sqm": "Semiempirical QM geometry optimization",
    "AmberTools antechamber & parmcal": "Empirical force-constant extrapolation",
    "ParmEd": "Cross-engine topology & parameter conversion",
    "Packmol": "Solvated simulation-box packing",
    "Kartograf": "3D geometric atom mapping for RBFE",
    "Lomap": "Alchemical RBFE network atom mapping",
    "OpenFE": "Alchemical relative binding free energy",
    "OpenMMTools": "Alchemical hybrid-topology free energy",
    "ASE": "Atomistic simulation I/O & thermochemistry",
    "FairChem": "Periodic graph construction & universal MLIPs",
    "AIMNet2": "Long-range electrostatics & neural potentials",
    "PySCF": "Ab initio electronic-structure & DFT grids",
    "Gemmi": "Crystallographic mmCIF/PDB conversion",
    "MDTraj": "MD trajectory geometry & periodic-box analysis",
    "MDAnalysis": "MD topology & trajectory parsing",
    "MDTraj & MDAnalysis": "Compressed XTC trajectory low-level I/O",
    "MDAnalysis & Biotite": "Triclinic minimum-image distance calculation",
    "PDBFixer": "Receptor structure repair & point mutagenesis",
    "FreeSASA": "Solvent-accessible surface area calculation",
    "BioPython": "Biomolecular structure parsing & SASA",
    "Biotite": "Macromolecular structure parsing & bonding",
    "Biotraj": "Compressed trajectory low-level I/O & seeking",
    "alchemlyb": "Alchemical free-energy estimators & convergence",
    "PoseBusters": "3D ligand physical & chemical validity QC",
    "DockQ v2": "Protein-ligand & multimer interface scoring",
    "pymbar": "Multistate Bennett acceptance ratio (MBAR)",
    "spyrmsd": "Symmetry-corrected ligand RMSD evaluation",
    "PLUMED": "Enhanced-sampling collective variables & bias",
    "xTB": "Semiempirical tight-binding QM & solvation",
    "mctc-lib": "Quantum-chemistry coordinate & file I/O",
    "OpenFF NAGL": "GNN partial-charge assignment",
    "OpenFF Interchange": "Cross-engine topology & virtual-site export",
    "geomeTRIC": "Internal-coordinate geometry optimization",
    "AlphaFold 3": "All-atom co-folding template, MSA & stereo QC",
    "AtomWorks": "All-atom structure parsing & feature pipeline",
    "BindCraft": "Automated de novo protein binder design",
    "PLIP": "Non-covalent protein-ligand interaction profiling",
    "PROPKA": "Empirical protein pKa prediction",
    "PDB2PQR": "Biomolecular protonation & PQR electrostatics",
    "ACPYPE": "AMBER-to-GROMACS topology conversion",
    "PoseCheck": "3D generative pose strain & clash evaluation",
    "ODDT": "Docking rescoring descriptors & interaction IFPs",
    "ProDy": "Protein dynamics alignment & contact networks",
    "ProteinMPNN": "Backbone inverse folding & symmetric design",
    "MolScrub": "Ligand tautomer, protonation & 3D conformer prep",
    "DeepChem": "Molecular featurization, splitting & metrics",
    "Smina": "Empirical docking scoring & minimization",
    "TorchANI": "All-electron neural potentials & charge models",
    "tblite": "Modular GFN tight-binding QM & periodic interface",
    "ANARCI": "Antibody numbering & CDR segmentation",
    "AbNumber": "Antibody numbering & engineering API",
    "BioEmu": "Equilibrium protein ensemble generation",
    "ChEMBL Structure Pipeline": "Chemical standardization & salt stripping",
    "ColabFold": "MSA generation, templates & multimer folding",
    "DFT-D4": "Charge-dependent London dispersion & PBC",
    "Datamol": "Cheminformatics cleaning & conformer clustering",
    "ESM": "Protein language models & 3D evaluation",
    "MACE": "Equivariant ML interatomic potentials & data loading",
    "MMPBSA.py": "MM/PB(GB)SA & 3D-RISM binding free energy",
    "Medchem": "Medicinal-chemistry alerts & druglikeness filters",
    "Molfeat": "Molecular fingerprinting & ML featurization",
    "Polaris": "Public drug-discovery blind benchmarks & metrics",
    "PyTDC": "Therapeutics Data Commons splits & evaluators",
    "QCElemental": "QCSchema constants & molecular alignment",
    "QCEngine": "Unified QM & force-field execution harness",
    "TorsionDrive": "Wavefront dihedral torsion scanning",
    "US-align": "Multimer structural alignment & TM-score",
    "cclib": "Quantum-chemistry logfile & orbital conversion",
    "fpocket": "Binding-pocket detection & druggability scoring",
    "gmx_MMPBSA": "GROMACS MM/PB(GB)SA & QM/MM decomposition",
    "pdb-tools": "PDB/mmCIF editing & format conversion",
    "pdb4amber": "AMBER receptor structure preprocessing",
    "simple-dftd3": "DFT-D3 dispersion & periodic-cell interface",
    "torch-dftd": "Autograd PyTorch DFT-D3/ATM dispersion",
    "PyMOL Open-Source": "3D biomolecular visualization & ligand export",
    "Foldseek": "Monomer & multimer 3D protein structure search",
    "MMseqs2": "Sequence search, clustering & MSA/A3M profiling",
    "DSSP": "Secondary-structure H-bond & backbone annotation",
    "mkdssp": "Secondary-structure H-bond & backbone annotation",
    "RF3": "All-atom co-folding confidence & interface scoring",
    "NVIDIA cuEquivariance": "CUDA equivariant tensor products & rotations",
    "GPU4PySCF": "GPU density-fitting DFT, QM/MM & PBC gradients",
    "Dimorphite-DL": "Physiological-pH small-molecule ionization",
    "openmmforcefields": "OpenMM small-molecule template generator & cache",
    "LAMMPS": "Classical, r-RESPA soft-core & MLIP host MD",
    "cinnabar": "Alchemical network MLE & bootstrap statistics",
    "gufe": "Alchemical network component serialization",
    "deeptime": "Markov state models, TICA/VAMP & kinetics",
    "openmm-ml": "Hybrid ML/MM potential simulation bridge",
    "e3nn": "O(3)/SO(3) equivariant tensor & rotation operators",
    "NequIP": "E(3)-equivariant interatomic potentials & ASE I/O",
    "TorchMD-Net": "Equivariant Transformer potentials & neighbor kernels",
    "SevenNet": "Scalable equivariant foundation MLIPs",
    "Orb-models": "Graph-neural foundation potentials & ASE calculator",
    "scikit-fingerprints": "Molecular fingerprints, scaffold splits & AD",
    "SELFIES": "Robust molecular string encoding & attribution",
    "PyTorch Geometric": "Molecular graph construction & stereo round-trip",
    "DeePMD-kit": "Multi-backend deep potentials & neighbor lists",
    "NVIDIA BioNeMo": "Biomolecular sequence sharding & LLM batching",
    "MatterSim": "Universal atomistic MLIP stress & multiprocessing",
    "PLINDER": "Leakage-aware protein-ligand benchmark splitting",
    "OpenADMET": "Multi-task ADMET scaffold splitting & CV metrics",
    "RFantibody": "De novo antibody design & PDB archival",
    "ImmuneBuilder": "Fast antibody/TCR structure prediction",
    "BioPhi": "Antibody humanization & sequence evaluation",
    "PXDesign": "All-atom binder design PDB/mmCIF conversion",
    "SimpleFold2": "Flow-matching multimer mmCIF serialization",
    "IntelliFold": "All-atom biomolecular co-folding export",
    "REINVENT4": "Generative chemistry LibInvent/LinkInvent attachment & RL scoring",
    "AiZynthFinder": "Computer-aided retrosynthesis stock lookup, MCTS & route scoring",
    "Psi4": "Ab initio quantum-chemistry analytic derivatives & external potentials",
    "JAX / XLA": "Differentiable linear algebra, special functions & XLA compilation",
    "OpenDDE": "All-atom co-folding mmCIF I/O, clash evaluation & TFG dihedral steering",
    "BioEmu-2": "All-atom conformational ensemble rigid alignment & structure/trajectory I/O",
}


def translate_stage(tool: str) -> str:
    if tool in STAGE_TOOL_EN:
        return STAGE_TOOL_EN[tool]
    for k, v in sorted(STAGE_TOOL_EN.items(), key=lambda kv: -len(kv[0])):
        if k.lower() in tool.lower():
            return v
    return "Early-stage computational drug design toolchain"


def translate_upstream(st_zh: str) -> str:
    m = re.match(r"^最新 HEAD 未修复 \((.+)\)$", st_zh)
    if m:
        c = m.group(1).replace("ambertools_26", "AmberTools 26.0").replace("_at26", ", AmberTools 26.0")
        return f"Unfixed on latest HEAD ({c})"
    if st_zh == "最新主分支 HEAD 未修复":
        return "Unfixed on latest upstream HEAD"
    if st_zh == "上游局部补丁未修全 (HEAD 仍复现)":
        return "Partially patched upstream (still reproducible on HEAD)"
    m = re.match(r"^上游最新 HEAD 已修 \((.+)\)$", st_zh)
    if m:
        return f"Fixed on latest upstream HEAD ({m.group(1)})"
    m = re.match(r"^上游已有公开 PR \((#[0-9_a-zA-Z]+)，HEAD 未合入\)$", st_zh)
    if m:
        return f"Tracked in open upstream PR ({m.group(1)}, unmerged on HEAD)"
    m = re.match(r"^上游已有公开 Issue \((.+)\)$", st_zh)
    if m:
        return f"Tracked in open upstream issue ({m.group(1)})"
    return st_zh


def translate_guard(g_zh: str) -> str:
    prefixes = [
        (
            "跨工具交接处核验分子图同构、净电荷与立体/晶胞元数据；规避有损路径 ",
            "Verify molecular graph isomorphism, formal charge, and stereochemical/unit-cell metadata across handoffs; avoid lossy conversion at ",
        ),
        (
            "对生成构象与约束/打分输入执行独立几何与能量一致性复核 ",
            "Enforce independent geometry, physical-context, and energy consistency checks between generated poses and scoring inputs at ",
        ),
        (
            "隔离运行态缓冲/随机源并校验初始化前后状态不变量 ",
            "Isolate runtime caches/PRNG streams, enforce read-only inputs, and verify pre/post-initialization invariants at ",
        ),
        (
            "核验物理单位量纲、晶胞约化与数值截断容差 ",
            "Verify physical units, triclinic cell reduction, and floating-point precision/singularity bounds at ",
        ),
    ]
    for p_zh, p_en in prefixes:
        if g_zh.startswith(p_zh):
            return p_en + g_zh[len(p_zh):]
    return g_zh


def md_esc(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def assert_zero_cjk(label: str, text: str) -> None:
    m = CJK_RE.search(text)
    if m:
        start = max(0, m.start() - 40)
        end = min(len(text), m.end() + 40)
        raise AssertionError(f"CJK / fullwidth character {m.group(0)!r} found in {label}: ...{text[start:end]}...")


def main() -> int:
    ap = argparse.ArgumentParser(description="Compile pure-English Supplementary Information and CSVs.")
    ap.add_argument("--v2", action="store_true", help="Write isolated bioRxiv v2 (116 tools / 647 S1 / 170 S2) outputs without touching biorxiv_v1/")
    args = ap.parse_args()

    db = json.loads(REG_JSON.read_text(encoding="utf-8"))
    s = db["summary"]
    n_sw = s["audited_components_total"]
    n_s1 = s["all_s1_rows_total"]
    n_s2 = s["positive_and_negative_controls_s2_total"]

    if args.v2:
        out_dir = ROOT / "manuscript" / "biorxiv_v2"
        out_md = ROOT / "manuscript" / "SUPPLEMENTARY_INFORMATION_V2_EN.md"
        out_s0 = out_dir / f"Supplementary_Data_0_Software_Inventory_{n_sw}.csv"
        out_s1 = out_dir / f"Supplementary_Data_1_Silent_Failures_{n_s1}.csv"
        out_s2 = out_dir / f"Supplementary_Data_2_Verified_Controls_{n_s2}.csv"
    else:
        out_dir = BIORXIV_DIR
        out_md = OUT_MD
        out_s0, out_s1, out_s2 = OUT_S0, OUT_S1, OUT_S2

    # 1. Translate Software Inventory (110 components)
    sw_rows_en = []
    for sw in db["software_inventory"]:
        sid = sw["software_id"]
        row = {
            "software_id": sid,
            "layer": sw["layer"],
            "layer_en": LAYER_NAMES_EN[sw["layer"]],
            "name": sw["name"],
            "audited_version": sw["audited_version"],
            "selection_basis_en": SW_BASIS_EN[sid].strip(),
            "active_head_defects": sw["active_head_defects"],
            "version_lag_or_open_issues": sw["version_lag_or_open_issues"],
            "verified_controls": sw["verified_controls"],
            "primary_citations": sw["primary_citations"],
        }
        assert_zero_cjk(f"S0:{sid}", json.dumps(row, ensure_ascii=False))
        sw_rows_en.append(row)

    # 2. Translate Records (610 silent failures)
    rec_rows_en = []
    for r in db["records"]:
        oid = r["origin_id"]
        c_code = r["macro_category"]
        m_code = r["pattern_id"]
        if oid in CORE_EN:
            ce = CORE_EN[oid]
            tool = ce["tool"]
            ver = ce["tested_version"]
            stage = ce["stage"]
            trig = ce["trigger"]
            loc = ce["location"]
            mech = ce["mechanism"]
            imp = ce["impact"]
            upst = ce["upstream"]
            grd = ce["guard"]
        else:
            tool = r["tool"]
            ver = r["tested_version"]
            stage = translate_stage(tool)
            trig = TRIGGER_EN_MAP.get(r["trigger_zh"], r["trigger_zh"])
            loc = r["location"]
            mech = r["mechanism_summary"]
            for k_zh, k_en in MECH_TAG_REPLACEMENTS.items():
                mech = mech.replace(k_zh, k_en)
            imp = r["quantitative_impact"]
            upst = translate_upstream(r["upstream_status_zh"])
            grd = translate_guard(r["guard_or_fix"])

        # Normalize typography symbols so zero fullwidth/CJK chars remain
        row = {
            "atlas_id": r["atlas_id"],
            "origin_id": oid,
            "macro_category": c_code,
            "macro_category_en": MACRO_EN[c_code][0],
            "pattern_id": m_code,
            "pattern_name_en": PATTERNS_EN[m_code],
            "status_class": r["category"],
            "severity": r["severity"],
            "tool": tool,
            "tested_version": ver,
            "workflow_stage": stage,
            "trigger_condition": trig,
            "source_location": loc,
            "mechanism_summary": mech,
            "quantitative_impact": imp,
            "upstream_status": upst,
            "guard_or_remediation": grd,
            "software_ids": ";".join(r["software_ids"]),
            "evidence_path": r["evidence_path"],
        }
        assert_zero_cjk(f"S1:{r['atlas_id']}/{oid}", json.dumps(row, ensure_ascii=False))
        rec_rows_en.append(row)

    # 3. Translate Controls (146 positive baselines & negative controls)
    ctl_rows_en = []
    for c in db["controls"]:
        row = {
            "control_id": c["control_id"],
            "origin_id": c["origin_id"],
            "control_type": CONTROL_TYPE_EN[c["control_type_zh"]],
            "tool": c["tool"],
            "tested_version": c["tested_version"],
            "audited_scope": c["audited_scope"],
            "verified_result": c["verified_result"],
            "software_ids": ";".join(c["software_ids"]),
            "evidence_path": c["evidence_path"],
        }
        assert_zero_cjk(f"S2:{c['control_id']}", json.dumps(row, ensure_ascii=False))
        ctl_rows_en.append(row)

    # 4. Write pure-English CSVs
    out_dir.mkdir(parents=True, exist_ok=True)
    for out_csv, rows in [(out_s0, sw_rows_en), (out_s1, rec_rows_en), (out_s2, ctl_rows_en)]:
        with out_csv.open("w", encoding="utf-8", newline="\n") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        assert_zero_cjk(out_csv.name, out_csv.read_text(encoding="utf-8"))

    # 5. Render pure-English Supplementary Information Markdown
    crit_total = sum(bm["critical_total"] for bm in s["by_macro_category"].values())
    pos_cnt = sum(1 for c in ctl_rows_en if c["control_id"].startswith("CTRL-POS-"))
    neg_cnt = len(ctl_rows_en) - pos_cnt

    lines = [
        "# Supplementary Information",
        "",
        "## An atlas of silent failures in modern AI drug design toolchains",
        "",
        "**Authors:** Jianyu Lin, Zhengwang Luo, Binbin Su* (Isoplex Labs; *Corresponding author)",
        "",
        f"**Accompanying machine-readable datasets:** `{out_s0.name}` (Supplementary Table S0), `{out_s1.name}` (Supplementary Table S1), and `{out_s2.name}` (Supplementary Table S2).",
        "",
        "### Methodological notes on component inclusion and root-cause deduplication",
        "",
        f"1. **Pre-hoc component inclusion (`{n_sw}` components):** Evaluated open-source software packages, structural evaluators, and public bioactivity benchmarks were selected pre-hoc across five functional layers of early-stage computational drug design (`L1`-`L5`) based on subfield citation volume, monthly `PyPI`/`Conda` downloads, and adoption in multi-pharmaceutical consortium benchmarks (Supplementary Table S0). All pre-selected components are retained regardless of finding count, alongside `{len(ctl_rows_en)}` verified functional baselines and clean native-kernel negative controls (Supplementary Table S2).",
        "2. **Root-cause deduplication:** Each entry in Supplementary Table S1 corresponds strictly to a single independent source-code defect site or a single cross-tool interface mismatch. Repeated manifestations of the same parser branch or compiled kernel across hundreds of test ligands or hardware targets are merged into `1` record.",
        f"3. **Dual-dimension reporting:** Because legacy file parsers are independently implemented across dozens of packages whereas low-precision or graph-compiler kernels are shared across multiple foundation models, Section 1 reports both **independent root-cause site counts** and **affected-component proportions (out of `{n_sw}`)**. Across `{s['all_s1_rows_total']}` total records, `{s['active_verified_total']}` remain unfixed on latest upstream `HEAD` (across `{s['components_with_active_head_finding']}` components), `{s['secondary_boundary_total']}` represent extreme concurrency or static boundary conditions, and `{s['historical_or_open_issue_controls']}` are segregated into Category 6 (downstream dependency pins, lagging formal releases, or unmerged open upstream issues/PRs).",
        "",
        "---",
        "",
        "## 1. Dual-Dimension Hierarchy Summary (6 Categories x 19 Failure Patterns)",
        "",
        f"| Category & Failure Pattern | Root-Cause Sites | Affected Components (of `{n_sw}`) | Unfixed on Upstream `HEAD` | Severe (`CRITICAL`+) |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]

    for c_code in ("C1", "C2", "C3", "C4", "C5", "C6"):
        bm = s["by_macro_category"][c_code]
        c_title, _ = MACRO_EN[c_code]
        lines.append(
            f"| **{c_title}** | **`{bm['total_rows']}`** | **`{bm['affected_components']} / {n_sw}` (`{bm['affected_components_pct']}%`)** | **`{bm['active_total']}`** | **`{bm['critical_total']}`** |"
        )
        for m_code, pm in bm["patterns"].items():
            lines.append(
                f"| &nbsp;&nbsp;- {PATTERNS_EN[m_code]} | `{pm['total']}` | `{pm['affected_components']}` tools | `{pm['active_head']}` | `{pm['critical']}` |"
            )

    lines.extend([
        f"| **Deduplicated Atlas Total** | **`{s['all_s1_rows_total']}`** | **`{s['components_with_any_s1_finding']} / {n_sw}` (`{s['components_with_active_head_finding']}` unfixed on `HEAD`)** | **`{s['active_verified_total']}`** | **`{crit_total}`** |",
        "",
        "---",
        "",
        f"## 2. Supplementary Table S0 (Supplementary Data 0): Inventory of {n_sw} Evaluated Software Packages, Evaluators, and Public Benchmarks",
        "",
        "| ID | Functional Layer | Component Name | Tested Version(s) | Objective Inclusion Basis & Domain Role | `HEAD`-Unfixed | Lag / Open Issue | Passed Controls | Primary Citations |",
        "| :---: | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |",
    ])

    for sw in sw_rows_en:
        lines.append(
            f"| `{sw['software_id']}` | {md_esc(sw['layer_en'])} | **{md_esc(sw['name'])}** | `{md_esc(sw['audited_version'])}` | "
            f"{md_esc(sw['selection_basis_en'])} | `{sw['active_head_defects']}` | `{sw['version_lag_or_open_issues']}` | "
            f"`{sw['verified_controls']}` | {sw['primary_citations']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        f"## 3. Supplementary Table S1 (Supplementary Data 1): Master Registry of {len(rec_rows_en)} Silent-Failure Root Causes",
        "",
    ])

    for idx, c_code in enumerate(("C1", "C2", "C3", "C4", "C5", "C6"), 1):
        c_title, c_desc = MACRO_EN[c_code]
        bm = s["by_macro_category"][c_code]
        sub = [r for r in rec_rows_en if r["macro_category"] == c_code]
        lines.extend([
            f"### 3.{idx} {c_title} (`{len(sub)}` records across `{bm['affected_components']}/{n_sw}` components)",
            "",
            f"> {c_desc}",
            "",
            "| Atlas ID | Origin ID | Pattern | Severity | Component & Tested Version | Workflow Stage | Location / Seam | Silent Failure Mechanism | Quantitative Impact | Upstream Status | Pre-flight Check / Remediation |",
            "| :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
        ])
        for r in sub:
            pat_short = r["pattern_name_en"].split(" · ")[0]
            lines.append(
                f"| `{r['atlas_id']}` | `{r['origin_id']}` | {pat_short} | `{r['severity']}` | "
                f"**{md_esc(r['tool'])}**<br>`{md_esc(r['tested_version'])}` | {md_esc(r['workflow_stage'])} | "
                f"`{md_esc(r['source_location'])}` | {md_esc(r['mechanism_summary'])} | "
                f"{md_esc(r['quantitative_impact'])} | {md_esc(r['upstream_status'])} | {md_esc(r['guard_or_remediation'])} |"
            )
        lines.append("")

    lines.extend([
        "---",
        "",
        f"## 4. Supplementary Table S2 (Supplementary Data 2): Verified Positive Baselines and Clean Negative Controls (`{len(ctl_rows_en)}` records)",
        "",
        f"To delineate the reliable operating envelope of open-source computational drug design packages under native preconditions and recommended precision settings, Table S2 catalogs `{pos_cnt}` cross-stack positive engineering baselines and `{neg_cnt}` verified clean native-kernel negative controls:",
        "",
        "| Control ID | Control Type | Component | Tested Version / Wave | Audited Scope & Precondition | Verified Quantitative Result | Evidence Path |",
        "| :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
    ])

    for c in ctl_rows_en:
        lines.append(
            f"| `{c['control_id']}` | {md_esc(c['control_type'])} | **{md_esc(c['tool'])}** | `{md_esc(c['tested_version'])}` | "
            f"{md_esc(c['audited_scope'])} | {md_esc(c['verified_result'])} | `{md_esc(c['evidence_path'])}` |"
        )

    if args.v2:
        w20_census = list(csv.DictReader((ROOT / "evidence" / "supplementary_w20" / "ds_w20_r8_github_exposure_census.csv").open(encoding="utf-8")))
        lines.extend([
            "",
            "---",
            "",
            "## 5. Supplementary Table S3: W20 Round-8 Downstream Counterfactual Decision-Impact Benchmarks (24 NC IDs, 141,710 Live Rows)",
            "",
            "Paired CPU counterfactual benchmarks executed end-to-end across six active supply-chain modules quantify when verified `HEAD` defects flip real medicinal-chemistry, ADMET, MD, RBFE and conformational-selection decisions alongside explicit negative controls and non-flipping boundaries (`evidence/supplementary_w20/`):",
            "",
            "| Benchmark | Packages & NC IDs | Verified Decision Impact (`HEAD` vs Guarded) | Explicit Control / Non-Flipping Boundary |",
            "| :--- | :--- | :--- | :--- |",
            "| **B1 · Chiral & E/Z Graph Round-Trip** | `PyTorch Geometric` (`NC-490`, `NC-491`) | Inverts `24/198` (`12.12%`) ChEMBL-37 FDA drugs (`33/603` centers) & merges `30/30` ChEMBL-35 `E/Z` pairs; swaps `1` `D3` top-10 hit (`pKi 9.50 -> 7.30`, `158.5x` potency gap); flips `7/14` `3PBL` Vina docking pairs (median ProLIF F1 `0.562`). | `D3` top-20% list unchanged; `SERT` (`78` pairs) & `beta2` (`35` pairs) `0` strict flips; `4/4` non-inverted docking controls exact (`F1=1.0`). |",
            "| **B2 · ADMET Splitting, CV & AD** | `OpenADMET-Models` (`NC-500`, `NC-501`), `scikit-fingerprints` (`NC-488`, `NC-489`) | `52.50%` (`2,205/4,200`) Lipophilicity validation rows share training scaffolds (`+0.0665` RMSE & `+0.1083` R^2 optimism; `4/10` selection swaps); negative CV RAE selects `Dummy` over `RF_leaf1`; integer `test_size` doubles (`2.0x`); AD misses `14/14` OOD drugs (`100%`). | Under common train+val refit on the `4` swapped seeds, upstream winners did not underperform (`-0.01781` mean RMSE delta); primary effect is validation optimism. |",
            "| **B3 · Alchemical Soft-Core MD** | `LAMMPS` (`NC-461`, `NC-462`, `NC-463`) | `r-RESPA` 1-4 doubling shifts `lambda=1` gauche fraction by `-5.238 pp` (`[-5.615, -4.860]`, `16` seeds) and TI by `-0.06938 kcal/mol`; `lambda=0.5` Ewald split switch shifts BAR by `-6.9017 kcal/mol`; Class II `PairIJ` reload zeroes `8-12 A` Coulomb (`+8.3195 kcal/mol` TI). | Full `0->1` Ewald charging TI difference (`-0.258 [-1.895, +1.379] kcal/mol`) spans zero as physical endpoints cancel; patched `r-RESPA` matches Verlet. |",
            "| **B4 · Metalloprotein Charge & FEP Graphs** | `gufe` (`NC-466`, `NC-468`), `cinnabar` (`NC-464`, `NC-465`) | `Fe(II)->+3` adds `+1 e` across `7/7` RCSB `FE2+AKG` complexes (bare vacuum delta `-193.94 kcal/mol`); `30/30` `E/Z` graph InChIKeys collapse; `12/12` identical-model CAT subgraphs report `p=0.0` significant; replicate row reversal flips `60/113` (`53.1%`) cycle-closure calls. | Single-replicate CAT edge reversal changes cycle error by `0.0 kcal/mol`; `gufe` full coordinates change `0.0 A`. |",
            "| **B5 · Benchmark Leakage & Hybrid ML/MM** | `PLINDER` (`NC-498`, `NC-499`), `openmm-ml` (`NC-473`, `NC-474`) | `52/52` divalent metal ions neutralized (`13/52` `[MgH2]`/`[CaH2]`, `185/185` `+2` ProLIF contacts dropped); `65/322` (`20.2%`) true test leaks explicitly under-reported below `60`; solvated `ACE-ALA-NME` `ANI-1ccx` TI shifts `-15.04 kJ/mol` (`-3.59 kcal/mol`); `94/200` boundary frames spike `+382.5` to `+1,343.5 kJ/mol`. | Default element-only ProLIF retains `185/185` contacts; interior frames (`106/200`) exhibit `0` link-atom spikes. |",
            "| **B6 · Kinetics & MLIP State Reuse** | `deeptime` (`NC-469`, `NC-470`, `NC-472`), `MatterSim` (`NC-496`), `NequIP` (`NC-478`), `Orb` (`NC-484`, `NC-486`) | `72/96` driven Markov chains return `0` hitting prob & `28/72` driven rates err up to `57.1%`; single-mode TICA flips `3/24` bond lags; `MatterSim` threaded coordinate wrap flips `15/16` clinical drug lowest-E conformers (`3.79 kcal/mol` penalty); `NequIP` stale labels flip `8/16`; `Orb` SciPy skewed cell (`k=4`) drops `604/5,348` edges. | `18/18` empirical peptide MSM pairs exact (`4.2e-13%`); torsion TICA lags stable; official `OrbMol-v2` weights refresh state cleanly (`0` cache error) and `knn_alchemi` loses `0` edges. |",
            "",
            "### 5.1 W20 Read-Only Public GitHub Exposure Census (18 Queries, 356 Distinct Repositories)",
            "",
            "Executed via read-only GitHub code search across `356` distinct non-upstream public repositories (`352` inspected; inclusion-exclusion deduplication across identifiable classified repositories yields `268` `W16` + `318` `W19` + `352` `W20` - `12` `W16∩W19` - `24` `W16∩W20` - `9` `W19∩W20` + `3` three-way = **`896` distinct classified public repositories**):",
            "",
            "| Query ID | Package & Default API Pattern | Mechanism | Inspected Repos | Exposed Repos | Exposure Rate (95% Wilson CI) |",
            "| :--- | :--- | :--- | :---: | :---: | :---: |",
        ])
        for wr in w20_census:
            lines.append(
                f"| `{wr['query_id']}` | {md_esc(wr['tool_pattern'])} | `{wr['mechanism']}` | `{wr['inspected']}` | `{wr['exposed']}` | **`{float(wr['pct']):.1f}%`** (`{float(wr['wilson_low_pct']):.1f}%-{float(wr['wilson_high_pct']):.1f}%`) |"
            )
        lines.extend([
            "",
            "---",
            "",
            "## 6. Offline Responsible Upstream Disclosure & Minimal Patch Packets (`PKT-01`-`PKT-15`)",
            "",
            "Fifteen archival, maintainer-ready responsible disclosure packets with pinned commit SHAs, minimal standalone reproducers, and verified minimal patches are staged offline under `upstream_disclosures/v2_patch_packets/` (strictly archival; zero automated upstream issues or pull requests submitted): `01_pyg_chiral_ez.md` (`NC-490/491`), `02_openadmet_scaffold_cv.md` (`NC-500/501`), `03_lammps_softcore_respa_ewald_class2.md` (`NC-461/462/463`), `04_gufe_fe2_ez.md` (`NC-466/467/468`), `05_cinnabar_bootstrap_cycle.md` (`NC-464/465`), `06_openmm_ml_offset_linkatom.md` (`NC-473/474/475`), `07_reinvent4_libinvent_scoring.md` (`NC-502-509`), `08_aizynthfinder_ez_fingerprint_scorer.md` (`NC-510-515`), `09_psi4_ddx_field_extern.md` (`NC-516-518`, `ISS-63`), `10_jax_polar_betainc_norm.md` (`NC-519-521`), `11_opendde_dihedral_clash_cif.md` (`NC-522-530`), `12_bioemu2_rigid_align_stereo_mse.md` (`NC-531-537`), `13_plinder_metal_ecfp4.md` (`NC-498/499`), `14_mlip_mattersim_orb_nequip.md` (`NC-496/497/484/477/478`), and `15_rdkit_gromacs_parmchk2.md` (`NC-385`, `CS-P3-03`, `CS-P3-04`).",
            "",
            "---",
            "",
            f"## 7. Supplementary References (`[S1]`-`[S{len(db['supplementary_references'])}]`, covering all {n_sw} evaluated components)",
            "",
        ])
    else:
        lines.extend([
            "",
            "---",
            "",
            f"## 5. Supplementary References (`[S1]`-`[S{len(db['supplementary_references'])}]`, covering all {n_sw} evaluated components)",
            "",
        ])
    for sr in db["supplementary_references"]:
        cit = sr["citation"]
        assert_zero_cjk(f"SRef:{sr['id']}", cit)
        lines.append(f"- **[{sr['id']}]** {cit}")
    lines.append("")

    md_text = "\n".join(lines)
    assert_zero_cjk(out_md.name, md_text)
    out_md.write_text(md_text, encoding="utf-8")
    print(f"Successfully compiled 100% pure-English Supplementary Information -> {out_md.name} ({len(rec_rows_en)} S1 rows, {len(ctl_rows_en)} S2 controls, {len(sw_rows_en)} S0 tools, 0 CJK chars).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
