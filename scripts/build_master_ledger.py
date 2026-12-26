#!/usr/bin/env python3
"""Compile all verified Tier-1 and Tier-2 silent integrity findings into a master JSON ledger
and a clinical SCP-style taxonomy overview dossier (AUDIT-00_master_taxonomy.md).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from aidd_integrity.schema import EvidenceTier, IntegrityFinding, IntegrityLayer, Severity

FINDINGS: list[IntegrityFinding] = [
    IntegrityFinding(
        finding_id="AIDD-BUG-01",
        tool="PyTorch Inductor / Triton (impacting MACE-MP-0 & MACE-OFF)",
        version_or_commit="PyTorch 2.11.0+cu128, Triton 3.6.0; MACE 0.3.17 & HEAD 79e484a (2026-12-21)",
        layer=IntegrityLayer.L1_COMPILER_KERNEL,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="compiler_transition",
        triggered_by_default=False,
        passes_posebusters_or_exit0=True,
        title="Single-graph scatter_add_ drops xmask in Triton GPU codegen (and crashes CPU index_add_)",
        mechanism=(
            "Constant-folding of a 1-slot scatter destination collapses index simplification in Inductor: "
            "Triton GPU emits tl.atomic_add(..., mask=None) adding tail-padding shift constants to energy "
            "while keeping gradients exact; CPU C++ codegen hits AssertionError on index_add_ (cpp.py:2980)."
        ),
        upstream_location="torch/_inductor/sizevars.py:1361; mace/modules/models.py:383,400,463,578; fairchem escn_md.py:202",
        quantitative_error="10/12 non-pow2 lengths corrupted (501->512); MACE-MP-0 +1.805 eV (3.604 meV/atom, 360x redline) with 0.007 meV/A force error",
        downstream_impact="Non-additive phantom padding breaks binding energy dE_bind = E_complex - E_prot - E_lig and reaction/solvation energies while force tests pass 100%.",
        remediation="2-slot destination buffer guard (scatter_guard.py) reduces dE to <=0.00049 meV/atom while retaining 6.3x-10.2x speedup.",
        evidence_refs=["evidence/tier1_public/inductor_scatter.json", "evidence/tier1_public/inductor_lowering.json", "evidence/tier2_probes/wave2_cpu_inductor_check.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-02",
        tool="NVIDIA cuEquivariance & OpenFold3 / Boltz-2 / Protenix Attention Dispatch",
        version_or_commit="cuEquivariance 0.14.1; Boltz-2 v2.2.1; OpenFold3 HEAD 914f587 (2026-12-23)",
        layer=IntegrityLayer.L1_COMPILER_KERNEL,
        severity=Severity.HIGH,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="compiler_transition",
        triggered_by_default=False,
        passes_posebusters_or_exit0=True,
        title="TriangleAttention dBias atomic nondeterminism, use_kernels Z-drift, and silent sequence-length kernel switching",
        mechanism=(
            "(a) cuEq 0.14.1 TriangleAttention backward dBias scatter-add exhibits ULP nondeterminism even under "
            "torch.use_deterministic_algorithms(True); (b) Boltz-2 use_kernels=True drops Pairformer Z cosine to "
            "0.8985-0.9130 vs eager; (c) OpenFold3 cueq_would_fall_back silently switches kernels at L=100 vs L=128 "
            "and pad-to-8 switches GENERIC->SM120F with 0.36% relative Z drift."
        ),
        upstream_location="openfold3/core/model/primitives/attention.py:71-82,112,392-435; boltz Pairformer cuEq dispatch",
        quantitative_error="Boltz-2 Z cosine 0.8985-0.9130 (use_kernels=True); pad-8 rel Z diff 0.00361; OpenFold3 BF16 softmax_no_cast max_abs 0.00939",
        downstream_impact="Breaks bit-reproducible fine-tuning/LoRA across retrains and introduces silent representation discontinuities across sequence lengths.",
        remediation="Ordered FP32 dBias reduction (0.0 diff across 30/30 retrains) + bit-exact native CUDA forward/backward kernels (1.52x-2.02x, 10/10 SHA-256 exact).",
        evidence_refs=["evidence/tier1_public/cuda_phase2_trunk.csv", "evidence/tier2_probes/wave1_openfold3_kernels.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-03",
        tool="MACE-MP-0 & MACE-OFF23 (Equivariant MLIPs)",
        version_or_commit="MACE-Torch 0.3.17 & 0.3.18 HEAD 79e484a (2026-12-21)",
        layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=False,
        passes_posebusters_or_exit0=True,
        title="Global BF16 AMP induces >1,200 meV/atom energy explosion and >60 meV/A force corruption",
        mechanism=(
            "BF16 7-bit mantissa truncates large atomic reference energies (e0) and tensor-product radial contractions; "
            "restoring FP32 reference energies alone still leaves >62.6 meV/A force error."
        ),
        upstream_location="mace/modules/models.py (e0 + interaction readout precision)",
        quantitative_error="MACE-MP-0: dE=1,246.7-1,256.5 meV/atom, dF=62.6-71.0 meV/A (even with FP32 e0)",
        downstream_impact="Destroys conformer ranking, NVE/NVT MD energy conservation, and binding thermodynamics while returning exit code 0.",
        remediation="L2 precision circuit breaker permanently forbidding BF16 on MLIPs; FP32 + cuEq + guarded compile achieves 6.29x-10.22x with dE<=0.0058 meV/atom.",
        evidence_refs=["evidence/tier1_public/mace_parity.csv"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-04",
        tool="Boltz-2 & BoltzGen (Diffusion Precision Cliffs)",
        version_or_commit="Boltz-2 v2.2.1; BoltzGen v0.3.2 (2841956)",
        layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
        severity=Severity.HIGH,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="compiler_transition",
        triggered_by_default=False,
        passes_posebusters_or_exit0=True,
        title="FP8 E4M3 diffusion transitions cause 1.735 A structural drift and silent amino-acid residue identity swaps",
        mechanism=(
            "Quantizing diffusion ConditionedTransitionBlock weights/activations to FP8 E4M3 even above high noise "
            "cutoffs (sigma_cut in {1.5, 3.0, 5.0} A) perturbs denoising trajectories enough to swap designed residue identities."
        ),
        upstream_location="DiffusionModule ConditionedTransitionBlock (768->1536->768)",
        quantitative_error="Boltz-2 worst all-atom fit 0.961-1.735 A (L=117); BoltzGen 2-5/36 residue substitutions while all bond lengths & chiralities pass!",
        downstream_impact="Silently alters designed therapeutic sequences and bound poses with minimal wall-clock gain (~1-2% over native BF16 DiT).",
        remediation="Retain FP32 DiT + native exact Pairformer + CUDA Graph for 1.516x-1.730x bit-exact speedup (10/10 SHA-256 identical).",
        evidence_refs=["evidence/tier1_public/cuda_phase2_precision_frontier.csv", "evidence/tier1_public/cuda_phase2_boltz2.csv", "evidence/tier1_public/cuda_phase2_boltzgen.csv"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-05",
        tool="Post-AF3 Co-Folding Ecosystem (Boltz-2, Chai-1, Protenix, OpenFold3, AlphaFold 3)",
        version_or_commit="Boltz-2 v2.2.1; Chai-1 0.6.1; Protenix 2.0.0 (85767b8); OpenFold3 0.5.2 (914f587); AF3 HEAD (0b0f0aa)",
        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="Default inference omits chirality enforcement across all 4 open co-folders; AF3 evaluator misses 100% of chiral-P & E/Z drugs",
        mechanism=(
            "Boltz-2 (--use_potentials=False by default, plus PlanarBondPotential skipping single-bond amides), Chai-1 "
            "(no stereo potential), Protenix (guidance.enable=False & ChiralAtomPotential.weight=0.0 in configs_base.py:187-226), "
            "and OpenFold3 (no inference stereo potential) all lack default stereochemical enforcement. AF3 scoring/chirality.py:30-55 "
            "hardcodes _CHIRAL_ELEMENTS={'C','S'}, prefix-matches atom names, and uses deprecated legacy RDKit CIP."
        ),
        upstream_location="Protenix configs/configs_base.py:187-229; alphafold3/src/alphafold3/model/scoring/chirality.py:30-55; boltz potentials",
        quantitative_error="Boltz-2 default: 24/24 (100%) cyclic chiral flips; Chai-1: 21/60 open rings, 38/39 flips; AF3 evaluator: 7/20 FDA drugs (5/5 chiral-P + 2/2 E/Z) falsely passed on inverted stereoisomers",
        downstream_impact="Wrong enantiomers/diastereomers (e.g. Remdesivir/Sofosbuvir P-epimers, Thalidomide enantiomer) enter screening/synthesis undetected.",
        remediation="Enable inference potentials + enforce L3 input-SMILES-to-3D signed-volume CIP/E-Z/amide/ring contract (stereo_verifier.py).",
        evidence_refs=["evidence/tier2_probes/wave1_af3_chiral_eval_bug.json", "evidence/tier2_probes/fda_panel_20_crosstool_audit.json", "evidence/tier2_probes/wave1_protenix_chiral_feat.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-06",
        tool="PoseBusters 0.7.0 & Meeko 0.9.0 / PDBQT Preprocessing",
        version_or_commit="PoseBusters 0.7.0 (5fa994f, 2026-10-03); Meeko 0.9.0 (41d7734, 2026-12-20); RDKit 2026.9.3",
        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="PoseBusters prospective modes pass 100% of wrong stereoisomers; Meeko crashes on boronic FDA drugs and injects G0 macrocycle dummy atoms",
        mechanism=(
            "PoseBusters dock.yml and mol.yml omit check_identity (which requires a 3D crystal mol_true), so prospective "
            "drug-discovery pipelines have zero input-SMILES stereochemical check; identity.py also uses standard InChI "
            "omitting /f tautomer and /r metal layers. Meeko 0.9.0 raises KeyError:'B' on Bortezomib and emits G0 dummy "
            "atoms for macrocycles causing RDKit C++ Post-condition Violation in standard PDB parsers."
        ),
        upstream_location="posebusters/config/dock.yml; posebusters/modules/identity.py:354-357; Meeko atom typing",
        quantitative_error="20/20 (100%) wrong FDA stereoisomers pass PoseBusters(mol); in-pocket 3HTB wrong Ibuprofen/Thalidomide enantiomers pass PoseBusters(dock) 100%; 20/20 naive PDBQT->RDKit corrupted; 1/20 Meeko KeyError:'B'",
        downstream_impact="Creates a 100% silent false-positive corridor when chained after Boltz-2/Chai-1/Protenix/OpenFold3.",
        remediation="Pair PoseBusters with mandatory input-SMILES <-> output-3D CIP/E-Z/charge contract and lossless SDF/JSON-embedded PDBQT provenance.",
        evidence_refs=["evidence/tier2_probes/fda_panel_20_crosstool_audit.json", "evidence/tier2_probes/wave1_pb_vina_3htb.json", "evidence/tier2_probes/wave1_chem_audit.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-07",
        tool="Meta FairChem UMA (Organic/Biomolecular MLIP)",
        version_or_commit="fairchem-core HEAD 881a9a2 (2026-12-21)",
        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="validate_uma_atoms_data ignores ASE initial_charges and silently evaluates quantum-mechanically impossible odd-electron singlets",
        mechanism=(
            "inference.py:78-123 ignores atoms.get_initial_charges(), mutates atoms.info['charge']=0 and spin=1, "
            "accepts unphysical spin=0 (2S+1=0), and never checks Pauli electron-spin parity (sum(Z)-Q)%2 == (spin-1)%2."
        ),
        upstream_location="packages/fairchem-core/src/fairchem/core/units/mlip_unit/api/inference.py:59-124",
        quantitative_error="6/6 (100%) ionized physiological pH 7.4 FDA drugs silently mapped to odd-electron singlets (N_e=71,111,141,171,201,295, spin=1); spin=0 accepted=True",
        downstream_impact="Silently evaluates non-existent electronic states for >50% of FDA drugs (carboxylates, protonated amines) in conformer/binding workflows.",
        remediation="Enforce L3 audit_charge_spin_parity contract rejecting ignored initial_charges, spin<1, and odd/even parity violations.",
        evidence_refs=["evidence/tier2_probes/wave1_fairchem_charge_parity.json", "evidence/tier2_probes/fda_panel_20_crosstool_audit.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-08",
        tool="Uni-Dock (GPU Ultra-Large Virtual Screening)",
        version_or_commit="Uni-Dock 1.2.0 & HEAD ebde3b4 (2026-06-30)",
        layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="Commented-out std::sort after OpenMP critical section collapses pose reproducibility to 5.0% and flips 49.3% of binding modes",
        mechanism=(
            "main.cpp:993-1003 appends parsed ligands inside #pragma omp critical in nondeterministic thread order with "
            "the subsequent std::sort commented out; GPU search consumes RNG sequentially across the shuffled queue. "
            "Contrast: AutoDock Vina 1.2.7 achieves 100% bit-exact reproducibility across cpu=1 and cpu=8."
        ),
        upstream_location="unidock/src/main/main.cpp:993-1005",
        quantitative_error="Default OMP=6: 5.0% exact pose match (361/7,168), 49.3% binding-mode flips (>2 A, 50.98% at b256/4xMPS), Top-10 Hit Jaccard 0.7425 (b64_w1), Top-50 Jaccard 0.7941 (4xMPS), Spearman rho 0.9245, worst RMSD 25.43 A, worst dE 139.90 kcal/mol + empty files; batch 64->128/256 under OMP=1 flips 48.4% (>2 A) & drops Top-10 Jaccard to 0.8182",
        downstream_impact="Destroys virtual-screening hit-list reproducibility (25% Top-10 hit turnover across identical reruns) and makes batch size a hidden scientific hyperparameter.",
        remediation="Enforce OMP_NUM_THREADS=1 + SHA-256 ordered manifest + fixed batch 64 + 4x private CUDA MPS -> 100.0% (11,008/11,008) exact match, Top-10/20/50 Jaccard 1.0000, Spearman rho 1.0000 at 2.659x speedup (93.69 lig/s).",
        evidence_refs=["evidence/tier1_public/dock_parity.csv", "evidence/decision_impact/tier1_quantitative_summary.json", "evidence/tier2_probes/wave2_unidock_vs_decision_impact.json", "evidence/tier2_probes/wave1_pb_vina_3htb.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-09",
        tool="BoltzGen (De Novo Generative Design Pipeline)",
        version_or_commit="BoltzGen v0.3.2 (2841956)",
        layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="Refold CIF/CSV sample-index mismatch (105/800), B-factor column desync (638/800), and 1-based binding_types shift",
        mechanism=(
            "(a) Analysis CSV selects a different refold sample than exported CIF; (b) B-factor column writes sample[0] "
            "pLDDT onto best_idx coordinates; (c) binding_types uses 1-based array position rather than PDB auth_seq_id; "
            "(d) linear liability regex misflags cyclic peptides; (e) affinity exception drops valid refolds."
        ),
        upstream_location="boltzgen refold writer, analyze_utils.py, binding_types parser",
        quantitative_error="105/800 (13.1%) CIF/CSV sample mismatch; 638/800 (79.8%) B-factor desync; 1-24 residue silent epitope offset if auth_seq_id/UniProt passed",
        downstream_impact="Corrupts candidate ranking, per-residue confidence interpretation, and targeted epitope conditioning.",
        remediation="Shared sample-index & B-factor alignment (0/64 mismatch), cyclic-aware scanner, exception isolation + exact acceleration profile (1.568x single / 1.857x 2xMPS, 192/192 byte-exact CIFs, -36.1% Wh).",
        evidence_refs=["evidence/tier1_public/cuda_phase2_cli64.csv", "evidence/tier1_public/summary.csv"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-10",
        tool="GROMACS 2026.4 & OpenMM 8.4 / MD Analysis + Public Datasets",
        version_or_commit="GROMACS 2026.4; OpenMM 8.4.0.post2; CycPeptMPDB-4D (Zenodo 21274695)",
        layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
        severity=Severity.HIGH,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="Concurrent auto-PME mutates real-space cutoffs/grids mid-ensemble; PBC/union-min MD illusions; public dataset regioisomer errors",
        mechanism=(
            "(a) GROMACS default auto-PME under concurrent MPS settles on 4 different PME grids (52^3-72^3) and 4 different "
            "real-space cutoffs (1.000-1.310 nm) across identical replicas; (b) un-imaged PBC RMSD mistakes wrapping for "
            "unbinding and union-min occupancy flags single edge contacts as core binding; (c) 100/5,160 published "
            "CycPeptMPDB-4D trajectories simulate 1-Nal PDB vs 2-Nal CSV SMILES."
        ),
        upstream_location="GROMACS mdrun auto-tune PME; standard MD post-processing scripts; CycPeptMPDB-4D 2016_Furukawa subset",
        quantitative_error="GROMACS auto-PME: 4 grids & 4 cutoffs across 50 replicas (IQR 233.45 ns/day); CycPeptMPDB-4D: 100/5,160 regioisomer mismatches",
        downstream_impact="Breaks Hamiltonian homogeneity across MD ensembles, flips MD binding verdicts, and corrupts supervised 3D ML training pairs.",
        remediation="Fixed-grid PME + 4x MPS (110/110 identical 72^3/1.0nm, 1,490.77 ns/day, 1.661x, IQR 4.25 ns/day) + L5 t=0/periodic=True per-residue occupancy contract + strict graph isomorphism audit.",
        evidence_refs=["evidence/tier1_public/md_workers.csv", "evidence/decision_impact/tier1_quantitative_summary.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-11",
        tool="MACE-OFF23 (All-Electron Organic Drug MLIP) & e3nn 0.6.0",
        version_or_commit="MACE-OFF23_small.model; mace-torch 0.3.18 HEAD 79e484a; e3nn 0.6.0; PyTorch 2.11.0",
        layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
        severity=Severity.CRITICAL,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=False,
        passes_posebusters_or_exit0=True,
        title="FP32 mantissa exhaustion (1 ULP = 1.44 kcal/mol) on solvated drug clusters, BF16 e0 catastrophe (2,734 kcal/mol), and e3nn 0.6.0 deserialization breakage",
        mechanism=(
            "Adding all-electron DFT atomic reference energies (e0: O=-2,043.9 eV, P=-9,288 eV, Br=-70,045.3 eV) inside "
            "FP32 pushes total energy of a 977-atom solvated FDA drug cluster past -687,589 eV (>2^19 eV), where IEEE-754 "
            "float32 1 ULP = 0.0625 eV = 1.4413 kcal/mol, quantizing relative energy differences into 1.44 kcal/mol steps; "
            "BF16 overflows by 934-2,734 kcal/mol; e3nn 0.6.0 fails unpickling official MACE-OFF23 checkpoints."
        ),
        upstream_location="mace/modules/models.py (e0 summation dtype); e3nn/util/codegen/_mixin.py:115",
        quantitative_error="Remdesivir+300 H2O (N=977): FP32 1 ULP=1.4413 kcal/mol, abs_err=48.50 kcal/mol, dE err=0.3816 kcal/mol (33.8% at N=527); isolated drugs BF16 e0 err=934-2,734 kcal/mol",
        downstream_impact="Silently quantizes binding free energies, barriers, and MBAR/FEP reweighting into >1 kcal/mol steps even in standard FP32.",
        remediation="Keep E0 and interaction energy accumulation strictly in FP64 (<0.1% overhead) + enforce L2 PrecisionBreaker ULP guard (1 ULP <= 1e-4 eV).",
        evidence_refs=["evidence/tier2_probes/wave3_mace_off23_e0_bf16.json", "evidence/tier2_probes/wave3_mace_off23_fp32_conformer.json", "evidence/tier2_probes/wave3_mace_off23_fp32_mantissa_exhaustion.json"],
    ),
    IntegrityFinding(
        finding_id="AIDD-BUG-12",
        tool="LigandMPNN, BindCraft, and OpenFE (Inverse Folding, Binder Design & Alchemical FEP)",
        version_or_commit="LigandMPNN 26ec57a; BindCraft 7713aa0 (2026-09-21); OpenFE d0741e0 (2026-12-18)",
        layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
        severity=Severity.HIGH,
        evidence_tier=EvidenceTier.PRIMARY_VERIFIED,
        hardware_scope="architecture_independent",
        triggered_by_default=True,
        passes_posebusters_or_exit0=True,
        title="Silent ligand erasure in LigandMPNN, hardcoded binder_chain='B'/A_B in BindCraft, and OpenFE undefined-stereo/charge defaults",
        mechanism=(
            "(a) LigandMPNN data_utils.py:781-851 silently zeroes out ligand atoms (Y_m=[0], zero warning) via bare except: "
            "when PDB element cols 77-78 are missing or chains=['A'] filters out ligand chains; (b) BindCraft hardcodes "
            "binder_chain='B' and interface='A_B' across multi-chain targets; (c) OpenFE calls OFFMol(allow_undefined_stereo=True) "
            "and defaults explicit_charge_correction=False while pinning rdkit<2026.3 and openmm!=8.1,!=8.3,<8.5."
        ),
        upstream_location="LigandMPNN/data_utils.py:781-851; BindCraft/bindcraft.py:131 & pyrosetta_utils.py:26; openfe/protocols/restraint_utils/geometry/utils.py:157 & equil_rfe_settings.py:85",
        quantitative_error="LigandMPNN: 100% silent ligand erasure under blank col 77-78 or protein-only chain selection; BindCraft: 100% chain misassignment on multi-chain targets; OpenFE: default charge-correction off",
        downstream_impact="Inverse folding silently ignores bound drugs; binder design scores target-vs-target interfaces; FEP runs uncompensated net-charge transformations.",
        remediation="Enforce L3/L4 MetadataGuard non-zero ligand-atom assertion, explicit chain manifest, and mandatory FEP stereo/charge contract.",
        evidence_refs=["evidence/tier2_probes/wave3_static_scan_rfd3_bc_lmpnn_ofe.json"],
    ),
]


def main() -> int:
    ledger_path = ROOT / "evidence" / "findings_ledger.json"
    ledger_path.write_text(
        json.dumps({"n_findings": len(FINDINGS), "findings": [f.to_dict() for f in FINDINGS]}, indent=2) + "\n",
        encoding="utf-8",
    )

    lines = [
        "# 现代 AIDD 全栈静默计算完整性故障总谱（主档案）",
        "",
        "**文档编号**：`AIDD-AUDIT-00`  ",
        "**目标期刊**：*Nature Computational Science*  ",
        f"**已核验核心缺陷类目**：`{len(FINDINGS)}` 项（跨 5 大执行层、14+ 套 2025–2026 主流工具、100% 公开基准与一手源码/实机核验）  ",
        "**披露策略**：随预印本同步公开（上游 MRE 与补丁暂存于 `upstream_disclosures/`）",
        "",
        "---",
        "",
        "## 1. 五层静默完整性故障总览表",
        "",
        "| 编号 | 层级 | 涉及主流工具（精确版本） | 默认触发 | 零报错 / 过质检 | 核心定量失真 | 统一修复与效能收益 |",
        "| :--- | :--- | :--- | :---: | :---: | :--- | :--- |",
    ]
    for f in FINDINGS:
        lines.append(
            f"| `{f.finding_id}` | `{f.layer.value}` | {f.tool} | {'是' if f.triggered_by_default else '开启加速'} "
            f"| {'是' if f.passes_posebusters_or_exit0 else '否'} | {f.quantitative_error} | {f.remediation} |"
        )
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 2. 专题异常档案索引")
    lines.append("")
    lines.append("- [BUG-01_inductor_scatter_xmask.md](BUG-01_inductor_scatter_xmask.md) — PyTorch 2.11 Inductor 单图 `scatter_add_` 丢弃 `xmask` 与 CPU `index_add_` 崩溃")
    lines.append("- [BUG-02_unidock_omp_race.md](BUG-02_unidock_omp_race.md) — Uni-Dock OpenMP 临界区竞态与 49.3% 结合模式翻转")
    lines.append("- [BUG-03_posebusters_prospective_stereo.md](BUG-03_posebusters_prospective_stereo.md) — PoseBusters 0.7.0 前瞻模式 20/20 立体化学盲区与 Meeko 0.9.0 边界")
    lines.append("- [BUG-04_post_af3_chiral_defaults_and_af3_eval.md](BUG-04_post_af3_chiral_defaults_and_af3_eval.md) — Post-AF3 四大开源共折叠模型默认手性失守与 AF3 评估器漏检手性磷/E-Z 药物")
    lines.append("- [BUG-05_fairchem_uma_charge_spin_parity.md](BUG-05_fairchem_uma_charge_spin_parity.md) — FairChem UMA 忽略 ASE 电荷并静默求解奇数电子单重态")
    lines.append("- [BUG-06_mace_off23_fp32_mantissa_and_e3nn.md](BUG-06_mace_off23_fp32_mantissa_and_e3nn.md) — MACE-OFF23 溶剂化药物 FP32 尾数耗尽（1 ULP = 1.44 kcal/mol）、BF16 爆炸与 e3nn 0.6.0 断链")
    lines.append("- [BUG-07_ligandmpnn_bindcraft_openfe_pipeline_gaps.md](BUG-07_ligandmpnn_bindcraft_openfe_pipeline_gaps.md) — LigandMPNN 静默抹除配体、BindCraft 硬编码链 B 与 OpenFE 默认立体化学/电荷盲区")
    lines.append("")

    dossier_path = ROOT / "dossiers" / "AUDIT-00_master_taxonomy.md"
    dossier_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {ledger_path} ({len(FINDINGS)} findings) and {dossier_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
