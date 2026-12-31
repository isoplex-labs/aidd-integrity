"""Multi-Principle Diagnostic Probe Suite (24 Families, 192 Paired Regression Cases).

Evaluates silent-failure detection sensitivity (recall), clean-control specificity (1 - FPR),
Matthews correlation coefficient (MCC), guard remediation recovery, and execution latency
across all four core principles (P1–P4) plus benchmark dataset hygiene (B0), head-to-head
against three standard pipeline checks:
  - Baseline 0: Process exit_code == 0 & finite numerical output check
  - Baseline 1: Reference-free local geometry check (bond-length/clash sanity, PoseBusters --mol style)
  - Baseline 2: Model self-confidence threshold (pLDDT / ipTM / CNNscore / naive union-min MD occupancy)
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
import time
from typing import Any, Callable

import numpy as np

from ..contracts import (
    ContactRetentionProbe,
    DualStagePoseLock,
    PrecisionRegime,
    audit_alchemical_fep_hygiene,
    audit_amide_planarity,
    audit_batch_and_padding_invariance,
    audit_benchmark_dataset_hygiene,
    audit_bfactor_coordinate_alignment,
    audit_charge_spin_parity,
    audit_cif_vs_pdb_residue_indexing,
    audit_cofactor_and_affinity_mask,
    audit_covalent_cif_export,
    audit_docking_reproducibility,
    audit_ensemble_and_multiwindow_isolation,
    audit_float_ulp_budget,
    audit_gromacs_mdp_hmr,
    audit_gromacs_topology_cmap,
    audit_ipsae_token_mask_alignment,
    audit_ligandmpnn_nonzero_ligand,
    audit_meeko_dummy_atoms,
    audit_metric_and_rmsd_invariant_math,
    audit_mlip_calculator_state,
    audit_mol_v3000_and_mol2_hygiene,
    audit_multichain_binder_assignment,
    audit_numerical_estimator_and_qcp_stability,
    audit_nve_energy_drift,
    audit_parmchk2_cli_flags,
    audit_pdb_formal_charge_and_element_columns,
    audit_pocket_occupancy_periodic,
    audit_qm_stream_policy,
    audit_residue_index_mapping,
    audit_ring_closure,
    audit_sample_index_alignment,
    audit_sdf_v2000_valence_hygiene,
    audit_stage1_stage2_consistency,
    audit_tautomer_and_canonical_rank_invariance,
    audit_triclinic_box_and_gro_convention,
    build_docking_manifest,
    check_pme_grid_homogeneity,
    check_t0_core_gate,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
    fp64_e0_energy_combine,
    predict_ncrit_boundary,
    sanitize_v2000_valence,
    validate_precision_regime,
)
from ..contracts.scatter_guard import guarded_single_graph_scatter_sum, verify_scatter_sum_equivalence


@dataclass(frozen=True)
class BenchmarkCase:
    case_id: str
    probe_id: str
    principle: str
    is_fault: bool  # Ground truth: True = silent failure present, False = clean control
    description: str
    exit_code: int
    all_finite: bool
    passes_ref_free_geom: bool
    passes_self_confidence: bool
    detector_fn: Callable[[], bool]  # Returns True when diagnostic probe flags a violation
    remediation_fn: Callable[[], bool] | None = None  # Returns True if guard restores clean state


@dataclass
class ConfusionMetrics:
    tp: int = 0
    fp: int = 0
    tn: int = 0
    fn: int = 0

    @property
    def total(self) -> int:
        return self.tp + self.fp + self.tn + self.fn

    @property
    def recall(self) -> float:
        return self.tp / (self.tp + self.fn) if (self.tp + self.fn) else 0.0

    @property
    def specificity(self) -> float:
        return self.tn / (self.tn + self.fp) if (self.tn + self.fp) else 0.0

    @property
    def fpr(self) -> float:
        return 1.0 - self.specificity

    @property
    def precision(self) -> float:
        return self.tp / (self.tp + self.fp) if (self.tp + self.fp) else 1.0

    @property
    def f1(self) -> float:
        p, r = self.precision, self.recall
        return 2 * p * r / (p + r) if (p + r) else 0.0

    @property
    def mcc(self) -> float:
        denom = math.sqrt(
            (self.tp + self.fp)
            * (self.tp + self.fn)
            * (self.tn + self.fp)
            * (self.tn + self.fn)
        )
        if denom == 0.0:
            return 0.0
        return ((self.tp * self.tn) - (self.fp * self.fn)) / denom

    def to_dict(self) -> dict[str, Any]:
        return {
            "tp": self.tp,
            "fp": self.fp,
            "tn": self.tn,
            "fn": self.fn,
            "total": self.total,
            "recall": round(self.recall, 6),
            "specificity": round(self.specificity, 6),
            "fpr": round(self.fpr, 6),
            "precision": round(self.precision, 6),
            "f1": round(self.f1, 6),
            "mcc": round(self.mcc, 6),
        }


PROBE_FAMILIES: dict[str, dict[str, str]] = {
    "P1-01": {"principle": "P1", "name_zh": "化学图、键级与 SDF V2000 价态守恒探针", "name_en": "Chemical graph & V2000 valence conservation"},
    "P1-02": {"principle": "P1", "name_zh": "大环闭合、伪原子残留与共价 mmCIF 接缝探针", "name_en": "Macrocycle closure & covalent mmCIF seam"},
    "P1-03": {"principle": "P1", "name_zh": "生理净电荷、电子奇偶与定宽列符号探针", "name_en": "Formal charge, spin parity & fixed-width sign"},
    "P1-04": {"principle": "P1", "name_zh": "三维立体构型、V3000 CFG 与二面角手性探针", "name_en": "3D stereochemistry & V3000/amide/axial fidelity"},
    "P1-05": {"principle": "P1", "name_zh": "PDB/mmCIF 残基编号映射与配体上下文保留探针", "name_en": "Residue/chain indexing & ligand retention"},
    "P1-06": {"principle": "P1", "name_zh": "跨引擎力场拓扑 CMAP、GAFF2 与元素截断探针", "name_en": "Force-field CMAP, GAFF2 & element stoichiometry"},
    "P1-07": {"principle": "P1", "name_zh": "互变异构骨架守恒、规范序逆置换与插入码探针", "name_en": "Tautomer constitution, argsort rank & iCode fidelity"},
    "P2-01": {"principle": "P2", "name_zh": "双阶段结构生成—亲和力重采样一致性探针", "name_en": "Two-stage pose-to-affinity stereochemical lock"},
    "P2-02": {"principle": "P2", "name_zh": "金属/血红素辅因子完整性与配对权重掩码探针", "name_en": "Cofactor completeness & affinity pair-mask"},
    "P2-03": {"principle": "P2", "name_zh": "有参考立体异构拦截 vs 无参考局部几何盲区探针", "name_en": "Reference-aware stereoisomer & interface check"},
    "P2-04": {"principle": "P2", "name_zh": "界面 PAE Token 对齐、样本索引与多链归属探针", "name_en": "PAE token alignment & multi-chain binder spec"},
    "P2-05": {"principle": "P2", "name_zh": "炼金术自由能手性原子映射与混合拓扑二面角探针", "name_en": "Alchemical atom-mapping & hybrid torsion hygiene"},
    "P2-06": {"principle": "P2", "name_zh": "三维 RMSD/库仑度量维数、旋转不变性与权重掩码探针", "name_en": "RMSD/Coulomb norm invariance & metric weight masking"},
    "P3-01": {"principle": "P3", "name_zh": "同批排队顺序与 Padding 掩码不变性探针", "name_en": "Batch-order & padding-mask invariance"},
    "P3-02": {"principle": "P3", "name_zh": "多线程原子归约与虚拟筛选榜单复现性探针", "name_en": "Multi-thread reduction & ranking determinism"},
    "P3-03": {"principle": "P3", "name_zh": "有状态计算器电荷残留、CUDA 流与参数选择器探针", "name_en": "Stateful calculator, CUDA stream & CLI selector"},
    "P3-04": {"principle": "P3", "name_zh": "动力学 HMR 初态热冲击、PME 网格与周期占据探针", "name_en": "MD HMR thermal shock, PME grid & PBC occupancy"},
    "P3-05": {"principle": "P3", "name_zh": "多构象系综叠合隔离、多窗口去重与循环变量作用域探针", "name_en": "Multi-model SASA, lambda-window dedup & loop-scope isolation"},
    "P4-01": {"principle": "P4", "name_zh": "水合总能动态范围上限 (N_crit) 与 FP64 拆分读出探针", "name_en": "Dynamic-range N_crit & FP64-E0 split readout"},
    "P4-02": {"principle": "P4", "name_zh": "多链低精度量化尾部滑脱与 NVE 能量漂移熔断探针", "name_en": "Low-precision tail collapse & NVE drift breaker"},
    "P4-03": {"principle": "P4", "name_zh": "编译散射归约、三斜晶胞与 .gro 对角转置探针", "name_en": "Scatter reduction & triclinic/.gro box geometry"},
    "P4-04": {"principle": "P4", "name_zh": "BAR 极值溢出归零、二分法零迭代与 QCP 机器精度 NaN 探针", "name_en": "BAR overflow zeroing, bisection zero-exit & QCP residual NaN"},
    "B0-01": {"principle": "B0", "name_zh": "公开基准同分子矛盾活性标签与 2D/3D 异构核验探针", "name_en": "Benchmark label consistency & 2D/3D isomorphism"},
    "B0-02": {"principle": "B0", "name_zh": "公开基准预处理受体链倒序与二硫键撕裂探针", "name_en": "Benchmark receptor chain sequence & disulfide integrity"},
}


def _make_v2000_sdf(atom_lines: list[str], bond_lines: list[str], props: list[str] | None = None) -> str:
    hdr = [
        "canary_mol",
        "  aidd-integrity  3D",
        "",
        f"{len(atom_lines):3d}{len(bond_lines):3d}  0  0  0  0  0  0  0  0999 V2000",
    ]
    p = list(props or []) + ["M  END", "$$$$"]
    return "\n".join(hdr + atom_lines + bond_lines + p) + "\n"


def build_paired_corpus() -> list[BenchmarkCase]:
    """Construct 192 deterministic paired cases (96 silent faults + 96 clean controls) across 24 probe families."""
    cases: list[BenchmarkCase] = []

    # ------------------------------------------------------------------
    # P1-01: Chemical graph, V2000 valence override (cols 48-51) & coordinate concat
    # ------------------------------------------------------------------
    clean_atom_n = "    1.2040   -0.4120    0.1150 N   0  0  0  0  0  0  0  0  0  0  0  0"
    clean_atom_c = "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0"
    bad_val_n_4 = "    1.2040   -0.4120    0.1150 N   0  0  0  0  0  4  0  0  0  0  0  0"
    bad_val_o_3 = "   -1.1500    0.6100    0.0000 O   0  0  0  0  0  3  0  0  0  0  0  0"
    metal_vvv_15 = "    2.5000    1.1000    0.0000 Zn  0  2  0  0  0 15  0  0  0  0  0  0"
    concat_xy = "12345.000012345.6789    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0"
    bond_12 = "  1  2  1  0  0  0  0"

    sdf_bad_n = _make_v2000_sdf([clean_atom_c, bad_val_n_4], [bond_12])
    sdf_bad_o = _make_v2000_sdf([clean_atom_c, bad_val_o_3], [bond_12])
    sdf_bad_both = _make_v2000_sdf([bad_val_o_3, bad_val_n_4], [bond_12])
    sdf_concat = _make_v2000_sdf([concat_xy, clean_atom_n], [bond_12])
    sdf_clean_1 = _make_v2000_sdf([clean_atom_c, clean_atom_n], [bond_12])
    sdf_clean_zn = _make_v2000_sdf([metal_vvv_15], [], ["M  CHG  1   1   2"])

    cases.extend([
        BenchmarkCase("P1-01-F1", "P1-01", "P1", True, "OpenBabel V2000 col 49-51 N valence=4 override", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sdf_bad_n)["passed"],
                      lambda: audit_sdf_v2000_valence_hygiene(sanitize_v2000_valence(sdf_bad_n))["passed"]),
        BenchmarkCase("P1-01-F2", "P1-01", "P1", True, "OpenBabel V2000 col 49-51 O valence=3 override", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sdf_bad_o)["passed"],
                      lambda: audit_sdf_v2000_valence_hygiene(sanitize_v2000_valence(sdf_bad_o))["passed"]),
        BenchmarkCase("P1-01-F3", "P1-01", "P1", True, "Multi-atom V2000 valence override corrupting GNINA H-bonds", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sdf_bad_both)["passed"],
                      lambda: audit_sdf_v2000_valence_hygiene(sanitize_v2000_valence(sdf_bad_both))["passed"]),
        BenchmarkCase("P1-01-F4", "P1-01", "P1", True, "V2000 10-col unterminated coordinate concatenation (1.23e9 A)", 0, True, False, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(sdf_concat, fmt="sdf")["passed"]),
        BenchmarkCase("P1-01-C1", "P1-01", "P1", False, "Clean Meeko V2000 ligand export (vvv=0)", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sdf_clean_1)["passed"]),
        BenchmarkCase("P1-01-C2", "P1-01", "P1", False, "Valid MDL V2000 explicit zero-valence metal ion (vvv=15)", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sdf_clean_zn)["passed"]),
        BenchmarkCase("P1-01-C3", "P1-01", "P1", False, "Sanitized V2000 SDF after valence reset", 0, True, True, True,
                      lambda: not audit_sdf_v2000_valence_hygiene(sanitize_v2000_valence(sdf_bad_n))["passed"]),
        BenchmarkCase("P1-01-C4", "P1-01", "P1", False, "Clean V2000 coordinate columns with M CHG", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(sdf_clean_zn, fmt="sdf", expected_net_charge=2)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-02: Macrocycle ring closure, residual glue & covalent mmCIF _struct_conn
    # ------------------------------------------------------------------
    cif_with_cov = (
        "data_complex\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
        "_struct_conn.ptnr1_auth_asym_id\n_struct_conn.ptnr1_auth_seq_id\n_struct_conn.ptnr1_label_atom_id\n"
        "_struct_conn.ptnr2_auth_asym_id\n_struct_conn.ptnr2_auth_seq_id\n_struct_conn.ptnr2_label_atom_id\n"
        "cov1 covale A 797 SG L 1 C12\n"
        "ss1 disulf A 14 SG A 38 SG\n"
    )
    cif_no_cov = "data_complex\n# Boltz-2/Chai-1 export omitting _struct_conn\n"

    cases.extend([
        BenchmarkCase("P1-02-F1", "P1-02", "P1", True, "Rifampicin 25-membered macrocycle torn open to 18.94 A in PDBQT", 0, True, False, True,
                      lambda: bool(audit_ring_closure([("RIF_C30_C58", np.zeros(3), np.array([18.94, 0.0, 0.0]))]))),
        BenchmarkCase("P1-02-F2", "P1-02", "P1", True, "Subtle 2.45 A unclosed macrocycle seam passing coarse clash check", 0, True, True, True,
                      lambda: bool(audit_ring_closure([("CYC_C_N", np.zeros(3), np.array([2.45, 0.0, 0.0]))]))),
        BenchmarkCase("P1-02-F3", "P1-02", "P1", True, "Residual Meeko CG0/G0 dummy glue atoms leaked into downstream structure", 0, True, True, True,
                      lambda: bool(audit_meeko_dummy_atoms(["C1", "CG0", "G0"], ["C", "CG0", "G0"]))),
        BenchmarkCase("P1-02-F4", "P1-02", "P1", True, "Co-folded covalent warhead exported without mmCIF _struct_conn row", 0, True, True, True,
                      lambda: not audit_covalent_cif_export(cif_no_cov, [("A", 797, "SG", "L", 1, "C12")])["passed"]),
        BenchmarkCase("P1-02-C1", "P1-02", "P1", False, "Intact closed macrocycle amide C-N bond (1.34 A)", 0, True, True, True,
                      lambda: bool(audit_ring_closure([("RIF_CLOSED", np.zeros(3), np.array([1.34, 0.0, 0.0]))]))),
        BenchmarkCase("P1-02-C2", "P1-02", "P1", False, "Intact macrocycle C-C closure bond (1.53 A)", 0, True, True, True,
                      lambda: bool(audit_ring_closure([("MAC_CC", np.zeros(3), np.array([1.53, 0.0, 0.0]), 1.53)]))),
        BenchmarkCase("P1-02-C3", "P1-02", "P1", False, "Standard Val/Ile CG1/CG2 gamma carbons (not Meeko glue)", 0, True, True, True,
                      lambda: bool(audit_meeko_dummy_atoms(["CA", "CB", "CG1", "CG2"], ["C", "C", "C", "C"]))),
        BenchmarkCase("P1-02-C4", "P1-02", "P1", False, "Explicit covalent & disulfide _struct_conn mmCIF export", 0, True, True, True,
                      lambda: not audit_covalent_cif_export(cif_with_cov, [("A", 797, "SG", "L", 1, "C12"), ("A", 14, "SG", "A", 38, "SG")])["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-03: Formal charge, electron-spin parity & PDB/SDF charge columns
    # ------------------------------------------------------------------
    pdb_sign_first = "HETATM    1  O1  IBU A   1       1.200   2.300   3.400  1.00 20.00           O-1\n"
    pdb_missing_el = "HETATM    1 CA10 LIG A   1       1.200   2.300   3.400  1.00 20.00              \n"
    pdb_std_charge = "HETATM    1  O1  IBU A   1       1.200   2.300   3.400  1.00 20.00           O1-\n"
    sdf_no_mchg = _make_v2000_sdf([clean_atom_c, clean_atom_n], [bond_12])
    sdf_with_mchg = _make_v2000_sdf([clean_atom_c, clean_atom_n], [bond_12], ["M  CHG  1   2   1"])

    cases.extend([
        BenchmarkCase("P1-03-F1", "P1-03", "P1", True, "Protonated amine (+1, sum_Z=57) forced to Q=0 closed-shell singlet (odd electron singlet breach)", 0, True, True, True,
                      lambda: bool(audit_charge_spin_parity("AMINE_PLUS1", [7, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 8, 8, 6, 1], 0, 1, initial_charges_sum=1.0))),
        BenchmarkCase("P1-03-F2", "P1-03", "P1", True, "PDB cols 79-80 sign-first '-1' triggering RDKit [O-]->[OH2+] inversion", 0, True, True, True,
                      lambda: not audit_pdb_formal_charge_and_element_columns(pdb_sign_first, expected_net_charge=-1)["passed"]),
        BenchmarkCase("P1-03-F3", "P1-03", "P1", True, "PDB missing cols 77-78 transmuting ligand carbon CA10 into Calcium metal", 0, True, True, True,
                      lambda: not audit_pdb_formal_charge_and_element_columns(pdb_missing_el, expected_element_counts={"C": 1})["passed"]),
        BenchmarkCase("P1-03-F4", "P1-03", "P1", True, "Divalent drug (+1/+2) SDF missing M CHG or charge dropped at seam", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(sdf_no_mchg, fmt="sdf", expected_net_charge=1)["passed"]),
        BenchmarkCase("P1-03-C1", "P1-03", "P1", False, "Protonated amine (+1, sum_Z=11 -> 10 even e-) with explicit Q=+1 closed-shell singlet", 0, True, True, True,
                      lambda: bool(audit_charge_spin_parity("NH4_PLUS", [7, 1, 1, 1, 1], 1, 1, initial_charges_sum=1.0))),
        BenchmarkCase("P1-03-C2", "P1-03", "P1", False, "TEMPO radical (sum_Z=85, Q=0 -> 85 odd e-) with doublet spin_multiplicity=2", 0, True, True, True,
                      lambda: bool(audit_charge_spin_parity("TEMPO_RAD", [85], 0, 2, initial_charges_sum=0.0))),
        BenchmarkCase("P1-03-C3", "P1-03", "P1", False, "Standard PDB cols 77-80 ('O1-') preserving carboxylate -1 charge", 0, True, True, True,
                      lambda: not audit_pdb_formal_charge_and_element_columns(pdb_std_charge, expected_net_charge=-1, expected_element_counts={"O": 1})["passed"]),
        BenchmarkCase("P1-03-C4", "P1-03", "P1", False, "V2000 SDF carrying explicit M CHG matching +1 formal charge", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(sdf_with_mchg, fmt="sdf", expected_net_charge=1)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-04: 3D stereochemistry, V3000 CFG=6 erasure, amide planarity & axial chirality
    # ------------------------------------------------------------------
    v3000_bad_cfg = (
        "ibuprofen\n  OpenBabel   3D\n\n  0  0  0     0  0            999 V3000\n"
        "M  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\n"
        "M  V30 1 C 0.0 0.0 0.0 0 CFG=6\nM  V30 2 O 1.4 0.0 0.0 0\n"
        "M  V30 END ATOM\nM  V30 END CTAB\nM  END\n$$$$\n"
    )
    v3000_good_cfg = v3000_bad_cfg.replace("CFG=6", "CFG=2")
    c0 = np.zeros(3)
    p1, p2, p3, p4 = np.array([1.0, 1.0, 1.0]), np.array([1.0, -1.0, -1.0]), np.array([-1.0, 1.0, -1.0]), np.array([-1.0, -1.0, 1.0])
    v_ref = compute_tetrahedral_signed_volume(c0, p1, p2, p3, p4)
    v_mir = compute_tetrahedral_signed_volume(c0, p1 * [1, 1, -1], p2 * [1, 1, -1], p3 * [1, 1, -1], p4 * [1, 1, -1])

    cases.extend([
        BenchmarkCase("P1-04-F1", "P1-04", "P1", True, "OpenBabel V3000 invalid CFG=6 erasing (S)-Ibuprofen stereocenter", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(v3000_bad_cfg, fmt="sdf", expected_chiral_centers=1)["passed"]),
        BenchmarkCase("P1-04-F2", "P1-04", "P1", True, "3D mirror-image tetrahedral inversion (+V -> -V) with intact bond lengths", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("C_CHIRAL", v_ref, v_mir)])[1])),
        BenchmarkCase("P1-04-F3", "P1-04", "P1", True, "Pyramidalized non-planar peptide amide bond (out-of-plane 0.85 A)", 0, True, True, True,
                      lambda: bool(audit_amide_planarity([("PEP_1", np.array([-1.4, 0, 0]), np.zeros(3), np.array([0.6, 1.1, 0]), np.array([0.7, -1.1, 0.85]))]))),
        BenchmarkCase("P1-04-F4", "P1-04", "P1", True, "Planarized tetrahedral collapse (signed volume ~ 0.002 A^3)", 0, True, False, True,
                      lambda: bool(compare_chiral_volumes([("C_FLAT", v_ref, 0.002)])[1])),
        BenchmarkCase("P1-04-C1", "P1-04", "P1", False, "Valid V3000 CFG=2 tetrahedral parity preserved across roundtrip", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(v3000_good_cfg, fmt="sdf", expected_chiral_centers=1)["passed"]),
        BenchmarkCase("P1-04-C2", "P1-04", "P1", False, "Preserved 3D tetrahedral signed volume under thermal jitter", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("C_CHIRAL", v_ref, v_ref * 0.96)])[1])),
        BenchmarkCase("P1-04-C3", "P1-04", "P1", False, "Planar trans peptide amide bond", 0, True, True, True,
                      lambda: bool(audit_amide_planarity([("PEP_OK", np.array([-1.4, 0, 0]), np.zeros(3), np.array([0.6, 1.1, 0]), np.array([0.7, -1.1, 0.02]))]))),
        BenchmarkCase("P1-04-C4", "P1-04", "P1", False, "Achiral V3000 ligand with zero expected stereocenters", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(v3000_good_cfg.replace(" CFG=2", ""), fmt="sdf", expected_chiral_centers=0)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-05: PDB auth_seq_id vs mmCIF label_seq_id & silent ligand/chain drop
    # ------------------------------------------------------------------
    pdb_res = [("A", 25 + i) for i in range(20)]
    cif_auth = [("A", 25 + i) for i in range(20)]
    cif_lbl = [("A", 1 + i) for i in range(20)]
    aligned_res = [("A", 1 + i) for i in range(20)]
    pdb_overflow = "ATOM      1  CA  ALA AA  10      11.200  12.300  13.400  1.00 20.00           C\n"
    pdb_aligned = "ATOM      1  CA  ALA A  10      11.200  12.300  13.400  1.00 20.00           C\n"

    cases.extend([
        BenchmarkCase("P1-05-F1", "P1-05", "P1", True, "RFdiffusion3 PDB auth_seq_id (25..35) vs mmCIF label_seq_id (1..20) 17.6 A epitope shift", 0, True, True, True,
                      lambda: not audit_cif_vs_pdb_residue_indexing(pdb_res, cif_auth, cif_lbl, ("A", 25, 35))["passed"]),
        BenchmarkCase("P1-05-F2", "P1-05", "P1", True, "Engine 1-based index supplied raw PDB auth_seq_id=[30, 34] instead of [6, 10]", 0, True, True, True,
                      lambda: bool(audit_residue_index_mapping([30, 34], list(range(25, 45)), [30, 34], engine_is_one_based_array_index=True))),
        BenchmarkCase("P1-05-F3", "P1-05", "P1", True, "LigandMPNN silent erasure of all 28 ligand heavy atoms (28 -> 0)", 0, True, True, True,
                      lambda: audit_ligandmpnn_nonzero_ligand(28, 0) is not None),
        BenchmarkCase("P1-05-F4", "P1-05", "P1", True, "2-char mmCIF chain ID ('AA') shifting fixed-width PDB coordinate columns right by +1", 0, True, False, True,
                      lambda: not audit_pdb_formal_charge_and_element_columns(pdb_overflow)["passed"]),
        BenchmarkCase("P1-05-C1", "P1-05", "P1", False, "Aligned 1-based auth_seq_id and label_seq_id contig selection", 0, True, True, True,
                      lambda: not audit_cif_vs_pdb_residue_indexing(aligned_res, aligned_res, aligned_res, ("A", 5, 12))["passed"]),
        BenchmarkCase("P1-05-C2", "P1-05", "P1", False, "Explicitly mapped 1-based hotspot array indices [6, 10] for auth [30, 34]", 0, True, True, True,
                      lambda: bool(audit_residue_index_mapping([30, 34], list(range(25, 45)), [6, 10], engine_is_one_based_array_index=True))),
        BenchmarkCase("P1-05-C3", "P1-05", "P1", False, "Intact 28/28 ligand heavy atoms retained in pocket design context", 0, True, True, True,
                      lambda: audit_ligandmpnn_nonzero_ligand(28, 28) is not None),
        BenchmarkCase("P1-05-C4", "P1-05", "P1", False, "Properly aligned 80-col PDB ATOM record", 0, True, True, True,
                      lambda: not audit_pdb_formal_charge_and_element_columns(pdb_aligned)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-06: Force-field topology CMAP flattening & MOL2 element transmutation
    # ------------------------------------------------------------------
    top_flat_cmap = (
        "[ cmaptypes ]\nC N XC C N 1 24 24\\\n 0.0 0.1 0.2\n"
        "[ moleculetype ]\nProt 3\n[ atoms ]\n"
        "1 C 1 ALA C 1 0.5 12.0\n2 N 2 GLY N 2 -0.4 14.0\n3 XC 2 GLY CA 3 0.1 12.0\n"
        "4 C 2 GLY C 4 0.5 12.0\n5 N 3 LEU N 5 -0.4 14.0\n6 XC 3 LEU CA 6 0.1 12.0\n"
        "7 C 3 LEU C 7 0.5 12.0\n8 N 4 VAL N 8 -0.4 14.0\n"
        "[ cmap ]\n1 2 3 4 5 1\n4 5 6 7 8 1\n"
    )
    top_split_cmap = (
        "[ cmaptypes ]\nC N XC_GLY C N 1 24 24\\\n 0.0 0.1 0.2\nC N XC_LEU C N 1 24 24\\\n 0.3 0.2 0.1\n"
        "[ moleculetype ]\nProt 3\n[ atoms ]\n"
        "1 C 1 ALA C 1 0.5 12.0\n2 N 2 GLY N 2 -0.4 14.0\n3 XC_GLY 2 GLY CA 3 0.1 12.0\n"
        "4 C 2 GLY C 4 0.5 12.0\n5 N 3 LEU N 5 -0.4 14.0\n6 XC_LEU 3 LEU CA 6 0.1 12.0\n"
        "7 C 3 LEU C 7 0.5 12.0\n8 N 4 VAL N 8 -0.4 14.0\n"
        "[ cmap ]\n1 2 3 4 5 1\n4 5 6 7 8 1\n"
    )
    top_charmm_shared = (
        "[ cmaptypes ]\nC NH1 CT1 C NH1 1 24 24\\\n 0.0 0.1\n"
        "[ moleculetype ]\nProt 3\n[ atoms ]\n"
        "1 C 1 ALA C 1 0.5 12.0\n2 NH1 2 LEU N 2 -0.4 14.0\n3 CT1 2 LEU CA 3 0.1 12.0\n"
        "4 C 2 LEU C 4 0.5 12.0\n5 NH1 3 VAL N 5 -0.4 14.0\n6 CT1 3 VAL CA 6 0.1 12.0\n"
        "7 C 3 VAL C 7 0.5 12.0\n8 NH1 4 SER N 8 -0.4 14.0\n"
        "[ cmap ]\n1 2 3 4 5 1\n4 5 6 7 8 1\n"
    )
    mol2_tleap_trunc = "@<TRIPOS>MOLECULE\nsertraline\n@<TRIPOS>ATOM\n1 C1 0.0 0.0 0.0 C 1 LIG 0.00\n2 CL1 1.7 0.0 0.0 C 1 LIG 0.00\n"
    mol2_gaff2_metal = "@<TRIPOS>MOLECULE\napap\n@<TRIPOS>ATOM\n1 C1 0.0 0.0 0.0 ca 1 LIG 0.00\n2 H1 1.0 0.0 0.0 ho 1 LIG 0.00\n"
    mol2_clean_sybyl = "@<TRIPOS>MOLECULE\nsertraline\n@<TRIPOS>ATOM\n1 C1 0.0 0.0 0.0 C.ar 1 LIG 0.05\n2 CL1 1.7 0.0 0.0 Cl 1 LIG -0.05\n"

    cases.extend([
        BenchmarkCase("P1-06-F1", "P1-06", "P1", True, "ParmEd flattening ff19SB GLY and LEU onto single shared CMAP grid (+16.1 kcal/mol)", 0, True, True, True,
                      lambda: not audit_gromacs_topology_cmap(top_flat_cmap, force_field="ff19sb")["passed"]),
        BenchmarkCase("P1-06-F2", "P1-06", "P1", True, "tleap saveMol2 truncating 2-letter Cl -> C (Sertraline C17H17Cl2N -> C19H17N)", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(mol2_tleap_trunc, fmt="mol2", expected_element_counts={"C": 1, "CL": 1})["passed"]),
        BenchmarkCase("P1-06-F3", "P1-06", "P1", True, "GAFF2 lowercase atom types (ca, ho) transmuted to Ca/Ho metals by case-insensitive parser", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(mol2_gaff2_metal, fmt="mol2")["passed"]),
        BenchmarkCase("P1-06-F4", "P1-06", "P1", True, "parmchk2 -p gaff.dat -s 2 silently leaving gaff_set=0 (GAFF1 empirical fallback)", 0, True, True, True,
                      lambda: not audit_parmchk2_cli_flags(["parmchk2", "-i", "lig.mol2", "-f", "mol2", "-p", "gaff2.dat", "-s", "2"])["passed"]),
        BenchmarkCase("P1-06-C1", "P1-06", "P1", False, "Restored ff19SB topology with residue-specific GLY and LEU CMAP keys", 0, True, True, True,
                      lambda: not audit_gromacs_topology_cmap(top_split_cmap, force_field="ff19sb")["passed"]),
        BenchmarkCase("P1-06-C2", "P1-06", "P1", False, "CHARMM36 legitimately sharing main-chain CMAP across non-GLY/PRO LEU and VAL", 0, True, True, True,
                      lambda: not audit_gromacs_topology_cmap(top_charmm_shared, force_field="charmm36")["passed"]),
        BenchmarkCase("P1-06-C3", "P1-06", "P1", False, "Clean Sybyl MOL2 preserving Cl stoichiometry and 0.00 net charge", 0, True, True, True,
                      lambda: not audit_mol_v3000_and_mol2_hygiene(mol2_clean_sybyl, fmt="mol2", expected_net_charge=0, expected_element_counts={"C": 1, "CL": 1})["passed"]),
        BenchmarkCase("P1-06-C4", "P1-06", "P1", False, "Safe numeric parmchk2 -s 2 invocation without -p override", 0, True, True, True,
                      lambda: not audit_parmchk2_cli_flags(["parmchk2", "-i", "lig.mol2", "-f", "mol2", "-s", "2"])["passed"]),
    ])

    # ------------------------------------------------------------------
    # P2-01: Two-stage pose-to-affinity consistency (Boltz-2 chirality/pose resampling)
    # ------------------------------------------------------------------
    pose_lock = DualStagePoseLock(max_ligand_rmsd_A=2.0)
    xyz_s1 = np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.1, 1.2, 0.0], [2.1, -1.2, 0.0]])
    xyz_s2_drift = xyz_s1 + np.array([3.6, -2.1, 1.5])
    xyz_s2_symflip = np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.1, -1.2, 0.0], [2.1, 1.2, 0.0]])

    cases.extend([
        BenchmarkCase("P2-01-F1", "P2-01", "P2", True, "Stage-2 affinity module flipping Stage-1 (S)-eutomer back to (R)-distomer", 0, True, True, True,
                      lambda: not audit_stage1_stage2_consistency({"C7": "S"}, {"C7": "R"}, ligand_rmsd_A=1.35)["passed"]),
        BenchmarkCase("P2-01-F2", "P2-01", "P2", True, "Stage-2 affinity resampling drifting 4.43 A out of Stage-1 binding mode", 0, True, True, True,
                      lambda: pose_lock.audit(xyz_s1, xyz_s2_drift) is not None),
        BenchmarkCase("P2-01-F3", "P2-01", "P2", True, "Dual-stage double fault: simultaneous E->Z double-bond flip and 2.8 A pose shift", 0, True, True, True,
                      lambda: not audit_stage1_stage2_consistency({"C3=C4": "E"}, {"C3=C4": "Z"}, ligand_rmsd_A=2.8)["passed"]),
        BenchmarkCase("P2-01-F4", "P2-01", "P2", True, "Stage-2 dropping second covalently bound ligand fragment from manifest", 0, True, True, True,
                      lambda: not audit_stage1_stage2_consistency({"LIG": "S", "COF": "R"}, {"LIG": "S"}, ligand_rmsd_A=0.4)["passed"]),
        BenchmarkCase("P2-01-C1", "P2-01", "P2", False, "Locked Stage-1 pose fed directly to Stage-2 affinity scoring (0.00 A, S==S)", 0, True, True, True,
                      lambda: not audit_stage1_stage2_consistency({"C7": "S"}, {"C7": "S"}, ligand_rmsd_A=0.0)["passed"]),
        BenchmarkCase("P2-01-C2", "P2-01", "P2", False, "Consistent Stage-1/Stage-2 pose within thermal 0.65 A RMSD", 0, True, True, True,
                      lambda: not audit_stage1_stage2_consistency({"C7": "R", "C9": "S"}, {"C7": "R", "C9": "S"}, ligand_rmsd_A=0.65)["passed"]),
        BenchmarkCase("P2-01-C3", "P2-01", "P2", False, "180-deg symmetric carboxylate/phenyl flip with 0.00 A symmetry-corrected RMSD", 0, True, True, True,
                      lambda: pose_lock.audit(xyz_s1, xyz_s2_symflip, automorphisms=[[0, 1, 2, 3], [0, 1, 3, 2]]) is not None),
        BenchmarkCase("P2-01-C4", "P2-01", "P2", False, "Sub-Angstrom conformer relaxation preserving exact stereochemical manifest", 0, True, True, True,
                      lambda: pose_lock.audit(xyz_s1, xyz_s1 + 0.15) is not None),
    ])

    # ------------------------------------------------------------------
    # P2-02: Metalloprotein & Heme cofactor presence and affinity pair-mask
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("P2-02-F1", "P2-02", "P2", True, "3NXU iNOS docked/co-folded without HEM cofactor (ligand collapses 4.41 A into porphyrin void)", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["HEM"], ["PROT", "LIG"], direct_cofactor_ligand_pairs=0)["passed"]),
        BenchmarkCase("P2-02-F2", "P2-02", "P2", True, "HEM present in structure but zeroed out in affinity pair-mask (0 direct pairs)", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["HEM"], ["PROT", "HEM", "LIG"], direct_cofactor_ligand_pairs=0)["passed"]),
        BenchmarkCase("P2-02-F3", "P2-02", "P2", True, "Binuclear Zn2+ metallo-beta-lactamase missing second catalytic ZN ion (1 of 2 present)", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["ZN", "ZN"], ["PROT", "ZN", "LIG"], direct_cofactor_ligand_pairs=12)["passed"]),
        BenchmarkCase("P2-02-F4", "P2-02", "P2", True, "Mg2+-ATP kinase complex scored with unverified cofactor affinity mask (None)", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["MG"], ["PROT", "MG", "LIG"], direct_cofactor_ligand_pairs=None)["passed"]),
        BenchmarkCase("P2-02-C1", "P2-02", "P2", False, "3NXU iNOS retaining HEM with 44 active cofactor-ligand pair interactions", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["HEM"], ["PROT", "HEM", "LIG"], direct_cofactor_ligand_pairs=44)["passed"]),
        BenchmarkCase("P2-02-C2", "P2-02", "P2", False, "Binuclear Zn2+ enzyme retaining both ZN ions and active pair mask", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["ZN", "ZN"], ["PROT", "ZN", "ZN", "LIG"], direct_cofactor_ligand_pairs=28)["passed"]),
        BenchmarkCase("P2-02-C3", "P2-02", "P2", False, "Apo-valid non-metalloenzyme pocket requiring zero cofactors", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask([], ["PROT", "LIG"], direct_cofactor_ligand_pairs=0)["passed"]),
        BenchmarkCase("P2-02-C4", "P2-02", "P2", False, "Cytochrome P450 retaining HEM + Fe coordination mask", 0, True, True, True,
                      lambda: not audit_cofactor_and_affinity_mask(["HEM"], ["CYP", "HEM", "SUB"], direct_cofactor_ligand_pairs=52)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P2-03: Reference-aware stereoisomer & native-contact retention vs reference-free blindspots
    # ------------------------------------------------------------------
    contact_probe = ContactRetentionProbe(min_retention=0.70)
    ref_73 = [f"RES_{i}" for i in range(73)]

    cases.extend([
        BenchmarkCase("P2-03-F1", "P2-03", "P2", True, "Mirror-image enantiomer passing PoseBusters --mol (100% bond/angle pass) but wrong CIP", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("DRUG_C1", +2.41, -2.39)])[1])),
        BenchmarkCase("P2-03-F2", "P2-03", "P2", True, "Epimerized diastereomer (1 of 3 centers inverted) passing local clash check", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("C1", +2.2, +2.1), ("C2", -1.9, +1.85), ("C3", +2.0, +2.05)])[1])),
        BenchmarkCase("P2-03-F3", "P2-03", "P2", True, "Antibody slipped to wrong epitope (0/73 native contacts, 55 novel decoy contacts, pLDDT=85.6)", 0, True, True, True,
                      lambda: contact_probe.audit(ref_73, [f"DECOY_{i}" for i in range(55)]) is not None),
        BenchmarkCase("P2-03-F4", "P2-03", "P2", True, "Partial kinase hinge detachment retaining only 22/73 (30.1%) native contacts", 0, True, True, True,
                      lambda: contact_probe.audit(ref_73, ref_73[:22]) is not None),
        BenchmarkCase("P2-03-C1", "P2-03", "P2", False, "Exact 3-stereocenter active eutomer matching template volumes", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("C1", +2.2, +2.15), ("C2", -1.9, -1.92), ("C3", +2.0, +1.98)])[1])),
        BenchmarkCase("P2-03-C2", "P2-03", "P2", False, "1AHW FP32 complex retaining 64/73 (87.7%) native epitope contacts", 0, True, True, True,
                      lambda: contact_probe.audit(ref_73, ref_73[:64]) is not None),
        BenchmarkCase("P2-03-C3", "P2-03", "P2", False, "High-affinity binder retaining 73/73 native contacts plus 5 auxiliary contacts", 0, True, True, True,
                      lambda: contact_probe.audit(ref_73, ref_73 + ["AUX_1", "AUX_2"]) is not None),
        BenchmarkCase("P2-03-C4", "P2-03", "P2", False, "Single-stereocenter ligand preserving signed volume (+2.35 vs +2.31 A^3)", 0, True, True, True,
                      lambda: bool(compare_chiral_volumes([("C1", +2.35, +2.31)])[1])),
    ])

    # ------------------------------------------------------------------
    # P2-04: PAE/ipSAE token-mask alignment, CIF/CSV sample desync & multi-chain binder spec
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("P2-04-F1", "P2-04", "P2", True, "ipSAE 160-line modified-residue token expansion desync (PAE=412 vs mask=398)", 0, True, True, True,
                      lambda: audit_ipsae_token_mask_alignment(412, 398) is not None),
        BenchmarkCase("P2-04-F2", "P2-04", "P2", True, "BindCraft multi-chain target (A,B)+binder C configured as 'A_B' counting 766 intra-target contacts", 0, True, True, True,
                      lambda: audit_multichain_binder_assignment(["A", "B"], "C", "A_B") is not None),
        BenchmarkCase("P2-04-F3", "P2-04", "P2", True, "BoltzGen exported CIF from sample_0 while CSV reports affinity/pLDDT of sample_3", 0, True, True, True,
                      lambda: bool(audit_sample_index_alignment([("design_01", 0, 3)]))),
        BenchmarkCase("P2-04-F4", "P2-04", "P2", True, "Exported CIF B-factor column populated from sample[0] instead of best_idx pLDDT", 0, True, True, True,
                      lambda: audit_bfactor_coordinate_alignment("design_02", [0.62, 0.58, 0.61], [0.89, 0.91, 0.88]) is not None),
        BenchmarkCase("P2-04-C1", "P2-04", "P2", False, "Token-aligned PAE matrix and chain mask (412 == 412)", 0, True, True, True,
                      lambda: audit_ipsae_token_mask_alignment(412, 412) is not None),
        BenchmarkCase("P2-04-C2", "P2-04", "P2", False, "Disjoint heterodimer target vs binder interface specification 'AB_C'", 0, True, True, True,
                      lambda: audit_multichain_binder_assignment(["A", "B"], "C", "AB_C") is not None),
        BenchmarkCase("P2-04-C3", "P2-04", "P2", False, "Synchronized CIF and CSV sample indices across batch", 0, True, True, True,
                      lambda: bool(audit_sample_index_alignment([("d1", 2, 2), ("d2", 4, 4)]))),
        BenchmarkCase("P2-04-C4", "P2-04", "P2", False, "CIF B-factor column matching selected sample pLDDT within 1e-4", 0, True, True, True,
                      lambda: audit_bfactor_coordinate_alignment("d1", [0.8901, 0.9102], [0.8900, 0.9100]) is not None),
    ])

    # ------------------------------------------------------------------
    # P2-05: Alchemical RBFE atom-mapping chirality, duplicate torsion drop & u_nk overlap
    # ------------------------------------------------------------------
    lam_ok = np.linspace(0.0, 1.0, 12)
    rng = np.random.default_rng(20261230)
    unk_ok = rng.normal(loc=0.0, scale=1.2, size=(40, 12))
    unk_gap = unk_ok.copy()
    unk_gap[:, 6:] += 120.0  # >85 kT phase-space disconnect / FP32 exp(-du) underflow
    unk_nan = unk_ok.copy()
    unk_nan[15, 4] = np.nan

    cases.extend([
        BenchmarkCase("P2-05-F1", "P2-05", "P2", True, "2D Lomap/OpenFE atom map matching opposite 3D enantiomer (+2.3 -> -2.2 A^3)", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_ok, mapped_chiral_volume_pairs=[("C_MAP_4", +2.3, -2.2)])["passed"]),
        BenchmarkCase("P2-05-F2", "P2-05", "P2", True, "OpenFE HybridTopologyFactory dict key overwriting duplicate core torsion (14 -> 13 terms)", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_ok, expected_core_torsions=14, observed_core_torsions=13)["passed"]),
        BenchmarkCase("P2-05-F3", "P2-05", "P2", True, "Non-monotonic disordered lambda windows [0.0, 0.2, 0.15, ...] corrupting TI integration", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene([0.0, 0.2, 0.15, 0.4, 0.6, 0.8, 1.0], unk_ok[:, :7])["passed"]),
        BenchmarkCase("P2-05-F4", "P2-05", "P2", True, "120 kT alchemical phase-space disconnect causing silent FP32 exp(-du) underflow in MBAR", 0, True, True, False,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_gap)["passed"]),
        BenchmarkCase("P2-05-C1", "P2-05", "P2", False, "3D chirality-preserving RBFE atom map with well-overlapped 12-window u_nk", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_ok, mapped_chiral_volume_pairs=[("C_MAP_4", +2.3, +2.25)], expected_core_torsions=14, observed_core_torsions=14)["passed"]),
        BenchmarkCase("P2-05-C2", "P2-05", "P2", False, "16-window monotonic lambda schedule [0..1] with dense neighbor overlap", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(np.linspace(0.0, 1.0, 16), rng.normal(0, 0.8, (50, 16)))["passed"]),
        BenchmarkCase("P2-05-C3", "P2-05", "P2", False, "Achiral R-group perturbation preserving all 22 core periodic torsions", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_ok, expected_core_torsions=22, observed_core_torsions=22)["passed"]),
        BenchmarkCase("P2-05-C4", "P2-05", "P2", False, "Dual-stereocenter congeneric pair preserving both tetrahedral volumes", 0, True, True, True,
                      lambda: not audit_alchemical_fep_hygiene(lam_ok, unk_ok, mapped_chiral_volume_pairs=[("C1", +2.1, +2.05), ("C2", -1.8, -1.84)])["passed"]),
    ])

    # ------------------------------------------------------------------
    # P3-01: Batch-order & padding-mask invariance (Sofosbuvir 10.4 A jump, MLIP padding leak)
    # ------------------------------------------------------------------
    sof_solo = {"sofosbuvir": np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.2, 1.3, 0.0]])}
    sof_batch_jump = {"sofosbuvir": sof_solo["sofosbuvir"] + np.array([10.36, 0.0, 0.0])}
    rf3_rev_jump = {"remdesivir": sof_solo["sofosbuvir"] + np.array([0.0, -18.27, 0.0])}
    mlip_pad_leak = {"mol_a": -412.5500, "mol_b": -318.1200}
    mlip_pad_shifted = {"mol_a": -412.5500, "mol_b": -317.6800}  # 0.44 kcal/mol padding mask leak

    cases.extend([
        BenchmarkCase("P3-01-F1", "P3-01", "P3", True, "Boltz-2 Sofosbuvir jumping 10.36 A when queued behind larger drug in same batch", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(sof_solo, sof_batch_jump)["passed"]),
        BenchmarkCase("P3-01-F2", "P3-01", "P3", True, "RoseTTAFold-3 18.27 A coordinate shift under forward vs reversed batch order", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance({"remdesivir": sof_solo["sofosbuvir"]}, rf3_rev_jump)["passed"]),
        BenchmarkCase("P3-01-F3", "P3-01", "P3", True, "Batched MLIP/GNN padding-atom attention leak shifting conformer energy by 0.44 kcal/mol", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(mlip_pad_leak, mlip_pad_shifted)["passed"]),
        BenchmarkCase("P3-01-F4", "P3-01", "P3", True, "Silent batch truncation dropping trailing molecule without raising error", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(mlip_pad_leak, {"mol_a": -412.5500})["passed"]),
        BenchmarkCase("P3-01-C1", "P3-01", "P3", False, "Per-input seed-isolated co-folding batch matching solo coordinates (0.000 A)", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(sof_solo, sof_solo)["passed"]),
        BenchmarkCase("P3-01-C2", "P3-01", "P3", False, "Properly masked batched MLIP matching solo energies within 1e-6 kcal/mol", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(mlip_pad_leak, {"mol_a": -412.5500004, "mol_b": -318.1199998})["passed"]),
        BenchmarkCase("P3-01-C3", "P3-01", "P3", False, "Forward vs reversed batch invariance within 0.002 A numerical tolerance", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance(sof_solo, {"sofosbuvir": sof_solo["sofosbuvir"] + 0.001})["passed"]),
        BenchmarkCase("P3-01-C4", "P3-01", "P3", False, "Multi-item screening batch preserving all item keys and scores identically", 0, True, True, True,
                      lambda: not audit_batch_and_padding_invariance({"a": -8.1, "b": -7.4, "c": -9.2}, {"a": -8.1, "b": -7.4, "c": -9.2})["passed"]),
    ])

    # ------------------------------------------------------------------
    # P3-02: Multi-thread OpenMP/atomic docking ranking determinism
    # ------------------------------------------------------------------
    m_race = build_docking_manifest("Uni-Dock", "1.2.0", ["lig1", "lig2", "lig3"], seed=12011, batch_size=64, omp_num_threads=6)
    m_lock = build_docking_manifest("Uni-Dock", "1.2.0", ["lig1", "lig2", "lig3"], seed=12011, batch_size=64, omp_num_threads=1)
    scores_r1 = {"lig1": -9.42, "lig2": -8.85, "lig3": -8.10}
    scores_r2_shuf = {"lig1": -8.61, "lig2": -9.15, "lig3": -8.10}
    scores_r2_drop = {"lig1": -9.42, "lig2": None, "lig3": -8.10}

    cases.extend([
        BenchmarkCase("P3-02-F1", "P3-02", "P3", True, "Uni-Dock OMP_NUM_THREADS=6 race shuffling Top-1 hit and shifting affinity by 0.81 kcal/mol", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(m_race, scores_r1, scores_r2_shuf))),
        BenchmarkCase("P3-02-F2", "P3-02", "P3", True, "Unlocked Uni-Dock multi-thread configuration (OMP=8) exposing main.cpp queue race", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(
                          build_docking_manifest("Uni-Dock", "1.2.0", ["lig1"], seed=42, batch_size=32, omp_num_threads=8),
                          {"lig1": -8.0}, {"lig1": -8.0}))),
        BenchmarkCase("P3-02-F3", "P3-02", "P3", True, "Silent docked-ligand drop (None score) on replay under concurrent GPU contention", 0, True, True, False,
                      lambda: bool(audit_docking_reproducibility(m_lock, scores_r1, scores_r2_drop))),
        BenchmarkCase("P3-02-F4", "P3-02", "P3", True, "Single-thread manifest still showing 0.35 kcal/mol non-deterministic unzeroed buffer drift", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(m_lock, {"lig1": -9.42, "lig2": -8.85, "lig3": -8.10}, {"lig1": -9.07, "lig2": -8.85, "lig3": -8.10}))),
        BenchmarkCase("P3-02-C1", "P3-02", "P3", False, "Locked OMP_NUM_THREADS=1 + SHA-256 sorted manifest with 100% bit-reproducible scores", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(m_lock, scores_r1, scores_r1)),
                      lambda: not bool(audit_docking_reproducibility(m_lock, scores_r1, scores_r1))),
        BenchmarkCase("P3-02-C2", "P3-02", "P3", False, "4x NVIDIA MPS single-thread worker shard reproducing exact scores across replays", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(m_lock, scores_r1, {"lig1": -9.4200, "lig2": -8.8500, "lig3": -8.1000}))),
        BenchmarkCase("P3-02-C3", "P3-02", "P3", False, "Deterministic single-ligand redocking control (OMP=1)", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(
                          build_docking_manifest("AutoDock-Vina", "1.2.7", ["3htb_lig"], seed=2026, batch_size=1, omp_num_threads=1),
                          {"3htb_lig": -10.12}, {"3htb_lig": -10.12}))),
        BenchmarkCase("P3-02-C4", "P3-02", "P3", False, "AutoDock Vina CPU multi-thread control with bit-identical scores (no Uni-Dock queue race)", 0, True, True, True,
                      lambda: bool(audit_docking_reproducibility(
                          build_docking_manifest("AutoDock-Vina", "1.2.7", ["a", "b", "c"], seed=1, batch_size=8, omp_num_threads=4),
                          {"a": -8.1, "b": -7.5, "c": -9.0}, {"a": -8.1, "b": -7.5, "c": -9.0}))),
    ])

    # ------------------------------------------------------------------
    # P3-03: Stateful calculator charge/spin carry-over, CUDA stream & parmchk2 ASLR string flag
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("P3-03-F1", "P3-03", "P3", True, "AIMNet2ASE calculator reused from +1 cation to -1 anion without reset (+129 kcal/mol error)", 0, True, True, True,
                      lambda: not audit_mlip_calculator_state(prev_charge=1, next_charge=-1, calculator_reused=True, explicit_reset=False)["passed"]),
        BenchmarkCase("P3-03-F2", "P3-03", "P3", True, "GPU4PySCF SCF on default stream + nuclear gradient on non-blocking CUDA stream (275x force error)", 0, True, True, True,
                      lambda: not audit_qm_stream_policy("default", "nonblocking")["passed"]),
        BenchmarkCase("P3-03-F3", "P3-03", "P3", True, "AmberTools parmchk2 -s gaff2 triggering 5-byte stack buffer ASLR collision (25% GAFF1 fallback)", 0, True, True, True,
                      lambda: not audit_parmchk2_cli_flags(["parmchk2", "-i", "d.mol2", "-f", "mol2", "-s", "gaff2"])["passed"]),
        BenchmarkCase("P3-03-F4", "P3-03", "P3", True, "First-use anionic drug (-1) evaluated without explicit calculator charge initialization", 0, True, True, True,
                      lambda: not audit_mlip_calculator_state(prev_charge=None, next_charge=-1, calculator_reused=False, explicit_reset=False)["passed"]),
        BenchmarkCase("P3-03-C1", "P3-03", "P3", False, "Calculator explicitly reset (set_charge / do_reset) between +1 and -1 states", 0, True, True, True,
                      lambda: not audit_mlip_calculator_state(prev_charge=1, next_charge=-1, calculator_reused=True, explicit_reset=True)["passed"]),
        BenchmarkCase("P3-03-C2", "P3-03", "P3", False, "Synchronized default CUDA stream for both DFT SCF and nuclear gradient", 0, True, True, True,
                      lambda: not audit_qm_stream_policy("default", "default")["passed"]),
        BenchmarkCase("P3-03-C3", "P3-03", "P3", False, "Explicit numeric parmchk2 -s 2 bypassing 5-byte lowerstr[5] stack buffer hazard", 0, True, True, True,
                      lambda: not audit_parmchk2_cli_flags(["parmchk2", "-i", "d.mol2", "-f", "mol2", "-s", "2"])["passed"]),
        BenchmarkCase("P3-03-C4", "P3-03", "P3", False, "Fresh calculator instance with explicit spin=2 NSE configuration for doublet radical", 0, True, True, True,
                      lambda: not audit_mlip_calculator_state(prev_charge=None, next_charge=0, calculator_reused=False, explicit_reset=True, next_spin=2, is_nse=True)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P3-04: MD HMR + gen-vel 618 K thermal shock, auto-PME grid split & union-min illusion
    # ------------------------------------------------------------------
    mdp_hmr_shock = "integrator = md\nmass-repartition-factor = 3.0\ngen-vel = yes\ncoulombtype = PME\nmdrun = -notunepme\n"
    mdp_safe = "integrator = md\nmass-repartition-factor = 1.0\ngen-vel = yes\ncoulombtype = PME\nmdrun = -notunepme\n"
    traj_illusion = {
        "CORE_ASP81": [3.2] * 10 + [8.5] * 30,
        "CORE_LYS53": [3.5] * 10 + [9.1] * 30,
        "RIM_LEU140": [3.8] * 40,  # Peripheral rim contact creates 100% union-min occupancy illusion!
    }
    traj_bound = {
        "CORE_ASP81": [3.1] * 40,
        "CORE_LYS53": [3.4] * 40,
        "RIM_LEU140": [5.2] * 40,
    }

    cases.extend([
        BenchmarkCase("P3-04-F1", "P3-04", "P3", True, "GROMACS mass-repartition-factor=3 + gen-vel=yes launching solvated MD at 618 K", 0, True, True, True,
                      lambda: not audit_gromacs_mdp_hmr(mdp_hmr_shock)["passed"]),
        BenchmarkCase("P3-04-F2", "P3-04", "P3", True, "Concurrent GROMACS replicas splitting into 4 PME grids (52^3..72^3) under default -tunepme", 0, True, True, True,
                      lambda: check_pme_grid_homogeneity([(64, 64, 64), (60, 60, 60), (72, 72, 72)]) is not None),
        BenchmarkCase("P3-04-F3", "P3-04", "P3", True, "MD launched from off-pocket t=0 pose (0/3 catalytic core contacts within 4.5 A)", 0, True, True, True,
                      lambda: check_t0_core_gate({"ASP81": 7.8, "LYS53": 8.4, "GLU99": 9.1}, ["ASP81", "LYS53", "GLU99"])[1] is not None),
        BenchmarkCase("P3-04-F4", "P3-04", "P3", True, "Unbound ligand hanging on peripheral rim residue (100% naive union-min occupancy, 0/2 core bound)", 0, True, True, True,
                      lambda: bool(audit_pocket_occupancy_periodic(traj_illusion, ["CORE_ASP81", "CORE_LYS53"])[1])),
        BenchmarkCase("P3-04-C1", "P3-04", "P3", False, "Pre-repartitioned topology with 300 K velocity generation and locked -notunepme", 0, True, True, True,
                      lambda: not audit_gromacs_mdp_hmr(mdp_safe)["passed"]),
        BenchmarkCase("P3-04-C2", "P3-04", "P3", False, "Homogeneous (64, 64, 64) PME grid and 1.000 nm rcoulomb across all MD replicas", 0, True, True, True,
                      lambda: check_pme_grid_homogeneity([(64, 64, 64), (64, 64, 64)], replica_rcoulomb_nm=[1.0, 1.0]) is not None),
        BenchmarkCase("P3-04-C3", "P3-04", "P3", False, "Verified t=0 pocket engagement contacting 3/3 catalytic core residues", 0, True, True, True,
                      lambda: check_t0_core_gate({"ASP81": 2.9, "LYS53": 3.4, "GLU99": 3.8}, ["ASP81", "LYS53", "GLU99"])[1] is not None),
        BenchmarkCase("P3-04-C4", "P3-04", "P3", False, "True core-bound MD trajectory sustaining >=50% occupancy across both catalytic residues", 0, True, True, True,
                      lambda: bool(audit_pocket_occupancy_periodic(traj_bound, ["CORE_ASP81", "CORE_LYS53"])[1])),
    ])

    # ------------------------------------------------------------------
    # P4-01: Solvated MLIP/QM dynamic range N_crit & FP64-E0 split readout
    # ------------------------------------------------------------------
    z_solv = [6] * 30 + [1] * 640 + [8] * 300  # 970-atom solvated drug (~ -24,000 eV total E0)
    e0_tbl = {1: -13.6, 6: -1029.5, 8: -2041.8}
    inter_ev = np.full(len(z_solv), -0.042, dtype=np.float64)

    def _verify_split_remediation() -> bool:
        exact = sum(e0_tbl[z] for z in z_solv) + float(np.sum(inter_ev))
        split_val = fp64_e0_energy_combine(z_solv, e0_tbl, inter_ev.astype(np.float32))
        return abs(split_val - exact) * 23.0605 < 0.05  # < 0.05 kcal/mol error vs 1.44 kcal/mol FP32 staircase!

    cases.extend([
        BenchmarkCase("P4-01-F1", "P4-01", "P4", True, "MACE-OFF23 FP32 total energy on 970-atom solvated drug exceeding N_crit (1.44 kcal/mol ULP step)", 0, True, True, True,
                      lambda: not predict_ncrit_boundary("fp32", mean_e0_kcal_per_atom=14000.0, n_atoms=970, eps_kcal_mol=1.0)["passed"],
                      _verify_split_remediation),
        BenchmarkCase("P4-01-F2", "P4-01", "P4", True, "Inner BF16 autocast on MLIP message-passing layers (+200 kcal/mol force/energy blowup)", 0, True, True, True,
                      lambda: not predict_ncrit_boundary("fp64", mean_e0_kcal_per_atom=14000.0, n_atoms=60, inner_precision="bf16")["passed"]),
        BenchmarkCase("P4-01-F3", "P4-01", "P4", True, "FP16 total energy accumulator overflowing >= 65504 eV on solvated protein-ligand complex", 0, False, True, False,
                      lambda: audit_float_ulp_budget(-72000.0, "fp16", max_ulp_eV=0.01) is not None),
        BenchmarkCase("P4-01-F4", "P4-01", "P4", True, "DFT SCF executed in FP32 violating qm_dft FP64 precision policy", 0, True, True, True,
                      lambda: validate_precision_regime("qm_dft", PrecisionRegime.FP32) is not None),
        BenchmarkCase("P4-01-C1", "P4-01", "P4", False, "Inner FP32 + un-narrowed FP64-E0 split readout on 2,200-atom solvated drug (ULP ~ 1e-9 kcal/mol)", 0, True, True, True,
                      lambda: not predict_ncrit_boundary("fp64", mean_e0_kcal_per_atom=14000.0, n_atoms=2200, inner_precision="fp32")["passed"]),
        BenchmarkCase("P4-01-C2", "P4-01", "P4", False, "Gas-phase 42-atom small molecule in FP32 well below conservative N_crit (598 atoms)", 0, True, True, True,
                      lambda: not predict_ncrit_boundary("fp32", mean_e0_kcal_per_atom=14000.0, n_atoms=42, eps_kcal_mol=1.0)["passed"]),
        BenchmarkCase("P4-01-C3", "P4-01", "P4", False, "Full FP64 density-fitted DFT energy & gradient evaluation", 0, True, True, True,
                      lambda: validate_precision_regime("qm_dft", PrecisionRegime.FP64) is not None),
        BenchmarkCase("P4-01-C4", "P4-01", "P4", False, "FP64 ULP budget audit on -95,000 eV condensed-phase box", 0, True, True, True,
                      lambda: audit_float_ulp_budget(-95000.0, "fp64", max_ulp_eV=1e-4) is not None),
    ])

    # ------------------------------------------------------------------
    # P4-02: Multi-chain FP8/BF16 diffusion tail collapse & single-precision NVE drift
    # ------------------------------------------------------------------
    t_ns = np.linspace(0.0, 2.0, 21)
    e_single_drift = -125000.0 + 38.4 * t_ns  # +38.4 kJ/(mol*ns) pure single-precision OpenMM drift
    e_spike = np.full(21, -125000.0)
    e_spike[10] += 420.0  # Symmetric spike with 0 linear slope
    e_mixed_clean = -125000.0 + 0.04 * np.sin(t_ns * 3.0)

    cases.extend([
        BenchmarkCase("P4-02-F1", "P4-02", "P4", True, "FP8 E4M3 diffusion transition causing 64.3 A 1AHW multi-chain collapse (pLDDT=85.6)", 0, True, True, True,
                      lambda: validate_precision_regime("cofolding_diffusion", PrecisionRegime.FP8_E4M3_DIFFUSION) is not None),
        BenchmarkCase("P4-02-F2", "P4-02", "P4", True, "Global BF16 without FP32 accumulation on co-folding trunk", 0, True, True, True,
                      lambda: validate_precision_regime("cofolding_trunk", PrecisionRegime.BF16_GLOBAL) is not None),
        BenchmarkCase("P4-02-F3", "P4-02", "P4", True, "Pure single-precision classical MD NVE drift (+38.4 kJ/mol/ns >> 0.5 budget)", 0, True, True, True,
                      lambda: audit_nve_energy_drift(t_ns, e_single_drift, max_drift_kj_mol_ns=0.5) is not None),
        BenchmarkCase("P4-02-F4", "P4-02", "P4", True, "Transient +420 kJ/mol NVE integration spike masked by near-zero linear OLS slope", 0, True, True, True,
                      lambda: audit_nve_energy_drift(t_ns, e_spike, max_drift_kj_mol_ns=0.5, max_excursion_kj_mol=2.0) is not None),
        BenchmarkCase("P4-02-C1", "P4-02", "P4", False, "FP32 co-folding diffusion preserving multi-chain antibody interface", 0, True, True, True,
                      lambda: validate_precision_regime("cofolding_diffusion", PrecisionRegime.FP32) is not None),
        BenchmarkCase("P4-02-C2", "P4-02", "P4", False, "BF16-mixed with FP32 accumulation on Pairformer trunk", 0, True, True, True,
                      lambda: validate_precision_regime("cofolding_trunk", PrecisionRegime.BF16_MIXED_FP32_ACCUM) is not None),
        BenchmarkCase("P4-02-C3", "P4-02", "P4", False, "OpenMM mixed-precision NVE conserving energy within 0.08 kJ/mol excursion", 0, True, True, True,
                      lambda: audit_nve_energy_drift(t_ns, e_mixed_clean, max_drift_kj_mol_ns=0.5, max_excursion_kj_mol=0.5) is not None),
        BenchmarkCase("P4-02-C4", "P4-02", "P4", False, "OpenMM double-precision NVE reference trajectory", 0, True, True, True,
                      lambda: audit_nve_energy_drift(t_ns, -125000.0 + 0.002 * t_ns, max_drift_kj_mol_ns=0.5) is not None),
    ])

    # ------------------------------------------------------------------
    # P4-03: Compiler single-slot scatter truncation & triclinic/.gro box geometry
    # ------------------------------------------------------------------
    vals_501 = np.ones(501, dtype=np.float64)
    idx_501 = np.zeros(501, dtype=np.int64)
    # Unmasked XBLOCK=512 tail lanes add (512 - 501) * 1.0 = +11.0 eV phantom shift!
    xmask_corrupted_sum = 512.0
    exact_scatter_sum = 501.0

    # Truncated octahedron .gro 9-float vector: v1x, v2y, v3z, v1y, v1z, v2x, v2z, v3x, v3y
    gro9_to = [50.0, 47.14045, 40.82483, 0.0, 0.0, -16.66667, 0.0, -16.66667, 23.57023]
    true_vol_to = 50.0 * 47.14045 * 40.82483
    unreduced_triclinic = [[40.0, 0.0, 0.0], [28.5, 35.0, 0.0], [0.0, 0.0, 40.0]]  # bx=28.5 > 0.5*40
    reduced_triclinic = [[40.0, 0.0, 0.0], [-11.5, 35.0, 0.0], [0.0, 0.0, 40.0]]

    cases.extend([
        BenchmarkCase("P4-03-F1", "P4-03", "P4", True, "Inductor single-slot scatter_add_ xmask drop adding 11 tail padding lanes (512 vs 501 eV)", 0, True, True, True,
                      lambda: verify_scatter_sum_equivalence(xmask_corrupted_sum, exact_scatter_sum, n_atoms=501) is not None,
                      lambda: verify_scatter_sum_equivalence(float(guarded_single_graph_scatter_sum(vals_501, idx_501, 1)[0]), exact_scatter_sum, n_atoms=501) is None),
        BenchmarkCase("P4-03-F2", "P4-03", "P4", True, "cpptraj copying .gro diagonal-first 9-float box linearly into row-major matrix (-85.6% vol)", 0, True, True, True,
                      lambda: not audit_triclinic_box_and_gro_convention(gro9_to, is_gro_9float_order=False, expected_volume_A3=true_vol_to)["passed"],
                      lambda: audit_triclinic_box_and_gro_convention(gro9_to, is_gro_9float_order=True, expected_volume_A3=true_vol_to)["passed"]),
        BenchmarkCase("P4-03-F3", "P4-03", "P4", True, "Unreduced skewed triclinic cell (|bx| > 0.5*ax) breaking MDAnalysis/Biotite MIC distances", 0, True, True, True,
                      lambda: not audit_triclinic_box_and_gro_convention(unreduced_triclinic)["passed"]),
        BenchmarkCase("P4-03-F4", "P4-03", "P4", True, "Inverted negative-determinant triclinic box matrix (-3193 A^3)", 0, True, False, True,
                      lambda: not audit_triclinic_box_and_gro_convention([[30.0, 0.0, 0.0], [0.0, -30.0, 0.0], [0.0, 0.0, 30.0]])["passed"]),
        BenchmarkCase("P4-03-C1", "P4-03", "P4", False, "Exact 501-atom guarded single-graph scatter reduction matching FP64 reference", 0, True, True, True,
                      lambda: verify_scatter_sum_equivalence(exact_scatter_sum, exact_scatter_sum, n_atoms=501) is not None),
        BenchmarkCase("P4-03-C2", "P4-03", "P4", False, "Properly mapped .gro diagonal-first 9-float truncated octahedron box", 0, True, True, True,
                      lambda: not audit_triclinic_box_and_gro_convention(gro9_to, is_gro_9float_order=True, expected_volume_A3=true_vol_to)["passed"]),
        BenchmarkCase("P4-03-C3", "P4-03", "P4", False, "Lattice-reduced lower-triangular triclinic unit cell", 0, True, True, True,
                      lambda: not audit_triclinic_box_and_gro_convention(reduced_triclinic)["passed"]),
        BenchmarkCase("P4-03-C4", "P4-03", "P4", False, "Standard orthorhombic 60x60x60 A periodic water box", 0, True, True, True,
                      lambda: not audit_triclinic_box_and_gro_convention([[60.0, 0.0, 0.0], [0.0, 60.0, 0.0], [0.0, 0.0, 60.0]], expected_volume_A3=216000.0)["passed"]),
    ])

    # ------------------------------------------------------------------
    # B0-01: Benchmark conflicting activity labels & 2D-label vs 3D-graph regioisomer mismatches
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("B0-01-F1", "B0-01", "B0", True, "LIT-PCBA identical canonical isomeric SMILES listed in both active.smi and inactive.smi", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene([("CC1=CC=C(C=C1)C(=O)N", "active"), ("CC1=CC=C(C=C1)C(=O)N", "inactive")])["passed"]),
        BenchmarkCase("B0-01-F2", "B0-01", "B0", True, "CycPeptMPDB-4D 2D HELM label (2-Nal) mismatched against 3D PDB coordinates (1-Nal regioisomer)", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(graph_2d_vs_3d_isomorphic_flags=[("CYCPEPT_0142", False)])["passed"]),
        BenchmarkCase("B0-01-F3", "B0-01", "B0", True, "Combined benchmark contamination: 2 label contradictions + 3 non-isomorphic 3D conformers", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(
                          [("SMI_A", 1), ("SMI_A", 0), ("SMI_B", 1), ("SMI_B", 0)],
                          graph_2d_vs_3d_isomorphic_flags=[("M1", False), ("M2", False), ("M3", False)])["passed"]),
        BenchmarkCase("B0-01-F4", "B0-01", "B0", True, "Case/whitespace variant label conflict ('Active' vs 'Inactive') on same canonical structure", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene([("N[C@@H](CC1=CNC2=CC=CC=C12)C(=O)O", "Active"), ("N[C@@H](CC1=CNC2=CC=CC=C12)C(=O)O", "Inactive")])["passed"]),
        BenchmarkCase("B0-01-C1", "B0-01", "B0", False, "Deduplicated LIT-PCBA screening set with mutually exclusive active/inactive SMILES", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene([("SMI_1", "active"), ("SMI_2", "inactive"), ("SMI_3", "inactive")])["passed"]),
        BenchmarkCase("B0-01-C2", "B0-01", "B0", False, "CycPeptMPDB-4D subset passing strict 2D-to-3D heavy-atom graph isomorphism", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(graph_2d_vs_3d_isomorphic_flags=[("CP_1", True), ("CP_2", True)])["passed"]),
        BenchmarkCase("B0-01-C3", "B0-01", "B0", False, "TDC ADMET benchmark split with consistent replicates (same label on duplicate entries)", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene([("SMI_1", 1), ("SMI_1", 1), ("SMI_2", 0)])["passed"]),
        BenchmarkCase("B0-01-C4", "B0-01", "B0", False, "Distinct enantiomers (R vs S) legitimately carrying opposite biological activity labels", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene([("C[C@H](C1=CC=CC=C1)N", 1), ("C[C@@H](C1=CC=CC=C1)N", 0)])["passed"]),
    ])

    # ------------------------------------------------------------------
    # B0-02: Prepared benchmark receptor sequence reversal & disulfide tear (OpenFE Thrombin 2ZFF)
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("B0-02-F1", "B0-02", "B0", True, "OpenFE Thrombin light-chain reversed residue numbering tearing peptide C-N bond to 4.12 A", 0, True, False, True,
                      lambda: not audit_benchmark_dataset_hygiene(receptor_backbone_c_to_next_n_distances_A=[("THR_L14_L15", 4.12)])["passed"]),
        BenchmarkCase("B0-02-F2", "B0-02", "B0", True, "Thrombin CYS L1 - CYS H122 inter-chain disulfide torn to 4.95 A by reversed light chain", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(disulfide_sg_distances_A=[("CYS_L1_CYS_H122", 4.95)])["passed"]),
        BenchmarkCase("B0-02-F3", "B0-02", "B0", True, "Missing loop stitched directly without capping (11.8 A C-to-N backbone jump)", 0, True, False, True,
                      lambda: not audit_benchmark_dataset_hygiene(receptor_backbone_c_to_next_n_distances_A=[("LOOP_88_89", 11.80)])["passed"]),
        BenchmarkCase("B0-02-F4", "B0-02", "B0", True, "Collapsed clashing peptide bond (0.55 A) from merged alternate conformations", 0, True, False, True,
                      lambda: not audit_benchmark_dataset_hygiene(receptor_backbone_c_to_next_n_distances_A=[("ALT_42_43", 0.55)])["passed"]),
        BenchmarkCase("B0-02-C1", "B0-02", "B0", False, "Corrected 2ZFF Thrombin receptor with intact 1.33 A peptide bonds and 2.04 A CYS L1-H122 disulfide", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(
                          receptor_backbone_c_to_next_n_distances_A=[("L1_L2", 1.33), ("L2_L3", 1.34)],
                          disulfide_sg_distances_A=[("CYS_L1_CYS_H122", 2.04)])["passed"]),
        BenchmarkCase("B0-02-C2", "B0-02", "B0", False, "Multi-disulfide antibody Fab receptor with all 4 SG-SG bridges at 2.02-2.06 A", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(
                          disulfide_sg_distances_A=[("SS1", 2.03), ("SS2", 2.05), ("SS3", 2.02), ("SS4", 2.06)])["passed"]),
        BenchmarkCase("B0-02-C3", "B0-02", "B0", False, "Clean 280-residue kinase domain backbone (all consecutive C-N in 1.32-1.35 A)", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(
                          receptor_backbone_c_to_next_n_distances_A=[(f"R{i}_{i+1}", 1.33) for i in range(1, 30)])["passed"]),
        BenchmarkCase("B0-02-C4", "B0-02", "B0", False, "Properly chain-split heterodimer with separate capped chain termini", 0, True, True, True,
                      lambda: not audit_benchmark_dataset_hygiene(
                          receptor_backbone_c_to_next_n_distances_A=[("A1_A2", 1.33), ("B1_B2", 1.34)])["passed"]),
    ])

    # ------------------------------------------------------------------
    # P1-07 (Round-3): Tautomer constitutional invariance, CanonicalRank argsort & PDB iCodes
    # ------------------------------------------------------------------
    # Permutation sigma = [1, 2, 0] (not self-inverse! sigma^-1 = [2, 0, 1])
    ranks_non_inv = [1, 2, 0]
    argsort_inv = [2, 0, 1]
    cases.extend([
        BenchmarkCase("P1-07-F1", "P1-07", "P1", True, "MolScrub 2-round tautomerizer mutating Dexamethasone ketol into C21-hydroxyaldehyde isomer", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("UREBDLICKHMUKA", "MUTATED_ALDOL_CONN")["passed"]),
        BenchmarkCase("P1-07-F2", "P1-07", "P1", True, "DeepChem/ODDT passing uninverted CanonicalRankAtoms sigma=[1,2,0] to RenumberAtoms (sigma^2 scramble)", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", canonical_ranks=ranks_non_inv, applied_renumber_order=ranks_non_inv)["passed"],
                      lambda: audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", canonical_ranks=ranks_non_inv, applied_renumber_order=argsort_inv)["passed"]),
        BenchmarkCase("P1-07-F3", "P1-07", "P1", True, "PLIP int(pdbline[22:27]) collapsing antibody CDR-H3 insertion codes 100A/100B into residue 0", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", expected_icodes=["100A", "100B"], observed_icodes=["0", "0"])["passed"]),
        BenchmarkCase("P1-07-F4", "P1-07", "P1", True, "ODDT merging chymotrypsin GLN 221 and ALA 221A by stripping insertion code", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", expected_icodes=["221", "221A"], observed_icodes=["221", "221"])["passed"]),
        BenchmarkCase("P1-07-C1", "P1-07", "P1", False, "Guarded tautomer enumeration preserving exact InChI connectivity skeleton", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("UREBDLICKHMUKA", "UREBDLICKHMUKA")["passed"]),
        BenchmarkCase("P1-07-C2", "P1-07", "P1", False, "Proper np.argsort(CanonicalRankAtoms) inverse permutation [2,0,1] applied to RenumberAtoms", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", canonical_ranks=ranks_non_inv, applied_renumber_order=argsort_inv)["passed"]),
        BenchmarkCase("P1-07-C3", "P1-07", "P1", False, "Kabat antibody CDR-H3 insertion codes 100A and 100B preserved intact", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", expected_icodes=["100A", "100B"], observed_icodes=["100A", "100B"])["passed"]),
        BenchmarkCase("P1-07-C4", "P1-07", "P1", False, "Identity canonical rank vector [0,1,2,3] matching inverse permutation", 0, True, True, True,
                      lambda: not audit_tautomer_and_canonical_rank_invariance("SAME", "SAME", canonical_ranks=[0, 1, 2, 3], applied_renumber_order=[0, 1, 2, 3])["passed"]),
    ])

    # ------------------------------------------------------------------
    # P2-06 (Round-3): Metric & RMSD dimensionality (sqrt(3), L1 Coulomb, BEDROC zip, w=0 mask)
    # ------------------------------------------------------------------
    diff_3a = [[2.0, 2.0, 1.9]] * 12  # true RMSD = sqrt(4+4+3.61) = 3.407345 A; PoseCheck /3N = 1.967231 A!
    cases.extend([
        BenchmarkCase("P2-06-F1", "P2-06", "P2", True, "PoseCheck calculate_rmsd dividing by 3N instead of N (3.407 A pose falsely passes <2.0 A at 1.967 A)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(coord_diff_matrix=diff_3a, reported_rmsd_A=1.967231)["passed"]),
        BenchmarkCase("P2-06-F2", "P2-06", "P2", True, "ODDT BINANA misplaced parenthesis computing L1 Manhattan Coulomb norm (+93.2% SO(3) rotation jump)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(l2_electrostatic_ref=11319.02, reported_electrostatic=6030.75, rotated_electrostatic=11652.19)["passed"]),
        BenchmarkCase("P2-06-F3", "P2-06", "P2", True, "DeepChem bedroc_score flattening 2D one-hot (1000,2) against 1D (1000,) zip (perfect ranker=0.505)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(y_true_shape=(1000, 2), y_pred_shape=(1000,))["passed"]),
        BenchmarkCase("P2-06-F4", "P2-06", "P2", True, "DeepChem Evaluator defaulting use_sample_weights=False on w=0 missing multitask labels (15x RMSE blowup)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(missing_label_weights_present=True, sample_weights_enabled=False)["passed"]),
        BenchmarkCase("P2-06-C1", "P2-06", "P2", False, "Exact 3D Euclidean RMSD summing axis=-1 before N-atom mean (3.407345 A)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(coord_diff_matrix=diff_3a, reported_rmsd_A=3.407345)["passed"]),
        BenchmarkCase("P2-06-C2", "P2-06", "P2", False, "SO(3) rotationally invariant L2 Euclidean Coulomb energy (11319.02 == 11319.02 J/mol)", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(l2_electrostatic_ref=11319.02, reported_electrostatic=11319.02, rotated_electrostatic=11319.02)["passed"]),
        BenchmarkCase("P2-06-C3", "P2-06", "P2", False, "Aligned 1D positive-class y_true (1000,) and y_pred (1000,) passed to CalcBEDROC", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(y_true_shape=(1000,), y_pred_shape=(1000,))["passed"]),
        BenchmarkCase("P2-06-C4", "P2-06", "P2", False, "Multitask bioassay evaluation masking w==0 missing labels with sample_weights_enabled=True", 0, True, True, True,
                      lambda: not audit_metric_and_rmsd_invariant_math(missing_label_weights_present=True, sample_weights_enabled=True)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P3-05 (Round-3): Multi-model SASA superposition, multi-window dedup & leaked loop variables
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("P3-05-F1", "P3-05", "P3", True, "Bio.PDB ShrakeRupley pooling all 38 NMR models into single KDTree (-97.8% Model 0 SASA wipeout)", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_models=38, pooled_across_models=True)["passed"]),
        BenchmarkCase("P3-05-F2", "P3-05", "P3", True, "alchemlyb decorrelate_u_nk(concat_df) deduplicating 'time' without lambda index (4/5 windows wiped)", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_lambda_windows_in=5, n_lambda_windows_out=1)["passed"]),
        BenchmarkCase("P3-05-F3", "P3-05", "P3", True, "ProteinMPNN tied_sample leaked Python loop variable t overwriting Chain-A fixed & omit_AA masks", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(batch_or_tied_masks_isolated=False)["passed"]),
        BenchmarkCase("P3-05-F4", "P3-05", "P3", True, "alchemlyb decorrelate_dhdl dropping 3 interior TI windows sharing timestamps with lambda=1.0", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_lambda_windows_in=5, n_lambda_windows_out=2)["passed"]),
        BenchmarkCase("P3-05-C1", "P3-05", "P3", False, "Per-model isolated SASA evaluation across 38-conformer NMR ensemble", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_models=38, pooled_across_models=False)["passed"]),
        BenchmarkCase("P3-05-C2", "P3-05", "P3", False, "Single-model X-ray crystal SASA evaluation", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_models=1, pooled_across_models=False)["passed"]),
        BenchmarkCase("P3-05-C3", "P3-05", "P3", False, "Per-window decorrelate_u_nk preserving all 5/5 alchemical lambda states", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(n_lambda_windows_in=5, n_lambda_windows_out=5)["passed"]),
        BenchmarkCase("P3-05-C4", "P3-05", "P3", False, "Properly scoped per-chain and per-batch design masks in inverse folding", 0, True, True, True,
                      lambda: not audit_ensemble_and_multiwindow_isolation(batch_or_tied_masks_isolated=True)["passed"]),
    ])

    # ------------------------------------------------------------------
    # P4-04 (Round-3): BAR +inf clash zeroing, bisection DeltaF==0 exit & QCP residual NaN
    # ------------------------------------------------------------------
    cases.extend([
        BenchmarkCase("P4-04-F1", "P4-04", "P4", True, "pymbar bar() returning 0.000 +/- 0.000 kT when 1/600 AMBER clash frame has w_F = +inf", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(bar_work_forward_kT=[math.inf, 4.2, 4.5, 4.1], reported_bar_df_kT=0.0, reported_bar_ddf_kT=0.0)["passed"]),
        BenchmarkCase("P4-04-F2", "P4-04", "P4", True, "pymbar bar() exp underflow on finite 1200 kT clash frame returning dDelta_f = NaN", 0, False, True, False,
                      lambda: not audit_numerical_estimator_and_qcp_stability(bar_work_forward_kT=[1200.0, 4.2, 4.5], reported_bar_df_kT=4.35, reported_bar_ddf_kT=math.nan)["passed"]),
        BenchmarkCase("P4-04-F3", "P4-04", "P4", True, "pymbar bisection breaking on iterate DeltaF == 0.0 instead of residual FNew == 0.0 (4.65 kcal/mol error)", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(bisection_break_on_zero_iterate=True)["passed"]),
        BenchmarkCase("P4-04-F4", "P4-04", "P4", True, "spyrmsd qcp_rmsd returning NaN on exact 0.000 A SO(3) rotation when float64 residual s = -3.2e-9 < -1e-9", 0, False, True, False,
                      lambda: not audit_numerical_estimator_and_qcp_stability(qcp_quad_residual_s=-3.2e-9, qcp_norm_bound=500000.0, reported_qcp_rmsd_A=math.nan)["passed"]),
        BenchmarkCase("P4-04-C1", "P4-04", "P4", False, "logaddexp-stabilized BAR handling +inf steric clash frame cleanly (+4.47 +/- 0.05 kT)", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(bar_work_forward_kT=[math.inf, 4.2, 4.5, 4.1], reported_bar_df_kT=4.47, reported_bar_ddf_kT=0.05)["passed"]),
        BenchmarkCase("P4-04-C2", "P4-04", "P4", False, "Well-overlapped BAR window with finite uncertainty and residual-checked root finder", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(bar_work_forward_kT=[2.1, 2.4, 1.9], reported_bar_df_kT=2.12, reported_bar_ddf_kT=0.04)["passed"]),
        BenchmarkCase("P4-04-C3", "P4-04", "P4", False, "Scale-clamped QCP returning 0.000000 A on exact SO(3) rotation with s = -3.2e-9", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(qcp_quad_residual_s=-3.2e-9, qcp_norm_bound=500000.0, reported_qcp_rmsd_A=0.0)["passed"]),
        BenchmarkCase("P4-04-C4", "P4-04", "P4", False, "Positive QCP residual s = +12.4 returning exact finite RMSD", 0, True, True, True,
                      lambda: not audit_numerical_estimator_and_qcp_stability(qcp_quad_residual_s=12.4, qcp_norm_bound=5000.0, reported_qcp_rmsd_A=0.157)["passed"]),
    ])

    return cases


def _update_cm(cm: ConfusionMetrics, is_fault: bool, flagged: bool) -> None:
    if is_fault and flagged:
        cm.tp += 1
    elif is_fault and not flagged:
        cm.fn += 1
    elif (not is_fault) and flagged:
        cm.fp += 1
    else:
        cm.tn += 1


def run_probe_benchmark(principle_filter: str = "all", repeats: int = 5) -> dict[str, Any]:
    """Execute the 192-case paired diagnostic probe suite across 24 probe families and compare against 3 standard baselines."""
    p_norm = principle_filter.strip().upper()
    if p_norm != "ALL" and p_norm not in {"P1", "P2", "P3", "P4", "B0"}:
        raise ValueError(f"Unsupported principle={principle_filter!r}; expected all, P1, P2, P3, P4, or B0")

    corpus = [
        c for c in build_paired_corpus()
        if p_norm == "ALL" or c.principle == p_norm
    ]

    overall_atlas = ConfusionMetrics()
    overall_exit_finite = ConfusionMetrics()
    overall_ref_free = ConfusionMetrics()
    overall_confidence = ConfusionMetrics()

    by_principle: dict[str, dict[str, ConfusionMetrics]] = {}
    by_family: dict[str, dict[str, Any]] = {}
    case_records: list[dict[str, Any]] = []

    remediation_tested = 0
    remediation_restored = 0

    for case in corpus:
        if case.principle not in by_principle:
            by_principle[case.principle] = {
                "atlas_probe_bench": ConfusionMetrics(),
                "exit_and_finite": ConfusionMetrics(),
                "ref_free_geometry": ConfusionMetrics(),
                "self_confidence": ConfusionMetrics(),
            }
        if case.probe_id not in by_family:
            meta = PROBE_FAMILIES[case.probe_id]
            by_family[case.probe_id] = {
                "probe_id": case.probe_id,
                "principle": meta["principle"],
                "name_zh": meta["name_zh"],
                "name_en": meta["name_en"],
                "atlas": ConfusionMetrics(),
                "exit_and_finite": ConfusionMetrics(),
                "ref_free_geometry": ConfusionMetrics(),
                "self_confidence": ConfusionMetrics(),
                "latencies_ms": [],
            }

        # Baseline flags
        flag_exit = (case.exit_code != 0) or (not case.all_finite)
        flag_geom = flag_exit or (not case.passes_ref_free_geom)
        flag_conf = flag_exit or (not case.passes_self_confidence)

        # Timed diagnostic probe execution
        n_rep = max(1, int(repeats))
        t0 = time.perf_counter()
        flag_atlas = False
        for _ in range(n_rep):
            flag_atlas = bool(case.detector_fn())
        dt_ms = (time.perf_counter() - t0) * 1000.0 / n_rep

        rem_ok: bool | None = None
        if case.remediation_fn is not None:
            remediation_tested += 1
            rem_ok = bool(case.remediation_fn())
            if rem_ok:
                remediation_restored += 1

        for cm_all, cm_p, cm_f, flg in (
            (overall_atlas, by_principle[case.principle]["atlas_probe_bench"], by_family[case.probe_id]["atlas"], flag_atlas),
            (overall_exit_finite, by_principle[case.principle]["exit_and_finite"], by_family[case.probe_id]["exit_and_finite"], flag_exit),
            (overall_ref_free, by_principle[case.principle]["ref_free_geometry"], by_family[case.probe_id]["ref_free_geometry"], flag_geom),
            (overall_confidence, by_principle[case.principle]["self_confidence"], by_family[case.probe_id]["self_confidence"], flag_conf),
        ):
            _update_cm(cm_all, case.is_fault, flg)
            _update_cm(cm_p, case.is_fault, flg)
            _update_cm(cm_f, case.is_fault, flg)

        by_family[case.probe_id]["latencies_ms"].append(dt_ms)
        case_records.append({
            "case_id": case.case_id,
            "probe_id": case.probe_id,
            "principle": case.principle,
            "is_fault": case.is_fault,
            "description": case.description,
            "flagged_by_exit_finite": flag_exit,
            "flagged_by_ref_free_geom": flag_geom,
            "flagged_by_self_confidence": flag_conf,
            "flagged_by_atlas_probe": flag_atlas,
            "remediation_verified": rem_ok,
            "latency_ms": round(dt_ms, 5),
        })

    p_rank = {"P1": 0, "P2": 1, "P3": 2, "P4": 3, "B0": 4}
    family_summaries = []
    all_lat = [r["latency_ms"] for r in case_records]
    for pid, fdata in sorted(by_family.items(), key=lambda kv: (p_rank.get(kv[1]["principle"], 9), kv[0])):
        lats = fdata["latencies_ms"]
        family_summaries.append({
            "probe_id": pid,
            "principle": fdata["principle"],
            "name_zh": fdata["name_zh"],
            "name_en": fdata["name_en"],
            "atlas_probe_bench": fdata["atlas"].to_dict(),
            "exit_and_finite": fdata["exit_and_finite"].to_dict(),
            "ref_free_geometry": fdata["ref_free_geometry"].to_dict(),
            "self_confidence": fdata["self_confidence"].to_dict(),
            "median_latency_ms": round(float(np.median(lats)), 5),
            "mean_latency_ms": round(float(np.mean(lats)), 5),
        })

    principle_summaries = {
        p: {k: v.to_dict() for k, v in by_principle[p].items()}
        for p in sorted(by_principle.keys(), key=lambda k: p_rank.get(k, 9))
    }

    return {
        "benchmark_name": "aidd_integrity_diagnostic_probes",
        "schema_version": "1.0.0",
        "principle_filter": p_norm,
        "n_families": len(family_summaries),
        "n_cases_total": len(case_records),
        "n_fault_positives": sum(1 for c in corpus if c.is_fault),
        "n_clean_negatives": sum(1 for c in corpus if not c.is_fault),
        "overall_comparison": {
            "exit_and_finite": overall_exit_finite.to_dict(),
            "ref_free_geometry": overall_ref_free.to_dict(),
            "self_confidence": overall_confidence.to_dict(),
            "atlas_probe_bench": overall_atlas.to_dict(),
        },
        "remediation_verification": {
            "n_tested": remediation_tested,
            "n_restored": remediation_restored,
            "exact_recovery_rate": round(remediation_restored / max(1, remediation_tested), 6),
        },
        "latency_summary_ms": {
            "median_per_case_ms": round(float(np.median(all_lat)), 5) if all_lat else 0.0,
            "p95_per_case_ms": round(float(np.percentile(all_lat, 95)), 5) if all_lat else 0.0,
            "total_suite_ms": round(float(np.sum(all_lat)), 3),
        },
        "by_principle": principle_summaries,
        "by_probe_family": family_summaries,
        "cases": case_records,
    }
