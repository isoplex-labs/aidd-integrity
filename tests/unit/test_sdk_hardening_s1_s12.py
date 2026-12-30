"""Regression tests covering every critical SDK defect (S1-S12) and moderate edge case."""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from aidd_integrity import cli
from aidd_integrity.accel import (
    TieredCertifiedRunner,
    create_equivalence_certificate,
    verify_certificate_integrity,
)
from aidd_integrity.contracts import (
    DualStagePoseLock,
    PrecisionRegime,
    TopMarginGuard,
    audit_amide_planarity,
    audit_atropisomer_dihedral,
    audit_bfactor_coordinate_alignment,
    audit_charge_spin_parity,
    audit_cif_vs_pdb_residue_indexing,
    audit_cofactor_and_affinity_mask,
    audit_covalent_cif_export,
    audit_d_amino_acid_ramachandran,
    audit_float_ulp_budget,
    audit_gromacs_mdp_hmr,
    audit_gromacs_topology_cmap,
    audit_meeko_dummy_atoms,
    audit_mlip_calculator_state,
    audit_mmcif_nonpolymer_label_seq_id,
    audit_multichain_binder_assignment,
    audit_nve_energy_drift,
    audit_pH74_charge_consistency,
    audit_parmchk2_cli_flags,
    audit_pocket_occupancy_periodic,
    audit_qm_stream_policy,
    audit_quaternary_tetrahedral_geometry,
    audit_residue_index_mapping,
    audit_ring_closure,
    audit_sdf_v2000_valence_hygiene,
    audit_smiles_order_chirality,
    audit_stage1_stage2_consistency,
    build_docking_manifest,
    check_pme_grid_homogeneity,
    check_t0_core_gate,
    check_umbrella_inversion,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
    derive_per_input_seed,
    guarded_single_graph_scatter_sum,
    predict_ncrit_boundary,
    sanitize_v2000_valence,
    validate_precision_regime,
)
from aidd_integrity.contracts.md_audit_contract import minimum_image_distance
from aidd_integrity.probes.l1_compiler_kernel import run_l1_scatter_xmask_probe
from aidd_integrity.schema import BaselineBinding, ContractViolation, IntegrityLayer, Severity


# ---------------------------------------------------------------------------
# S1: Meeko dummy atom audit vs standard PDB Val/Ile/Thr CG1/CG2
# ---------------------------------------------------------------------------
def test_s1_meeko_does_not_flag_standard_protein_cg1_cg2():
    names = ["N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"]
    elems = ["N", "C", "C", "O", "C", "C", "C", "C"]
    assert audit_meeko_dummy_atoms(names, elems) == []
    # Actual Meeko docking-type CG1 / G0 / CG0 glue MUST still be flagged.
    v, = audit_meeko_dummy_atoms(["CG1", "CG0", "G0", "C"], ["CG1", "C", "C", "G2"])
    assert v.code == "MEEKO_RESIDUAL_GLUE"
    assert v.details["atom_indices"] == [0, 1, 2, 3]
    with pytest.raises(TypeError):
        audit_meeko_dummy_atoms("CG1", "C")


# ---------------------------------------------------------------------------
# S2: Tetrahedral signed volume, umbrella inversion, and quaternary centers
# ---------------------------------------------------------------------------
def test_s2_tetrahedral_validates_center_and_catches_umbrella_inversion():
    n1 = np.array([1.0, 1.0, 1.0])
    n2 = np.array([1.0, -1.0, -1.0])
    n3 = np.array([-1.0, 1.0, -1.0])
    n4 = np.array([-1.0, -1.0, 1.0])
    vol = compute_tetrahedral_signed_volume(np.zeros(3), n1, n2, n3, n4)
    assert vol == pytest.approx(16.0 / 6.0)

    # NaN center must raise even when n4 is provided.
    with pytest.raises(ValueError, match="center"):
        compute_tetrahedral_signed_volume(np.array([np.nan, np.nan, np.nan]), n1, n2, n3, n4)
    # Wrong shape on center or neighbor must raise.
    with pytest.raises(ValueError):
        compute_tetrahedral_signed_volume(np.zeros(2), n1, n2, n3, n4)
    # Center escaping the tetrahedron (umbrella inversion) or sitting on a face centroid must raise.
    with pytest.raises(ValueError, match="Umbrella inversion"):
        compute_tetrahedral_signed_volume(np.array([10.0, 10.0, 10.0]), n1, n2, n3, n4)
    face_centroid = (n1 + n2 + n3) / 3.0
    assert not check_umbrella_inversion(face_centroid, n1, n2, n3, n4)[0]
    with pytest.raises(ValueError, match="Umbrella inversion"):
        compute_tetrahedral_signed_volume(face_centroid, n1, n2, n3, n4)
    v_face = audit_quaternary_tetrahedral_geometry([("FACE", face_centroid, n1, n2, n3, n4)])
    assert [v.code for v in v_face] == ["UMBRELLA_INVERSION"]

    # Quaternary center counterexample: q1..q3 in z=+0.5, q4 moves from (0,0,-1.5) to (0,0,+1.5).
    c = np.zeros(3)
    angles = np.linspace(0, 2 * np.pi, 4)[:-1]
    q1, q2, q3 = [np.array([np.cos(a), np.sin(a), 0.5]) for a in angles]
    q4_orig = np.array([0.0, 0.0, -1.5])
    q4_inv = np.array([0.0, 0.0, 1.5])

    inside_orig, vol_orig, _ = check_umbrella_inversion(c, q1, q2, q3, q4_orig)
    inside_inv, vol_inv, _ = check_umbrella_inversion(c, q1, q2, q3, q4_inv)
    assert inside_orig and not inside_inv
    assert vol_orig > 0 and vol_inv < 0

    assert audit_quaternary_tetrahedral_geometry([("Q_OK", c, q1, q2, q3, q4_orig)]) == []
    vs = audit_quaternary_tetrahedral_geometry(
        [("Q_INV", c, q1, q2, q3, q4_inv)],
        ref_volumes={"Q_INV": vol_orig},
    )
    codes = {v.code for v in vs}
    assert {"UMBRELLA_INVERSION", "CHIRAL_INVERSION"} <= codes

    # compare_chiral_volumes rejects NaN/negative min_abs_volume.
    for bad_min in (float("nan"), -0.1, True):
        with pytest.raises(ValueError):
            compare_chiral_volumes([("C", 1.0, 1.0)], min_abs_volume=bad_min)


# ---------------------------------------------------------------------------
# S3: Amide planarity threshold (0.04 A^3), omega torsion, N-pyramidalization
# ---------------------------------------------------------------------------
def test_s3_amide_planarity_threshold_omega_and_n_pyramidalization():
    # Standard amide geometry with N tilted 18 deg out of CA-C=O plane (~0.1109 A^3).
    ca = np.array([-1.52, 0.0, 0.0])
    c_atom = np.array([0.0, 0.0, 0.0])
    o_atom = np.array([1.23 * np.cos(np.radians(120)), 1.23 * np.sin(np.radians(120)), 0.0])
    tilt = np.radians(18.0)
    n_tilted = np.array([
        1.33 * np.cos(tilt) * np.cos(np.radians(-120)),
        1.33 * np.cos(tilt) * np.sin(np.radians(-120)),
        1.33 * np.sin(tilt),
    ])
    v_tilt = audit_amide_planarity([("AMIDE_18DEG", ca, c_atom, o_atom, n_tilted)])
    assert [v.code for v in v_tilt] == ["AMIDE_OUT_OF_PLANE"]

    # Planar carbonyl C with 90-deg twisted peptide omega (CA_i-C-N-CA_{i+1}).
    n_planar = np.array([1.33 * np.cos(np.radians(-120)), 1.33 * np.sin(np.radians(-120)), 0.0])
    # Trans planar CA_{i+1} lies in xy-plane; 90-deg twisted CA_{i+1} points along +z.
    ca_next_trans = n_planar + np.array([1.45, 0.0, 0.0])
    h_planar = n_planar + np.array([-0.5, -0.86, 0.0])
    assert audit_amide_planarity([("TRANS_OK", ca, c_atom, o_atom, n_planar, ca_next_trans, h_planar)]) == []

    ca_next_twisted = n_planar + np.array([0.0, 0.0, 1.45])
    v_omega = audit_amide_planarity([("OMEGA_90", ca, c_atom, o_atom, n_planar, ca_next_twisted)])
    assert [v.code for v in v_omega] == ["AMIDE_OMEGA_TWIST"]
    assert abs(v_omega[0].details["omega_deg"]) == pytest.approx(90.0, abs=1.0)

    # Planar carbonyl C and trans omega=180, but sp3 pyramidalized amide N.
    h_pyramidal = n_planar + np.array([0.0, -0.6, 0.8])
    v_n_pyr = audit_amide_planarity([("N_SP3", ca, c_atom, o_atom, n_planar, ca_next_trans, h_pyramidal)])
    assert [v.code for v in v_n_pyr] == ["AMIDE_N_PYRAMIDALIZATION"]

    # Invalid thresholds must raise.
    with pytest.raises(ValueError):
        audit_amide_planarity([], max_abs_volume_a3=float("nan"))
    with pytest.raises(ValueError):
        audit_amide_planarity([], max_abs_volume_a3=-0.01)


# ---------------------------------------------------------------------------
# S4: Pauli spin bound, NaN initial_charges_sum, atropisomer, pH7.4, ring, D-AA
# ---------------------------------------------------------------------------
def test_s4_charge_spin_pauli_and_stereo_validators():
    # Impossible high-spin states violating 2S+1 <= N_e + 1.
    v_h2 = audit_charge_spin_parity("H2_quintet", [1, 1], 0, 5)
    assert [v.code for v in v_h2] == ["ELECTRON_SPIN_PARITY_VIOLATION"]
    v_hp = audit_charge_spin_parity("Hplus_triplet", [1], 1, 3)
    assert [v.code for v in v_hp] == ["ELECTRON_SPIN_PARITY_VIOLATION"]
    # Valid bare proton (N_e=0, 2S+1=1) passes.
    assert audit_charge_spin_parity("Hplus_singlet", [1], 1, 1) == []

    # Non-finite initial_charges_sum, empty/negative Z, and bool charge/spin must raise.
    for call in (
        lambda: audit_charge_spin_parity("H2O", [8, 1, 1], 0, 1, initial_charges_sum=float("nan")),
        lambda: audit_charge_spin_parity("empty", [], 0, 1),
        lambda: audit_charge_spin_parity("negZ", [-1, 6], 0, 1),
        lambda: audit_charge_spin_parity("boolQ", [8, 1, 1], True, 1),
        lambda: audit_charge_spin_parity("boolS", [8, 1, 1], 0, True),
        lambda: audit_charge_spin_parity("boolZ", [True, 1], 0, 1),
    ):
        with pytest.raises(ValueError):
            call()

    # Atropisomer near-planar pose (0.00057 deg) must flag ATROPISOMER_DEGENERATE.
    near_planar = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1e-5]])
    v_atro = audit_atropisomer_dihedral(near_planar, [0, 1, 2, 3], 1)
    assert v_atro is not None and v_atro.code == "ATROPISOMER_DEGENERATE"
    with pytest.raises(ValueError):
        audit_atropisomer_dihedral(near_planar, [0, 1, 2, 3], True)

    # pH 7.4 charge consistency rejects bools.
    with pytest.raises(ValueError):
        audit_pH74_charge_consistency(True, 1, "CCO")
    with pytest.raises(ValueError):
        audit_pH74_charge_consistency(0, False, "CCO")

    # Ring closure rejects NaN tol_a, bad ref_length_a, wrong coord shapes, and supports mixed bonds.
    with pytest.raises(ValueError):
        audit_ring_closure([("OPEN", np.zeros(3), np.array([50.0, 0.0, 0.0]))], tol_a=float("nan"))
    with pytest.raises(ValueError):
        audit_ring_closure([("BAD", np.zeros(2), np.zeros(2))])
    with pytest.raises(ValueError):
        audit_ring_closure([], ref_length_a=0.0)
    mixed_ok = audit_ring_closure([
        ("AMIDE", np.zeros(3), np.array([1.33, 0.0, 0.0]), 1.329, 0.25),
        ("DISULF", np.zeros(3), np.array([2.05, 0.0, 0.0]), 2.05, 0.20),
    ])
    assert mixed_ok == []

    # D-amino acid Ramachandran requires strict bool.
    with pytest.raises(ValueError):
        audit_d_amino_acid_ramachandran(-60.0, -45.0, 1)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# S5: MDL V2000 spec (vvv=15 preserved, vvv>15/missing M END rejected, 50-char line)
# ---------------------------------------------------------------------------
def _v2000_record(atom_line: str, *, include_m_end: bool = True) -> str:
    lines = ["bare", "prog", "", "  1  0  0  0  0  0  0  0  0  0999 V2000", atom_line]
    if include_m_end:
        lines.append("M  END")
    lines.append("$$$$")
    return "\n".join(lines) + "\n"


def test_s5_v2000_preserves_zero_valence_15_and_validates_strictly():
    bare_c = _v2000_record("    0.0000    0.0000    0.0000 C   0  0  0  0  0 15  0  0  0  0  0  0")
    audit = audit_sdf_v2000_valence_hygiene(bare_c)
    assert audit["passed"] and audit["n_overrides"] == 0 and audit["n_zero_valence"] == 1
    assert sanitize_v2000_valence(bare_c) == bare_c
    # Opt-in flag clears vvv=15.
    assert "  0  0  0  0  0  0" in sanitize_v2000_valence(bare_c, clear_zero_valence=True)

    # Valid 50-char right-stripped atom line (cols 49-50 hold ' 4') must not crash and must preserve newline.
    line_50 = "    0.0000    0.0000    0.0000 C   0  0  0  0  0 4"
    assert len(line_50) == 50
    rec_50 = _v2000_record(line_50)
    assert audit_sdf_v2000_valence_hygiene(rec_50)["n_overrides"] == 1
    fixed_50 = sanitize_v2000_valence(rec_50)
    assert "M  END\n" in fixed_50
    assert audit_sdf_v2000_valence_hygiene(fixed_50)["passed"]

    # vvv > 15 (e.g., 99) and missing M  END must be rejected as malformed.
    bad_vvv = _v2000_record("    0.0000    0.0000    0.0000 C   0  0  0  0  0 99  0  0  0")
    with pytest.raises(ValueError, match="> 15"):
        audit_sdf_v2000_valence_hygiene(bad_vvv)
    no_m_end = _v2000_record("    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0", include_m_end=False)
    with pytest.raises(ValueError, match="M  END"):
        audit_sdf_v2000_valence_hygiene(no_m_end)


# ---------------------------------------------------------------------------
# S6: GROMACS CMAP continuations, #ifdef, protonation aliases, CHARMM36 vs ff19SB
# ---------------------------------------------------------------------------
def test_s6_gromacs_cmap_charmm36_protonation_ifdef_and_continuations():
    charmm36_top = "\n".join([
        "[ cmaptypes ]",
        "C NH1 CT1 C NH1 1 2 2\\",
        "0.12345\\",
        "0.23456 0.34567 0.45678",
        "[ moleculetype ]",
        "PROT 3",
        "[ atoms ]",
        "1 C 1 MET C 1",
        "2 NH1 2 ALA N 2",
        "3 CT1 2 ALA CA 3",
        "4 C 2 ALA C 4",
        "5 NH1 3 VAL N 5",
        "6 CT1 3 VAL CA 6",
        "7 C 3 VAL C 7",
        "8 NH1 4 MET N 8",
        "[ cmap ]",
        "1 2 3 4 5 1",
        "4 5 6 7 8 1",
    ])
    # Valid CHARMM36 passes under force_field="charmm36" and "generic", while ff19sb flags ALA/VAL sharing.
    res_c36 = audit_gromacs_topology_cmap(charmm36_top, force_field="charmm36")
    assert res_c36["passed"] and not res_c36["single_grid_risk"]
    assert audit_gromacs_topology_cmap(charmm36_top, force_field="generic")["passed"]
    assert not audit_gromacs_topology_cmap(charmm36_top, force_field="ff19sb")["passed"]

    # Valid ff19SB protonation variants (HID + HIE -> HIS) sharing XC1 must NOT collide.
    ff19sb_his = "\n".join([
        "[ cmaptypes ]",
        "C N XC1 C N\\",
        "1 2 2\\",
        "0.1 0.2 0.3 0.4",
        "[ moleculetype ]",
        "HIS2 3",
        "[ atoms ]",
        "1 C 1 MET C 1",
        "2 N 2 HID N 2",
        "3 XC1 2 HID CA 3",
        "4 C 2 HID C 4",
        "5 N 3 HIE N 5",
        "6 XC1 3 HIE CA 6",
        "7 C 3 HIE C 7",
        "8 N 4 MET N 8",
        "[ cmap ]",
        "1 2 3 4 5 1",
        "4 5 6 7 8 1",
    ])
    res_his = audit_gromacs_topology_cmap(ff19sb_his, force_field="ff19sb")
    assert res_his["passed"] and res_his["collisions"] == []

    # #ifdef/#else must report CMAP_UNRESOLVED_PREPROCESSOR, NOT false CMAP_DUPLICATE_TYPE_KEY.
    ifdef_top = "\n".join([
        "#ifdef ALT_CMAP",
        "[ cmaptypes ]",
        "C N XC C N 1 1 1 0",
        "#else",
        "[ cmaptypes ]",
        "C N XC C N 1 1 1 1",
        "#endif",
    ])
    res_pp = audit_gromacs_topology_cmap(ifdef_top)
    assert res_pp["violations"] == ["CMAP_UNRESOLVED_PREPROCESSOR"]
    assert res_pp["unresolved_preprocessor"] == 1

    # C preprocessor directives with whitespace after '#' must also be caught.
    spaced_pp = "\n".join([
        '# include "maps.itp"',
        "# ifdef ALT_CMAP",
        "[ cmaptypes ]",
        "C N XC C N 1 1 1 0",
        "# else",
        "[ cmaptypes ]",
        "C N XC C N 1 1 1 1",
        "# endif",
    ])
    res_spaced = audit_gromacs_topology_cmap(spaced_pp)
    assert set(res_spaced["violations"]) == {"CMAP_UNRESOLVED_INCLUDES", "CMAP_UNRESOLVED_PREPROCESSOR"}
    assert "CMAP_DUPLICATE_TYPE_KEY" not in res_spaced["violations"]


# ---------------------------------------------------------------------------
# S7: Precision breaker allowlist, FP16/md_classical, bf16 ULP, NVE spike
# ---------------------------------------------------------------------------
def test_s7_precision_allowlist_ulp_bf16_and_nve_excursion():
    # Every previously leaked catastrophic combination must now be blocked.
    for workload, regime in [
        ("qm_dft", PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        ("mlip", PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        ("mlip", PrecisionRegime.TF32),
        ("mlip", PrecisionRegime.FP16),
        ("cofolding_diffusion", PrecisionRegime.BF16_GLOBAL),
        ("cofolding_diffusion", PrecisionRegime.TF32),
        ("cofolding_trunk", PrecisionRegime.BF16_GLOBAL),
        ("md_classical", PrecisionRegime.FP16),
        ("md_classical", PrecisionRegime.BF16_GLOBAL),
    ]:
        v = validate_precision_regime(workload, regime)
        assert v is not None and v.code == "FORBIDDEN_PRECISION_REGIME"

    assert validate_precision_regime("md_classical", PrecisionRegime.FP32) is None
    assert validate_precision_regime("md_classical", PrecisionRegime.FP64) is None

    # audit_float_ulp_budget supports bf16 and returns ContractViolation on fp16 overflow.
    bf16_v = audit_float_ulp_budget(-255.5, "bf16", max_ulp_eV=1e-4)
    assert bf16_v is not None and bf16_v.code == "FLOAT_ULP_BUDGET_EXCEEDED"
    assert bf16_v.details["ulp_eV"] == 2.0
    assert audit_float_ulp_budget(0.0, "bf16") is None
    fp16_ovf = audit_float_ulp_budget(65504.0, "fp16")
    assert fp16_ovf is not None and fp16_ovf.code == "FLOAT_OVERFLOW"

    # Symmetric NVE spike with zero OLS slope must fail NVE_ENERGY_EXCURSION.
    v_spike = audit_nve_energy_drift([0.0, 1.0, 2.0], [0.0, 5000.0, 0.0])
    assert v_spike is not None and v_spike.code == "NVE_ENERGY_EXCURSION"
    assert v_spike.details["drift_kj_mol_ns"] == pytest.approx(0.0)
    assert v_spike.details["max_excursion_kj_mol"] == pytest.approx(5000.0)


# ---------------------------------------------------------------------------
# S8: Two-Condition Law in predict_ncrit_boundary, spin/np.int64 in calc state
# ---------------------------------------------------------------------------
def test_s8_mlip_two_condition_law_units_and_calc_spin():
    bf16_res = predict_ncrit_boundary("bf16", -1.0, 50)
    assert not bf16_res["passed"] and bf16_res["regime"] == "BREACH"
    assert "INNER_PRECISION_BELOW_FP32" in bf16_res["violations"]
    assert "FP32" in bf16_res["prescription"] and "FP64-E0" in bf16_res["prescription"]

    # Units (eV, kJ/mol, Eh) + zero 2x ambiguity between n_crit and n_crit_conservative.
    ev_res = predict_ncrit_boundary("fp32", -750.0, 250, unit="eV")
    assert ev_res["n_crit"] == 485
    assert ev_res["n_crit_conservative"] == ev_res["N_crit"] == 242
    assert ev_res["storage_unit"] == "eV"
    assert predict_ncrit_boundary("fp64", -100.0, 10, unit="kJ/mol")["storage_unit"] == "kJ/mol"
    assert predict_ncrit_boundary("fp64", -10.0, 10, unit="Eh")["storage_unit"] == "Eh"

    # Calculator state: spin carry-over, NSE check, np.int64 support, bool rejection.
    spin_leak = audit_mlip_calculator_state(0, 0, True, False, prev_spin=1, next_spin=3)
    assert not spin_leak["passed"] and "STALE_CALCULATOR_SPIN" in spin_leak["violations"]
    assert spin_leak["spin_leakage_risk"]

    non_nse = audit_mlip_calculator_state(0, 0, True, True, prev_spin=1, next_spin=3, is_nse=False)
    assert not non_nse["passed"] and "OPEN_SHELL_REQUIRES_NSE_MODEL" in non_nse["violations"]
    assert audit_mlip_calculator_state(0, 0, True, True, prev_spin=1, next_spin=3, is_nse=True)["passed"]

    # np.int64 accepted, bool rejected.
    np_leak = audit_mlip_calculator_state(np.int64(-1), np.int64(1), True, False)
    assert not np_leak["passed"] and np_leak["prev_charge"] == -1
    json.dumps(np_leak, allow_nan=False)
    with pytest.raises(ValueError):
        audit_mlip_calculator_state(True, 1, True, False)

    # First-use unreset nonzero charge/spin caught.
    fu_q = audit_mlip_calculator_state(None, -1, False, False)
    assert not fu_q["passed"] and "UNRESET_FIRST_USE_CHARGE" in fu_q["violations"]
    fu_s = audit_mlip_calculator_state(None, 0, False, False, next_spin=3)
    assert not fu_s["passed"] and "UNRESET_FIRST_USE_SPIN" in fu_s["violations"]

    # QM stream diagnostic blocking is never passed=True.
    diag = audit_qm_stream_policy("default", "default", cuda_launch_blocking=True)
    assert diag["status"] == "DIAGNOSTIC_ONLY" and not diag["passed"] and not diag["production_safe"]


# ---------------------------------------------------------------------------
# S9: GROMACS MDP key normalization, P3M-AD, redirects, stage1/2, parmchk2, cofactor
# ---------------------------------------------------------------------------
def test_s9_mdp_normalization_p3m_redirects_stage_parmchk2_and_cofactor():
    # Stripped hyphens/underscores in MDP keys must NOT hide thermal shock or PME.
    for shock_mdp in [
        "genvel = yes\nmass-repartition-factor = 3\n-notunepme\n",
        "gen-vel = yes\nmassrepartitionfactor = 3\n-notunepme\n",
        "GEN_VEL = yes\nMASS_REPARTITION-FACTOR = 3\n-notunepme\n",
    ]:
        r = audit_gromacs_mdp_hmr(shock_mdp)
        assert not r["passed"] and "HMR_GEN_VEL_THERMAL_SHOCK" in r["violations"]
        assert "620 K" in r["prescription"] and "zero velocities" in r["prescription"]

    for pme_mdp in [
        "coulomb-type = PME\n",
        "coulomb_type = PME\n",
        "vdw-type = PME\n",
        "coulombtype = P3M-AD\n",
    ]:
        r = audit_gromacs_mdp_hmr(pme_mdp)
        assert not r["passed"] and r["violations"] == ["PME_TUNING_UNVERIFIED"]

    # Blank defaults and shell redirects must not crash.
    blank_ok = audit_gromacs_mdp_hmr("gen-vel =\nmass-repartition-factor = 3\n-notunepme\n")
    assert blank_ok["passed"] and blank_ok["gen_vel"] is False
    redir_ok = audit_gromacs_mdp_hmr("coulombtype = PME\nmdrun = gmx mdrun -notunepme > md.log\n")
    assert redir_ok["passed"] and redir_ok["tunepme"] is False

    # Conflicting tuning flags must report PME_TUNING_CONFLICT.
    conflict = audit_gromacs_mdp_hmr("tunepme = yes\nmdrun = -notunepme\n")
    assert not conflict["passed"] and "PME_TUNING_CONFLICT" in conflict["violations"]

    # Stage1/Stage2 whitespace stripping and '?' rejection.
    assert audit_stage1_stage2_consistency({"C1": " R "}, {"C1": "R"}, 0.1)["passed"]
    with pytest.raises(ValueError, match="Unassigned"):
        audit_stage1_stage2_consistency({"C1": "?"}, {"C1": "?"}, 0.1)

    # parmchk2 attached getopt flags (-s2, -sgaff2), legitimate GAFF1 (-s 1), and -p bonus trap.
    assert audit_parmchk2_cli_flags(["parmchk2", "-i", "a.mol2", "-s2", "-o", "a.frcmod"])["passed"]
    r_sgaff2 = audit_parmchk2_cli_flags(["parmchk2", "-i", "a.mol2", "-sgaff2", "-o", "a.frcmod"])
    assert r_sgaff2["violations"] == ["PARMCHK2_GAFF2_STRING"]
    assert audit_parmchk2_cli_flags(["parmchk2", "-s", "1"], expected_ff="gaff1")["passed"]
    assert audit_parmchk2_cli_flags(["parmchk2", "-s1"], expected_ff="gaff1")["passed"]
    r_p_trap = audit_parmchk2_cli_flags(["parmchk2", "-s", "2", "-p", "/opt/gaff2.dat"])
    assert not r_p_trap["passed"] and "PARMCHK2_P_OVERRIDES_GAFF2_EMPIRICAL" in r_p_trap["violations"]

    # Cofactor pair-mask unverified by default when expected_cofactors is non-empty.
    r_unv = audit_cofactor_and_affinity_mask(["ZN"], ["ZN", "LIG"])
    assert not r_unv["passed"] and r_unv["violations"] == ["COFACTOR_PAIR_MASK_UNVERIFIED"]
    assert audit_cofactor_and_affinity_mask(["ZN"], ["ZN", "LIG"], require_pair_mask=False)["passed"]


# ---------------------------------------------------------------------------
# S10: CIF 1.1 loop_1/global_, 6-tuple covalent bonds, PDB insertion codes
# ---------------------------------------------------------------------------
def test_s10_covalent_cif_keywords_six_tuple_and_insertion_codes():
    cif_loop1 = """data_test
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_auth_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_auth_atom_id
loop_1 disulf A 10 SG A 99 SG
global_
"""
    # Must NOT drop row loop_1 or crash on trailing global_.
    ok_6 = audit_covalent_cif_export(cif_loop1, [("A", 10, "SG", "A", 99, "SG")])
    assert ok_6["passed"] and ok_6["n_matched"] == 1
    # Must catch wrong partner-2 seq_id (50 vs 99) via 6-tuple!
    bad_6 = audit_covalent_cif_export(cif_loop1, [("A", 10, "SG", "A", 50, "SG")])
    assert not bad_6["passed"] and bad_6["n_matched"] == 0

    # PDB insertion codes (1A, 1B) and mmCIF non-polymer '.' must not crash.
    pdb = [("L", "1"), ("L", "1A"), ("L", "1B"), ("L", "2"), ("Z", ".")]
    cif_label = [("L", 1), ("L", 2), ("L", 3), ("L", 4), ("Z", ".")]
    res = audit_cif_vs_pdb_residue_indexing(pdb, pdb, cif_label, ("L", 1, 2))
    assert res["divergent"] and "CIF_LABEL_CONTIG_DIVERGENCE" in res["violations"]
    assert "INCOMPLETE_OR_AMBIGUOUS_AUTHOR_CONTIG" not in res["violations"]


# ---------------------------------------------------------------------------
# S11: MD occupancy missing core, empty frames, NaN, duplicate core, box, PME
# ---------------------------------------------------------------------------
def test_s11_md_audit_validation_and_triclinic_pbc():
    # Missing core residue C2 must not raise KeyError.
    res, vs = audit_pocket_occupancy_periodic({"C1": [3.0, 3.0, 3.0, 3.0]}, ["C1", "C2"])
    assert res.t0_core_contacts == 1 and res.second_half_core_ge50 == 1
    assert res.union_min_illusion_detected and [v.code for v in vs] == ["UNION_MIN_OCCUPANCY_ILLUSION"]

    # Empty frames, unequal length, NaN peripheral residue, negative distance, duplicate core must raise.
    with pytest.raises(ValueError):
        audit_pocket_occupancy_periodic({"C1": []}, ["C1"])
    with pytest.raises(ValueError):
        audit_pocket_occupancy_periodic(
            {"C1": [9.0, 9.0, 9.0, 9.0], "EDGE": [3.0, 3.0, float("nan"), 3.0]},
            ["C1", "C2"],
        )
    with pytest.raises(ValueError, match="duplicate"):
        audit_pocket_occupancy_periodic({"C1": [3.0, 3.0, 3.0, 3.0]}, ["C1", "C1"])
    with pytest.raises(ValueError, match="duplicate"):
        check_t0_core_gate({"C1": 3.0}, ["C1", "C1"])

    # Zero box length must raise; triclinic 3x3 box supported cleanly.
    with pytest.raises(ValueError):
        minimum_image_distance(np.zeros(3), np.ones(3), np.zeros(3))
    rhombic = np.array([[10.0, 0.0, 0.0], [5.0, 8.6602540378, 0.0], [0.0, 0.0, 10.0]])
    # Point at lattice vector a + b shifted by (0.5, 0, 0) has minimum image distance 0.5 A.
    d_tri = minimum_image_distance(np.zeros(3), rhombic[0] + rhombic[1] + np.array([0.5, 0.0, 0.0]), rhombic)
    assert d_tri == pytest.approx(0.5, abs=1e-6)

    # Boolean contact flags must never coerce False -> 0.0 A or True -> 1.0 nm.
    with pytest.raises(ValueError, match="boolean"):
        check_t0_core_gate({"C1": False, "C2": False}, ["C1", "C2"])
    with pytest.raises(ValueError, match="boolean"):
        audit_pocket_occupancy_periodic({"C1": [False, False], "C2": [False, False]}, ["C1", "C2"])
    with pytest.raises(ValueError, match="boolean"):
        audit_pocket_occupancy_periodic({"C1": [False, 3.0], "C2": [3.0, 3.0]}, ["C1", "C2"])
    with pytest.raises(ValueError, match="boolean"):
        check_pme_grid_homogeneity([(64, 64, 64), (64, 64, 64)], replica_rcoulomb_nm=[True, True])

    # PME homogeneity accepts list grids, rejects empty, catches rcoulomb drift.
    assert check_pme_grid_homogeneity([[64, 64, 64], [64, 64, 64]]) is None
    with pytest.raises(ValueError):
        check_pme_grid_homogeneity([])
    v_rc = check_pme_grid_homogeneity([(64, 64, 64), (64, 64, 64)], replica_rcoulomb_nm=[1.0, 1.15])
    assert v_rc is not None and v_rc.code == "HETEROGENEOUS_PME_RCOULOMB"


# ---------------------------------------------------------------------------
# S12: scatter bounds, metadata, docking, tail_fallback, certifier, runner, L1, CLI
# ---------------------------------------------------------------------------
def test_s12_scatter_bounds_numpy_and_torch():
    # NumPy out-of-bounds / negative wrapping / bad shape must fail.
    with pytest.raises(IndexError):
        guarded_single_graph_scatter_sum(np.array([10.0, 20.0]), np.array([0, -1]), num_graphs=2)
    with pytest.raises(IndexError):
        guarded_single_graph_scatter_sum(np.array([10.0, 20.0, 30.0]), np.array([0, 1, 0]), num_graphs=1)
    with pytest.raises(ValueError):
        guarded_single_graph_scatter_sum(np.zeros((2, 2)), np.zeros((2, 2), dtype=np.int64), num_graphs=1)

    torch = pytest.importorskip("torch")
    with pytest.raises(IndexError):
        guarded_single_graph_scatter_sum(
            torch.tensor([10.0, 20.0, 30.0]),
            torch.tensor([0, 1, 0]),
            num_graphs=1,
            force_guard=True,
        )


def test_s12_metadata_docking_and_tail_fallback_edge_cases():
    # NaN atol rejected.
    with pytest.raises(ValueError):
        audit_bfactor_coordinate_alignment("d0", [0.1], [0.9], atol=float("nan"))
    # Multi-char chain ID "AA" no longer splits into ("A", "A").
    assert audit_multichain_binder_assignment("AA", "B", "AA_B") is None
    # Whitespace around "." in mmCIF nonpolymer label_seq_id stripped cleanly.
    assert audit_mmcif_nonpolymer_label_seq_id([{"entity_type": "non-polymer", "label_seq_id": " . "}]) == []
    # Duplicate chain_auth_seq_ids rejected; reordered hotspot sets accepted.
    with pytest.raises(ValueError, match="duplicate"):
        audit_residue_index_mapping([1], [1, 1, 2], [1])
    assert audit_residue_index_mapping([36, 40], list(range(24, 50)), [17, 13]) == []

    # Bare str ligand_ids and bool base_seed rejected.
    with pytest.raises(TypeError):
        build_docking_manifest("Uni-Dock", "1.2.0", "ligA", seed=1, batch_size=1)
    with pytest.raises(TypeError):
        derive_per_input_seed(True, "CCO")

    # TopMarginGuard supports lower-is-better docking scores; DualStagePoseLock supports automorphisms.
    dock_guard = TopMarginGuard(min_margin=0.5, higher_is_better=False)
    assert dock_guard.audit(-9.5, -8.8) is None
    assert dock_guard.audit(-9.0, -8.8).code == "TOP1_FLIP_RISK"
    pose_lock = DualStagePoseLock(max_ligand_rmsd_A=0.5)
    a = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0], [2.0, -1.0, 0.0]])
    b_flipped = a[[0, 1, 3, 2]]  # 180-deg symmetric flip of atoms 2 & 3
    assert pose_lock.audit(a, b_flipped) is not None
    assert pose_lock.audit(a, b_flipped, automorphisms=[[0, 1, 2, 3], [0, 1, 3, 2]]) is None


def test_s12_certifier_tiered_runner_l1_skip_and_cli(tmp_path: Path, capsys, monkeypatch):
    art = tmp_path / "bench.csv"
    art.write_text("k,v\na,1\n", encoding="utf-8")
    good_base = BaselineBinding("repo", "v1", "default", "gpu", "fixture")
    # Blank BaselineBinding, NaN energy, negative VRAM must raise.
    with pytest.raises(ValueError, match="BaselineBinding"):
        create_equivalence_certificate("C1", "tool", "exact", BaselineBinding("", "v1", "d", "g", "f"), [2.0],
                                       integrity_pass_rate=1.0, parity_bounds={"k": 0}, artifact_paths={"bench.csv": art})
    with pytest.raises(ValueError, match="energy_delta_pct"):
        create_equivalence_certificate("C1", "tool", "exact", good_base, [2.0], integrity_pass_rate=1.0,
                                       parity_bounds={"k": 0}, energy_delta_pct=float("nan"), artifact_paths={"bench.csv": art})
    with pytest.raises(ValueError, match="vram_ratio"):
        create_equivalence_certificate("C1", "tool", "exact", good_base, [2.0], integrity_pass_rate=1.0,
                                       parity_bounds={"k": 0}, vram_ratio=-5.0, artifact_paths={"bench.csv": art})

    cert = create_equivalence_certificate("C1", "tool", "exact", good_base, [2.0], integrity_pass_rate=1.0,
                                          parity_bounds={"k": 0}, artifact_paths={"bench.csv": art})
    assert verify_certificate_integrity(cert, tmp_path) == []
    assert verify_certificate_integrity(replace(cert, mode="bogus"), tmp_path)
    assert verify_certificate_integrity(replace(cert, artifact_sha256={}), tmp_path)
    escape_errs = verify_certificate_integrity(replace(cert, artifact_sha256={"../outside.txt": "0" * 64}), tmp_path)
    assert any("escapes root" in e for e in escape_errs)

    # TieredCertifiedRunner handles tuple-returning probes without crashing.
    v = ContractViolation("T", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.HIGH, "TUPLE_ERR", "bad")
    runner = TieredCertifiedRunner(
        lambda x: x,
        lambda x: 0,
        [lambda _, y: (v,) if y > 0 else ()],
        error_bound=lambda *_: 0.0,
        epsilon=0.0,
    )
    outs, audit = runner.run([1, 0])
    assert outs == [0, 0] and audit["n_fallback_triggered"] == 1

    # L1 probe returns passed=False when torch is unavailable (never silent passed=True).
    monkeypatch.setitem(sys.modules, "torch", None)
    skipped = run_l1_scatter_xmask_probe(lengths=[33])
    assert skipped.metrics.get("skipped") is True and skipped.passed is False
    monkeypatch.undo()

    # CLI: campaign missing --root exits cleanly with code 2 (no raw traceback).
    with pytest.raises(SystemExit) as exc:
        cli.main(["campaign", "--root", str(tmp_path / "missing_root")])
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "error:" in err and "Traceback" not in err

    # CLI: Latin-1 comments in .itp/.mdp (e.g. 0xC5 'Å') do not crash UTF-8 decode.
    latin_top = tmp_path / "latin.top"
    latin_top.write_bytes(b"; cutoff 10 \xc5\n[ atoms ]\n1 C 1 ALA C 1\n")
    assert cli.main(["audit-top", str(latin_top), "--json"]) == 0
    capsys.readouterr()

    # CLI: --notunepme does NOT silently override explicit tunepme = yes in .mdp (flags conflict).
    conflict_mdp = tmp_path / "conflict.mdp"
    conflict_mdp.write_bytes(b"; grid 10 \xc5\ntunepme = yes\n")
    assert cli.main(["audit-mdp", str(conflict_mdp), "--notunepme", "--json"]) == 1
    out_json = json.loads(capsys.readouterr().out)
    assert "PME_TUNING_CONFLICT" in out_json["violations"]

    # CLI: predict-boundary supports --inner-precision, --unit kj/mol & eh, and tf32.
    assert cli.main([
        "predict-boundary", "--precision", "bf16", "--e0-per-atom", "-1", "--n-atoms", "50", "--json"
    ]) == 1
    bf16_cli = json.loads(capsys.readouterr().out)
    assert "INNER_PRECISION_BELOW_FP32" in bf16_cli["violations"]
    assert cli.main([
        "predict-boundary", "--precision", "fp64", "--unit", "eh", "--e0-per-atom", "-10", "--n-atoms", "10", "--json"
    ]) == 0
    capsys.readouterr()


if importlib.util.find_spec("rdkit") is not None:
    def test_s5_s9_s10_rdkit_smiles_validation_ez_and_cli_template(tmp_path: Path, capsys):
        # Identical invalid SMILES must raise ValueError instead of short-circuiting to PASS.
        with pytest.raises(ValueError, match="Invalid stage SMILES"):
            audit_stage1_stage2_consistency({"x": "NOT_A_SMILES!!!"}, {"x": "NOT_A_SMILES!!!"}, 0.0)

        # E/Z isomer mismatch flags CIP_MISMATCH and prescription distinguishes canonical vs CIP featurization.
        ez = audit_smiles_order_chirality(["F/C=C/F", "F/C=C\\F"])
        assert not ez["equivalent"] and not ez["cip_preserved"] and "CIP_MISMATCH" in ez["violations"]
        assert "IUPAC CIP" in ez["prescription"]

        # CLI --template-smiles writes only when sanitized chemistry matches template.
        src = tmp_path / "ch4.sdf"
        out_ok = tmp_path / "ok.sdf"
        out_bad = tmp_path / "bad.sdf"
        src.write_text(_v2000_record("    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0"))
        assert cli.main(["audit-sdf", str(src), "--fix-out", str(out_ok), "--template-smiles", "C", "--json"]) == 1
        assert out_ok.exists()
        capsys.readouterr()
        with pytest.raises(SystemExit) as exc:
            cli.main(["audit-sdf", str(src), "--fix-out", str(out_bad), "--template-smiles", "CC", "--json"])
        assert exc.value.code == 2 and not out_bad.exists()
        capsys.readouterr()
