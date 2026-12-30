"""Domain checks use synthetic geometry and public evidence only."""

import json

import numpy as np
import pytest

from aidd_integrity.contracts import (
    ContactRetentionProbe,
    DualStagePoseLock,
    TopMarginGuard,
    audit_atropisomer_dihedral,
    audit_d_amino_acid_ramachandran,
    audit_float_ulp_budget,
    audit_ipsae_token_mask_alignment,
    audit_ligandmpnn_nonzero_ligand,
    audit_meeko_dummy_atoms,
    audit_mmcif_nonpolymer_label_seq_id,
    audit_multichain_binder_assignment,
    audit_nve_energy_drift,
    audit_pH74_charge_consistency,
    derive_per_input_seed,
    fp64_e0_energy_combine,
)
from aidd_integrity.probes import run_l1_scatter_xmask_probe


def test_cpu_scatter_probe_includes_tail_and_aligned_control():
    report = run_l1_scatter_xmask_probe(lengths=[501, 512], device="cpu")
    if report.metrics.get("skipped"):
        pytest.skip(report.metrics["reason"])
    assert report.passed and report.metrics["device"] == "cpu"
    assert [r["compiled_guard_sum"] for r in report.metrics["rows"]] == [501, 512]
    assert all(r["compiled_guard_grad_max_err"] == 0 for r in report.metrics["rows"])


def test_ordered_axial_sign_tracks_reflection_and_rigid_motion():
    xyz = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, 0, 1]])
    assert audit_atropisomer_dihedral(xyz, range(4), 1) is None
    assert audit_atropisomer_dihedral(xyz * [-1, 1, -1] + 4, range(4), 1) is None
    error = audit_atropisomer_dihedral(xyz * [1, 1, -1], range(4), 1)
    assert error.code == "ATROPISOMER_INVERSION"
    assert error.details["angle_deg"] == pytest.approx(-90)


def test_undefined_axial_sign_is_not_a_pass():
    for xyz in (np.zeros((4, 3)), [[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, 1, 0]]):
        error = audit_atropisomer_dihedral(xyz, range(4), 1)
        assert error.code == "ATROPISOMER_DEGENERATE"
        json.dumps(error.to_dict(), allow_nan=False)
    for bad in ([0, 0, 1, 2], [-1, 0, 1, 2], [0, 1, 2, 4]):
        with pytest.raises(ValueError):
            audit_atropisomer_dihedral(np.zeros((4, 3)), bad, -1)
    with pytest.raises(ValueError):
        audit_atropisomer_dihedral(np.zeros((4, 3)), range(4), 0)


def test_d_residue_helix_alert_wraps_angles_and_requires_both_coordinates():
    assert audit_d_amino_acid_ramachandran(-60, -45, True)
    assert audit_d_amino_acid_ramachandran(300, 315, True)
    assert audit_d_amino_acid_ramachandran(-60, -45, False) is None
    assert audit_d_amino_acid_ramachandran(-60, 140, True) is None
    assert audit_d_amino_acid_ramachandran(60, 45, True) is None
    with pytest.raises(ValueError):
        audit_d_amino_acid_ramachandran(np.nan, 45, True)


def test_meeko_checks_both_columns_without_matching_protein_gamma_carbon():
    assert audit_meeko_dummy_atoms(["CG", "C1"], ["C", "C"]) == []
    assert audit_meeko_dummy_atoms(
        ["N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"],
        ["N", "C", "C", "O", "C", "C", "C", "C"],
    ) == []
    error, = audit_meeko_dummy_atoms(["CG0", "CG1", "C", "G0"], ["C", " CG12 ", "G1", "G0"])
    assert error.details["atom_indices"] == [0, 1, 2, 3]
    with pytest.raises(ValueError):
        audit_meeko_dummy_atoms(["CG0"], [])


def test_charge_compared_with_curated_microstate():
    assert audit_pH74_charge_consistency(-1, -1, "CC(=O)[O-]") is None
    error = audit_pH74_charge_consistency(0, -1, "CC(=O)[O-]")
    assert error.details["expected_ph74_charge"] == -1
    with pytest.raises(ValueError):
        audit_pH74_charge_consistency(0.25, 0, "CO")


def test_fp32_magnitude_spacing_and_fp64_recovery():
    e = -687589.3532
    error = audit_float_ulp_budget(e, "fp32")
    assert error.details["ulp_eV"] == 0.0625
    assert error.details["ulp_kcal_mol"] == pytest.approx(1.4413, abs=5e-5)
    assert audit_float_ulp_budget(-e, np.float32, 0.0625) is None
    assert audit_float_ulp_budget(e, np.dtype("float64")) is None
    assert audit_float_ulp_budget(0.0, "float32") is None


def test_energy_precision_rejects_nonfloating_and_nonfinite_inputs():
    for e, dtype in [(1.0, "int32"), (np.inf, "fp32")]:
        with pytest.raises(ValueError):
            audit_float_ulp_budget(e, dtype)
    overflow = audit_float_ulp_budget(1e20, "float16")
    assert overflow is not None and overflow.code == "FLOAT_OVERFLOW"


def test_fp64_reduction_preserves_interactions_lost_in_single_precision():
    interaction = np.array([1e8, 1, -1e8], dtype=np.float32)
    assert interaction.sum() == 0
    e0 = {1: -1.25, 8: -1000000.125}
    assert fp64_e0_energy_combine([1, 8, 1], e0, interaction) == -1000001.625
    with pytest.raises(KeyError):
        fp64_e0_energy_combine([1, 6, 8], e0, interaction)
    with pytest.raises(ValueError):
        fp64_e0_energy_combine([1, 8], e0, interaction)


def test_nve_drift_is_two_sided_and_handles_irregular_times():
    t = np.array([0, 1, 3, 4])
    assert audit_nve_energy_drift(t, 1e6 + 0.5 * t) is None
    assert audit_nve_energy_drift(t, -t).details["drift_kj_mol_ns"] == pytest.approx(-1)
    assert audit_nve_energy_drift(t, 2 * t).details["drift_kj_mol_ns"] == pytest.approx(2)


def test_nve_requires_time_alignment():
    for t, e in [([0], [1]), ([0, 0], [1, 2]), ([1, 2], [3]), ([0, 1], [1, np.nan])]:
        with pytest.raises(ValueError):
            audit_nve_energy_drift(t, e)


def test_margin_accepts_boundary_and_rejects_tie():
    guard = TopMarginGuard()
    assert guard.audit(0.005, 0) is None
    assert guard.audit(0.0012, 0).code == "TOP1_FLIP_RISK"
    assert guard.audit(0.9, 0.9)
    for first, second in [(0, 1), (np.nan, 1)]:
        with pytest.raises(ValueError):
            guard.audit(first, second)


def test_pose_lock_preserves_receptor_frame_and_uses_per_atom_rmsd():
    guard = DualStagePoseLock()
    a = np.array([[0, 0, 0], [0, 1, 2]])
    assert guard.audit(a, a + [2, 0, 0]) is None
    assert guard.audit(a, a + [0, 3, 0]).details["ligand_rmsd_A"] == 3
    for b in (a[:1], a * np.nan, np.array([])):
        with pytest.raises(ValueError):
            guard.audit(a, b)


def test_contact_retention_measures_identity_and_deduplicates():
    probe = ContactRetentionProbe()
    assert probe.audit(range(10), range(7)) is None
    assert probe.audit(range(10), [1] * 10).details["retention"] == 0.1
    assert probe.audit({("A", "B")}, {("C", "D")}).details["retention"] == 0
    with pytest.raises(ValueError):
        probe.audit([], [])


def test_probes_reject_invalid_thresholds():
    for cls, value in [(ContactRetentionProbe, 1.1), (TopMarginGuard, -1), (DualStagePoseLock, np.nan)]:
        with pytest.raises(ValueError):
            cls(value)


def test_nonpolymer_labels_use_entity_metadata():
    rows = [{"entity_type": "polymer", "label_seq_id": 42},
            {"entity_type": "non-polymer", "label_seq_id": "."},
            {"is_polymer": False, "label_seq_id": None}]
    assert audit_mmcif_nonpolymer_label_seq_id(rows) == []
    rows.extend([{"entity_type": "nonpolymer", "label_seq_id": "4"},
                 {"entity_type": "water", "label_seq_id": 1}])
    error, = audit_mmcif_nonpolymer_label_seq_id(rows)
    assert error.details["row_indices"] == [3, 4]


def test_pae_mask_rejects_truncation():
    assert audit_ipsae_token_mask_alignment(19, 19) is None
    assert audit_ipsae_token_mask_alignment(19, 15)
    with pytest.raises(ValueError):
        audit_ipsae_token_mask_alignment(0, 0)


def test_ligand_drop_and_partial_parse_are_distinguishable():
    assert audit_ligandmpnn_nonzero_ligand(12, 0).code == "LIGANDMPNN_LIGAND_ERASED"
    assert audit_ligandmpnn_nonzero_ligand(12, 11).code == "LIGAND_HEAVY_COUNT_MISMATCH"
    assert audit_ligandmpnn_nonzero_ligand(12, 12) is None
    assert audit_ligandmpnn_nonzero_ligand(0, 0) is None


def test_binder_chain_collision_and_missing_target_chain():
    audit = audit_multichain_binder_assignment
    assert audit(["A", "B"], "B", "A_B")
    assert audit(["A", "B"], "C", "A_C")
    assert audit(["A", "B"], "C", "AB_B")
    assert audit(["A", "B"], "C", "AB_C") is None
    assert audit("A,B", "C", "A,B_C") is None
    assert audit(["AA", "BC"], "Z", "BC,AA_Z") is None
    assert audit(["A"], "B", "A_B") is None


def test_per_input_seed_is_independent_of_batch_position():
    inputs = ["CCO", "CC(=O)[O-]", "CCC"]
    a = {p: derive_per_input_seed(0, p) for p in inputs}
    assert a == {p: derive_per_input_seed(0, p) for p in reversed(inputs)}
    assert len(set(a.values())) == len(inputs)
    assert all(0 <= s < 2**32 for s in a.values())
    assert a["CCO"] != derive_per_input_seed(1, "CCO")
    assert derive_per_input_seed(12, "3") != derive_per_input_seed(1, "23")
