"""Offline unit tests for all five IntegrityContracts layers and EquivalenceCertifier."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from aidd_integrity.accel.certifier import create_equivalence_certificate, verify_certificate_integrity
from aidd_integrity.contracts import (
    PrecisionRegime,
    audit_amide_planarity,
    audit_bfactor_coordinate_alignment,
    audit_charge_spin_parity,
    audit_docking_reproducibility,
    audit_pocket_occupancy_periodic,
    audit_residue_index_mapping,
    audit_ring_closure,
    audit_sample_index_alignment,
    build_docking_manifest,
    check_pme_grid_homogeneity,
    check_t0_core_gate,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
    guarded_single_graph_scatter_sum,
    validate_precision_regime,
    verify_scatter_sum_equivalence,
)
from aidd_integrity.probes import (
    run_l2_precision_policy_probe,
    run_l3_stereo_synthetic_probe,
    run_l4_metadata_and_docking_probe,
    run_l5_md_pbc_and_pme_probe,
)
from aidd_integrity.schema import BaselineBinding


def test_l1_scatter_guard_numpy_and_equivalence() -> None:
    vals = np.ones(501, dtype=np.float32)
    idx = np.zeros(501, dtype=np.int64)
    out = guarded_single_graph_scatter_sum(vals, idx, num_graphs=1)
    assert float(out[0]) == pytest.approx(501.0)
    assert verify_scatter_sum_equivalence(501.0, 501.0, 501) is None
    v = verify_scatter_sum_equivalence(512.0, 501.0, 501)
    assert v is not None and v.code == "INDUCTOR_XMASK_DROP_OR_REDUCTION_DRIFT"


def test_l2_precision_circuit_breaker() -> None:
    assert validate_precision_regime("mlip", PrecisionRegime.BF16_GLOBAL) is not None
    assert validate_precision_regime("mlip", PrecisionRegime.FP32) is None
    assert validate_precision_regime("cofolding_diffusion", PrecisionRegime.FP8_E4M3_DIFFUSION) is not None
    assert run_l2_precision_policy_probe().passed


def test_l3_stereo_amide_and_ring_contracts() -> None:
    probe = run_l3_stereo_synthetic_probe()
    assert probe.passed
    assert probe.silent_corruption_detected
    c = np.zeros(3)
    v_ref = compute_tetrahedral_signed_volume(c, np.array([1, 0, 0]), np.array([0, 1, 0]), np.array([0, 0, 1]))
    _, vs = compare_chiral_volumes([("C1", v_ref, v_ref)])
    assert vs == []
    assert audit_amide_planarity([("A1", np.array([-1, 0, 0]), c, np.array([0, 1, 0]), np.array([1, 0, 0]))]) == []
    assert audit_ring_closure([("R1", c, np.array([1.33, 0, 0]))]) == []
    # Ionized Ibuprofenate (C13H17O2-): sum(Z)=111; charge=-1, spin=1 -> 112 even electrons (valid)
    ibu_z = [6] * 13 + [1] * 17 + [8] * 2
    assert audit_charge_spin_parity("Ibuprofen_anion", ibu_z, total_charge=-1, spin_multiplicity=1, initial_charges_sum=-1.0) == []
    # FairChem UMA silent default (charge=0, spin=1) while ASE initial_charges=-1 -> 2 CRITICAL violations!
    v_parity = audit_charge_spin_parity("Ibuprofen_anion", ibu_z, total_charge=0, spin_multiplicity=1, initial_charges_sum=-1.0)
    codes = {v.code for v in v_parity}
    assert codes == {"INITIAL_CHARGES_IGNORED", "ELECTRON_SPIN_PARITY_VIOLATION"}
    # Unphysical spin=0 accepted by UMA omol -> caught!
    v_spin0 = audit_charge_spin_parity("H2O", [8, 1, 1], total_charge=0, spin_multiplicity=0)
    assert [v.code for v in v_spin0] == ["UNPHYSICAL_SPIN_MULTIPLICITY"]


def test_l4_metadata_and_docking_contracts() -> None:
    assert run_l4_metadata_and_docking_probe().passed
    assert audit_sample_index_alignment([("d0", 1, 1), ("d1", 0, 0)]) == []
    assert audit_bfactor_coordinate_alignment("d0", [0.8, 0.9], [0.8, 0.9]) is None
    assert audit_residue_index_mapping([24, 26], [24, 25, 26], [1, 3], engine_is_one_based_array_index=True) == []

    m_ok = build_docking_manifest("Uni-Dock", "1.2.0", ["l1", "l2"], seed=12011, batch_size=64, omp_num_threads=1)
    assert audit_docking_reproducibility(m_ok, {"l1": -8.1, "l2": -7.2}, {"l1": -8.1, "l2": -7.2}) == []


def test_l5_md_contracts() -> None:
    assert run_l5_md_pbc_and_pme_probe().passed
    n_hits, v_ok = check_t0_core_gate({"C1": 3.5, "C2": 4.1, "C3": 7.0}, ["C1", "C2", "C3"])
    assert n_hits == 2 and v_ok is None
    res, v = audit_pocket_occupancy_periodic(
        {"C1": [3.5, 3.6, 3.7, 3.8], "C2": [3.9, 4.0, 4.1, 4.2]},
        core_residues=["C1", "C2"],
    )
    assert res.verdict == "TRUE_CORE_BOUND" and not res.union_min_illusion_detected and v == []
    assert check_pme_grid_homogeneity([(72, 72, 72), (72, 72, 72)]) is None


def test_equivalence_certifier_roundtrip(tmp_path: Path) -> None:
    art = tmp_path / "bench.csv"
    art.write_text("k,v\na,1\n", encoding="utf-8")
    cert = create_equivalence_certificate(
        certificate_id="CERT-TEST-01",
        tool="Uni-Dock 1.2.0",
        mode="exact",
        baseline=BaselineBinding(
            upstream_repo="dptech-corp/Uni-Dock",
            version_or_commit="1.2.0",
            default_mode="single-process batch=64 OMP=1",
            hardware="RTX PRO 5000 72GB",
            dataset_or_fixture="3HTB + 256 NCI",
        ),
        paired_speedups=[2.573, 2.659, 2.767],
        integrity_pass_rate=1.0,
        parity_bounds={"pose_exact_match": "7168/7168"},
        artifact_paths={"bench.csv": art},
    )
    assert cert.approved_for_production
    assert cert.speedup_median == pytest.approx(2.659)
    assert verify_certificate_integrity(cert, tmp_path) == []


def test_nonfinite_scores_and_missing_records_cannot_count_as_replays():
    manifest = build_docking_manifest("Uni-Dock", "1.2.0", ["a", "b", "c"], seed=12, batch_size=64)
    alerts = audit_docking_reproducibility(manifest, {"a": np.nan, "b": -2, "c": -3}, {"a": -1, "b": -1})
    missing, drift = alerts
    assert missing.details["empty_run_a"] == ["a"]
    assert missing.details["empty_run_b"] == ["c"]
    assert drift.details["repro_rate"] == 0
    with pytest.raises(ValueError):
        build_docking_manifest("Uni-Dock", "1.2.0", ["a", "a"], seed=12, batch_size=64)
    with pytest.raises(ValueError):
        build_docking_manifest("Uni-Dock", "1.2.0", ["a"], seed=12, batch_size=0)


def test_nonfinite_inputs_are_never_equivalent():
    assert audit_bfactor_coordinate_alignment("sample", [np.nan], [0.5]).code == "BFACTOR_INVALID_VALUES"
    assert audit_bfactor_coordinate_alignment("sample", [], []).code == "BFACTOR_INVALID_VALUES"
    with pytest.raises(ValueError):
        verify_scatter_sum_equivalence(np.nan, 2, 4)
    with pytest.raises(ValueError):
        compare_chiral_volumes([("C", -1, np.nan)])
    missing = np.array([np.nan, 1, 1])
    with pytest.raises(ValueError):
        compute_tetrahedral_signed_volume(missing, *np.eye(3))
    with pytest.raises(ValueError):
        audit_ring_closure([("bond", missing, np.zeros(3))])
