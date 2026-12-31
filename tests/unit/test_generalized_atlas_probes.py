"""Unit tests for generalized cross-tool Atlas invariant probes (Round 7 completeness guards)."""

from __future__ import annotations

import numpy as np

from aidd_integrity.contracts import (
    audit_explicit_h_and_protide_context,
    audit_sequential_state_isolation,
    audit_so3_and_mirror_invariance,
)


def test_so3_and_mirror_invariance_catches_axis_locked_and_mirror_blind_evaluators() -> None:
    coords = np.array([
        [0.0, 0.0, 0.0],
        [1.52, 0.0, 0.0],
        [0.51, 1.41, 0.0],
        [0.48, 0.52, 1.29],
    ], dtype=np.float64)

    # 1. Clean SE(3)-invariant & chirality-aware signed tetrahedral volume passes both checks
    def clean_signed_vol(pts: np.ndarray) -> float:
        v1, v2, v3 = pts[1] - pts[0], pts[2] - pts[0], pts[3] - pts[0]
        return float(np.dot(np.cross(v1, v2), v3))

    res_clean = audit_so3_and_mirror_invariance(
        clean_signed_vol, coords, check_mirror=True, mirror_must_differ=True, tol=1e-9,
    )
    assert res_clean["passed"] is True
    assert res_clean["max_so3_deviation"] < 1e-12

    # 2. Lab-axis-locked scorer (simulating fpocket 30-point lab spiral / ODDT L1 norm) fails SO(3)
    def axis_locked_score(pts: np.ndarray) -> float:
        return float(np.sum(np.abs(pts[1:] - pts[0])))

    res_axis = audit_so3_and_mirror_invariance(axis_locked_score, coords, tol=1e-3)
    assert res_axis["passed"] is False
    assert any("SO3_ROTATION_NON_INVARIANT" in x for x in res_axis["violations"])

    # 3. Euclidean-only chirality-blind scorer (simulating Foldseek 3Di/lDDT or PoseBusters mol mode)
    def mirror_blind_score(pts: np.ndarray) -> float:
        return float(np.linalg.norm(pts[1] - pts[0]) + np.linalg.norm(pts[3] - pts[2]))

    res_mirror = audit_so3_and_mirror_invariance(
        mirror_blind_score, coords, check_mirror=True, mirror_must_differ=True, tol=1e-6,
    )
    assert res_mirror["passed"] is False
    assert "MIRROR_ENANTIOMER_BLINDNESS_DETECTED" in res_mirror["violations"]


def test_sequential_state_isolation_catches_instance_carryover_and_caller_mutation() -> None:
    # 1. Stateless clean runner passes
    def make_clean():
        return lambda d: np.array([d["val"] + d["charge"] * 10.0])

    r_ok = audit_sequential_state_isolation(
        make_clean,
        {"val": 1.0, "charge": -1},
        {"val": 2.0, "charge": 0},
        snapshot_fn=lambda d: dict(d),
    )
    assert r_ok["passed"] is True

    # 2. Stateful carryover + in-place caller dict pop (simulating AIMNet2ASE / DFT-D4 / openmmforcefields)
    def make_buggy():
        state = {"sticky_q": 0}

        def run(d: dict) -> np.ndarray:
            if d.get("charge", 0) != 0:
                state["sticky_q"] = d.pop("charge")
            else:
                d.pop("extra", None)
            return np.array([d["val"] + state["sticky_q"] * 10.0])

        return run

    r_bad = audit_sequential_state_isolation(
        make_buggy,
        {"val": 1.0, "charge": -1, "extra": 7},
        {"val": 2.0, "charge": 0, "extra": 9},
        snapshot_fn=lambda d: tuple(sorted(d.items())),
    )
    assert r_bad["passed"] is False
    assert "IN_PLACE_CALLER_INPUT_MUTATION" in r_bad["violations"]
    assert any("STATE_CARRYOVER_OUTPUT_DRIFT" in x for x in r_bad["violations"])


def test_explicit_h_and_protide_context_guard() -> None:
    clean = audit_explicit_h_and_protide_context(
        has_phosphoramidate_motif=True,
        assigned_phosphoramidate_charge=0,
        implicit_h_filter_pass=True,
        explicit_h_filter_pass=True,
        subsequent_default_logp=1.3101,
        fresh_default_logp=1.3101,
    )
    assert clean["passed"] is True

    flagged = audit_explicit_h_and_protide_context(
        has_phosphoramidate_motif=True,
        assigned_phosphoramidate_charge=1,
        implicit_h_filter_pass=True,
        explicit_h_filter_pass=False,
        cached_logp_include_hs_false=-0.42,
        subsequent_default_logp=-0.42,
        fresh_default_logp=1.3101,
    )
    assert flagged["passed"] is False
    assert len(flagged["violations"]) == 3
