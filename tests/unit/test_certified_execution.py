"""Positive controls, escaped errors and audit accounting for (epsilon, Phi)."""

import json
from dataclasses import replace

import pytest

from aidd_integrity.accel import (
    CertificationError, TieredCertifiedRunner, create_equivalence_certificate, verify_certificate_integrity,
)
from aidd_integrity.contracts import TopMarginGuard, audit_meeko_dummy_atoms
from aidd_integrity.schema import BaselineBinding


@pytest.mark.parametrize("tier", [1, 2])
def test_tail_only_reference_calls_and_order(tier):
    calls = []
    def reference(i):
        calls.append(i)
        return (1.0, 0.0)

    runner = TieredCertifiedRunner(
        lambda i: [(0.9, 0.1), (0.9, 0.899), (0.5, 0.0)][i], reference,
        [lambda _, scores: TopMarginGuard().audit(*scores)],
        error_bound=lambda i, scores: 1 - scores[0], epsilon=lambda i: 0.2, tier=tier,
    )
    outputs, audit = runner.run(iter(range(3)), reference_seconds=0.25)
    assert calls == [1, 2]
    assert outputs == [(0.9, 0.1), (1.0, 0.0), (1.0, 0.0)]
    assert audit["n_total"] == audit["n_fast_accepted"] + audit["n_fallback_triggered"] == 3
    assert audit["n_fast_accepted"] == 1 and audit["fallback_rate"] == 2 / 3
    assert audit["samples"][0]["tier0"] is None
    assert audit["samples"][1]["fast"]["violations"] == ["TOP1_FLIP_RISK"]
    assert audit["samples"][2]["fast"]["violations"] == ["EPSILON_EXCEEDED"]
    assert audit["certified"] and audit["tail_error_rate"] == 0
    assert audit["effective_speedup"] == pytest.approx(0.25 / audit["elapsed_seconds"])
    assert audit["probes_under_10ms"] == (audit["max_probe_ms"] < 10)
    json.dumps(audit, allow_nan=False)


def test_pass_at_epsilon_no_unmeasured_speedup():
    runner = TieredCertifiedRunner(
        lambda x: x, lambda x: pytest.fail("unnecessary fallback"),
        [lambda _, y: audit_meeko_dummy_atoms([y], ["C"])],
        epsilon=0.1, error_bound=lambda *_: 0.1,
    )
    outputs, report = runner.run(["C1", "CG"])
    assert outputs == ["C1", "CG"]
    assert report["n_fallback_triggered"] == 0 and report["effective_speedup"] is None


def test_failed_reference_withholds_results_and_reports_actual_tail_error_rate():
    runner = TieredCertifiedRunner(
        lambda _: "G0", lambda x: x, [lambda _, y: audit_meeko_dummy_atoms([y], ["C"])],
        error_bound=lambda *_: 0, epsilon=0,
    )
    with pytest.raises(CertificationError) as exc:
        runner.run(["C", "CG0"])
    report = exc.value.audit
    assert not report["certified"]
    assert report["n_tail_errors"] == 1 and report["tail_error_rate"] == 0.5
    assert report["samples"][1]["tier0"]["violations"] == ["MEEKO_RESIDUAL_GLUE"]


def test_unusable_numerical_witness_forces_fallback_without_nan_in_json():
    runner = TieredCertifiedRunner(
        lambda x: x, lambda _: 0, [lambda *_: None], epsilon=0, error_bound=lambda _, y: y,
    )
    outputs, report = runner.run([float("nan"), -1, float("inf")])
    assert outputs == [0, 0, 0]
    assert all(r["fast"]["violations"] == ["INVALID_ERROR_BOUND"] for r in report["samples"])
    json.dumps(report, allow_nan=False)


def test_runner_invalid_claims_raise():
    config = dict(fast_fn=str, reference_fn=str, probes=[lambda *_: None],
                  epsilon=0, error_bound=lambda *_: 0)
    for setting in ({"probes": []}, {"tier": 0}, {"epsilon": -1}):
        with pytest.raises(ValueError):
            TieredCertifiedRunner(**(config | setting)).run([1])
    runner = TieredCertifiedRunner(**config)
    with pytest.raises(ValueError):
        runner.run([])
    with pytest.raises(ValueError):
        runner.run([1], reference_seconds=0)


@pytest.fixture
def certificate_args(tmp_path):
    data = tmp_path / "bench.csv"
    data.write_text("case,pass\ncontrol,1\n")
    return dict(certificate_id="control", tool="array", mode="bounded",
                baseline=BaselineBinding("public", "v1", "serial", "cpu", "control"),
                paired_speedups=[1, 2, 3], integrity_pass_rate=1.0, parity_bounds={"max": 0.1},
                artifact_paths={data.name: data})


def test_certifier_detects_tampered_and_missing_artifacts(certificate_args, tmp_path):
    cert = create_equivalence_certificate(**certificate_args)
    p = tmp_path / "bench.csv"
    p.write_text("case,pass\ncontrol,0\n")
    assert "mismatch" in verify_certificate_integrity(cert, tmp_path)[0]
    p.unlink()
    assert "missing" in verify_certificate_integrity(cert, tmp_path)[0]


def test_certifier_rejects_invalid_evidence(certificate_args):
    for arg in ({"mode": "unknown"}, {"paired_speedups": []}, {"paired_speedups": [-1]},
                {"integrity_pass_rate": 1.1}, {"paired_speedups": [float("nan")]}, {"parity_bounds": {}}):
        with pytest.raises(ValueError):
            create_equivalence_certificate(**(certificate_args | arg))


def test_incomplete_integrity_cannot_be_approved(certificate_args, tmp_path):
    cert = create_equivalence_certificate(**(certificate_args | {"integrity_pass_rate": 0.9}))
    assert not cert.approved_for_production
    assert verify_certificate_integrity(replace(cert, approved_for_production=True), tmp_path)
    assert verify_certificate_integrity(replace(cert, speedup_iqr=(4.0, 6.0)), tmp_path)
