"""Unit and integration tests for the 24-family diagnostic probe suite (192 paired cases) and extended guards."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from aidd_integrity.benchmark import PROBE_FAMILIES, build_paired_corpus, run_live_toolchain_probes, run_probe_benchmark

ROOT = Path(__file__).resolve().parents[2]


def test_atlas_probe_bench_192_cases_full_recall_and_zero_fpr():
    corpus = build_paired_corpus()
    assert len(PROBE_FAMILIES) == 24
    assert len(corpus) == 192
    assert sum(1 for c in corpus if c.is_fault) == 96
    assert sum(1 for c in corpus if not c.is_fault) == 96

    res = run_probe_benchmark(principle_filter="all", repeats=2)
    ab = res["overall_comparison"]["atlas_probe_bench"]
    ex = res["overall_comparison"]["exit_and_finite"]
    rf = res["overall_comparison"]["ref_free_geometry"]
    sc = res["overall_comparison"]["self_confidence"]

    assert ab["tp"] == 96
    assert ab["fn"] == 0
    assert ab["tn"] == 96
    assert ab["fp"] == 0
    assert ab["recall"] == 1.0
    assert ab["specificity"] == 1.0
    assert ab["mcc"] == 1.0

    # Standard baselines miss the overwhelming majority of silent failures
    assert ex["recall"] < 0.05
    assert rf["recall"] < 0.20
    assert sc["recall"] < 0.10

    # Guard remediation checks must achieve 100% recovery
    rem = res["remediation_verification"]
    assert rem["n_tested"] >= 6
    assert rem["exact_recovery_rate"] == 1.0


def test_atlas_probe_bench_principle_filter_and_cli(tmp_path: Path):
    for p, expected_cases in (("P1", 56), ("P2", 48), ("P3", 40), ("P4", 32), ("B0", 16)):
        sub = run_probe_benchmark(principle_filter=p, repeats=1)
        assert sub["n_cases_total"] == expected_cases
        assert sub["overall_comparison"]["atlas_probe_bench"]["mcc"] == 1.0

    out_json = tmp_path / "bench_report.json"
    proc = subprocess.run(
        [sys.executable, "-m", "aidd_integrity.cli", "benchmark", "--live", "--out", str(out_json)],
        cwd=ROOT,
        env={"PYTHONPATH": str(ROOT / "src")},
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"CLI benchmark failed: {proc.stdout}\n{proc.stderr}"
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["n_cases_total"] == 192
    assert "live_environment_probes" in payload
    lv = run_live_toolchain_probes()
    assert lv["n_uncaught"] == 0
