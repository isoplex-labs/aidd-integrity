"""Integration checks for the extensible Supplementary Master Registry (Tables S1 & S2)."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_supplementary_registry_in_sync_and_evidence_paths_exist():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "build_supplementary_registry.py"), "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Registry out of sync: {proc.stdout}\n{proc.stderr}"

    reg_path = ROOT / "registry" / "master_silent_failures_registry.json"
    s1_csv = ROOT / "evidence" / "tables" / "SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv"
    s2_csv = ROOT / "evidence" / "tables" / "SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv"
    md_path = ROOT / "manuscript" / "SUPPLEMENTARY_MASTER_REGISTRY.md"

    for p in (reg_path, s1_csv, s2_csv, md_path):
        assert p.is_file(), f"Missing generated supplementary file: {p}"

    payload = json.loads(reg_path.read_text(encoding="utf-8"))
    summary = payload["summary"]
    records = payload["records"]
    controls = payload["controls"]

    active = [r for r in records if r["category"] == "active_verified"]
    hist = [r for r in records if r["category"] == "historical_or_open_issue"]
    sec = [r for r in records if r["category"] == "secondary_boundary"]

    assert summary["active_verified_total"] == len(active) >= 160
    assert summary["historical_or_open_issue_controls"] == len(hist) >= 8
    assert summary["secondary_boundary_total"] == len(sec) >= 3
    assert summary["positive_and_negative_controls_s2_total"] == len(controls) >= 55

    valid_principles = {"P1", "P2", "P3", "P4", "B0"}
    seen_ids: set[str] = set()
    for rec in records:
        assert rec["atlas_id"] not in seen_ids, f"Duplicate atlas_id: {rec['atlas_id']}"
        seen_ids.add(rec["atlas_id"])
        assert rec["principle"] in valid_principles
        ev = ROOT / rec["evidence_path"]
        assert ev.exists(), f"Missing evidence_path for {rec['atlas_id']} ({rec['origin_id']}): {rec['evidence_path']}"

    with s1_csv.open(encoding="utf-8", newline="") as f:
        s1_rows = list(csv.DictReader(f))
    with s2_csv.open(encoding="utf-8", newline="") as f:
        s2_rows = list(csv.DictReader(f))

    assert len(s1_rows) == len(records)
    assert len(s2_rows) == len(controls)
