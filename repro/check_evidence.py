"""Rebuild derived public evidence in a disposable directory and compare with the archive."""

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def check_evidence():
    """Check actual builder output, including certificate hashes, without updating any baseline."""
    with tempfile.TemporaryDirectory(dir=ROOT / "repro") as tmp:
        stage = Path(tmp)
        for name in ("scripts", "dossiers", "evidence"):
            (stage / name).mkdir()
        for name in ("tier1_public", "tier2_probes"):
            shutil.copytree(ROOT / "evidence" / name, stage / "evidence" / name)
        for script in ("analyze_tier1_decision_impact.py", "build_master_ledger.py", "build_pareto_certificates.py"):
            dest = stage / "scripts" / script
            shutil.copyfile(ROOT / "scripts" / script, dest)
            subprocess.run([sys.executable, str(dest)], cwd=stage, check=True,
                           env={**os.environ, "PYTHONPATH": str(ROOT / "src")}, stdout=subprocess.DEVNULL)
        certificates = sorted((ROOT / "evidence/certificates").glob("*.json"))
        if {p.name for p in certificates} != {p.name for p in (stage / "evidence/certificates").glob("*.json")}:
            raise ValueError("Archived and regenerated certificate filenames differ")
        ledger = ROOT / "evidence/findings_ledger.json"
        summary = ROOT / "evidence/decision_impact/tier1_quantitative_summary.json"
        for path in [ledger, summary, *certificates]:
            rel = path.relative_to(ROOT)
            if json.loads(path.read_bytes()) != json.loads((stage / rel).read_bytes()):
                raise ValueError(f"Regenerated data differ from {rel}")
        rows = json.loads(ledger.read_bytes())["findings"]
        if len({r["finding_id"] for r in rows}) != len(rows):
            raise ValueError("Duplicate ledger IDs")
        for row in rows:
            refs = row["evidence_refs"]
            if not refs or any(not (ROOT / ref).is_file() for ref in refs):
                raise ValueError(f"Missing evidence for {row['finding_id']}")
        n = json.loads((ROOT / "evidence/certificates/pareto_frontier_summary.json").read_bytes())["n_certificates"]
        print(f"Verified {len(rows)} ledger entries, decision summary and {n} certificates against regenerated data.")


if __name__ == "__main__":
    check_evidence()
