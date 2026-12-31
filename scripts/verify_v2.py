#!/usr/bin/env python3
"""One-command v2 offline verification suite for aidd-integrity.

Verifies:
  1. All SHA-256 evidence manifests (tier1_public, native_core_hunt, supplementary_w19, supplementary_w20)
  2. Strict brand/host/private firewall scan (0 violations)
  3. Master supplementary registry parity (116 tools / 647 S1 / 170 S2)
  4. Pure-English bioRxiv v2 Supplementary CSV/Markdown zero-CJK audit (when present)
  5. Evidence ledger & certificate replay (repro/check_evidence.py)
  6. Full pytest unit & integration test suite
"""

from __future__ import annotations

import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\u3000-\u303f\uff00-\uffef]")


def verify_sha256_file(manifest: Path) -> list[str]:
    errors: list[str] = []
    if not manifest.exists():
        return [f"Missing manifest: {manifest}"]
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        target = manifest.parent / rel.strip().lstrip("*")
        if not target.exists():
            errors.append(f"Missing checksummed file: {target}")
            continue
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual != expected:
            errors.append(f"Checksum mismatch for {target}: {actual[:12]} != {expected[:12]}")
    return errors


def main() -> int:
    manifests = [
        ROOT / "evidence" / "tier1_public" / "SHA256SUMS",
        ROOT / "evidence" / "native_core_hunt" / "SHA256SUMS",
        ROOT / "evidence" / "supplementary_w19" / "SHA256SUMS",
        ROOT / "evidence" / "supplementary_w20" / "SHA256SUMS",
    ]
    for m in manifests:
        errs = verify_sha256_file(m)
        if errs:
            print(f"[FAIL] SHA256 {m.relative_to(ROOT)}:")
            for e in errs:
                print("  -", e)
            return 1
        print(f"[PASS] SHA256 {m.relative_to(ROOT)}")

    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}

    checks = [
        ("Firewall audit", [sys.executable, str(ROOT / "scripts" / "audit_firewall.py")]),
        ("Master registry check", [sys.executable, str(ROOT / "scripts" / "build_supplementary_registry.py"), "--check"]),
        ("Evidence ledger & certificates", [sys.executable, str(ROOT / "repro" / "check_evidence.py")]),
        ("Pytest full suite", [sys.executable, "-m", "pytest", "-q"]),
    ]
    for label, cmd in checks:
        res = subprocess.run(cmd, cwd=ROOT, env=env, check=False)
        if res.returncode != 0:
            print(f"[FAIL] {label} (exit {res.returncode})")
            return res.returncode
        print(f"[PASS] {label}")

    v2_dir = ROOT / "manuscript" / "biorxiv_v2"
    if v2_dir.exists():
        for csv_path in sorted(v2_dir.glob("Supplementary_Data_*.csv")):
            txt = csv_path.read_text(encoding="utf-8")
            if CJK_RE.search(txt):
                print(f"[FAIL] CJK character detected in pure-English CSV: {csv_path.relative_to(ROOT)}")
                return 1
        print(f"[PASS] Pure-English bioRxiv v2 CSV zero-CJK audit ({len(list(v2_dir.glob('Supplementary_Data_*.csv')))} CSVs)")

    print("VERIFY_V2_ALL_PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
