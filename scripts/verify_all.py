#!/usr/bin/env python3
"""Offline verification script: SHA-256 checksums, firewall scan, and doctor probes."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def verify_sha256_file(manifest: Path) -> list[str]:
    errors: list[str] = []
    if not manifest.exists():
        return [f"Missing manifest: {manifest}"]
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        target = manifest.parent / rel.strip()
        if not target.exists():
            errors.append(f"Missing checksummed file: {target}")
            continue
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual != expected:
            errors.append(f"Checksum mismatch for {target}: {actual[:12]} != {expected[:12]}")
    return errors


def main() -> int:
    errs = verify_sha256_file(ROOT / "evidence" / "tier1_public" / "SHA256SUMS")
    if errs:
        print("SHA256 VERIFICATION FAILED:")
        for e in errs:
            print("  -", e)
        return 1
    print("SHA256 VERIFICATION PASSED: evidence/tier1_public/SHA256SUMS")

    fw = subprocess.run([sys.executable, str(ROOT / "scripts" / "audit_firewall.py")], check=False)
    if fw.returncode != 0:
        return fw.returncode

    reg = subprocess.run([sys.executable, str(ROOT / "scripts" / "build_supplementary_registry.py"), "--check"], check=False)
    if reg.returncode != 0:
        return reg.returncode

    env = {"PYTHONPATH": str(ROOT / "src")}
    import os
    merged_env = {**os.environ, **env}
    doc = subprocess.run([sys.executable, "-m", "aidd_integrity.cli", "doctor"], env=merged_env, check=False)
    return doc.returncode


if __name__ == "__main__":
    raise SystemExit(main())
