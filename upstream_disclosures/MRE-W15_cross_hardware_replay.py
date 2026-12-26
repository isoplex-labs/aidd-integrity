#!/usr/bin/env python3
"""Embargoed W15 offline integrity check & multi-architecture replay wrapper.

Default offline mode verifies SHA-256 digests and prints cross-architecture parity
summaries from evidence/codex_w15/. Architecture-agnostic CUDA runners reside under
evidence/codex_w15/replay/ for Phase 2 (L4 / A100 / H100) expansion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W15_DIR = ROOT / "evidence" / "codex_w15"


def verify_manifest(w15_dir: Path) -> int:
    manifest = w15_dir / "SHA256SUMS"
    if not manifest.is_file():
        print(f"MISSING MANIFEST: {manifest}", file=sys.stderr)
        return 1
    checked = 0
    errors = 0
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        path = w15_dir / rel.strip()
        if not path.is_file():
            print(f"MISSING: {rel}", file=sys.stderr)
            errors += 1
            continue
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            print(f"MISMATCH: {rel} ({actual[:12]} != {expected[:12]})", file=sys.stderr)
            errors += 1
        checked += 1
    if errors:
        print(f"W15 VERIFY FAILED: {errors} error(s) in {checked} entries", file=sys.stderr)
        return 1
    print(f"W15 SHA256 OK: {checked} files verified under {w15_dir}")
    return 0


def summarize(w15_dir: Path) -> None:
    s = json.loads((w15_dir / "w15_summary_cross_hardware.json").read_text(encoding="utf-8"))
    ind = s["w15a_inductor"]["rows"]
    print(f"Inductor rows: {len(ind)}")
    for r in ind:
        if r["op"] == "scatter_add_":
            print(f"  {r['arch']:38s} s={r['slots']} B={r['block']} nc={r['noncancel_count']}/{r['n_pairs']} mask={r['mask']}")
    tr = s["w15b_boltz"]["target_rows"]
    sr = s["w15b_boltz"]["sample_rows"]
    print(
        f"Boltz-2 FP32: targets={sum(x['status']=='ok' for x in tr)}/{len(tr)}, "
        f"top1_flip={sum(bool(x.get('top1_flip')) for x in tr)}/{len(tr)}, "
        f"collapses={sum(bool(x.get('collapse')) for x in sr)}/{len(sr)}"
    )
    print(f"OpenMM rows: {len(s['w15c_openmm']['rows'])}, GPU4PySCF stream rows: {len(s['w15c_qm']['stream_rows'])}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", nargs="?", default="verify", choices=["verify", "summary"])
    args = ap.parse_args()
    rc = verify_manifest(W15_DIR)
    if rc == 0 and args.action == "summary":
        summarize(W15_DIR)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
