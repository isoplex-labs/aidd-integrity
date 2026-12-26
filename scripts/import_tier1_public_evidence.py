#!/usr/bin/env python3
"""Import and sanitize strictly public Tier-1 baseline evidence into aidd-integrity.

Copies only 100% public benchmark outputs (zero competition data, zero private sequences),
scrubs internal host mount paths and legacy package brand identifiers, and emits a
machine-checkable SHA256SUMS manifest + structured Tier-1 summary JSON.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

SRC_ROOT = Path("/Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/torsira-sm120-bio-suite/benchmarks/results")
DST_ROOT = Path("/Volumes/External/Home/disillusion/Projects/isoplex/ai4bio/aidd-integrity/evidence/tier1_public")

PUBLIC_FILES: dict[str, str] = {
    "inductor_scatter.json": "inductor_scatter.json",
    "inductor_lowering.json": "inductor_lowering.json",
    "mace_parity.csv": "mace_parity.csv",
    "dock_parity.csv": "dock_parity.csv",
    "chai_parity.csv": "chai_parity.csv",
    "qm_parity.csv": "qm_parity.csv",
    "qm_startup.json": "qm_startup.json",
    "md_workers.csv": "md_workers.csv",
    "paired.csv": "paired.csv",
    "summary.csv": "summary.csv",
    "cuda_sm120_phase2/boltz2.csv": "cuda_phase2_boltz2.csv",
    "cuda_sm120_phase2/boltzgen.csv": "cuda_phase2_boltzgen.csv",
    "cuda_sm120_phase2/cli64.csv": "cuda_phase2_cli64.csv",
    "cuda_sm120_phase2/mace.csv": "cuda_phase2_mace.csv",
    "cuda_sm120_phase2/precision_frontier.csv": "cuda_phase2_precision_frontier.csv",
    "cuda_sm120_phase2/trunk.csv": "cuda_phase2_trunk.csv",
    "cuda_sm120_phase2/dit.csv": "cuda_phase2_dit.csv",
}

SANITIZE_RULES: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"/mnt/datadisk[01]/ai4bio[^\s\",']*"), "$AIDD_ROOT"),
    (re.compile(r"/Users/disillusion[^\s\",']*"), "$WORKSPACE_ROOT"),
    (re.compile(r"torsira[_-]sm120[_-]cuda", re.IGNORECASE), "sm120_bio_cuda"),
    (re.compile(r"torsira[_-]sm120", re.IGNORECASE), "sm120_bio"),
    (re.compile(r"torsira", re.IGNORECASE), "refsuite"),
    (re.compile(r"\btrack[ _-]?[0-9]{1,2}[a-z]?\b", re.IGNORECASE), "suite_run"),
    (re.compile(r"\bGPU\s*[0-7]\b"), "GPU_SLOT"),
]


def sanitize_text(text: str) -> str:
    out = text
    for pat, repl in SANITIZE_RULES:
        out = pat.sub(repl, out)
    return out


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    DST_ROOT.mkdir(parents=True, exist_ok=True)
    ledger: dict[str, dict[str, object]] = {}
    checksum_lines: list[str] = []

    for rel_src, dst_name in sorted(PUBLIC_FILES.items()):
        src_path = SRC_ROOT / rel_src
        if not src_path.exists():
            raise FileNotFoundError(f"Missing expected Tier-1 public artifact: {src_path}")
        raw_bytes = src_path.read_bytes()
        src_sha = sha256_bytes(raw_bytes)
        clean_text = sanitize_text(raw_bytes.decode("utf-8"))
        clean_bytes = clean_text.encode("utf-8")
        dst_path = DST_ROOT / dst_name
        dst_path.write_bytes(clean_bytes)
        dst_sha = sha256_bytes(clean_bytes)
        ledger[dst_name] = {
            "source_basename": Path(rel_src).name,
            "source_sha256": src_sha,
            "sanitized_sha256": dst_sha,
            "bytes": len(clean_bytes),
            "modified_by_sanitizer": src_sha != dst_sha,
        }
        checksum_lines.append(f"{dst_sha}  {dst_name}")

    ledger_path = DST_ROOT / "tier1_import_ledger.json"
    ledger_path.write_text(json.dumps({"n_files": len(ledger), "files": ledger}, indent=2) + "\n", encoding="utf-8")
    ledger_sha = sha256_bytes(ledger_path.read_bytes())
    checksum_lines.append(f"{ledger_sha}  tier1_import_ledger.json")

    (DST_ROOT / "SHA256SUMS").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")
    print(f"Imported {len(ledger)} sanitized public Tier-1 artifacts into {DST_ROOT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
