#!/usr/bin/env python3
"""Strict firewall and brand-cleanliness scanner for aidd-integrity."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

FORBIDDEN_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("brand_leak", re.compile(r"\btorsira\b", re.IGNORECASE)),
    ("competition_name", re.compile(r"\bnoginai\b", re.IGNORECASE)),
    ("competition_target_h", re.compile(r"\blilrb2\b|\blilrb1\b", re.IGNORECASE)),
    ("competition_target_m", re.compile(r"\bmpirb\b", re.IGNORECASE)),
    (
        "private_candidate_id",
        re.compile(
            r"\b(558de319|66e13b46f967|df31f650|f674ee1cb4e8|420c295a52c2|f92c7dd68f40|b0c47633|e3a80ad1|4de1f481|df95958a|64980309|ac635cd4|ec584897)\b",
            re.IGNORECASE,
        ),
    ),
    ("internal_track_id", re.compile(r"\btrack[ _-]?[0-9]{1,2}[a-z]?\b", re.IGNORECASE)),
    ("physical_gpu_slot", re.compile(r"(物理\s*GPU\s*[0-7]|\bGPU\s*[0-7]\b|--gpu\s+[0-7]\b)")),
]

# Files allowed to mention host mount paths or SSH host aliases (operational scripts only)
PATH_ALLOWLIST_FILES = {
    "runtime_env.sh",
    "setup_remote_tier2.sh",
    "import_tier1_public_evidence.py",
    "launch_codex_worker.py",
    "gpu_lease_helper.py",
    "audit_firewall.py",
}
OPS_SCRIPT_ALLOWLIST = {"import_tier1_public_evidence.py", "launch_codex_worker.py", "gpu_lease_helper.py"}
PRIVATE_HOST_PATH_RE = re.compile(r"(/mnt/datadisk|/Users/disillusion)")

TEXT_SUFFIXES = {".py", ".md", ".json", ".csv", ".txt", ".sh", ".tex", ".yaml", ".yml", ".toml"}


def scan_repo(root: Path, include_scripts: bool = True) -> list[str]:
    hits: list[str] = []
    targets = [root / "README.md", root / "pyproject.toml", root / "src", root / "dossiers", root / "manuscript", root / "configs", root / "tests", root / "upstream_disclosures", root / "evidence", root / "repro"]
    if include_scripts:
        targets.append(root / "scripts")

    for target in targets:
        if not target.exists():
            continue
        files = [target] if target.is_file() else sorted(p for p in target.rglob("*") if p.is_file())
        for path in files:
            if path.suffix.lower() not in TEXT_SUFFIXES:
                continue
            if path.name == "audit_firewall.py":
                continue
            rel = path.relative_to(root)
            try:
                lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
            except OSError as exc:
                hits.append(f"{rel}: read error: {exc}")
                continue
            for lineno, line in enumerate(lines, 1):
                for label, pat in FORBIDDEN_PATTERNS:
                    if path.name in OPS_SCRIPT_ALLOWLIST and label in {"brand_leak", "internal_track_id", "physical_gpu_slot"}:
                        continue
                    if pat.search(line):
                        hits.append(f"{rel}:{lineno} [{label}] {line.strip()[:140]}")
                if path.name not in PATH_ALLOWLIST_FILES and PRIVATE_HOST_PATH_RE.search(line):
                    hits.append(f"{rel}:{lineno} [private_host_path] {line.strip()[:140]}")
    return hits


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit aidd-integrity repository for brand/private/host leakage.")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    hits = scan_repo(args.root)
    if hits:
        print(f"FIREWALL AUDIT FAILED: {len(hits)} violation(s) found:")
        for h in hits[:100]:
            print(f"  - {h}")
        return 1
    print(f"FIREWALL AUDIT PASSED: 0 violations under {args.root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
