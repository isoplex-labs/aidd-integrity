"""Machine-checkable equivalence and efficiency certificate builder."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from ..schema import BaselineBinding, EquivalenceCertificate


def compute_file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def create_equivalence_certificate(
    certificate_id: str,
    tool: str,
    mode: str,
    baseline: BaselineBinding,
    paired_speedups: Sequence[float],
    *,
    integrity_pass_rate: float,
    parity_bounds: Mapping[str, Any],
    energy_delta_pct: float | None = None,
    vram_ratio: float | None = None,
    artifact_paths: Mapping[str, Path] | None = None,
) -> EquivalenceCertificate:
    if mode not in {"exact", "bounded", "train"}:
        raise ValueError(f"Unsupported certification mode: {mode!r}")
    arr = np.asarray(paired_speedups, dtype=np.float64)
    if arr.ndim != 1 or not arr.size or not np.isfinite(arr).all() or np.any(arr <= 0):
        raise ValueError("paired_speedups must be a nonempty vector of finite positive ratios")
    if not 0 <= integrity_pass_rate <= 1:
        raise ValueError("integrity_pass_rate must be in [0, 1]")
    if not parity_bounds:
        raise ValueError("Certification requires explicit parity bounds")
    med = float(np.median(arr))
    q1, q3 = (float(np.percentile(arr, 25)), float(np.percentile(arr, 75)))
    hashes = {name: compute_file_sha256(p) for name, p in (artifact_paths or {}).items()}
    approved = integrity_pass_rate == 1.0
    return EquivalenceCertificate(
        certificate_id=certificate_id,
        tool=tool,
        mode=mode,
        baseline=baseline,
        speedup_median=med,
        speedup_iqr=(q1, q3),
        energy_delta_pct=energy_delta_pct,
        vram_ratio=vram_ratio,
        integrity_pass_rate=integrity_pass_rate,
        parity_bounds=dict(parity_bounds),
        artifact_sha256=hashes,
        approved_for_production=approved,
    )


def verify_certificate_integrity(cert: EquivalenceCertificate, root: Path) -> list[str]:
    """Verify every recorded artifact SHA-256 hash matches disk."""
    errors: list[str] = []
    if not cert.baseline.upstream_repo or not cert.baseline.version_or_commit:
        errors.append(f"{cert.certificate_id}: missing explicit upstream baseline binding")
    if not (0 < cert.speedup_iqr[0] <= cert.speedup_median <= cert.speedup_iqr[1] < np.inf):
        errors.append(f"{cert.certificate_id}: inconsistent speedup quartiles")
    if not 0 <= cert.integrity_pass_rate <= 1 or (
        cert.approved_for_production and cert.integrity_pass_rate != 1.0
    ):
        errors.append(f"{cert.certificate_id}: inconsistent integrity pass rate")
    if not cert.parity_bounds:
        errors.append(f"{cert.certificate_id}: missing parity bounds")
    for rel_path, expected_hash in cert.artifact_sha256.items():
        p = root / rel_path
        if not p.exists():
            errors.append(f"{cert.certificate_id}: missing artifact {rel_path}")
            continue
        actual = compute_file_sha256(p)
        if actual != expected_hash:
            errors.append(f"{cert.certificate_id}: SHA-256 mismatch on {rel_path} ({actual[:12]} != {expected_hash[:12]})")
    return errors
