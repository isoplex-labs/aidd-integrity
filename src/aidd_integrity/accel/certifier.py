"""Machine-checkable equivalence and efficiency certificate builder."""

from __future__ import annotations

import hashlib
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from ..schema import BaselineBinding, EquivalenceCertificate

_VALID_MODES = {"exact", "bounded", "train"}
_BASELINE_FIELDS = ("upstream_repo", "version_or_commit", "default_mode", "hardware", "dataset_or_fixture")


def _blank_baseline_fields(baseline: BaselineBinding) -> list[str]:
    return [
        field
        for field in _BASELINE_FIELDS
        if not isinstance(getattr(baseline, field, None), str) or not getattr(baseline, field).strip()
    ]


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
    if not isinstance(certificate_id, str) or not certificate_id.strip():
        raise ValueError("certificate_id must be a nonempty string")
    if not isinstance(tool, str) or not tool.strip():
        raise ValueError("tool must be a nonempty string")
    if mode not in _VALID_MODES:
        raise ValueError(f"Unsupported certification mode: {mode!r}")
    missing_baseline = _blank_baseline_fields(baseline)
    if missing_baseline:
        raise ValueError(f"BaselineBinding has blank required field(s): {missing_baseline}")
    arr = np.asarray(paired_speedups, dtype=np.float64)
    if arr.ndim != 1 or not arr.size or not np.isfinite(arr).all() or np.any(arr <= 0):
        raise ValueError("paired_speedups must be a nonempty vector of finite positive ratios")
    if (
        isinstance(integrity_pass_rate, (bool, np.bool_))
        or not math.isfinite(integrity_pass_rate)
        or not 0 <= integrity_pass_rate <= 1
    ):
        raise ValueError("integrity_pass_rate must be finite and in [0, 1]")
    if not parity_bounds:
        raise ValueError("Certification requires explicit parity bounds")
    if energy_delta_pct is not None and (
        isinstance(energy_delta_pct, (bool, np.bool_)) or not math.isfinite(energy_delta_pct)
    ):
        raise ValueError("energy_delta_pct must be finite when provided")
    if vram_ratio is not None and (
        isinstance(vram_ratio, (bool, np.bool_)) or not math.isfinite(vram_ratio) or vram_ratio <= 0
    ):
        raise ValueError("vram_ratio must be finite and strictly positive when provided")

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
    """Verify certificate metadata, bounds, path containment, and artifact SHA-256 hashes."""
    errors: list[str] = []
    if not isinstance(cert.certificate_id, str) or not cert.certificate_id.strip():
        errors.append("missing certificate_id")
    if not isinstance(cert.tool, str) or not cert.tool.strip():
        errors.append(f"{cert.certificate_id}: missing tool identifier")
    if cert.mode not in _VALID_MODES:
        errors.append(f"{cert.certificate_id}: unsupported certification mode {cert.mode!r}")
    missing_baseline = _blank_baseline_fields(cert.baseline)
    if missing_baseline:
        errors.append(f"{cert.certificate_id}: missing explicit upstream baseline binding ({', '.join(missing_baseline)})")
    if not (0 < cert.speedup_iqr[0] <= cert.speedup_median <= cert.speedup_iqr[1] < np.inf):
        errors.append(f"{cert.certificate_id}: inconsistent speedup quartiles")
    if cert.energy_delta_pct is not None and (
        isinstance(cert.energy_delta_pct, (bool, np.bool_)) or not math.isfinite(cert.energy_delta_pct)
    ):
        errors.append(f"{cert.certificate_id}: non-finite energy_delta_pct")
    if cert.vram_ratio is not None and (
        isinstance(cert.vram_ratio, (bool, np.bool_)) or not math.isfinite(cert.vram_ratio) or cert.vram_ratio <= 0
    ):
        errors.append(f"{cert.certificate_id}: invalid vram_ratio")
    if (
        isinstance(cert.integrity_pass_rate, (bool, np.bool_))
        or not math.isfinite(cert.integrity_pass_rate)
        or not 0 <= cert.integrity_pass_rate <= 1
        or (cert.approved_for_production and cert.integrity_pass_rate != 1.0)
    ):
        errors.append(f"{cert.certificate_id}: inconsistent integrity pass rate")
    if not cert.parity_bounds:
        errors.append(f"{cert.certificate_id}: missing parity bounds")
    if not cert.artifact_sha256:
        errors.append(f"{cert.certificate_id}: missing artifact_sha256 evidence bindings")

    root_resolved = root.resolve()
    for rel_path, expected_hash in cert.artifact_sha256.items():
        raw_rel = Path(rel_path)
        if not rel_path or raw_rel.is_absolute():
            errors.append(f"{cert.certificate_id}: artifact path must be relative: {rel_path!r}")
            continue
        p = (root_resolved / raw_rel).resolve()
        if not p.is_relative_to(root_resolved):
            errors.append(f"{cert.certificate_id}: artifact path escapes root: {rel_path!r}")
            continue
        if not p.is_file():
            errors.append(f"{cert.certificate_id}: missing artifact {rel_path}")
            continue
        actual = compute_file_sha256(p)
        if actual != expected_hash:
            errors.append(f"{cert.certificate_id}: SHA-256 mismatch on {rel_path} ({actual[:12]} != {expected_hash[:12]})")
    return errors
