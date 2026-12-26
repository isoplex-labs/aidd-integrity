"""Typed data schemas for full-stack AIDD integrity audits and equivalence certificates."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any


class IntegrityLayer(str, Enum):
    L1_COMPILER_KERNEL = "L1_COMPILER_KERNEL"
    L2_PRECISION_DYNAMICS = "L2_PRECISION_DYNAMICS"
    L3_STEREO_TOPOLOGY = "L3_STEREO_TOPOLOGY"
    L4_PIPELINE_CONCURRENCY = "L4_PIPELINE_CONCURRENCY"
    L5_MD_FREE_ENERGY_DATA = "L5_MD_FREE_ENERGY_DATA"


class Severity(str, Enum):
    CRITICAL = "CRITICAL"
    HIGH = "HIGH"
    MEDIUM = "MEDIUM"
    LOW = "LOW"


class EvidenceTier(str, Enum):
    PRIMARY_VERIFIED = "PRIMARY_VERIFIED"
    STATIC_SOURCE_VERIFIED = "STATIC_SOURCE_VERIFIED"
    HYPOTHESIS = "HYPOTHESIS"


@dataclass(frozen=True)
class BaselineBinding:
    """Explicit upstream baseline binding (zero floating speedup or error claims)."""

    upstream_repo: str
    version_or_commit: str
    default_mode: str
    hardware: str
    dataset_or_fixture: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class IntegrityFinding:
    """Structured record of a silent computational integrity failure."""

    finding_id: str
    tool: str
    version_or_commit: str
    layer: IntegrityLayer
    severity: Severity
    evidence_tier: EvidenceTier
    hardware_scope: str  # "architecture_independent" | "compiler_transition" | "hardware_specific"
    triggered_by_default: bool
    passes_posebusters_or_exit0: bool
    title: str
    mechanism: str
    upstream_location: str
    quantitative_error: str
    downstream_impact: str
    remediation: str
    mre_path: str = ""
    evidence_refs: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["layer"] = self.layer.value
        d["severity"] = self.severity.value
        d["evidence_tier"] = self.evidence_tier.value
        return d


@dataclass
class ContractViolation:
    """Single runtime contract violation intercepted by IntegrityContracts."""

    contract: str
    layer: IntegrityLayer
    severity: Severity
    code: str
    message: str
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["layer"] = self.layer.value
        d["severity"] = self.severity.value
        return d


@dataclass
class ProbeResult:
    """Outcome of running one automated IntegrityProbe."""

    probe_id: str
    layer: IntegrityLayer
    tool: str
    passed: bool
    silent_corruption_detected: bool
    metrics: dict[str, Any] = field(default_factory=dict)
    violations: list[ContractViolation] = field(default_factory=list)
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "probe_id": self.probe_id,
            "layer": self.layer.value,
            "tool": self.tool,
            "passed": self.passed,
            "silent_corruption_detected": self.silent_corruption_detected,
            "metrics": self.metrics,
            "violations": [v.to_dict() for v in self.violations],
            "notes": self.notes,
        }


@dataclass(frozen=True)
class EquivalenceCertificate:
    """Machine-checkable equivalence + efficiency certificate uniting integrity and performance."""

    certificate_id: str
    tool: str
    mode: str  # "exact" | "bounded" | "train"
    baseline: BaselineBinding
    speedup_median: float
    speedup_iqr: tuple[float, float]
    energy_delta_pct: float | None
    vram_ratio: float | None
    integrity_pass_rate: float
    parity_bounds: dict[str, Any]
    artifact_sha256: dict[str, str] = field(default_factory=dict)
    approved_for_production: bool = True

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["baseline"] = self.baseline.to_dict()
        d["speedup_iqr"] = list(self.speedup_iqr)
        return d
