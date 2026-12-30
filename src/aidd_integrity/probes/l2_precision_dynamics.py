"""L2 Numerical Precision & Dynamical Stability Probes."""

from __future__ import annotations

from ..contracts.precision_breaker import PrecisionRegime, validate_precision_regime
from ..schema import IntegrityLayer, ProbeResult


def run_l2_precision_policy_probe() -> ProbeResult:
    """Verify L2 precision circuit breaker rejects known catastrophic precision cliffs."""
    test_cases = [
        ("mlip", PrecisionRegime.BF16_GLOBAL, True),
        ("mlip", PrecisionRegime.BF16_MIXED_FP32_ACCUM, True),
        ("mlip", PrecisionRegime.TF32, True),
        ("mlip", PrecisionRegime.FP16, True),
        ("mlip", PrecisionRegime.FP32, False),
        ("qm_dft", PrecisionRegime.FP32, True),
        ("qm_dft", PrecisionRegime.BF16_MIXED_FP32_ACCUM, True),
        ("qm_dft", PrecisionRegime.FP64, False),
        ("cofolding_diffusion", PrecisionRegime.FP8_E4M3_DIFFUSION, True),
        ("cofolding_diffusion", PrecisionRegime.BF16_GLOBAL, True),
        ("cofolding_diffusion", PrecisionRegime.TF32, True),
        ("cofolding_diffusion", PrecisionRegime.FP32, False),
        ("cofolding_trunk", PrecisionRegime.BF16_GLOBAL, True),
        ("cofolding_trunk", PrecisionRegime.BF16_MIXED_FP32_ACCUM, False),
        ("md_classical", PrecisionRegime.FP16, True),
        ("md_classical", PrecisionRegime.FP32, False),
    ]
    violations = []
    mismatches = 0
    for workload, regime, expect_block in test_cases:
        v = validate_precision_regime(workload, regime)
        blocked = v is not None
        if blocked != expect_block:
            mismatches += 1
        if v is not None:
            violations.append(v)

    return ProbeResult(
        probe_id="PROBE-L2-PRECISION-BREAKER",
        layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
        tool="PrecisionCircuitBreaker",
        passed=(mismatches == 0),
        silent_corruption_detected=False,
        metrics={"n_cases": len(test_cases), "n_blocked": len(violations), "policy_mismatches": mismatches},
        violations=violations,
        notes="Verifies catastrophic BF16-MLIP, non-FP64-DFT, and FP8-diffusion regimes are blocked by default.",
    )
