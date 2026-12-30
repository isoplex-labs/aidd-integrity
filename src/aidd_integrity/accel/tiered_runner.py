"""Selective certified execution with a per-sample numerical witness and Φ probes."""

from __future__ import annotations

import math
from time import perf_counter
from typing import Any, Callable, Generic, Iterable, Sequence, TypeVar

from ..schema import ContractViolation

X = TypeVar("X")
Y = TypeVar("Y")
Probe = Callable[[X, Y], ContractViolation | Sequence[ContractViolation] | None]


class CertificationError(RuntimeError):
    """A Tier-0 output failed rechecking. No uncertified outputs are returned."""

    def __init__(self, audit: dict[str, Any]):
        self.audit = audit
        super().__init__(f"Tier-0 failed certification on {audit['n_tail_errors']} sample(s)")


class TieredCertifiedRunner(Generic[X, Y]):
    """Evaluate Tier 1 or 2 once, retry only failed inputs at Tier 0 and recheck.

    The caller supplies an independently justified, cheap upper bound on task
    distance for each (input, output). A proxy certifies only its declared task.
    The runner never computes an exact result for a passing input to time it.
    """

    def __init__(
        self, fast_fn: Callable[[X], Y], reference_fn: Callable[[X], Y],
        probes: Sequence[Probe[X, Y]], *, error_bound: Callable[[X, Y], float],
        epsilon: float | Callable[[X], float], tier: int = 2,
    ):
        if tier not in (1, 2):
            raise ValueError("The fast tier must be 1 or 2")
        if not probes:
            raise ValueError("At least one invariant probe is required")
        self.fast_fn = fast_fn
        self.reference_fn = reference_fn
        self.probes = tuple(probes)
        self.error_bound = error_bound
        self.epsilon = epsilon
        self.tier = tier

    def _check(self, sample: X, output: Y, limit: float) -> dict[str, Any]:
        start = perf_counter()
        failures = []
        for probe in self.probes:
            found = probe(sample, output)
            if found is not None:
                items = [found] if isinstance(found, ContractViolation) else found
                for violation in items:
                    failures.append(violation.code)
        bound = float(self.error_bound(sample, output))
        if not math.isfinite(bound) or bound < 0:
            failures.append("INVALID_ERROR_BOUND")
        elif bound > limit:
            failures.append("EPSILON_EXCEEDED")
        return {
            "violations": failures, "bound": bound if math.isfinite(bound) else None,
            "probe_ms": (perf_counter() - start) * 1000,
        }

    def run(
        self, samples: Iterable[X], *, reference_seconds: float | None = None,
    ) -> tuple[list[Y], dict[str, Any]]:
        """Return ordered outputs and JSON-ready evidence, including measured probe cost.

        reference_seconds is an optional measured all-reference time for the same
        workload. Unknown speedup remains null. A zero-trigger run has no tail
        errors by convention, with its empty denominator recorded explicitly.
        """
        if reference_seconds is not None and (not math.isfinite(reference_seconds) or reference_seconds <= 0):
            raise ValueError("reference_seconds must be a positive finite duration")
        start = perf_counter()
        outputs: list[Y] = []
        rows = []
        n_fallback = n_errors = 0
        max_probe_ms = 0.0
        for i, sample in enumerate(samples):
            limit = float(self.epsilon(sample) if callable(self.epsilon) else self.epsilon)
            if not math.isfinite(limit) or limit < 0:
                raise ValueError(f"Invalid epsilon for sample {i}")
            output = self.fast_fn(sample)
            fast = self._check(sample, output, limit)
            max_probe_ms = max(max_probe_ms, fast["probe_ms"])
            exact = None
            if fast["violations"]:
                n_fallback += 1
                output = self.reference_fn(sample)
                exact = self._check(sample, output, limit)
                max_probe_ms = max(max_probe_ms, exact["probe_ms"])
                n_errors += bool(exact["violations"])
            rows.append({"index": i, "epsilon": limit, "fast": fast, "tier0": exact})
            outputs.append(output)

        elapsed = perf_counter() - start
        n = len(rows)
        if not n:
            raise ValueError("Cannot certify an empty workload")
        audit = {
            "tier": self.tier, "certified": n_errors == 0,
            "n_total": n, "n_fast_accepted": n - n_fallback,
            "n_fallback_triggered": n_fallback, "fallback_rate": n_fallback / n,
            "n_tail_errors": n_errors, "tail_error_rate": n_errors / n_fallback if n_fallback else 0.0,
            "elapsed_seconds": elapsed, "reference_seconds": reference_seconds,
            "effective_speedup": reference_seconds / elapsed if reference_seconds is not None else None,
            "max_probe_ms": max_probe_ms, "probes_under_10ms": max_probe_ms < 10,
            "samples": rows,
        }
        if n_errors:
            raise CertificationError(audit)
        return outputs, audit
