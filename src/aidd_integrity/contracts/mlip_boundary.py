"""P1 energy resolution and P4 calculator/stream preflight checks."""

from __future__ import annotations

import math
from fractions import Fraction

from ._report import report

# Explicit fraction bits and limits of the unbiased normal exponent.
_FORMATS = {
    "fp64": (52, -1022, 1023),
    "fp32": (23, -126, 127),
    "bf16": (7, -126, 127),
    "fp16": (10, -14, 15),
}


def _ulp(magnitude: float, bits: int, emin: int, emax: int) -> float | None:
    """Spacing at the stored, round-to-nearest-even magnitude, including subnormals."""
    exponent = max(emin, math.frexp(magnitude)[1] - 1)
    if exponent > emax:
        return None
    step = math.ldexp(1.0, exponent - bits)
    # A carry across a power of two changes the spacing of the stored result.
    if round(magnitude / step) == 1 << (bits + 1):
        return None if exponent == emax else 2 * step
    return step


def predict_ncrit_boundary(
    precision: str, mean_e0_kcal_per_atom: float, n_atoms: int,
    eps_kcal_mol: float = 1.0, safety_factor: float = 0.5,
) -> dict:
    """Estimate the conservative atom limit for totals stored in kcal/mol.

    The bound covers scalar readout resolution only. It cannot bound force,
    accumulation or model errors. The exact ULP can be smaller than the bound.
    """
    return _energy_boundary(precision, mean_e0_kcal_per_atom, n_atoms, eps_kcal_mol,
                            safety_factor, kcal_per_unit=1.0)


def _energy_boundary(
    precision: str, e0: float, n_atoms: int, eps_kcal_mol: float,
    safety_factor: float, *, kcal_per_unit: float,
) -> dict:
    """Keep the native binade for callers with eV-valued energy accumulators."""
    precision = precision.strip().lower()
    if precision not in _FORMATS:
        raise ValueError(f"Unknown precision {precision!r}, use {', '.join(_FORMATS)}")
    if type(n_atoms) is not int or n_atoms < 1:
        raise ValueError("n_atoms must be a positive integer")
    if not math.isfinite(e0) or e0 == 0:
        raise ValueError("Mean reference energy per atom must be finite and nonzero")
    if not math.isfinite(eps_kcal_mol) or eps_kcal_mol <= 0 or not 0 < safety_factor <= 1:
        raise ValueError("Use a positive finite error budget and a safety factor in (0, 1]")

    bits, emin, emax = _FORMATS[precision]
    # Avoid rounding a large quotient up to the next integer before flooring it.
    budget = (1 << bits) * Fraction(eps_kcal_mol) * Fraction(safety_factor)
    ncrit = budget // (Fraction(abs(e0)) * Fraction(kcal_per_unit))
    total = abs(e0) * n_atoms
    total_kcal = total * kcal_per_unit
    if not math.isfinite(total_kcal):
        raise ValueError("Predicted total magnitude exceeds the reporting range")
    step = _ulp(total, bits, emin, emax)
    ulp_kcal = None if step is None else step * kcal_per_unit
    issues = []
    if n_atoms > ncrit:
        issues.append("N_CRIT_EXCEEDED")
    if step is None:
        issues.append("ENERGY_OVERFLOW")
    elif ulp_kcal > eps_kcal_mol:
        issues.append("ULP_BUDGET_EXCEEDED")
    prescription = "Keep the native readout and check numerical parity against a reference."
    if issues:
        prescription = (
            "Use an FP64-E0 split. Accumulate original references and all interaction "
            "terms in FP64 before combining. Recheck the resolution budget."
        )
    return report(
        issues, prescription, precision=precision, mantissa_bits=bits, n_atoms=n_atoms,
        N_crit=ncrit, total_energy_kcal_mol=total_kcal, ULP_kcal_mol=ulp_kcal,
        eps_kcal_mol=eps_kcal_mol, safety_factor=safety_factor,
        regime="BREACH" if issues else "SAFE",
    )


def audit_mlip_calculator_state(
    prev_charge: int | None, next_charge: int, calculator_reused: bool, explicit_reset: bool,
) -> dict:
    """Check charge carry-over. A missing previous charge denotes first use."""
    if type(next_charge) is not int or (prev_charge is not None and type(prev_charge) is not int):
        raise ValueError("Formal charges must be integers")
    changed = prev_charge is not None and prev_charge != next_charge
    risk = calculator_reused and not explicit_reset and changed
    return report(
        ["STALE_CALCULATOR_CHARGE"] if risk else [],
        "Set the charge explicitly for each molecule or use a fresh calculator instance.",
        prev_charge=prev_charge, next_charge=next_charge, charge_leakage_risk=risk,
        opposite_sign=prev_charge is not None and prev_charge * next_charge < 0,
    )


def audit_qm_stream_policy(
    scf_stream: str, grad_stream: str, cuda_launch_blocking: bool = False,
) -> dict:
    """Screen SCF and gradient placement. Launch blocking is a diagnostic control."""
    def stream(value: str) -> str:
        name = value.lower().strip().replace("-", "").replace("_", "")
        if name not in {"default", "nonblocking"}:
            raise ValueError("Specify 'default' or 'nonblocking' for each stream")
        return name

    scf, grad = stream(scf_stream), stream(grad_stream)
    production_safe = scf == grad == "default"
    issues = []
    if not cuda_launch_blocking:
        if scf != "default":
            issues.append("NONBLOCKING_SCF")
        if grad != "default":
            issues.append("NONBLOCKING_GRADIENT")
    return report(
        issues, "Keep SCF and gradients on the synchronized default stream. Verify convergence. "
        "Reserve CUDA_LAUNCH_BLOCKING=1 for diagnostics.",
        scf_stream=scf, grad_stream=grad, cuda_launch_blocking=cuda_launch_blocking,
        stream_transition=scf != grad, production_safe=production_safe,
    )
