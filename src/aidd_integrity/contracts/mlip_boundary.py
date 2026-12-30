"""P1 energy resolution and P4 calculator/stream preflight checks."""

from __future__ import annotations

import math
from fractions import Fraction
import numbers

from ._report import report

# Explicit fraction bits and limits of the unbiased normal exponent.
_FORMATS = {
    "fp64": (52, -1022, 1023),
    "fp32": (23, -126, 127),
    "tf32": (10, -126, 127),
    "bf16": (7, -126, 127),
    "fp16": (10, -14, 15),
}

_LOW_INNER_PRECISIONS = {"bf16", "fp16", "tf32"}

_UNIT_FACTORS: dict[str, tuple[float, str]] = {
    "kcal/mol": (1.0, "kcal/mol"),
    "ev": (1.602176634e-19 * 6.02214076e23 / 4184.0, "eV"),
    "kj/mol": (1.0 / 4.184, "kJ/mol"),
    "eh": (4.3597447222071e-18 * 6.02214076e23 / 4184.0, "Eh"),
}


def _is_strict_int(value: object) -> bool:
    return isinstance(value, numbers.Integral) and not isinstance(value, bool)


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
    precision: str,
    mean_e0_kcal_per_atom: float,
    n_atoms: int,
    eps_kcal_mol: float = 1.0,
    safety_factor: float = 0.5,
    *,
    inner_precision: str | None = None,
    unit: str = "kcal/mol",
) -> dict:
    """Predict MLIP scalar readout resolution and enforce the W13 Two-Condition Law.

    Reports both the analytical W13 formula ``n_crit = floor(2^b_p * eps / |E0|)`` and the
    conservative ``n_crit_conservative = floor(safety_factor * 2^b_p * eps / |E0|)``
    (aliased as ``N_crit`` for backward compatibility). Enforces ``inner_precision >= FP32``
    alongside scalar readout resolution so BF16/FP16/TF32 inner layers never pass as SAFE.
    """
    unit_key = unit.strip().lower()
    if unit_key not in _UNIT_FACTORS:
        raise ValueError(f"Unknown unit {unit!r}, use kcal/mol, eV, kJ/mol, or Eh")
    kcal_per_unit, canonical_unit = _UNIT_FACTORS[unit_key]
    return _energy_boundary(
        precision,
        mean_e0_kcal_per_atom,
        n_atoms,
        eps_kcal_mol,
        safety_factor,
        kcal_per_unit=kcal_per_unit,
        inner_precision=inner_precision,
        storage_unit=canonical_unit,
    )


def _energy_boundary(
    precision: str,
    e0: float,
    n_atoms: int,
    eps_kcal_mol: float,
    safety_factor: float,
    *,
    kcal_per_unit: float,
    inner_precision: str | None = None,
    storage_unit: str = "kcal/mol",
) -> dict:
    """Keep the native binade for callers with eV/kJ/Eh-valued energy accumulators."""
    precision = precision.strip().lower()
    if precision not in _FORMATS:
        raise ValueError(f"Unknown precision {precision!r}, use {', '.join(_FORMATS)}")
    inner = precision if inner_precision is None else inner_precision.strip().lower()
    if inner not in _FORMATS:
        raise ValueError(f"Unknown inner_precision {inner!r}, use {', '.join(_FORMATS)}")
    if not _is_strict_int(n_atoms) or int(n_atoms) < 1:
        raise ValueError("n_atoms must be a positive integer")
    n_atoms_int = int(n_atoms)
    if isinstance(e0, bool) or not math.isfinite(e0) or e0 == 0:
        raise ValueError("Mean reference energy per atom must be finite and nonzero")
    if (
        isinstance(eps_kcal_mol, bool)
        or isinstance(safety_factor, bool)
        or not math.isfinite(eps_kcal_mol)
        or eps_kcal_mol <= 0
        or not math.isfinite(safety_factor)
        or not 0 < safety_factor <= 1
    ):
        raise ValueError("Use a positive finite error budget and a safety factor in (0, 1]")

    bits, emin, emax = _FORMATS[precision]
    denom = Fraction(abs(e0)) * Fraction(kcal_per_unit)
    # Exact W13 formula (safety_factor = 1.0) and conservative scaled boundary.
    ncrit_w13 = int(((1 << bits) * Fraction(eps_kcal_mol)) // denom)
    ncrit_conservative = int(((1 << bits) * Fraction(eps_kcal_mol) * Fraction(safety_factor)) // denom)
    total = abs(e0) * n_atoms_int
    total_kcal = total * kcal_per_unit
    if not math.isfinite(total_kcal):
        raise ValueError("Predicted total magnitude exceeds the reporting range")
    step = _ulp(total, bits, emin, emax)
    ulp_kcal = None if step is None else step * kcal_per_unit

    issues = []
    if inner in _LOW_INNER_PRECISIONS:
        issues.append("INNER_PRECISION_BELOW_FP32")
    if n_atoms_int > ncrit_conservative:
        issues.append("N_CRIT_EXCEEDED")
    if step is None:
        issues.append("ENERGY_OVERFLOW")
    elif ulp_kcal > eps_kcal_mol:
        issues.append("ULP_BUDGET_EXCEEDED")

    prescription = (
        "Keep inner message-passing/force layers at >= FP32 and native readout; "
        "verify numerical parity against an FP64 reference."
    )
    if issues:
        prescription = (
            "Enforce the two-condition law: keep inner message-passing/force layers at >= FP32 "
            "(never BF16/FP16/TF32) AND use an FP64-E0 readout split that accumulates original "
            "FP64 atomic E0 references and all additive interaction heads before combining."
        )
    return report(
        issues,
        prescription,
        precision=precision,
        inner_precision=inner,
        storage_unit=storage_unit,
        mantissa_bits=bits,
        n_atoms=n_atoms_int,
        N_crit=ncrit_conservative,
        n_crit=ncrit_w13,
        n_crit_conservative=ncrit_conservative,
        total_energy_kcal_mol=total_kcal,
        ULP_kcal_mol=ulp_kcal,
        eps_kcal_mol=eps_kcal_mol,
        safety_factor=safety_factor,
        regime="BREACH" if issues else "SAFE",
    )


def audit_mlip_calculator_state(
    prev_charge: int | None,
    next_charge: int,
    calculator_reused: bool,
    explicit_reset: bool,
    *,
    prev_spin: int | None = None,
    next_spin: int = 1,
    is_nse: bool | None = None,
) -> dict:
    """Check charge and spin multiplicity carry-over and first-use default-state hazards."""
    if not _is_strict_int(next_charge) or (prev_charge is not None and not _is_strict_int(prev_charge)):
        raise ValueError("Formal charges must be integers (non-bool)")
    if not _is_strict_int(next_spin) or (prev_spin is not None and not _is_strict_int(prev_spin)):
        raise ValueError("Spin multiplicities must be integers (non-bool)")
    if int(next_spin) < 1 or (prev_spin is not None and int(prev_spin) < 1):
        raise ValueError("Spin multiplicity 2S+1 must be at least 1")
    if not isinstance(calculator_reused, bool) or not isinstance(explicit_reset, bool):
        raise ValueError("calculator_reused and explicit_reset must be booleans")
    if is_nse is not None and not isinstance(is_nse, bool):
        raise ValueError("is_nse must be a boolean or None")

    prev_q = None if prev_charge is None else int(prev_charge)
    next_q = int(next_charge)
    prev_s = None if prev_spin is None else int(prev_spin)
    next_s = int(next_spin)

    charge_changed = prev_q is not None and prev_q != next_q
    reuse_charge_risk = calculator_reused and not explicit_reset and charge_changed
    first_use_charge_risk = prev_q is None and not explicit_reset and next_q != 0

    spin_changed = prev_s is not None and prev_s != next_s
    reuse_spin_risk = calculator_reused and not explicit_reset and spin_changed
    first_use_spin_risk = prev_s is None and not explicit_reset and next_s != 1
    non_nse_open_shell = (is_nse is False) and next_s != 1

    issues = []
    if reuse_charge_risk:
        issues.append("STALE_CALCULATOR_CHARGE")
    if first_use_charge_risk:
        issues.append("UNRESET_FIRST_USE_CHARGE")
    if reuse_spin_risk:
        issues.append("STALE_CALCULATOR_SPIN")
    if first_use_spin_risk:
        issues.append("UNRESET_FIRST_USE_SPIN")
    if non_nse_open_shell:
        issues.append("OPEN_SHELL_REQUIRES_NSE_MODEL")

    charge_risk = reuse_charge_risk or first_use_charge_risk
    spin_risk = reuse_spin_risk or first_use_spin_risk or non_nse_open_shell
    return report(
        issues,
        "Explicitly set charge and spin multiplicity (do_reset / set_charge) for every "
        "molecule (including first-use ions/radicals), use an NSE model for open-shell states, "
        "or instantiate a fresh calculator per state.",
        prev_charge=prev_q,
        next_charge=next_q,
        prev_spin=prev_s,
        next_spin=next_s,
        is_nse=is_nse,
        charge_leakage_risk=charge_risk,
        spin_leakage_risk=spin_risk,
        opposite_sign=prev_q is not None and prev_q * next_q < 0,
    )


def audit_qm_stream_policy(
    scf_stream: str, grad_stream: str, cuda_launch_blocking: bool = False,
) -> dict:
    """Screen SCF and gradient stream placement. Launch blocking is diagnostic-only."""
    if not isinstance(cuda_launch_blocking, bool):
        raise ValueError("cuda_launch_blocking must be a boolean")

    def stream(value: str) -> str:
        name = value.lower().strip().replace("-", "").replace("_", "")
        if name not in {"default", "nonblocking"}:
            raise ValueError("Specify 'default' or 'nonblocking' for each stream")
        return name

    scf, grad = stream(scf_stream), stream(grad_stream)
    production_safe = (scf == grad == "default") and not cuda_launch_blocking
    masked_hazards = []
    if scf != "default":
        masked_hazards.append("NONBLOCKING_SCF")
    if grad != "default":
        masked_hazards.append("NONBLOCKING_GRADIENT")

    if cuda_launch_blocking:
        result = report(
            ["DIAGNOSTIC_BLOCKING_ONLY"],
            "Keep SCF and gradients on the synchronized default stream. Verify convergence. "
            "CUDA_LAUNCH_BLOCKING=1 is diagnostic-only and masks stream races without making "
            "production runs safe.",
            scf_stream=scf,
            grad_stream=grad,
            cuda_launch_blocking=cuda_launch_blocking,
            stream_transition=scf != grad,
            production_safe=False,
            masked_hazards=masked_hazards,
        )
        result["status"] = "DIAGNOSTIC_ONLY"
        return result

    return report(
        masked_hazards,
        "Keep SCF and gradients on the synchronized default stream. Verify convergence. "
        "Reserve CUDA_LAUNCH_BLOCKING=1 for diagnostics.",
        scf_stream=scf,
        grad_stream=grad,
        cuda_launch_blocking=cuda_launch_blocking,
        stream_transition=scf != grad,
        production_safe=production_safe,
        masked_hazards=[],
    )
