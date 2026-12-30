"""L2 Numerical Precision & Dynamical Stability Circuit Breaker."""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum
from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity
from .mlip_boundary import _ulp

_EV_TO_KCAL_MOL = 1.602176634e-19 * 6.02214076e23 / 4184.0


def audit_float_ulp_budget(
    total_energy_eV: float, dtype: str | type | np.dtype, max_ulp_eV: float = 1e-4,
) -> ContractViolation | None:
    """Bound the spacing away from zero at the *stored* total energy.

    Supports NumPy floating dtypes as well as ``"bf16"`` / ``"bfloat16"``. Returns a
    ``ContractViolation`` (code ``FLOAT_OVERFLOW``) when ``|total_energy_eV|`` overflows
    the target format (e.g., ``>= 65504.0`` in ``fp16``).
    """
    if isinstance(total_energy_eV, (bool, np.bool_)) or isinstance(max_ulp_eV, (bool, np.bool_)):
        raise ValueError("Energy and ULP budget must be real numbers, not bool")
    if not np.isfinite([total_energy_eV, max_ulp_eV]).all() or max_ulp_eV < 0:
        raise ValueError("Expected a finite energy and nonnegative ULP budget")

    mag = abs(float(total_energy_eV))
    if isinstance(dtype, str) and dtype.strip().lower() in {"bf16", "bfloat16"}:
        dtype_name = "bfloat16"
        ulp: float | None = math.ldexp(1.0, -133) if mag == 0.0 else _ulp(mag, 7, -126, 127)
    else:
        aliases = {"fp16": "float16", "fp32": "float32", "fp64": "float64"}
        dt = np.dtype(aliases.get(dtype.strip().lower(), dtype) if isinstance(dtype, str) else dtype)
        if dt.kind != "f":
            raise ValueError("Expected a floating dtype")
        dtype_name = dt.name
        with np.errstate(over="ignore", invalid="ignore"):
            raw_ulp = float(np.spacing(dt.type(mag)))
        ulp = raw_ulp if np.isfinite(raw_ulp) else None

    if ulp is None:
        return ContractViolation(
            "L2_ENERGY_RESOLUTION",
            IntegrityLayer.L2_PRECISION_DYNAMICS,
            Severity.CRITICAL,
            "FLOAT_OVERFLOW",
            f"Magnitude {mag} eV overflows or exhausts representable range in {dtype_name}.",
            {
                "total_energy_eV": float(total_energy_eV),
                "dtype": dtype_name,
                "ulp_eV": None,
                "ulp_kcal_mol": None,
                "max_ulp_eV": float(max_ulp_eV),
            },
        )
    if ulp <= max_ulp_eV:
        return None
    return ContractViolation(
        "L2_ENERGY_RESOLUTION",
        IntegrityLayer.L2_PRECISION_DYNAMICS,
        Severity.CRITICAL,
        "FLOAT_ULP_BUDGET_EXCEEDED",
        "One energy increment exceeds the absolute error budget.",
        {
            "total_energy_eV": float(total_energy_eV),
            "dtype": dtype_name,
            "ulp_eV": ulp,
            "ulp_kcal_mol": ulp * _EV_TO_KCAL_MOL,
            "max_ulp_eV": float(max_ulp_eV),
        },
    )


def fp64_e0_energy_combine(
    atomic_numbers: Sequence[int], e0_table_eV: Mapping[int | str, float],
    interaction_energies_eV: Sequence[float],
) -> float:
    """Sum separate per-atom E0 and interaction arrays in FP64 before combining.

    The caller must retain the original E0 table. Casting a pre-rounded total
    cannot restore lost digits.
    """
    z = np.asarray(atomic_numbers)
    interactions = np.asarray(interaction_energies_eV, dtype=np.float64)
    if (z.ndim != 1 or not z.size or z.dtype.kind not in "iu" or (z <= 0).any()
            or interactions.shape != z.shape):
        raise ValueError("Expected a positive atomic number and interaction energy per atom")
    species, counts = np.unique(z, return_counts=True)
    # Raw JSON evidence uses decimal strings for the same atomic numbers.
    e0 = np.array([e0_table_eV[int(i) if int(i) in e0_table_eV else str(i)] for i in species],
                  dtype=np.float64)
    if not np.isfinite(e0).all() or not np.isfinite(interactions).all():
        raise ValueError("E0 and interaction energies must be finite")
    return float(np.dot(counts, e0) + interactions.sum(dtype=np.float64))


def audit_nve_energy_drift(
    times_ns: Sequence[float],
    total_energies_kj_mol: Sequence[float],
    max_drift_kj_mol_ns: float = 0.5,
    *,
    max_excursion_kj_mol: float | None = None,
) -> ContractViolation | None:
    """Flag both linear NVE total-energy drift (OLS slope) and bounded peak-to-peak excursion.

    Checking peak-to-peak excursion catches symmetric energy spikes (e.g., ``[0, +5000, 0]``)
    that yield zero OLS slope.
    """
    t = np.asarray(times_ns, dtype=np.float64)
    energy = np.asarray(total_energies_kj_mol, dtype=np.float64)
    if (
        t.ndim != 1
        or t.size < 2
        or t.shape != energy.shape
        or not np.isfinite(t).all()
        or not np.isfinite(energy).all()
        or np.any(np.diff(t) <= 0)
    ):
        raise ValueError("Expected aligned finite NVE data at increasing times")
    if isinstance(max_drift_kj_mol_ns, (bool, np.bool_)) or not np.isfinite(max_drift_kj_mol_ns) or max_drift_kj_mol_ns < 0:
        raise ValueError("Drift budget must be finite and nonnegative")
    if max_excursion_kj_mol is not None and (
        isinstance(max_excursion_kj_mol, (bool, np.bool_))
        or not np.isfinite(max_excursion_kj_mol)
        or max_excursion_kj_mol < 0
    ):
        raise ValueError("Excursion budget must be finite and nonnegative")

    dt = t - t.mean()
    slope = float(np.dot(dt, energy - energy.mean()) / np.dot(dt, dt))
    span_ns = float(t[-1] - t[0])
    peak_to_peak = float(np.max(energy) - np.min(energy))
    excursion_limit = (
        float(max_excursion_kj_mol)
        if max_excursion_kj_mol is not None
        else max(float(max_drift_kj_mol_ns) * span_ns, float(max_drift_kj_mol_ns))
    )

    if abs(slope) > max_drift_kj_mol_ns:
        return ContractViolation(
            "L2_NVE_CONSERVATION",
            IntegrityLayer.L2_PRECISION_DYNAMICS,
            Severity.HIGH,
            "NVE_ENERGY_DRIFT",
            "Absolute NVE total-energy slope exceeds the drift budget.",
            {
                "drift_kj_mol_ns": slope,
                "max_drift_kj_mol_ns": float(max_drift_kj_mol_ns),
                "max_excursion_kj_mol": peak_to_peak,
                "excursion_budget_kj_mol": excursion_limit,
                "n_frames": int(t.size),
            },
        )
    if peak_to_peak > excursion_limit * (1.0 + 1e-12) + 1e-12:
        return ContractViolation(
            "L2_NVE_CONSERVATION",
            IntegrityLayer.L2_PRECISION_DYNAMICS,
            Severity.HIGH,
            "NVE_ENERGY_EXCURSION",
            "NVE total-energy peak-to-peak excursion exceeds the conservation budget.",
            {
                "drift_kj_mol_ns": slope,
                "max_drift_kj_mol_ns": float(max_drift_kj_mol_ns),
                "max_excursion_kj_mol": peak_to_peak,
                "excursion_budget_kj_mol": excursion_limit,
                "n_frames": int(t.size),
            },
        )
    return None


class PrecisionRegime(str, Enum):
    FP64 = "fp64"
    FP32 = "fp32"
    TF32 = "tf32"
    FP16 = "fp16"
    BF16_MIXED_FP32_ACCUM = "bf16_mixed_fp32_accum"
    BF16_GLOBAL = "bf16_global"
    FP8_E4M3_DIFFUSION = "fp8_e4m3_diffusion"


@dataclass(frozen=True)
class PrecisionPolicy:
    """Explicit numerical safety envelope for an AIDD workload class."""

    workload_class: str  # "mlip" | "qm_dft" | "cofolding_trunk" | "cofolding_diffusion" | "md_classical"
    allowed_regimes: tuple[PrecisionRegime, ...]
    forbidden_regimes: tuple[PrecisionRegime, ...]
    rationale: str


DEFAULT_POLICIES: dict[str, PrecisionPolicy] = {
    "mlip": PrecisionPolicy(
        workload_class="mlip",
        allowed_regimes=(PrecisionRegime.FP64, PrecisionRegime.FP32),
        forbidden_regimes=(
            PrecisionRegime.TF32,
            PrecisionRegime.FP16,
            PrecisionRegime.BF16_MIXED_FP32_ACCUM,
            PrecisionRegime.BF16_GLOBAL,
            PrecisionRegime.FP8_E4M3_DIFFUSION,
        ),
        rationale=(
            "Sub-FP32 inner layers (BF16 autocast/global, FP16, TF32, FP8) on MLIPs induce "
            "hundreds of kcal/mol energy blowup, force drift, or non-finite outputs even when "
            "E0 references are accumulated in FP64."
        ),
    ),
    "qm_dft": PrecisionPolicy(
        workload_class="qm_dft",
        allowed_regimes=(PrecisionRegime.FP64,),
        forbidden_regimes=(
            PrecisionRegime.FP32,
            PrecisionRegime.TF32,
            PrecisionRegime.FP16,
            PrecisionRegime.BF16_MIXED_FP32_ACCUM,
            PrecisionRegime.BF16_GLOBAL,
            PrecisionRegime.FP8_E4M3_DIFFUSION,
        ),
        rationale="Density-fitted DFT SCF/gradients require FP64 for <=1e-9 Eh energy and <=1e-6 Eh/Bohr force parity.",
    ),
    "cofolding_trunk": PrecisionPolicy(
        workload_class="cofolding_trunk",
        allowed_regimes=(PrecisionRegime.FP64, PrecisionRegime.FP32, PrecisionRegime.TF32, PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        forbidden_regimes=(PrecisionRegime.FP16, PrecisionRegime.BF16_GLOBAL, PrecisionRegime.FP8_E4M3_DIFFUSION),
        rationale="Pairformer/Evoformer trunks maintain bounded parity under FP32/TF32/BF16-mixed with FP32 accumulation.",
    ),
    "cofolding_diffusion": PrecisionPolicy(
        workload_class="cofolding_diffusion",
        allowed_regimes=(PrecisionRegime.FP64, PrecisionRegime.FP32, PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        forbidden_regimes=(PrecisionRegime.TF32, PrecisionRegime.FP16, PrecisionRegime.BF16_GLOBAL, PrecisionRegime.FP8_E4M3_DIFFUSION),
        rationale=(
            "FP8 E4M3 diffusion transitions (sigma_cut in {1.5, 3.0, 5.0} A) cause up to 1.735 A "
            "all-atom drift in Boltz-2 and 2-5/36 residue-identity swaps in BoltzGen; global BF16/FP16/TF32 are unapproved."
        ),
    ),
    "md_classical": PrecisionPolicy(
        workload_class="md_classical",
        allowed_regimes=(PrecisionRegime.FP64, PrecisionRegime.FP32),
        forbidden_regimes=(
            PrecisionRegime.TF32,
            PrecisionRegime.FP16,
            PrecisionRegime.BF16_MIXED_FP32_ACCUM,
            PrecisionRegime.BF16_GLOBAL,
            PrecisionRegime.FP8_E4M3_DIFFUSION,
        ),
        rationale="Classical MD force/constraint integration requires FP32/FP64 mixed or double precision to preserve NVE/NVT stability.",
    ),
}


def validate_precision_regime(
    workload_class: str,
    regime: PrecisionRegime,
    *,
    allow_bounded_override: bool = False,
) -> ContractViolation | None:
    """Enforce strict allowlist numerical precision safety envelopes before execution."""
    if workload_class not in DEFAULT_POLICIES:
        raise ValueError(f"Unknown workload_class={workload_class!r}; expected one of {sorted(DEFAULT_POLICIES)}")
    if not isinstance(regime, PrecisionRegime):
        raise ValueError(f"Expected a PrecisionRegime enum, got {regime!r}")
    policy = DEFAULT_POLICIES[workload_class]
    if regime not in policy.allowed_regimes and not allow_bounded_override:
        return ContractViolation(
            contract="L2_PRECISION_CIRCUIT_BREAKER",
            layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
            severity=Severity.CRITICAL,
            code="FORBIDDEN_PRECISION_REGIME",
            message=(
                f"Precision regime {regime.value!r} is not allowed for workload {workload_class!r}: "
                f"{policy.rationale}"
            ),
            details={
                "workload_class": workload_class,
                "regime": regime.value,
                "allowed": [r.value for r in policy.allowed_regimes],
            },
        )
    return None
