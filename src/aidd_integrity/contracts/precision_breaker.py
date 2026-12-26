"""L2 Numerical Precision & Dynamical Stability Circuit Breaker."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


def audit_float_ulp_budget(
    total_energy_eV: float, dtype: str | type | np.dtype, max_ulp_eV: float = 1e-4,
) -> ContractViolation | None:
    """Bound the spacing away from zero at the *stored* total energy."""
    aliases = {"fp16": "float16", "fp32": "float32", "fp64": "float64"}
    dt = np.dtype(aliases.get(dtype.lower(), dtype) if isinstance(dtype, str) else dtype)
    if dt.kind != "f" or not np.isfinite([total_energy_eV, max_ulp_eV]).all() or max_ulp_eV < 0:
        raise ValueError("Expected a floating dtype, finite energy and nonnegative ULP budget")
    with np.errstate(over="ignore", invalid="ignore"):
        ulp = float(np.spacing(dt.type(abs(total_energy_eV))))
    if not np.isfinite(ulp):
        raise ValueError(f"Energy or next representable magnitude exceeds {dt}")
    if ulp <= max_ulp_eV:
        return None
    return ContractViolation(
        "L2_ENERGY_RESOLUTION", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.CRITICAL,
        "FLOAT_ULP_BUDGET_EXCEEDED", "One energy increment exceeds the absolute error budget.",
        {"total_energy_eV": float(total_energy_eV), "dtype": dt.name, "ulp_eV": ulp,
         "ulp_kcal_mol": ulp * 1.602176634e-19 * 6.02214076e23 / 4184,
         "max_ulp_eV": float(max_ulp_eV)},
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
    times_ns: Sequence[float], total_energies_kj_mol: Sequence[float],
    max_drift_kj_mol_ns: float = 0.5,
) -> ContractViolation | None:
    """Flag the absolute least-squares slope of total energy over NVE time."""
    t = np.asarray(times_ns, dtype=np.float64)
    energy = np.asarray(total_energies_kj_mol, dtype=np.float64)
    if (t.ndim != 1 or t.size < 2 or t.shape != energy.shape or not np.isfinite(t).all()
            or not np.isfinite(energy).all() or np.any(np.diff(t) <= 0)):
        raise ValueError("Expected aligned finite NVE data at increasing times")
    if not np.isfinite(max_drift_kj_mol_ns) or max_drift_kj_mol_ns < 0:
        raise ValueError("Drift budget must be finite and nonnegative")
    dt = t - t.mean()
    slope = float(np.dot(dt, energy - energy.mean()) / np.dot(dt, dt))
    if abs(slope) <= max_drift_kj_mol_ns:
        return None
    return ContractViolation(
        "L2_NVE_CONSERVATION", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.HIGH,
        "NVE_ENERGY_DRIFT", "Absolute NVE total-energy slope exceeds the drift budget.",
        {"drift_kj_mol_ns": slope, "max_drift_kj_mol_ns": float(max_drift_kj_mol_ns),
         "n_frames": int(t.size)},
    )


class PrecisionRegime(str, Enum):
    FP64 = "fp64"
    FP32 = "fp32"
    TF32 = "tf32"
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
        forbidden_regimes=(PrecisionRegime.BF16_GLOBAL, PrecisionRegime.FP8_E4M3_DIFFUSION),
        rationale=(
            "Global BF16 AMP on equivariant MLIPs (e.g., MACE-MP-0) induces 1,247-1,257 meV/atom "
            "energy blowup and >62 meV/A force error even when reference energies remain FP32."
        ),
    ),
    "qm_dft": PrecisionPolicy(
        workload_class="qm_dft",
        allowed_regimes=(PrecisionRegime.FP64,),
        forbidden_regimes=(PrecisionRegime.FP32, PrecisionRegime.TF32, PrecisionRegime.BF16_GLOBAL, PrecisionRegime.FP8_E4M3_DIFFUSION),
        rationale="Density-fitted DFT SCF/gradients require FP64 for <=1e-9 Eh energy and <=1e-6 Eh/Bohr force parity.",
    ),
    "cofolding_trunk": PrecisionPolicy(
        workload_class="cofolding_trunk",
        allowed_regimes=(PrecisionRegime.FP32, PrecisionRegime.TF32, PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        forbidden_regimes=(PrecisionRegime.FP8_E4M3_DIFFUSION,),
        rationale="Pairformer/Evoformer trunks maintain bit-exact or bounded parity under BF16 with FP32 accumulation.",
    ),
    "cofolding_diffusion": PrecisionPolicy(
        workload_class="cofolding_diffusion",
        allowed_regimes=(PrecisionRegime.FP32, PrecisionRegime.BF16_MIXED_FP32_ACCUM),
        forbidden_regimes=(PrecisionRegime.FP8_E4M3_DIFFUSION,),
        rationale=(
            "FP8 E4M3 diffusion transitions (sigma_cut in {1.5, 3.0, 5.0} A) cause up to 1.735 A "
            "all-atom drift in Boltz-2 and 2-5/36 residue-identity swaps in BoltzGen."
        ),
    ),
}


def validate_precision_regime(
    workload_class: str,
    regime: PrecisionRegime,
    *,
    allow_bounded_override: bool = False,
) -> ContractViolation | None:
    """Enforce verified numerical precision safety envelopes before execution."""
    if workload_class not in DEFAULT_POLICIES:
        raise ValueError(f"Unknown workload_class={workload_class!r}; expected one of {sorted(DEFAULT_POLICIES)}")
    policy = DEFAULT_POLICIES[workload_class]
    if regime in policy.forbidden_regimes and not allow_bounded_override:
        return ContractViolation(
            contract="L2_PRECISION_CIRCUIT_BREAKER",
            layer=IntegrityLayer.L2_PRECISION_DYNAMICS,
            severity=Severity.CRITICAL,
            code="FORBIDDEN_PRECISION_REGIME",
            message=(
                f"Precision regime {regime.value!r} is forbidden for workload {workload_class!r}: "
                f"{policy.rationale}"
            ),
            details={
                "workload_class": workload_class,
                "regime": regime.value,
                "allowed": [r.value for r in policy.allowed_regimes],
            },
        )
    return None
