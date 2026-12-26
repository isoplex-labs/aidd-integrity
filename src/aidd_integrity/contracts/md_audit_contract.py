"""L5 Molecular Dynamics, Periodic Boundary Condition & PME Grid Contracts.

Prevents three verified silent MD failures:
  1. Launching complex MD from an off-pocket t=0 pose (missing t=0 core-residue gate).
  2. Union-min pocket occupancy illusion (single peripheral residue satisfying min(d) <= 4.5 A)
     and un-imaged PBC distance artifacts mistaken for unbinding.
  3. Concurrent auto-PME grid thrashing in GROMACS (mixed 52^3-72^3 grids across replicas).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


@dataclass(frozen=True)
class MDAuditResult:
    t0_core_contacts: int
    second_half_core_ge50: int
    union_min_occ_second_half: float
    per_residue_occ_second_half: dict[str, float]
    union_min_illusion_detected: bool
    verdict: str


def check_t0_core_gate(
    t0_residue_min_dist_a: Mapping[str, float],
    core_residues: Sequence[str],
    *,
    cutoff_a: float = 4.5,
    min_core_contacts: int = 2,
) -> tuple[int, ContractViolation | None]:
    """Verify starting (t=0) structure actually occupies the target core pocket before MD."""
    hits = [r for r in core_residues if t0_residue_min_dist_a.get(r, float("inf")) <= cutoff_a]
    if len(hits) < min_core_contacts:
        return len(hits), ContractViolation(
            contract="L5_MD_T0_POCKET_GATE",
            layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
            severity=Severity.CRITICAL,
            code="OFF_POCKET_T0_START",
            message=(
                f"t=0 pose contacts only {len(hits)}/{len(core_residues)} core residues within "
                f"{cutoff_a:.1f} A (required >= {min_core_contacts}); aborting MD launch."
            ),
            details={"core_hits": hits, "n_hits": len(hits), "required": min_core_contacts},
        )
    return len(hits), None


def minimum_image_distance(
    coord_a: np.ndarray,
    coord_b: np.ndarray,
    box_lengths: np.ndarray | None,
) -> float:
    """Compute orthorhombic minimum-image distance (or raw Euclidean if box_lengths is None)."""
    delta = np.asarray(coord_a, dtype=np.float64) - np.asarray(coord_b, dtype=np.float64)
    if box_lengths is not None:
        box = np.asarray(box_lengths, dtype=np.float64)
        delta = delta - box * np.round(delta / box)
    return float(np.linalg.norm(delta))


def audit_pocket_occupancy_periodic(
    residue_distances_over_time_a: Mapping[str, Sequence[float]],
    core_residues: Sequence[str],
    *,
    cutoff_a: float = 4.5,
    occ_threshold: float = 0.50,
    min_core_residues_ge50: int = 2,
) -> tuple[MDAuditResult, list[ContractViolation]]:
    """Compare per-residue second-half occupancy against naive union-min occupancy.

    Expects minimum-image (``periodic=True``) per-residue heavy-atom distances in Angstroms.
    Flags the "union-min illusion" when naive union-min occupancy >= 0.50 despite fewer than
    ``min_core_residues_ge50`` core residues remaining occupied.
    """
    all_keys = list(residue_distances_over_time_a.keys())
    if not all_keys:
        raise ValueError("residue_distances_over_time_a must be non-empty")
    n_frames = len(residue_distances_over_time_a[all_keys[0]])
    half = n_frames // 2

    t0_hits = sum(
        1 for r in core_residues if residue_distances_over_time_a[r][0] <= cutoff_a
    )
    per_res_2h: dict[str, float] = {}
    for r in all_keys:
        arr = np.asarray(residue_distances_over_time_a[r][half:], dtype=np.float64)
        per_res_2h[r] = float(np.mean(arr <= cutoff_a))

    mat_2h = np.stack([np.asarray(residue_distances_over_time_a[r][half:], dtype=np.float64) for r in all_keys], axis=0)
    union_min_2h = float(np.mean(np.min(mat_2h, axis=0) <= cutoff_a))
    core_ge50 = sum(1 for r in core_residues if per_res_2h.get(r, 0.0) >= occ_threshold)
    illusion = (union_min_2h >= occ_threshold) and (core_ge50 < min_core_residues_ge50)

    violations: list[ContractViolation] = []
    if illusion:
        violations.append(
            ContractViolation(
                contract="L5_MD_PER_RESIDUE_OCCUPANCY",
                layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
                severity=Severity.HIGH,
                code="UNION_MIN_OCCUPANCY_ILLUSION",
                message=(
                    f"Naive union-min occupancy ({union_min_2h:.2%}) falsely reports binding, "
                    f"but only {core_ge50}/{len(core_residues)} core residues sustain >={occ_threshold:.0%} occupancy."
                ),
                details={
                    "union_min_2h": union_min_2h,
                    "core_ge50": core_ge50,
                    "per_residue_occ_2h": per_res_2h,
                },
            )
        )

    verdict = "TRUE_CORE_BOUND" if core_ge50 >= min_core_residues_ge50 else "NOT_CORE_BOUND"
    res = MDAuditResult(
        t0_core_contacts=t0_hits,
        second_half_core_ge50=core_ge50,
        union_min_occ_second_half=union_min_2h,
        per_residue_occ_second_half=per_res_2h,
        union_min_illusion_detected=illusion,
        verdict=verdict,
    )
    return res, violations


def check_pme_grid_homogeneity(
    replica_pme_grids: Sequence[tuple[int, int, int]],
) -> ContractViolation | None:
    """Detect heterogeneous PME grids across concurrent MD replicas (GROMACS auto-PME trap)."""
    unique = sorted(set(replica_pme_grids))
    if len(unique) > 1:
        return ContractViolation(
            contract="L5_PME_GRID_HOMOGENEITY",
            layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
            severity=Severity.HIGH,
            code="HETEROGENEOUS_AUTO_PME_GRIDS",
            message=(
                f"Concurrent MD ensemble ran with {len(unique)} distinct PME grids {unique}; "
                "lock a fixed grid (-notunepme) for comparable electrostatics and low-variance throughput."
            ),
            details={"unique_grids": [list(g) for g in unique], "n_replicas": len(replica_pme_grids)},
        )
    return None
