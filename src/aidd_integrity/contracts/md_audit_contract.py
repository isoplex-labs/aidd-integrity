"""L5 Molecular Dynamics, Periodic Boundary Condition & PME Grid Contracts.

Prevents three verified silent MD failures:
  1. Launching complex MD from an off-pocket t=0 pose (missing t=0 core-residue gate).
  2. Union-min pocket occupancy illusion (single peripheral residue satisfying min(d) <= 4.5 A)
     and un-imaged PBC distance artifacts mistaken for unbinding.
  3. Concurrent auto-PME grid thrashing in GROMACS (mixed 52^3-72^3 grids across replicas).
"""

from __future__ import annotations

import itertools
import math
import numbers
from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity

_TRICLINIC_SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=np.float64)


def _validate_core_residues(core_residues: Sequence[str]) -> list[str]:
    if isinstance(core_residues, (str, bytes)):
        raise TypeError("core_residues must be a sequence of residue identifiers, not a bare string")
    core = list(core_residues)
    if len(set(core)) != len(core):
        raise ValueError("core_residues must not contain duplicate residue identifiers")
    return core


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
    if isinstance(cutoff_a, bool) or not math.isfinite(cutoff_a) or cutoff_a < 0:
        raise ValueError("cutoff_a must be finite and nonnegative")
    if isinstance(min_core_contacts, bool) or not isinstance(min_core_contacts, numbers.Integral) or min_core_contacts < 0:
        raise ValueError("min_core_contacts must be a nonnegative integer")
    core = _validate_core_residues(core_residues)
    hits: list[str] = []
    for r in core:
        if r not in t0_residue_min_dist_a:
            continue
        raw_dist = t0_residue_min_dist_a[r]
        if isinstance(raw_dist, (bool, np.bool_)):
            raise ValueError(f"Invalid boolean t=0 distance {raw_dist!r} for core residue {r!r}")
        dist = float(raw_dist)
        if math.isnan(dist) or dist < 0:
            raise ValueError(f"Invalid t=0 distance {dist!r} for core residue {r!r}")
        if dist <= cutoff_a:
            hits.append(r)
    if len(hits) < int(min_core_contacts):
        return len(hits), ContractViolation(
            contract="L5_MD_T0_POCKET_GATE",
            layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
            severity=Severity.CRITICAL,
            code="OFF_POCKET_T0_START",
            message=(
                f"t=0 pose contacts only {len(hits)}/{len(core)} core residues within "
                f"{cutoff_a:.1f} A (required >= {int(min_core_contacts)}); aborting MD launch."
            ),
            details={"core_hits": hits, "n_hits": len(hits), "required": int(min_core_contacts)},
        )
    return len(hits), None


def minimum_image_distance(
    coord_a: np.ndarray,
    coord_b: np.ndarray,
    box_lengths: np.ndarray | None,
) -> float:
    """Compute minimum-image distance for orthorhombic ``(3,)`` or triclinic ``(3, 3)`` boxes.

    For triclinic boxes (rows = lattice vectors ``a, b, c``), wraps into fractional
    coordinates and checks all 27 neighboring unit-cell images so rhombic dodecahedron and
    truncated octahedron boxes yield exact shortest-image distances. Pass ``None`` for raw
    Euclidean distance.
    """
    a = np.asarray(coord_a, dtype=np.float64)
    b = np.asarray(coord_b, dtype=np.float64)
    if a.ndim != 1 or a.shape != b.shape or a.size == 0 or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("coord_a and coord_b must be matched nonempty finite 1D coordinate vectors")
    delta = a - b
    if box_lengths is None:
        return float(np.linalg.norm(delta))

    box = np.asarray(box_lengths, dtype=np.float64)
    if not np.isfinite(box).all():
        raise ValueError("box_lengths must contain finite values")
    if box.ndim == 1:
        if box.shape != delta.shape or not (box > 0).all():
            raise ValueError("Orthorhombic box_lengths must match coordinate dimension and be strictly positive")
        delta = delta - box * np.round(delta / box)
        return float(np.linalg.norm(delta))
    if box.ndim == 2:
        if box.shape != (3, 3) or delta.shape != (3,):
            raise ValueError("Triclinic box matrix must have shape (3, 3) for 3D coordinates")
        if abs(float(np.linalg.det(box))) <= 1e-12:
            raise ValueError("Triclinic box matrix must be invertible (nonzero volume)")
        frac = np.linalg.solve(box.T, delta)
        frac_wrapped = frac - np.round(frac)
        candidates = (frac_wrapped + _TRICLINIC_SHIFTS) @ box
        return float(np.min(np.linalg.norm(candidates, axis=1)))
    raise ValueError(f"Unsupported box_lengths shape {box.shape}")


def audit_pocket_occupancy_periodic(
    residue_distances_over_time_a: Mapping[str, Sequence[float]],
    core_residues: Sequence[str],
    *,
    cutoff_a: float = 4.5,
    occ_threshold: float = 0.50,
    min_core_residues_ge50: int = 2,
) -> tuple[MDAuditResult, list[ContractViolation]]:
    """Compare per-residue second-half occupancy against naive union-min occupancy.

    Expects nonempty, equal-length, finite, nonnegative minimum-image (``periodic=True``)
    per-residue heavy-atom distances in Angstroms. Flags the "union-min illusion" when naive
    union-min occupancy >= ``occ_threshold`` despite fewer than ``min_core_residues_ge50``
    unique core residues remaining occupied.
    """
    if isinstance(cutoff_a, bool) or not math.isfinite(cutoff_a) or cutoff_a < 0:
        raise ValueError("cutoff_a must be finite and nonnegative")
    if isinstance(occ_threshold, bool) or not math.isfinite(occ_threshold) or not (0.0 <= occ_threshold <= 1.0):
        raise ValueError("occ_threshold must be finite and in [0, 1]")
    if (
        isinstance(min_core_residues_ge50, bool)
        or not isinstance(min_core_residues_ge50, numbers.Integral)
        or min_core_residues_ge50 < 0
    ):
        raise ValueError("min_core_residues_ge50 must be a nonnegative integer")

    core = _validate_core_residues(core_residues)
    all_keys = list(residue_distances_over_time_a.keys())
    if not all_keys:
        raise ValueError("residue_distances_over_time_a must be non-empty")

    arrays: dict[str, np.ndarray] = {}
    n_frames: int | None = None
    for r in all_keys:
        raw_seq = residue_distances_over_time_a[r]
        raw_arr = np.asarray(raw_seq)
        if raw_arr.dtype == np.bool_ or (
            not isinstance(raw_seq, np.ndarray) and any(isinstance(v, (bool, np.bool_)) for v in raw_seq)
        ):
            raise ValueError(f"Trajectory for residue {r!r} contains boolean values instead of numeric distances")
        arr = raw_arr.astype(np.float64, copy=False)
        if arr.ndim != 1 or arr.size == 0:
            raise ValueError(f"Trajectory for residue {r!r} must be a nonempty 1D array")
        if not np.isfinite(arr).all() or (arr < 0).any():
            raise ValueError(f"Trajectory for residue {r!r} contains non-finite or negative distances")
        if n_frames is None:
            n_frames = int(arr.size)
        elif int(arr.size) != n_frames:
            raise ValueError(f"All residue distance trajectories must have equal length ({n_frames} != {arr.size} at {r!r})")
        arrays[r] = arr

    assert n_frames is not None
    half = n_frames // 2

    t0_hits = sum(1 for r in core if r in arrays and float(arrays[r][0]) <= cutoff_a)
    per_res_2h: dict[str, float] = {}
    for r in all_keys:
        per_res_2h[r] = float(np.mean(arrays[r][half:] <= cutoff_a))

    mat_2h = np.stack([arrays[r][half:] for r in all_keys], axis=0)
    union_min_2h = float(np.mean(np.min(mat_2h, axis=0) <= cutoff_a))
    core_ge50 = sum(1 for r in core if per_res_2h.get(r, 0.0) >= occ_threshold)
    illusion = (union_min_2h >= occ_threshold) and (core_ge50 < int(min_core_residues_ge50))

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
                    f"but only {core_ge50}/{len(core)} core residues sustain >={occ_threshold:.0%} occupancy."
                ),
                details={
                    "union_min_2h": union_min_2h,
                    "core_ge50": core_ge50,
                    "per_residue_occ_2h": per_res_2h,
                },
            )
        )

    verdict = "TRUE_CORE_BOUND" if core_ge50 >= int(min_core_residues_ge50) else "NOT_CORE_BOUND"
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
    replica_pme_grids: Sequence[Sequence[int]],
    *,
    replica_rcoulomb_nm: Sequence[float] | None = None,
    rcoulomb_atol: float = 1e-6,
) -> ContractViolation | None:
    """Detect heterogeneous PME grids or rcoulomb cutoffs across concurrent MD replicas."""
    if not replica_pme_grids:
        raise ValueError("replica_pme_grids must be non-empty")
    normalized: list[tuple[int, int, int]] = []
    for idx, grid in enumerate(replica_pme_grids):
        if isinstance(grid, (str, bytes)):
            raise ValueError(f"Invalid PME grid at replica {idx}: {grid!r}")
        dims = list(grid)
        if len(dims) != 3 or not all(
            isinstance(d, numbers.Integral) and not isinstance(d, bool) and int(d) > 0 for d in dims
        ):
            raise ValueError(f"Each PME grid must be a 3-sequence of positive integers, got {grid!r}")
        normalized.append((int(dims[0]), int(dims[1]), int(dims[2])))

    rc_vals: list[float] | None = None
    rc_drift = False
    if replica_rcoulomb_nm is not None:
        if isinstance(rcoulomb_atol, bool) or not math.isfinite(rcoulomb_atol) or rcoulomb_atol < 0:
            raise ValueError("rcoulomb_atol must be finite and nonnegative")
        rc_raw = list(replica_rcoulomb_nm)
        if (isinstance(replica_rcoulomb_nm, np.ndarray) and replica_rcoulomb_nm.dtype == np.bool_) or any(
            isinstance(x, (bool, np.bool_)) for x in rc_raw
        ):
            raise ValueError("replica_rcoulomb_nm entries must be numeric, not booleans")
        rc_vals = [float(x) for x in rc_raw]
        if len(rc_vals) != len(normalized):
            raise ValueError("replica_rcoulomb_nm must have the same length as replica_pme_grids")
        if any(not math.isfinite(x) or x <= 0 for x in rc_vals):
            raise ValueError("replica_rcoulomb_nm entries must be finite and positive")
        rc_drift = (max(rc_vals) - min(rc_vals)) > rcoulomb_atol

    unique = sorted(set(normalized))
    if len(unique) > 1 or rc_drift:
        code = "HETEROGENEOUS_AUTO_PME_GRIDS" if len(unique) > 1 else "HETEROGENEOUS_PME_RCOULOMB"
        details: dict[str, object] = {
            "unique_grids": [list(g) for g in unique],
            "n_replicas": len(normalized),
        }
        if rc_vals is not None:
            details["rcoulomb_nm"] = rc_vals
            details["rcoulomb_span_nm"] = max(rc_vals) - min(rc_vals)
        return ContractViolation(
            contract="L5_PME_GRID_HOMOGENEITY",
            layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
            severity=Severity.HIGH,
            code=code,
            message=(
                f"Concurrent MD ensemble ran with {len(unique)} distinct PME grids {unique}"
                + (f" and rcoulomb span {max(rc_vals) - min(rc_vals):.6f} nm" if rc_vals is not None and rc_drift else "")
                + "; lock a fixed grid and cutoff (-notunepme) for comparable electrostatics."
            ),
            details=details,
        )
    return None
