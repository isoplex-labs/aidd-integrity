"""L3 Molecular Representation, Topology & Stereochemistry Contracts.

Pure-NumPy 3D geometric invariants (zero heavy dependency required for core verification):
  1. Tetrahedral signed volume check (detects chiral inversions / diastereomer flips
     even when PoseBusters local geometry checks pass).
  2. Single-bond C-N amide improper planarity check (catches Boltz-2 PlanarBondPotential
     single-bond blindspot).
  3. Macrocycle / covalent ring-closure bond length audit (catches Chai-1 / co-folding
     silent open-ring failures).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


def audit_atropisomer_dihedral(
    coords: np.ndarray, quad_indices: Sequence[int], ref_sign: int
) -> ContractViolation | None:
    """Compare a mapped, ordered a-b-c-d torsion about b→c with its reference sign.

    Use the same substituent order as the reference. Collinear or planar atoms
    cannot establish axial handedness. No CIP assignment is inferred here.
    """
    xyz = np.asarray(coords, dtype=np.float64)
    indices = np.asarray(quad_indices)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
        raise ValueError("coords must be a finite (n_atoms, 3) array")
    if (indices.shape != (4,) or indices.dtype.kind not in "iu" or len(set(indices)) != 4
            or indices.min() < 0 or indices.max() >= len(xyz)):
        raise ValueError("quad_indices must name four distinct atoms in coords")
    if ref_sign not in (-1, 1):
        raise ValueError("ref_sign must be -1 or +1")
    left, axis, right = np.diff(xyz[indices], axis=0)
    n1, n2 = np.cross(left, axis), np.cross(axis, right)
    scale = np.linalg.norm(n1) * np.linalg.norm(n2)
    sign = 0
    angle = None
    if scale > 0:
        sine = np.dot(np.cross(n1, n2), axis) / (scale * np.linalg.norm(axis))
        cosine = np.dot(n1, n2) / scale
        angle = float(np.degrees(np.arctan2(sine, cosine)))
        if abs(sine) > 1e-10:
            sign = int(np.sign(sine))
    if sign == ref_sign:
        return None
    return ContractViolation(
        "L3_AXIAL_STEREO", IntegrityLayer.L3_STEREO_TOPOLOGY, Severity.CRITICAL,
        "ATROPISOMER_INVERSION" if sign else "ATROPISOMER_DEGENERATE",
        "The ordered torsion does not preserve the reference axial handedness.",
        {"quad_indices": indices.tolist(), "ref_sign": int(ref_sign), "angle_deg": angle},
    )


def audit_d_amino_acid_ramachandran(
    phi_deg: float, psi_deg: float, is_d_residue: bool
) -> ContractViolation | None:
    """Screen D residues in a right-handed alpha-helix window, not all negative phi."""
    if not np.isfinite([phi_deg, psi_deg]).all():
        raise ValueError("Backbone torsions must be finite")
    phi, psi = ((float(a) + 180) % 360 - 180 for a in (phi_deg, psi_deg))
    if is_d_residue and -100 <= phi <= -30 and -80 <= psi <= 0:
        return ContractViolation(
            "L3_D_RESIDUE_BACKBONE", IntegrityLayer.L3_STEREO_TOPOLOGY, Severity.HIGH,
            "D_RESIDUE_RAMACHANDRAN_VISE",
            "D residue occupies the right-handed alpha region. Review backbone strain.",
            {"phi_deg": phi, "psi_deg": psi},
        )
    return None


def audit_meeko_dummy_atoms(
    atom_names: Sequence[str], elements: Sequence[str]
) -> list[ContractViolation]:
    """Check exported atom names and docking types for numbered macrocycle glue."""
    indices = [
        i for i, pair in enumerate(zip(atom_names, elements, strict=True))
        if any(re.fullmatch(r"C?G[0-9]+", token.strip(), re.I) for token in pair)
    ]
    if not indices:
        return []
    return [ContractViolation(
        "L3_MACROCYCLE_GLUE", IntegrityLayer.L3_STEREO_TOPOLOGY, Severity.CRITICAL,
        "MEEKO_RESIDUAL_GLUE", "Macrocycle glue remains in a physical atom export.",
        {"atom_indices": indices, "n_glue": len(indices)},
    )]


def audit_pH74_charge_consistency(
    declared_charge: int, expected_ph74_charge: int, smiles: str
) -> ContractViolation | None:
    """Compare with a curated charge for the input microstate. No pKa prediction."""
    if not smiles.strip() or not all(isinstance(q, (int, np.integer))
                                    for q in (declared_charge, expected_ph74_charge)):
        raise ValueError("Supply a SMILES and integer formal charges")
    if declared_charge == expected_ph74_charge:
        return None
    return ContractViolation(
        "L3_PH74_CHARGE", IntegrityLayer.L3_STEREO_TOPOLOGY, Severity.HIGH,
        "PH74_CHARGE_MISMATCH", "Declared charge differs from the pH 7.4 reference.",
        {"smiles": smiles, "declared_charge": int(declared_charge),
         "expected_ph74_charge": int(expected_ph74_charge)},
    )


@dataclass(frozen=True)
class SignedVolumeResult:
    center_label: str
    ref_volume: float
    obs_volume: float
    flipped: bool
    degenerate: bool


def compute_tetrahedral_signed_volume(
    center: np.ndarray,
    n1: np.ndarray,
    n2: np.ndarray,
    n3: np.ndarray,
    n4: np.ndarray | None = None,
) -> float:
    """Compute signed tetrahedral volume around a chiral center.

    If 4 explicit neighbors ``(n1, n2, n3, n4)`` are given, computes
    ``det([n1 - n4, n2 - n4, n3 - n4]) / 6``.
    If 3 heavy-atom neighbors ``(n1, n2, n3)`` plus ``center`` are given (e.g., implicit H
    at amino-acid CA with N, C, CB), computes ``det([n1 - c, n2 - c, n3 - c]) / 6``.
    """
    origin = np.asarray(n4 if n4 is not None else center, dtype=np.float64)
    v1 = np.asarray(n1, dtype=np.float64) - origin
    v2 = np.asarray(n2, dtype=np.float64) - origin
    v3 = np.asarray(n3, dtype=np.float64) - origin
    volume = float(np.dot(v1, np.cross(v2, v3)) / 6.0)
    if not np.isfinite(volume):
        raise ValueError("A non-finite volume cannot establish handedness")
    return volume


def compare_chiral_volumes(
    centers: list[tuple[str, float, float]],
    *,
    min_abs_volume: float = 0.05,
) -> tuple[list[SignedVolumeResult], list[ContractViolation]]:
    """Compare reference vs observed signed tetrahedral volumes across stereocenters."""
    results: list[SignedVolumeResult] = []
    violations: list[ContractViolation] = []
    for label, ref_vol, obs_vol in centers:
        if not np.isfinite([ref_vol, obs_vol]).all():
            raise ValueError(f"Non-finite signed volume at {label}")
        degenerate = abs(ref_vol) < min_abs_volume or abs(obs_vol) < min_abs_volume
        flipped = (not degenerate) and ((ref_vol > 0) != (obs_vol > 0))
        res = SignedVolumeResult(
            center_label=label,
            ref_volume=ref_vol,
            obs_volume=obs_vol,
            flipped=flipped,
            degenerate=degenerate,
        )
        results.append(res)
        if flipped or degenerate:
            violations.append(
                ContractViolation(
                    contract="L3_CHIRAL_SIGNED_VOLUME",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.CRITICAL,
                    code="CHIRAL_INVERSION" if flipped else "CHIRAL_PLANAR_COLLAPSE",
                    message=(
                        f"Stereocenter {label}: ref_vol={ref_vol:+.4f}, obs_vol={obs_vol:+.4f} "
                        f"({'INVERTED' if flipped else 'DEGENERATE'})"
                    ),
                    details={
                        "center": label,
                        "ref_volume": ref_vol,
                        "obs_volume": obs_vol,
                        "flipped": flipped,
                        "degenerate": degenerate,
                    },
                )
            )
    return results, violations


def audit_amide_planarity(
    amides: list[tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    *,
    max_abs_volume_a3: float = 0.12,
) -> list[ContractViolation]:
    """Audit peptide/amide bond planarity (C_alpha, C, O, N) via improper signed volume.

    Catches single-bond C-N amide pyramidalization missed by bond-order-gated planar potentials.
    """
    violations: list[ContractViolation] = []
    for label, ca, c_atom, o_atom, n_atom in amides:
        vol = abs(compute_tetrahedral_signed_volume(c_atom, ca, o_atom, n_atom))
        if vol > max_abs_volume_a3:
            violations.append(
                ContractViolation(
                    contract="L3_AMIDE_PLANARITY",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.HIGH,
                    code="AMIDE_OUT_OF_PLANE",
                    message=f"Amide {label} out-of-plane improper volume {vol:.4f} A^3 > {max_abs_volume_a3:.4f} A^3",
                    details={"amide": label, "abs_volume_a3": vol, "threshold_a3": max_abs_volume_a3},
                )
            )
    return violations


def audit_ring_closure(
    bonds: list[tuple[str, np.ndarray, np.ndarray]],
    *,
    ref_length_a: float = 1.329,
    tol_a: float = 0.25,
) -> list[ContractViolation]:
    """Verify covalent closure bonds (e.g., head-to-tail C-N amide or disulfide S-S)."""
    violations: list[ContractViolation] = []
    for label, a_xyz, b_xyz in bonds:
        dist = float(np.linalg.norm(np.asarray(a_xyz, dtype=np.float64) - np.asarray(b_xyz, dtype=np.float64)))
        if not np.isfinite(dist):
            raise ValueError(f"Non-finite closure distance at {label}")
        if abs(dist - ref_length_a) > tol_a:
            violations.append(
                ContractViolation(
                    contract="L3_COVALENT_CLOSURE",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.CRITICAL,
                    code="BROKEN_OR_OPEN_COVALENT_BOND",
                    message=f"Closure bond {label} length {dist:.4f} A outside {ref_length_a:.3f} +/- {tol_a:.3f} A",
                    details={"bond": label, "distance_a": dist, "ref_length_a": ref_length_a, "tol_a": tol_a},
                )
            )
    return violations


def audit_charge_spin_parity(
    molecule_id: str,
    atomic_numbers: list[int] | np.ndarray,
    total_charge: int,
    spin_multiplicity: int,
    *,
    initial_charges_sum: float | None = None,
) -> list[ContractViolation]:
    """Enforce quantum electron-spin parity and ASE initial_charges consistency for MLIP/QM inputs.

    Prevents silent evaluation of unphysical electronic states (e.g., FairChem UMA omol
    defaulting ionized drugs to charge=0, spin=1 => odd electron singlet, or accepting spin=0).
    """
    violations: list[ContractViolation] = []
    sum_z = int(np.sum(np.asarray(atomic_numbers, dtype=np.int64)))
    if spin_multiplicity < 1:
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="UNPHYSICAL_SPIN_MULTIPLICITY",
                message=f"{molecule_id}: spin multiplicity 2S+1={spin_multiplicity} < 1 is unphysical.",
                details={"molecule_id": molecule_id, "spin_multiplicity": spin_multiplicity},
            )
        )
    if initial_charges_sum is not None and abs(initial_charges_sum - float(total_charge)) > 1e-3:
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="INITIAL_CHARGES_IGNORED",
                message=(
                    f"{molecule_id}: sum(initial_charges)={initial_charges_sum:+.3f} disagrees with "
                    f"supplied total_charge={total_charge:+d} (silent charge drop)."
                ),
                details={
                    "molecule_id": molecule_id,
                    "initial_charges_sum": initial_charges_sum,
                    "total_charge": total_charge,
                },
            )
        )
    n_electrons = sum_z - int(total_charge)
    if spin_multiplicity >= 1 and (n_electrons < 0 or (n_electrons % 2) != ((spin_multiplicity - 1) % 2)):
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="ELECTRON_SPIN_PARITY_VIOLATION",
                message=(
                    f"{molecule_id}: N_e={n_electrons} (sum_Z={sum_z}, charge={total_charge:+d}) "
                    f"is quantum-mechanically incompatible with spin multiplicity 2S+1={spin_multiplicity}."
                ),
                details={
                    "molecule_id": molecule_id,
                    "sum_z": sum_z,
                    "total_charge": total_charge,
                    "n_electrons": n_electrons,
                    "spin_multiplicity": spin_multiplicity,
                },
            )
        )
    return violations
