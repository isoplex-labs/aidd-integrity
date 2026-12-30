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
from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity

_MEEKO_GLUE_TYPE_RE = re.compile(r"C?G[0-9]+", re.I)
_MEEKO_GLUE_NAME_RE = re.compile(r"(?:G[0-9]+|CG0)", re.I)


def _is_strict_int(value: object) -> bool:
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


def _is_strict_real(value: object) -> bool:
    return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, (bool, np.bool_))


def _as_point3(coord: object, name: str) -> np.ndarray:
    arr = np.asarray(coord, dtype=np.float64)
    if arr.shape != (3,) or not np.isfinite(arr).all():
        raise ValueError(f"{name} must be a finite (3,) coordinate vector, got shape {arr.shape}")
    return arr


def _dihedral_deg(
    p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray
) -> tuple[float | None, float | None]:
    """Compute IUPAC/Blondel-Karplus signed dihedral angle (deg) and sine for p0-p1-p2-p3."""
    left = p1 - p0
    axis = p2 - p1
    right = p3 - p2
    axis_norm = float(np.linalg.norm(axis))
    if axis_norm == 0.0:
        return None, None
    n1 = np.cross(left, axis)
    n2 = np.cross(axis, right)
    scale = float(np.linalg.norm(n1) * np.linalg.norm(n2))
    if scale == 0.0:
        return None, None
    sine = float(np.dot(np.cross(n1, n2), axis) / (scale * axis_norm))
    cosine = float(np.dot(n1, n2) / scale)
    return float(np.degrees(np.arctan2(sine, cosine))), sine


def _signed_tet_vol(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    return float(np.dot(a - d, np.cross(b - d, c - d)) / 6.0)


def audit_atropisomer_dihedral(
    coords: np.ndarray,
    quad_indices: Sequence[int],
    ref_sign: int,
    *,
    min_abs_dihedral_deg: float = 15.0,
) -> ContractViolation | None:
    """Compare a mapped, ordered a-b-c-d torsion about b->c with its reference sign.

    Use the same substituent order as the reference. Collinear or near-planar atoms
    (within ``min_abs_dihedral_deg`` of 0 deg or +/-180 deg) cannot establish axial
    handedness and are flagged as ``ATROPISOMER_DEGENERATE``. No CIP assignment is inferred.
    """
    xyz = np.asarray(coords, dtype=np.float64)
    indices = np.asarray(quad_indices)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
        raise ValueError("coords must be a finite (n_atoms, 3) array")
    if (
        indices.shape != (4,)
        or indices.dtype.kind not in "iu"
        or len(set(indices.tolist())) != 4
        or indices.min() < 0
        or indices.max() >= len(xyz)
    ):
        raise ValueError("quad_indices must name four distinct atoms in coords")
    if not _is_strict_int(ref_sign) or int(ref_sign) not in (-1, 1):
        raise ValueError("ref_sign must be -1 or +1")
    if not _is_strict_real(min_abs_dihedral_deg) or not np.isfinite(min_abs_dihedral_deg) or not (0.0 <= float(min_abs_dihedral_deg) < 90.0):
        raise ValueError("min_abs_dihedral_deg must be finite and in [0, 90)")

    angle, sine = _dihedral_deg(xyz[indices[0]], xyz[indices[1]], xyz[indices[2]], xyz[indices[3]])
    sign = 0
    if angle is not None and sine is not None:
        dist_from_plane = min(abs(angle), 180.0 - abs(angle))
        if abs(sine) > 1e-10 and dist_from_plane >= float(min_abs_dihedral_deg):
            sign = int(np.sign(sine))
    if sign == int(ref_sign):
        return None
    return ContractViolation(
        "L3_AXIAL_STEREO",
        IntegrityLayer.L3_STEREO_TOPOLOGY,
        Severity.CRITICAL,
        "ATROPISOMER_INVERSION" if sign else "ATROPISOMER_DEGENERATE",
        "The ordered torsion does not preserve the reference axial handedness.",
        {
            "quad_indices": indices.tolist(),
            "ref_sign": int(ref_sign),
            "angle_deg": angle,
            "min_abs_dihedral_deg": float(min_abs_dihedral_deg),
        },
    )


def audit_d_amino_acid_ramachandran(
    phi_deg: float, psi_deg: float, is_d_residue: bool
) -> ContractViolation | None:
    """Screen D residues occupying the right-handed alpha-helix window.

    Note: ``(-60, -45)`` is the enantiomeric mirror of L-alphaL and can occur in isolated
    D-residues inside beta-turns or cyclic peptides, while causing severe side-chain strain
    inside right-handed alpha-helices. Review context before rejecting turn residues.
    """
    if not isinstance(is_d_residue, bool):
        raise ValueError("is_d_residue must be a bool")
    if not (_is_strict_real(phi_deg) and _is_strict_real(psi_deg)) or not np.isfinite([phi_deg, psi_deg]).all():
        raise ValueError("Backbone torsions must be finite numbers")
    phi, psi = ((float(a) + 180.0) % 360.0 - 180.0 for a in (phi_deg, psi_deg))
    if is_d_residue and -100.0 <= phi <= -30.0 and -80.0 <= psi <= 0.0:
        return ContractViolation(
            "L3_D_RESIDUE_BACKBONE",
            IntegrityLayer.L3_STEREO_TOPOLOGY,
            Severity.HIGH,
            "D_RESIDUE_RAMACHANDRAN_VISE",
            "D residue occupies the right-handed alpha region. Review backbone strain.",
            {"phi_deg": phi, "psi_deg": psi},
        )
    return None


def audit_meeko_dummy_atoms(
    atom_names: Sequence[str], elements: Sequence[str]
) -> list[ContractViolation]:
    """Check exported atom names and docking types for residual Meeko macrocycle glue.

    Docking-type/element tokens are matched against ``C?G[0-9]+`` (no IUPAC element has digits).
    Atom names are matched strictly against dummy glue ``G[0-9]+`` or ``CG0``, preserving
    standard protein gamma-carbon PDB names (``CG1``, ``CG2`` on Val/Ile/Thr) when element is ``C``.
    """
    if isinstance(atom_names, str) or isinstance(elements, str):
        raise TypeError("atom_names and elements must be sequences of strings, not bare strings")
    indices = []
    for i, (name, elem) in enumerate(zip(atom_names, elements, strict=True)):
        n_tok = name.strip()
        e_tok = elem.strip()
        if _MEEKO_GLUE_TYPE_RE.fullmatch(e_tok) or _MEEKO_GLUE_NAME_RE.fullmatch(n_tok):
            indices.append(i)
    if not indices:
        return []
    return [
        ContractViolation(
            "L3_MACROCYCLE_GLUE",
            IntegrityLayer.L3_STEREO_TOPOLOGY,
            Severity.CRITICAL,
            "MEEKO_RESIDUAL_GLUE",
            "Macrocycle glue remains in a physical atom export.",
            {"atom_indices": indices, "n_glue": len(indices)},
        )
    ]


def audit_pH74_charge_consistency(
    declared_charge: int, expected_ph74_charge: int, smiles: str
) -> ContractViolation | None:
    """Compare with a curated charge for the input microstate. No pKa prediction."""
    if (
        not isinstance(smiles, str)
        or not smiles.strip()
        or not _is_strict_int(declared_charge)
        or not _is_strict_int(expected_ph74_charge)
    ):
        raise ValueError("Supply a nonempty SMILES string and integer formal charges (non-bool)")
    if int(declared_charge) == int(expected_ph74_charge):
        return None
    return ContractViolation(
        "L3_PH74_CHARGE",
        IntegrityLayer.L3_STEREO_TOPOLOGY,
        Severity.HIGH,
        "PH74_CHARGE_MISMATCH",
        "Declared charge differs from the pH 7.4 reference.",
        {
            "smiles": smiles,
            "declared_charge": int(declared_charge),
            "expected_ph74_charge": int(expected_ph74_charge),
        },
    )


@dataclass(frozen=True)
class SignedVolumeResult:
    center_label: str
    ref_volume: float
    obs_volume: float
    flipped: bool
    degenerate: bool


def check_umbrella_inversion(
    center: np.ndarray,
    n1: np.ndarray,
    n2: np.ndarray,
    n3: np.ndarray,
    n4: np.ndarray,
) -> tuple[bool, float, tuple[float, float, float, float]]:
    """Verify whether ``center`` lies strictly inside the oriented tetrahedron ``(n1, n2, n3, n4)``.

    Computes the full signed volume ``V = det([n1-n4, n2-n4, n3-n4]) / 6`` and the four
    barycentric sub-tetrahedra formed by replacing each vertex with ``center`` (equivalent to
    auditing all four ``combinations(heavy_nbs, 3)`` triples around ``center``). When
    ``|V| > 1e-12``, ``center`` is strictly inside iff all four sub-volumes share the strict
    sign of ``V``.
    """
    c = _as_point3(center, "center")
    a1 = _as_point3(n1, "n1")
    a2 = _as_point3(n2, "n2")
    a3 = _as_point3(n3, "n3")
    a4 = _as_point3(n4, "n4")
    vol = _signed_tet_vol(a1, a2, a3, a4)
    v1 = _signed_tet_vol(c, a2, a3, a4)
    v2 = _signed_tet_vol(a1, c, a3, a4)
    v3 = _signed_tet_vol(a1, a2, c, a4)
    v4 = _signed_tet_vol(a1, a2, a3, c)
    sub_vols = (v1, v2, v3, v4)
    is_inside = abs(vol) > 1e-12 and all((sv / vol) > 1e-12 for sv in sub_vols)
    return is_inside, vol, sub_vols


def compute_tetrahedral_signed_volume(
    center: np.ndarray,
    n1: np.ndarray,
    n2: np.ndarray,
    n3: np.ndarray,
    n4: np.ndarray | None = None,
    *,
    enforce_center_inside: bool = True,
) -> float:
    """Compute signed tetrahedral volume around a chiral center.

    - For quaternary centers (4 explicit neighbors ``n1, n2, n3, n4``), computes
      ``det([n1 - n4, n2 - n4, n3 - n4]) / 6`` after validating finite ``(3,)`` coordinates
      on ``center`` and all four neighbors. When ``enforce_center_inside=True`` (default) and
      the tetrahedron is non-degenerate, verifies that ``center`` lies strictly inside
      ``(n1, n2, n3, n4)`` (raising ``ValueError`` on umbrella inversion).
    - ``n4=None`` is strictly for 3-heavy-neighbor tertiary centers with an implicit H
      (e.g., amino-acid CA with N, C, CB), computing ``det([n1 - c, n2 - c, n3 - c]) / 6``.
      Do NOT pass ``n4=None`` for a quaternary center; use all four neighbors or
      :func:`audit_quaternary_tetrahedral_geometry`.
    """
    c = _as_point3(center, "center")
    a1 = _as_point3(n1, "n1")
    a2 = _as_point3(n2, "n2")
    a3 = _as_point3(n3, "n3")
    if n4 is None:
        volume = _signed_tet_vol(a1, a2, a3, c)
        if not np.isfinite(volume):
            raise ValueError("A non-finite volume cannot establish handedness")
        return volume

    is_inside, volume, sub_vols = check_umbrella_inversion(c, a1, a2, a3, n4)
    if not np.isfinite(volume):
        raise ValueError("A non-finite volume cannot establish handedness")
    if enforce_center_inside and abs(volume) > 1e-12 and not is_inside:
        raise ValueError(
            f"Umbrella inversion detected: center lies outside or on the boundary of "
            f"tetrahedron (n1, n2, n3, n4) (vol={volume:+.4f}, sub_vols={[round(v, 4) for v in sub_vols]})"
        )
    return volume


def audit_quaternary_tetrahedral_geometry(
    centers: Sequence[tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    *,
    ref_volumes: Mapping[str, float] | None = None,
    min_abs_volume: float = 0.05,
    min_barycentric_margin: float = 0.0,
) -> list[ContractViolation]:
    """Audit quaternary stereocenters across all 4 neighbor triples for umbrella inversion or chiral flip."""
    if not _is_strict_real(min_abs_volume) or not np.isfinite(min_abs_volume) or float(min_abs_volume) < 0.0:
        raise ValueError("min_abs_volume must be finite and nonnegative")
    if (
        not _is_strict_real(min_barycentric_margin)
        or not np.isfinite(min_barycentric_margin)
        or not (0.0 <= float(min_barycentric_margin) < 0.25)
    ):
        raise ValueError("min_barycentric_margin must be finite and in [0, 0.25)")

    violations: list[ContractViolation] = []
    for label, center, n1, n2, n3, n4 in centers:
        is_inside, vol, sub_vols = check_umbrella_inversion(center, n1, n2, n3, n4)
        degenerate = abs(vol) < float(min_abs_volume)
        if degenerate:
            violations.append(
                ContractViolation(
                    contract="L3_QUATERNARY_TETRAHEDRAL",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.CRITICAL,
                    code="CHIRAL_PLANAR_COLLAPSE",
                    message=f"Quaternary center {label}: degenerate tetrahedral volume {vol:+.4f} A^3",
                    details={"center": label, "volume": vol, "sub_volumes": list(sub_vols)},
                )
            )
            continue

        bary = [sv / vol for sv in sub_vols]
        if not is_inside or min(bary) <= float(min_barycentric_margin):
            violations.append(
                ContractViolation(
                    contract="L3_QUATERNARY_TETRAHEDRAL",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.CRITICAL,
                    code="UMBRELLA_INVERSION",
                    message=(
                        f"Quaternary center {label} escaped tetrahedron (n1, n2, n3, n4): "
                        f"min barycentric coordinate {min(bary):+.4f} <= {min_barycentric_margin:.4f}"
                    ),
                    details={
                        "center": label,
                        "volume": vol,
                        "sub_volumes": list(sub_vols),
                        "barycentric_coords": bary,
                    },
                )
            )

        if ref_volumes is not None and label in ref_volumes:
            ref_vol = ref_volumes[label]
            if not _is_strict_real(ref_vol) or not np.isfinite(ref_vol):
                raise ValueError(f"Non-finite reference volume at {label}")
            ref_vol_f = float(ref_vol)
            if abs(ref_vol_f) < float(min_abs_volume):
                violations.append(
                    ContractViolation(
                        contract="L3_QUATERNARY_TETRAHEDRAL",
                        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                        severity=Severity.CRITICAL,
                        code="CHIRAL_PLANAR_COLLAPSE",
                        message=f"Quaternary center {label}: degenerate reference volume {ref_vol_f:+.4f} A^3",
                        details={"center": label, "ref_volume": ref_vol_f, "obs_volume": vol},
                    )
                )
            elif (ref_vol_f > 0.0) != (vol > 0.0):
                violations.append(
                    ContractViolation(
                        contract="L3_QUATERNARY_TETRAHEDRAL",
                        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                        severity=Severity.CRITICAL,
                        code="CHIRAL_INVERSION",
                        message=f"Quaternary center {label}: ref_vol={ref_vol_f:+.4f}, obs_vol={vol:+.4f} (INVERTED)",
                        details={"center": label, "ref_volume": ref_vol_f, "obs_volume": vol},
                    )
                )
    return violations


def compare_chiral_volumes(
    centers: list[tuple[str, float, float]],
    *,
    min_abs_volume: float = 0.05,
) -> tuple[list[SignedVolumeResult], list[ContractViolation]]:
    """Compare reference vs observed signed tetrahedral volumes across stereocenters."""
    if not _is_strict_real(min_abs_volume) or not np.isfinite(min_abs_volume) or float(min_abs_volume) < 0.0:
        raise ValueError("min_abs_volume must be finite and nonnegative")
    threshold = float(min_abs_volume)
    results: list[SignedVolumeResult] = []
    violations: list[ContractViolation] = []
    for label, ref_vol, obs_vol in centers:
        if not (_is_strict_real(ref_vol) and _is_strict_real(obs_vol)) or not np.isfinite([ref_vol, obs_vol]).all():
            raise ValueError(f"Non-finite signed volume at {label}")
        ref_f, obs_f = float(ref_vol), float(obs_vol)
        degenerate = abs(ref_f) < threshold or abs(obs_f) < threshold
        flipped = (not degenerate) and ((ref_f > 0.0) != (obs_f > 0.0))
        res = SignedVolumeResult(
            center_label=label,
            ref_volume=ref_f,
            obs_volume=obs_f,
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
                        f"Stereocenter {label}: ref_vol={ref_f:+.4f}, obs_vol={obs_f:+.4f} "
                        f"({'INVERTED' if flipped else 'DEGENERATE'})"
                    ),
                    details={
                        "center": label,
                        "ref_volume": ref_f,
                        "obs_volume": obs_f,
                        "flipped": flipped,
                        "degenerate": degenerate,
                    },
                )
            )
    return results, violations


def audit_amide_planarity(
    amides: Sequence[tuple],
    *,
    max_abs_volume_a3: float = 0.04,
    max_omega_dev_deg: float = 20.0,
    max_n_abs_volume_a3: float | None = None,
) -> list[ContractViolation]:
    """Audit peptide/amide bond planarity via carbonyl-C improper, omega torsion, and N-pyramidalization.

    Accepts tuples of length:
      - 5: ``(label, ca_i, c_atom, o_atom, n_atom)`` — carbonyl-C improper ``|V(C; CA_i, O, N)|``
      - 6: ``(label, ca_i, c_atom, o_atom, n_atom, ca_next)`` — also checks peptide
           ``omega = dihedral(CA_i, C, N, CA_{i+1})`` within ``+/-max_omega_dev_deg`` of 180 or 0 deg
      - 7: ``(label, ca_i, c_atom, o_atom, n_atom, ca_next, n_sub)`` — also checks amide
           N-pyramidalization ``|V(N; C, CA_{i+1}, n_sub)|`` when ``n_sub`` is not ``None``.
    """
    if not _is_strict_real(max_abs_volume_a3) or not np.isfinite(max_abs_volume_a3) or float(max_abs_volume_a3) < 0.0:
        raise ValueError("max_abs_volume_a3 must be finite and nonnegative")
    if not _is_strict_real(max_omega_dev_deg) or not np.isfinite(max_omega_dev_deg) or not (0.0 <= float(max_omega_dev_deg) <= 90.0):
        raise ValueError("max_omega_dev_deg must be finite and in [0, 90]")
    n_limit = float(max_abs_volume_a3) if max_n_abs_volume_a3 is None else max_n_abs_volume_a3
    if not _is_strict_real(n_limit) or not np.isfinite(n_limit) or float(n_limit) < 0.0:
        raise ValueError("max_n_abs_volume_a3 must be finite and nonnegative")
    c_limit = float(max_abs_volume_a3)
    omega_limit = float(max_omega_dev_deg)
    n_limit_f = float(n_limit)

    violations: list[ContractViolation] = []
    for entry in amides:
        if len(entry) == 5:
            label, ca, c_atom, o_atom, n_atom = entry
            ca_next, n_sub = None, None
        elif len(entry) == 6:
            label, ca, c_atom, o_atom, n_atom, ca_next = entry
            n_sub = None
        elif len(entry) == 7:
            label, ca, c_atom, o_atom, n_atom, ca_next, n_sub = entry
        else:
            raise ValueError(
                f"Each amide entry must be a 5-, 6-, or 7-tuple, got length {len(entry)}"
            )

        ca_p = _as_point3(ca, f"{label}.ca")
        c_p = _as_point3(c_atom, f"{label}.c_atom")
        o_p = _as_point3(o_atom, f"{label}.o_atom")
        n_p = _as_point3(n_atom, f"{label}.n_atom")

        vol = abs(compute_tetrahedral_signed_volume(c_p, ca_p, o_p, n_p))
        if vol > c_limit:
            violations.append(
                ContractViolation(
                    contract="L3_AMIDE_PLANARITY",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.HIGH,
                    code="AMIDE_OUT_OF_PLANE",
                    message=f"Amide {label} carbonyl-C improper volume {vol:.4f} A^3 > {c_limit:.4f} A^3",
                    details={"amide": label, "abs_volume_a3": vol, "threshold_a3": c_limit},
                )
            )

        ca_next_p = _as_point3(ca_next, f"{label}.ca_next") if ca_next is not None else None
        if ca_next_p is not None:
            omega, _ = _dihedral_deg(ca_p, c_p, n_p, ca_next_p)
            if omega is None:
                violations.append(
                    ContractViolation(
                        contract="L3_AMIDE_PLANARITY",
                        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                        severity=Severity.HIGH,
                        code="AMIDE_OMEGA_TWIST",
                        message=f"Amide {label} peptide omega torsion is degenerate (collinear atoms)",
                        details={"amide": label, "omega_deg": None, "threshold_deg": omega_limit},
                    )
                )
            else:
                omega_dev = min(abs(omega), 180.0 - abs(omega))
                if omega_dev > omega_limit:
                    violations.append(
                        ContractViolation(
                            contract="L3_AMIDE_PLANARITY",
                            layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                            severity=Severity.HIGH,
                            code="AMIDE_OMEGA_TWIST",
                            message=(
                                f"Amide {label} peptide omega={omega:+.2f} deg deviates "
                                f"{omega_dev:.2f} deg from planarity (> {omega_limit:.2f} deg)"
                            ),
                            details={
                                "amide": label,
                                "omega_deg": omega,
                                "omega_dev_deg": omega_dev,
                                "threshold_deg": omega_limit,
                            },
                        )
                    )

        if n_sub is not None:
            if ca_next_p is None:
                raise ValueError(f"Amide {label}: n_sub requires ca_next to evaluate N-pyramidalization")
            n_sub_p = _as_point3(n_sub, f"{label}.n_sub")
            n_vol = abs(compute_tetrahedral_signed_volume(n_p, c_p, ca_next_p, n_sub_p))
            if n_vol > n_limit_f:
                violations.append(
                    ContractViolation(
                        contract="L3_AMIDE_PLANARITY",
                        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                        severity=Severity.HIGH,
                        code="AMIDE_N_PYRAMIDALIZATION",
                        message=f"Amide {label} N-pyramidalization improper volume {n_vol:.4f} A^3 > {n_limit_f:.4f} A^3",
                        details={"amide": label, "abs_n_volume_a3": n_vol, "threshold_a3": n_limit_f},
                    )
                )
    return violations


def audit_ring_closure(
    bonds: Sequence[tuple],
    *,
    ref_length_a: float = 1.329,
    tol_a: float = 0.25,
) -> list[ContractViolation]:
    """Verify covalent closure bonds (e.g., head-to-tail C-N amide or disulfide S-S).

    Each bond entry may be a 3-tuple ``(label, a_xyz, b_xyz)`` using the default
    ``ref_length_a``/``tol_a``, or a 4-/5-tuple ``(label, a_xyz, b_xyz, bond_ref[, bond_tol])``
    for mixed closure chemistries (e.g., amide + disulfide in the same macrocycle).
    """
    if not _is_strict_real(ref_length_a) or not np.isfinite(ref_length_a) or float(ref_length_a) <= 0.0:
        raise ValueError("ref_length_a must be finite and strictly positive")
    if not _is_strict_real(tol_a) or not np.isfinite(tol_a) or float(tol_a) < 0.0:
        raise ValueError("tol_a must be finite and nonnegative")

    violations: list[ContractViolation] = []
    for entry in bonds:
        if len(entry) == 3:
            label, a_xyz, b_xyz = entry
            b_ref, b_tol = float(ref_length_a), float(tol_a)
        elif len(entry) == 4:
            label, a_xyz, b_xyz, b_ref_raw = entry
            if not _is_strict_real(b_ref_raw) or not np.isfinite(b_ref_raw) or float(b_ref_raw) <= 0.0:
                raise ValueError(f"Bond {label}: ref_length_a must be finite and positive")
            b_ref, b_tol = float(b_ref_raw), float(tol_a)
        elif len(entry) == 5:
            label, a_xyz, b_xyz, b_ref_raw, b_tol_raw = entry
            if not _is_strict_real(b_ref_raw) or not np.isfinite(b_ref_raw) or float(b_ref_raw) <= 0.0:
                raise ValueError(f"Bond {label}: ref_length_a must be finite and positive")
            if not _is_strict_real(b_tol_raw) or not np.isfinite(b_tol_raw) or float(b_tol_raw) < 0.0:
                raise ValueError(f"Bond {label}: tol_a must be finite and nonnegative")
            b_ref, b_tol = float(b_ref_raw), float(b_tol_raw)
        else:
            raise ValueError(f"Each closure bond must be a 3-, 4-, or 5-tuple, got length {len(entry)}")

        a_p = _as_point3(a_xyz, f"{label}.a_xyz")
        b_p = _as_point3(b_xyz, f"{label}.b_xyz")
        dist = float(np.linalg.norm(a_p - b_p))
        if abs(dist - b_ref) > b_tol:
            violations.append(
                ContractViolation(
                    contract="L3_COVALENT_CLOSURE",
                    layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                    severity=Severity.CRITICAL,
                    code="BROKEN_OR_OPEN_COVALENT_BOND",
                    message=f"Closure bond {label} length {dist:.4f} A outside {b_ref:.3f} +/- {b_tol:.3f} A",
                    details={"bond": label, "distance_a": dist, "ref_length_a": b_ref, "tol_a": b_tol},
                )
            )
    return violations


def audit_charge_spin_parity(
    molecule_id: str,
    atomic_numbers: Sequence[int] | np.ndarray,
    total_charge: int,
    spin_multiplicity: int,
    *,
    initial_charges_sum: float | None = None,
) -> list[ContractViolation]:
    """Enforce quantum electron-spin parity, Pauli bound, and ASE initial_charges consistency.

    Prevents silent evaluation of unphysical electronic states (e.g., FairChem UMA omol
    defaulting ionized drugs to charge=0, spin=1 => odd electron singlet, accepting spin=0,
    or accepting impossible high-spin states with ``2S+1 > N_e + 1``).
    """
    if not _is_strict_int(total_charge) or not _is_strict_int(spin_multiplicity):
        raise ValueError("total_charge and spin_multiplicity must be integers (non-bool)")
    if initial_charges_sum is not None:
        if not _is_strict_real(initial_charges_sum) or not np.isfinite(initial_charges_sum):
            raise ValueError("initial_charges_sum must be a finite real number")

    if isinstance(atomic_numbers, np.ndarray):
        if atomic_numbers.ndim != 1 or atomic_numbers.size == 0 or atomic_numbers.dtype.kind not in "iu":
            raise ValueError("atomic_numbers must be a nonempty 1D integer array of positive nuclear charges")
        if (atomic_numbers <= 0).any():
            raise ValueError("atomic_numbers must be strictly positive")
        sum_z = int(np.sum(atomic_numbers, dtype=np.int64))
    else:
        z_list = list(atomic_numbers)
        if not z_list or not all(_is_strict_int(z) and int(z) > 0 for z in z_list):
            raise ValueError("atomic_numbers must be a nonempty sequence of positive integers (non-bool)")
        sum_z = sum(int(z) for z in z_list)

    q = int(total_charge)
    mult = int(spin_multiplicity)
    violations: list[ContractViolation] = []
    if mult < 1:
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="UNPHYSICAL_SPIN_MULTIPLICITY",
                message=f"{molecule_id}: spin multiplicity 2S+1={mult} < 1 is unphysical.",
                details={"molecule_id": molecule_id, "spin_multiplicity": mult},
            )
        )
    if initial_charges_sum is not None and abs(float(initial_charges_sum) - float(q)) > 1e-3:
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="INITIAL_CHARGES_IGNORED",
                message=(
                    f"{molecule_id}: sum(initial_charges)={float(initial_charges_sum):+.3f} disagrees with "
                    f"supplied total_charge={q:+d} (silent charge drop)."
                ),
                details={
                    "molecule_id": molecule_id,
                    "initial_charges_sum": float(initial_charges_sum),
                    "total_charge": q,
                },
            )
        )
    n_electrons = sum_z - q
    if mult >= 1 and (
        n_electrons < 0
        or mult > n_electrons + 1
        or (n_electrons % 2) != ((mult - 1) % 2)
    ):
        violations.append(
            ContractViolation(
                contract="L3_ELECTRON_SPIN_PARITY",
                layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
                severity=Severity.CRITICAL,
                code="ELECTRON_SPIN_PARITY_VIOLATION",
                message=(
                    f"{molecule_id}: N_e={n_electrons} (sum_Z={sum_z}, charge={q:+d}) "
                    f"is quantum-mechanically incompatible with spin multiplicity 2S+1={mult}."
                ),
                details={
                    "molecule_id": molecule_id,
                    "sum_z": sum_z,
                    "total_charge": q,
                    "n_electrons": n_electrons,
                    "spin_multiplicity": mult,
                },
            )
        )
    return violations
