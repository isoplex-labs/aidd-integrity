"""L3 Molecular Representation, Topology & Stereochemistry Probes."""

from __future__ import annotations

import numpy as np

from ..contracts.stereo_verifier import (
    audit_amide_planarity,
    audit_ring_closure,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
)
from ..schema import IntegrityLayer, ProbeResult


def run_l3_stereo_synthetic_probe() -> ProbeResult:
    """Deterministic synthetic verification of 3D CIP chiral-flip, amide-pyramidalization, and open-ring traps."""
    c_atom = np.array([0.0, 0.0, 0.0])
    n1 = np.array([1.0, 1.0, 1.0])
    n2 = np.array([1.0, -1.0, -1.0])
    n3 = np.array([-1.0, 1.0, -1.0])
    n4 = np.array([-1.0, -1.0, 1.0])

    ref_vol = compute_tetrahedral_signed_volume(c_atom, n1, n2, n3, n4)
    # Mirror reflection across z=0 flips chirality while keeping all bond lengths and angles identical
    mirror_vol = compute_tetrahedral_signed_volume(
        c_atom,
        n1 * np.array([1, 1, -1]),
        n2 * np.array([1, 1, -1]),
        n3 * np.array([1, 1, -1]),
        n4 * np.array([1, 1, -1]),
    )
    _, chiral_v = compare_chiral_volumes([("RES1_CA_EXACT", ref_vol, ref_vol), ("RES2_CA_MIRROR", ref_vol, mirror_vol)])

    # Planar vs pyramidalized single-bond C-N amide
    ca = np.array([-1.5, 0.0, 0.0])
    c = np.array([0.0, 0.0, 0.0])
    o = np.array([0.6, 1.1, 0.0])
    n_planar = np.array([0.7, -1.1, 0.0])
    n_pyramidal = np.array([0.7, -1.1, 0.9])
    amide_v = audit_amide_planarity(
        [("AMIDE_PLANAR", ca, c, o, n_planar), ("AMIDE_PYRAMIDAL", ca, c, o, n_pyramidal)]
    )

    # Closed vs open macrocycle C-N bond
    ring_v = audit_ring_closure(
        [
            ("RING_CLOSED", np.array([0.0, 0.0, 0.0]), np.array([1.33, 0.0, 0.0])),
            ("RING_OPEN", np.array([0.0, 0.0, 0.0]), np.array([4.85, 0.0, 0.0])),
        ]
    )

    all_v = chiral_v + amide_v + ring_v
    detected_all_three = len(chiral_v) == 1 and len(amide_v) == 1 and len(ring_v) == 1
    return ProbeResult(
        probe_id="PROBE-L3-STEREO-TOPOLOGY-SYNTHETIC",
        layer=IntegrityLayer.L3_STEREO_TOPOLOGY,
        tool="StereoTopologyContract",
        passed=detected_all_three,
        silent_corruption_detected=detected_all_three,
        metrics={
            "ref_volume": ref_vol,
            "mirror_volume": mirror_vol,
            "chiral_violations": len(chiral_v),
            "amide_violations": len(amide_v),
            "ring_violations": len(ring_v),
        },
        violations=all_v,
        notes="Verifies mirror-image chiral flip, single-bond amide pyramidalization, and open-ring closure interception.",
    )
