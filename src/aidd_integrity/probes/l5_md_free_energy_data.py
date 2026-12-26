"""L5 MD, PBC Imaging, Occupancy & PME Grid Integrity Probes."""

from __future__ import annotations

import numpy as np

from ..contracts.md_audit_contract import (
    audit_pocket_occupancy_periodic,
    check_pme_grid_homogeneity,
    check_t0_core_gate,
    minimum_image_distance,
)
from ..schema import IntegrityLayer, ProbeResult


def run_l5_md_pbc_and_pme_probe() -> ProbeResult:
    """Verify L5 contracts intercept off-pocket t=0, PBC wrapping illusion, union-min illusion, and PME grid drift."""
    # 1. Off-pocket t=0 detection
    _, v_t0 = check_t0_core_gate({"CORE1": 8.2, "CORE2": 9.4, "CORE3": 3.8}, ["CORE1", "CORE2", "CORE3"])

    # 2. Minimum-image PBC wrapping proof (ligand wrapped across 60 A box edge is actually 2.0 A away, not 58.0 A)
    raw_d = minimum_image_distance(np.array([1.0, 0.0, 0.0]), np.array([59.0, 0.0, 0.0]), box_lengths=None)
    pbc_d = minimum_image_distance(np.array([1.0, 0.0, 0.0]), np.array([59.0, 0.0, 0.0]), box_lengths=np.array([60.0, 60.0, 60.0]))
    pbc_ok = (abs(raw_d - 58.0) < 1e-6) and (abs(pbc_d - 2.0) < 1e-6)

    # 3. Union-min illusion: single peripheral residue stays <= 4.5 A while all core residues leave (> 9 A)
    traj = {
        "CORE1": [3.5, 3.8, 9.2, 10.1, 11.0, 10.8],
        "CORE2": [3.9, 4.1, 8.8, 9.5, 10.4, 11.2],
        "EDGE_ONLY": [3.8, 3.9, 4.0, 4.1, 3.9, 4.2],
    }
    md_res, v_occ = audit_pocket_occupancy_periodic(traj, core_residues=["CORE1", "CORE2"])

    # 4. GROMACS heterogeneous concurrent PME grids
    v_pme = check_pme_grid_homogeneity([(72, 72, 72), (64, 64, 64), (60, 60, 60), (52, 52, 52)])

    violations = ([v_t0] if v_t0 else []) + list(v_occ) + ([v_pme] if v_pme else [])
    passed = (v_t0 is not None) and pbc_ok and md_res.union_min_illusion_detected and (v_pme is not None)
    return ProbeResult(
        probe_id="PROBE-L5-MD-PBC-PME-SYNTHETIC",
        layer=IntegrityLayer.L5_MD_FREE_ENERGY_DATA,
        tool="MDAuditContract",
        passed=passed,
        silent_corruption_detected=passed,
        metrics={
            "raw_unimaged_dist_a": raw_d,
            "pbc_min_image_dist_a": pbc_d,
            "union_min_2h": md_res.union_min_occ_second_half,
            "core_ge50_2h": md_res.second_half_core_ge50,
            "union_min_illusion_detected": md_res.union_min_illusion_detected,
        },
        violations=violations,
        notes="Verifies L5 detection of off-pocket t=0, PBC wrapping artifacts, union-min illusions, and auto-PME grid drift.",
    )
