"""L4 Pipeline Metadata, Indexing & Concurrency Integrity Probes."""

from __future__ import annotations

from ..contracts.docking_manifest import audit_docking_reproducibility, build_docking_manifest
from ..contracts.metadata_guard import (
    audit_bfactor_coordinate_alignment,
    audit_residue_index_mapping,
    audit_sample_index_alignment,
)
from ..schema import IntegrityLayer, ProbeResult


def run_l4_metadata_and_docking_probe() -> ProbeResult:
    """Verify L4 contracts intercept CIF/CSV index desync, B-factor mismatch, residue shift, and OMP race."""
    v_idx = audit_sample_index_alignment([("design_0", 2, 2), ("design_1", 0, 3)])
    v_bf = audit_bfactor_coordinate_alignment("design_1", [0.71, 0.65, 0.60], [0.89, 0.88, 0.85])
    # Simulate PDB chain starting at auth_seq_id=24 (1-based array index 1)
    chain_auth = list(range(24, 124))
    v_res = audit_residue_index_mapping(
        requested_auth_ids=[36, 40],
        chain_auth_seq_ids=chain_auth,
        engine_supplied_indices=[36, 40],  # bug: passed auth_seq_id instead of 1-based [13, 17]
        engine_is_one_based_array_index=True,
    )

    manifest_bad = build_docking_manifest("Uni-Dock", "1.2.0", ["ligA", "ligB"], seed=12011, batch_size=64, omp_num_threads=6)
    v_dock = audit_docking_reproducibility(
        manifest_bad,
        {"ligA": -8.2, "ligB": -7.5},
        {"ligA": -6.9, "ligB": None},
    )

    violations = list(v_idx) + ([v_bf] if v_bf else []) + list(v_res) + list(v_dock)
    all_caught = bool(v_idx) and (v_bf is not None) and bool(v_res) and (len(v_dock) == 3)
    return ProbeResult(
        probe_id="PROBE-L4-METADATA-CONCURRENCY-SYNTHETIC",
        layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
        tool="MetadataAndDockingContract",
        passed=all_caught,
        silent_corruption_detected=all_caught,
        metrics={
            "sample_index_caught": bool(v_idx),
            "bfactor_desync_caught": v_bf is not None,
            "residue_shift_caught": bool(v_res),
            "docking_race_violations": len(v_dock),
        },
        violations=violations,
        notes="Verifies L4 interception of CIF/CSV sample desync, B-factor mismatch, residue-index shift, and docking OMP race.",
    )
