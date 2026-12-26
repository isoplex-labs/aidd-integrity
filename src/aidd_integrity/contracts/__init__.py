"""Runtime integrity contracts for all five AIDD toolchain layers."""

from .docking_manifest import DockingManifest, audit_docking_reproducibility, build_docking_manifest, derive_per_input_seed
from .md_audit_contract import (
    MDAuditResult,
    audit_pocket_occupancy_periodic,
    check_pme_grid_homogeneity,
    check_t0_core_gate,
)
from .metadata_guard import (
    audit_bfactor_coordinate_alignment,
    audit_ipsae_token_mask_alignment,
    audit_ligandmpnn_nonzero_ligand,
    audit_mmcif_nonpolymer_label_seq_id,
    audit_multichain_binder_assignment,
    audit_residue_index_mapping,
    audit_sample_index_alignment,
)
from .precision_breaker import (
    PrecisionPolicy, PrecisionRegime, audit_float_ulp_budget, audit_nve_energy_drift,
    fp64_e0_energy_combine, validate_precision_regime,
)
from .tail_fallback import ContactRetentionProbe, DualStagePoseLock, TopMarginGuard
from .scatter_guard import guarded_single_graph_scatter_sum, verify_scatter_sum_equivalence
from .stereo_verifier import (
    SignedVolumeResult,
    audit_amide_planarity,
    audit_atropisomer_dihedral,
    audit_charge_spin_parity,
    audit_d_amino_acid_ramachandran,
    audit_meeko_dummy_atoms,
    audit_pH74_charge_consistency,
    audit_ring_closure,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
)

__all__ = [
    "ContactRetentionProbe",
    "DockingManifest",
    "DualStagePoseLock",
    "MDAuditResult",
    "PrecisionPolicy",
    "PrecisionRegime",
    "SignedVolumeResult",
    "TopMarginGuard",
    "audit_amide_planarity",
    "audit_atropisomer_dihedral",
    "audit_bfactor_coordinate_alignment",
    "audit_charge_spin_parity",
    "audit_d_amino_acid_ramachandran",
    "audit_docking_reproducibility",
    "audit_float_ulp_budget",
    "audit_ipsae_token_mask_alignment",
    "audit_ligandmpnn_nonzero_ligand",
    "audit_meeko_dummy_atoms",
    "audit_mmcif_nonpolymer_label_seq_id",
    "audit_multichain_binder_assignment",
    "audit_nve_energy_drift",
    "audit_pH74_charge_consistency",
    "audit_pocket_occupancy_periodic",
    "audit_residue_index_mapping",
    "audit_ring_closure",
    "audit_sample_index_alignment",
    "build_docking_manifest",
    "check_pme_grid_homogeneity",
    "check_t0_core_gate",
    "compare_chiral_volumes",
    "compute_tetrahedral_signed_volume",
    "derive_per_input_seed",
    "fp64_e0_energy_combine",
    "guarded_single_graph_scatter_sum",
    "validate_precision_regime",
    "verify_scatter_sum_equivalence",
]
