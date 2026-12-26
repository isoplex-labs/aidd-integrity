"""Unified computational integrity and system efficiency framework for AIDD toolchains."""

from .catalog import ATLAS_VERSION, load_atlas_catalog
from .contracts import (
    audit_cif_vs_pdb_residue_indexing,
    audit_cofactor_and_affinity_mask,
    audit_covalent_cif_export,
    audit_gromacs_mdp_hmr,
    audit_gromacs_topology_cmap,
    audit_mlip_calculator_state,
    audit_parmchk2_cli_flags,
    audit_qm_stream_policy,
    audit_sdf_v2000_valence_hygiene,
    audit_smiles_order_chirality,
    audit_stage1_stage2_consistency,
    predict_ncrit_boundary,
    sanitize_v2000_valence,
)
from .schema import (
    BaselineBinding,
    ContractViolation,
    EquivalenceCertificate,
    EvidenceTier,
    IntegrityFinding,
    IntegrityLayer,
    ProbeResult,
    Severity,
)

__all__ = [
    "ATLAS_VERSION",
    "BaselineBinding",
    "ContractViolation",
    "EquivalenceCertificate",
    "EvidenceTier",
    "IntegrityFinding",
    "IntegrityLayer",
    "ProbeResult",
    "Severity",
    "audit_cif_vs_pdb_residue_indexing",
    "audit_cofactor_and_affinity_mask",
    "audit_covalent_cif_export",
    "audit_gromacs_mdp_hmr",
    "audit_gromacs_topology_cmap",
    "audit_mlip_calculator_state",
    "audit_parmchk2_cli_flags",
    "audit_qm_stream_policy",
    "audit_sdf_v2000_valence_hygiene",
    "audit_smiles_order_chirality",
    "audit_stage1_stage2_consistency",
    "load_atlas_catalog",
    "predict_ncrit_boundary",
    "sanitize_v2000_valence",
]
__version__ = "0.1.0"
