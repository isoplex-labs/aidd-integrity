"""L4 Pipeline Metadata, Sample-Index & Residue-Numbering Alignment Contracts.

Intercepts silent pipeline desynchronizations discovered in BoltzGen and structure-design tools:
  1. Refold CIF sample index != analysis CSV selected sample index (105/800 mismatch archetype).
  2. CIF B-factor column populated from sample[0] while coordinates come from best_idx (638/800 archetype).
  3. Binding-site constraints supplied in PDB auth_seq_id / UniProt numbering when engine expects
     1-based chain array indexing (1-24 residue silent epitope shift archetype).
"""

from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


def audit_mmcif_nonpolymer_label_seq_id(
    records: Sequence[Mapping[str, object]],
) -> list[ContractViolation]:
    """Check atom_site rows joined to entity.type. HETATM alone is ambiguous."""
    bad = []
    for i, row in enumerate(records):
        if "is_polymer" in row:
            if not isinstance(row["is_polymer"], bool):
                raise ValueError("is_polymer must be boolean")
            nonpolymer = not row["is_polymer"]
        else:
            kind = str(row["entity_type"]).strip().lower().replace("-", "")
            if kind not in {"polymer", "nonpolymer", "water", "branched"}:
                raise ValueError(f"Unknown entity_type at row {i}")
            nonpolymer = kind != "polymer"
        if nonpolymer and row["label_seq_id"] not in (None, ".", "?"):
            bad.append(i)
    if not bad:
        return []
    return [ContractViolation(
        "L4_MMCIF_ENTITY", IntegrityLayer.L4_PIPELINE_CONCURRENCY, Severity.HIGH,
        "NONPOLYMER_LABEL_SEQ_ID", "A non-polymer has a polymer sequence index.",
        {"row_indices": bad, "n_mismatched": len(bad), "n_rows": len(records)},
    )]


def audit_ipsae_token_mask_alignment(
    n_pae_tokens: int, mask_length: int
) -> ContractViolation | None:
    """Check token counts after expanding modified residues, before masking PAE."""
    if n_pae_tokens <= 0 or mask_length < 0:
        raise ValueError("Expected a positive PAE dimension and nonnegative mask length")
    if n_pae_tokens == mask_length:
        return None
    return ContractViolation(
        "L4_PAE_TOKEN_MASK", IntegrityLayer.L4_PIPELINE_CONCURRENCY, Severity.CRITICAL,
        "IPSAE_TOKEN_MASK_MISMATCH", "PAE token count and chain mask length disagree.",
        {"n_pae_tokens": int(n_pae_tokens), "mask_length": int(mask_length)},
    )


def audit_ligandmpnn_nonzero_ligand(
    n_expected_heavy: int, n_parsed_heavy: int
) -> ContractViolation | None:
    """Reject silent loss or duplication of expected ligand heavy atoms."""
    if min(n_expected_heavy, n_parsed_heavy) < 0:
        raise ValueError("Heavy atom counts must be nonnegative")
    if n_expected_heavy == n_parsed_heavy:
        return None
    return ContractViolation(
        "L4_LIGAND_PRESERVATION", IntegrityLayer.L4_PIPELINE_CONCURRENCY, Severity.CRITICAL,
        "LIGANDMPNN_LIGAND_ERASED" if not n_parsed_heavy else "LIGAND_HEAVY_COUNT_MISMATCH",
        "Parsed ligand heavy-atom count differs from the input manifest.",
        {"n_expected_heavy": int(n_expected_heavy), "n_parsed_heavy": int(n_parsed_heavy)},
    )


def audit_multichain_binder_assignment(
    target_chains: Sequence[str], binder_chain: str, interface_spec: str,
) -> ContractViolation | None:
    """Require a disjoint binder and complete target group, e.g. AB_C or A,B_C."""
    if isinstance(target_chains, str) and "," in target_chains:
        target_chains = [chain.strip() for chain in target_chains.split(",")]
    targets = tuple(target_chains)
    if not targets or not all(targets) or len(set(targets)) != len(targets) or not binder_chain:
        raise ValueError("Provide distinct nonempty target IDs and a binder ID")
    left, _, right = interface_spec.partition("_")
    if "," in left or any(len(t) > 1 for t in targets):
        specified = [t.strip() for t in left.split(",")]
    else:
        specified = list(left)
    if binder_chain not in targets and right == binder_chain and sorted(specified) == sorted(targets):
        return None
    return ContractViolation(
        "L4_BINDER_INTERFACE", IntegrityLayer.L4_PIPELINE_CONCURRENCY, Severity.CRITICAL,
        "BINDER_CHAIN_MISASSIGNMENT", "Binder and target groups do not define the requested interface.",
        {"target_chains": list(targets), "binder_chain": binder_chain, "interface_spec": interface_spec},
    )


def audit_sample_index_alignment(
    records: Sequence[tuple[str, int, int]],
) -> list[ContractViolation]:
    """Verify every design ID's exported structure sample index matches its scored CSV index.

    Each record is ``(design_id, cif_sample_idx, csv_sample_idx)``.
    """
    mismatches = [(did, c_idx, s_idx) for did, c_idx, s_idx in records if c_idx != s_idx]
    if not mismatches:
        return []
    return [
        ContractViolation(
            contract="L4_SAMPLE_INDEX_ALIGNMENT",
            layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
            severity=Severity.CRITICAL,
            code="CIF_CSV_SAMPLE_INDEX_MISMATCH",
            message=(
                f"{len(mismatches)}/{len(records)} exported structures come from a different "
                f"sample index than their reported analysis CSV row"
            ),
            details={
                "n_total": len(records),
                "n_mismatched": len(mismatches),
                "mismatch_rate": len(mismatches) / max(len(records), 1),
                "examples": mismatches[:10],
            },
        )
    ]


def audit_bfactor_coordinate_alignment(
    design_id: str,
    cif_bfactors: Sequence[float],
    expected_plddt: Sequence[float],
    *,
    atol: float = 1e-3,
) -> ContractViolation | None:
    """Verify CIF B-factor column matches the per-atom/per-residue pLDDT of the same sample."""
    bf = np.asarray(cif_bfactors, dtype=np.float64)
    pl = np.asarray(expected_plddt, dtype=np.float64)
    if not np.isfinite(bf).all() or not np.isfinite(pl).all() or not bf.size or not pl.size:
        return ContractViolation(
            "L4_BFACTOR_ALIGNMENT", IntegrityLayer.L4_PIPELINE_CONCURRENCY, Severity.CRITICAL,
            "BFACTOR_INVALID_VALUES", "Missing or non-finite confidence values.",
            {"design_id": design_id},
        )
    if bf.shape != pl.shape:
        return ContractViolation(
            contract="L4_BFACTOR_ALIGNMENT",
            layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
            severity=Severity.CRITICAL,
            code="BFACTOR_LENGTH_MISMATCH",
            message=f"{design_id}: CIF B-factor shape {bf.shape} != expected pLDDT shape {pl.shape}",
            details={"design_id": design_id, "bf_shape": list(bf.shape), "plddt_shape": list(pl.shape)},
        )
    max_diff = float(np.max(np.abs(bf - pl)))
    if max_diff > atol:
        return ContractViolation(
            contract="L4_BFACTOR_ALIGNMENT",
            layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
            severity=Severity.HIGH,
            code="BFACTOR_SAMPLE_DESYNC",
            message=f"{design_id}: CIF B-factor diverges from selected sample pLDDT (max_abs={max_diff:.5f} > {atol})",
            details={"design_id": design_id, "max_abs_diff": max_diff, "atol": atol},
        )
    return None


def audit_residue_index_mapping(
    requested_auth_ids: Sequence[int],
    chain_auth_seq_ids: Sequence[int],
    engine_supplied_indices: Sequence[int],
    *,
    engine_is_one_based_array_index: bool = True,
) -> list[ContractViolation]:
    """Verify binding-site indices match the engine's exact indexing convention.

    If the engine indexes residues by 1-based chain array position rather than PDB ``auth_seq_id``,
    computes the bijective expected array indices and flags any offset mismatch.
    """
    auth_to_1based = {auth_id: idx + 1 for idx, auth_id in enumerate(chain_auth_seq_ids)}
    violations: list[ContractViolation] = []
    missing = [a for a in requested_auth_ids if a not in auth_to_1based]
    if missing:
        violations.append(
            ContractViolation(
                contract="L4_RESIDUE_INDEX_MAPPING",
                layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
                severity=Severity.CRITICAL,
                code="MISSING_AUTH_SEQ_IDS",
                message=f"Requested PDB auth_seq_id(s) absent from structure chain: {missing}",
                details={"missing_auth_ids": missing},
            )
        )
        return violations

    expected = [auth_to_1based[a] for a in requested_auth_ids] if engine_is_one_based_array_index else list(requested_auth_ids)
    supplied = list(engine_supplied_indices)
    if supplied != expected:
        offsets = [s - e for s, e in zip(supplied, expected)] if len(supplied) == len(expected) else []
        violations.append(
            ContractViolation(
                contract="L4_RESIDUE_INDEX_MAPPING",
                layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
                severity=Severity.CRITICAL,
                code="RESIDUE_INDEX_CONVENTION_SHIFT",
                message=(
                    f"Supplied engine binding indices {supplied[:8]} do not match expected "
                    f"{'1-based array' if engine_is_one_based_array_index else 'auth_seq_id'} "
                    f"indices {expected[:8]} (offsets={offsets[:8]})"
                ),
                details={
                    "requested_auth_ids": list(requested_auth_ids),
                    "expected_engine_indices": expected,
                    "supplied_engine_indices": supplied,
                    "offsets": offsets,
                },
            )
        )
    return violations
