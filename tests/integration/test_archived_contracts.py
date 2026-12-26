"""Replay metadata and precision contracts against the public archived controls."""

import json
from pathlib import Path

import pytest

from aidd_integrity.contracts import (
    audit_float_ulp_budget,
    audit_ipsae_token_mask_alignment,
    audit_ligandmpnn_nonzero_ligand,
    audit_mmcif_nonpolymer_label_seq_id,
    audit_multichain_binder_assignment,
    fp64_e0_energy_combine,
)

EVIDENCE = Path(__file__).resolve().parents[2] / "evidence"


def test_stored_ulp_evidence_and_atomic_reference_keys():
    probes = EVIDENCE / "tier2_probes"
    rows = json.loads((probes / "wave3_mace_off23_fp32_mantissa_exhaustion.json").read_bytes())
    for r in rows:
        alert = audit_float_ulp_budget(r["e64_eV"], "float32")
        assert alert.details["ulp_eV"] == abs(r["fp32_1ulp_eV"])
        assert alert.details["ulp_kcal_mol"] == pytest.approx(abs(r["fp32_1ulp_kcal_mol"]), abs=5e-5)
        assert audit_float_ulp_budget(r["e64_eV"], "float64") is None
    table = json.loads((probes / "wave3_mace_off23_e0_bf16.json").read_bytes())["e0_table_eV"]
    assert fp64_e0_energy_combine([8, 1, 1], table, [0, 0, 0]) == pytest.approx(table["8"] + 2 * table["1"])


def test_public_parser_and_token_controls_when_present():
    path = EVIDENCE / "codex_w2/w2_pipeline_seams.json"
    if not path.exists():
        pytest.skip("Optional public parser controls absent")
    report = json.loads(path.read_bytes())
    variants = report["LigandMPNN"]["controls"]
    n = variants["native_A"]["JZ4_heavy_retained"]
    for r in variants.values():
        assert bool(audit_ligandmpnn_nonzero_ligand(n, r["JZ4_heavy_retained"])) == bool(r["JZ4_loss_fraction"])
    binder = report["BindCraft"]
    targets, correct = binder["intended_interface"].split("_")
    assert audit_multichain_binder_assignment(targets, correct, binder["intended_interface"]) is None
    for chain, call in binder["calls_by_binder_arg"].items():
        assert audit_multichain_binder_assignment(targets, chain, call["interface"])
    cif = report["Protenix"]["examples"]["mixed"]["file"]
    rows = [dict(r, entity_type=cif["entities"][r["entity"]]) for r in cif["atoms"]]
    issue, = audit_mmcif_nonpolymer_label_seq_id(rows)
    assert issue.details["row_indices"] == [i for i, r in enumerate(rows) if r["numeric_without_poly_parent"]]
    pae = report["ipSAE"]
    mask = pae["expanded_token_count"]
    assert audit_ipsae_token_mask_alignment(pae["tests"]["native_AF3"]["array_tokens"], mask) is None
    assert audit_ipsae_token_mask_alignment(pae["tests"]["compressed_NPZ"]["array_tokens"], mask)
