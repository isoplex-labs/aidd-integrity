"""Verify reproducibility, numeric lineage and independent endpoints in the public replay."""

import csv
import json
import math
from pathlib import Path

import pytest

from aidd_integrity import campaign
from aidd_integrity.accel import compute_file_sha256

ROOT = Path(__file__).resolve().parents[2]


def resolve(data, keys):
    if not keys:
        return [data]
    k, *tail = keys
    if k == "*":
        return [v for row in data if k_present(row, tail) for v in resolve(row, tail)]
    return resolve(data[int(k)] if isinstance(data, list) else data[k], tail)


def k_present(row, keys):
    # Unparseable outputs from other engines do not carry identity fields.
    return not keys or keys[0] in row


def test_complete_lineage_and_exact_replay():
    result = campaign.build_campaign(ROOT)
    assert campaign.run_campaign(ROOT, check=True) == 0
    sources = {}
    for name, digest in result["source_sha256"].items():
        path = ROOT / name
        assert path.is_relative_to(ROOT / "evidence")
        assert compute_file_sha256(path) == digest
        with path.open(encoding="utf-8") as fh:
            sources[name] = list(csv.DictReader(fh)) if name.endswith(".csv") else json.load(fh)

    def visit(node):
        if not isinstance(node, dict):
            assert isinstance(node, str), f"Unlinked number or null: {node}"
        elif "value" in node:
            assert node["sources"] and node["method"]
            assert node["value"] is None or math.isfinite(node["value"])
            for reference in node["sources"]:
                name, pointer = reference.split("#/")
                values = resolve(sources[name], pointer.split("/"))
                assert len(values) > 0
                if node["method"] == "observed":
                    assert len(values) == 1 and float(values[0]) == node["value"]
        else:
            for child in node.values():
                visit(child)
    visit(result)


def test_costs_do_not_borrow_other_fixtures_and_reference_work_is_normalized():
    stacks = campaign.build_campaign(ROOT)["stacks"]
    for s in stacks.values():
        st = s["stages"]
        for k in ("seconds", "Wh"):
            assert s["resources"]["total_" + k]["value"] is None
            assert st["stereo"][k]["value"] is None and st["rescoring"][k]["value"] is None
            assert s["resources"]["screening_plus_md_" + k]["value"] == pytest.approx(
                st["screening"][k]["value"] + st["md"][k]["value"])
        assert st["md"]["n_replicas"]["value"] == 4
        assert st["screening"]["n_ligands"]["value"] == 256
    with (ROOT / campaign.SUMMARY).open() as fh:
        single, = [r for r in csv.DictReader(fh) if r["series"] == "md_fixed" and r["variant"] == "gromacs_w1"]
    assert stacks["B"]["stages"]["md"]["Wh"]["value"] == 4 * float(single["wh"])


def test_replay_separates_stereo_repair_from_geometry_failures():
    stacks = campaign.build_campaign(ROOT)["stacks"]
    a, b, c = [s["stages"]["stereo"] for s in stacks.values()]
    audit = c["audit"]
    assert audit["n_fallback_triggered"]["value"] == a["n_predictions"]["value"] - a["n_stereo_pass"]["value"]
    assert audit["tail_error_rate"]["value"] == 0
    assert c["n_stereo_pass"]["value"] == b["n_stereo_pass"]["value"] == 18
    assert c["n_joint_pass"]["value"] == 11
    assert c["n_broken_bond_alerts"]["value"] == 2
    assert stacks["A"]["stages"]["rescoring"]["binding_delta_vs_fp64_kcal_mol"]["value"] == 10.23612


def test_pairing_uses_sample_identity_and_rejects_duplicate_or_missing_predictions():
    data = json.loads((ROOT / campaign.COFOLD).read_text())
    original = campaign._stereo(data)
    data["records"].reverse()
    assert original == campaign._stereo(data)
    data["records"][-1]["cif_basename"] = "not-paired.cif"
    with pytest.raises(ValueError, match="Unpaired"):
        campaign._stereo(data)
    data["records"].append(data["records"][-1])
    with pytest.raises(ValueError, match="duplicate"):
        campaign._stereo(data)
