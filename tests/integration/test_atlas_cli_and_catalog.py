"""Offline evidence lineage, archived positives and Atlas CLI exit semantics."""

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

import aidd_integrity as sdk
from aidd_integrity import cli, contracts
from aidd_integrity._atlas_summary import SUMMARY
from aidd_integrity.catalog import CATALOG_PATH, summarize_atlas

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def atlas():
    return sdk.load_atlas_catalog(ROOT)


def _read(path):
    return json.loads((ROOT / path).read_bytes())


def _resolve(data, pointer):
    assert pointer.startswith("/")
    for field in pointer[1:].split("/"):
        key = field.replace("~1", "/").replace("~0", "~")
        data = data[int(key)] if isinstance(data, list) else data[key]
    return data


def test_catalog_schema_legacy_coverage_and_packaged_summary(atlas):
    assert sdk.ATLAS_VERSION == atlas["schema_version"] == "0.2.0"
    assert set(atlas["pathologies"]) == {"P1", "P2", "P3", "P4", "S0"}
    assert len(set(atlas["pathologies"]["P2"]["dimensions"])) == 6
    assert set(atlas["acceleration_regimes"]) == {"Regime_I", "Regime_II", "Regime_III"}
    assert summarize_atlas(atlas) == SUMMARY
    controls = {r["id"] for r in atlas["positive_controls"]}
    assert len(controls) == len(atlas["positive_controls"])
    ledger = set()
    for p in atlas["pathologies"].values():
        assert all(p[k].strip() for k in ("mechanism", "boundary", "prescription"))
        assert set(p["positive_controls"]) <= controls
        assert set(p["contracts"]) <= set(contracts.__all__)
        ledger.update(p["ledger_ids"])
        for row in p["exemplars"]:
            assert row["tool"] and row["finding"] and row["metrics"]
    assert ledger == {row["finding_id"] for row in _read(atlas["legacy_ledger"])["findings"]}


def test_all_sources_are_hash_bound_and_every_pointer_resolves(atlas):
    rows = list(atlas["positive_controls"])
    for p in atlas["pathologies"].values():
        rows.extend(p["exemplars"])
    for r in atlas["acceleration_regimes"].values():
        rows.extend(r["entries"])
    assert {r["source"] for r in rows} == set(atlas["source_sha256"])
    assert {r["wave"] for r in rows} == {f"W{n}" for n in range(1, 12)}
    for path, digest in atlas["source_sha256"].items():
        file = ROOT / path
        assert file.resolve().is_relative_to(ROOT / "evidence") and file.suffix == ".json"
        raw = file.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest
        data = json.loads(raw)
        for row in rows:
            if row["source"] == path:
                for pointer in [row["pointer"], *row.get("related_pointers", [])]:
                    assert _resolve(data, pointer) is not None


def test_regime_i_preserves_original_baselines_and_bounded_modes(atlas):
    entries = atlas["acceleration_regimes"]["Regime_I"]["entries"]
    certificates = {p.stem for p in (ROOT / "evidence/certificates").glob("CERT-*.json")}
    assert {e["id"] for e in entries if e["id"].startswith("CERT-")} == certificates
    assert len(certificates) == 7
    assert len(entries) == len({e["id"] for e in entries})
    for entry in entries:
        raw = _read(entry["source"])
        assert 1 < entry["speedup"] == _resolve(raw, entry["pointer"])
        assert entry["mode"] in {"exact", "bounded"} and entry["parity_bounds"]
        assert all(entry["baseline"][key] for key in (
            "upstream_repo", "version_or_commit", "default_mode", "hardware", "dataset_or_fixture"))
        if entry["id"] in certificates:
            assert entry["id"] == raw["certificate_id"]
            for key in ("mode", "baseline", "parity_bounds", "speedup_iqr", "integrity_pass_rate"):
                assert entry[key] == raw[key]
    assert summarize_atlas(atlas)["regime_I_speedup_range"] == [1.13, 23.62]


def test_conditional_timings_and_non_certifiable_cases(atlas):
    regimes = atlas["acceleration_regimes"]
    conditional = {r["id"]: r for r in regimes["Regime_II"]["entries"]}
    det = conditional["det_select"]
    assert det["metrics"]["returned"] == 60 and det["metrics"]["joint_failures"] == 0
    assert det["metrics"]["dock_flags"] == 4 and det["speedup"] == pytest.approx(1.173, abs=0.0005)
    for name, us in [("cofactor_manifest", 3.81), ("affinity_mask", 6.83)]:
        assert "speedup" not in conditional[name]
        assert round(conditional[name]["metrics"]["median_us"], 2) == us
    assert "screening plus MD only" in conditional["stack_C"]["baseline"]
    multi, clinical = regimes["Regime_III"]["entries"]
    assert multi["metrics"]["fp8_12012_residuals"] == ["1IRA/0", "9GOX/0"]
    assert multi["metrics"]["bf16_12012"]["name"] == "8K4Q"
    assert multi["metrics"]["bf16_12012"]["kept"] == 0
    assert clinical["metrics"]["order_inversions"] == 2 and clinical["metrics"]["missed_losses"] == 1


def test_calibrated_controls_preserve_denominators(atlas):
    controls = {c["id"]: c["metrics"] for c in atlas["positive_controls"]}
    for key, counter, count in [
        ("interchange", "matched", 86), ("aimnet_native", "below_0_01", 40),
        ("vina", "identical_runs", 180), ("gnina", "reproducible", 2560),
        ("redock", "rejected", 42), ("meeko", "restored", 50),
        ("rbfe", "neutralized", 10), ("openfe_tests", "passed", 305),
    ]:
        assert controls[key][counter] == controls[key]["n"] == count
    assert controls["tdc"]["endpoints"] == 8
    assert controls["cycpept_stereo"]["inversions"] == 0
    assert controls["cycpept_stereo"]["center_models"] == 7_034_650
    assert controls["mutant_clashes"]["clashes"] == 0 and controls["mutant_clashes"]["n"] == 120


def test_replay_archived_charge_transitions():
    rows = _read("evidence/codex_w6/w6_aimnet2_charge_and_precision.json")["charge"]["reuse_after_opposite_sign"]
    assert len(rows) == 38
    for row in rows:
        prev, expected = row["previous_q"], row["true_q"]
        report = sdk.audit_mlip_calculator_state(prev, expected, True, False)
        assert report["opposite_sign"] and row["effective_charge"] == prev
        assert report["charge_leakage_risk"] and not report["passed"]
        assert sdk.audit_mlip_calculator_state(prev, expected, True, True)["passed"]


if importlib.util.find_spec("rdkit") is not None:
    def test_replay_all_equivalent_w7_smiles_draws():
        drugs = _read("evidence/codex_w7/w7_chemprop_v2_audit.json")["drugs"]
        n = flips = 0
        for drug in drugs:
            for draw in drug["random5"]:
                report = sdk.audit_smiles_order_chirality([drug["smiles"], draw["smiles"]])
                assert report["equivalent"] and report["cip_preserved"] and draw["CIP_matches"]
                assert len(report["flipped_centers"]) == len(draw["flipped_indices"])
                flips += report["chiral_tag_flip"]
                n += 1
        assert (flips, n) == (132, 250)


def test_replay_archived_contig_selections():
    data = _read("evidence/codex_w8/w8_foundry_rfd3_rf3_audit.json")
    names = data["numbering_summary"]["both_formats_returned"]
    assert len(names) == 10
    for name in names:
        observed = data["numbering"][name]["expected_auth_ids"]
        author = [("A", i) for i in observed["author"]]
        by_label = [("A", i) for i in observed["label"]]
        # The archive gives the physical author IDs returned by each interpretation.
        contig = ("A", author[0][1], author[-1][1])
        report = sdk.audit_cif_vs_pdb_residue_indexing(author, by_label, author, contig)
        assert report["cif_label_as_auth"] == by_label and report["divergent"]


def test_replay_archived_cofactor_controls_and_affinity_heads():
    rows = _read("evidence/codex_w9/w9_metalloprotein_audit.json")["summary"]["contracts"]
    omissions = masked = 0
    for row in rows.values():
        check = sdk.audit_cofactor_and_affinity_mask(row["required"], row["supplied"])
        assert check["phi_chem"] == (not row["omission"])
        if row["required"]:
            assert "COFACTOR_PAIR_MASK_UNVERIFIED" in check["violations"] and not check["passed"]
        chem_only = sdk.audit_cofactor_and_affinity_mask(
            row["required"], row["supplied"], require_pair_mask=False
        )
        assert chem_only["passed"] == (not row["omission"])
        omissions += not chem_only["passed"]
        if "observed_interacting_pairs" in row:
            for count in row["observed_interacting_pairs"]:
                report = sdk.audit_cofactor_and_affinity_mask(row["required"], row["supplied"], count)
                assert report["phi_chem"] and report["phi_meta"] is False
            masked += 1
    assert (len(rows), omissions, masked) == (66, 33, 11)


def test_replay_archived_hmr_temperatures():
    md = _read("evidence/codex_w10/w10_openfe_and_lincs_audit.json")["md"]
    starts = [r for r in md["runs"] if r["start"] == "relaxed"]
    assert len(starts) == 36
    for row in starts:
        factor = row["mass_factor"] if row["mass_factor"] != "pre" else 1
        report = sdk.audit_gromacs_mdp_hmr(f"mass-repartition-factor = {factor}\ngen-vel = yes")
        assert report["thermal_shock_risk"] == (row["Temperature"]["initial"] > 450)


def test_conversion_and_valence_counts_are_traceable_to_the_audited_subsets(atlas):
    rows = atlas["pathologies"]["P2"]["exemplars"]
    cmap = next(row for row in rows if row["tool"].startswith("ParmEd"))
    ff = _read(cmap["source"])
    counts = ff["summary"]["per_amino_acid"].values()
    assert sum(c["wrong"] for c in counts) == cmap["metrics"]["wrong_terms"] == 258
    assert sum(c["n"] for c in counts) == cmap["metrics"]["terms"] == 280
    for system in ff["proteins"]:
        if system["ff"] == "ff19SB" and system["system"] in cmap["metrics"]["systems"]:
            assert system["amber_maps"] > 1
            assert system["comparisons"]["top_openmm"]["engine"]["cmap_maps"] == 1
    sdf = next(row for row in rows if "V2000" in row["tool"])
    measured = _resolve(_read(sdf["source"]), sdf["pointer"])
    assert measured["eligible"] + measured["identity_failed"] + measured["unchanged"] == 3608
    assert measured["before"]["either"] == sdf["metrics"]["outliers_before"] == 882
    assert measured["after"]["either"] == sdf["metrics"]["outliers_after"] == 0


def test_catalog_invalid_or_missing_input_is_never_replaced(tmp_path):
    path = tmp_path / CATALOG_PATH
    with pytest.raises(FileNotFoundError):
        sdk.load_atlas_catalog(tmp_path)
    path.parent.mkdir()
    for data in [{"schema_version": "9.9"}, {"schema_version": "0.2.0", "positive_controls": [{}]}]:
        path.write_text(json.dumps(data))
        with pytest.raises(ValueError):
            sdk.load_atlas_catalog(tmp_path)


def test_catalog_rejects_orphan_controls_and_floating_speedups(tmp_path):
    path = tmp_path / CATALOG_PATH
    path.parent.mkdir()
    data = sdk.load_atlas_catalog(ROOT)
    data["pathologies"]["P1"]["positive_controls"].append("missing")
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="control"):
        sdk.load_atlas_catalog(tmp_path)
    data["pathologies"]["P1"]["positive_controls"].pop()
    del data["acceleration_regimes"]["Regime_I"]["entries"][0]["baseline"]
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="baseline"):
        sdk.load_atlas_catalog(tmp_path)


def _run_json(capsys, *args, code=0):
    assert cli.main([*map(str, args), "--json"]) == code
    output = capsys.readouterr()
    assert not output.err
    return json.loads(output.out)


def test_predict_boundary_json_and_table(capsys):
    args = ["predict-boundary", "--precision", "fp32", "--e0-per-atom", "-1024", "--n-atoms", "4096"]
    result = _run_json(capsys, *args)
    assert result["status"] == "SAFE" and result["N_crit"] == 4096
    assert result["ULP_kcal_mol"] == 0.5
    assert cli.main([*args, "--eps-kcal", "0.5"]) == 1
    output = capsys.readouterr().out
    assert all(k in output for k in ("N_crit", "ULP_kcal_mol", "BREACH", "FP64-E0"))


def test_ev_readout_uses_the_native_binade(capsys):
    result = _run_json(capsys, "predict-boundary", "--precision", "FP32", "--unit", "eV",
                       "--e0-per-atom", "-750", "--n-atoms", 960, code=1)
    assert result["N_crit"] == 242
    assert result["ULP_kcal_mol"] == pytest.approx(0.0625 * 23.06054783)
    assert result["total_energy_kcal_mol"] == pytest.approx(960 * 750 * 23.06054783)


def test_mdp_cli_reports_two_hazards_and_control(tmp_path, capsys):
    path = tmp_path / "run.mdp"
    path.write_text("gen-vel=yes\nmass-repartition-factor = 3\n-tunepme\n")
    assert len(_run_json(capsys, "audit-mdp", path, code=1)["violations"]) == 2
    path.write_text("gen-vel=yes\nmass-repartition-factor = 1\n-notunepme\n")
    assert _run_json(capsys, "audit-mdp", path)["passed"]


def test_mdp_can_bind_actual_mdrun_flags_without_editing_the_file(tmp_path, capsys):
    path = tmp_path / "pme.mdp"
    path.write_text("coulombtype = PME\n")
    assert _run_json(capsys, "audit-mdp", path, code=1)["tunepme"] is None
    assert _run_json(capsys, "audit-mdp", path, "--notunepme")["passed"]
    assert _run_json(capsys, "audit-mdp", path, "--tunepme", code=1)["tunepme"] is True
    assert path.read_text() == "coulombtype = PME\n"


def test_top_cli_inspects_topology_and_detects_missing_types(tmp_path, capsys):
    path = tmp_path / "run.top"
    path.write_text("[ atoms ]\n1 C 1 ALA C 1\n")
    assert _run_json(capsys, "audit-top", path)["n_cmap_terms"] == 0
    path.write_text("[ cmap ]\n1 2 3 4 5 1\n")
    assert _run_json(capsys, "audit-top", path, code=1)["unresolved_terms"] == 1


def test_sdf_cli_preserves_non_utf8_bytes_and_source(tmp_path, capsys):
    source, out = tmp_path / "input.sdf", tmp_path / "fixed.sdf"
    atom = b"    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0"
    raw = b"name\r\nprogram\r\n\r\n  1  0  0  0  0  0  0  0  0  0999 V2000\r\n" + atom
    raw += b"\r\nM  END\r\n>  <tag>\r\ncaf\xe9\r\n\r\n$$$$"
    source.write_bytes(raw)
    # Blind --fix-out without --template-smiles or --allow-unchecked-strip is refused.
    with pytest.raises(SystemExit) as exc:
        cli.main(["audit-sdf", str(source), "--fix-out", str(out)])
    assert exc.value.code == 2 and not out.exists()
    capsys.readouterr()

    result = _run_json(capsys, "audit-sdf", source, "--fix-out", out, "--allow-unchecked-strip", code=1)
    assert result["n_overrides"] == 1 and source.read_bytes() == raw
    assert out.read_bytes() == raw.replace(b"  4  0", b"  0  0")
    assert _run_json(capsys, "audit-sdf", out)["passed"]
    with pytest.raises(SystemExit) as exc:
        cli.main(["audit-sdf", str(source), "--fix-out", str(source), "--allow-unchecked-strip"])
    assert exc.value.code == 2 and source.read_bytes() == raw


def test_summary_reads_explicit_catalog_and_matches_wheel(tmp_path, capsys, atlas):
    assert _run_json(capsys, "atlas-summary", "--root", ROOT) == SUMMARY
    data = json.loads(json.dumps(atlas))
    data["pathologies"]["P1"]["name"] = "Fixture heading"
    path = tmp_path / CATALOG_PATH
    path.parent.mkdir()
    path.write_text(json.dumps(data))
    assert cli.main(["atlas-summary", "--root", str(tmp_path)]) == 0
    text = capsys.readouterr().out
    assert "Fixture heading" in text and "Regime_III" in text and "23.62x" in text


def test_invalid_input_cli_exits_two_without_traceback(tmp_path, capsys):
    malformed = tmp_path / "bad.sdf"
    malformed.write_text("invalid")
    for args in [["audit-mdp", str(tmp_path / "absent")], ["audit-sdf", str(malformed)],
                 ["atlas-summary", "--root", str(tmp_path)],
                 ["predict-boundary", "--precision", "fp16", "--n-atoms", "0", "--e0-per-atom", "3"]]:
        with pytest.raises(SystemExit) as exc:
            cli.main(args)
        assert exc.value.code == 2
        error = capsys.readouterr().err
        assert "error:" in error and "Traceback" not in error
