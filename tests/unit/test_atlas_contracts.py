"""Offline Atlas guards and paired counterexamples, without model inference."""

import importlib.util
import math
import sys

import numpy as np
import pytest

import aidd_integrity as sdk
from aidd_integrity import contracts


@pytest.mark.parametrize("precision,bits", [("fp64", 52), ("FP32", 23), ("bf16", 7), ("fp16", 10)])
def test_analytical_limit_is_inclusive(precision, bits):
    ncrit = 1 << (bits - 2)
    safe = sdk.predict_ncrit_boundary(precision, -2.0, ncrit, inner_precision="fp32")
    assert safe["mantissa_bits"] == bits
    assert safe["N_crit"] == ncrit
    assert safe["n_crit_conservative"] == ncrit
    assert safe["n_crit"] == 2 * ncrit
    assert safe["total_energy_kcal_mol"] == 2 * ncrit
    assert safe["ULP_kcal_mol"] == 0.5
    assert safe["regime"] == "SAFE" and safe["passed"]
    over = sdk.predict_ncrit_boundary(precision, 2.0, ncrit + 1, inner_precision="fp32")
    assert over["status"] == "BREACH" and "FP64-E0" in over["prescription"]
    assert over["violations"] == ["N_CRIT_EXCEEDED"]


def test_boundary_scales_with_both_budget_parameters_and_floors():
    result = sdk.predict_ncrit_boundary("bf16", -3.0, 10, eps_kcal_mol=1.25, safety_factor=0.25)
    assert result["N_crit"] == 13
    assert result["ULP_kcal_mol"] == 0.125


@pytest.mark.parametrize("fmt,dtype", [("fp16", np.float16), ("fp32", np.float32), ("fp64", np.float64)])
def test_ulp_matches_stored_rounding_at_binade_carry_and_subnormal(fmt, dtype):
    for x in [1.0 - np.finfo(dtype).eps / 4, np.finfo(dtype).tiny / 2, 751.25]:
        result = sdk.predict_ncrit_boundary(fmt, float(x), 1)
        assert result["ULP_kcal_mol"] == float(np.spacing(dtype(x)))


def test_bfloat16_rounding_and_minimum_step():
    assert sdk.predict_ncrit_boundary("bf16", 255.5, 1)["ULP_kcal_mol"] == 2
    assert sdk.predict_ncrit_boundary("bf16", 2.0**-140, 1)["ULP_kcal_mol"] == 2.0**-133


def test_storage_overflow_is_a_breach_even_with_large_budget():
    result = sdk.predict_ncrit_boundary("fp16", 65520.0, 1, eps_kcal_mol=1e5)
    assert result["ULP_kcal_mol"] is None
    assert result["violations"] == ["INNER_PRECISION_BELOW_FP32", "ENERGY_OVERFLOW"]
    readout_only = sdk.predict_ncrit_boundary("fp16", 65520.0, 1, eps_kcal_mol=1e5, inner_precision="fp32")
    assert readout_only["violations"] == ["ENERGY_OVERFLOW"]


@pytest.mark.parametrize("args", [
    ("fp8", 1, 1), ("fp32", 0, 1), ("fp32", math.inf, 1), ("fp32", 1, 0),
    ("fp32", 1, 2.5), ("fp32", 1, 1, math.nan), ("fp32", 1, 1, 1, 1.2),
])
def test_undefined_boundaries_raise(args):
    with pytest.raises(ValueError):
        sdk.predict_ncrit_boundary(*args)


def test_unreset_calculator_crosses_charge_states():
    result = sdk.audit_mlip_calculator_state(-1, 1, True, False)
    assert result["opposite_sign"] and result["charge_leakage_risk"]
    assert not result["passed"]
    assert not sdk.audit_mlip_calculator_state(1, 0, True, False)["passed"]


def test_calculator_reset_first_use_and_same_charge_controls():
    assert sdk.audit_mlip_calculator_state(None, 0, False, False)["passed"]
    assert sdk.audit_mlip_calculator_state(None, 1, False, True)["passed"]
    first_use_unreset = sdk.audit_mlip_calculator_state(None, 1, False, False)
    assert not first_use_unreset["passed"] and "UNRESET_FIRST_USE_CHARGE" in first_use_unreset["violations"]
    for previous, reused, reset in [(1, True, False), (-1, True, True), (-1, False, False)]:
        assert sdk.audit_mlip_calculator_state(previous, 1, reused, reset)["passed"]


def test_gradient_transition_and_nonblocking_scf_are_separate_hazards():
    grad = sdk.audit_qm_stream_policy("default", "non-blocking")
    assert grad["stream_transition"] and grad["violations"] == ["NONBLOCKING_GRADIENT"]
    both = sdk.audit_qm_stream_policy("non_blocking", "nonblocking")
    assert "NONBLOCKING_SCF" in both["violations"]
    assert not both["passed"]


def test_qm_default_control_and_diagnostic_blocking():
    assert sdk.audit_qm_stream_policy("default", "default")["production_safe"]
    blocked = sdk.audit_qm_stream_policy("default", "nonblocking", True)
    assert blocked["status"] == "DIAGNOSTIC_ONLY"
    assert not blocked["passed"] and not blocked["production_safe"]
    assert blocked["violations"] == ["DIAGNOSTIC_BLOCKING_ONLY"]
    assert blocked["masked_hazards"] == ["NONBLOCKING_GRADIENT"]
    with pytest.raises(ValueError, match="stream"):
        sdk.audit_qm_stream_policy("default", "unknown")


def test_missing_rdkit_has_actionable_failure_and_no_false_pass(monkeypatch):
    monkeypatch.setitem(sys.modules, "rdkit", None)
    result = sdk.audit_smiles_order_chirality(["CCO", "OCC"])
    assert result["status"] == "ERROR" and not result["passed"]
    assert "RDKit" in result["error"] and "[chem]" in result["prescription"]
    stage = sdk.audit_stage1_stage2_consistency({"x": "CCO"}, {"x": "OCC"}, 0)
    assert "RDKIT_UNAVAILABLE" in stage["violations"]
    assert stage["unverified_keys"] == ["x"]
    assert sdk.audit_stage1_stage2_consistency({"x": "CCO"}, {"x": "CCO"}, 0)["passed"]


def test_order_audit_requires_comparisons():
    with pytest.raises(ValueError, match="at least two"):
        sdk.audit_smiles_order_chirality(["CC"])


if importlib.util.find_spec("rdkit") is not None:
    def test_order_flip_maps_multiple_centers_and_distinguishes_cip():
        result = sdk.audit_smiles_order_chirality(["C[C@H](Cl)[C@H](O)F", "F[C@@H](O)[C@@H](Cl)C"])
        assert result["equivalent"] and result["cip_preserved"]
        assert len(result["flipped_centers"]) == 2
        assert result["violations"] == ["ORDER_DEPENDENT_CHIRAL_TAG"]

    def test_true_inversion_is_not_a_local_order_flip():
        result = sdk.audit_smiles_order_chirality(["C[C@H](O)F", "C[C@@H](O)F"])
        assert not result["equivalent"] and not result["cip_preserved"]
        assert not result["chiral_tag_flip"] and "CIP_MISMATCH" in result["violations"]

    def test_same_tag_achiral_and_invalid_smiles():
        assert sdk.audit_smiles_order_chirality(["C[C@H](O)F", "F[C@H](C)O"])["passed"]
        assert sdk.audit_smiles_order_chirality(["CCO", "OCC"])["passed"]
        with pytest.raises(ValueError, match="entry 2"):
            sdk.audit_smiles_order_chirality(["CC", "C1"])

    def test_stage_smiles_canonicalization_preserves_identity_and_detects_inversion():
        a = {"lig": "C[C@H](O)F"}
        assert sdk.audit_stage1_stage2_consistency(a, {"lig": "O[C@@H](C)F"}, 0.5)["passed"]
        changed = sdk.audit_stage1_stage2_consistency(a, {"lig": "C[C@@H](O)F"}, 0.5)
        assert changed["changed_keys"] == ["lig"]


def _mol(valence, newline="\n"):
    atom = "    0.0000    1.0000   -0.0000 C   0  3  2  0  0" + f"{valence:3}" + "  0  0  0  7  0  0"
    # A property line that looks exactly like a second atom must never be edited.
    return newline.join(["", "program", "comment", "  1  0  0  0  0  0  0  0  0  0999 V2000",
                         atom, "M  CHG  1   1   1", "M  END", ">  <raw>", atom, "", "$$$$", ""])


def test_multi_record_valence_offsets_and_lossless_idempotent_fix():
    source = _mol(4, "\r\n") + _mol(0) + _mol(15).rstrip("\n")
    report = sdk.audit_sdf_v2000_valence_hygiene(source)
    assert report["n_records"] == 3 and report["n_overrides"] == 1 and report["n_zero_valence"] == 1
    assert [(r["record"], r["atom"], r["valence"]) for r in report["overrides"]] == [(1, 1, 4)]
    assert [(r["record"], r["atom"], r["valence"]) for r in report["zero_valence_atoms"]] == [(3, 1, 15)]
    lines = source.splitlines(keepends=True)
    # Default sanitization clears vvv=4 (line 5) while preserving valid zero-valence vvv=15 (line 27).
    lines[4] = lines[4][:48] + "  0" + lines[4][51:]
    fixed = sdk.sanitize_v2000_valence(source)
    assert fixed == "".join(lines)
    assert sdk.sanitize_v2000_valence(fixed) == fixed
    assert sdk.audit_sdf_v2000_valence_hygiene(fixed)["passed"]
    # Explicit opt-in clears vvv=15 as well.
    lines[26] = lines[26][:48] + "  0" + lines[26][51:]
    assert sdk.sanitize_v2000_valence(source, clear_zero_valence=True) == "".join(lines)


def test_unset_valence_and_final_record_without_separator():
    source = _mol(0).split("$$$$")[0].replace("  0  0  0  7", "     0  0  7")
    assert sdk.sanitize_v2000_valence(source) == source


@pytest.mark.parametrize("bad", ["", _mol(4).replace("V2000", "V3000"), _mol(4).replace("  1  0", " 99  0", 1),
                                 _mol(4).replace("  4  0", "  x  0")])
def test_malformed_sdf_never_returns_sanitized_text(bad):
    with pytest.raises(ValueError):
        sdk.sanitize_v2000_valence(bad)


def test_identical_numbers_can_select_different_physical_residues():
    auth = [("A", i) for i in range(2, 6)]
    labels = [("A", i) for i in range(1, 5)]
    result = sdk.audit_cif_vs_pdb_residue_indexing(auth, auth, labels, ("A", 2, 3))
    assert result["divergent"] and result["cif_label_as_auth"] == auth[1:3]
    assert result["mapped_label_ids"] == labels[:2]


def test_auth_label_identity_and_unrelated_numbering_control():
    auth = [("X", 5), ("A", 1), ("A", 2)]
    labels = [("B", 9), ("A", 1), ("A", 2)]
    assert sdk.audit_cif_vs_pdb_residue_indexing(auth[1:], auth, labels, ("A", 1, 2))["passed"]


def test_residue_permutation_inside_the_same_numeric_interval():
    auth = [("A", 1), ("A", 2)]
    assert sdk.audit_cif_vs_pdb_residue_indexing(auth, auth, auth[::-1], ("A", 1, 2))["divergent"]


def test_empty_selections_gaps_and_unaligned_cif_are_not_safe():
    residues = [("A", 1), ("A", 3)]
    for contig in (("A", 1, 3), ("B", 1, 1)):
        assert not sdk.audit_cif_vs_pdb_residue_indexing(residues, residues, residues, contig)["passed"]
    with pytest.raises(ValueError, match="aligned"):
        sdk.audit_cif_vs_pdb_residue_indexing(residues, residues, [], ("A", 1, 1))


def _top(second_type="XC", second_residue="GLY"):
    types = ["C N XC C N 1 2 2 \\", "1.0 2.0 3.0 4.0"]
    if second_type != "XC":
        types.append(f"C N {second_type} C N 1 2 2 0 1 1 0")
    return "\n".join(["[ cmaptypes ] ; maps", *types, "[ moleculetype ]", "TEST 3", "[ atoms ]",
                      "1 C 1 MET C 1", "2 N 2 ALA N 2", "3 XC 2 ALA CA 3", "4 C 2 ALA C 4",
                      f"5 N 3 {second_residue} N 5", f"6 {second_type} 3 {second_residue} CA 6",
                      f"7 C 3 {second_residue} C 7", "8 N 4 MET N 8", "[cmap]", "1 2 3 4 5 1",
                      "4 5 6 7 8 1 ; central atom 6"])


def test_one_generic_grid_shared_across_residues():
    report = sdk.audit_gromacs_topology_cmap(_top())
    assert report["n_cmaptypes"] == 1 and report["n_cmap_terms"] == 2
    assert report["single_grid_risk"] and not report["passed"]
    assert report["collisions"] == [{"atom_types": ["C", "N", "XC", "C", "N"], "residue_types": ["ALA", "GLY"]}]


def test_cmap_key_repair_same_residue_and_no_cmap_controls():
    for top in (_top("ZX1"), _top(second_residue="ALA"), "[ defaults ]\n1 2 yes 0.5 0.8"):
        assert sdk.audit_gromacs_topology_cmap(top)["passed"]


def test_cmap_atom_indices_are_local_to_each_molecule():
    one = _top(second_residue="ALA")
    two = one[one.index("[ moleculetype ]"):].replace("ALA", "GLY")
    result = sdk.audit_gromacs_topology_cmap(one + "\n" + two)
    assert result["n_cmap_terms"] == 4 and result["single_grid_risk"]


def test_topology_without_atom_mapping_is_explicitly_unresolved():
    report = sdk.audit_gromacs_topology_cmap("[ cmaptypes ]\nC N XC C N 1 1 1 0\n[cmap]\n1 2 3 4 5 1")
    assert report["unresolved_terms"] == 1 and not report["collisions"] and not report["passed"]


def test_unexpanded_includes_and_duplicate_cmap_keys_are_not_certified():
    includes = sdk.audit_gromacs_topology_cmap('#include "maps.itp"\n[ system ]\nProtein\n')
    assert includes["violations"] == ["CMAP_UNRESOLVED_INCLUDES"]
    duplicate = sdk.audit_gromacs_topology_cmap("[ cmaptypes ]\nC N XC C N 1 1 1 0\nC N XC C N 1 1 1 3")
    assert duplicate["violations"] == ["CMAP_DUPLICATE_TYPE_KEY"]


BOND = ("A", 42, "SG", "Z", "C1")
CIF = """data_export
loop_
_struct_conn.id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.conn_type_id
1 'C1' Z . A
42 "SG" covale # reversed partners
#
"""


def test_covalent_loop_order_reverse_direction_and_missing_endpoints():
    result = sdk.audit_covalent_cif_export(CIF, [BOND, ("A", 42, "SG", "Z", "C2")])
    assert result["n_matched"] == 1 and result["missing_bonds"] == [("A", 42, "SG", "Z", "C2")]
    assert sdk.audit_covalent_cif_export(CIF, [BOND])["passed"]


def test_covalent_singleton_and_label_sequence():
    fields = ["conn_type_id", "ptnr1_label_asym_id", "ptnr1_label_seq_id", "ptnr1_label_atom_id",
              "ptnr2_label_asym_id", "ptnr2_label_atom_id"]
    values = ["covale", "A", "42", "SG", "Z", "C1"]
    text = "data_single\n" + "\n".join(f"_struct_conn.{k} {v}" for k, v in zip(fields, values, strict=True))
    assert sdk.audit_covalent_cif_export(text, [BOND])["passed"]


def test_contact_wrong_residue_absent_category_and_quoted_mentions_do_not_match():
    for text in [CIF.replace("covale", "metalc"), CIF.replace("42", "24"), "data_x\n# covale\n",
                 "data_x\n_note.text\n;\n" + CIF + ";\n"]:
        result = sdk.audit_covalent_cif_export(text, [BOND])
        assert result["missing_bonds"] == [BOND] and not result["passed"]


def test_incomplete_connection_loop_is_visible():
    with pytest.raises(ValueError, match="Incomplete"):
        sdk.audit_covalent_cif_export(CIF.split("42")[0], [BOND])


def test_cofactor_multiplicity_and_zero_pairs_are_independent_checks():
    report = sdk.audit_cofactor_and_affinity_mask(["HEM", "MG", "MG"], ["protein", "mg", "LIG"], 0)
    assert report["missing_cofactors"] == ["HEM", "MG"]
    assert not report["phi_chem"] and not report["phi_meta"]
    assert set(report["violations"]) == {"MISSING_COFACTOR", "ZERO_DIRECT_COFACTOR_PAIRS"}
    mask = sdk.audit_cofactor_and_affinity_mask(["ZN"], ["ZN", "protein", "LIG"], 0)
    assert mask["phi_chem"] and not mask["passed"]


def test_cofactor_positive_and_unassessed_mask_controls():
    ok = sdk.audit_cofactor_and_affinity_mask(["heM"], ["HEM", "LIG"], 2)
    assert ok["passed"] and ok["phi_meta"]
    assert sdk.audit_cofactor_and_affinity_mask(["ZN"], ["ZN"])["phi_meta"] is None
    assert sdk.audit_cofactor_and_affinity_mask([], ["LIG"], 0)["passed"]
    with pytest.raises(ValueError, match="pair count"):
        sdk.audit_cofactor_and_affinity_mask(["MG"], ["MG"], -1)


def test_stage_identity_and_pose_threshold_are_separate():
    a = {"C1": "R", "C2": "S"}
    assert sdk.audit_stage1_stage2_consistency(a, a, 2.0)["passed"]
    flip = sdk.audit_stage1_stage2_consistency(a, {**a, "C2": "R"}, 0.2)
    assert flip["changed_keys"] == ["C2"] and not flip["pose_desync"]
    drift = sdk.audit_stage1_stage2_consistency(a, a, 1.01, max_rmsd_A=1.0)
    assert drift["violations"] == ["DUAL_STAGE_POSE_DRIFT"]


def test_stage_missing_or_added_sites_do_not_disappear_in_an_intersection():
    result = sdk.audit_stage1_stage2_consistency({"site": "R"}, {"other": "R"}, 0.0)
    assert result["missing_keys"] == ["site"] and result["added_keys"] == ["other"]
    assert not result["passed"]


def test_invalid_stage_comparisons():
    for rmsd in [math.nan, -0.1, math.inf]:
        with pytest.raises(ValueError, match="RMSD"):
            sdk.audit_stage1_stage2_consistency({"x": "R"}, {"x": "R"}, rmsd)
    with pytest.raises(ValueError, match="manifest"):
        sdk.audit_stage1_stage2_consistency({}, {}, 0.0)


def test_mdp_reports_both_hmr_and_pme_risks_without_comment_false_positives():
    text = "mass_repartition_factor=3 ; 1\nGEN-VEL = YeS\n; -notunepme\nmdrun = gmx mdrun -tunepme"
    report = sdk.audit_gromacs_mdp_hmr(text)
    assert report["mass_repartition_factor"] == 3.0
    assert report["thermal_shock_risk"] and report["pme_reproducibility_risk"]
    assert report["violations"] == ["HMR_GEN_VEL_THERMAL_SHOCK", "PME_AUTOTUNING"]
    assert "final masses" in report["prescription"] and "-notunepme" in report["prescription"]


@pytest.mark.parametrize("flag", ["-tunepme", "tunepme = yes", "-tunepme = true", "gmx mdrun -tunepme"])
def test_tuning_alone_is_a_risk(flag):
    result = sdk.audit_gromacs_mdp_hmr("gen-vel=no\n" + flag)
    assert result["violations"] == ["PME_AUTOTUNING"] and not result["thermal_shock_risk"]


@pytest.mark.parametrize("text", [
    "gen-vel=yes\nmass-repartition-factor=1\n-notunepme",
    "gen_vel = no\nmass-repartition-factor = 3\n-tunepme no",
    "integrator = md ; -tunepme\n# mass-repartition-factor = 3\ngen-vel = YES",
    "gen-vel = yes\ncoulombtype = PME\ntunepme = no",
])
def test_hmr_and_fixed_pme_positive_controls(text):
    assert sdk.audit_gromacs_mdp_hmr(text)["passed"]


def test_plain_mdp_does_not_claim_runtime_flags():
    report = sdk.audit_gromacs_mdp_hmr("coulombtype = PME\n")
    assert report["tunepme"] is None and report["violations"] == ["PME_TUNING_UNVERIFIED"]


def test_invalid_mdp_cannot_pass():
    for malformed in ["; -tunepme", "mass-repartition-factor = nan", "gen-vel = possibly", "gen-vel=yes\ngen_vel=no"]:
        with pytest.raises(ValueError):
            sdk.audit_gromacs_mdp_hmr(malformed)


def test_gaff2_numeric_selector_and_text_fallback():
    args = ["parmchk2", "-i", "gaff2.mol2", "-s", "gaff2", "-o", "lig.frcmod"]
    result = sdk.audit_parmchk2_cli_flags(args)
    assert result["violations"] == ["PARMCHK2_GAFF2_STRING"]
    assert result["recommended_flags"] == ["-s", "2"] and args[4] == "gaff2"
    args[4] = "2"
    assert sdk.audit_parmchk2_cli_flags(args)["passed"]


def test_missing_truncated_and_conflicting_selectors_cannot_certify_gaff2():
    for args in [[], ["-s"], ["-s", "1"], ["-s", "2", "-s", "gaff2"]]:
        assert not sdk.audit_parmchk2_cli_flags(args)["passed"]


def test_both_public_namespaces_export_the_same_contracts():
    exported = [name for name in sdk.__all__ if name.startswith(("predict_", "audit_", "sanitize_"))]
    assert len(exported) == 21
    for name in exported:
        assert name in contracts.__all__ and getattr(sdk, name) is getattr(contracts, name)
