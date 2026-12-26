#!/usr/bin/env python3
"""Compile W4 evidence from measured results. Python 3.11+ and NumPy for offline verification."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def openfe(root, out):
    files = [root / mode / "openfe_probes.json" for mode in ("baseline", "outside")]
    ref, other = [json.loads(p.read_text()) for p in files]
    tested = {}
    for label, code, record in [("supported", "base", ref), ("outside_pin", "new", other)]:
        log = (root / f"expanded-{code}.log").read_text()
        counts = re.search(r"(\d+) passed, (\d+) deselected, (\d+) warnings?", log)
        assert counts and int(counts[1]) == 16 and "failed" not in log
        tested[label] = dict(zip(("passed", "deselected", "warnings"), map(int, counts.groups())))
        tested[label]["rdkit"] = record["versions"]["rdkit"]
        complement = (root / f"mapping-{code}.log").read_text()
        results = re.search(r"(\d+) passed, (\d+) deselected, (\d+) warnings?", complement)
        assert results and int(results[1]) == 289 and "failed" not in complement
        tested[label]["mapping_geometry"] = dict(zip(("passed", "deselected", "warnings"), map(int, results.groups())))
        tested[label]["total_passed"] = tested[label]["passed"] + int(results[1])
    assert {k for k in ref if ref[k] != other[k]} == {"versions"}
    assert {k for k in ref["versions"] if ref["versions"][k] != other["versions"][k]} == {"rdkit"}
    assert ref["versions"]["rdkit"]["version_allowed"] and not other["versions"]["rdkit"]["version_allowed"]
    fixed_files = [root / mode / "published_charges.json" for mode in ("baseline", "outside")]
    fixed, secondary = [json.loads(p.read_text()) for p in fixed_files]
    assert {k for k in fixed if fixed[k] != secondary[k]} == {"versions"}
    assert fixed["versions"] == ref["versions"] and secondary["versions"] == other["versions"]
    assert fixed["industry_networks"] == ref["industry_networks"]
    assert len(fixed["pairs"]) == 10
    for control, generated in zip(fixed["pairs"], ref["charge_pairs"]):
        assert (control["panel"], control["names"]) == (generated["panel"], generated["names"])
        for key in ("direct", "RBFE_planner"):
            assert control[key]["hybrid_setup"] == generated[key]["hybrid_setup"]
        charge = control["manual"]["hybrid_setup"]
        assert charge["alchemical_waters"] == 1 and charge["net_Q_A_e"] == charge["net_Q_B_e"] == 0
    ref["published_partial_charge_control"] = {
        "method": "Set per-atom PartialCharge from the corresponding GraphML node after checking SDF elements, formal charges and connectivity. Retain charges via overwrite=False. Each hash covers the per-atom little-endian float64 vector in input order. Direct, manually enabled and planner paths execute dry hybrid setup.",
        "archived_charges_sha256": {k: digest(p) for k, p in zip(("supported", "outside_pin"), fixed_files)},
        "pairs": fixed["pairs"], "corrected_manual": len(fixed["pairs"])}
    pairs = ref["charge_pairs"]
    controls = ref["fixture_charge_controls"]
    assert len(pairs) == len(controls) == 10
    networks = ref["industry_networks"]["series"]
    assert {p["panel"] for p in pairs} == {k for k, v in networks.items() if v["eligible_edges"]}
    for pair in pairs:
        member = networks[pair["panel"]]
        assert member["selected"] == pair["names"] and member["mapped_heavy"] == pair["map_heavy_atoms"]
    for p in pairs + controls:
        d, m, a = (p[k] for k in ("direct", "manual", "RBFE_planner"))
        assert d["warned_no_correction"] and not d["charge_correction"]
        assert m["charge_correction"] and a["charge_correction"]
        assert d["hybrid_setup"]["alchemical_waters"] == 0 and a["hybrid_setup"]["alchemical_waters"] == 1
        assert d["hybrid_setup"]["net_Q_B_e"] == p["ligand_delta_Q_B_minus_A_e"]
        assert a["hybrid_setup"]["net_Q_B_e"] == 0
    ref["reproduction"] = {
        "dependencies": json.loads((root / "fe_versions.json").read_text()),
        "probe_sha256": {k: digest(p) for k, p in zip(("supported", "outside_pin"), files)},
        "upstream_pytest": tested,
        "test_paths_under_src_openfe_tests_protocols": [
            "openmm_rfe/test_hybrid_top_validation.py", "restraints/test_geometry_utils.py",
            "openmm_rfe/test_hybrid_top_protocol.py"],
        "pytest_k": "charge_difference or central_atom or broken_bond_mapping or appearing_bond_mapping or single_to_triple_bond_mapping_validation or adaptive_settings or dry_run_alchemwater_solvent",
        "supplementary_paths_under_src_openfe_tests": ["setup/atom_mapping", "protocols/restraints/test_geometry_utils.py"],
        "supplementary_pytest_k": "central_idx or aromatic_rings or heavy_atoms or lomap or atommapper",
        "comparison": "Read-only source checkout on PYTHONPATH. Same isolated dependency environment with only RDKit overridden for the outside-pin run. Structured probes match exactly apart from the RDKit version field.",
        "installation": "Explicit openmmforcefields 0.15.1 pin (withdrawn PyPI distribution with incomplete dependency metadata). Extra gaff unavailable in metadata. AmberTools, ParmEd and TinyDB supplied separately.",
        "scope": "CPU, PME, solvent legs. Ten public charge-changing network edges from ten OpenFE benchmark series with native mappings reoriented neutral to charged. Ligands read from the prepared SDF with protocol charge assignment. Eight phenyl and two CDK8 recombinations are separate controls. All three routes create protocol DAGs. Direct and planner routes execute hybrid setup with dry=True. No sampling, free energies or counterion bias estimates.",
    }
    ref["findings"] = {
        "pairs": len(pairs), "fixture_controls": len(controls),
        "eligible_benchmark_edges": sum(v["eligible_edges"] for v in networks.values()),
        "signed_charge_changes": dict(Counter(str(x["ligand_delta_Q_B_minus_A_e"]) for x in pairs)),
        "charge_changing_direct_warnings": sum(x["direct"]["warned_no_correction"] for x in pairs),
        "direct_nonzero_endpoint_charges": sum(x["direct"]["hybrid_setup"]["net_Q_B_e"] != 0 for x in pairs),
        "RBFE_planner_neutral_endpoint_charges": sum(x["RBFE_planner"]["hybrid_setup"]["net_Q_B_e"] == 0 for x in pairs),
        "geometry": "The central-atom helper accepts a stereo-erased CDK8 graph. This does not establish acceptance in every ligand preparation path.",
        "pins": "PEP 440 !=8.3 excludes 8.3.0 but admits 8.3.1, despite the adjacent source comment. No ABI failure reproduced in the tested RDKit 2026.9.3 subset.",
        "mapping": "No full heavy-neighborhood collapse for the reflected stereocenter with either Lomap setting or Kartograf. Kartograf with allow_bond_breaks=True produced the same broken edge as the public negative control. OpenFE rejected it.",
        "issue_context": "Issue 1202 discusses possible mapping problems. The reporter also used threed=True. This is not evidence of a confirmed stereo-collapse cause.",
    }
    ref["locations_under_src_openfe"] = {
        "protocols/restraint_utils/geometry/utils.py": [157],
        "protocols/openmm_rfe/equil_rfe_settings.py": [85],
        "protocols/openmm_rfe/hybridtop_protocols.py": [188, 198, 317, 507, 544, 552, 702],
        "protocols/openmm_rfe/hybridtop_units.py": [606],
        "setup/alchemical_network_planner/relative_alchemical_network_planner.py": [321, 323],
    }
    ref["refs"] = [f"https://github.com/OpenFreeEnergy/openfe/tree/{ref['commit']}",
                   "https://github.com/OpenFreeEnergy/openfe/issues/1202",
                   "https://github.com/OpenFreeEnergy/openfe/issues/2067",
                   "https://github.com/OpenFreeEnergy/openfe/pull/2068", ref["industry_networks"]["source"],
                   "https://doi.org/10.1038/s42004-023-01019-9"]
    dump(out / "w4_openfe_audit.json", ref)


def pme(tier, out):
    inputs = ["md_workers.csv", "summary.csv", "paired.csv"]
    checksums = {n: digest(tier / n) for n in inputs}
    supplied = {line.split()[-1]: line.split()[0] for line in (tier / "SHA256SUMS").read_text().splitlines()}
    assert all(supplied[n] == checksums[n] for n in inputs)
    w, summary, paired = [read_csv(tier / n) for n in inputs]
    assert all(r["check"] == "True" for r in w)
    report = {"inputs_sha256": checksums, "case": "1UBQ", "engine": "GROMACS 2026.4",
              "scope": "Tier-1 reanalysis. Version and MPS designation follow the study protocol. The GROMACS binary version was checked separately. No new GROMACS production run.",
              "observations": "mesh_end is a recorded scalar grid side, reported as cubic by the benchmark. Endpoints do not exclude transient changes or prove an energy bias."}

    def endpoints(rows):
        return [{"grid_side": int(side), "cutoff_nm": float(cutoff) if cutoff else None, "workers": n}
                for (side, cutoff), n in sorted(Counter((x["mesh_end"], x["cutoff_end_nm"]) for x in rows).items())]

    fixed = [r for r in w if r["fixed_grid"] == "True"]
    g_fixed = [r for r in fixed if r["series"] in ("md_fixed", "md_graph")]
    automatic = [r for r in w if r["series"] == "md"]
    assert all(x["mesh_start"] == "72" and float(x["cutoff_start_nm"]) == 1.0 for x in automatic + g_fixed)
    assert all(x["lincs_warnings"] == "0" for x in automatic + g_fixed)
    report.update(auto_workers=len(automatic), auto_joint_endpoints=endpoints(automatic),
                  auto_changed=sum(r["mesh_start"] != r["mesh_end"] or r["cutoff_start_nm"] != r["cutoff_end_nm"]
                                   for r in automatic),
                  all_fixed_workers=len(fixed), all_fixed_endpoints=endpoints(fixed),
                  all_fixed_by_series=dict(Counter(r["series"] for r in fixed)),
                  GROMACS_fixed_only=len(g_fixed), GROMACS_fixed_endpoints=endpoints(g_fixed),
                  all_fixed_missing_cutoff=sum(not r["cutoff_end_nm"] for r in fixed))
    assert all(x["mesh_end"] == "72" for x in fixed)
    assert all(float(x["cutoff_end_nm"]) == 1.0 for x in g_fixed)
    table = []
    for s in summary:
        series, variant = s["series"], s["variant"]
        if series not in ("md", "md_fixed", "md_graph", "openmm") or s["case"] != "1UBQ":
            continue
        rows = [r for r in w if r["series"] == series and r["variant"] == variant]
        repeats = defaultdict(list)
        for r in rows:
            repeats[int(r["rep"])].append(r)
        concurrency = int(variant.rsplit("w", 1)[1])
        assert int(s["n"]) == len(repeats)
        assert all(len(group) == concurrency for group in repeats.values())
        total_ns = [sum(float(x["duration_ns"]) for x in group) for group in repeats.values()]
        assert min(total_ns) == max(total_ns)
        summary_wh = float(s["wh"])
        q1, med, q3, iqr = [float(s[k]) for k in ("rate_q1", "rate", "rate_q3", "rate_iqr")]
        assert math.isclose(q3 - q1, iqr, abs_tol=1e-10)
        table.append({"series": series, "variant": variant, "workers_per_launch": concurrency,
                      "launches": len(repeats), "worker_records": len(rows),
                      "launches_with_multiple_endpoints": sum(len(endpoints(g)) > 1 for g in repeats.values()),
                      "joint_endpoints": json.dumps(endpoints(rows), separators=(",", ":")),
                      "rate_median_ns_day": med, "q1_ns_day": q1, "q3_ns_day": q3, "IQR_ns_day": iqr,
                      "summary_Wh": summary_wh, "ns_per_launch": total_ns[0],
                      "Wh_per_ns": summary_wh / total_ns[0]})
    by_key = {(r["series"], r["variant"]): r for r in table}
    fixed4, auto4, auto1 = [by_key[k] for k in (("md_fixed", "gromacs_w4"), ("md", "gromacs_w4"), ("md", "gromacs_w1"))]
    for label, other, kind in (("versus_auto_1", auto1, "stock_auto_1"), ("versus_auto_4", auto4, "auto_PME")):
        pairs = sorted([r for r in paired if r["series"] == "md_fixed" and r["variant"] == "gromacs_w4"
                        and r["comparison"] == kind and r["case"] == "1UBQ"], key=lambda r: int(r["rep"]))
        assert [int(r["rep"]) for r in pairs] == list(range(fixed4["launches"]))
        for field, group in (("base_rate", other), ("rate", fixed4)):
            rates = [float(p[field]) for p in pairs]
            assert statistics.median(rates) == group["rate_median_ns_day"]
            q1, _, q3 = statistics.quantiles(rates, method="inclusive")
            assert math.isclose(q3 - q1, group["IQR_ns_day"], abs_tol=1e-10)
        speeds = [float(p["rate"]) / float(p["base_rate"]) for p in pairs]
        assert all(math.isclose(s, float(p["speedup"])) for s, p in zip(speeds, pairs))
        ref = next(s for s in summary if s["series"] == "md_fixed" and s["variant"] == "gromacs_w4")
        assert math.isclose(statistics.median(speeds), float(ref[kind + "_x"]))
        report[label] = {"paired_ratios": speeds, "paired_speedup_median": statistics.median(speeds),
                         "Wh_per_ns_percent_change": 100 * (fixed4["Wh_per_ns"] / other["Wh_per_ns"] - 1),
                         "IQR_ratio_auto_over_fixed4": other["IQR_ns_day"] / fixed4["IQR_ns_day"]}
    report.update(auto_1=auto1, auto_4=auto4, fixed_4=fixed4,
                  note="Paired speedups use launch-level ratios. Energy uses summary Wh divided by simulated ns per launch. This is a ratio of summary energies, not a paired energy statistic.")
    with (out / "w4_gromacs_pme.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    return report


def energy_statistics(rows):
    t = [float(r["time_ps"]) / 1000.0 for r in rows]
    e = [float(r["total_kJ_mol"]) for r in rows]
    assert all(math.isfinite(x) for x in t + e)
    assert all(math.isclose(float(r["potential_kJ_mol"]) + float(r["kinetic_kJ_mol"]), v,
                            rel_tol=1e-14) for r, v in zip(rows, e))
    slope, intercept = statistics.linear_regression(t, e)
    residual = [v - intercept - slope * x for x, v in zip(t, e)]
    return {"linear_drift_kJ_mol_ns": slope,
            "rms_about_mean_kJ_mol": statistics.pstdev(e),
            "rms_detrended_kJ_mol": math.sqrt(statistics.fmean(x * x for x in residual)),
            "delta_E_kJ_mol": e[-1] - e[0], "duration_ps": 1000 * (t[-1] - t[0]),
            "observations": len(e), "E0_kJ_mol": e[0]}


def attach_nve(nve, trace):
    groups = defaultdict(list)
    for r in read_csv(trace):
        groups[(int(r["rep"]), r["precision"])].append(r)
    baseline = {r["rep"]: r for r in nve["equilibration"]}
    modes = ["single", "mixed", "double"]
    assert set(groups) == {(rep, mode) for rep in baseline for mode in modes}
    assert len(nve["runs"]) == len(groups) == 9
    assert len({tuple(run["PME"]["grid"]) for run in nve["runs"]}) == 1
    assert len({run["device"] for run in nve["runs"]}) == 1
    for rec in nve["runs"]:
        rep = rec["rep"]
        assert rec["input_x_sha256"] == baseline[rep]["positions_sha256"]
        assert rec["input_v_sha256"] == baseline[rep]["velocities_sha256"]
        rows = groups[(rep, rec["precision"])]
        assert [int(row["step"]) for row in rows] == list(range(0, nve["steps"] + 1, nve["stride"]))
        assert all(float(row["time_ps"]) == int(row["step"]) * nve["dt_ps"] for row in rows)
        stats = energy_statistics(rows)
        assert math.isclose(rec["throughput_ns_day"], stats["duration_ps"] * 86.4 / rec["wall_s"])
        rec.update(stats)
    nve["analysis"] = {
        "drift": "OLS of total energy against elapsed time in ns, all recorded samples including both endpoints. Signed slopes are per run.",
        "rms": "Population RMS about the trajectory mean and about the fitted line, in kJ/mol.",
        "repeats": "Three NVT velocity and thermostat seeds from a common minimized structure. Each seed supplies one byte-identical pair of input arrays to the three NVE modes. Storage precision can change the represented values. Mode order rotates by replicate.",
        "scope": "Short, correlated trajectories. Medians and ranges describe this configuration. No statistical equivalence or universal precision ranking is assumed.",
        "trace_sha256": digest(trace)}
    summaries = {}
    for mode in modes:
        runs = sorted([r for r in nve["runs"] if r["precision"] == mode], key=lambda r: r["rep"])
        assert [r["rep"] for r in runs] == sorted(baseline)
        drifts = [r["linear_drift_kJ_mol_ns"] for r in runs]
        summaries[mode] = {"signed_drift_by_rep_kJ_mol_ns": drifts,
                           "median_abs_drift_kJ_mol_ns": statistics.median(abs(v) for v in drifts)}
        for metric in ("linear_drift_kJ_mol_ns", "rms_about_mean_kJ_mol", "rms_detrended_kJ_mol", "throughput_ns_day"):
            values = [r[metric] for r in runs]
            summaries[mode][metric] = {"median": statistics.median(values), "range": [min(values), max(values)]}
    nve["summary"] = summaries
    nve["comparison"] = {
        "single_over_mixed_median_abs_drift": summaries["single"]["median_abs_drift_kJ_mol_ns"] / summaries["mixed"]["median_abs_drift_kJ_mol_ns"],
        "mixed_over_single_median_speed": summaries["mixed"]["throughput_ns_day"]["median"] / summaries["single"]["throughput_ns_day"]["median"],
        "mixed_over_double_median_speed": summaries["mixed"]["throughput_ns_day"]["median"] / summaries["double"]["throughput_ns_day"]["median"]}
    return nve


def combine(tier, out):
    path = out / "w4_md_precision_pbc_pme.json"
    report = json.loads(path.read_text())
    attach_nve(report["openmm_nve"], out / "w4_openmm_nve_trace.csv")
    report["gromacs"] = pme(tier, out)
    report["pbc"]["analysis"]["trace_sha256"] = digest(out / "w4_3htb_pbc_trace.csv")
    dump(path, report)
    print(json.dumps(report["openmm_nve"]["summary"], indent=2))


def verify_chem(out):
    summary = json.loads((out / "w4_cycpeptmpdb4d_full_errata.json").read_text())
    rows = read_csv(out / "w4_cycpeptmpdb4d_entries.csv")
    bad = read_csv(out / "w4_cycpeptmpdb4d_mismatches.csv")
    assert len(rows) == len({r["CycPeptMPDB_ID"] for r in rows}) == 5160
    assert bad == [r for r in rows if r["structure_flags"]]
    assert len(bad) == summary["entry_results"]["any_structural_difference"] == 103
    assert all(int(r["Water_models"]) == int(r["Hexane_models"]) == 101 for r in rows)
    for source, rec in [(None, summary["entry_results"]), *summary["by_source"].items()]:
        sub = [r for r in rows if not source or r["Source"] == source]
        assert len(sub) == rec["entries"]
        assert sum(float(r["PAMPA"]) == -10 for r in sub) == rec["PAMPA_floor"]
        assert sum(r["duplicate_conflict"] == "True" for r in sub) == rec["duplicate_discordant_rows"]
        for k, v in rec["ids"].items():
            assert len(v) == rec["counts"][k]
            assert [int(r["CycPeptMPDB_ID"]) for r in sub if k in r["structure_flags"].split("|")] == v
    assert all(r["Water_graph_match"] == r["Hexane_graph_match"] for r in rows)
    assert all(r["Water_RDKit_reconstruction"] == r["Hexane_RDKit_reconstruction"] for r in rows)
    assert all(r["csv_heavy"] == r["Water_heavy"] == r["Hexane_heavy"] for r in rows)
    assert all(r["Water_formula"] == r["Hexane_formula"] for r in rows)
    assert all((r["Water_graph_match"] == "False") == bool(r["tested_alternate_SMILES"]) for r in rows)
    assert sum(int(r["tetra_centers"]) * 202 for r in rows) == summary["both_solvents"]["tetra_checks"]
    assert sum(int(r["Water_models"]) + int(r["Hexane_models"]) for r in rows) == summary["both_solvents"]["models"]
    assert all(float(r["max_bond_A"]) <= 2 and float(r["min_pair_A"]) >= 0.8 for r in rows)
    assert all(float(r["max_rep_delta_A"]) == 0 for r in rows)
    assays = summary["assays"]
    assert assays["literal_SMILES"] == assays["canonical_isomeric_SMILES"]
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["SMILES"]].append((int(r["CycPeptMPDB_ID"]), float(r["PAMPA"])))
    pairs = sorted(v for v in grouped.values() if len(v) > 1)
    assert pairs == [list(zip(g["ids"], g["PAMPA"])) for g in assays["literal_SMILES"]["groups"]]
    assert all(len(v) == 2 and v[0][1] != v[1][1] for v in pairs)
    fe = json.loads((out / "w4_openfe_audit.json").read_text())
    assert len(fe["charge_pairs"]) == len(fe["fixture_charge_controls"]) == 10
    assert fe["versions"]["openmm"]["PEP_440_probes"]["8.3.1"]
    control = fe["published_partial_charge_control"]
    assert len(control["pairs"]) == control["corrected_manual"] == 10
    for x, y in zip(control["pairs"], fe["charge_pairs"]):
        assert x["panel"] == y["panel"] and x["names"] == y["names"]
        assert x["manual"]["hybrid_setup"]["alchemical_waters"] == 1
        assert x["manual"]["hybrid_setup"]["net_Q_B_e"] == 0
        assert x["direct"]["hybrid_setup"]["net_Q_B_e"] == y["ligand_delta_Q_B_minus_A_e"]
    assert not fe["reproduction"]["upstream_pytest"]["outside_pin"]["rdkit"]["version_allowed"]
    assert all(r["direct"]["warned_no_correction"] and not r["direct"]["hybrid_setup"]["alchemical_waters"]
               and r["direct"]["hybrid_setup"]["net_Q_B_e"] == r["ligand_delta_Q_B_minus_A_e"]
               and r["RBFE_planner"]["hybrid_setup"]["net_Q_B_e"] == 0
               and r["RBFE_planner"]["hybrid_setup"]["alchemical_waters"] == 1 for r in fe["charge_pairs"] + fe["fixture_charge_controls"])
    print(f"Verified {len(rows)} IDs, {len(bad)} flagged rows, {len(pairs)} duplicate groups, 10 network edges and 10 charge controls.")


def verify(tier, out):
    import copy
    import runpy
    import tempfile
    verify_chem(out)
    md = json.loads((out / "w4_md_precision_pbc_pme.json").read_text())
    nve = md["openmm_nve"]
    replay = attach_nve(copy.deepcopy(nve), out / "w4_openmm_nve_trace.csv")
    for r1, r2 in zip(replay["runs"], nve["runs"]):
        for k in ("linear_drift_kJ_mol_ns", "rms_about_mean_kJ_mol", "rms_detrended_kJ_mol"):
            assert math.isclose(r1[k], r2[k], rel_tol=1e-8, abs_tol=1e-7)
    for mode, group in replay["summary"].items():
        for k in ("linear_drift_kJ_mol_ns", "rms_about_mean_kJ_mol", "rms_detrended_kJ_mol", "throughput_ns_day"):
            assert math.isclose(group[k]["median"], nve["summary"][mode][k]["median"], rel_tol=1e-8, abs_tol=1e-7)
    import numpy as np
    states = out / "w4_1ubq_matched_starts.csv"
    assert digest(states) == nve["starts_csv_sha256"]
    arrays = np.loadtxt(states, dtype="<f8", delimiter=",", skiprows=1)
    assert arrays.shape == (3 * nve["particles"], 8)
    for record in nve["equilibration"]:
        subset = arrays[arrays[:, 0] == record["rep"]]
        assert np.array_equal(subset[:, 1], np.arange(nve["particles"]))
        assert hashlib.sha256(subset[:, 2:5].tobytes()).hexdigest() == record["positions_sha256"]
        assert hashlib.sha256(subset[:, 5:].tobytes()).hexdigest() == record["velocities_sha256"]
    with tempfile.TemporaryDirectory(dir=out) as folder:
        table = pme(tier, Path(folder))
        assert table == md["gromacs"]
        assert (Path(folder) / "w4_gromacs_pme.csv").read_bytes() == (out / "w4_gromacs_pme.csv").read_bytes()
    coords, series = out / "w4_3htb_frames.json", out / "w4_3htb_pbc_trace.csv"
    stored = md["pbc"]["analysis"]
    assert digest(coords) == stored["checks"]["coordinate_subset_sha256"]
    assert digest(series) == stored["trace_sha256"]
    fn = runpy.run_path(str(Path(__file__).with_name("MRE-W4_cycpeptmpdb4d_and_openmm_pbc.py")))
    calc = fn["pbc_metrics"](json.loads(coords.read_text()))
    for key in ("frames", "occupancy_periodic", "occupancy_raw", "frames_raw_above_40A", "frames_imaged_below_2A"):
        assert calc[key] == stored[key]
    assert calc["negative_control"]["false_positive_vs_gate"] and calc["negative_control"]["core_2H_ge50"] == 1
    assert len(read_csv(series)) == len(calc["measurements"]) == 51
    for row, frame in zip(read_csv(series), calc["measurements"]):
        for k in ("time_ps", "raw_ligRMSD_A", "imaged_ligRMSD_A"):
            assert math.isclose(frame[k], float(row[k]), abs_tol=1e-7)
        assert math.isclose(frame["imaged_ligRMSD_A"], float(row["continuous_ligRMSD_A"]), abs_tol=1e-5)
        for k, v in frame["periodic_min_A"].items():
            assert math.isclose(v, float(row[k + "_periodic_A"]), abs_tol=1e-7)
    # Reconcile the independently replayed metrics with the repository contracts.
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from aidd_integrity.contracts.md_audit_contract import (
        audit_pocket_occupancy_periodic, check_pme_grid_homogeneity, check_t0_core_gate)
    keys = list(calc["native_contacts_A"])
    ctrl = calc["negative_control"]
    assert check_t0_core_gate(calc["native_contacts_A"], keys)[1] is None
    assert check_t0_core_gate(ctrl["peripheral_min_A"], keys)[1].code == "OFF_POCKET_T0_START"
    simulated, _ = audit_pocket_occupancy_periodic(
        {k: [f["periodic_min_A"][k] for f in calc["measurements"]] for k in keys}, keys)
    assert simulated.second_half_core_ge50 == stored["occupancy_periodic"]["core_2H_ge50"]
    assert simulated.union_min_occ_second_half == stored["occupancy_periodic"]["union_min_2H"]
    control, flags = audit_pocket_occupancy_periodic(
        {k: [calc["native_contacts_A"][k], ctrl["peripheral_min_A"][k]] for k in keys}, keys)
    assert control.second_half_core_ge50 == 1 and control.union_min_occ_second_half == 1.0
    assert flags[0].code == "UNION_MIN_OCCUPANCY_ILLUSION"
    grouped = defaultdict(list)
    for r in read_csv(tier / "md_workers.csv"):
        if r["variant"] == "gromacs_w4" and r["series"] in ("md", "md_fixed"):
            grouped[(r["series"], r["rep"])].append((int(r["mesh_end"]),) * 3)
    assert len(grouped) == 10
    for (series_name, _), grids in grouped.items():
        assert (check_pme_grid_homogeneity(grids) is not None) == (series_name == "md")
    print("Verified nine NVE regressions, 51 imaged frames, peripheral control, Tier-1 table and L5 contracts.")

def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=["openfe", "pme", "combine", "verify"])
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.task == "openfe":
        openfe(args.source, args.out)
    elif args.task == "pme":
        print(json.dumps(pme(args.source, args.out), indent=2))
    elif args.task == "combine":
        combine(args.source, args.out)
    else:
        verify(args.source, args.out)


if __name__ == "__main__":
    main()

