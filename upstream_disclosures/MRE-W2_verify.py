#!/usr/bin/env python3
"""Embargoed W2. Independent, offline checks using the distributed evidence only."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import csv
import json
import math

import numpy as np
from scipy.stats import rankdata

BASE = Path(__file__).resolve().parents[1]/"evidence/codex_w2"


def load(file):
    return json.loads((BASE/file).read_bytes())


def sha(data):
    return sha256(data).hexdigest()


def check_chem(pack):
    chem = load("w2_chem_seams_50drugs.json")
    rows = list(csv.DictReader((BASE/"w2_panel.csv").open()))
    assert sha((BASE/"w2_panel.csv").read_bytes()) == chem["sources"]["panel_sha256"]
    assert len({r["inchi_key"] for r in rows}) == 51
    assert len(chem["drugs"]) == 50 and len(chem["extra_non_panel"]) == 1
    for r, q in zip(chem["drugs"]+chem["extra_non_panel"], rows, strict=True):
        assert r["name"] == q["name"] and r["inchi_key"] == q["inchi_key"]
        assert (r["cohort"] == "FDA") == bool(q["fda_application"])
        assert q["fda_status_id"] != "4"
    drugs = chem["drugs"]
    assert sum(not r["pdb_default"]["exact"] for r in drugs) == 18
    assert all(r["pdb_no_conect"]["conect_records"] == 0 for r in drugs)
    assert all(not r["naive"]["exact"] and r["template"]["exact"] for r in drugs)
    assert Counter(r["naive"]["diagnostic"]["atom_type"] for r in drugs if not r["naive"]["parsed"]) == {"Cl":5,"G0":6}
    assert sum(r["default_reader"].get("message") == "'B'" for r in drugs) == 3
    assert sum(r["pH7_4"]["both_assign_formal_sites"] for r in drugs) == 29
    for m in pack["macrocycles"]:
        ref, = [r for r in drugs if r["name"] == m["name"]]
        assert sha(m["flex"].encode()) == ref["meeko"]["sha256"]
        assert ref["meeko"]["G0"] == ref["meeko"]["CG0"] == 2
    pair = [r for r in drugs if r["challenge"]]
    assert len(pair) == 44 and all(r["challenge"]["coordinate_match"] for r in pair)
    assert sum(r["challenge"]["source_stereo_specified"] for r in pair) == 34
    assert all(r["pb"]["mol"]["all_pass"] and not r["pb"]["identity"]["inchi_overall"] for r in pair)
    dock = [r["pb"]["vina"] for r in pair if r["pb"]["vina"]["accepted"]]
    assert len(dock) == 42 and sum(d["dock"]["all_pass"] for d in dock) == 16
    assert all({"tetrahedral_chirality", "double_bond_stereochemistry"}.intersection(d["redock"]["failed"])
               for d in dock)
    scores = Counter(d["bond_order_free_pdb"]["dock"]["passed"] for d in dock)
    assert scores[21] == 11 and scores[22] == 8
    print("PASS  50 FDA-linked parents, 44 inverted pairs, 42 poses, six macrocycle inputs")


def metrics(a, b, pair, heavy):
    # Recompute tau-b from the signed ranks of the pairwise score differences.
    i, j = np.triu_indices(len(a), 1)
    u, v = np.sign(a[i]-a[j]), np.sign(b[i]-b[j])
    sq = np.array(pair["xyz_sse_milliangstrom2_by_id"])
    assert (sq >= 0).all() and len(sq) == len(a) == len(b) == 256
    error = abs(a-b)
    vals = {"spearman_rho": np.corrcoef(rankdata(a), rankdata(b))[0, 1],
            "kendall_tau_b": (u*v).sum()/math.sqrt(np.count_nonzero(u)*np.count_nonzero(v)),
            "exact_xyz": (sq == 0).mean(), "pose_gt2A": (sq > 4_000_000*heavy).mean(),
            "abs_score_gt0p5": (error > 500).mean(), "abs_score_gt1": (error > 1000).mean(),
            "abs_score_gt2": (error > 2000).mean()}
    x, y = np.argsort(a, kind="stable"), np.argsort(b, kind="stable")
    for k in [10, 20, 50]:
        left, right = set(x[:k]), set(y[:k])
        vals[f"top{k}_jaccard"] = len(left & right)/len(left | right)
        vals[f"top{k}_recall"] = len(left & right)/k
    for changes, ids in [("missed", set(x[:10])-set(y[:10])), ("added", set(y[:10])-set(x[:10]))]:
        assert ids == {r["id"] for r in pair[changes]}
        for row in pair[changes]:
            l = row["id"]
            assert row["scores"] == [a[l]/1000, b[l]/1000]
            assert row["ranks"] == [x.tolist().index(l)+1, y.tolist().index(l)+1]
            assert abs(row["rmsd_A"]-math.sqrt(sq[l]/heavy[l])/1000) < 1e-9
    assert max(abs(pair["metrics"][k]-val) for k,val in vals.items()) < 1e-9
    assert error.max()/1000 == pair["max_absolute_score_error"]
    assert abs(np.sqrt((sq/heavy).max())/1000-pair["max_rmsd_A"]) < 1e-8
    return vals


@lru_cache(None)
def distribution(n, within):
    # Enumerate unordered count vectors and attach the correct multinomial multiplicity.
    weights, frequency = [], []
    for draw in combinations_with_replacement(range(n), n):
        m = [draw.count(i) for i in range(n)]
        w = [m[i]*m[j] for i,j in combinations(range(n),2)] if within else m
        if sum(w) > 0:
            weights.append(np.array(w)/sum(w))
            frequency.append(math.factorial(n)//math.prod(math.factorial(i) for i in m))
    return np.array(weights), np.array(frequency)


def intervals(rows, summary, design, name, table):
    keys = list(rows[0])
    v = np.array([[r[k] for k in keys] for r in rows])
    w, counts = distribution(4 if design == "fixed_r0" else 5, design == "all_pairs")
    ci = np.percentile(np.repeat(w@v, counts, axis=0), [2.5, 97.5], axis=0)
    assert counts.sum() == summary["bootstrap_draws"]
    for k, mean, low, high in zip(keys, v.mean(axis=0), *ci):
        row = table.pop((design, name, k))
        expected = summary["estimates"][k]
        assert int(row["n_pairs"]) == summary["n_pairs"] == len(rows)
        for value, reference, col in zip([mean, low, high], [expected["mean"], *expected["ci95"]],
                                         ["mean", "lower95", "upper95"]):
            assert abs(value-reference) < 1.1e-9 and reference == float(row[col])


def check_ranking(pack):
    doc = load("w2_vs_decision_impact_full.json")
    table = {(r["design"], r["condition"], r["metric"]):r
             for r in csv.DictReader((BASE/"w2_vs_intervals.csv").open())}
    assert len(table) == 611
    heavy = np.array([l["heavy"] for l in doc["manifest"]["ligands"]])
    assert len(heavy) == len(pack["manifest"]["ligands"]) == 256
    for x,y in zip(doc["manifest"]["ligands"], pack["manifest"]["ligands"]):
        assert x["sha256"] == y["sha256"] == sha(pack["files"][x["file"]].encode())
    assert sha(pack["files"]["receptor.pdbqt"].encode()) == doc["manifest"]["receptor_sha256"]
    runs = {}
    n = 0
    for label, group in doc["within"].items():
        assert len(group) == 7
        for cfg, item in group.items():
            scores = np.rint(np.array([r["scores_by_id"] for r in item["runs"]])*1000).astype(int)
            assert scores.shape == (5,256)
            runs[label,cfg] = scores
            rows = [metrics(scores[p["reps"][0]], scores[p["reps"][1]], p, heavy) for p in item["pairs"]]
            assert [p["reps"] for p in item["pairs"]] == [list(pair) for pair in combinations(range(5),2)]
            n += len(rows)
            intervals(rows, item["summary"], "all_pairs", label+"_"+cfg, table)
            intervals(rows[:4], item["r0_vs_r1_to_r4"], "fixed_r0", label+"_"+cfg, table)
    for name,item in doc["contrasts"].items():
        if name.startswith("omp1_to_omp6_"):
            g,h = "omp1","omp6"
            c = t = name.removeprefix("omp1_to_omp6_")
        else:
            g = h = name[:4]
            c,t = name[5:].split("_to_")
        rows = [metrics(runs[g,c][i], runs[h,t][i], p, heavy) for i,p in enumerate(item["pairs"])]
        intervals(rows, item["summary"], "matched", name, table)
        n += len(rows)
    assert n == 235 and not table
    assert len(doc["vina"]["ligands"]) == 20
    for row in doc["vina"]["ligands"]:
        reps = row["runs"]
        assert len(reps) == 9 and len({(r["cpu"], r["rep"]) for r in reps}) == 9
        assert len({(tuple(r["energies"]), r["xyz_sha256"]) for r in reps}) == 1
    print("PASS  235 comparisons, 3,055 metrics, 611 intervals, 180 Vina results")


def check_pipeline():
    doc = load("w2_pipeline_seams.json")
    p = doc["LigandMPNN"]["controls"]
    assert p["native_A"]["JZ4_heavy_retained"] == p["A_and_B"]["JZ4_heavy_retained"] == 10
    assert p["blank_ligand_elements"]["Y_m"] == [] and p["A_only"]["Y_m"] == [0]
    assert not p["blank_ligand_elements"]["featurize"]["completed"] and p["A_only"]["featurize"]["active_context"] == 0
    for name in ["full_blank_JZ4", "full_A_only"]:
        assert p[name]["valid_context_atoms"] == 14 and p[name]["JZ4_heavy_retained"] == 0
        assert p[name]["featurize"]["positions_within_cutoff"] == 31
    assert p["full_A_and_B"]["featurize"]["positions_within_cutoff"] == 52
    export = doc["BindCraft"]["colabdesign_export"]
    assert export["two_segments"]["contacts_A_B_5A"] == 0 and export["three_segments"]["contacts_A_B_5A"] == 766
    assert sum(x["numeric_without_poly_parent"] for x in doc["Protenix"]["examples"]["mixed"]["file"]["atoms"]) == 4
    scores = doc["ipSAE"]["tests"]
    ref = scores["native_AF3"]["ipSAE"]
    assert ref == scores["expanded_NPZ"]["ipSAE"] == scores["compressed_residue_mask_control"]["ipSAE"]
    assert ref != scores["compressed_NPZ"]["ipSAE"]
    assert scores["compressed_no_ligand"]["exception"].startswith("IndexError")
    print("PASS  parser, chain roles, CIF relationships, token layouts")


def check_docking(pack):
    document = load("w2_unidock_macrocycle_and_grid.json")
    assert document["input_sha256"] == sha((BASE/"w2_3htb_inputs.json").read_bytes())
    macros = {"cid"+m["cid"] for m in pack["macrocycles"]}
    ids = [f"lig{i:04d}" for i in range(50)]+["cid"+m["cid"] for m in pack["macrocycles"]]
    all_runs = document["unidock_runs"]
    assert len(all_runs) == 8 and len(document["vina_runs"]) == 4
    assert all(r["same_file_as_primary"] for r in document["post_hoc_rifampicin_repeat"].values())
    archived = 0
    for run in list(all_runs.values())+list(document["vina_runs"].values()):
        values, s = run["results"], run["summary"]
        assert set(values) == set(ids)
        order = sorted((id for id in ids if values[id]["status"] == "ok"),
                       key=lambda id:float(values[id]["reported"][0]))
        assert len(order) == s["n_valid"] and order[:10] == s["top10"]
        assert all(i["first_kcal_mol"] == float(i["reported"][0]) for i in (values[id] for id in order))
        hits = [id for id in order[:10] if id in macros]
        assert hits == s["top10_macrocycles"]
        assert [id for id in order if values[id]["first_kcal_mol"] <= -100] == s["extreme_le_minus100"]
        flagged = [id for id in hits if values[id]["G0"] and values[id]["first_kcal_mol"] <= -100]
        assert flagged == s["extreme_G0_macrocycles_in_top10"]
        assert s["extreme_G0_top10_share"] == len(flagged)/10
        for key in macros:
            r = values[key]
            if "closure" not in r:
                continue
            info = r["closure"]
            assert info["matching_closure_serials"]
            xyz = {int(k):v[1] for k,v in info["closure_atoms"].items()}
            if "first_model_pdbqt" in r:
                archived += 1
                lines = r["first_model_pdbqt"].splitlines()
                score, = [float(l.split()[3]) for l in lines if l.startswith("REMARK VINA RESULT:")]
                assert score == r["first_kcal_mol"]
                positions = {int(l[6:11]):[float(l[i:i+8]) for i in (30,38,46)] for l in lines
                             if l.startswith(("ATOM", "HETATM")) and l.split()[-1] in ("CG0","G0")}
                assert positions == xyz
            for pair, dist in zip(info["input_serial_pairs"], info["closure_errors_A"], strict=True):
                assert abs(math.dist(xyz[pair[0]], xyz[pair[1]])-dist) < 1e-6
            ends = [pair[1] for pair in info["input_serial_pairs"]]
            assert abs(math.dist(xyz[ends[0]],xyz[ends[1]])-info["reported_cut_bond_A"]) < 1e-6
            if r["restored"]["status"] == "ok":
                assert abs(info["reported_cut_bond_A"]-r["restored"]["restored_cut_bond_A"]) < .001
    assert archived == 24
    for side in [28,30]:
        grid = document["grid"][str(side)]
        assert grid["points"] == (math.ceil(side/.375)+1)**3
        reps = [all_runs[f"flex_{side}_r{i}"]["results"] for i in range(3)]
        stable = all(all(q[x]["status"] == "ok" for q in reps) and
                     len({(q[x]["first_kcal_mol"], q[x]["xyz_types_sha256"]) for q in reps}) == 1 for x in ids)
        assert stable == grid["all_56_scores_and_poses_stable"]
    print("PASS  eight Uni-Dock invocations, four Vina lists, first-model ring closure and Top-10 sets")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions enabled")
    fixture = load("w2_3htb_inputs.json")
    check_chem(fixture)
    check_ranking(fixture)
    check_pipeline()
    check_docking(fixture)
