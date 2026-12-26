#!/usr/bin/env python3
"""Embargoed W2. Run-level uncertainty for a fixed 256-member public screen."""
import argparse
import csv
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import kendalltau, spearmanr

CONFIGS = ["b32_w1", "b64_w1", "b128_w1", "b256_w1", "b64_w2", "b64_w4", "b128_w2"]
K = [10, 20, 50]
R = range(5)
N = 256


def read(path):
    return json.loads(path.read_bytes())


def digest(a):
    return sha256(a).hexdigest()


def f(x):
    return round(float(x), 9)


def validate_manifest(data):
    m = read(data / "manifest.json")
    assert m["pdb"] == "3HTB" and len(m["ligands"]) == N
    assert len({l["inchi_key"] for l in m["ligands"]}) == N
    assert digest((data / "receptor.pdbqt").read_bytes()) == m["receptor_sha256"]
    for i, lig in enumerate(m["ligands"]):
        assert lig["file"] == f"lig{i:04d}.pdbqt"
        buf = (data / lig["file"]).read_bytes()
        assert digest(buf) == lig["sha256"]
        lig["smiles"] = buf.decode().splitlines()[0].removeprefix("REMARK SMILES ")
        lig["id"] = i
    return m


def load_run(root, cfg, rep, serial, m, identities):
    path = root / f"{cfg}_r{rep}"
    meta = read(path / "run.json")
    files = sorted(path.glob("*/poses.npz"))
    n = int(cfg.split("_w")[1])
    assert len(files) == n == len(meta["commands"])
    assert all(("--serial-parse" in c) == serial and c[c.index("--threads")+1] == "6"
               for c in meta["commands"])
    poses = {}
    for part in files:
        info = read(part.parent / "result.json")
        assert info["seed"] == 12011 and info["search_mode"] == "fast"
        assert info["batch"] == int(cfg.split("_")[0][1:]) and info["total"] == N
        with np.load(part, allow_pickle=False) as z:
            assert np.isfinite(z["scores"]).all() and np.isfinite(z["xyz"]).all()
            assert z["counts"].sum() == len(z["xyz"]) and len(z["ids"]) == info["completed"]
            xyzs = np.split(z["xyz"], np.cumsum(z["counts"])[:-1])
            for i, score, xyz, identity in zip(z["ids"], z["scores"], xyzs, z["identities"], strict=True):
                assert i not in poses and xyz.shape == (m["ligands"][i]["heavy"], 3)
                assert identities.setdefault(int(i), identity) == identity
                poses[int(i)] = (score, xyz)
    assert set(poses) == set(range(N))
    values, coords = zip(*(poses[i] for i in range(N)))
    scores = np.array(values)
    assert np.max(np.abs(scores*1000 - np.rint(scores*1000))) < 1e-6
    order = np.lexsort((np.arange(N), scores))
    info = dict(shard_sha256=[digest(p.read_bytes()) for p in files],
                ordered_xyz_sha256=digest(np.vstack(coords).astype("<f8").tobytes()),
                scores_by_id=scores.tolist(), top10_ids=order[:10].tolist(),
                boundary_ties_at_k=[k for k in K if scores[order[k-1]] == scores[order[k]]])
    return scores, coords, order.argsort()+1, info


def compare(a, b, m):
    x, cx, rx, _ = a
    y, cy, ry, _ = b
    # Preserve the original atom mapping and receptor frame. No alignment.
    # The archive stores coordinates to 0.001 A. Keep integer sums of squares for independent replay.
    sq = np.array([np.square(np.rint((p-q)*1000).astype(np.int64)).sum() for p, q in zip(cx, cy)])
    counts = np.array([len(p) for p in cx])
    diff = np.sqrt(sq / counts) / 1000
    assert np.allclose(diff, [np.sqrt(np.sum((p-q)**2)/len(p)) for p, q in zip(cx, cy)], atol=1e-10, rtol=0)
    err = np.abs(np.rint(x*1000).astype(int) - np.rint(y*1000).astype(int))
    boundary = []
    for milli in (500, 1000, 2000):
        for i in np.where((np.abs(x-y) > milli/1000) != (err > milli))[0]:
            boundary.append(dict(id=int(i), source=m["ligands"][i]["source"], scores=[float(x[i]),float(y[i])],
                                 threshold=milli/1000, float_abs_delta=float(abs(x[i]-y[i])),
                                 recorded_delta=err[i].item()/1000))
    measures = dict(spearman_rho=f(spearmanr(x, y).statistic),
                    kendall_tau_b=f(kendalltau(x, y, variant="b").statistic),
                    exact_xyz=f((diff == 0).mean()), pose_gt2A=f((diff > 2).mean()),
                    abs_score_gt0p5=f((err > 500).mean()), abs_score_gt1=f((err > 1000).mean()),
                    abs_score_gt2=f((err > 2000).mean()))
    for k in K:
        overlap = np.sum((rx <= k) & (ry <= k))
        measures[f"top{k}_jaccard"] = f(overlap/(2*k-overlap))
        measures[f"top{k}_recall"] = f(overlap/k)

    def change(i):
        return dict(id=int(i), source=m["ligands"][i]["source"], ranks=[int(rx[i]), int(ry[i])],
                    scores=[float(x[i]), float(y[i])], rmsd_A=f(diff[i]))
    return dict(metrics=measures, missed=[change(i) for i in np.where((rx <= 10) & (ry > 10))[0]],
                added=[change(i) for i in np.where((ry <= 10) & (rx > 10))[0]],
                max_absolute_score_error=f(err.max()/1000), max_error_case=change(err.argmax()),
                max_rmsd_A=f(diff.max()), float_threshold_disagreements=boundary,
                xyz_sse_milliangstrom2_by_id=sq.tolist())


@lru_cache(None)
def weights(n, within):
    draws = np.array(list(product(range(n), repeat=n)))
    multiplicity = np.array([(draws == i).sum(axis=1) for i in range(n)]).T
    if within:
        # Run identities, rather than the ten dependent pairs, are bootstrap units.
        w = np.array([multiplicity[:, i]*multiplicity[:, j] for i, j in combinations(range(n), 2)]).T
        w = w[w.sum(axis=1) > 0]
    else:
        w = multiplicity
    return w / w.sum(axis=1, keepdims=True)


def summarize(pairs, within=False):
    keys = list(pairs[0]["metrics"])
    values = np.array([[row["metrics"][k] for k in keys] for row in pairs])
    w = weights(5 if within else len(pairs), within)
    ci = np.percentile(w @ values, [2.5, 97.5], axis=0)
    return dict(n_pairs=len(pairs), bootstrap_draws=len(w),
                estimates={k: {"mean": f(v), "ci95": [f(lo), f(hi)]}
                           for k, v, lo, hi in zip(keys, values.mean(axis=0), *ci)},
                max_abs_score_error=max(p["max_absolute_score_error"] for p in pairs),
                max_pose_rmsd_A=max(p["max_rmsd_A"] for p in pairs),
                pairs_with_top10_turnover=sum(bool(p["missed"]) for p in pairs))


def analyze(rows, m, right=None):
    paired = right is not None
    pairs = []
    for i, j in ([(r, r) for r in R] if paired else combinations(R, 2)):
        pair = compare(rows[i], right[j] if paired else rows[j], m)
        pairs.append(dict(reps=[i, j], **pair))
    result = {"summary": summarize(pairs, within=not paired), "pairs": pairs}
    if not paired:
        result["r0_vs_r1_to_r4"] = summarize(pairs[:4])
        counts = (np.vstack([row[2] for row in rows]) <= 10).sum(axis=0)
        result["top10_inclusion_counts"] = {int(i): int(counts[i]) for i in np.nonzero(counts)[0]}
        result["runs"] = [row[3] for row in rows]
    return result


def vina_replay(data, cache):
    from vina import Vina
    cache.mkdir(parents=True, exist_ok=True)
    m = read(data / "manifest.json")
    for c, r, i in product([1, 4, 8], range(3), range(20)):
        out = cache / f"c{c}_r{r}_l{i}.json"
        v = Vina(sf_name="vina", cpu=c, seed=12011, verbosity=0)
        v.set_receptor(str(data / "receptor.pdbqt"))
        v.set_ligand_from_file(str(data / m["ligands"][i]["file"]))
        v.compute_vina_maps(center=m["box_center_A"], box_size=[20]*3, spacing=.375)
        v.dock(exhaustiveness=8, n_poses=5)
        xyz = v.poses(n_poses=5, energy_range=1000, coordinates_only=True)
        en = v.energies(n_poses=5, energy_range=1000)
        assert len(xyz) == len(en) > 0
        out.write_text(json.dumps(dict(id=i, cpu=c, rep=r, energies=en[:, 0].tolist(),
                       xyz_sha256=digest(xyz.astype("<f8").tobytes()),
                       top_sha256=digest(xyz[0].astype("<f8").tobytes()), xyz=xyz[0].tolist())))


def vina_stats(cache):
    ligands = []
    for i in range(20):
        rows = []
        for c, r in product([1, 4, 8], range(3)):
            x = read(cache / f"c{c}_r{r}_l{i}.json")
            assert (x["id"], x["cpu"], x["rep"]) == (i, c, r)
            rows.append(x)
        xyz = np.array([x["xyz"] for x in rows])
        assert all(digest(u.astype("<f8").tobytes()) == x["top_sha256"] for u, x in zip(xyz, rows))
        ligands.append(dict(id=i, unique_top_coordinates=len({x["top_sha256"] for x in rows}),
                       unique_all_mode_coordinates=len({x["xyz_sha256"] for x in rows}),
                       unique_energy_vectors=len({tuple(x["energies"]) for x in rows}),
                       max_top_rmsd_vs_first_A=f(np.sqrt(((xyz-xyz[0])**2).sum(axis=-1).mean(axis=-1)).max()),
                       runs=[{k: x[k] for k in ["cpu", "rep", "energies", "xyz_sha256"]} for x in rows]))
    return {"version": "1.2.7", "n_runs": 180, "cpus": [1, 4, 8], "repetitions": 3, "exhaustiveness": 8,
            "modes_requested": 5, "seed": 12011, "score_function": "vina", "box_A": 20,
            "protocol": "Fresh object per ligand/run. Python API returned coordinates hashed as C-order little-endian float64. First 20 manifest ligands. OMP_NUM_THREADS=1.",
            "identical_all_modes_and_scores": sum(x["unique_all_mode_coordinates"] == x["unique_energy_vectors"] == 1
                                                  for x in ligands), "ligands": ligands}


def decision_examples(report):
    within = report["within"]["omp6"]["b64_w1"]
    selected = []
    for key, group, indices in [
        ("omp6_b64_w1", within, [0, 2]), ("omp6_b64_w1", within, [0, 3]),
        ("omp1_b64_w1_to_b128_w1", report["contrasts"]["omp1_b64_w1_to_b128_w1"], [0, 0]),
        ("omp1_b64_w1_to_b256_w1", report["contrasts"]["omp1_b64_w1_to_b256_w1"], [0, 0]),
    ]:
        row, = [p for p in group["pairs"] if p["reps"] == indices]
        selected.append(dict(condition=key, repetitions=indices, missed=row["missed"], added=row["added"],
                             top10_jaccard=row["metrics"]["top10_jaccard"]))
    return dict(scope="Post hoc illustrations of list membership only. No binding labels. Compare the archived parser regimes without inferring a unique cause from a single pair.",
                comparisons=selected)


def totals(groups, fixed=False):
    rows = [p for v in groups.values() for p in v["pairs"] if not fixed or p["reps"][0] == 0]
    return dict(list_pairs=len(rows), pairs_with_turnover=sum(bool(p["missed"]) for p in rows),
                ligand_comparisons=N*len(rows), exact_coordinates=sum(round(N*p["metrics"]["exact_xyz"]) for p in rows),
                rmsd_gt2A=sum(round(N*p["metrics"]["pose_gt2A"]) for p in rows),
                absolute_error_gt2=sum(round(N*p["metrics"]["abs_score_gt2"]) for p in rows))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["data", "parallel", "serial", "vina_cache", "out"]:
        p.add_argument(key, type=Path)
    p.add_argument("--replay-vina", action="store_true")
    p.add_argument("--csv", type=Path)
    a = p.parse_args()
    m = validate_manifest(a.data)
    if a.replay_vina:
        vina_replay(a.data, a.vina_cache)
    labels = ["omp6", "omp1"]
    identities = {}
    raw = {label: {cfg: [load_run(root, cfg, r, label == "omp1", m, identities) for r in R]
                  for cfg in CONFIGS} for root, label in zip((a.parallel, a.serial), labels)}
    excluded = []
    for root, label in zip((a.parallel, a.serial), labels):
        for d in sorted(root.glob("*.incomplete.*")):
            files = sorted(d.glob("*/poses/*.pdbqt"))
            excluded.append(dict(condition=label, run=d.name.split(".")[0], outputs=len(files),
                                 zero_byte_files=[q.name for q in files if q.stat().st_size == 0]))
    res = {
        "scope": "3HTB fixed panel. Ranking discrepancies are relative selections, without experimental activity labels.",
        "tool": "Uni-Dock 1.2.0", "seed": 12011, "search_mode": "fast", "spacing_A": .375,
        "manifest": m, "versions": {"numpy": np.__version__, "scipy": scipy.__version__},
        "input_checks": {"unique_inchi_keys": N, "complete_runs": 70, "observations": 70*N,
                         "shards": sum(len(run[3]["shard_sha256"]) for group in raw.values()
                                       for cfg in group.values() for run in cfg),
                         "consistent_serial_type_and_heavy_count": len(identities),
                         "incomplete_attempts_excluded_from_numerics": excluded},
        "method": {
            "condition": "Archive labels from parser setting. Both request six CPU threads. Serial archives specify serial parsing. No fresh thread tracing.",
            "metrics": "Ascending millikcal/mol score then numeric ID for lists. Spearman with average ties and Kendall tau-b. Recall=overlap/k. RMSD uses identical heavy-atom serial/type order in receptor frame, no symmetry remapping. Strict absolute thresholds, scores tested at reported precision.",
            "summary": "Mean over ten unordered distinct pairs per configuration. Exact percentile run bootstrap enumerates 5^5 run draws. Weight distinct i<j by m_i*m_j, renormalize, omit 5 constant draws. No self-pairs. Conditional on this library.",
            "r0_vs_r1_to_r4": "Legacy comparison with fixed r0. All 4^4 resamples of the four paired outcomes conditional on that reference.",
            "contrasts": "Matched replicate labels across configurations. All 5^5 resamples of five differences or similarities. Replicate index is a blocking convention, not shared RNG assurance.",
            "limitations": "Five runs give coarse exploratory intervals. A constant interval describes observed repeatability only. No ligand-population, new-target or causal inference.",
            "case_direction": "Lower replicate number first within config. First named setting is reference for contrasts. Missed and added refer only to Top-10 membership.",
            "pose_replay": "RMSD in A = sqrt(xyz_sse_milliangstrom2_by_id[id] / manifest.ligands[id].heavy) / 1000."
        },
        "within": {label: {c: analyze(raw[label][c], m) for c in CONFIGS} for label in labels},
        "contrasts": {}, "vina": vina_stats(a.vina_cache),
    }
    for label in labels:
        for c in CONFIGS:
            if c != "b64_w1":
                res["contrasts"][f"{label}_b64_w1_to_{c}"] = analyze(raw[label]["b64_w1"], m, raw[label][c])
    for c in CONFIGS:
        res["contrasts"]["omp1_to_omp6_" + c] = analyze(raw["omp1"][c], m, raw["omp6"][c])
    res["case_studies"] = decision_examples(res)
    res["within_totals"] = {k: {"all_pairs": totals(v), "fixed_r0": totals(v, True)}
                            for k, v in res["within"].items()}
    res = {k: res[k] for k in ("scope", "tool", "seed", "search_mode", "spacing_A", "versions",
            "input_checks", "method", "within_totals", "case_studies", "vina", "manifest", "within", "contrasts")}
    a.out.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    if a.csv:
        with a.csv.open("w", newline="") as fp:
            writer = csv.writer(fp, lineterminator="\n")
            writer.writerow(["design", "condition", "metric", "n_pairs", "mean", "lower95", "upper95"])
            def emit(design, condition, result):
                for metric, v in result["estimates"].items():
                    writer.writerow([design, condition, metric, result["n_pairs"], v["mean"], *v["ci95"]])
            for label, condition in res["within"].items():
                for c, comparison in condition.items():
                    emit("all_pairs", label+"_"+c, comparison["summary"])
                    emit("fixed_r0", label+"_"+c, comparison["r0_vs_r1_to_r4"])
            for label, comparison in res["contrasts"].items():
                emit("matched", label, comparison["summary"])


if __name__ == "__main__":
    main()
