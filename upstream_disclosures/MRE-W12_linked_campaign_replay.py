#!/usr/bin/env python3
"""W12. Local embargo. Offline replay of the linked PKM2 screen.

Use "verify" for the complete decision and resource audit, "geometry" for
an independent NumPy check of coordinates, or "emit" to regenerate tables
and summary. These commands never start a model or a network request.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import itertools as it
import json
import math
import re
import statistics as stats
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "evidence" / "codex_w12"
COHORT = "75202576d5129456e8a9d740396807f01500ea74353d1fd08ff99e80ff9b0a9a"
PROTOCOL = "91c969c3f7776c7e8024e8570b9e8ffef819053145c756a7093fb17d9007589f"
STACKS = "ABC"
S3_JOBS = ("A", "B", "C", "A_common")
PAIRS = ("AB", "AC", "BC")
S2_JOBS = ("A", "B", "C", "matched")
HB = {"HBDonor", "HBAcceptor"}
STAGES = ("screen", "CNN_IFP", "cofold", "solvent_interaction", "MD")


def sha(b):
    return hashlib.sha256(b.encode() if isinstance(b, str) else b).hexdigest()


def close(x, y, tol=1e-8):
    assert math.isfinite(x) and math.isfinite(y) and abs(x - y) <= tol, (x, y, tol)


def unique(rows):
    by = {r["id"]: r for r in rows}
    assert len(by) == len(rows)
    return by


def compact(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def csv_bytes(rows):
    s = io.StringIO()
    fields = list(dict.fromkeys(k for row in rows for k in row))
    w = csv.DictWriter(s, fields, lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow(
            {
                k: compact(v) if isinstance(v, (dict, list)) else int(v) if isinstance(v, bool) else v
                for k, v in row.items()
            }
        )
    return s.getvalue().encode()


def error_summary(deltas):
    a = [abs(v) for v in deltas]
    if not a:
        return {"n": 0, "MAE": None, "max_abs": None, "bias": None}
    return {"n": len(a), "MAE": stats.fmean(a), "max_abs": max(a), "bias": stats.fmean(deltas)}


def percent(n, d):
    return n / d if d else None


def ranking(scores, high=True, eligible=None):
    return sorted(
        scores,
        key=lambda k: (eligible is not None and not eligible[k], -scores[k] if high else scores[k], k),
    )


def ranks(order):
    return {k: i for i, k in enumerate(order, 1)}


def compare(left, right, cut):
    """Exact agreement of the operational total orders, including tie breaks."""
    x, y = ranks(left), ranks(right)
    n = len(x)
    assert n == len(left) == len(right) and x.keys() == y.keys() and 1 < n and 0 < cut <= n
    pairs = n * (n - 1) // 2
    discord = sum(y[a] > y[b] for a, b in it.combinations(left, 2))
    d2 = sum((x[k] - y[k]) ** 2 for k in left)
    u, v = set(left[:cut]), set(right[:cut])
    return dict(
        n=n,
        k=cut,
        shared=len(u & v),
        union=len(u | v),
        jaccard=len(u & v) / len(u | v),
        left_only=sorted(u - v),
        right_only=sorted(v - u),
        inversions=discord,
        pairs=pairs,
        sum_d2=d2,
        kendall_tau=1 - 2 * discord / pairs,
        spearman_rho=1 - 6 * d2 / (n * (n * n - 1)),
    )


def per_id(processed, **checks):
    """Count a molecule only once per stage. Preserve the component sets."""
    sets = {k: sorted(set(v)) for k, v in checks.items()}
    bad = sorted(set().union(*sets.values()))
    assert set(bad) <= set(processed)
    return dict(
        denominator=len(processed),
        silent_count=len(bad),
        silent_ids=bad,
        components=sets,
        counts={k: len(v) for k, v in sets.items()},
    )


def verify_checksums(data):
    listed = {}
    for row in (data / "SHA256SUMS").read_text().splitlines():
        checksum, name = row.split("  ", 1)
        assert name not in listed and not Path(name).is_absolute() and ".." not in Path(name).parts
        assert sha((data / name).read_bytes()) == checksum, name
        listed[name] = checksum
    actual = {
        p.relative_to(data).as_posix()
        for p in data.rglob("*")
        if p.is_file() and "__pycache__" not in p.parts and p.name != "SHA256SUMS"
    }
    assert actual == set(listed), actual ^ set(listed)


class Replay:
    def __init__(self, data, ctx):
        self.data = data
        self.ctx = ctx
        self.raw = self.archive("observations")
        self.source = self.load("source")
        self.version = self.load("versions")
        self.panel = unique(list(csv.DictReader(io.StringIO((data / "w12_cohort_120.csv").read_text()))))
        self.ids = list(self.panel)
        self.active = {k for k, r in self.panel.items() if int(r["active"]) == 1}
        assay = {k: self.source["public_assay"][v["sid"]] for k, v in self.panel.items()}
        self.complete = {
            k for k in self.active if assay[k]["Curve_Description"].startswith("Complete curve")
        }
        self.partial = {
            k for k in self.active if assay[k]["Curve_Description"].startswith("Partial curve")
        }
        assert self.complete | self.partial == self.active and len(self.complete) == 6
        self.q = {k: int(v["charge_pH74"]) for k, v in self.panel.items()}
        self.path = {
            (s, k): dict(
                stack=s,
                id=k,
                sid=v["sid"],
                cid=v["cid"],
                active=int(v["active"]),
                charge_pH74=self.q[k],
                assay_curve=assay[k]["Curve_Description"],
                fit_curve_class=assay[k]["Fit_CurveClass"],
            )
            for s in STACKS
            for k, v in self.panel.items()
        }
        self.jobs = {}
        self.violations = {}
        self.orders = {}
        self.handoffs = {}
        self.controls = {}
        self.metrics = []
        self.fold_table = []
        self.mlip_table = []
        self.md_table = []
        self.ledger = []

    def archive(self, name):
        z = self.ctx.enter_context(ZipFile(self.data / ("w12_" + name + ".zip")))
        assert len(set(z.namelist())) == len(z.namelist())
        return z

    def load(self, key):
        name = "w12_" + key + ".json"
        p = self.data / name
        return json.loads(p.read_bytes() if p.exists() else self.raw.read(name))

    def hit(self, order):
        assert len(set(order)) == len(order) and set(order) <= self.panel.keys()
        selected = [k for k in order if k in self.active]
        return dict(
            n=len(order),
            TP=len(selected),
            active_ids=selected,
            ids=order,
            complete_curve_TP=len(self.complete.intersection(order)),
            partial_curve_TP=len(self.partial.intersection(order)),
        )

    def provenance(self):
        assert sha((self.data / "w12_cohort_120.csv").read_bytes()) == COHORT
        assert sha((self.data / "w12_protocol.json").read_bytes()) == PROTOCOL
        assert self.load("protocol")["cohort_sha256"] == self.source["cohort_sha256"] == COHORT
        assert self.ids == [f"p{i:03d}" for i in range(1, 121)] and len(self.active) == 40
        for f in ("sid", "cid", "sha256", "inchikey_pH74"):
            assert len({v[f] for v in self.panel.values()}) == 120
        assert len({v["inchikey_pH74"][:14] for v in self.panel.values()}) == 120
        assert self.ids == sorted(self.ids, key=lambda k: sha("12012|order|" + self.panel[k]["sid"]))
        check = self.load("identity_check")
        assert sha(json.dumps([check["block_flat"], check["block_sids"]])) == self.source["block_sha256"]
        bl = set(check["block_neutral_parent"])
        assert len({v["parent"] for v in check["records"]}) == 120
        records = unique(check["records"])
        assert list(records) == self.ids
        w10 = self.data.parent / "codex_w10" / "w10_litpcba_and_tdc_hygiene.json"
        if w10.is_file():
            assert sha(w10.read_bytes()) == self.source["files"]["w10.json"]
            banned = {
                sid
                for t in json.loads(w10.read_bytes())["lit"].values()
                for g in t["opposite_labels"].values()
                for rows in g.values()
                for _, sid, _, _ in rows
            }
            assert banned == set(check["block_sids"])
        self.screen = self.archive("screen")
        assay = {}
        for f in self.screen.namelist():
            if f.startswith("assay/"):
                for v in csv.DictReader(io.StringIO(self.screen.read(f).decode())):
                    if v["PUBCHEM_SID"]:
                        assay.setdefault(v["PUBCHEM_SID"], []).append(v)
        for k, r in self.panel.items():
            sid = r["sid"]
            assert r["target"] == "PKM2" and r["aid"] == "1631"
            assert sid not in check["block_sids"] and records[k]["parent"] not in bl
            assert r["active"] in {"0", "1"} and r["spin_multiplicity"] == "1"
            assert r["sha256"] == sha(r["smiles_pH74"])
            line = records[k]["source_line"]
            assert sha(line) == r["source_line_sha256"] and line.split() == [r["source_smiles"], sid]
            [a] = assay[sid]
            assert a == self.source["public_assay"][sid] and a["PUBCHEM_CID"] == r["cid"]
            assert (
                a["PUBCHEM_ACTIVITY_OUTCOME"]
                == r["assay_outcome"]
                == ("Active" if k in self.active else "Inactive")
            )
            assert a["Phenotype"] == r["phenotype"] == ("Activator" if k in self.active else "Inactive")
        receptor = self.load("receptor")
        assert (
            receptor["pdb"] == "5X1V" and receptor["chains"] == "AB" and len(receptor["sequence"]) == 518
        )
        assert sha(self.screen.read("receptor/5X1V.pdb")) == self.source["files"]["5X1V.pdb"]
        for name, digest in receptor["sha256"].items():
            assert sha(self.screen.read("receptor/" + name)) == digest
        fold = self.load("boltz_preflight")
        assert sha(self.screen.read("receptor/dimer.pdb")) == fold["template_sha256"]
        assert all(v["input"] == self.panel[k]["smiles_pH74"] for k, v in fold["cases"].items())
        return dict(
            target="PKM2",
            pdb="5X1V",
            chains="AB",
            aid=1631,
            n=120,
            TP=40,
            inactive=80,
            cohort_sha256=COHORT,
            protocol_sha256=PROTOCOL,
            md_amendment_sha256=sha((self.data / "w12_md_amendment.json").read_bytes()),
            source_lines_by_label=self.source["scan"],
            unique_deposited_CID=120,
            blocked_SIDs=len(check["block_sids"]),
            blocked_flat=len(check["block_flat"]),
            blocked_parents=len(bl),
            collisions=0,
            TDC_witness_crosscheck=check["w10_TDC_witness_check"],
            partial_curve_active=sum(
                a["Curve_Description"].startswith("Partial")
                for a in self.source["public_assay"].values()
            ),
            formal_charge_counts=dict(sorted(Counter(map(str, self.q.values())).items())),
            nonneutral=sum(q != 0 for q in self.q.values()),
            molecules_with_tetra=sum(int(r["tetra"]) > 0 for r in self.panel.values()),
            molecules_with_EZ=sum(int(r["ez"]) > 0 for r in self.panel.values()),
            tetra_centers=sum(int(r["tetra"]) for r in self.panel.values()),
            EZ_bonds=sum(int(r["ez"]) for r in self.panel.values()),
            macro_ge12=sum(int(r["max_ring"]) >= 12 for r in self.panel.values()),
            boltz_native_charge_change=sum(v["charge_changed"] for v in fold["cases"].values()),
        )

    # Verify monotonic counters and disjoint windows before summing time or energy.
    def meters(self):
        jobs = []
        for f in sorted(self.raw.namelist()):
            if not f.startswith("meters/") or not f.endswith(".json"):
                continue
            m = json.loads(self.raw.read(f))
            tag = m["tag"]
            assert f == "meters/" + tag + ".json" and m["exit"] == 0 and not m["poll_errors"]
            sample = json.loads(gzip.decompress(self.raw.read(f + ".gz")))
            polls, mps = sample["polls"], sample["mps_t_servers_clients"]
            assert len(polls) == m["samples"] and polls
            assert 0 <= polls[0][0] < polls[-1][0] <= m["elapsed_s"]
            assert m["initial_mJ"] <= polls[0][1] <= polls[-1][1] <= m["final_mJ"]
            assert all(a[0] < b[0] and a[1] <= b[1] for a, b in zip(polls, polls[1:]))
            assert all(x[2] > 0 for x in polls)
            assert max(x[4] for x in polls) == m["max_compute_processes"] >= 1
            assert max(x[3] for x in polls) == m["peak_memory_MiB"]
            close(max(x[2] for x in polls) / 1000, m["peak_W"])
            assert m["mps"] == bool(mps)
            assert max((x[2] for x in mps), default=0) == m["max_mps_clients"]
            if tag.startswith("s1_C"):
                assert m["max_mps_clients"] == 4
            if not m["mps"]:
                assert m["max_compute_processes"] == 1
            wh = (m["final_mJ"] - m["initial_mJ"]) / 3_600_000
            assert wh > 0
            close(m["energy_Wh"], wh, 1e-12)
            close(m["mean_W"], wh * 3600 / m["elapsed_s"])
            # Diagnostic quadrature only. Cumulative counters determine reported Wh.
            covered = math.fsum((b[0] - a[0]) * (a[2] + b[2]) / 2 for a, b in zip(polls, polls[1:]))
            estimated = (
                polls[0][0] * polls[0][2] + covered + (m["elapsed_s"] - polls[-1][0]) * polls[-1][2]
            ) / 3_600_000
            used = bool(re.fullmatch(r"s1_[ABC][123]|s[2-5]_[ABC]", tag))
            jobs.append(
                dict(
                    **m,
                    primary=used,
                    forward=used and not re.fullmatch(r"s1_[ABC][23]", tag),
                    power_integral_Wh=estimated,
                    power_minus_counter_pct=100 * (estimated / wh - 1),
                    max_sample_gap_s=max(b[0] - a[0] for a, b in zip(polls, polls[1:])),
                )
            )
        jobs.sort(key=lambda j: j["started"])
        assert len({(j["device"], j["driver"]) for j in jobs}) == 1

        def timestamp(j):
            return dt.datetime.fromisoformat(j["started"]).timestamp()

        for a, b in zip(jobs, jobs[1:]):
            assert timestamp(a) + a["elapsed_s"] <= timestamp(b), (a["tag"], b["tag"])
            assert a["final_mJ"] <= b["initial_mJ"]
        assert [
            j["tag"][3:] for j in jobs if j["tag"].startswith("s1_")
        ] == "A1 B1 C1 B2 C2 A2 C3 A3 B3".split()
        self.jobs = {j["tag"]: j for j in jobs}
        self.ledger = jobs

    def cost(self, *tags):
        jobs = [self.jobs[name] for name in tags]
        return dict(
            wall_s=math.fsum(j["elapsed_s"] for j in jobs),
            NVML_Wh=sum(j["final_mJ"] - j["initial_mJ"] for j in jobs) / 3_600_000,
            jobs=list(tags),
        )

    def s1(self):
        audit = self.load("pose_audit")
        self.pose = audit
        self.s1_raw = {}
        summaries = {}
        for s in STACKS:
            trials, orders = [], []
            for n in (1, 2, 3):
                label = s + str(n)
                d = self.load("s1_" + label)
                assert d["cohort_sha256"] == COHORT and d["stack"] == s and d["replicate"] == n
                assert d["unidock_sha256"] == self.version["executables"]["UD"]["sha256"]
                assert d["omp"] == (6 if s == "A" else 1) and len(d["calls"]) == 4
                assert [name for c in d["calls"] for name in c["files"]] == [
                    k + ".pdbqt" for k in self.ids
                ]
                assert all(c["exit"] == 0 and len(c["files"]) == 30 for c in d["calls"])
                folder = "s1/" + label + "/"
                current = unique(d["rows"])
                assert list(current) == self.ids
                self.s1_raw[label] = current
                score = {}
                for k, v in current.items():
                    assert v["minimization_rc"] == 0
                    assert sha(self.screen.read(folder + k + ".pdbqt")) == v["input_sha256"]
                    stem = folder + "poses/" + k
                    qt = self.screen.read(stem + ".pdbqt")
                    all_qt = self.screen.read(stem + "_out.pdbqt")
                    assert (
                        all_qt.startswith(b"MODEL 1\n" + qt + b"ENDMDL")
                        and all_qt.count(b"ENDMDL") == v["models"]
                    )
                    assert sha(qt) == v["pose_sha256"]
                    score[k] = float(re.search(rb"REMARK VINA RESULT:\s+([-\d.]+)", qt)[1])
                    assert score[k] == v["score"] and math.isfinite(score[k])
                    if s != "A":
                        assert sha(self.screen.read(stem + ".sdf")) == v["sdf_sha256"]
                        assert not v["n_closure_pseudoatoms"]
                    if s == "C":
                        g = v["guard"]
                        assert (
                            g["graph_pass"] and g["failed"] == audit[s][k]["replicates"][n - 1]["failed"]
                        )
                order = ranking(score, high=False)
                orders.append(order)
                trial = dict(
                    replicate=n,
                    **self.cost("s1_" + label),
                    top24=self.hit(order[:24]),
                    prep_s=d["preparation_s"],
                    dock_s=d["docking_s"],
                    export_s=d["export_s"],
                    tied_values=len(score) - len(set(score.values())),
                )
                for p in (1, 5, 20):
                    cut = math.ceil(len(order) * p / 100)
                    tp = len(self.active.intersection(order[:cut]))
                    trial[f"EF{p}"] = tp * len(order) / (cut * len(self.active))
                    trial[f"TP{cut}"] = tp
                    trial[f"tie_at_{cut}"] = score[order[cut - 1]] == score[order[cut]]
                trials.append(trial)
                for i, k in enumerate(order, 1):
                    row = self.path[s, k]
                    row[f"s1_r{n}_kcal_mol"] = score[k]
                    row[f"s1_r{n}_rank"] = i
                    row[f"s1_r{n}_pose_sha256"] = current[k]["pose_sha256"]
            pairs = [
                dict(repeats=[i + 1, j + 1], **compare(orders[i], orders[j], 24))
                for i, j in it.combinations(range(3), 2)
            ]
            self.orders[1, s] = orders[0]
            tops = [set(o[:24]) for o in orders]
            switches = set.union(*tops) - set.intersection(*tops)
            shifts = set()
            bad_geometry = set()
            stereo = set()
            extra = set()
            for k in self.ids:
                tests = audit[s][k]["replicates"]
                assert len(tests) == 3
                rmsd = audit[s][k]["heavy_rmsd_A"]
                assert len(rmsd) == 3 and min(rmsd) >= 0
                if max(rmsd) > 2:
                    shifts.add(k)
                if any(r["max_bond_excess_A"] > 0.25 for r in tests):
                    bad_geometry.add(k)
                if any(r["stereo_error"] for r in tests):
                    stereo.add(k)
                if any(r["smiles_differs"] and not r["stereo_error"] for r in tests):
                    extra.add(k)
                self.path[s, k].update(
                    s1_max_pair_RMSD_A=max(rmsd),
                    s1_top24_switch=k in switches,
                    s1_max_bond_excess_A=max(r["max_bond_excess_A"] for r in tests),
                    s1_flag_any=any(r["failed"] for r in tests),
                    s1_top24=k in tops[0],
                    s1_to_s2=True,
                    s1_pose_lattice_sha256=tests[0]["lattice_sha256"],
                )
            issue = per_id(
                self.ids,
                top24_switch=switches,
                pose_shift_gt2A=shifts,
                bond_excess_gt_0p25A=bad_geometry,
                defined_stereo_loss=stereo,
            )
            self.violations[1, s] = issue
            self.handoffs[1, s] = self.ids
            summaries[s] = dict(
                trials=trials,
                replicate_pairs=pairs,
                mean_top24_jaccard=stats.fmean(x["jaccard"] for x in pairs),
                n_closure_inputs=sum(
                    bool(v["n_closure_pseudoatoms"]) for v in self.s1_raw[s + "1"].values()
                ),
                unspecified_stereo_assigned=sorted(extra),
                max_pair_RMSD_A=max(self.path[s, k]["s1_max_pair_RMSD_A"] for k in self.ids),
                tested_poses=360,
                primary_replicate=1,
                all_to_rescoring=True,
            )
        self.controls["s1_first_replicate"] = {
            s + t: compare(self.orders[1, s], self.orders[1, t], 24) for s, t in PAIRS
        }
        return summaries

    def s2(self):
        data = {name: self.load("s2_" + name) for name in S2_JOBS}
        rows = {name: unique(v["rows"]) for name, v in data.items()}
        raw_rec = self.load("receptor_control")
        assert raw_rec["corrected_charge"] == raw_rec["amber_charge"] == 4
        assert raw_rec["raw_charge"] - sum(raw_rec["corrections"].values()) == 4
        scores, report = {}, {}
        for name, d in data.items():
            s, source = d["stack"], d["s1_source"]
            assert s == ("B" if name == "matched" else name) and source == (
                "A" if name == "matched" else name
            )
            assert list(rows[name]) == self.ids
            [call] = d["calls"]
            assert call["n_scores"] == call["n_sdf"] == call["n"] == 120 and call["exit"] == 0
            seq = rows[name]
            eligible = {}
            scores[name] = {}
            alternative = unique(raw_rec["paired_raw"][name])
            for k, v in seq.items():
                prev = self.s1_raw[source + "1"][k]
                assert v["pose_sha256"] == prev["pose_sha256"]
                assert (
                    sha(self.screen.read("s2/" + name + "/" + k + ".scored.sdf")) == v["output_sha256"]
                )
                if name == "A":
                    block = self.screen.read("s2/A/" + k + ".pdb")
                    assert b"CONECT" not in block and sha(block) == v["ifp_file_sha256"]
                    if v["route"] == "pdbqt":
                        assert v["input_sha256"] == v["pose_sha256"]
                    else:
                        assert prev["n_closure_pseudoatoms"] and v["route"] == "sdf"
                        assert sha(self.screen.read("s2/A/" + k + ".sdf")) == v["input_sha256"]
                    assert v["guard"] is None
                else:
                    g = v["guard"]
                    assert g["graph_pass"] and g["charge_pass"] and g["lattice_pass"]
                    expected = (
                        sha(self.screen.read("s2/matched/" + k + ".sdf"))
                        if name == "matched"
                        else prev["sdf_sha256"]
                    )
                    assert expected == v["ifp_file_sha256"] == v["input_sha256"]
                assert v["ifp"] == sorted(set(v["ifp"]))
                eligible[k] = bool(v["ifp"]) and not (v["guard"] or {}).get("failed", False)
                assert eligible[k] == v["eligible"]
                assert (alternative[k]["ifp"] != v["ifp"]) == alternative[k]["changed"]
                assert (alternative[k]["eligible"] != v["eligible"]) == alternative[k][
                    "eligibility_change"
                ]
                scores[name][k] = v["CNNscore"]
                assert 0 <= v["CNNscore"] <= 1 and math.isfinite(v["CNNaffinity"])
            order = ranking(scores[name], eligible=eligible)
            self.orders[2, name] = order
            assert order[:24] == d["next_ids"] and all(eligible[k] for k in order[:24])
            assert all(seq[k]["rank"] == i for i, k in enumerate(order, 1))
            self.handoffs[2, name] = order[:24]
            report[name] = dict(
                completed=len(seq),
                eligible=sum(eligible.values()),
                top24=self.hit(order[:24]),
                route_counts=dict(Counter(v["route"] for v in seq.values())),
                guard_flags=sorted(k for k, v in seq.items() if (v["guard"] or {}).get("failed")),
                gnina_s=d["gnina_s"],
                ifp_and_guard_s=d["ifp_and_guard_s"],
                gnina_warnings=call["warnings"],
                score_ties=len(order) - len(set(scores[name].values())),
                empty_IFP=sum(not v["ifp"] for v in seq.values()),
                raw_receptor_changed_IFP=sum(v["changed"] for v in alternative.values()),
                raw_receptor_changed_eligibility=sum(
                    v["eligibility_change"] for v in alternative.values()
                ),
            )
            if name == "matched":
                continue
            diag = self.pose[s]
            for k, v in seq.items():
                a = diag[k]
                ifp, gn = a["ifp_graph"], a["gnina_export"]
                ref = rows["matched"][k] if s == "A" else v
                assert (
                    ref["pose_sha256"] == v["pose_sha256"]
                    and ifp["lattice_identical"]
                    and gn["lattice_identical"]
                )
                assert sha(json.dumps(ref["ifp"])) == a["reference_ifp_sha256"]
                assert ifp["formal_charge"] == v["ifp_charge"]
                assert ifp["charge_preserved"] == (v["ifp_charge"] == self.q[k])
                observed, expected = set(v["ifp"]), set(ref["ifp"])
                hb = lambda bits: {bit for bit in bits if bit.split("|")[-1] in HB}
                assert (
                    sorted(expected - observed) == a["ifp_lost"]
                    and sorted(observed - expected) == a["ifp_gained"]
                )
                assert (
                    sorted(hb(expected - observed)) == a["hb_lost"]
                    and sorted(hb(observed - expected)) == a["hb_gained"]
                )
                assert sorted(hb(expected & observed)) == a["hb_shared"]
                assert bool((v["guard"] or {}).get("failed")) == a["guard_flag"]
                self.path[s, k].update(
                    s2_route=v["route"],
                    s2_input_sha256=v["input_sha256"],
                    s2_CNNscore=v["CNNscore"],
                    s2_CNNaffinity=v["CNNaffinity"],
                    s2_rank=v["rank"],
                    s2_eligible=eligible[k],
                    s2_flag=a["guard_flag"],
                    s2_IFP_bits=len(v["ifp"]),
                    s2_IFP_charge=v["ifp_charge"],
                    s2_IFP_atom_charges_ok=ifp["atom_charges_preserved"],
                    s2_IFP_bond_graph_ok=ifp["bonds_preserved"],
                    s2_IFP_bond_order_changes=ifp["order_changes"],
                    s2_output_charge=gn["formal_charge"],
                    s2_output_parsed=gn["parsed"],
                    s2_output_bond_graph_ok=gn.get("bonds_preserved"),
                    s2_HB_lost=len(a["hb_lost"]),
                    s2_HB_retained=len(a["hb_shared"]),
                    s2_HB_new=len(a["hb_gained"]),
                    s2_to_s3=k in order[:24],
                )
                if s == "A":
                    self.path[s, k].update(
                        s2_paired_template_CNNscore=ref["CNNscore"], s2_paired_template_rank=ref["rank"]
                    )

            def mismatch(field, which):
                return [k for k, a in diag.items() if a[field].get(which) is False]

            issue = per_id(
                self.ids,
                IFP_atom_charge=mismatch("ifp_graph", "atom_charges_preserved"),
                IFP_bonds=mismatch("ifp_graph", "bonds_preserved"),
                scored_net_charge=mismatch("gnina_export", "charge_preserved"),
                scored_bonds=mismatch("gnina_export", "bonds_preserved"),
                IFP_HB_difference=[k for k, a in diag.items() if a["hb_lost"] or a["hb_gained"]],
            )
            self.violations[2, s] = issue
            lost, gained, shared = [
                sum(len(a[f]) for a in diag.values()) for f in ("hb_lost", "hb_gained", "hb_shared")
            ]
            report[name].update(
                IFP_net_charge_loss=len(mismatch("ifp_graph", "charge_preserved")),
                IFP_atom_charge_difference=len(mismatch("ifp_graph", "atom_charges_preserved")),
                IFP_bond_difference=len(mismatch("ifp_graph", "bonds_preserved")),
                IFP_bond_order_changes=sum(a["ifp_graph"]["order_changes"] for a in diag.values()),
                IFP_HB_reference=lost + shared,
                IFP_HB_retained=shared,
                IFP_HB_lost=lost,
                IFP_HB_gained=gained,
                IFP_HB_retention=percent(shared, shared + lost),
                IFP_reference="same-pose explicit-H template"
                if s == "A"
                else "explicit-H baseline itself",
                scored_net_charge_loss=len(mismatch("gnina_export", "charge_preserved")),
                scored_sanitize_failed=len(mismatch("gnina_export", "parsed")),
                scored_bond_difference_parseable=len(mismatch("gnina_export", "bonds_preserved")),
                scored_bond_order_changes=sum(
                    a["gnina_export"].get("order_changes", 0) for a in diag.values()
                ),
            )
        for s, t in [*PAIRS, ("A", "matched"), ("matched", "B")]:
            self.controls["s2_" + s + "_vs_" + t] = dict(
                routed=compare(self.orders[2, s], self.orders[2, t], 24),
                scores_only=compare(ranking(scores[s]), ranking(scores[t]), 24),
                score_difference=error_summary([scores[s][k] - scores[t][k] for k in self.ids]),
                identical_pose_files=sum(
                    rows[s][k]["pose_sha256"] == rows[t][k]["pose_sha256"] for k in self.ids
                ),
                identical_IFP=sum(rows[s][k]["ifp"] == rows[t][k]["ifp"] for k in self.ids),
            )
        self.controls["s2_template_on_A"] = report.pop("matched")
        assert self.handoffs[2, "B"] == self.handoffs[2, "C"]
        return report

    def ablation(self):
        heavy = unique(self.load("H_ablation"))
        a = unique(self.load("s2_A")["rows"])
        b = unique(self.load("s2_matched")["rows"])
        assert list(heavy) == self.ids
        bits = {}
        for k, v in heavy.items():
            assert v["source_pose_sha256"] == b[k]["pose_sha256"] == a[k]["pose_sha256"]
            assert all(
                v["graph"][f] for f in ("atom_charges_preserved", "bonds_preserved", "lattice_identical")
            )
            bits[k] = [set(b[k]["ifp"]), set(v["template_heavy"]), set(a[k]["ifp"])]

        def group(items):
            return dict(sorted(Counter(bit.split("|")[-1] for bit in items).items()))

        def delta(i, j):
            return dict(
                lost=group(bit for rows in bits.values() for bit in rows[i] - rows[j]),
                gained=group(bit for rows in bits.values() for bit in rows[j] - rows[i]),
                changed_cases=sum(r[i] != r[j] for r in bits.values()),
            )

        self.controls["s2_sequential_ablation"] = dict(
            n=len(bits),
            same_heavy_coordinates=True,
            remove_H_only=delta(0, 1),
            replace_heavy_graph_with_PDB=delta(1, 2),
            both=delta(0, 2),
        )

    def fold_attempt(self, v, folds):
        k, s, c = v["id"], v["stack"], v["cycle"]
        base = f"{v['job']}/round{c}/{k}/"
        ligand = v["ligand"]
        struc, aff = v["structure"], v["affinity"]
        j = aff["selected"]
        assert ligand["expected_smiles"] == self.panel[k]["smiles_pH74"]
        assert ligand["charge_changed"] == (ligand["model_charge"] != self.q[k])
        assert ligand["exact_graph"] == (ligand["model_smiles"] == ligand["expected_smiles"])
        assert v["boltz"] == "2.2.1" and 0 <= v["cif_max_delta_A"] < 0.001
        for name, key in (
            ("input.yaml", "yaml"),
            ("model.cif", "model"),
            ("lig.sdf", "ligand"),
            ("protein.pdb", "protein"),
        ):
            assert sha(folds.read(base + name)) == v[key + "_sha256"]
        spec = json.loads(folds.read(base + "input.yaml"))
        assert spec["sequences"][1]["ligand"]["smiles"] == ligand["expected_smiles"]
        assert spec["sequences"][0]["protein"]["sequence"] == self.load("receptor")["sequence"]
        assert struc["steering"]["fk_steering"] == (s == "B") and not aff["steering"]["fk_steering"]
        assert (struc["draws"], aff["draws"], struc["steps"], aff["steps"]) == (1, 5, 200, 200)
        assert len(v["heads"]) == 2 and aff["both_heads_match"]
        assert [aff["source_indices"][i] for i in aff["ligand_indices"]] == struc["ligand_indices"]
        assert aff["iptm"][j] == max(aff["iptm"]) and struc["selected"] == 0
        for phase in ("structure", "affinity"):
            p = v[phase]
            if s != "A":
                assert p["seed"] == int(sha(f"12012|{k}|{phase}|{c}")[:8], 16) % (2**31 - 1)
                assert sum(p["ref_charge"]) == self.q[k] and ligand["exact_graph"]
            else:
                assert p["seed"] is None
            if s == "B":
                assert (
                    p["deterministic_algorithms"]
                    and p["matmul"] == "highest"
                    and not p["autocast"]
                    and not p["kernels"]
                )
            assert len(p["probes"]) == len(p["pb"]) == len(p["draw_sha256"]) == p["draws"]
            for probe, pb in zip(p["probes"], p["pb"]):
                assert pb["tests"] and pb["dock_pass"] == all(t is True for t in pb["tests"].values())
                assert probe["stereo_error"] == bool(probe["changes"])
                assert probe["expected"] == ligand["model_labels"]
                assert probe["failed"] == bool(
                    probe["stereo_error"]
                    or probe["key_differs"]
                    or probe["smiles_differs"]
                    or probe["max_bond_excess_A"] > 0.25
                )
        assert struc["retry"] == (s == "C" and struc["initial_probe"]["failed"])
        if struc["retry"]:
            assert (
                struc["retry_steering"]["fk_steering"]
                and struc["retry_steering"]["physical_guidance_update"]
            )
            assert struc["retry_seed"] == int(sha(f"12012|{k}|guided|{c}")[:8], 16) % (2**31 - 1)
        else:
            assert struc["initial_xyz_sha256"] == struc["draw_sha256"][0]
        for head in v["heads"]:
            assert head["native_xyz_sha256"] == aff["draw_sha256"][j]
            if s != "A":
                assert head["locked_xyz_sha256"] == aff["source_xyz_sha256"]
        for mode in ["native"] if s == "A" else ["native", "locked"]:
            for f in ("probability", "value"):
                close(stats.fmean(h[mode][f] for h in v["heads"]), v[mode][f])
        close(v["native"]["probability"], v["reported"]["affinity_probability_binary"], 1e-6)
        close(v["native"]["value"], v["reported"]["affinity_pred_value"], 1e-6)
        assert v["chosen_mode"] == ("native" if s == "A" else "locked")
        close(v["score"], v[v["chosen_mode"]]["probability"])
        assert v["pb_pass"] == struc["pb"][0]["dock_pass"]
        assert v["guard_pass"] == (ligand["exact_graph"] and not v["handoff_check"]["failed"])
        assert v["eligible"] == (v["pb_pass"] if s == "A" else v["guard_pass"])

    @staticmethod
    def stereo_stats(tests):
        """Keep the denominator of specified molecules and the complete draw denominator."""
        coded = [p for p, _ in tests if p["expected"]]
        n_bad = sum(p["stereo_error"] for p, _ in tests)
        n_pb = sum(b["dock_pass"] for _, b in tests)
        blind = sum(p["stereo_error"] and b["dock_pass"] for p, b in tests)
        changes = [(key, change) for p, _ in tests for key, change in p["changes"].items()]
        return dict(
            n=len(tests),
            with_specified_labels=len(coded),
            stereo_errors=n_bad,
            rate_all=percent(n_bad, len(tests)),
            rate_specified=percent(n_bad, len(coded)),
            inversions=sum(p["inverted"] for p, _ in tests),
            n_defined_sites=sum(len(p["expected"]) for p, _ in tests),
            tetra_sites_changed=sum(k.startswith("a") for k, _ in changes),
            bond_sites_changed=sum(k.startswith("b") for k, _ in changes),
            labels_lost=sum(y is None for _, (_, y) in changes),
            broader_guard_fail=sum(p["failed"] for p, _ in tests),
            PB_dock_pass=n_pb,
            PB_stereo_false_pass=blind,
            PB_false_pass_fraction_among_errors=percent(blind, n_bad),
            PB_false_pass_fraction_among_passes=percent(blind, n_pb),
            PB_pass_with_any_geometry_flag=sum(p["failed"] and b["dock_pass"] for p, b in tests),
        )

    def cofold_output(self, job, d):
        s, source = d["stack"], d["S2"]
        incoming = d["input_ids"]
        assert (job, s, source) == (d["job"], job[0], "B" if job == "A_common" else job)
        assert sha(self.raw.read("w12_s2_" + source + ".json")) == d["s2_sha256"]
        assert incoming == self.handoffs[2, source] and len(incoming) == 24
        todo = incoming
        output = {}
        for cycle, g in it.groupby(d["attempts"], key=lambda a: a["cycle"]):
            batch = unique(list(g))
            assert list(batch) == todo and (cycle == 0 or len(todo) > 12)
            assert all(v["stack"] == s and v["job"] == job for v in batch.values())
            output.update(batch)
            todo = [k for k in incoming if not output[k]["eligible"]]
        assert len(todo) <= 12
        assert d["chosen_cycle"] == {k: v["cycle"] for k, v in output.items()}
        eligible = {k: v["eligible"] for k, v in output.items()}
        order = ranking({k: v["score"] for k, v in output.items()}, eligible=eligible)
        assert order == d["rank_order"] and order[:12] == d["next_ids"]
        assert all(eligible[k] for k in order[:12])
        self.handoffs[3, job] = order[:12]
        self.orders[3, job] = order
        self.fold_results[job] = output

        def chosen(v):
            return v["affinity"]["probes"][v["affinity"]["selected"]]

        issue = per_id(
            incoming,
            changed_microstate=[
                k for k, v in output.items() if v["eligible"] and not v["ligand"]["exact_graph"]
            ],
            structure=[k for k, v in output.items() if v["eligible"] and v["handoff_check"]["failed"]],
            native_affinity_used=[
                k for k, v in output.items() if s == "A" and v["eligible"] and chosen(v)["failed"]
            ],
        )
        self.violations[3, job] = issue
        for v in d["attempts"]:
            k = v["id"]
            final = v is output[k]
            a, b = v["structure"], v["affinity"]
            j = b["selected"]
            row = dict(
                job=job,
                id=k,
                sid=self.panel[k]["sid"],
                active=int(k in self.active),
                cycle=v["cycle"],
                decision_attempt=final,
                folder_position=a["position"],
                charge_expected=self.q[k],
                charge_model=v["ligand"]["model_charge"],
                structure_initial_flag=a["initial_probe"]["failed"],
                guided_retry=a["retry"],
                structure_stereo_error=a["probes"][0]["stereo_error"],
                structure_PB=a["pb"][0]["dock_pass"],
                structure_identity=v["guard_pass"],
                structure_sha256=a["draw_sha256"][0],
                ligand_sha256=v["ligand_sha256"],
                protein_sha256=v["protein_sha256"],
                affinity_selected_index=j,
                affinity_native_error=chosen(v)["stereo_error"],
                affinity_PB=b["pb"][j]["dock_pass"],
                affinity_native_flag=chosen(v)["failed"],
                affinity_draw_errors=sum(x["stereo_error"] for x in b["probes"]),
                native_rmsd_A=b["pb"][j]["ligand_fit_rmsd_A"],
                native_xyz_sha256=b["draw_sha256"][j],
                crop_sha256=b["source_xyz_sha256"],
                locked_xyz_sha256=v["heads"][0].get("locked_xyz_sha256"),
                native_probability=v["native"]["probability"],
                locked_probability=v.get("locked", {}).get("probability"),
                mode=v["chosen_mode"],
                score=v["score"],
                eligible=v["eligible"],
                rank=order.index(k) + 1 if final else None,
                advance=final and k in order[:12],
                violation=final and k in issue["silent_ids"],
            )
            self.fold_table.append(row)
            if job == s and final:
                p = self.path[s, k]
                p.update(
                    s3_attempts=v["cycle"] + 1,
                    s3_guided_retry=a["retry"],
                    s3_model_charge=row["charge_model"],
                    s3_structure_stereo_error=row["structure_stereo_error"],
                    s3_structure_pass_PB=row["structure_PB"],
                    s3_guard_pass=v["guard_pass"],
                    s3_native_affinity_stereo_error=row["affinity_native_error"],
                    s3_native_affinity_pass_PB=row["affinity_PB"],
                    s3_score=v["score"],
                    s3_mode=v["chosen_mode"],
                    s3_eligible=v["eligible"],
                    s3_rank=row["rank"],
                    s3_to_s4=row["advance"],
                    s3_ligand_sha256=v["ligand_sha256"],
                    s3_protein_sha256=v["protein_sha256"],
                )
        vals = list(output.values())
        aa = [v["affinity"] for v in vals]
        native_errors = [p for p in aa if p["probes"][p["selected"]]["stereo_error"]]
        native_rmsd = [p["pb"][p["selected"]]["ligand_fit_rmsd_A"] for p in aa]
        native = ranking({k: v["native"]["probability"] for k, v in output.items()}, eligible=eligible)
        err = error_summary([v["score"] - v["native"]["probability"] for v in vals])
        result = dict(
            n=24,
            top12=self.hit(order[:12]),
            eligible=sum(eligible.values()),
            attempts=len(d["attempts"]),
            extra_attempts=len(d["attempts"]) - 24,
            initial_structure_flags=sum(
                v["structure"]["initial_probe"]["failed"] for v in d["attempts"]
            ),
            initial_structure_stereo_errors=sum(
                v["structure"]["initial_probe"]["stereo_error"] for v in d["attempts"]
            ),
            guided_retries=sum(v["structure"]["retry"] for v in d["attempts"]),
            resampled_ids=sorted(k for k, v in output.items() if v["cycle"] > 0),
            guided_calls=sum(s == "B" or v["structure"]["retry"] for v in d["attempts"]),
            changed_charge=sum(v["ligand"]["charge_changed"] for v in vals),
            unequal_graph=sum(not v["ligand"]["exact_graph"] for v in vals),
            PB_pass_identity_flag=sum(v["pb_pass"] and not v["guard_pass"] for v in vals),
            structure=self.stereo_stats(
                [(v["structure"]["probes"][0], v["structure"]["pb"][0]) for v in vals]
            ),
            native_affinity_selected=self.stereo_stats(
                [(p["probes"][p["selected"]], p["pb"][p["selected"]]) for p in aa]
            ),
            native_affinity_all=self.stereo_stats(
                [(q, b) for p in aa for q, b in zip(p["probes"], p["pb"])]
            ),
            native_affinity_different_xyz=sum(
                p["source_xyz_sha256"] != p["draw_sha256"][p["selected"]] for p in aa
            ),
            native_median_ligand_RMSD_A=stats.median(native_rmsd),
            native_max_ligand_RMSD_A=max(native_rmsd),
            native_ligand_RMSD_gt2A=sum(x > 2 for x in native_rmsd),
            selected_native_stereo_errors_used=len(native_errors) if s == "A" else 0,
            locked_heads=sum("locked" in h for v in vals for h in v["heads"]),
            accepted_stereo_errors_at_scored_geometry=sum(
                v["eligible"]
                and (chosen(v) if s == "A" else v["structure"]["probes"][0])["stereo_error"]
                for v in vals
            ),
            used_vs_native_probability=err,
            used_vs_native_rank=compare(order, native, 12),
            native_top12_same_gate=self.hit(native[:12]),
            silent_advanced=sum(k in issue["silent_ids"] for k in order[:12]),
            PB_rejects_in_top12=[k for k in order[:12] if not output[k]["pb_pass"]],
            stereo_errors_in_top12_structure=[
                k for k in order[:12] if output[k]["handoff_check"]["stereo_error"]
            ],
            native_stereo_errors_in_top12=[k for k in order[:12] if chosen(output[k])["stereo_error"]],
        )
        return result

    def s3(self):
        folds = self.archive("folds")
        self.fold_results = {}
        report = {}
        for job in S3_JOBS:
            d = self.load("s3_" + job)
            for v in d["attempts"]:
                self.fold_attempt(v, folds)
            report[job] = self.cofold_output(job, d)
        initial = self.load("initial_dock")
        attempts = self.load("s3_C")["attempts"]
        assert len(initial) == len(attempts)
        tests = []
        for v, t in zip(initial, attempts):
            p = t["structure"]
            assert v["id"] == t["id"] and v["cycle"] == t["cycle"] and v["retry"] == p["retry"]
            assert v["draw"] == p["initial_xyz_sha256"]
            assert v["pb"]["dock_pass"] == all(value is True for value in v["pb"]["tests"].values())
            if not v["retry"]:
                assert v["pb"] == p["pb"][0]
            tests.append((p["initial_probe"], v["pb"]))
        report["C"]["before_selective_guidance"] = self.stereo_stats(tests)
        self.controls["s3_common_24"] = dict(
            input=self.handoffs[2, "B"],
            source={"A": "A_common", "B": "B", "C": "C"},
            A=report.pop("A_common"),
            A_violations=self.violations[3, "A_common"],
            ranks={
                s + t: compare(self.orders[3, "A_common" if s == "A" else s], self.orders[3, t], 12)
                for s, t in PAIRS
            },
        )
        return report

    def locations(self):
        """Post hoc pocket diagnostic. It never changes the declared ranking."""
        loc = self.load("pocket_location")
        pocket = {k for site in loc["reference"].values() for k in site["pocket5A"]}
        self.reference_pocket = pocket
        info = {}
        for job, rows in loc["cases"].items():
            assert rows.keys() == self.fold_results[job].keys()
            for k, v in rows.items():
                for c, site in loc["reference"].items():
                    close(math.dist(site["center"], v["ligand_centroid_A"]), v["distance_A"][c])
                close(min(v["distance_A"].values()), v["nearest_A"])
                assert set(v["crystal_contact_overlap"]) == pocket & set(v["contact5A"])
                dock = v["docking"]
                stack = "B" if job == "A_common" else job
                assert dock["pose_sha256"] == self.s1_raw[stack + "1"][k]["pose_sha256"]
                assert set(dock["crystal_contact_overlap"]) == pocket & set(dock["contact5A"])
                close(
                    math.dist(dock["centroid_A"], v["ligand_centroid_A"]),
                    dock["centroid_displacement_A"],
                )
                if job in STACKS:
                    self.path[job, k].update(
                        s3_nearest_7XX_A=v["nearest_A"],
                        s3_7XX_shared_residues=len(v["crystal_contact_overlap"]),
                    )
                    self.path[job, k].update(
                        s1_7XX_shared_residues=len(dock["crystal_contact_overlap"]),
                        s1_to_s3_centroid_displacement_A=dock["centroid_displacement_A"],
                    )
            info[job] = {}
            for label, keys in [("all", list(rows)), ("to_s4", self.handoffs[3, job])]:
                info[job][label] = dict(
                    n=len(keys),
                    median_nearest_7XX_centroid_A=stats.median(rows[k]["nearest_A"] for k in keys),
                    no_5A_residue_overlap=[k for k in keys if not rows[k]["crystal_contact_overlap"]],
                    docking_no_5A_residue_overlap=[
                        k for k in keys if not rows[k]["docking"]["crystal_contact_overlap"]
                    ],
                    movement_gt10A=[
                        k for k in keys if rows[k]["docking"]["centroid_displacement_A"] > 10
                    ],
                    over_10A=[k for k in keys if rows[k]["nearest_A"] > 10],
                )
        self.controls["s3_cofold_7XX_location"] = info

    def s4(self):
        groups = {}
        for s, t in it.product(STACKS, repeat=2):
            job = s if s == t else s + "_on_" + t
            d = self.load("s4_" + job)
            assert (d["stack"], d["origin"], d["job"]) == (s, t, job)
            assert d["input_ids"] == self.handoffs[3, t] and len(d["input_ids"]) == 12
            assert bool(d["cueq"]) == (s != "B")
            rows = unique(d["rows"])
            assert list(rows) == d["input_ids"]
            groups[s, t] = rows
            for k, v in rows.items():
                fold = self.fold_results[t][k]
                assert v["source_cycle"] == fold["cycle"] and fold["eligible"]
                assert v["source_structure_sha256"] == fold["structure"]["draw_sha256"][0]
                for file in ("ligand", "protein"):
                    assert v["source_" + file + "_sha256"] == fold[file + "_sha256"]
                shell = v["shell"]
                assert shell["waters"] == len(set(shell["selected_tip3p"])) == 300
                assert shell["total_atoms"] == shell["n_ligand"] + 900
                assert shell["min_OO_A"] > 2.2 and shell["min_oxygen_ligand_heavy_A"] >= 2.9
                assert v["charge"] == self.q[k]
                a, w, l = v["terms"]
                assert a["geometry_sha256"] == shell["geometry_sha256"]
                assert [a["n_atoms"], w["n_atoms"], l["n_atoms"]] == [
                    shell["total_atoms"],
                    900,
                    shell["n_ligand"],
                ]
                for term, q in zip(v["terms"], [self.q[k], 0, self.q[k]]):
                    assert term["accumulation_setting"] == "float64"
                    assert term["dtype"] == ("torch.float64" if s == "B" else "torch.float32")
                    assert term["q_expected"] == q and term["q_effective"] == (0 if s == "A" else q)
                    assert term["spin_effective"] == 1 and term["parity_ok"] == (
                        (q - term["q_effective"]) % 2 == 0
                    )
                    close(
                        term["fp64_readout_eV"],
                        term["reference_eV"] + term["embedding_eV"] + term["interaction_eV"],
                    )
                    close(term["used_eV"], term["fp64_readout_eV"] if s == "C" else term["raw_eV"])
                    if s == "B":
                        close(term["raw_eV"], term["fp64_readout_eV"], 1e-7)
                close(d["kcal_per_eV"], 23.06054783061903)
                for score, field in [
                    ("score", "used_eV"),
                    ("raw", "raw_eV"),
                    ("corrected", "fp64_readout_eV"),
                ]:
                    close(v[score], (a[field] - w[field] - l[field]) * d["kcal_per_eV"])
            order = ranking({k: v["score"] for k, v in rows.items()}, high=False)
            assert order[:6] == d["next_ids"] and ranks(order) == {k: v["rank"] for k, v in rows.items()}
            self.orders[4, job] = order
            self.handoffs[4, job] = order[:6]
        self.solvated = groups
        contrasts = {}
        for (s, t), rows in groups.items():
            job = s if s == t else s + "_on_" + t
            ref = groups["B", t]
            wrong_q = []
            parity = []
            spin = []
            errors = {}
            for k, v in rows.items():
                b = ref[k]
                assert v["shell"] == b["shell"]
                assert [e["geometry_sha256"] for e in v["terms"]] == [
                    e["geometry_sha256"] for e in b["terms"]
                ]
                if any(e["q_effective"] != e["q_expected"] for e in v["terms"]):
                    wrong_q.append(k)
                if not all(e["parity_ok"] for e in v["terms"]):
                    parity.append(k)
                if any(e["spin_effective"] != 1 for e in v["terms"]):
                    spin.append(k)
                errors[k] = v["score"] - b["score"]
                a, w, l = v["terms"]
                row = dict(
                    job=job,
                    stack=s,
                    geometry_origin=t,
                    id=k,
                    sid=self.panel[k]["sid"],
                    active=int(k in self.active),
                    n_atoms=v["shell"]["total_atoms"],
                    waters=300,
                    charge_expected=self.q[k],
                    native_accumulation=a["accumulation_setting"],
                    native_energy_dtype=a["dtype"],
                    charge_observed=a["q_effective"],
                    spin_observed=a["spin_effective"],
                    parity_ok=a["parity_ok"],
                    geometry_sha256=a["geometry_sha256"],
                    ligand_sha256=v["source_ligand_sha256"],
                    complex_eV=a["used_eV"],
                    bath_eV=w["used_eV"],
                    ligand_eV=l["used_eV"],
                    raw_interaction_kcal_mol=v["raw"],
                    FP64_readout_kcal_mol=v["corrected"],
                    used_interaction_kcal_mol=v["score"],
                    reference_kcal_mol=b["score"],
                    delta_kcal_mol=errors[k],
                    cluster_delta_eV=a["used_eV"] - b["terms"][0]["used_eV"],
                    rank=v["rank"],
                    reference_rank=b["rank"],
                    top6=v["rank"] <= 6,
                )
                self.mlip_table.append(row)
                if s == t:
                    self.path[s, k].update(
                        s4_geometry_sha256=a["geometry_sha256"],
                        s4_charge=a["q_effective"],
                        s4_parity_ok=a["parity_ok"],
                        s4_atoms=v["shell"]["total_atoms"],
                        s4_interaction_kcal_mol=v["score"],
                        s4_paired_FP64_kcal_mol=b["score"],
                        s4_delta_kcal_mol=errors[k],
                        s4_rank=v["rank"],
                        s4_to_s5=v["rank"] <= 6,
                    )
            issue = per_id(
                list(rows),
                charge_mismatch=wrong_q,
                spin_mismatch=spin,
                parity_failure=parity,
                delta_gt1_kcal_mol=[k for k, x in errors.items() if abs(x) > 1],
            )
            self.violations[4, job] = issue
            reference_job = "B" if t == "B" else "B_on_" + t
            err = error_summary(list(errors.values()))
            err["gt_0p01"] = sum(abs(v) > 0.01 for v in errors.values())
            err["gt_0p1"] = sum(abs(v) > 0.1 for v in errors.values())
            err["gt_1"] = sum(abs(v) > 1 for v in errors.values())
            raw_order = ranking({k: v["raw"] for k, v in rows.items()}, high=False)
            contrasts[job] = dict(
                n=12,
                source=t,
                waters_each=300,
                native_accumulation=a["accumulation_setting"],
                native_energy_dtype=a["dtype"],
                applied_readout="component-wise FP64" if s == "C" else "native",
                atoms_range=[f(v["shell"]["total_atoms"] for v in rows.values()) for f in (min, max)],
                nonneutral=sum(self.q[k] != 0 for k in rows),
                effective_charge_errors=len(wrong_q),
                parity_errors=len(parity),
                reference=reference_job,
                interaction_error_kcal_mol=err,
                neutral_only=error_summary([x for k, x in errors.items() if not self.q[k]]),
                charged_only=error_summary([x for k, x in errors.items() if self.q[k]]),
                total_cluster_error_eV=error_summary(
                    [r["terms"][0]["used_eV"] - ref[k]["terms"][0]["used_eV"] for k, r in rows.items()]
                ),
                ranking_vs_reference=compare(self.orders[4, job], self.orders[4, reference_job], 6),
                raw_vs_reference=compare(raw_order, self.orders[4, reference_job], 6),
                top6=self.hit(self.handoffs[4, job]),
                raw_error_kcal_mol=error_summary([v["raw"] - ref[k]["score"] for k, v in rows.items()]),
                silent_advanced=sum(k in issue["silent_ids"] for k in self.handoffs[4, job]),
            )
        self.controls["s4_same_geometry"] = dict(
            controls={name: v for name, v in contrasts.items() if name not in STACKS},
            matched_B12_jobs=["A_on_B", "B", "C_on_B"],
            by_origin={},
        )
        for t in STACKS:
            raw, ref, correct = (groups[s, t] for s in STACKS)
            ids = list(ref)
            parts = {}
            for k in ids:
                u, v, w = raw[k], correct[k], ref[k]
                terms = [
                    u["raw"] - u["corrected"],
                    u["corrected"] - v["corrected"],
                    v["corrected"] - w["score"],
                ]
                close(sum(terms), u["score"] - w["score"])
                parts[k] = terms
            self.controls["s4_same_geometry"]["by_origin"][t] = dict(
                raw_minus_reduced_at_default_charge=error_summary([x[0] for x in parts.values()]),
                default_minus_correct_charge_after_reduction=error_summary(
                    [x[1] for x in parts.values()]
                ),
                remaining_cuEq_minus_eager=error_summary([x[2] for x in parts.values()]),
                units="kcal/mol",
                deltas_by_id=parts,
            )
        return {s: contrasts[s] for s in STACKS}

    def check_md_input(self, job, st, src, v, pocket, systems, checked):
        k = v["id"]
        folder = job + "/" + k + "/"
        ff, wet, prep, m, run = (v[t] for t in ["ff", "wet", "prep", "setup", "run"])
        s4 = self.solvated[src, src][k]
        assert m["stack"] == st and ff["id"] == k == v["trajectory"]["id"]
        assert (
            ff["source_ligand_sha256"]
            == s4["source_ligand_sha256"]
            == sha(pocket.read(folder + "lig.sdf"))
        )
        assert ff["source_protein_sha256"] == s4["source_protein_sha256"]
        assert (
            ff["n_peptide"] == 1034
            and ff["n_protein"] == 16034
            and ff["protein_heavy_export_max_A"] < 1e-4
        )
        assert ff["source_charge"] == self.q[k] and ff["n_ligand"] == s4["shell"]["n_ligand"]
        assert ff["ff"] == "ff14SB" and ff["ligand_ff"] == "openff-2.3.0.offxml"
        assert wet["n_solute"] == ff["n_ligand"] + ff["n_protein"]
        counts = wet["molecules"]
        assert (
            counts["CL"] - counts["NA"] == 4 + self.q[k]
            and counts["LIG"] == 1
            and counts["system1"] == 2
        )
        assert wet["n_atoms"] == wet["n_solute"] + counts["SOL"] * 3 + counts["NA"] + counts["CL"]
        assert (
            prep["minimization"]["em"]["max_force"] < 1000
            and prep["minimization"]["em"]["potential_kJ_mol"] < 0
        )
        assert prep["minimization"]["relax"]["tpr_sha256"] == wet["relax_input_sha256"]
        for checksum, suffix in [
            (m["em_gro_sha256"], ".gro"),
            (wet["top_sha256"], ".top"),
            (m["md_top_sha256"], ".top"),
        ]:
            member = checksum + suffix
            if member not in checked:
                assert sha(systems.read(member)) == checksum
                checked.add(member)
        assert (m["md_top_sha256"] == wet["top_sha256"]) == (st != "C")
        mbytes = pocket.read(folder + "tpr_masses.json")
        assert sha(mbytes) == m["mass_sha256"]
        mass = json.loads(mbytes)
        assert [len(x) for x in mass] == [8017, ff["n_ligand"], 3, 1, 1]
        assert mass[2] == m["water_mass"] and min(map(min, mass)) == m["min_mass"]
        close(2 * sum(mass[0]) + sum(mass[1]), m["total_mass_solute"], 1e-5)
        close(m["min_mass"], 1.008 if st == "B" else 3.024, 0.002)
        close(sum(mass[2]), 18.016, 0.002)
        mdp = pocket.read(folder + "md.mdp")
        assert sha(mdp) == m["md_mdp_sha256"]
        values = lambda b: dict(l.split(" = ", 1) for l in b.decode().splitlines() if " = " in l)
        opts = values(mdp)
        assert float(opts["gen-temp"]) == 300 and opts["gen-vel"] == "yes" and float(opts["dt"]) == 0.002
        assert int(opts["gen-seed"]) == wet["seed"] == int(sha("12012|md|" + k)[:7], 16)
        assert int(opts["nsteps"]) == 110000 and int(opts["nstxout-compressed"]) == 1000
        assert opts["mass-repartition-factor"] == ("3" if st == "A" else "1")
        if st == "C":
            hmr = values(pocket.read(folder + "mass.mdp"))
            assert (
                hmr["gen-vel"] == "no" and hmr["mass-repartition-factor"] == "3" and m["mass_roundtrip"]
            )
        flags = run["flags"]
        assert ("-tunepme" if st == "A" else "-notunepme") in flags
        for opt in ("-pme", "-nb", "-bonded", "-update"):
            assert flags[flags.index(opt) + 1] == "gpu"
        assert v["trajectory"]["graph_matches_tpr"]
        assert sha(pocket.read(folder + "md_pocket.npz")) == v["trajectory"]["pocket_sha256"]
        thermo = v["trajectory"]["thermo"]
        temperatures = [
            list(map(float, l.split()))
            for l in pocket.read(folder + "md_temp.xvg").decode().splitlines()
            if l.strip()
        ]
        assert temperatures == thermo["temperature"] and len(temperatures) == 1101
        assert all(
            abs(t - 0.2 * i) < 0.001 and math.isfinite(temp) for i, (t, temp) in enumerate(temperatures)
        )
        close(thermo["t0_K"], temperatures[0][1])
        close(thermo["at_2ps_K"], temperatures[10][1])
        close(thermo["final_K"], temperatures[-1][1])
        close(thermo["mean_production_K"], stats.fmean(temp for t, temp in temperatures if t > 20))
        assert not any(thermo["log_warnings"].values())
        settings = m["settings"]
        assert [settings["fourier-n" + c] for c in "xyz"] + [settings["rcoulomb"]] == thermo[
            "initial_grid_cutoff"
        ]
        assert (thermo["initial_grid_cutoff"] == thermo["final_grid_cutoff"]) == thermo["retained"]

    @staticmethod
    def check_frames(tr):
        assert len(tr["frames"]) == tr["frame_count"] == 111
        prod = []
        translated = []
        for i, f in enumerate(tr["frames"]):
            assert i == f["i"] and abs(f["t_ps"] - i * 2) < 0.002
            assert f["production"] == (i > 10)
            if f["production"]:
                prod.append(f)
            for route in ("raw", "imaged"):
                obs = f[route]
                assert obs["bits"] == sorted(set(obs["bits"])) and obs["rmsd_A"] >= 0
                assert all(bit.split("|")[0] in tr["active_residues"] for bit in obs["bits"])
                assert obs["stable"] == (bool(obs["bits"]) and obs["rmsd_A"] <= 4.0)
            assert f["false_zero"] == (not f["raw"]["bits"] and bool(f["imaged"]["bits"]))
            assert f["false_unbinding"] == (not f["raw"]["stable"] and f["imaged"]["stable"])
            if "translation_test" in f:
                test = f["translation_test"]
                assert test["repaired"]["bits"] == f["imaged"]["bits"]
                close(test["repaired"]["rmsd_A"], f["imaged"]["rmsd_A"], 0.001)
                translated.append(test)
        assert len(prod) == tr["production_frames"] == 100 and len(translated) == 3
        for kind in ("false_zero", "false_unbinding"):
            assert sum(x[kind] for x in prod) == tr[kind]
        for route in ("raw", "imaged"):
            obs = [f[route] for f in prod]
            ref = tr[route]
            close(stats.median(v["rmsd_A"] for v in obs), ref["median_rmsd_A"])
            close(max(v["rmsd_A"] for v in obs), ref["max_rmsd_A"])
            assert sum(not v["bits"] for v in obs) == ref["zero_frames"]
            close(1 - ref["zero_frames"] / len(obs), ref["occupancy"])
            occ = {
                rid: sum(any(b.startswith(rid + "|") for b in f["bits"]) for f in obs) / len(obs)
                for rid in tr["active_residues"]
            }
            assert ref["residue_occupancy"] == occ
            n = sum(v["stable"] for v in obs)
            assert n == ref["stable_frames"] and ref["survives"] == (n >= 50)
        return dict(
            translated=len(translated),
            synthetic_false_zero=sum(
                not t["raw"]["bits"] and bool(t["repaired"]["bits"]) for t in translated
            ),
            synthetic_false_unbinding=sum(
                not t["raw"]["stable"] and t["repaired"]["stable"] for t in translated
            ),
        )

    def md_job(self, job, d, pocket, systems, checked):
        s, src = d["stack"], d["origin"]
        assert (job, s, src) == (d["job"], job[0], job[-1])
        incoming = d["input_ids"]
        records = unique(d["rows"])
        assert list(records) == incoming == self.handoffs[4, src] and len(incoming) == 6
        assert d["workers"] == (1 if s == "B" else 4)
        assert self.jobs["s5_" + job]["mps"] == (s != "B")
        start_events = sorted(
            (v["run"][event], change)
            for v in records.values()
            for event, change in [("start_unix", 1), ("finish_unix", -1)]
        )
        peak = max(it.accumulate(c for _, c in start_events))
        assert 1 <= peak <= d["workers"]
        by_id = {}
        for k, v in records.items():
            self.check_md_input(job, s, src, v, pocket, systems, checked)
            tr = v["trajectory"]
            tests = self.check_frames(tr)
            therm = tr["thermo"]
            chosen = tr["decision"]
            assert chosen == ("raw" if s == "A" else "imaged")
            target = tr[chosen]
            row = dict(
                job=job,
                stack=s,
                origin=src,
                id=k,
                sid=self.panel[k]["sid"],
                active=int(k in self.active),
                atom_count=v["wet"]["n_atoms"],
                n_water=v["wet"]["molecules"]["SOL"],
                tpr_sha256=v["setup"]["md_tpr_sha256"],
                mass_sha256=v["setup"]["mass_sha256"],
                minimized_sha256=v["setup"]["em_gro_sha256"],
                em_max_force=v["prep"]["minimization"]["em"]["max_force"],
                tleap_warnings=v["ff"]["tleap_warnings"],
                min_mass=v["setup"]["min_mass"],
                log_initial_K=therm["initial_log_K"],
                t0_K=therm["t0_K"],
                at_2ps_K=therm["at_2ps_K"],
                mean_production_K=therm["mean_production_K"],
                final_K=therm["final_K"],
                initial_grid_cutoff=therm["initial_grid_cutoff"],
                final_grid_cutoff=therm["final_grid_cutoff"],
                retained=therm["retained"],
                core_residues=tr["active_residues"],
                n_frames=tr["production_frames"],
                false_zero=tr["false_zero"],
                false_unbinding=tr["false_unbinding"],
                decision=chosen,
                survives=target["survives"],
                TP_survives=target["survives"] and k in self.active,
                mdrun_s=v["run"]["elapsed_s"],
                ns_day=therm["throughput_ns_day"],
                pocket_sha256=tr["pocket_sha256"],
                **tests,
            )
            for route in ("raw", "imaged"):
                row.update(
                    {
                        route + "_" + field: value
                        for field, value in tr[route].items()
                        if field != "residue_occupancy"
                    }
                )
            by_id[k] = row
            self.md_table.append(row)
            if job == s:
                p = self.path[s, k]
                p.update(
                    {
                        "s5_" + field: row[field]
                        for field in (
                            "t0_K",
                            "mean_production_K",
                            "retained",
                            "raw_median_rmsd_A",
                            "imaged_median_rmsd_A",
                            "raw_zero_frames",
                            "imaged_zero_frames",
                            "raw_occupancy",
                            "imaged_occupancy",
                            "raw_stable_frames",
                            "imaged_stable_frames",
                            "false_zero",
                            "false_unbinding",
                            "decision",
                            "survives",
                            "TP_survives",
                            "pocket_sha256",
                        )
                    }
                )
        passed = [k for k in incoming if by_id[k]["survives"]]
        assert passed == d["next_ids"]
        self.handoffs[5, job] = passed
        issue = per_id(
            incoming,
            initial_temp_deviation_gt10pct=[k for k, v in by_id.items() if abs(v["t0_K"] - 300) > 30],
            final_PME_changed=[k for k, v in by_id.items() if not v["retained"]],
            raw_false_zero_used=[k for k, v in by_id.items() if s == "A" and v["false_zero"]],
            raw_false_unbinding_used=[k for k, v in by_id.items() if s == "A" and v["false_unbinding"]],
        )
        self.violations[5, job] = issue

        def column(key):
            return [v[key] for v in by_id.values()]

        def avg(key):
            return stats.fmean(column(key))

        result = dict(
            candidates=self.hit(incoming),
            survivors=self.hit(passed),
            production_ps_per_ligand=200,
            discarded_ps_per_ligand=20,
            dt_fs=2,
            n_production_frames=sum(column("n_frames")),
            n_atoms_range=[min(column("atom_count")), max(column("atom_count"))],
            t0_K_by_id={k: v["t0_K"] for k, v in by_id.items()},
            mean_t0_K=avg("t0_K"),
            mean_production_K=avg("mean_production_K"),
            PME_unchanged=sum(column("retained")),
            observed_false_zero_frames=sum(column("false_zero")),
            observed_false_unbinding_frames=sum(column("false_unbinding")),
            policy_disagreements=[
                k for k, v in by_id.items() if v["raw_survives"] != v["imaged_survives"]
            ],
            synthetic_translation=dict(
                n=sum(column("translated")),
                false_zero_frames=sum(column("synthetic_false_zero")),
                false_unbinding_frames=sum(column("synthetic_false_unbinding")),
                restored=sum(column("translated")),
            ),
            max_parallel_md=peak,
            observed_MPS_clients=self.jobs["s5_" + job]["max_mps_clients"],
            preparation_s=d["preparation_s"],
            production_and_relaxation_s=d["mdrun_s"],
            analysis_s=d["analysis_s"],
            initial_conditions="frozen B minimized system" if job != s else "own setup",
        )
        for route in ("raw", "imaged"):
            result[route] = dict(
                survivors=self.hit([k for k in incoming if by_id[k][route + "_survives"]]),
                zero_frames=sum(column(route + "_zero_frames")),
                core_IFP_occupancy=avg(route + "_occupancy"),
                median_ligand_RMSD_A=stats.median(
                    f[route]["rmsd_A"]
                    for r in records.values()
                    for f in r["trajectory"]["frames"]
                    if f["production"]
                ),
                stable_frames=sum(column(route + "_stable_frames")),
            )
        return result

    def s5(self):
        pocket = self.archive("pockets")
        systems = self.archive("systems")
        checked = set()
        report = {}
        all_records = {}
        for job in ("A", "B", "C", "A_on_B", "C_on_B"):
            data = self.load("s5_" + job)
            report[job] = self.md_job(job, data, pocket, systems, checked)
            all_records[job] = unique(data["rows"])
        assert checked == set(systems.namelist())
        for k in self.handoffs[4, "B"]:
            a, b, c = [all_records[j][k] for j in ("A_on_B", "B", "C_on_B")]
            assert a["wet"] == b["wet"] == c["wet"] and a["ff"] == b["ff"] == c["ff"]
            assert (
                a["setup"]["em_gro_sha256"] == b["setup"]["em_gro_sha256"] == c["setup"]["em_gro_sha256"]
            )
            assert a["setup"]["mass_sha256"] == c["setup"]["mass_sha256"] != b["setup"]["mass_sha256"]
        self.controls["s5_minimized_B6"] = dict(
            input=self.handoffs[4, "B"],
            same_initial_coordinates=True,
            same_HMR_masses_A_C=True,
            B="primary B",
            A=report.pop("A_on_B"),
            C=report.pop("C_on_B"),
            violations={j: self.violations[5, j] for j in ("A_on_B", "C_on_B")},
        )
        self.trajectory_checks(all_records, pocket)
        return report

    def trajectory_checks(self, records, pocket):
        """Link the independent XTC decode and the pre-constraint velocity diagnostic."""
        audit = self.load("trajectory_audit")
        assert audit["velocity_group_order"] == ["system1", "LIG", "SOL", "NA", "CL"]
        close(audit["R_kJ_per_mol_K"], 0.00831446261815324, 1e-15)
        checks = audit["runs"]
        assert checks.keys() == records.keys()
        summaries = {}
        rows = {(v["job"], v["id"]): v for v in self.md_table}
        for job, cases in checks.items():
            assert cases.keys() == records[job].keys()
            for k, item in cases.items():
                r = records[job][k]
                tr = r["trajectory"]
                g, m = item["trajectory"], item["velocities"]
                assert m["tpr_sha256"] == r["setup"]["md_tpr_sha256"]
                assert (
                    m["mass_sha256"] == r["setup"]["mass_sha256"] and m["n_atoms"] == r["wet"]["n_atoms"]
                )
                assert sha(pocket.read(job + "/" + k + "/sum_v2.npy")) == m["sum_v2_sha256"]
                assert (
                    g["xtc_sha256"] == tr["thermo"]["xtc_sha256"]
                    and g["pocket_sha256"] == tr["pocket_sha256"]
                )
                assert g["exact_raw_extraction"] and g["solute_atoms"] == r["wet"]["n_solute"]
                assert g["n_frames"] == len(g["frame_minima_A"]) == len(g["n_residues_within_5A"]) == 111
                assert (
                    len(g["pocket_resindices"])
                    == len(tr["active_residues"])
                    == g["n_residues_within_5A"][0]
                )
                assert g["max_lattice_error_A"] < 0.001 and g["max_nearest_backbone_error_A"] < 0.002
                rows[job, k].update(
                    **{
                        q: m[q]
                        for q in ("unprojected_3N_K", "water_H_3N_K", "water_O_3N_K", "velocity_sha256")
                    },
                    xtc_sha256=g["xtc_sha256"],
                    independent_pbc_max_error_A=g["max_nearest_backbone_error_A"],
                )
            summaries[job] = dict(
                checked_XTC_frames=sum(v["trajectory"]["n_frames"] for v in cases.values()),
                exact_pocket_subsets=sum(
                    v["trajectory"]["exact_raw_extraction"] for v in cases.values()
                ),
                max_distance_error_A=max(
                    v["trajectory"]["max_nearest_backbone_error_A"] for v in cases.values()
                ),
                **{
                    "mean_" + t: stats.fmean(v["velocities"][t] for v in cases.values())
                    for t in ("unprojected_3N_K", "water_H_3N_K", "water_O_3N_K")
                },
            )
        pairs = {}
        for j, l in it.combinations(("A_on_B", "B", "C_on_B"), 2):
            pairs[j + " vs " + l] = [
                k
                for k in checks[j]
                if checks[j][k]["velocities"]["velocity_sha256"]
                == checks[l][k]["velocities"]["velocity_sha256"]
            ]
        self.controls["s5_XTC_and_TPR_audit"] = dict(
            mdtraj=audit["mdtraj"],
            description=audit["description"],
            identical_velocities_at_dump_precision=pairs,
            by_job=summaries,
        )

    def diagnostics(self):
        """Keep explicit preparation and runtime notices separate from silent deviations."""
        messages = self.load("diagnostics")
        by = {}
        assert set(messages["md"]) == set(STACKS)
        for s, cases in messages["md"].items():
            assert set(cases) == set(self.handoffs[4, s])
            rows = {v["id"]: v for v in self.md_table if v["job"] == s}
            for k, v in cases.items():
                assert (
                    rows[k]["tleap_warnings"]
                    == v["initial_short_contacts"]
                    + v["pre_neutralization_charge_notice"]
                    + v["other_tleap_warnings"]
                )
                rows[k].update(
                    initial_short_contacts=v["initial_short_contacts"],
                    md_preprocessing_notes=v["md_preprocessing_notes"],
                    md_oscillation_notes=v["md_oscillation_notes"],
                )
            by[s] = dict(
                initial_short_contacts=sum(v["initial_short_contacts"] for v in cases.values()),
                other_tleap_warnings=sum(v["other_tleap_warnings"] for v in cases.values()),
                preprocessing_warnings_by_step={
                    step: sum(v["preprocessing_warnings"][step] for v in cases.values())
                    for step in ("ions", "em_grompp", "em_grompp2", "md_grompp")
                },
                md_preprocessing_notes=sum(v["md_preprocessing_notes"] for v in cases.values()),
                period_notes_by_id={
                    k: v["md_oscillation_notes"] for k, v in cases.items() if v["md_oscillation_notes"]
                },
            )
        launches = messages["fold"]
        assert launches and not any(any(v["failed_batches"]) for v in launches.values())
        self.controls["reported_notices"] = dict(
            Boltz_logs=len(launches),
            Boltz_total_notices={
                name: sum(v[name] for v in launches.values())
                for name in [
                    "shape_precludes_specific_kernel",
                    "generic_bias_to_FP32",
                    "newer_checkpoint_message",
                    "empty_MSA",
                ]
            },
            MD_primary=by,
        )

    def repeat_controls(self):
        folds = self.archive("folds")
        reports = {}
        for s in STACKS:
            d = self.load("repeat_" + s)
            control = d["comparison"]
            second = d["audit"]
            self.fold_attempt(second, folds)
            original = self.load("s3_" + control["source"])
            [first] = [v for v in original["attempts"] if v["id"] == control["id"] and v["cycle"] == 0]
            assert control["input_sha256"] == first["yaml_sha256"] == second["yaml_sha256"]
            assert second["structure"]["position"] == 0
            for phase in ("structure", "affinity"):
                x, y = first[phase], second[phase]
                obs = control[phase]
                assert obs["positions"] == [x["position"], y["position"]]
                assert obs["same_gpu_rng"] == (x["rng_before"] == y["rng_before"])
                assert obs["same_cpu_rng"] == (x["cpu_before"] == y["cpu_before"])
                assert obs["identical_draws"] == (x["draw_sha256"] == y["draw_sha256"])
                assert obs["first"] == x["draw_sha256"] and obs["second"] == y["draw_sha256"]
            assert control["probabilities"] == [first["score"], second["score"]]
            reports[s] = control
            if "pilot_seed_only" in d:
                reports["pilot_B_seed_only"] = d["pilot_seed_only"]
        assert reports["A"]["id"] == reports["C"]["id"]
        self.controls["s3_one_case_replays"] = reports
        first, second = self.fold_results["A"], self.fold_results["A_common"]
        shared = sorted(first.keys() & second.keys())
        observations = {}
        for k in shared:
            a, b = first[k], second[k]
            p, q = a["structure"], b["structure"]
            assert a["yaml_sha256"] == b["yaml_sha256"]
            observations[k] = dict(
                yaml_sha256=a["yaml_sha256"],
                positions=[p["position"], q["position"]],
                identical_device_rng_before_structure=p["rng_before"] == q["rng_before"],
                identical_structure=p["draw_sha256"] == q["draw_sha256"],
                probabilities=[a["score"], b["score"]],
                accepted=[a["eligible"], b["eligible"]],
                PB_failed_tests=[
                    [name for name, passed in phase["pb"][0]["tests"].items() if not passed]
                    for phase in (p, q)
                ],
            )
        self.controls["s3_A_between_folders"] = dict(
            jobs=["A", "A_common"],
            n=len(shared),
            same_position=sum(x["positions"][0] == x["positions"][1] for x in observations.values()),
            same_structure=sum(x["identical_structure"] for x in observations.values()),
            changed_gate=[k for k, x in observations.items() if x["accepted"][0] != x["accepted"][1]],
            probability_delta=error_summary([first[k]["score"] - second[k]["score"] for k in shared]),
            by_id=observations,
        )

    def independent_checks(self):
        replay = self.load("graph_replay")
        assert replay["screen"] == dict(
            checked_poses=1080, checked_ablation=120, checked_scored_files=360, checked_IFP=480
        )
        assert replay["folds"]["attempts"] == len(self.fold_table) + 3
        assert sum(r["IFP_frames"] for rows in replay["MD"].values() for r in rows.values()) == 6660
        across = {}
        for s in STACKS:
            shell = replay["shells"][s]
            md = replay["MD"][s]
            assert set(shell) == set(self.handoffs[3, s]) and set(md) == set(self.handoffs[4, s])
            across[s] = dict(
                S4_defined_stereo_change=[k for k, v in shell.items() if v["stereo_error"]],
                S5_production_frames=sum(v["production_frames"] for v in md.values()),
                S5_imaged_stereo_error_frames=sum(v["stereo_error"] for v in md.values()),
                S5_imaged_broader_flag_frames=sum(v["failed"] for v in md.values()),
            )
            for k, v in md.items():
                self.path[s, k]["s5_stereo_error_frames"] = v["stereo_error"]
                self.path[s, k]["s5_broader_flag_frames"] = v["failed"]
        witnesses = list(csv.DictReader((self.data / "w12_stereo_witnesses.csv").open()))
        flips = []
        disagree = []
        keys = set()
        for row in witnesses:
            job, k, phase = row["job"], row["id"], row["phase"]
            key = (job, k, row["cycle"], phase, row["draw"], row["site"])
            assert key not in keys and row["sid"] == self.panel[k]["sid"]
            keys.add(key)
            a, b = float(row["S1_value"]), float(row["prediction_value"])
            threshold = 90 if row["metric"] == "angle_degrees" else 0
            changed = (a > threshold) != (b > threshold)
            assert changed == (row["orientation_reversed"] == "True")
            if changed:
                flips.append(key)
            if changed != (row["label_inverted"] == "True"):
                disagree.append(key)
        self.controls["independent_geometry_and_graph_checks"] = dict(
            screen=replay["screen"],
            folds=replay["folds"],
            reconstructed_MD_fingerprints=6660,
            stereo_site_witnesses=len(keys),
            orientation_changes=len(flips),
            geometry_vs_CIP_disagreement=disagree,
            primary=across,
        )
        self.check_transfers(witnesses)

    def check_transfers(self, witnesses):
        """One row per specified site, including all water scores and the matched MD controls."""
        with (self.data / "w12_stereo_transfers.csv").open() as f:
            records = list(csv.DictReader(f))
        reference = {
            (w["job"], w["id"], w["site"]): w
            for w in witnesses
            if w["phase"] == "structure"
            and w["selected_in_phase"] == "True"
            and w["job"] in STACKS
            and int(w["cycle"]) == self.fold_results[w["job"]][w["id"]]["cycle"]
        }
        md = {(v["job"], v["id"]): v for v in self.md_table}
        expected = set()
        for job in ("A", "B", "C", "A_on_B", "C_on_B"):
            origin = job[-1]
            ids = self.handoffs[3 if job == origin else 4, origin]
            for k in ids:
                sites = [q[2] for q in reference if q[:2] == (origin, k)]
                assert len(sites) == int(self.panel[k]["tetra"]) + int(self.panel[k]["ez"])
                expected.update((job, k, site) for site in sites)
        assert len(expected) == len(records)
        cases = []
        for v in records:
            job, origin, k, site = v["job"], v["origin"], v["id"], v["site"]
            expected.remove((job, k, site))
            assert origin == job[-1]
            r = reference[origin, k, site]
            for q in ("sid", "active", "metric", "parent_label", "mapped_atoms_zero_based", "S1_value"):
                assert r[q] == v[q]
            assert v["S3_label"] == r["observed_label"] and v["S3_value"] == r["prediction_value"]
            boundary = 0 if v["metric"] == "signed_six_volume_A3" else 90
            reversed_site = (float(v["S1_value"]) > boundary) != (float(v["S4_value"]) > boundary)
            assert reversed_site == int(v["S4_reversed"])
            assert int(v["advanced"]) == ((job, k) in md)
            if (job, k) in md:
                trace = md[job, k]
                assert int(v["S5_stable_frames"]) == trace[trace["decision"] + "_stable_frames"]
                assert int(v["S5_n"]) == 100 and 0 <= int(v["S5_reversed_frames"]) <= 100
            else:
                assert not any(value for column, value in v.items() if column.startswith("S5_"))
            if reversed_site or int(v["S5_reversed_frames"] or 0):
                cases.append(v)
        assert not expected
        self.controls["s4_s5_stereo_transfer"] = dict(
            primary_sites_at_s4=sum(v["job"] == v["origin"] for v in records),
            primary_sites_at_s5=sum(int(v["advanced"]) for v in records if v["job"] == v["origin"]),
            matched_MD_control_sites=sum(v["job"] != v["origin"] for v in records),
            reversed_sites=cases,
        )
        self.transfers = records

    def reference_site_sensitivity(self):
        """A stable signal in a different starting pocket need not involve the crystal site."""

        def site_bit(bit):
            rid = bit.split("|")[0]
            number, chain = rid.rsplit(".", 1)
            index = re.search(r"(\d+)$", number)
            assert index and chain in ("A", "B"), rid
            return chain + index[1] in self.reference_pocket

        diag = {}
        for s in STACKS:
            all_rows = self.load("s5_" + s)["rows"]
            by = {}
            keep = []
            for r in all_rows:
                k = r["id"]
                tr = r["trajectory"]
                frames = [f[tr["decision"]] for f in tr["frames"] if f["production"]]
                witnessed = sum(f["stable"] and any(map(site_bit, f["bits"])) for f in frames)
                by[k] = witnessed
                if witnessed >= 50:
                    keep.append(k)
                self.path[s, k]["s5_stable_frames_with_7XX_residue"] = witnessed
            assert set(keep) <= set(self.handoffs[5, s])
            diag[s] = dict(stable_contact_frames=by, survivors=self.hit(keep))
        self.controls["s5_post_hoc_add_crystal_residue_to_stability_rule"] = diag

    def sensitivity(self):
        subset = {}
        for s in STACKS:
            records = self.load("s5_" + s)["rows"]
            rules = []
            for threshold in (2, 4, 6):
                for fraction in (0.25, 0.5, 0.75):
                    passed = []
                    for v in records:
                        tr = v["trajectory"]
                        obs = [f[tr["decision"]] for f in tr["frames"] if f["production"]]
                        num = sum(bool(f["bits"]) and f["rmsd_A"] <= threshold for f in obs)
                        if num >= fraction * len(obs):
                            passed.append(v["id"])
                    if threshold == 4 and fraction == 0.5:
                        assert passed == self.handoffs[5, s]
                    rules.append(dict(rmsd_A=threshold, minimum_fraction=fraction, **self.hit(passed)))
            subset[s] = rules
        self.controls["s5_post_hoc_threshold_sensitivity"] = subset

    @staticmethod
    def savings(b, c):
        return dict(
            speedup_C_vs_B=b["wall_s"] / c["wall_s"],
            wall_saved_s=b["wall_s"] - c["wall_s"],
            wall_saved_pct=100 * (1 - c["wall_s"] / b["wall_s"]),
            energy_saved_Wh=b["NVML_Wh"] - c["NVML_Wh"],
            energy_saved_pct=100 * (1 - c["NVML_Wh"] / b["NVML_Wh"]),
        )

    def collect(self, details):
        by_stack = {}
        for s in STACKS:
            cumulative = []
            forward = []
            stages = {}
            unique_affected = set()
            by_stage = []
            identities = {}
            for stage, method in enumerate(STAGES, 1):
                incoming = self.ids if stage == 1 else self.handoffs[stage - 1, s]
                outgoing = self.handoffs[stage, s]
                assert len(incoming) == (120, 120, 24, 12, 6)[stage - 1]
                assert set(outgoing) <= set(incoming)
                tags = ["s1_" + s + rep for rep in "123"] if stage == 1 else [f"s{stage}_{s}"]
                cumulative.extend(tags)
                forward.append(tags[0])
                now = self.cost(*tags)
                total = self.cost(*cumulative)
                first_only = self.cost(*forward)
                incident = self.violations[stage, s]
                bad = set(incident["silent_ids"])
                by_stage.append(len(bad))
                unique_affected.update(bad)
                assert incident["denominator"] == len(incoming)
                diag = self.orders[1, s][:24] if stage == 1 else outgoing
                for k in incoming:
                    self.path[s, k][f"s{stage}_violation"] = k in bad
                stages["s" + str(stage)] = dict(
                    stage=stage,
                    method=method,
                    cost=now,
                    cumulative_wall_s=total["wall_s"],
                    cumulative_NVML_Wh=total["NVML_Wh"],
                    in_n=len(incoming),
                    in_TP=len(set(incoming) & self.active),
                    out=self.hit(outgoing),
                    integrity=incident,
                    results=details[stage][s],
                )
                row = dict(
                    stack=s,
                    stage=stage,
                    method=method,
                    replicates=len(tags),
                    in_n=len(incoming),
                    in_TP=len(self.active.intersection(incoming)),
                    out_n=len(outgoing),
                    out_TP=len(self.active.intersection(outgoing)),
                    out_complete_curve_TP=len(self.complete.intersection(outgoing)),
                    out_partial_curve_TP=len(self.partial.intersection(outgoing)),
                    diagnostic_n=len(diag),
                    diagnostic_TP=len(self.active.intersection(diag)),
                    wall_s=now["wall_s"],
                    NVML_Wh=now["NVML_Wh"],
                    cumulative_wall_s=total["wall_s"],
                    cumulative_NVML_Wh=total["NVML_Wh"],
                    cumulative_forward_wall_s=first_only["wall_s"],
                    cumulative_forward_NVML_Wh=first_only["NVML_Wh"],
                    silent_violations=len(bad),
                    silent_fraction=len(bad) / len(incoming),
                    affected_forwarded=len(bad.intersection(outgoing)),
                    job_tags=tags,
                )
                item = details[stage][s]
                if stage >= 3:
                    # Labels remain attached to submitted substances. Never ascribe them to an inverted isomer.
                    handoff = {k: self.fold_results[s][k]["handoff_check"] for k in outgoing}
                    reversed_ids = [k for k, check in handoff.items() if check["stereo_error"]]
                    stereo_match = [k for k in outgoing if k not in reversed_ids]
                    graph_match = [
                        k
                        for k, x in handoff.items()
                        if not x["smiles_differs"] and not x["key_differs"] and not x["stereo_error"]
                    ]
                    identities["s" + str(stage)] = dict(
                        submitted=self.hit(outgoing),
                        lost_or_changed_specified_stereo=self.hit(reversed_ids),
                        no_specified_stereo_change=self.hit(stereo_match),
                        exact_handoff_identity=self.hit(graph_match),
                    )
                    row["out_TP_no_S3_stereo_change"] = len(self.active.intersection(stereo_match))
                    row["out_TP_exact_S3_handoff"] = len(self.active.intersection(graph_match))
                if stage == 1:
                    row.update({label: item["trials"][0][label] for label in ("EF1", "EF5", "EF20")})
                    row["mean_top24_Jaccard"] = item["mean_top24_jaccard"]
                elif stage == 2:
                    row.update(
                        {
                            label: item[label]
                            for label in (
                                "IFP_net_charge_loss",
                                "IFP_bond_difference",
                                "IFP_HB_retained",
                                "IFP_HB_lost",
                                "IFP_HB_gained",
                                "scored_sanitize_failed",
                            )
                        }
                    )
                elif stage == 3:
                    row.update(
                        structure_stereo_errors=item["structure"]["stereo_errors"],
                        native_selected_stereo_errors=item["native_affinity_selected"]["stereo_errors"],
                        used_geometry_stereo_errors=item["accepted_stereo_errors_at_scored_geometry"],
                        structure_PB_stereo_false_pass=item["structure"]["PB_stereo_false_pass"],
                        native_selected_PB_stereo_false_pass=item["native_affinity_selected"][
                            "PB_stereo_false_pass"
                        ],
                        guided_retries=item["guided_retries"],
                        locked_heads=item["locked_heads"],
                    )
                elif stage == 4:
                    err = item["interaction_error_kcal_mol"]
                    row.update(
                        interaction_MAE_kcal_mol=err["MAE"],
                        interaction_max_abs_kcal_mol=err["max_abs"],
                        charge_mismatch=item["effective_charge_errors"],
                        kendall_tau=item["ranking_vs_reference"]["kendall_tau"],
                        spearman_rho=item["ranking_vs_reference"]["spearman_rho"],
                        inversions=item["ranking_vs_reference"]["inversions"],
                    )
                elif stage == 5:
                    row.update(
                        {
                            key: item[key]
                            for key in (
                                "mean_t0_K",
                                "mean_production_K",
                                "PME_unchanged",
                                "observed_false_zero_frames",
                                "observed_false_unbinding_frames",
                            )
                        }
                    )
                self.metrics.append(row)
            path = [self.ids] + [self.handoffs[i, s] for i in range(1, 6)]
            all_jobs = self.cost(*cumulative)
            trapezoid = math.fsum(self.jobs[k]["power_integral_Wh"] for k in cumulative)
            assert len(cumulative) == 7 and len(forward) == 5
            assert {x["tag"] for x in self.ledger if x["primary"] and x["tag"][3] == s} == set(
                cumulative
            )
            assert {x["tag"] for x in self.ledger if x["forward"] and x["tag"][3] == s} == set(forward)
            by_stack[s] = dict(
                stages=stages,
                cumulative=all_jobs,
                single_forward=self.cost(*forward),
                power_poll_crosscheck=dict(
                    trapezoidal_Wh=trapezoid,
                    relative_to_counter_pct=100 * (trapezoid / all_jobs["NVML_Wh"] - 1),
                ),
                n_by_step=[len(keys) for keys in path],
                TP_by_step=[len(self.active.intersection(keys)) for keys in path],
                complete_curve_TP_by_step=[len(self.complete.intersection(keys)) for keys in path],
                partial_curve_TP_by_step=[len(self.partial.intersection(keys)) for keys in path],
                attrition=[len(self.active.intersection(x) - set(y)) for x, y in zip(path, path[1:])],
                final_six=self.hit(path[-2]),
                MD_survivors=self.hit(path[-1]),
                S3_handoff_label_sensitivity=identities,
                surviving_TP_fraction_of_40=len(self.active.intersection(path[-1])) / len(self.active),
                violations_by_stage=by_stage,
                compound_stage_violations=sum(by_stage),
                unique_compounds_affected=len(unique_affected),
                affected_among_six=sorted(set(path[-2]) & unique_affected),
                affected_among_surviving_TP=sorted(set(path[-1]) & unique_affected & self.active),
            )
            for k in self.ids:
                r = self.path[s, k]
                last = max(i for i in range(1, 6) if k in path[i - 1])
                r["last_stage"] = last
                r["survived_campaign"] = k in path[-1]
                r["final_TP"] = k in self.active and k in path[-1]
                if last >= 3:
                    check = self.fold_results[s][k]["handoff_check"]
                    r["s3_handoff_specified_stereo_error"] = check["stereo_error"]
                    r["s3_handoff_exact_identity"] = not any(
                        check[q] for q in ("smiles_differs", "key_differs", "stereo_error")
                    )
                r["final_TP_no_S3_stereo_change"] = (
                    r["final_TP"] and not r["s3_handoff_specified_stereo_error"]
                )
                r["final_TP_exact_S3_handoff"] = r["final_TP"] and r["s3_handoff_exact_identity"]
                r["violations"] = sum(bool(r.get(f"s{i}_violation")) for i in range(1, 6))
                assert r["violations"] <= last
            assert sum(self.path[s, k]["violations"] for k in self.ids) == sum(by_stage)
        b, c = by_stack["B"], by_stack["C"]
        savings = {name: self.savings(b[name], c[name]) for name in ("cumulative", "single_forward")}
        savings["per_stage"] = {
            k: self.savings(b["stages"][k]["cost"], c["stages"][k]["cost"]) for k in b["stages"]
        }
        bp, cp = [v["power_poll_crosscheck"]["trapezoidal_Wh"] for v in (b, c)]
        savings["power_integral_sensitivity"] = dict(
            energy_saved_Wh=bp - cp, energy_saved_pct=100 * (1 - cp / bp)
        )
        savings["TP_difference_C_minus_B"] = [v - u for u, v in zip(b["TP_by_step"], c["TP_by_step"])]
        for row in self.metrics:
            if row["stack"] == "C":
                row.update(savings["per_stage"]["s" + str(row["stage"])])
        self.controls["primary_set_overlap"] = {}
        for s, t in PAIRS:
            per_pair = {}
            for i in range(2, 6):
                x, y = [set(self.handoffs[i, q]) for q in (s, t)]
                per_pair["s" + str(i)] = dict(
                    shared=sorted(x & y),
                    union_n=len(x | y),
                    jaccard=percent(len(x & y), len(x | y)),
                    shared_active=sorted(x & y & self.active),
                )
            self.controls["primary_set_overlap"][s + t] = per_pair
        return by_stack, savings

    def build(self):
        provenance = self.provenance()
        self.meters()
        s1 = self.s1()
        s2 = self.s2()
        self.ablation()
        s3 = self.s3()
        self.locations()
        self.repeat_controls()
        s4 = self.s4()
        s5 = self.s5()
        self.diagnostics()
        self.independent_checks()
        self.reference_site_sensitivity()
        self.sensitivity()
        stacks, ratios = self.collect({1: s1, 2: s2, 3: s3, 4: s4, 5: s5})
        assert len(self.metrics) == 15 and len(self.path) == 360
        assert len(self.mlip_table) == 108 and len(self.md_table) == 30
        primary = {j["tag"] for j in self.ledger if j["primary"]}
        assert len(primary) == 21
        controls = {j["tag"] for j in self.ledger if not j["primary"]}
        expected = {"s2_matched", "s3_A_common", "s5_A_on_B", "s5_C_on_B"}
        expected.update("repeat_" + s for s in STACKS)
        expected.update(f"s4_{s}_on_{t}" for s, t in it.permutations(STACKS, 2))
        assert controls == expected
        result = dict(
            study="W12 | Single-cohort PKM2 linked benchmark",
            cohort=provenance,
            step_order=[
                "cohort",
                "screen_all_forwarded",
                "CNN_IFP",
                "cofold",
                "solvent_interaction",
                "MD_stable",
            ],
            cost_policy=self.load("protocol")["cost"],
            analysis=self.load("analysis_plan"),
            device=self.ledger[0]["device"],
            driver=self.ledger[0]["driver"],
            primary_intervals=len(primary),
            additional_control_intervals=len(controls),
            poll_count=sum(v["samples"] for v in self.ledger),
            energy_unit="Wh gross accelerator board",
            wall_unit="seconds measured per job, additive nonoverlapping windows",
            stacks=stacks,
            C_vs_B=ratios,
            matched_controls=self.controls,
            separate_control_costs={j: self.cost(j) for j in sorted(controls)},
        )
        tables = dict(
            stage_metrics=self.metrics,
            compound_trajectories=list(self.path.values()),
            cofold_attempts=self.fold_table,
            solvent_energies=self.mlip_table,
            md_trajectories=self.md_table,
            job_ledger=self.ledger,
        )
        files = {"w12_" + name + ".csv": csv_bytes(rows) for name, rows in tables.items()}
        files["w12_linked_campaign_summary.json"] = (
            json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        ).encode()
        return result, files

    def verify_pose_coordinates(self):
        for s, k in self.path:
            co = []
            for i in (1, 2, 3):
                raw = self.screen.read(f"s1/{s}{i}/poses/{k}.pdbqt").decode().splitlines()
                pts = [
                    (l[12:16].strip(), *[int(round(float(l[t : t + 8]) * 1000)) for t in (30, 38, 46)])
                    for l in raw
                    if l.startswith(("ATOM", "HETATM")) and l[12:16].strip() not in ("H", "G")
                ]
                assert len(pts) == int(self.panel[k]["heavy_atoms"])
                assert (
                    sha(compact(sorted(pts))) == self.pose[s][k]["replicates"][i - 1]["lattice_sha256"]
                )
                co.append(pts)
            for (u, v), target in zip(it.combinations(co, 2), self.pose[s][k]["heavy_rmsd_A"]):
                assert [a[0] for a in u] == [a[0] for a in v]
                sq = sum(math.dist(a[1:], b[1:]) ** 2 for a, b in zip(u, v))
                close(math.sqrt(sq / len(u)) / 1000, target, 1e-6)

    def transfer_geometry(self, folds, shells, pockets):
        """Use determinants and angles between normals as a separate check on the site table."""
        import numpy as np

        def measure(points, kind):
            a, b, c, d = np.asarray(points, dtype=float)
            if kind == "signed_six_volume_A3":
                return float(np.linalg.det([a - d, b - d, c - d]))
            assert kind == "angle_degrees"
            x = np.cross(a - b, c - b)
            y = np.cross(d - c, c - b)
            return math.degrees(math.atan2(np.linalg.norm(np.cross(x, y)), x @ y))

        for r in self.transfers:
            job, orig, k, kind = (r[x] for x in ("job", "origin", "id", "metric"))
            ix = list(map(int, r["mapped_atoms_zero_based"].split()))
            a = self.fold_results[orig][k]
            name = f"{orig}/round{a['cycle']}/{k}/structure.npy"
            draws = np.load(io.BytesIO(folds.read(name)), allow_pickle=False)
            lig = draws[0, a["structure"]["ligand_indices"]]
            close(measure(lig[ix], kind), float(r["S3_value"]), 0.00001)
            with np.load(io.BytesIO(shells.read(f"{orig}/{k}.npz")), allow_pickle=False) as s:
                points = s["xyz"][ix].astype(np.float64 if orig == "B" else np.float32)
                close(measure(points, kind), float(r["S4_value"]), 0.00001)
            if not int(r["advanced"]):
                continue
            with np.load(io.BytesIO(pockets.read(f"{job}/{k}/md_pocket.npz")), allow_pickle=False) as z:
                points = z["imaged"][:, z["heavy_ligand"][ix], :]
                prod = [measure(x, kind) for x, t in zip(points, z["times_ps"]) if t > 20.001]
                close(measure(points[0], kind), float(r["S5_t0"]), 0.00001)
            assert len(prod) == 100
            for name, fn in (("min", min), ("median", stats.median), ("max", max)):
                close(fn(prod), float(r["S5_" + name]), 0.00001)
            boundary = 0 if kind == "signed_six_volume_A3" else 90
            old = float(r["S1_value"]) > boundary
            assert int(r["S5_reversed_frames"]) == sum((x > boundary) != old for x in prod)

    def geometry(self):
        """Recompute coordinate locks, MLIP readout and frame fits from archived arrays."""
        import numpy as np

        def num(archive, name):
            return np.load(io.BytesIO(archive.read(name)), allow_pickle=False)

        def xyz_sdf(b):
            lines = b.decode().splitlines()
            return np.array(
                [
                    [float(line[t : t + 10]) for t in (0, 10, 20)]
                    for line in lines[4 : 4 + int(lines[3][:3])]
                ]
            )

        def xyz_pdb(lines):
            return np.array([[float(line[t : t + 8]) for t in (30, 38, 46)] for line in lines])

        def contacts(protein, lines, ligand):
            distances = np.linalg.norm(protein[:, None] - ligand[None], axis=2).min(axis=1)
            residues = {lines[i][21] + str(int(lines[i][22:26])) for i in np.flatnonzero(distances <= 5)}
            return sorted(residues), float(distances.min())

        def fit(a, b, x, y):
            ac, bc = a.mean(0), b.mean(0)
            u, _, vt = np.linalg.svd((a - ac).T @ (b - bc))
            if np.linalg.det(u @ vt) < 0:
                u[:, -1] *= -1
            rot = u @ vt
            rms = lambda z: float(np.sqrt((z * z).sum(1).mean()))
            return rms((a - ac) @ rot - (b - bc)), rms((x - ac) @ rot + bc - y)

        folds = self.archive("folds")
        locations = self.load("pocket_location")
        crystal = self.screen.read("receptor/5X1V.pdb").decode().splitlines()
        base_lines = [
            l
            for l in self.screen.read("receptor/receptor.pdb").decode().splitlines()
            if l.startswith("ATOM") and l[76:78].strip() != "H"
        ]
        base = xyz_pdb(base_lines)
        target = xyz_pdb([l for l in base_lines if l[12:16].strip() == "CA"])
        for chain, reference in locations["reference"].items():
            site = xyz_pdb(
                [
                    l
                    for l in crystal
                    if l.startswith("HETATM") and l[17:22] == "7XX " + chain and l[16] in " A"
                ]
            )
            assert site.shape == (19, 3) and np.array_equal(site, reference["xyz"])
            assert np.max(abs(site.mean(0) - reference["center"])) < 1e-8
            assert contacts(base, base_lines, site)[0] == reference["pocket5A"]
        attempts = [v for job in S3_JOBS for v in self.load("s3_" + job)["attempts"]]
        attempts.extend(self.load("repeat_" + s)["audit"] for s in STACKS)
        draws = 0
        for v in attempts:
            k = v["id"]
            name = f"{v['job']}/round{v['cycle']}/{k}/"
            structure = num(folds, name + "structure.npy")
            affinity = num(folds, name + "affinity.npy")
            crop = num(folds, name + "source_indices.npy")
            assert list(crop) == v["affinity"]["source_indices"]
            assert np.all(np.diff(crop) > 0)
            assert sha(structure[0, crop].tobytes()) == v["affinity"]["source_xyz_sha256"]
            for phase, raw in [("structure", structure), ("affinity", affinity)]:
                p = v[phase]
                assert np.isfinite(raw).all() and list(raw.shape) == [p["draws"], p["n_atoms"], 3]
                assert [sha(x.tobytes()) for x in raw] == p["draw_sha256"]
                checked_draws = list(zip(raw, p["probes"], strict=True))
                if phase == "structure" and p["retry"]:
                    initial = num(folds, name + "initial.npy")
                    assert initial.shape == raw[0].shape and np.isfinite(initial).all()
                    assert sha(initial.tobytes()) == p["initial_xyz_sha256"]
                    checked_draws.append((initial, p["initial_probe"]))
                for xyz, test in checked_draws:
                    _, i, j, dist, lo, hi = test["worst_bond"]
                    mol = xyz[p["ligand_indices"]].astype(float)
                    close(float(np.linalg.norm(mol[i] - mol[j])), dist, 1e-6)
                    close(test["max_bond_excess_A"], max(0.0, lo - dist, dist - hi))
                    draws += 1
            atom_lines = [
                l for l in folds.read(name + "protein.pdb").decode().splitlines() if l.startswith("ATOM")
            ]
            ca = [i for i, l in enumerate(atom_lines) if l[12:16].strip() == "CA"]
            assert len(ca) == len(target) == 1036
            protein = xyz_pdb(atom_lines)
            assert np.max(abs(protein - structure[0, : len(atom_lines)])) < 0.00051
            lig = xyz_sdf(folds.read(name + "lig.sdf"))
            ref_lig = structure[0, v["structure"]["ligand_indices"]]
            assert np.max(abs(lig[: len(ref_lig)] - ref_lig)) < 0.000055
            job = v["job"]
            if job in S3_JOBS and v["cycle"] == self.fold_results[job][k]["cycle"]:
                info = locations["cases"][job][k]
                heavy = lig[: len(ref_lig)]
                res, d = contacts(protein, atom_lines, heavy)
                assert res == info["contact5A"]
                close(d, info["nearest_protein_A"])
                centroid = np.array(info["ligand_centroid_A"])[None, :]
                fit_rms, center_err = fit(protein[ca], target, heavy.mean(0, keepdims=True), centroid)
                close(fit_rms, info["CA_fit_A"])
                close(center_err, 0)
                stack = "B" if job == "A_common" else job
                source = self.screen.read(f"s1/{stack}1/poses/{k}.pdbqt")
                dock = xyz_pdb(
                    [
                        l
                        for l in source.decode().splitlines()
                        if l.startswith(("ATOM", "HETATM")) and l[12:16].strip() not in ("H", "G")
                    ]
                )
                assert len(dock) == len(heavy)
                assert contacts(base, base_lines, dock)[0] == info["docking"]["contact5A"]
                close(math.dist(dock.mean(0), info["docking"]["centroid_A"]), 0)
            cols = np.flatnonzero(np.isin(crop, ca))
            for xyz, pb in zip(affinity, v["affinity"]["pb"]):
                u, w = fit(
                    xyz[cols].astype(float),
                    structure[0, crop[cols]].astype(float),
                    xyz[v["affinity"]["ligand_indices"]].astype(float),
                    ref_lig.astype(float),
                )
                close(u, pb["ca_fit_rmsd_A"], 0.0003)
                close(w, pb["ligand_fit_rmsd_A"], 0.0003)
        shells = self.archive("shells")
        header = self.load("mace_meta")
        solvent = shells.read("tip3p.pdb")
        assert sha(solvent) == header["tip3p_sha256"]
        water = (
            xyz_pdb([line for line in solvent.decode().splitlines() if line.startswith("ATOM")]).reshape(
                -1, 3, 3
            )
            - 15.0
        )
        tiles = (np.indices((3, 3, 3)).reshape(3, -1).T - 1) * 30
        water = (water[None] + tiles[:, None, None, :]).reshape(-1, 3, 3)
        n_terms = 0
        for (s, t), records in self.solvated.items():
            job = s if s == t else s + "_on_" + t
            for k, v in records.items():
                with num(shells, t + "/" + k + ".npz") as atoms:
                    z, xyz, charges = (atoms[key] for key in ("z", "xyz", "charges"))
                shell = v["shell"]
                n = shell["n_ligand"]
                assert len(z) == n + 900 and int(charges.sum()) == self.q[k]
                source = f"{t}/round{v['source_cycle']}/{k}/lig.sdf"
                lig = xyz_sdf(folds.read(source))
                placed = (lig - np.array(shell["translation"])) @ np.array(shell["rotation"])
                assert np.max(abs(placed - xyz[:n])) < 1e-8
                assert np.array_equal(xyz[n:].reshape(300, 3, 3), water[shell["selected_tip3p"]])
                assert np.array_equal(z[n:], np.tile([8, 1, 1], 300))
                for term, label, idx in zip(
                    v["terms"], ("combo", "water", "drug"), (slice(None), slice(n, None), slice(None, n))
                ):
                    assert (
                        sha(z[idx].astype("<i4").tobytes() + xyz[idx].astype("<f8").tobytes())
                        == term["geometry_sha256"]
                    )
                    actual = xyz[idx].astype("<f8" if s == "B" else "<f4")
                    assert sha(actual.tobytes()) == term["input_positions_sha256"]
                    assert int(charges[idx].sum()) == term["q_expected"]
                    assert ((int(z[idx].sum()) - term["q_effective"]) % 2 == 0) == term["parity_ok"]
                    bases = np.array([header["e0"][str(j)] for j in z[idx]], dtype=np.float64)
                    close(float(bases.sum()), term["reference_eV"], 2e-7)
                    file = job + "/" + k + "_" + label + ".npz"
                    assert sha(shells.read(file)) == term["node_sha256"]
                    with num(shells, file) as nodes:
                        for field in ("embedding", "interaction"):
                            assert nodes[field].size == len(bases)
                            close(float(nodes[field].sum(dtype=np.float64)), term[field + "_eV"], 2e-7)
                    n_terms += 1
        pockets = self.archive("pockets")
        self.transfer_geometry(folds, shells, pockets)
        diagnostic = self.load("trajectory_audit")
        gas = diagnostic["R_kJ_per_mol_K"]
        count = 0
        for job in ("A", "B", "C", "A_on_B", "C_on_B"):
            for v in self.load("s5_" + job)["rows"]:
                folder = job + "/" + v["id"] + "/"
                tr = v["trajectory"]
                di = diagnostic["runs"][job][v["id"]]
                geo, kin = di["trajectory"], di["velocities"]
                masses = json.loads(pockets.read(folder + "tpr_masses.json"))
                sq = num(pockets, folder + "sum_v2.npy")
                assert len(sq) == sum(map(len, masses)) and np.all(sq >= 0)
                close(
                    float(np.dot(np.concatenate(masses), sq)) / (3 * gas * kin["n_atoms"]),
                    kin["unprojected_3N_K"],
                    1e-7,
                )
                nw = v["wet"]["molecules"]["SOL"]
                per_atom = sq[-5:-2] * masses[2] / (3 * gas * nw)
                close(float(per_atom[0]), kin["water_O_3N_K"])
                close(float(per_atom[1:].mean()), kin["water_H_3N_K"])
                with num(pockets, folder + "md_pocket.npz") as a:
                    raw, im = a["raw"].astype(float), a["imaged"].astype(float)
                    core, lig = a["backbone"], a["heavy_ligand"]
                    assert len(lig) == v["ff"]["heavy"] and len(core) >= 3
                    assert len(lig) * len(core) == geo["n_pairs"]
                    assert len(a["indices"]) == geo["selected_atom_count"]
                    assert np.unique(a["resindices"][core]).tolist() == geo["pocket_resindices"]
                    assert raw.shape == im.shape and raw.shape[0] == 111
                    assert np.array_equal(a["times_ps"], [f["t_ps"] for f in tr["frames"]])
                    lengths, angles = (
                        a["box"][:, :3].astype(float),
                        np.deg2rad(a["box"][:, 3:].astype(float)),
                    )
                    # Verify that every archived atom moved only by an integer triclinic lattice vector.
                    for i, (length, ang, f) in enumerate(zip(lengths, angles, tr["frames"])):
                        u, w, h = length
                        alpha, beta, gamma = ang
                        cx = h * math.cos(beta)
                        cy = (h * math.cos(alpha) - cx * math.cos(gamma)) / math.sin(gamma)
                        basis = np.array(
                            [
                                [u, 0, 0],
                                [w * math.cos(gamma), w * math.sin(gamma), 0],
                                [cx, cy, math.sqrt(h * h - cx * cx - cy * cy)],
                            ]
                        )
                        diff = im[i] - raw[i]
                        cells = diff @ np.linalg.inv(basis)
                        assert np.max(abs(diff - np.rint(cells) @ basis)) < 0.001
                        frame = im[i]
                        distances = np.linalg.norm(frame[lig, None, :] - frame[None, core, :], axis=2)
                        close(float(distances.min()), geo["frame_minima_A"][i], 0.002)
                        for route, coords in (("raw", raw), ("imaged", im)):
                            u1, u2 = fit(coords[i, core], im[0, core], coords[i, lig], im[0, lig])
                            close(u1, f[route]["core_rmsd_A"], 0.0003)
                            close(u2, f[route]["rmsd_A"], 0.0003)
                        count += 1
        print(
            f"Geometry verified for {draws} model draws, {n_terms} OMOL components and {count} paired frames."
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["verify", "geometry", "emit"], nargs="?", default="verify")
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so that all checks are active.")
    root = args.data.resolve()
    if args.mode != "emit":
        verify_checksums(root)
    with ExitStack() as ctx:
        replay = Replay(root, ctx)
        result, files = replay.build()
        replay.verify_pose_coordinates()
        for name, body in files.items():
            path = root / name
            if args.mode == "emit":
                path.write_bytes(body)
            else:
                assert path.read_bytes() == body, f"Recomputed output differs: {name}"
        if args.mode == "geometry":
            replay.geometry()
        for s, d in result["stacks"].items():
            print(
                f"{s}  TP {d['TP_by_step']}  {d['cumulative']['wall_s']:.2f} s  "
                f"{d['cumulative']['NVML_Wh']:.4f} Wh  flags {d['violations_by_stage']}"
            )
        print(
            "Rebuilt" if args.mode == "emit" else "Verified",
            len(files),
            "outputs from",
            len(replay.ledger),
            "disjoint jobs.",
        )


if __name__ == "__main__":
    main()
