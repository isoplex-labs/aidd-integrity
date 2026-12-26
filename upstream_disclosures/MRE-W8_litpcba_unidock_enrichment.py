#!/usr/bin/env python3
"""Embargoed. Matched Uni-Dock replicates with public LIT-PCBA labels.

Stages: prepare, dock, vina (optional), report, verify. Use a fresh study
directory with full_data.tgz and RCSB PDBs, and one externally isolated device.
The offline verifier uses only Python's standard library.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import statistics as stats
import subprocess
import sys
import tarfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path

ARCHIVE = "https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz"
ARCHIVE_SHA = "93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d"
SEED = 12011
ALPHA = 80.5
SIZE = 26
CONDITIONS = [(6, 64), (6, 256), (1, 64)]
TARGETS = {
    "TP53": (651631, 64, "4AGO", "P74", "P04637"),
    "MTORC1": (493208, 97, "1FAP", "RAP", "P42345"),
    "PKM2": (1631, 546, "5X1V", "7XX", "P14618"),
}
OUTPUT = "w8_litpcba_vs_enrichment.json"
TABLE = "w8_litpcba_enrichment_table.csv"


def sha(x):
    return hashlib.sha256(x if isinstance(x, bytes) else x.encode()).hexdigest()


def encoded(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def dump(p, x):
    p.write_text(encoded(x) + "\n")


def read(p):
    return json.loads(p.read_bytes())


def fetch_inputs(base):
    from urllib.request import urlopen

    base.mkdir(parents=True, exist_ok=True)
    files = {"full_data.tgz": ARCHIVE}
    for _, _, pdb, _, _ in TARGETS.values():
        files[pdb + ".pdb"] = f"https://files.rcsb.org/download/{pdb}.pdb"
    for name, url in files.items():
        path = base / name
        if not path.exists():
            with urlopen(url, timeout=180) as r:
                assert r.status == 200
                raw = r.read()
            if name == "full_data.tgz" and sha(raw) != ARCHIVE_SHA:
                raise ValueError("LIT-PCBA archive has changed")
            path.write_bytes(raw)


def rows(data, positive):
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    pool = {}
    unparsed = []
    for i, line in enumerate(data.decode().splitlines(), 1):
        raw, sid = line.split()
        m = Chem.MolFromSmiles(raw)
        if m is None:
            unparsed.append([i, sid])
            continue
        s = Chem.MolToSmiles(m, isomericSmiles=True)
        row = pool.setdefault(
            s, dict(smiles=s, mw=round(Descriptors.MolWt(m), 4), active=positive, sids=[], lines_1based=[])
        )
        row["sids"].append(sid)
        row["lines_1based"].append(i)
    if positive and unparsed:
        raise ValueError(("Unreadable positive", unparsed))
    return pool, dict(lines=len(data.splitlines()), unique=len(pool), unparsed=unparsed, sha256=sha(data))


def library(base, t):
    archive = base / "full_data.tgz"
    assert sha(archive.read_bytes()) == ARCHIVE_SHA
    with tarfile.open(archive) as tar:
        a, an = rows(tar.extractfile(t + "/actives.smi").read(), True)
        b, bn = rows(tar.extractfile(t + "/inactives.smi").read(), False)
    assert len(a) == TARGETS[t][1]
    conflict = sorted(set(a) & set(b))
    if conflict:
        raise ValueError(("Contradictory activity", conflict))
    ordered = sorted(b.values(), key=lambda x: (x["mw"], x["smiles"]))
    panel = list(a.values())
    strata = []
    for j in range(10):
        group = ordered[j * len(b) // 10 : (j + 1) * len(b) // 10]
        strata.append(dict(index=j, n=len(group), min_mw=group[0]["mw"], max_mw=group[-1]["mw"]))
        for r in sorted(group, key=lambda x: sha(f"{SEED}|sample|{t}|{x['smiles']}"))[:100]:
            r["mw_decile"] = j
            panel.append(r)
    assert len(panel) == len(a) + 1000
    panel.sort(key=lambda x: sha(f"{SEED}|order|{t}|{x['smiles']}"))
    for i, r in enumerate(panel):
        r["id"] = f"l{i:04d}"
    return panel, dict(actives=an, inactives=bn, conflicts=conflict, strata=strata)


def prep_one(inputs):
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem

    work, row = inputs
    mol = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
    mol.SetProp("_Name", row["id"])
    args = AllChem.ETKDGv3()
    args.numThreads = 1
    args.randomSeed = SEED
    rc = AllChem.EmbedMolecule(mol, args)
    if rc:
        args.useRandomCoords = True
        rc = AllChem.EmbedMolecule(mol, args)
    if rc:
        raise ValueError(("Embedding failed", row["id"]))
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    if len(setups) != 1:
        raise ValueError(("Unexpected setups", row["id"], len(setups)))
    pdbqt, ok, msg = PDBQTWriterLegacy.write_string(setups[0])
    if not ok or not pdbqt or re.search(r"\b(?:nan|inf)\b", pdbqt, re.I):
        raise ValueError((row["id"], msg))
    (work / (row["id"] + ".pdbqt")).write_text(pdbqt)
    return {**row, "pdbqt_sha256": sha(pdbqt), "random_coords": args.useRandomCoords}


def prepare(base, t, jobs):
    from rdkit import rdBase

    work = base / t
    work.mkdir(exist_ok=True)
    panel, meta = library(base, t)
    print(t, len(panel), meta["actives"]["unique"], meta["inactives"]["unique"], flush=True)
    with ProcessPoolExecutor(jobs) as pool:
        data = list(pool.map(prep_one, [(work, p) for p in panel], chunksize=8))
    dump(
        work / "library.json",
        dict(name=t, rows=data, input_counts=meta, rdkit=rdBase.rdkitVersion, meeko=version("meeko")),
    )
    print(t, "prepared", len(data), flush=True)


def receptor(base, t):
    import numpy as np

    aid, _, pdb, lig, uniprot = TARGETS[t]
    work = base / t
    source = (base / (pdb + ".pdb")).read_bytes()
    lines = source.decode().splitlines()
    chains = "A" if t == "TP53" else "AB"
    assert any(l.startswith("DBREF ") and uniprot in l for l in lines)
    atoms = [
        l[:16] + " " + l[17:]
        for l in lines
        if l.startswith("ATOM  ") and l[21] in chains and l[16] in " A" and l[76:78].strip() not in ("H", "D")
    ]
    crystal = [
        l
        for l in lines
        if l.startswith("HETATM")
        and l[17:20] == lig
        and l[21] == "A"
        and l[16] in " A"
        and l[76:78].strip() not in ("H", "D")
    ]

    def xyz(ls):
        return np.array([[float(l[i : i + 8]) for i in (30, 38, 46)] for l in ls])

    x = xyz(crystal)
    center = x.mean(0).round(6)
    assert np.abs(x - center).max() < SIZE / 2 and len({l[12:16] for l in crystal}) == len(x)
    contacts = {}
    for ch in chains:
        sel = [l for l in atoms if l[21] == ch]
        dist = np.linalg.norm(xyz(sel)[:, None] - x, axis=-1).min(1)
        contacts[ch] = sorted({int(l[22:26]) for l, d in zip(sel, dist, strict=True) if d <= 5.0})
        assert contacts[ch]
    (work / "chain.pdb").write_text("\n".join([*atoms, "END", ""]))
    cmd = [
        str(Path(sys.executable).with_name("mk_prepare_receptor.py")),
        "--read_pdb",
        "chain.pdb",
        "-o",
        "receptor",
        "-p",
    ]
    subprocess.run(cmd, check=True, cwd=work)
    rec = (work / "receptor.pdbqt").read_bytes()
    assert len({l[21:27] for l in rec.decode().splitlines() if l.startswith("ATOM")}) == len(
        {l[21:27] for l in atoms}
    )
    p = read(work / "library.json")
    p.update(
        aid=aid,
        uniprot=uniprot,
        pdb=pdb,
        chains=chains,
        cognate=lig,
        pdb_url=f"https://files.rcsb.org/download/{pdb}.pdb",
        pdb_sha256=sha(source),
        resolution_A=float(next(l.split()[3] for l in lines if l.startswith("REMARK   2 RESOLUTION."))),
        ligand_chain="A",
        ligand_residue=int(crystal[0][22:26]),
        ligand_heavy_atoms=len(crystal),
        pocket_contacts_5A=contacts,
        center_A=center.tolist(),
        box_A=[SIZE] * 3,
        receptor_sha256=sha(rec),
        receptor_input_sha256=sha((work / "chain.pdb").read_bytes()),
        mutations=[
            l.strip() for l in lines if l.startswith("SEQADV") and l[16] in chains and "MUTATION" in l
        ],
        chain_dbrefs=[l.strip() for l in lines if l.startswith("DBREF ") and l[12] in chains],
    )
    dump(work / "manifest.json", p)
    print(t, sha(encoded(p)), p["center_A"], {k: len(v) for k, v in contacts.items()}, flush=True)


def manifest(work, validate=True):
    p = read(work / "manifest.json")
    if validate:
        assert sha((work / "receptor.pdbqt").read_bytes()) == p["receptor_sha256"]
        for row in p["rows"]:
            assert sha((work / (row["id"] + ".pdbqt")).read_bytes()) == row["pdbqt_sha256"]
    return p


def key(threads, batch, rep):
    return f"t{threads}_b{batch}_r{rep}"


def dock(base, t, binary, reps=5):
    if len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) != 1:
        raise ValueError("One externally isolated device required")
    work = base / t
    p = manifest(work)
    binary = binary.resolve()
    v = subprocess.check_output([str(binary), "--version"], text=True, stderr=subprocess.STDOUT).strip()
    if "v1.2.0" not in v:
        raise ValueError(v)
    options = [
        "--scoring",
        "vina",
        "--search_mode",
        "fast",
        "--num_modes",
        "3",
        "--seed",
        str(SEED),
        "--cpu",
        "1",
        "--spacing",
        "0.375",
        "--energy_range",
        "3",
    ]
    for axis, c in zip("xyz", p["center_A"], strict=True):
        options.extend(["--center_" + axis, str(c), "--size_" + axis, str(SIZE)])
    files = [r["id"] + ".pdbqt" for r in p["rows"]]
    for rep in range(1, reps + 1):
        for threads, batch in CONDITIONS:
            run = key(threads, batch, rep)
            out = work / run
            out.mkdir(exist_ok=False)
            meta = dict(
                run=run,
                threads=threads,
                batch=batch,
                rep=rep,
                manifest=sha(encoded(p)),
                binary_sha256=sha(binary.read_bytes()),
                version=v,
                options=options,
                calls=[],
            )
            scores, digests, firsts = [], [], []
            for j in range(0, len(files), batch):
                group = files[j : j + batch]
                cmd = [
                    str(binary),
                    "--receptor",
                    "receptor.pdbqt",
                    "--gpu_batch",
                    *group,
                    "--dir",
                    run,
                    *options,
                ]
                start = time.monotonic()
                proc = subprocess.run(
                    cmd,
                    cwd=work,
                    env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    check=False,
                    timeout=600,
                )
                log = proc.stdout.decode(errors="replace")
                (out / f"b{j:04d}.log").write_text(log)
                call = dict(
                    start=j,
                    n=len(group),
                    returncode=proc.returncode,
                    elapsed_s=round(time.monotonic() - start, 4),
                    log_sha256=sha(proc.stdout),
                    warnings=len(re.findall(r"(?im)^.*(?:error|failed|warning).*?$", log)),
                )
                meta["calls"].append(call)
                proc.check_returncode()
                for file in group:
                    payload = (out / file.replace(".pdbqt", "_out.pdbqt")).read_bytes()
                    match = re.search(rb"REMARK VINA RESULT:\s+([-0-9.]+)", payload)
                    if payload and not match:
                        raise ValueError((run, file))
                    score = float(match[1]) if match else None
                    if score is not None and not math.isfinite(score):
                        raise ValueError((run, file, score))
                    scores.append(score)
                    digests.append(sha(payload))
                    firsts.append(sha(payload.split(b"ENDMDL")[0]))
            assert len(list(out.glob("*_out.pdbqt"))) == len(files) == len(scores)
            meta.update(
                scores=scores,
                empty_indices=[i for i, s in enumerate(scores) if s is None],
                output_set_sha256=sha(encoded(digests)),
                first_pose_set_sha256=sha(encoded(firsts)),
                score_sha256=sha(encoded(scores)),
            )
            dump(out / "result.json", meta)
            valid = [s for s in scores if s is not None]
            print(
                t,
                run,
                min(valid),
                max(valid),
                meta["empty_indices"],
                meta["score_sha256"][:12],
                round(sum(x["elapsed_s"] or 0 for x in meta["calls"]), 1),
                flush=True,
            )


def ranking(scores):
    return sorted(range(len(scores)), key=lambda i: (scores[i] is None, scores[i], i))


def describe(xs):
    return dict(min=min(xs), median=stats.median(xs), max=max(xs))


def metrics(scores, positives):
    n, a = len(scores), len(positives)
    order = ranking(scores)
    assert 0 < a < n
    cuts = {
        "top10": 10,
        "top25": 25,
        "top1pct": math.ceil(n / 100),
        "top5pct": math.ceil(n / 20),
        "floor1pct": n // 100,
        "floor5pct": n // 20,
    }
    sets = {}
    for name, k in cuts.items():
        top = order[:k]
        selected = [i for i in top if i in positives]
        cutoff = scores[order[k - 1]]
        sets[name] = dict(
            k=k,
            members=top,
            hits=selected,
            tp=len(selected),
            ef=len(selected) * n / (k * a),
            cutoff_score=cutoff,
            boundary_tie=scores[order[k]] == cutoff,
        )
    # Midrank AUROC. A lower score is better, a tied comparison contributes 1/2.
    wins = 0
    left = n - a
    for _, group in itertools.groupby(order, key=lambda i: scores[i]):
        block = list(group)
        hit = sum(i in positives for i in block)
        decoy = len(block) - hit
        left -= decoy
        wins += hit * (left + 0.5 * decoy)
    weights = [math.exp(-ALPHA * (j + 1) / n) for j in range(n)]
    actual = math.fsum(weights[j] for j, ix in enumerate(order) if ix in positives)
    upper, lower = math.fsum(weights[:a]), math.fsum(weights[-a:])
    summary = dict(
        EF1pct=sets["top1pct"]["ef"],
        EF5pct=sets["top5pct"]["ef"],
        AUROC=wins / (a * (n - a)),
        BEDROC80_5=(actual - lower) / (upper - lower),
        hits10=sets["top10"]["tp"],
        hits25=sets["top25"]["tp"],
        hits1pct=sets["top1pct"]["tp"],
        hits5pct=sets["top5pct"]["tp"],
    )
    return dict(metrics=summary, cuts=sets)


def pairwise(first, second):
    a, b = first["scores"], second["scores"]
    assert len(a) == len(b) and first["manifest"] == second["manifest"]
    row = dict(
        first=first["run"],
        second=second["run"],
        score_changes=sum(x != y for x, y in zip(a, b, strict=True)),
        max_abs_score_shift=max(
            abs(x - y) for x, y in zip(a, b, strict=True) if x is not None and y is not None
        ),
        same_files=first["output_set_sha256"] == second["output_set_sha256"],
        same_first_pose_files=first["first_pose_set_sha256"] == second["first_pose_set_sha256"],
        delta={m: second["metrics"][m] - x for m, x in first["metrics"].items()},
        changes={},
    )
    for k, c in first["cuts"].items():
        d = second["cuts"][k]
        s, t = set(c["members"]), set(d["members"])
        x, y = set(c["hits"]), set(d["hits"])
        row["changes"][k] = dict(
            n_replaced=len(s - t),
            jaccard=len(s & t) / len(s | t),
            n_active_lost=len(x - y),
            n_active_gained=len(y - x),
            active_lost=sorted(x - y),
            active_gained=sorted(y - x),
            n_active_symmetric_difference=len(x ^ y),
            tied_boundary=c["boundary_tie"] or d["boundary_tie"],
        )
    return row


def summarize(group):
    pairs = [pairwise(x, y) for x, y in itertools.combinations(group, 2)]
    assert len(pairs) == 10
    summary = dict(
        ranges={m: describe([r["metrics"][m] for r in group]) for m in group[0]["metrics"]},
        distinct_scores=len({r["score_sha256"] for r in group}),
        distinct_output_sets=len({r["output_set_sha256"] for r in group}),
        pairs=len(pairs),
        comparisons=pairs,
        varying_metrics={m: sum(p["delta"][m] != 0 for p in pairs) for m in group[0]["metrics"]},
        score_change_range=describe([p["score_changes"] for p in pairs]),
        by_cut={},
    )
    for k in group[0]["cuts"]:
        changes = [p["changes"][k] for p in pairs]
        lost = [i for c in changes for i in c["active_lost"]]
        gained = [i for c in changes for i in c["active_gained"]]
        summary["by_cut"][k] = dict(
            pairs_with_member_change=sum(c["n_replaced"] > 0 for c in changes),
            pairs_with_active_change=sum(c["n_active_symmetric_difference"] > 0 for c in changes),
            pairs_with_active_loss=sum(c["n_active_lost"] > 0 for c in changes),
            pairs_with_changed_count=sum(c["n_active_lost"] != c["n_active_gained"] for c in changes),
            lost_events=len(lost),
            gained_events=len(gained),
            distinct_lost=sorted(set(lost)),
            ever_changed=sorted(set(lost + gained)),
            boundary_tied_pairs=sum(c["tied_boundary"] for c in changes),
            loss_range=describe([c["n_active_lost"] for c in changes]),
            replacements=describe([c["n_replaced"] for c in changes]),
            jaccard=describe([c["jaccard"] for c in changes]),
        )
    return summary


def load_runs(work):
    p = manifest(work)
    positives = {i for i, x in enumerate(p["rows"]) if x["active"]}
    runs = []
    for threads, batch in CONDITIONS:
        for rep in range(1, 6):
            name = key(threads, batch, rep)
            rec = read(work / name / "result.json")
            assert rec["run"] == name and rec["manifest"] == sha(encoded(p))
            assert len(rec["scores"]) == len(p["rows"])
            assert all(c["returncode"] == 0 for c in rec["calls"])
            rec["empty_indices"] = [i for i, s in enumerate(rec["scores"]) if s is None]
            rec.update(metrics(rec["scores"], positives))
            runs.append(rec)
    return p, runs


def vina_one(job):
    from vina import Vina

    work, r, center = job
    model = Vina(sf_name="vina", cpu=1, seed=SEED, verbosity=0)
    model.set_receptor(str(work / "receptor.pdbqt"))
    model.set_ligand_from_file(str(work / (r["id"] + ".pdbqt")))
    model.compute_vina_maps(center=center, box_size=[SIZE] * 3, spacing=0.375)
    model.dock(exhaustiveness=4, n_poses=3)
    score = float(model.energies(n_poses=1)[0, 0])
    assert math.isfinite(score)
    return r["id"], score


def vina_check(work, jobs):
    p, runs = load_runs(work)
    subset = sorted(set().union(*(ranking(r["scores"])[:100] for r in runs)))
    with ProcessPoolExecutor(jobs) as pool:
        results = dict(pool.map(vina_one, [(work, p["rows"][i], p["center_A"]) for i in subset]))
    dump(
        work / "vina.json",
        dict(
            version=version("vina"),
            scores_by_id=results,
            size=len(subset),
            seed=SEED,
            n_poses=3,
            exhaustiveness=4,
            cpu_per_ligand=1,
            selection="Union of 15 Top-100 lists",
        ),
    )
    print(work.name, len(subset), flush=True)


def tabulate(data):
    for target in TARGETS:
        record = data["targets"][target]
        panel = record["manifest"]["rows"]
        a = sum(r["active"] for r in panel)
        for r in record["runs"]:
            yield dict(
                target=target,
                pdb=record["manifest"]["pdb"],
                n=len(panel),
                actives=a,
                omp=r["threads"],
                batch=r["batch"],
                replicate=r["rep"],
                k1pct=r["cuts"]["top1pct"]["k"],
                k5pct=r["cuts"]["top5pct"]["k"],
                empty=len(r["empty_indices"]),
                bond_alert_top10=len(set(r["cuts"]["top10"]["members"]) & set(r["closure_alerts"])),
                **r["metrics"],
                active_ids_top10="|".join(panel[i]["id"] for i in r["cuts"]["top10"]["hits"]),
                active_ids_top25="|".join(panel[i]["id"] for i in r["cuts"]["top25"]["hits"]),
                score_sha256=r["score_sha256"],
                manifest_sha256=r["manifest"],
            )


def cut_carbons(raw):
    groups = defaultdict(list)
    for line in raw.splitlines():
        if line.startswith("ATOM") and re.fullmatch(r"CG\d+", line.split()[-1]):
            groups[line.split()[-1]].append([float(line[j : j + 8]) for j in (30, 38, 46)])
    assert all(len(group) == 2 for group in groups.values())
    return {g: math.dist(*positions) for g, positions in groups.items()}


def damage_check(work, p, runs):
    cut = {}
    for i, r in enumerate(p["rows"]):
        pdbqt = (work / (r["id"] + ".pdbqt")).read_text()
        d = cut_carbons(pdbqt)
        if d:
            assert all(1.1 < x < 2.0 for x in d.values())
            cut[i] = d
    for r in runs:
        alerts = []
        observations = []
        for i in cut:
            if i in r["empty_indices"]:
                continue
            path = work / r["run"] / (p["rows"][i]["id"] + "_out.pdbqt")
            first = path.read_text().split("ENDMDL")[0]
            distances = cut_carbons(first)
            assert set(distances) == set(cut[i])
            if max(distances.values()) > 2:
                alerts.append(i)
            fields = {
                k: float(re.search("REMARK " + k + r":\s*([-0-9.]+)", first)[1])
                for k in ("INTER", "INTRA", "UNBOUND")
            }
            observations.append(dict(index=i, distances_A=distances, **fields))
        r.update(closure_alerts=alerts, closure_probe=observations)
    return [dict(index=i, input_distances_A=d) for i, d in cut.items()]


def restricted(p, runs, omit):
    # Keep the very same scores. Do not re-batch or fill in missing scores.
    indices = [i for i in range(len(p["rows"])) if i not in omit]
    positive = {j for j, i in enumerate(indices) if p["rows"][i]["active"]}
    subset = []
    for r in runs:
        values = [r["scores"][i] for i in indices]
        subset.append(dict(r, scores=values, score_sha256=sha(encoded(values)), **metrics(values, positive)))
    result = dict(n=len(indices), a=len(positive), omitted=sorted(omit), per_run={}, conditions={})
    for r in subset:
        result["per_run"][r["run"]] = dict(
            metrics=r["metrics"],
            active_indices={k: [indices[i] for i in c["hits"]] for k, c in r["cuts"].items()},
        )
    for th, b in CONDITIONS:
        group = [r for r in subset if (r["threads"], r["batch"]) == (th, b)]
        summary = summarize(group)
        for c in summary["by_cut"].values():
            for k in ("distinct_lost", "ever_changed"):
                c[k] = [indices[i] for i in c[k]]
        result["conditions"][f"t{th}_b{b}"] = {
            k: summary[k] for k in ("by_cut", "ranges", "pairs", "distinct_scores", "varying_metrics")
        }
    return result


def output_integrity(work, p, runs):
    smiles = re.compile(rb"(?m)^REMARK SMILES ([^\r\n]+)")
    inputs = [smiles.search((work / (row["id"] + ".pdbqt")).read_bytes())[1] for row in p["rows"]]
    for r in runs:
        mismatched = []
        blank = []
        hashes = []
        for i, row in enumerate(p["rows"]):
            raw = (work / r["run"] / (row["id"] + "_out.pdbqt")).read_bytes()
            hashes.append(sha(raw))
            if not raw:
                blank.append(i)
            elif not smiles.search(raw) or smiles.search(raw)[1] != inputs[i]:
                mismatched.append(i)
        assert sha(encoded(hashes)) == r["output_set_sha256"] and blank == r["empty_indices"]
        r["identity_remark_mismatch_indices"] = mismatched
        r["positive_scores"] = sum(x is not None and x > 0 for x in r["scores"])


def source_screen(base):
    # Structure-level collisions are tracked separately from the underlying SID-level labels.
    rejected = {}
    with tarfile.open(base / "full_data.tgz") as tar:
        for name in ("ESR1_ant", "MAPK1", "PPARG"):
            a, an = rows(tar.extractfile(name + "/actives.smi").read(), True)
            b, bn = rows(tar.extractfile(name + "/inactives.smi").read(), False)
            conflicts = sorted(set(a) & set(b))
            rejected[name] = dict(
                active=an,
                inactive=bn,
                n_conflicts=len(conflicts),
                conflicts=[
                    dict(smiles=s, active_sids=a[s]["sids"], inactive_sids=b[s]["sids"]) for s in conflicts
                ],
            )
    return rejected


def aggregate(targets):
    """Independent denominators by target and configuration. Never pool ranking scores."""
    results = {}
    for title, allowed in (
        ("parallel_64", {"t6_b64"}),
        ("parallel_256", {"t6_b256"}),
        ("parallel_both", {"t6_b64", "t6_b256"}),
        ("serial_64", {"t1_b64"}),
    ):
        groups = [
            (t, g) for t, panel in targets.items() for key, g in panel["conditions"].items() if key in allowed
        ]
        runs = [
            (panel["manifest"]["rows"], r)
            for panel in targets.values()
            for r in panel["runs"]
            if r["run"].rsplit("_", 1)[0] in allowed
        ]
        out = dict(
            pairs=sum(g["pairs"] for _, g in groups),
            runs=len(runs),
            ligand_jobs=sum(len(rows) for rows, _ in runs),
            calls=sum(len(r["calls"]) for _, r in runs),
            zero_bytes=sum(len(r["empty_indices"]) for _, r in runs),
            empty_active=sum(rows[i]["active"] for rows, r in runs for i in r["empty_indices"]),
            mismatched_smiles=sum(len(r["identity_remark_mismatch_indices"]) for _, r in runs),
            warned_calls=sum(c["warnings"] > 0 for _, r in runs for c in r["calls"]),
            closure_checks=sum(len(r["closure_probe"]) for _, r in runs),
            closure_alerts=sum(len(r["closure_alerts"]) for _, r in runs),
            by_cut={},
        )
        for k in groups[0][1]["by_cut"]:
            items = [(t, g["by_cut"][k]) for t, g in groups]
            counts = {
                f: sum(item[f] for _, item in items)
                for f in (
                    "lost_events",
                    "gained_events",
                    "pairs_with_active_loss",
                    "pairs_with_active_change",
                    "pairs_with_member_change",
                    "pairs_with_changed_count",
                    "boundary_tied_pairs",
                )
            }
            for label in ("ever_changed", "distinct_lost"):
                counts[label] = len({(t, i) for t, item in items for i in item[label]})
            for condition in ("all_runs_scored", "all_runs_scored_no_ring_cuts"):
                counts[condition + "_pairs_with_active_change"] = sum(
                    g["by_cut"][k]["pairs_with_active_change"]
                    for panel in targets.values()
                    for key, g in panel["sensitivity"][condition]["conditions"].items()
                    if key in allowed
                )
            out["by_cut"][k] = counts
        results[title] = out
    return results


def report(base, out, recheck=None):
    from rdkit.ML.Scoring import Scoring
    from scipy.stats import rankdata, spearmanr

    data = dict(
        archive=dict(url=ARCHIVE, sha256=ARCHIVE_SHA, bytes=(base / "full_data.tgz").stat().st_size),
        source_index="https://drugdesign.unistra.fr/LIT-PCBA/",
        units="scores in kcal/mol, lengths in angstrom",
        protocol=dict(
            seed=SEED,
            mode="fast",
            threads_and_batches=CONDITIONS,
            replicates=5,
            tie_break="Lower score, then ascending zero-based manifest index. AUROC awards half credit.",
            sampling="Canonical isomeric SMILES, molecular-weight deciles sorted by (MW rounded to 4 decimals, SMILES). Lowest 100 SHA256(seed|sample|target|smiles) per decile. Order by SHA256(seed|order|target|smiles).",
            indices="All hit lists, lost and gained indices address manifest.rows (zero based). SIDs refer to LIT-PCBA source lines.",
            pair_order="Ten i<j replicate pairs per condition. Loss is i minus j. Gain is j minus i. Pairs share runs.",
            missing="Zero-byte output is null, tied last in full panel, outside shortlists. Sensitivity uses complete cases across all runs.",
            closure="Distance between CGn carbons for each Meeko cut in first pose, >2 A flags disrupted closure. Sensitivity removes all such inputs regardless of output.",
            alpha=ALPHA,
            cutoffs="ceil for both primary fractions. floor reported separately.",
            ligand="RDKit ETKDGv3, fixed seed, explicit hydrogens, Meeko 0.9.0 defaults",
            receptor="RCSB ATOM, specified chains, heavy atoms, blank or A altloc. Meeko rigid. No HETATM, waters or metals. Center is the chain A ligand heavy-atom mean.",
        ),
        excluded_before_scoring=source_screen(base),
        targets={},
    )
    for t in TARGETS:
        work = base / t
        p, runs = load_runs(work)
        y = [x["active"] for x in p["rows"]]
        a, n = sum(y), len(y)
        for rec in runs:
            order = ranking(rec["scores"])
            bed = Scoring.CalcBEDROC([[y[i]] for i in order], 0, ALPHA)
            ranks = rankdata([-s if s is not None else -math.inf for s in rec["scores"]])
            auc = (sum(r for r, hit in zip(ranks, y, strict=True) if hit) - a * (a + 1) / 2) / (a * (n - a))
            assert (
                abs(auc - rec["metrics"]["AUROC"]) < 1e-12 and abs(bed - rec["metrics"]["BEDROC80_5"]) < 1e-12
            )
        conditions = {
            f"t{th}_b{b}": summarize([r for r in runs if (r["threads"], r["batch"]) == (th, b)])
            for th, b in CONDITIONS
        }
        output_integrity(work, p, runs)
        cuts = damage_check(work, p, runs)
        empty = {i for r in runs for i in r["empty_indices"]}
        sensitivity = {
            "all_runs_scored": restricted(p, runs, empty),
            "all_runs_scored_no_ring_cuts": restricted(p, runs, empty | {q["index"] for q in cuts}),
        }
        rec = dict(
            manifest=p,
            manifest_sha256=sha(encoded(p)),
            runs=runs,
            conditions=conditions,
            cut_ligands=cuts,
            sensitivity=sensitivity,
        )
        rec["manifest_file_sha256"] = sha((work / "manifest.json").read_bytes())
        if recheck is not None:
            again = manifest(recheck / t)
            assert again == p
            rec["independent_preparation"] = dict(
                matching_ligands=len(p["rows"]),
                matching_receptor=True,
                manifest_file_sha256=sha((recheck / t / "manifest.json").read_bytes()),
            )
            assert rec["independent_preparation"]["manifest_file_sha256"] == rec["manifest_file_sha256"]
        if (work / "vina.json").exists():
            ref = read(work / "vina.json")
            subset = [i for i, r in enumerate(p["rows"]) if r["id"] in ref["scores_by_id"]]
            scores = [ref["scores_by_id"][p["rows"][i]["id"]] for i in subset]
            top = {subset[i] for i in ranking(scores)[:10]}
            ref.update(
                top10=sorted(top),
                top10_hits=sorted(i for i in top if y[i]),
                comparisons=[
                    dict(
                        run=r["run"],
                        spearman_on_union=float(
                            spearmanr(
                                [r["scores"][i] if r["scores"][i] is not None else math.inf for i in subset],
                                scores,
                            ).statistic
                        ),
                        overlap10=len(top & set(r["cuts"]["top10"]["members"])),
                    )
                    for r in runs
                ],
            )
            rec["vina"] = ref
        data["targets"][t] = rec
    data["aggregate"] = aggregate(data["targets"])
    out.mkdir(exist_ok=True, parents=True)
    (out / OUTPUT).write_text(json.dumps(data, sort_keys=True, allow_nan=False, indent=2) + "\n")
    entries = list(tabulate(data))
    with (out / TABLE).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(entries[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(entries)
    verify(out)


def verify(out):
    x = read(out / OUTPUT)
    assert x["archive"]["sha256"] == ARCHIVE_SHA and set(x["targets"]) == set(TARGETS)
    binaries = set()
    for t, record in x["targets"].items():
        p = record["manifest"]
        assert sha(encoded(p)) == record["manifest_sha256"]
        assert sha(encoded(p) + "\n") == record["manifest_file_sha256"]
        if "independent_preparation" in record:
            assert record["independent_preparation"]["manifest_file_sha256"] == record["manifest_file_sha256"]
        panel = p["rows"]
        pos = {i for i, r in enumerate(panel) if r["active"]}
        assert len(pos) == TARGETS[t][1] and len(panel) == len(pos) + 1000 == len(
            {r["smiles"] for r in panel}
        )
        assert all(sum(r.get("mw_decile") == d for r in panel) == 100 for d in range(10))
        for th, b in CONDITIONS:
            group = [r for r in record["runs"] if (r["threads"], r["batch"]) == (th, b)]
            assert [r["rep"] for r in group] == list(range(1, 6))
            for r in group:
                binaries.add(r["binary_sha256"])
                assert r["manifest"] == record["manifest_sha256"] and r["run"] == key(th, b, r["rep"])
                assert len(r["scores"]) == len(panel) and sha(encoded(r["scores"])) == r["score_sha256"]
                assert [(c["start"], c["n"], c["returncode"]) for c in r["calls"]] == [
                    (j, min(b, len(panel) - j), 0) for j in range(0, len(panel), b)
                ]
                actual = metrics(r["scores"], pos)
                assert actual["cuts"] == r["cuts"]
                for m, v in actual["metrics"].items():
                    assert abs(v - r["metrics"][m]) < 1e-12
            assert record["conditions"][f"t{th}_b{b}"] == summarize(group)
        for r in record["runs"]:
            assert r["positive_scores"] == sum(x is not None and x > 0 for x in r["scores"])
            assert r["empty_indices"] == [i for i, s in enumerate(r["scores"]) if s is None]
            assert r["closure_alerts"] == [
                x["index"] for x in r["closure_probe"] if max(x["distances_A"].values()) > 2
            ]
        empty = {i for r in record["runs"] for i in r["empty_indices"]}
        for k, omitted in [
            ("all_runs_scored", empty),
            ("all_runs_scored_no_ring_cuts", empty | {q["index"] for q in record["cut_ligands"]}),
        ]:
            assert record["sensitivity"][k] == restricted(p, record["runs"], omitted)
        if "vina" in record:
            ids = set().union(*[{panel[i]["id"] for i in ranking(r["scores"])[:100]} for r in record["runs"]])
            assert set(record["vina"]["scores_by_id"]) == ids
    assert len(binaries) == 1
    assert x["aggregate"] == aggregate(x["targets"])
    expected = [{k: str(v) for k, v in row.items()} for row in tabulate(x)]
    with (out / TABLE).open() as f:
        assert list(csv.DictReader(f)) == expected and len(expected) == 45
    print(f"Verified manifests, {len(expected)} runs, metrics, {len(expected) * 2} paired contrasts and CSV.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["fetch", "prepare", "dock", "vina", "report", "verify"])
    parser.add_argument("work", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--recheck", type=Path)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--target", choices=list(TARGETS))
    args = parser.parse_args()
    base = args.work.resolve()
    if args.stage == "fetch":
        return fetch_inputs(base)
    if args.stage == "verify":
        return verify(base)
    if args.stage == "report":
        return report(base, args.out or base, args.recheck)
    for t in [args.target] if args.target else TARGETS:
        if args.stage == "prepare":
            prepare(base, t, args.jobs)
            receptor(base, t)
        elif args.stage == "dock":
            os.environ["OMP_DYNAMIC"] = "FALSE"
            dock(base, t, args.binary)
        else:
            vina_check(base / t, args.jobs)


if __name__ == "__main__":
    main()
