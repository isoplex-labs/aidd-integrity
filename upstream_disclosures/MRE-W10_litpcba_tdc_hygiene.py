#!/usr/bin/env python3
"""Local embargo. LIT-PCBA record and query audit, fixed-score docking replay and TDC scaffold ablation.
The default action verifies the public evidence without chemistry packages or a network.
"""

import argparse
import ast
import csv
import hashlib
import json
import math
import os
import statistics
import struct
import sys
import subprocess
import tarfile
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORT = "w10_litpcba_and_tdc_hygiene.json"
LC = "w10_litpcba_15targets_hygiene.csv"
TC = "w10_tdc_admet_hygiene.csv"
TARGETS = "ADRB2 ALDH1 ESR1_ago ESR1_ant FEN1 GBA IDH1 KAT2A MAPK1 MTORC1 OPRK1 PKM2 PPARG TP53 VDR".split()
SETS = "caco2_wang lipophilicity_astrazeneca solubility_aqsoldb ppbr_az clearance_hepatocyte_az herg ames bbb_martins".split()
CLASS = set(SETS[-3:])
TDC = "https://raw.githubusercontent.com/mims-harvard/TDC/c310c35f27e3f506411018ac43d97b8ba23ca652/tdc/"
DEEPCHEM = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/"
INPUTS = {
    "metadata.py": (TDC + "metadata.py", "f169cd7464eb5e8ba4339015c65aaf614d52356c5ff42872b89821c278cc692c"),
    "Lipophilicity.csv": (
        DEEPCHEM + "Lipophilicity.csv",
        "aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd",
    ),
    "BBBP.csv": (DEEPCHEM + "BBBP.csv", "d07a38487aeac5cee5508413e468043ef3097451d2a112701c2d60be9ec6b662"),
    "full_data.tgz": (
        "https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz",
        "93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d",
    ),
    "tdc.tar.gz": (
        "https://zenodo.org/api/records/20180944/files/tdc_admet_group_2026-03-24.tar.gz/content",
        "8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b",
    ),
    "split.py": (TDC + "utils/split.py", "305720758c10d93e8706d88e26c62708dfd6f59d261a8a515a1d50a425eda25a"),
    "base_group.py": (
        TDC + "benchmark_group/base_group.py",
        "f0a5e3afa59836b681bab42dfa1aaf8eabd56b0adc12593ee88ebe48ef552a65",
    ),
    "w8_litpcba_vs_enrichment.json": (
        "evidence/codex_w8/w8_litpcba_vs_enrichment.json",
        "e4a8c64a4c03a5301b8ae4b001b95b7e5e3c9a236a86a22bcd3b3efda080dd62",
    ),
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def digest(p):
    return sha(Path(p).read_bytes())


def packed(x):
    return json.dumps(x, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()


def dump(file, obj):
    Path(file).write_bytes(packed(obj) + b"\n")


def table(file, rows):
    with Path(file).open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def prepare(only=None):
    for name, (url, h) in INPUTS.items():
        if only is not None and name not in only:
            continue
        file = Path("raw") / name
        if not file.exists():
            if url.startswith("http"):
                urllib.request.urlretrieve(url, file)
            else:
                file.write_bytes((ROOT / url).read_bytes())
        assert digest(file) == h, name
        if name.endswith(("tgz", ".tar.gz")):
            with tarfile.open(file) as ar:
                ar.extractall("raw/lit" if name.endswith("tgz") else "raw", filter="data")


def init_rd():
    global Chem, DS, STD, fp, chooser, uncharge, taut
    from rdkit import Chem, DataStructs as DS
    from rdkit.Chem.MolStandardize import rdMolStandardize as STD
    from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

    fp = GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    chooser, uncharge = STD.LargestFragmentChooser(preferOrganic=True), STD.Uncharger()
    taut = STD.TautomerEnumerator()


def keys(m):
    iso = Chem.MolToSmiles

    def flat(n):
        z = Chem.Mol(n)
        Chem.RemoveStereochemistry(z)
        return iso(z)

    parent = uncharge.uncharge(chooser.choose(m))
    Chem.SanitizeMol(parent)
    return iso(m), flat(m), iso(parent), flat(parent)


def lit_keys(batch):
    data = {}
    for s in batch:
        m = Chem.MolFromSmiles(s)
        if m is None:
            u = Chem.MolFromSmiles(s, sanitize=False)
            reason = "parse" if u is None else str(Chem.SanitizeMol(u, catchErrors=True))
            data[s] = (None, reason)
        else:
            data[s] = (*keys(m), fp.GetFingerprint(m).ToBinary())
    return data


def cache_lit(jobs):
    # Hash the exact input token, reusing chemistry only for byte-identical SMILES.
    import pickle
    from rdkit import rdBase

    assert digest("raw/full_data.tgz") == INPUTS["full_data.tgz"][1]
    all_s = sorted(
        {line.split()[0] for p in Path("raw/lit").glob("*/*s.smi") for line in p.read_text().splitlines()}
    )
    print("LIT-PCBA distinct input strings", len(all_s), flush=True)
    with ProcessPoolExecutor(max_workers=jobs, initializer=init_rd) as pool:
        for i, d in enumerate(pool.map(lit_keys, (all_s[k : k + 3000] for k in range(0, len(all_s), 3000)))):
            # Run-local optimization only. The evidence verifier never loads pickles.
            with open(f"work/lit-{i:04}.pkl", "wb") as f:
                pickle.dump((rdBase.rdkitVersion, d), f)
    dump("work/lit-index.json", dict(n=len(all_s), nfiles=i + 1, sha256=sha(packed(all_s))))


def rank_metrics(scores, labels):
    """Descending score, fractional boundary, expected BEDROC over random within-tie permutations."""
    import numpy as np

    y = np.asarray(labels, dtype=float)
    s = np.asarray(scores, dtype=float)
    assert len(s) == len(y) and not np.isnan(s).any()
    n = len(s)
    a = int(y.sum())
    order = np.argsort(-s, kind="stable")
    s, y = s[order], y[order]
    i = np.r_[0, np.flatnonzero(s[1:] != s[:-1]) + 1]
    size = np.diff(np.r_[i, n])
    pos = np.add.reduceat(y, i)
    y = np.repeat(pos / size, size)
    k = n // 100
    hit = float(y[:k].sum())
    auc = 1 - (np.sum(pos * (i + (size + 1) / 2)) - a * (a + 1) / 2) / (a * (n - a))
    w = np.exp(-80.5 * np.arange(1, n + 1) / n)
    bed = (np.sum(w * y) - w[-a:].sum()) / (w[:a].sum() - w[-a:].sum())
    return dict(n=n, actives=a, k=k, hits=hit, ef1=hit * n / (k * a), auroc=float(auc), bedroc80_5=float(bed))


def replay_docking(source):
    # Same molecules, poses and score per isomeric identity. Restore measured record multiplicities only.
    d = json.loads(source.read_bytes())
    assert digest(source) == INPUTS[source.name][1] and d["archive"]["sha256"] == INPUTS["full_data.tgz"][1]
    result = {}
    for target, item in d["targets"].items():
        r = item["manifest"]["rows"]
        counts = {}
        for tag, value in [("actives", True), ("inactives", False)]:
            p = Path("raw/lit") / target / (tag + ".smi")
            assert digest(p) == item["manifest"]["input_counts"][tag]["sha256"]
            lines = p.read_text().splitlines()
            for mol in r:
                if mol["active"] == value:
                    assert [lines[i - 1].split()[1] for i in mol["lines_1based"]] == mol["sids"]
                    counts[mol["id"]] = len(mol["sids"])
        res = []
        for run in item["runs"]:
            assert sha(packed(run["scores"])) == run["score_sha256"]
            scores = [-v if v is not None else -math.inf for v in run["scores"]]
            indices = [i for i, q in enumerate(r) for _ in range(counts[q["id"]])]
            labels = [int(x["active"]) for x in r]
            u = rank_metrics(scores, labels)
            m = rank_metrics([scores[i] for i in indices], [labels[i] for i in indices])
            res.append(
                dict(
                    run=run["run"],
                    binary_sha256=run["binary_sha256"],
                    score_sha256=run["score_sha256"],
                    missing=len(run["empty_indices"]),
                    unique=u,
                    raw_weight=m,
                    raw_minus_unique={k: m[k] - u[k] for k in ("ef1", "auroc", "bedroc80_5")},
                )
            )
        result[target] = dict(
            multiplicity={r["id"]: r["lines_1based"] for r in item["manifest"]["rows"] if len(r["sids"]) > 1},
            runs=res,
        )
    return result


def queries(path):
    # The MOL2 dialect is heterogeneous. Keep reader failures visible even when a second reader succeeds.
    refs, meta = [], []
    for f in sorted(path.glob("*_ligand.mol2")):
        m = Chem.MolFromMol2File(str(f))
        item = dict(template=f.name[:4], sha256=digest(f), rdkit_read=m is not None)
        if m is None:
            p = subprocess.run(["obabel", "-imol2", str(f), "-osmi"], text=True, capture_output=True)
            t = p.stdout.split()
            item.update(obabel_exit=p.returncode, obabel_output_sha256=sha(p.stdout.encode()))
            if p.returncode == 0 and t:
                m = Chem.MolFromSmiles(t[0])
                item["obabel_smiles"] = t[0]
            item["obabel_rdkit_read"] = m is not None
            m = ccd_query(f, item)
        if m is not None:
            item.update(smiles=Chem.MolToSmiles(m), heavy=m.GetNumHeavyAtoms())
            refs.append((item["template"], fp.GetFingerprint(m)))
        meta.append(item)
    return refs, meta


def analyze_lit(target):
    import numpy as np

    init_rd()
    path = Path("raw/lit") / target
    queries_fp, meta = queries(path)
    sids = []
    labels = []
    rows = []
    fps = []
    invalid = []
    row = {"target": target}
    hashes = {}
    for positive, tag in [(True, "actives"), (False, "inactives")]:
        f = path / (tag + ".smi")
        hashes[tag] = digest(f)
        lines = f.read_text().splitlines()
        row["raw_" + tag] = len(lines)
        row["unique_input_" + tag] = len({s.split()[0] for s in lines})
        for num, line in enumerate(lines, 1):
            s, sid = line.split()
            v = LIT[s]
            if v[0] is None:
                invalid.append([tag, num, sid, s, v[1]])
                continue
            sids.append((sid, num, s))
            labels.append(int(positive))
            rows.append(v[:4])
            fps.append(DS.ExplicitBitVect(v[4]))
    row.update(
        valid=len(rows),
        parse_failed=len(invalid),
        invalid_valence=sum("PROPERTIES" in r[-1] for r in invalid),
        multicomponent=sum("." in x[0] for x in rows),
        rdkit_template_failed=sum(not q["rdkit_read"] for q in meta),
        queries=len(queries_fp),
        total_templates=len(meta),
    )
    assert queries_fp, target
    y = np.asarray(labels)
    sims = np.array([DS.BulkTanimotoSimilarity(q, fps) for _, q in queries_fp])
    scores = sims.max(axis=0)
    near = []
    for j, i in zip(*np.nonzero(sims[:, : int(y.sum())] >= 0.85)):
        template = next(t for t in meta if t["template"] == queries_fp[j][0])
        query = keys(Chem.MolFromSmiles(template["smiles"]))
        near.append(
            dict(
                template=queries_fp[j][0],
                active_sid=sids[i][0],
                line=sids[i][1],
                similarity=float(sims[j, i]),
                active_smiles=rows[i][0],
                same_iso=rows[i][0] == query[0],
                same_2d=rows[i][1] == query[1],
            )
        )
    for threshold in [85, 90]:
        sel = np.flatnonzero((scores >= threshold / 100) & (y == 1))
        row[f"near{threshold}_active_records"] = len(sel)
        row[f"near{threshold}_active_unique"] = len({rows[i][0] for i in sel})
        row[f"near{threshold}_pairs"] = sum(e["similarity"] >= threshold / 100 for e in near)
    row["max_active_similarity"] = float(scores[y == 1].max())
    metrics = {"records": rank_metrics(scores, y)}
    # Expose the substitution sensitivity of the template score, including unmatched CCD graphs.
    for label, keep in [
        ("rdkit_only", lambda t: t["rdkit_read"]),
        ("graph_matched", lambda t: t.get("heavy_graph_match", True)),
    ]:
        ok = [i for i, x in enumerate(meta) if keep(x)]
        if ok:
            q = sims[ok].max(axis=0)
            metrics[label] = rank_metrics(q, y)
            metrics[label]["near85_active_records"] = int(((q >= 0.85) & (y == 1)).sum())
    conflicts = {}

    def case(i):
        return [labels[i], sids[i][0], sids[i][1], rows[i][0]]

    for index, name in enumerate(("iso", "connectivity", "parent", "parent_2d")):
        a, b = Counter(), Counter()
        for r, l in zip(rows, labels):
            (a if l else b)[r[index]] += 1
        bad = set(a) & set(b)
        row[name + "_unique"] = len(a) + len(b) - len(bad)
        row[name + "_actives"] = len(a)
        row[name + "_inactives"] = len(b)
        row[name + "_excess_active"] = int(y.sum()) - len(a)
        row[name + "_excess_inactive"] = len(y) - int(y.sum()) - len(b)
        row[name + "_conflicts"] = len(bad)
        row[name + "_conflict_rows"] = sum(a[k] + b[k] for k in bad)
        both = defaultdict(list)
        for i, r in enumerate(rows):
            if r[index] in bad:
                both[r[index]].append(case(i))
        conflicts[name] = dict(both)
        if index in (1, 3):
            # Count only conflicts that are invisible at the matched stereo-preserving level.
            strict = index - 1
            u = defaultdict(set)
            v = defaultdict(set)
            for r, l in zip(rows, labels):
                if r[index] in bad:
                    (u if l else v)[r[index]].add(r[strict])
            row[name + "_only_conflicts"] = sum(not u[k] & v[k] for k in bad)
        if index in (0, 3):
            # First occurrence is fixed by file order. Drop every cross-label group in the clean arm.
            seen = set()
            selected = []
            for i, r in enumerate(rows):
                if r[index] not in bad and r[index] not in seen:
                    selected.append(i)
                    seen.add(r[index])
            metrics[name + "_clean"] = rank_metrics(scores[selected], y[selected])
            if index == 0:
                within = list(dict.fromkeys(zip((r[0] for r in rows), labels)))
                original = dict(zip(zip((r[0] for r in rows), labels), scores))
                metrics["iso_within_label"] = rank_metrics(
                    [original[k] for k in within], [k[1] for k in within]
                )
                filtered = [i for i in selected if scores[i] < 0.85]
                if sum(y[filtered]) and len(filtered) >= 100:
                    metrics["iso_clean_below85"] = rank_metrics(scores[filtered], y[filtered])
    for k in ["ef1", "auroc", "bedroc80_5"]:
        row["raw_" + k] = metrics["records"][k]
        row["clean_" + k] = metrics["iso_clean"][k]
        row["raw_minus_clean_" + k] = row["raw_" + k] - row["clean_" + k]
    item = dict(
        summary=row,
        smiles_sha256=hashes,
        invalid=invalid,
        opposite_labels=conflicts,
        templates=meta,
        max_similarity_le_f64_sha256=sha(scores.astype("<f8").tobytes()),
        near_pairs=near,
        vs=metrics,
    )
    dump("work/lit_" + target + ".json", item)
    return row


def run_lit(jobs):
    import multiprocessing as mp
    import pickle
    from rdkit import rdBase

    global LIT
    LIT = {}
    spec = json.loads(Path("work/lit-index.json").read_text())
    for i in range(spec["nfiles"]):
        with open(f"work/lit-{i:04}.pkl", "rb") as f:
            version, part = pickle.load(f)
            assert version == rdBase.rdkitVersion
            LIT.update(part)
    assert len(LIT) == spec["n"] and sha(packed(sorted(LIT))) == spec["sha256"]
    with ProcessPoolExecutor(max_workers=min(jobs, 8), mp_context=mp.get_context("fork")) as pool:
        for r in pool.map(analyze_lit, TARGETS):
            print(r["target"], r["iso_conflicts"], r["iso_excess_active"], r["queries"], flush=True)
    dump("work/dock.json", replay_docking(Path("raw/w8_litpcba_vs_enrichment.json")))


LEVELS = ("iso", "connectivity", "parent", "parent_2d", "tautomer", "tautomer_2d")
ARMS = ("raw", "purge", "size_control", "clean")


def tdc_split(df, seed):
    # Run only the pinned scaffold routine. The seed and fractions are those of BenchmarkGroup.
    file = Path("raw/split.py")
    assert digest(file) == INPUTS["split.py"][1]
    assert digest("raw/base_group.py") == INPUTS["base_group.py"][1]
    func = next(
        x
        for x in ast.parse(file.read_text()).body
        if isinstance(x, ast.FunctionDef) and x.name == "create_scaffold_split"
    )
    ns = {"print_sys": print}
    exec(compile(ast.Module([func], type_ignores=[]), "split.py", "exec"), ns)
    return ns["create_scaffold_split"](df, seed, frac=[0.875, 0.125, 0.0], entity="Drug")


def prep_dataset(ds):
    import pandas as pd
    import numpy as np
    from rdkit.Chem.Scaffolds import MurckoScaffold

    init_rd()
    folder = Path("raw/admet_group") / ds
    files = [folder / (p + ".csv") for p in ("train_val", "test")]
    tv, te = [pd.read_csv(f) for f in files]
    tv["row"] = np.arange(len(tv))
    te["row"] = np.arange(len(tv), len(tv) + len(te))
    df = pd.concat([tv, te], ignore_index=True)
    labels = df.Y.to_numpy(dtype=float)
    assert np.isfinite(labels).all()
    meta = dict(
        dataset=ds,
        files={p.name: digest(p) for p in files},
        n=len(df),
        train_val=len(tv),
        test=len(te),
        unit={"ppbr_az": "percent", "clearance_hepatocyte_az": "native clearance"}.get(
            ds, "binary" if ds in CLASS else "log scale"
        ),
    )
    inv = []
    taut_limits = []
    groups = {k: defaultdict(list) for k in LEVELS}
    scaffold = []
    feats = np.zeros((len(df), 2048), np.uint8)
    taut.SetRemoveBondStereo(False)
    taut.SetRemoveSp3Stereo(False)
    simple = STD.TautomerEnumerator()
    for idx, s in enumerate(df.Drug):
        m = Chem.MolFromSmiles(s)
        if m is None:
            inv.append(idx)
            scaffold.append(None)
            continue
        scaffold.append(MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False))
        feats[idx] = fp.GetFingerprintAsNumPy(m)
        ks = keys(m)
        p = Chem.MolFromSmiles(ks[2])
        flat = Chem.MolFromSmiles(ks[3])

        def canonicalize(mol, enumerator, name):
            result = enumerator.Enumerate(mol)
            if str(result.status) != "Completed":
                taut_limits.append([idx, name, str(result.status), len(result)])
            return Chem.MolToSmiles(enumerator.PickCanonical(result))

        ts = canonicalize(p, taut, "stereo")
        tf = canonicalize(flat, simple, "flat")
        for k, v in zip(LEVELS, (*ks, ts, tf), strict=True):
            groups[k][v].append(idx)
    meta.update(
        invalid=inv,
        tautomer_limits=taut_limits,
        feature_sha256=sha(feats.tobytes()),
        y_sha256=sha(labels.astype("<f8").tobytes()),
    )
    assert all(i >= len(tv) for i in inv), (ds, inv)
    meta["invalid_rows"] = [
        dict(
            index0=i - len(tv),
            smiles=df.Drug[i],
            y=labels[i],
            reason=[
                q.Message()
                for q in Chem.DetectChemistryProblems(Chem.MolFromSmiles(df.Drug[i], sanitize=False))
            ],
        )
        for i in inv
    ]
    meta["scorable_test"] = len(te) - len(inv)
    meta["identity"] = {}
    meta["duplicate_rows"] = {}
    test = set(te.row) - set(inv)
    for k, group in groups.items():
        pairs = {s: v for s, v in group.items() if len(v) > 1}

        def discord(v):
            if ds in CLASS:
                return bool(np.ptp(labels[v]) > 0)
            if ds == "ppbr_az":
                return bool(np.ptp(labels[v]) > 10.0)
            if ds == "clearance_hepatocyte_az":
                return bool(np.ptp(np.log10(labels[v])) > 1.0)
            return bool(np.ptp(labels[v]) > 1.0)

        cross = [(s, v) for s, v in pairs.items() if test.intersection(v) and set(v) - test]
        meta["identity"][k] = dict(
            unique=len(group),
            duplicate_groups=len(pairs),
            excess=sum(len(v) - 1 for v in pairs.values()),
            discordant=sum(discord(v) for v in pairs.values()),
            unequal=sum(len(set(labels[v])) > 1 for v in pairs.values()),
            largest_spread=max((float(np.ptp(labels[v])) for v in pairs.values()), default=0),
            trainval_test_groups=len(cross),
            trainval_test_rows=sum(len(test.intersection(v)) for _, v in cross),
            trainval_test_discordant=sum(discord(v) for _, v in cross),
        )
        meta["duplicate_rows"][k] = [
            dict(key=s, rows=v, y=labels[v].tolist(), discordant=discord(v)) for s, v in pairs.items()
        ]
    meta["witnesses"] = {
        str(i): dict(
            smiles=df.Drug[i],
            scaffold=scaffold[i],
            split="test" if i in test else "train_val",
            index0=i - len(tv) if i in test else i,
        )
        for i in sorted({i for g in groups.values() for v in g.values() if len(v) > 1 for i in v})
    }
    # Union-find enforces transitive closure across representation changes.
    parent = list(range(len(df)))

    def root(i):
        while i != parent[i]:
            i = parent[i]
        return i

    for g in groups.values():
        for v in g.values():
            for i in v[1:]:
                parent[root(i)] = root(v[0])
    ids = [root(i) for i in range(len(df))]
    meta["union_unique"] = len(set(ids)) - len(inv)

    def unique(indices, avoid):
        seen = set(avoid)
        out = []
        for i in indices:
            if ids[i] not in seen:
                out.append(i)
                seen.add(ids[i])
        return out

    testids = {ids[i] for i in test}
    meta["splits"] = []
    for seed in range(1, 6):
        sp = tdc_split(tv, seed)
        tr, va = [sp[k].row.tolist() for k in ("train", "valid")]
        assert sorted(tr + va) == list(range(len(tv)))
        train = set(tr)
        valid = set(va)
        assert not set(scaffold[i] for i in train) & set(scaffold[i] for i in valid)
        test_rows = sorted(test)
        clean_test = unique(test_rows, set())
        clean_valid = unique(va, testids)
        clean = unique(tr, testids | {ids[i] for i in clean_valid})
        purged = [i for i in tr if ids[i] not in testids]
        removed = [i for i in tr if ids[i] in testids]
        matched = set()
        rng = np.random.default_rng(10000 + seed)
        for i in removed:
            pool = [j for j in purged if j not in matched and (ds not in CLASS or labels[j] == labels[i])]
            matched.add(int(rng.choice(pool)))
        control = [i for i in tr if i not in matched]
        counts = {}
        for name, g in groups.items():
            v = [set(x) for x in g.values() if len(x) > 1]
            counts[name] = {
                label: sum(bool(s & one and s & two) for s in v)
                for label, one, two in [
                    ("train_valid", train, valid),
                    ("train_test", train, test),
                    ("valid_test", valid, test),
                ]
            }
        split = dict(
            seed=seed,
            train=len(tr),
            valid=len(va),
            clean_train=len(clean),
            clean_valid=len(clean_valid),
            clean_test=len(clean_test),
            train_test_removed=removed,
            size_control_removed=sorted(matched),
            overlap=counts,
            test_overlap=[i - len(tv) for i in test_rows if ids[i] in {ids[j] for j in removed}],
            duplicate_train_rows=sorted(train.intersection(int(i) for i in meta["witnesses"])),
            duplicate_valid_rows=sorted(valid.intersection(int(i) for i in meta["witnesses"])),
        )
        idx = dict(
            raw=tr,
            purge=purged,
            size_control=control,
            clean=clean,
            valid=va,
            clean_valid=clean_valid,
            test=test_rows,
            clean_test=clean_test,
            invalid=inv,
        )
        split["indices_sha256"] = {k: sha(packed(v)) for k, v in idx.items()}
        assert not {ids[i] for i in clean} & {ids[i] for i in clean_valid + test_rows}
        assert not {ids[i] for i in clean_valid} & testids
        meta["splits"].append(split)
        dump(f"work/{ds}_{seed}_ids.json", idx)
    dump("work/" + ds + ".json", meta)
    np.savez("work/" + ds + ".npz", x=feats, y=labels)
    return (ds, meta["identity"]["iso"], meta["identity"]["tautomer_2d"], len(taut_limits))


CCD = dict(
    zip(
        "2xwd 2xwe 3r8a 4i3l 4jpg 4jt5 4qp3 4qp4 4umx 4wp7 4wpn 4x4l 4xs3 5ax3 5buj 5de1 5g4o 5h84 5tei 5y2t 5z5s 6chw".split(),
        "LGS AMF HIG 1BZ 1OX P2X 36Q 36O VVS 3SR 3ST 3XG 42W 5ID 4VB 59D O80 1VU M39 8LX RTE F3D".split(),
        strict=True,
    )
)


def ccd_query(f, item):
    import networkx as nx
    import shlex

    code = CCD[item["template"]]
    base = Path("raw/ccd")
    pdb = base / (item["template"].upper() + ".pdb")
    cif = base / (code + ".cif")
    assert any(l[17:20].strip() == code for l in pdb.read_text().splitlines() if l.startswith("HETATM"))
    s = next(
        shlex.split(l)[-1] for l in cif.read_text().splitlines() if "SMILES_CANONICAL" in l and "OpenEye" in l
    )
    m = Chem.MolFromSmiles(s)
    g = nx.Graph()
    h = nx.Graph()
    parts = f.read_text().split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>BOND")
    for l in parts[0].splitlines():
        if l.strip():
            t = l.split()
            el = t[5].split(".")[0].title()
            if el != "H":
                g.add_node(int(t[0]), e=el)
    for l in parts[1].split("@<TRIPOS>")[0].splitlines():
        if l.strip():
            i, j = map(int, l.split()[1:3])
            if i in g and j in g:
                g.add_edge(i, j)
    for a in m.GetAtoms():
        h.add_node(a.GetIdx(), e=a.GetSymbol())
    for b in m.GetBonds():
        h.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    same = nx.is_isomorphic(g, h, node_match=lambda x, y: x["e"] == y["e"])
    item.update(
        ccd=code,
        ccd_file_sha256=digest(cif),
        pdb_sha256=digest(pdb),
        heavy_graph_match=same,
        mol2_heavy=len(g),
        ccd_heavy=len(h),
        mol2_edges=g.size(),
        ccd_edges=h.size(),
    )
    return m


def download_ccd():
    d = Path("raw/ccd")
    d.mkdir(exist_ok=True)
    for pdb, lig in CCD.items():
        for typ, file in [("download/", pdb.upper() + ".pdb"), ("ligands/download/", lig + ".cif")]:
            if not (d / file).exists():
                urllib.request.urlretrieve("https://files.rcsb.org/" + typ + file, d / file)


def metric(ds, expected, pred):
    import numpy as np
    from sklearn.metrics import roc_auc_score
    from scipy.stats import spearmanr

    if ds in CLASS:
        return dict(auroc=float(roc_auc_score(expected, pred)))
    err = expected - pred
    return dict(
        rmse=float(np.sqrt(np.mean(err**2))),
        mae=float(np.mean(np.abs(err))),
        spearman=float(spearmanr(expected, pred).statistic),
    )


def fit(task):
    import numpy as np
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

    ds, seed = task
    d = np.load("work/" + ds + ".npz")
    x, y = d["x"], d["y"]
    idx = json.loads(Path(f"work/{ds}_{seed}_ids.json").read_text())
    a = np.array(idx["test"])
    j = np.searchsorted(a, idx["clean_test"])
    result = {}
    predictions = {}
    for name in ARMS:
        tr = idx[name]
        if name not in ("raw", "clean") and tr == idx["raw"]:
            p = predictions["raw"]
        else:
            factory = RandomForestClassifier if ds in CLASS else RandomForestRegressor
            clf = factory(
                n_estimators=256, max_features="sqrt", min_samples_leaf=1, random_state=seed, n_jobs=1
            )
            clf.fit(x[tr], y[tr])
            p = clf.predict_proba(x[a])[:, 1] if ds in CLASS else clf.predict(x[a])
        predictions[name] = p
        result[name] = dict(
            all=metric(ds, y[a], p),
            unique=metric(ds, y[a[j]], p[j]),
            predictions_sha256=sha(p.astype("<f8").tobytes()),
        )
    if idx["invalid"]:
        # Sensitivity only. No invented molecular feature vector enters the fit or the primary analysis.
        for name in ARMS:
            baseline = float(y[idx[name]].mean())
            result[name]["full_training_mean_fallback"] = metric(
                ds,
                np.r_[y[a], y[idx["invalid"]]],
                np.r_[predictions[name], np.full(len(idx["invalid"]), baseline)],
            )
            result[name]["fallback_value"] = baseline
    out = dict(
        metrics=result,
        kept=j.tolist(),
        y=y[a].tolist(),
        predictions={k: p.tolist() for k, p in predictions.items()},
    )
    dump(f"work/{ds}_{seed}_rf.json", out)
    return ds, seed, result["raw"]["all"], result["clean"]["unique"]


def parent_control(task):
    # Keep stereochemistry and tautomer identity, and exclude multi-organic mixtures from this narrower test.
    import numpy as np
    from rdkit import Chem
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

    ds, seed = task
    m = read("work/" + ds + ".json")
    idx = read(f"work/{ds}_{seed}_ids.json")
    rf = read(f"work/{ds}_{seed}_rf.json")
    data = np.load("work/" + ds + ".npz")
    x, y = data["x"], data["y"]
    cut = m["train_val"]
    hits = []

    def single_organic(i):
        mol = Chem.MolFromSmiles(m["witnesses"][str(i)]["smiles"])
        frags = Chem.GetMolFrags(mol, asMols=True)
        org = [f for f in frags if any(a.GetAtomicNum() == 6 for a in f.GetAtoms())]
        return len(org) == 1 and all(f.GetNumHeavyAtoms() <= 6 for f in frags if f not in org)

    for g in m["duplicate_rows"]["parent"]:
        if min(g["rows"]) < cut <= max(g["rows"]):
            keep = [i for i in g["rows"] if single_organic(i)]
            if keep and min(keep) < cut <= max(keep):
                hits.append(dict(key=g["key"], rows=keep))
    blocked = {i for hit in hits for i in hit["rows"] if i < cut}
    train = [i for i in idx["raw"] if i not in blocked]
    test = idx["test"]
    if train == idx["raw"]:
        p = np.asarray(rf["predictions"]["raw"])
    else:
        factory = RandomForestClassifier if ds in CLASS else RandomForestRegressor
        model = factory(
            n_estimators=256, max_features="sqrt", min_samples_leaf=1, random_state=seed, n_jobs=1
        )
        model.fit(x[train], y[train])
        p = model.predict_proba(x[test])[:, 1] if ds in CLASS else model.predict(x[test])
    result = dict(
        cross_groups=hits,
        train_removed=sorted(blocked & set(idx["raw"])),
        metrics=metric(ds, y[test], p),
        predictions=p.tolist(),
        train_sha256=sha(packed(train)),
    )
    dump(f"work/{ds}_{seed}_single.json", result)
    return ds, seed, len(hits), len(result["train_removed"])


def parent_controls(jobs):
    with ProcessPoolExecutor(jobs) as pool:
        for v in pool.map(parent_control, [(ds, seed) for ds in SETS for seed in range(1, 6)]):
            print(v, flush=True)


def assemble_tdc(ds):
    m = json.loads(Path("work/" + ds + ".json").read_text())
    for s in m["splits"]:
        for key, tag in [
            ("rf", "rf"),
            ("enumerable", "limited"),
            ("indices", "ids"),
            ("single_organic_parent", "single"),
        ]:
            s[key] = json.loads(Path(f"work/{ds}_{s['seed']}_{tag}.json").read_text())
    m["summary"] = tdc_summary(m)
    return m


def tdc_summary(m):
    ds = m["dataset"]
    metric = "auroc" if ds in CLASS else "rmse"
    r = dict(
        dataset=ds,
        records=m["n"],
        train_val=m["train_val"],
        test=m["test"],
        unit=m["unit"],
        invalid=len(m["invalid"]),
        scorable_test=m["test"] - len(m["invalid"]),
        tautomer_limited_rows=len({v[0] for v in m["tautomer_limits"]}),
    )
    for k, g in m["identity"].items():
        for field in (
            "unique",
            "excess",
            "duplicate_groups",
            "discordant",
            "trainval_test_groups",
            "trainval_test_rows",
        ):
            r[k + "_" + field] = g[field]
    r["metric"] = metric
    r["single_organic_parent_groups"] = len(m["splits"][0]["single_organic_parent"]["cross_groups"])
    vals = defaultdict(list)
    for s in m["splits"]:
        result = s["rf"]
        vals["single_organic_parent"].append(s["single_organic_parent"]["metrics"][metric])
        for key in ["raw", "clean"]:
            vals["enumerable_" + key].append(s["enumerable"][key][metric])
        for name in ARMS:
            for col in ("all", "unique"):
                vals[name + "_" + col].append(result["metrics"][name][col][metric])
        vals["test_overlap"].append(len(s["test_overlap"]))
        vals["train_removed_overlap"].append(len(s["train_test_removed"]))
    for k, v in vals.items():
        r[k + "_mean"] = statistics.mean(v)
    for name in ["purge_all", "size_control_all", "clean_all", "clean_unique", "single_organic_parent"]:
        delta = [a - b for a, b in zip(vals["raw_all"], vals[name])]
        r["raw_minus_" + name + "_mean"] = statistics.mean(delta)
        r["raw_minus_" + name + "_sd"] = statistics.stdev(delta)
    r["enumerable_raw_minus_clean"] = r["enumerable_raw_mean"] - r["enumerable_clean_mean"]
    r["size_control_minus_purge"] = r["size_control_all_mean"] - r["purge_all_mean"]
    return r


def compare_sources():
    init_rd()
    result = {}
    stats = next(
        ast.literal_eval(node.value)
        for node in ast.parse(Path("raw/metadata.py").read_text()).body
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") == "name2stats"
    )
    for ds in SETS:
        tdc = []
        for f in ["train_val", "test"]:
            with open(f"raw/admet_group/{ds}/{f}.csv") as file:
                tdc.extend((x["Drug"], float(x["Y"])) for x in csv.DictReader(file))
        n = len({s for s, _ in tdc})
        result[ds] = dict(unique_input_strings=n, tdc_name2stats=stats[ds], matches_unique=n == stats[ds])
        if ds not in ["lipophilicity_astrazeneca", "bbb_martins"]:
            continue
        name, col = ("BBBP.csv", "p_np") if ds == "bbb_martins" else ("Lipophilicity.csv", "exp")
        with open("raw/" + name) as f:
            rows = [(r["smiles"], float(r[col])) for r in csv.DictReader(f)]

        def records(data):
            bad = []
            parsed = []
            groups = defaultdict(list)
            for i, (s, v) in enumerate(data):
                m = Chem.MolFromSmiles(s)
                if m is None:
                    bad.append(dict(index0=i, smiles=s, y=v))
                else:
                    iso = Chem.MolToSmiles(m)
                    parsed.append((iso, v))
                    groups[iso].append((i, v))
            dup = [dict(key=s, index_y=items) for s, items in groups.items() if len(items) > 1]
            return Counter(parsed), dict(
                records=len(data),
                invalid=bad,
                unique=len(groups),
                duplicate_groups=len(dup),
                excess=len(parsed) - len(groups),
                unequal=sum(len({x[1] for x in item["index_y"]}) > 1 for item in dup),
                duplicates=dup,
            )

        lhs, m = records(rows)
        rhs, _ = records(tdc)
        result[ds]["deepchem"] = dict(
            file=name,
            **m,
            canonical_label_multiset_overlap=sum((lhs & rhs).values()),
            deepchem_only=sum((lhs - rhs).values()),
            tdc_only=sum((rhs - lhs).values()),
        )
    dump("work/crosscheck.json", result)


def refit(jobs):
    with ProcessPoolExecutor(min(jobs, len(SETS))) as pool:
        for v in pool.map(prep_dataset, SETS):
            print(v, flush=True)
    with ProcessPoolExecutor(jobs) as pool:
        for v in pool.map(fit, [(ds, seed) for ds in SETS for seed in range(1, 6)]):
            print(v, flush=True)


def clean_sensitivity(task):
    """Check the fully enumerable subset separately, preserving the same test rows in the comparison."""
    import numpy as np
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

    ds, seed = task
    m = json.loads(Path("work/" + ds + ".json").read_text())
    limited = {i for i, _, _, _ in m["tautomer_limits"]}
    idx = json.loads(Path(f"work/{ds}_{seed}_ids.json").read_text())
    rf = json.loads(Path(f"work/{ds}_{seed}_rf.json").read_text())
    data = np.load("work/" + ds + ".npz")
    x, y = data["x"], data["y"]
    clean, valid, test = (
        [i for i in idx[key] if i not in limited] for key in ("clean", "clean_valid", "clean_test")
    )
    for groups in m["duplicate_rows"].values():
        retained = set(clean + valid + test)
        assert not retained & limited and all(len(retained.intersection(g["rows"])) <= 1 for g in groups)
    j = np.searchsorted(idx["test"], test)
    factory = RandomForestClassifier if ds in CLASS else RandomForestRegressor
    clf = factory(n_estimators=256, max_features="sqrt", min_samples_leaf=1, random_state=seed, n_jobs=1)
    clf.fit(x[clean], y[clean])
    pred = clf.predict_proba(x[test])[:, 1] if ds in CLASS else clf.predict(x[test])
    result = dict(
        n_train=len(clean),
        n_valid=len(valid),
        n_test=len(test),
        kept=j.tolist(),
        predictions=pred.tolist(),
        raw=metric(ds, y[test], np.asarray(rf["predictions"]["raw"])[j]),
        clean=metric(ds, y[test], pred),
        retained_sha256=sha(packed([clean, valid, test])),
    )
    dump(f"work/{ds}_{seed}_limited.json", result)
    return ds, seed


def sensitivity(jobs):
    with ProcessPoolExecutor(jobs) as pool:
        for v in pool.map(clean_sensitivity, [(ds, seed) for ds in SETS for seed in range(1, 6)]):
            print(v, flush=True)


def read(f):
    return json.loads(Path(f).read_text())


def lit_totals(lit):
    columns = [
        "raw_actives",
        "raw_inactives",
        "valid",
        "parse_failed",
        "multicomponent",
        "queries",
        "rdkit_template_failed",
        "near85_active_records",
        "near90_active_records",
        "connectivity_only_conflicts",
        "parent_2d_only_conflicts",
    ]
    columns += [
        k + "_" + f
        for k in LEVELS[:4]
        for f in ["conflicts", "conflict_rows", "excess_active", "excess_inactive"]
    ]
    return {key: sum(d["summary"][key] for d in lit.values()) for key in columns}


def dock_summary(d):
    summary = {}
    for name in ["ef1", "auroc", "bedroc80_5"]:
        delta = [v["raw_minus_unique"][name] for v in d["runs"]]
        summary[name] = dict(min=min(delta), mean=statistics.mean(delta), max=max(delta))
    return summary


def assemble(dest):
    import importlib.metadata as version

    for name, (_, h) in INPUTS.items():
        assert digest("raw/" + name) == h
    lit = {name: read("work/lit_" + name + ".json") for name in TARGETS}
    groups = {ds: assemble_tdc(ds) for ds in SETS}
    dock = read("work/dock.json")
    scores = read("raw/w8_litpcba_vs_enrichment.json")
    for name, d in dock.items():
        src = scores["targets"][name]
        d["labels"] = [int(row["active"]) for row in src["manifest"]["rows"]]
        d["weights"] = [len(row["sids"]) for row in src["manifest"]["rows"]]
        for row, orig in zip(d["runs"], src["runs"], strict=True):
            assert row["score_sha256"] == orig["score_sha256"]
            row.update(
                scores=orig["scores"],
                version=orig["version"],
                call_exits=[r["returncode"] for r in orig["calls"]],
            )
        d["raw_minus_unique"] = dock_summary(d)
    columns = [
        "target",
        "raw_actives",
        "raw_inactives",
        "valid",
        "parse_failed",
        "iso_unique",
        "iso_conflicts",
        "iso_conflict_rows",
        "iso_excess_active",
        "iso_excess_inactive",
        "connectivity_only_conflicts",
        "parent_conflicts",
        "near85_active_unique",
        "near90_active_unique",
    ]
    columns += sorted(set(lit[TARGETS[0]]["summary"]) - set(columns))
    table(dest / LC, [{k: lit[n]["summary"][k] for k in columns} for n in TARGETS])
    table(dest / TC, [groups[n]["summary"] for n in SETS])
    data = dict(
        schema="w10-hygiene-v1",
        sources=INPUTS,
        versions={
            k: version.version(k) for k in ["rdkit", "numpy", "scipy", "networkx", "pandas", "scikit-learn"]
        },
        python=sys.version.split()[0],
        obabel=subprocess.check_output(["obabel", "-V"], text=True).split(" --")[0],
        tdc_access=dict(
            original="https://dataverse.harvard.edu/api/access/datafile/4426004",
            http_status=403,
            used="tdc.tar.gz",
            provenance="Public Zenodo snapshot of the TDC ADMET group CSV files, original archive byte identity unverified",
        ),
        settings=dict(
            scaffold_train_valid=[0.875, 0.125],
            seeds=[1, 2, 3, 4, 5],
            rf_trees=256,
            max_features="sqrt",
            morgan=dict(radius=2, bits=2048, chirality=False),
            bedroc_alpha=80.5,
            ef="floor(N/100), fractional cutoff ties",
            response="Raw minus comparator. Positive is better for AUROC and worse for RMSE.",
            thresholds=dict(
                binary="unequal",
                log_scale="spread >1",
                ppbr_az=">10 percentage points",
                clearance_hepatocyte_az="log10 spread >1, fit and RMSE in source units",
            ),
        ),
        lit=lit,
        lit_totals=lit_totals(lit),
        unique_input_cache=read("work/lit-index.json"),
        fixed_score_docking=dock,
        tdc=groups,
        source_crosscheck=read("work/crosscheck.json"),
        csv_sha256={f: digest(dest / f) for f in (TC, LC)},
    )
    dump(dest / REPORT, data)


def same(a, b):
    assert math.isclose(a, b, abs_tol=1e-10, rel_tol=1e-10), (a, b)


def check_table(path, expected):
    with path.open() as f:
        got = list(csv.DictReader(f))
    assert got == [{k: str(v) for k, v in x.items()} for x in expected], path


def check_prediction(ds, y, p, record):
    assert len(y) == len(p) and all(math.isfinite(x) for x in p)
    if ds in CLASS:
        assert set(y) == {0.0, 1.0} and all(0 <= t <= 1 for t in p)
        groups = defaultdict(lambda: [0, 0])
        for label, score in zip(y, p):
            groups[score][int(label)] += 1
        lower = 0
        wins = 0
        for val in sorted(groups):
            neg, pos = groups[val]
            wins += pos * (lower + neg / 2)
            lower += neg
        same(wins / (lower * (len(p) - lower)), record["auroc"])
    else:
        same(math.sqrt(statistics.mean((a - b) ** 2 for a, b in zip(y, p))), record["rmse"])
        same(statistics.mean(abs(a - b) for a, b in zip(y, p)), record["mae"])


def check_docking(d):
    assert d["raw_minus_unique"] == dock_summary(d)
    for row in d["runs"]:
        assert sha(packed(row["scores"])) == row["score_sha256"] and all(rc == 0 for rc in row["call_exits"])
        for key in ["unique", "raw_weight"]:
            pairs = defaultdict(list)
            for y, s, w in zip(d["labels"], row["scores"], d["weights"], strict=True):
                pairs[-s if s is not None else -math.inf].extend([y] * (w if key == "raw_weight" else 1))
            vec = []
            for s in sorted(pairs, reverse=True):
                vec.extend([statistics.mean(pairs[s])] * len(pairs[s]))
            n = len(vec)
            a = round(sum(vec))
            k = n // 100
            t = row[key]
            assert (n, a, k) == (t["n"], t["actives"], t["k"])
            same(sum(vec[:k]) * n / (k * a), t["ef1"])
            same(1 - (sum(i * v for i, v in enumerate(vec, 1)) - a * (a + 1) / 2) / (a * (n - a)), t["auroc"])
            weights = [math.exp(-80.5 * i / n) for i in range(1, n + 1)]
            same(
                (sum(x * w for x, w in zip(vec, weights)) - sum(weights[-a:]))
                / (sum(weights[:a]) - sum(weights[-a:])),
                t["bedroc80_5"],
            )
        for k, v in row["raw_minus_unique"].items():
            same(v, row["raw_weight"][k] - row["unique"][k])


def check_tdc(g):
    ds = g["dataset"]
    assert g["summary"] == tdc_summary(g)
    tv = g["train_val"]
    assert g["n"] == g["test"] + tv
    duplicates = g["duplicate_rows"]
    for k, groups in duplicates.items():
        u = g["identity"][k]
        assert len(groups) == u["duplicate_groups"]
        assert (
            u["excess"] == sum(len(v["rows"]) - 1 for v in groups) == g["n"] - len(g["invalid"]) - u["unique"]
        )
        assert sum(min(v["rows"]) < tv <= max(v["rows"]) for v in groups) == u["trainval_test_groups"]
        for v in groups:
            y = v["y"]
            if ds == "clearance_hepatocyte_az":
                y = list(map(math.log10, y))
            assert v["discordant"] == (max(y) - min(y) > (0 if ds in CLASS else 10 if ds == "ppbr_az" else 1))
        assert u["discordant"] == sum(v["discordant"] for v in groups)
    assert [s["seed"] for s in g["splits"]] == list(range(1, 6))
    for s in g["splits"]:
        idx = s["indices"]
        assert {k: sha(packed(t)) for k, t in idx.items()} == s["indices_sha256"]
        assert sorted(idx["raw"] + idx["valid"]) == list(range(tv))
        assert sorted(idx["test"] + idx["invalid"]) == list(range(tv, g["n"]))
        assert len(idx["purge"]) == len(idx["size_control"]) == len(idx["raw"]) - len(s["train_test_removed"])
        assert set(idx["raw"]) - set(idx["purge"]) == set(s["train_test_removed"])
        keep = set(idx["clean"] + idx["clean_valid"] + idx["clean_test"])
        train, valid, test = map(set, (idx["raw"], idx["valid"], idx["test"]))
        for level, groups in duplicates.items():
            assert all(len(keep.intersection(v["rows"])) <= 1 for v in groups)
            assert all(
                not set(idx["purge"]).intersection(v["rows"]) or not test.intersection(v["rows"])
                for v in groups
            )
            for key, z1, z2 in [
                ("train_test", train, test),
                ("train_valid", train, valid),
                ("valid_test", valid, test),
            ]:
                assert s["overlap"][level][key] == sum(
                    bool(z1.intersection(v["rows"]) and z2.intersection(v["rows"])) for v in groups
                )
        rf = s["rf"]
        y = rf["y"]
        assert len(y) == g["scorable_test"]
        assert [idx["test"][j] for j in rf["kept"]] == idx["clean_test"]
        for arm in ARMS:
            ps = rf["predictions"][arm]
            scores = rf["metrics"][arm]
            assert sha(struct.pack("<%dd" % len(ps), *ps)) == scores["predictions_sha256"]
            check_prediction(ds, y, ps, scores["all"])
            check_prediction(ds, [y[i] for i in rf["kept"]], [ps[i] for i in rf["kept"]], scores["unique"])
            if g["invalid"]:
                check_prediction(
                    ds,
                    y + [r["y"] for r in g["invalid_rows"]],
                    ps + [scores["fallback_value"]] * len(g["invalid"]),
                    scores["full_training_mean_fallback"],
                )
        single = s["single_organic_parent"]
        removed = {i for h in single["cross_groups"] for i in h["rows"] if i in train}
        assert removed == set(single["train_removed"]) and removed <= set(s["train_test_removed"])
        assert sha(packed([i for i in idx["raw"] if i not in removed])) == single["train_sha256"]
        check_prediction(ds, y, single["predictions"], single["metrics"])
        sens = s["enumerable"]
        limited = {i for i, _, _, _ in g["tautomer_limits"]}
        subset = [[i for i in idx[k] if i not in limited] for k in ("clean", "clean_valid", "clean_test")]
        assert sha(packed(subset)) == sens["retained_sha256"]
        assert [idx["test"][i] for i in sens["kept"]] == subset[2]
        ys = [y[j] for j in sens["kept"]]
        check_prediction(ds, ys, sens["predictions"], sens["clean"])
        check_prediction(ds, ys, [rf["predictions"]["raw"][j] for j in sens["kept"]], sens["raw"])


def verify(dest):
    data = read(dest / REPORT)
    assert data["sources"] == json.loads(packed(INPUTS))
    for name in (LC, TC):
        assert data["csv_sha256"][name] == digest(dest / name)
    assert set(data["lit"]) == set(TARGETS) and set(data["tdc"]) == set(SETS)
    check_table(dest / LC, [data["lit"][t]["summary"] for t in TARGETS])
    check_table(dest / TC, [data["tdc"][n]["summary"] for n in SETS])
    assert data["lit_totals"] == lit_totals(data["lit"])
    for target, d in data["lit"].items():
        r = d["summary"]
        assert r["valid"] + r["parse_failed"] == r["raw_actives"] + r["raw_inactives"]
        assert r["queries"] == r["total_templates"] == len(d["templates"])
        assert r["near85_pairs"] == len(d["near_pairs"])
        for name in LEVELS[:4]:
            groups = d["opposite_labels"][name]
            assert r[name + "_conflicts"] == len(groups)
            assert sum(map(len, groups.values())) == r[name + "_conflict_rows"]
            assert all({z[0] for z in q} == {0, 1} for q in groups.values())
            assert r[name + "_unique"] == r[name + "_actives"] + r[name + "_inactives"] - len(groups)
        for tag, stats in d["vs"].items():
            assert stats["k"] == stats["n"] // 100
            same(stats["ef1"], stats["hits"] * stats["n"] / (stats["k"] * stats["actives"]))
            assert 0 <= stats["auroc"] <= 1 and 0 <= stats["bedroc80_5"] <= 1
    totals = data["lit_totals"]
    assert totals["valid"] == 2808770 and totals["iso_conflicts"] == 92 and totals["iso_conflict_rows"] == 216
    assert sum(g["n"] for g in data["tdc"].values()) == 29058
    for ds, g in data["tdc"].items():
        check_tdc(g)
        assert data["source_crosscheck"][ds]["matches_unique"]
    for d in data["fixed_score_docking"].values():
        check_docking(d)
    print(
        "PASS W10-C | 15 targets | 2,808,770 records | 45 docking replays | 8 datasets x 5 seeds | four RF arms and two sensitivity analyses"
    )


def witness():
    # The hERG benchmark can be replayed without downloading LIT-PCBA.
    prepare({"tdc.tar.gz", "split.py", "base_group.py"})
    prep_dataset("herg")
    fit(("herg", 1))
    clean_sensitivity(("herg", 1))
    base = read("work/herg.json")
    rf = read("work/herg_1_rf.json")
    print("hERG cross-split groups", {k: v["trainval_test_groups"] for k, v in base["identity"].items()})
    print("hERG seed 1 AUROC", {k: r["all"]["auroc"] for k, r in rf["metrics"].items()})


STAGES = ["sources", "lit", "tdc", "assemble"]


def execute(stage, jobs):
    if stage == "sources":
        prepare()
    elif stage == "lit":
        download_ccd()
        cache_lit(jobs)
        run_lit(jobs)
    elif stage == "tdc":
        compare_sources()
        refit(jobs)
        sensitivity(jobs)
        parent_controls(jobs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--verify",
        nargs="?",
        const="",
        metavar="DIR",
        help="Check a local W10 evidence directory using only the standard library",
    )
    mode.add_argument(
        "--run", action="store_true", help="Run the public CPU experiment and assemble the results"
    )
    mode.add_argument(
        "--stage", choices=STAGES + ["witness"], help="Run one stage in an existing scratch tree"
    )
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--evidence", type=Path, default=ROOT / "evidence/codex_w10")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires Python assertions enabled")
    dest = (Path(args.verify) if args.verify else args.evidence).resolve()
    if not args.run and not args.stage:
        verify(dest)
        return
    if not args.work or args.jobs < 1:
        parser.error("Supply --work DIR and positive --jobs for live stages")
    args.work.mkdir(exist_ok=True, parents=True)
    os.chdir(args.work)
    for folder in ["work", "raw"]:
        Path(folder).mkdir(exist_ok=True)
    os.environ.update(
        CUDA_VISIBLE_DEVICES="",
        HIP_VISIBLE_DEVICES="",
        GMX_DISABLE_GPU_DETECTION="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        OPENMM_CPU_THREADS="1",
    )
    for stage in STAGES if args.run else [args.stage]:
        if stage == "witness":
            witness()
        elif stage == "assemble":
            dest.mkdir(exist_ok=True, parents=True)
            assemble(dest)
            verify(dest)
        else:
            execute(stage, args.jobs)


if __name__ == "__main__":
    main()
