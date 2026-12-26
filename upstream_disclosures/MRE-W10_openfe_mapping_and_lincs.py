#!/usr/bin/env python3
"""Local embargo. Published mapping audit, fresh mapper replay and CPU LINCS experiments."""

import argparse
import csv
import hashlib
import io
import itertools
import json
import logging
import math
import os
import re
import shutil
import statistics
import sys
import struct
import subprocess
import tarfile
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORT = "w10_openfe_and_lincs_audit.json"
TABLE = "w10_openfe_mapping_table.csv"
MDTABLE = "w10_lincs_table.csv"
GMX = os.environ.get("GMXBIN", "gmx_d")
PLB = "922df8e1c868f9597e8b562b92f463e83e3a45b7"
IB = "28bc504031c6096d9da99bb2668a5969ed1308d4"
SOURCES = {
    "plb.committed.tar.gz": (
        "https://codeload.github.com/openforcefield/protein-ligand-benchmark/tar.gz/" + PLB,
        "aa04b64ac6cca4cf7f9fb7aa43b9b73afec809237b79455998d990731e7886b3",
    ),
    "industry.tar.gz": (
        "https://codeload.github.com/OpenFreeEnergy/IndustryBenchmarks2024/tar.gz/" + IB,
        "cf0342b43f340643d2002f848917fe74c99bbfcada9b3b64a79ff99381e792ca",
    ),
    "1UBQ.pdb": (
        "https://files.rcsb.org/download/1UBQ.pdb",
        "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161",
    ),
    "3HTB.pdb": (
        "https://files.rcsb.org/download/3HTB.pdb",
        "69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7",
    ),
    "JZ4.cif": (
        "https://files.rcsb.org/ligands/download/JZ4.cif",
        "adea84e7352ad38e5210cb555e62b100d692323739f709cfb4901fc7d6620e82",
    ),
}
IB_TARGETS = set("tyk2 cdk2 jnk1 p38 bace mcl1 thrombin ptp1b syk hif2a shp2 cmet bace1".split())
MODES = ("lomap_2d", "lomap_2d_trim", "lomap_3d", "kartograf")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def digest(f):
    return sha(Path(f).read_bytes())


def encode(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def dump(f, x):
    Path(f).write_bytes(encode(x) + b"\n")


def read(f):
    return json.loads(Path(f).read_text())


def table(f, rows):
    with Path(f).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare(only=None):
    for name, (url, h) in SOURCES.items():
        if only is not None and name not in only:
            continue
        path = Path("raw") / name
        if not path.exists():
            urllib.request.urlretrieve(url, path)
        assert digest(path) == h, name
        if name.endswith("tar.gz"):
            with tarfile.open(path) as tar:
                prefix = (
                    "industry_benchmarks/input_structures/prepared_structures/"
                    if name == "industry.tar.gz"
                    else "data/"
                )
                for entry in tar:
                    rel = entry.name.partition("/")[2]
                    if not entry.isfile() or not rel.startswith(prefix):
                        continue
                    sub = Path(rel)
                    assert not sub.is_absolute() and ".." not in sub.parts
                    f = Path("ib") / Path(*sub.parts[2:]) if prefix != "data/" else Path("plb") / sub
                    f.parent.mkdir(parents=True, exist_ok=True)
                    f.write_bytes(tar.extractfile(entry).read())


@contextmanager
def at(folder):
    before = Path.cwd()
    Path(folder).mkdir(parents=True, exist_ok=True)
    os.chdir(folder)
    try:
        yield
    finally:
        os.chdir(before)


def series():
    for p in sorted(Path("plb/data").glob("*/02_ligands/ligands.sdf")):
        yield "plb/" + p.parts[2], p.parents[1]
    for p in sorted(Path("ib/prepared_structures").glob("*/*/ligand_network.graphml")):
        if p.parent.name in IB_TARGETS or p.parent.parent.name == "janssen_bace":
            yield "ib/" + "/".join(p.parts[-3:-1]), p.parent


def setup_map():
    global np, nx, Chem, openfe, yaml
    import numpy as np
    import networkx as nx
    import openfe
    import yaml
    from rdkit import Chem


def yaml_data(f):
    return yaml.load(f.read_bytes(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))


def describe(m):
    xyz = m.GetConformer().GetPositions()
    z = [a.GetAtomicNum() for a in m.GetAtoms()]
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    neighbors = [{n.GetIdx() for n in a.GetNeighbors()} for a in m.GetAtoms()]
    edges = {
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): b.GetBondTypeAsDouble() for b in m.GetBonds()
    }
    stereo = dict(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))
    return dict(
        x=xyz,
        z=z,
        rings=rings,
        neighbors=neighbors,
        bonds=edges,
        stereo=stereo,
        charge=Chem.GetFormalCharge(m),
        tags=[int(a.GetChiralTag()) for a in m.GetAtoms()],
        neighbor_order=[[n.GetIdx() for n in a.GetNeighbors()] for a in m.GetAtoms()],
    )


def heavy(m):
    return Chem.RemoveHs(m)


def smiles(m):
    return Chem.MolToSmiles(heavy(m))


def ledger_ligand(m, reference, exp, raw_sha):
    from rdkit.Chem import rdMolDescriptors

    d = describe(m)
    smi = smiles(m)
    r = dict(
        smiles=smi,
        formula=rdMolDescriptors.CalcMolFormula(m),
        inchi_key=Chem.MolToInchiKey(m),
        net=d["charge"],
        n=len(d["z"]),
        heavy=m.GetNumHeavyAtoms(),
        input_record_sha256=raw_sha,
        measurement=exp,
        problems=[q.GetType() for q in Chem.DetectChemistryProblems(m)],
        unassigned_centers=[int(i) for i, k in d["stereo"].items() if k == "?"],
    )
    if reference is not None:
        other = Chem.MolFromSmiles(reference)
        assert other is not None
        r.update(
            metadata_smiles=Chem.MolToSmiles(other),
            metadata_charge=Chem.GetFormalCharge(other),
            metadata_key=Chem.MolToInchiKey(other),
        )
        r["identity_agrees"] = r["metadata_smiles"] == smi
        r["inchi_connectivity_agrees"] = r["inchi_key"][:14] == r["metadata_key"][:14]
        r["metadata_stereo"] = (
            Chem.MolToSmiles(other, isomericSmiles=False) == Chem.MolToSmiles(heavy(m), isomericSmiles=False)
            and not r["identity_agrees"]
        )
    return r


def potency(exp):
    if not exp or exp.get("value") is None:
        return None
    kind = exp.get("type")
    if kind == "dg":
        return float(exp["value"])
    # A log affinity proxy is kept separate from published energy columns.
    if kind == "pic50":
        return -float(exp["value"])
    return math.log10(float(exp["value"])) + {"uM": -6, "nM": -9}[exp["unit"]]


def source(name, d):
    ib = name.startswith("ib/")
    sdf = d / ("ligands.sdf" if ib else "02_ligands/ligands.sdf")
    protein = d / ("protein.pdb" if ib else "01_protein/crd/protein.pdb")
    supplier = Chem.SDMolSupplier(str(sdf), removeHs=False)
    mols = {}
    entries = {}
    molhash = {}
    for i, m in enumerate(supplier):
        assert m is not None, (name, i)
        key = m.GetProp("_Name")
        assert key not in mols
        mols[key] = m
        molhash[key] = sha(supplier.GetItemText(i).encode())
    info = dict(
        series=name,
        n_sdf=len(mols),
        sdf_sha256=digest(sdf),
        receptor_sha256=digest(protein),
        ligands=entries,
        network_files={},
        networks={},
        metadata_only=[],
    )
    pub = []
    if ib:
        graph = d / "ligand_network.graphml"
        info["network_files"][graph.name] = digest(graph)
        xml = ET.parse(graph).getroot()
        nodes = {}
        for node in xml.findall(".//{*}node"):
            data = json.loads(node.find("{*}data").text)
            props = data["molprops"]
            k = str(props["ofe-name"])
            nodes[node.get("id")] = k
            exp = (
                dict(type="dg", unit="kcal/mol", value=float(props["r_exp_dg"]))
                if "r_exp_dg" in props
                else None
            )
            entries[k] = ledger_ligand(mols[k], None, exp, molhash[k])
            x = np.load(io.BytesIO(data["conformer"][0].encode("latin1")), allow_pickle=False)
            desc = describe(mols[k])
            assert len(x) == len(desc["z"]), (name, k)
            # Check that the GraphML atom indices address the same SDF atoms before using a stored map.
            if [a[0] for a in data["atoms"]] != desc["z"] or np.max(abs(desc["x"] - x)) > 0.002:
                entries[k]["graphml_max_displacement"] = float(np.max(np.linalg.norm(x - desc["x"], axis=1)))
            assert set(tuple(sorted(b[:2])) for b in data["bonds"]) == set(desc["bonds"]), (
                name,
                k,
                "bond index mismatch",
            )
        assert set(mols) == set(nodes.values())
        for edge in xml.findall(".//{*}edge"):
            u, v = nodes[edge.get("source")], nodes[edge.get("target")]
            pub.append(("graphml", u, v, dict(json.loads(edge.find("{*}data").text))))
    else:
        lfile = d / "00_data/ligands.yml"
        lg = yaml_data(lfile)
        info.update(
            target=yaml_data(d / "00_data/target.yml")["pdb"],
            metadata_sha256=digest(lfile),
            target_sha256=digest(d / "00_data/target.yml"),
        )
        info["metadata_only"] = sorted(set(lg) - set(mols))
        for k, m in mols.items():
            item = lg[k]
            exp = {q: item["measurement"].get(q) for q in ("type", "unit", "value", "doi")}
            entries[k] = ledger_ligand(m, item["smiles"], exp, molhash[k])
        for f in sorted((d / "03_edges").glob("*.yml")):
            info["network_files"][f.name] = digest(f)
            network = yaml_data(f)
            for e in (network["edges"] or {}).values():
                u, v = e["ligand_a"], e["ligand_b"]
                pub.append((f.stem, u, v, {int(k): int(val) for k, val in e["atom mapping"].items()}))
    info["n_edges"] = len(pub)
    info["n_directed"] = len({(u, v) for _, u, v, _ in pub})
    info["n_undirected"] = len({tuple(sorted((u, v))) for _, u, v, _ in pub})
    assert all(u in entries and v in entries and u != v for _, u, v, _ in pub)
    return info, mols, pub, protein


def parity(order, neighbors, tag):
    v = [neighbors.index(n) for n in order]
    swaps = sum(a > b for a, b in itertools.combinations(v, 2))
    return (1 if tag == 1 else -1) * (-1) ** swaps


def measure(d1, d2, pairs):
    m = {int(k): int(v) for k, v in pairs.items()}
    assert len(set(m.values())) == len(m)
    assert all(0 <= i < len(d1["z"]) and 0 <= j < len(d2["z"]) for i, j in m.items())
    mh = {i: j for i, j in m.items() if min(d1["z"][i], d2["z"][j]) > 1}
    inversions = []
    cip_swap = []
    examined = 0
    projection = []
    for i, j in mh.items():
        ca = d1["stereo"].get(i)
        cb = d2["stereo"].get(j)
        if ca not in ("R", "S", "s", "r") or cb not in ("R", "S", "s", "r"):
            continue
        if d1["z"][i] != d2["z"][j] or d1["tags"][i] not in (1, 2) or d2["tags"][j] not in (1, 2):
            continue
        a, b = d1["neighbors"][i], d2["neighbors"][j]
        cor = sorted(k for k in a if k in mh and mh[k] in b)
        if len(cor) < 3 or len(a) != len(b) or len(a) not in (3, 4):
            continue
        xa = cor[:3]
        xb = [mh[t] for t in xa]
        oa = xa + sorted(a - set(xa))
        ob = xb + sorted(b - set(xb))
        pa = parity(oa, d1["neighbor_order"][i], d1["tags"][i])
        pb = parity(ob, d2["neighbor_order"][j], d2["tags"][j])
        va = float(np.linalg.det(d1["x"][xa] - d1["x"][i]))
        vb = float(np.linalg.det(d2["x"][xb] - d2["x"][j]))
        examined += 1
        entry = dict(
            center=[i, j],
            cip=[ca, cb],
            orders=[oa, ob],
            volume_A3=[va, vb],
            permutation=[pa, pb],
            all_heavy_conserved=len(cor) == sum(d1["z"][v] > 1 for v in a) == sum(d2["z"][v] > 1 for v in b),
        )
        if pa != pb and va * vb < 0 and min(abs(va), abs(vb)) > 0.1:
            inversions.append(entry)
        elif (pa != pb) != (va * vb < 0):
            projection.append(entry)
        elif ca != cb:
            cip_swap.append(entry)

    def bond_delta(d, e, h):
        changed = []
        ring = []
        order = []
        part = []
        for (i, j), typ in d["bonds"].items():
            if i not in h or j not in h:
                continue
            a, b = sorted((h[i], h[j]))
            if (a, b) not in e["bonds"]:
                changed.append([i, j, a, b])
                if any(i in s and j in s for s in d["rings"]):
                    ring.append([i, j, a, b])
            elif typ != e["bonds"][(a, b)]:
                order.append([i, j, a, b])
        for r in d["rings"]:
            if 1 < len(r.intersection(h)) < len(r):
                part.append(sorted(r))
        return changed, ring, order, part

    lost, lring, order, part = bond_delta(d1, d2, mh)
    gain, gring, _, part2 = bond_delta(d2, d1, {v: k for k, v in mh.items()})
    delta = [float(np.linalg.norm(d1["x"][i] - d2["x"][j])) for i, j in mh.items()]
    geometry = dict(
        max_A=max(delta) if delta else None,
        rms_A=float(np.sqrt(np.mean(np.square(delta)))) if delta else None,
        gt1_A=sum(v > 1.00001 for v in delta),
        gt3_A=sum(v > 3 for v in delta),
    )
    hyper = nx.Graph()
    hyper.add_nodes_from(mh)
    hyper.add_edges_from(
        (i, j) for i, j in d1["bonds"] if i in mh and j in mh and mh[j] in d2["neighbors"][mh[i]]
    )
    r = dict(
        n_pairs=len(m),
        heavy=len(mh),
        element_changes=sum(d1["z"][i] != d2["z"][j] for i, j in m.items()),
        h_heavy=sum((d1["z"][i] == 1) != (d2["z"][j] == 1) for i, j in m.items()),
        checked_tetra=examined,
        inversions=len(inversions),
        cip_only=len(cip_swap),
        tetra_disagreement=len(projection),
        lost_bonds=len(lost),
        gained_bonds=len(gain),
        broken_ring_bonds=len(lring) + len(gring),
        partial_rings=len(part) + len(part2),
        order_changes=len(order),
        common_components=nx.number_connected_components(hyper),
        **geometry,
    )
    details = dict(
        inversions=inversions,
        cips=cip_swap,
        disagreements=projection,
        lost=lost,
        gained=gain,
        ring=[lring, gring],
        order=order,
    )
    if delta and max(delta) > 3:
        k = list(mh)[int(np.argmax(delta))]
        details["farthest"] = [k, mh[k]]
    return r, {k: v for k, v in details.items() if v and v != [[], []]}


class Capture(logging.Handler):
    def __init__(self):
        super().__init__(logging.WARNING)
        self.count = 0

    def emit(self, rec):
        self.count += 1


def mapper_data():
    return dict(
        lomap_2d=openfe.LomapAtomMapper(threed=False, max3d=0.0, shift=False),
        lomap_2d_trim=openfe.LomapAtomMapper(threed=False, max3d=1.0, shift=False),
        lomap_3d=openfe.LomapAtomMapper(threed=True, max3d=1.0, shift=False),
        kartograf=openfe.KartografAtomMapper(),
    )


def fresh(m, a, b):
    capture = Capture()
    logger = logging.getLogger()
    logger.addHandler(capture)
    reason = ""
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                result = list(m.suggest_mappings(a, b))
            except Exception as exc:
                reason = type(exc).__name__
                result = []
            assert len(result) <= 1
            if not result:
                return {}, reason or "no_mapping", len(w), capture.count
            x = result[0].componentA_to_componentB
            return x, ("ok" if x else "empty"), len(w), capture.count
    finally:
        logger.removeHandler(capture)


def edge_record(label, u, v, source, mode, m, flag, w, log, entries, desc):
    desc_a, desc_b = desc[u], desc[v]
    kind = entries[u]["measurement"]
    b = entries[v]["measurement"]
    p = potency(kind)
    q = potency(b)
    r, detail = measure(desc_a, desc_b, m)
    identity = sorted([int(i), int(j)] for i, j in m.items())
    row = dict(
        series=label,
        ligand_a=u,
        ligand_b=v,
        source=source,
        method=mode,
        status=flag,
        python_warnings=w,
        log_warnings=log,
        charge_delta=desc_b["charge"] - desc_a["charge"],
        exp_type=kind["type"] if kind else None,
        dg_B_minus_A=(q - p) if p is not None and q is not None and kind["type"] == "dg" else None,
        logM_B_minus_A=(q - p) if p is not None and q is not None and kind["type"] != "dg" else None,
        **r,
        mapping_sha256=sha(encode(identity)),
        map0=" ".join(f"{i}>{j}" for i, j in identity),
    )
    return row, detail


def map_one(task):
    name, d = task
    info, mols, pub, protein = source(name, d)
    desc = {k: describe(m) for k, m in mols.items()}
    small = {k: openfe.SmallMoleculeComponent.from_rdkit(m, name=k) for k, m in mols.items()}
    for k, comp in small.items():
        z = comp.to_rdkit()
        assert np.max(abs(z.GetConformer().GetPositions() - desc[k]["x"])) < 1e-8
        assert describe(z)["bonds"] == desc[k]["bonds"]
    rows = []
    witnesses = []

    def add(u, v, network, method, m, status="ok", w=None, log=None):
        r, det = edge_record(name, u, v, network, method, m, status, w, log, info["ligands"], desc)
        if det:
            witnesses.append(dict(edge_index0=len(rows), **det))
        rows.append(r)

    for f, u, v, m in pub:
        add(u, v, f, "published", m, "ok" if m else "empty")
    mappers = mapper_data()
    for u, v in sorted(set((u, v) for _, u, v, _ in pub)):
        for mode, mapper in mappers.items():
            m, status, w, log = fresh(mapper, small[u], small[v])
            add(u, v, "fresh", mode, m, status, w, log)
    info["witnesses"] = witnesses
    dump("work/mapping/" + name.replace("/", "_") + ".json", dict(info=info, rows=rows))
    print(
        name,
        len(rows),
        sum(r["inversions"] > 0 for r in rows),
        Counter(r["status"] for r in rows),
        flush=True,
    )
    return name


def run_maps(jobs):
    import multiprocessing as mp

    setup_map()
    Path("work/mapping").mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("fork")) as pool:
        list(pool.map(map_one, list(series())))


def init_md():
    global np, prm, Chem
    import numpy as np
    import parmed as prm
    from rdkit import Chem


def run(argv, tag, inp="", must=True):
    proc = subprocess.run(
        argv, input=inp, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace"
    )
    Path(tag + ".log").write_text(proc.stdout)
    if must and proc.returncode != 0:
        raise RuntimeError((tag, proc.returncode, proc.stdout[-1050:]))
    return proc.returncode, proc.stdout


def jz4(raw):
    from rdkit.Chem import AllChem

    pdb = "\n".join(l for l in raw.splitlines() if l.startswith("HETATM") and l[17:20] == "JZ4") + "\nEND\n"
    m = Chem.MolFromPDBBlock(pdb, sanitize=False, removeHs=False)
    m = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles("CCCc1ccccc1O"), m)
    assert Chem.MolToSmiles(m) == "CCCc1ccccc1O"
    m = Chem.AddHs(m, addCoords=True)
    m.SetProp("_Name", "JZ4")
    with Chem.SDWriter("jz4.sdf") as w:
        w.write(m)
    code, _ = run(
        [
            "antechamber",
            "-i",
            "jz4.sdf",
            "-fi",
            "sdf",
            "-o",
            "jz4.mol2",
            "-fo",
            "mol2",
            "-at",
            "gaff2",
            "-c",
            "bcc",
            "-nc",
            "0",
            "-rn",
            "JZ4",
        ],
        "jzante",
    )
    rc, _ = run(["parmchk2", "-i", "jz4.mol2", "-f", "mol2", "-o", "jz4.frcmod", "-s", "gaff2"], "jzparm")
    return dict(
        smiles="CCCc1ccccc1O",
        antechamber_exit=code,
        parmchk_exit=rc,
        sdf_sha256=digest("jz4.sdf"),
        mol2_sha256=digest("jz4.mol2"),
        frcmod_sha256=digest("jz4.frcmod"),
    )


def gate(p, x):
    # Nine residues annotated in the deposited AC3 site of 3HTB. Coordinates in nm.
    site = [99, 102, 103, 111, 114, 118, 121, 133, 153]
    li = [a.idx for a in p.atoms if a.residue.name == "JZ4" and a.atomic_number > 1]
    if not li:
        return {}
    assert len(li) == 10
    distances = {}
    for r in site:
        h = [a.idx for a in p.residues[r - 1].atoms if a.atomic_number > 1]
        distances[r] = float(np.min(np.linalg.norm(x[li, None, :] - x[h][None, :, :], axis=2)) * 10)
    assert sum(v <= 4.5 for v in distances.values()) >= 2, distances
    return distances


def solvate(code):
    init_md()
    inp = Path("raw") / (code + ".pdb")
    assert digest(inp) == SOURCES[inp.name][1]
    raw = inp.read_text()
    pdb = [
        l[:16] + " " + ("HIE" if l[17:20] == "HIS" else l[17:20]) + l[20:]
        for l in raw.splitlines()
        if l.startswith("ATOM  ") and l[16] in " A"
    ]
    with at("work/md/" + code):
        Path("protein.pdb").write_text("\n".join(pdb) + "\nTER\nEND\n")
        ligand = {}
        text = "source leaprc.protein.ff14SB\nsource leaprc.water.tip3p\n"
        if code == "3HTB":
            ligand = jz4(raw)
            text += "source leaprc.gaff2\nloadamberparams jz4.frcmod\nlig = loadmol2 jz4.mol2\np = loadpdb protein.pdb\ns = combine {p lig}\n"
        else:
            text += "s = loadpdb protein.pdb\n"
        text += "saveamberparm s dry.prmtop dry.inpcrd\nsolvatebox s TIP3PBOX 10.0\n"
        if code == "3HTB":
            text += "addions s Cl- 0\n"
        text += "saveamberparm s wet.prmtop wet.inpcrd\nquit\n"
        Path("build.in").write_text(text)
        rc, out = run(["tleap", "-f", "build.in"], "tleap")
        assert "Errors = 0" in out
        dry = prm.load_file("dry.prmtop", "dry.inpcrd")
        wet = prm.load_file("wet.prmtop", "wet.inpcrd")
        wet.save("wet.top", overwrite=True)
        wet.save("wet.gro", precision=9, overwrite=True)
        n = len(dry.atoms)
        assert abs(sum(a.charge for a in wet.atoms)) < 1e-4
        assert all(
            x.name == y.name and x.residue.name == y.residue.name for x, y in zip(dry.atoms, wet.atoms[:n])
        )
        d = gate(dry, wet.coordinates[:n] / 10)
        assert bool(d) == (code == "3HTB")
        result = dict(
            code=code,
            atoms=len(wet.atoms),
            solute=n,
            n_protein=76 if code == "1UBQ" else 163,
            n_waters=sum(r.name == "WAT" for r in wet.residues),
            ligand=ligand,
            initial_site_A=d,
            tleap_exit=rc,
            net_charge=round(sum(a.charge for a in wet.atoms), 5),
            sha256={
                f: digest(f)
                for f in (
                    "protein.pdb",
                    "build.in",
                    "dry.prmtop",
                    "dry.inpcrd",
                    "wet.prmtop",
                    "wet.inpcrd",
                    "wet.top",
                    "wet.gro",
                )
            },
        )
        dump("build.json", result)
        print(code, result["atoms"], d, flush=True)
    return code


def mdp(dt, seed, steps, hmr, em=False, output=1):
    options = dict(
        integrator="steep" if em else "md",
        nsteps=steps,
        dt=dt / 1000,
        cutoff_scheme="Verlet",
        nstlist=10,
        rcoulomb=1.0,
        rvdw=1.0,
        coulombtype="PME",
        pme_order=4,
        fourierspacing=0.12,
        vdwtype="Cut-off",
        DispCorr="EnerPres",
        constraints="none" if em else "h-bonds",
        constraint_algorithm="lincs",
        lincs_order=4,
        lincs_iter=1,
        lincs_warnangle=30,
        pbc="xyz",
        nstenergy=1,
        nstlog=100,
        nstcalcenergy=1,
        ld_seed=seed,
    )
    if em:
        options.update(emtol=500, emstep=0.01)
    else:
        options.update(
            tcoupL="v-rescale",
            tc_grps="System",
            tau_t=1.0,
            ref_t=300,
            pcoupl="no",
            mass_repartition_factor=hmr,
            gen_vel="yes",
            gen_temp=300,
            gen_seed=seed,
            nstxout=output,
            nstfout=0,
            nstvout=0,
        )
    return "".join(f"{k.lower().replace('_', '-')} = {v}\n" for k, v in options.items())


def run_gmx(prefix, gro, top="wet.top"):
    cmd = [
        GMX,
        "grompp",
        "-f",
        prefix + ".mdp",
        "-p",
        top,
        "-c",
        gro,
        "-o",
        prefix + ".tpr",
        "-po",
        prefix + "_out.mdp",
    ]
    rc, pre = run(cmd, prefix + "_prep")
    rc2, out = run(
        [
            GMX,
            "mdrun",
            "-s",
            prefix + ".tpr",
            "-deffnm",
            prefix,
            "-nb",
            "cpu",
            "-pme",
            "cpu",
            "-bonded",
            "cpu",
            "-update",
            "cpu",
            "-ntmpi",
            "1",
            "-ntomp",
            "2",
            "-pin",
            "off",
            "-reprod",
        ],
        prefix + "_exec",
        must=False,
    )
    return dict(
        grompp_exit=rc,
        mdrun_exit=rc2,
        mdp_sha256=digest(prefix + ".mdp"),
        tpr_sha256=digest(prefix + ".tpr"),
        grompp_warnings=len(re.findall(r"(?im)^WARNING\b", pre)),
    ), out


def minimize(code):
    with at("work/md/" + code):
        Path("em.mdp").write_text(mdp(1.0, 1010, 1500, 1, True))
        m, output = run_gmx("em", "wet.gro")
        assert m["mdrun_exit"] == 0, output[-850:]
        m.update(
            gro_sha256=digest("em.gro"),
            summary=[
                s.strip()
                for s in output.splitlines()
                if re.search("Maximum force|Potential Energy|converged to Fmax", s)
            ],
        )
        em_read("em", m)
        print(code, m["summary"], flush=True)


def read_gro(file):
    lines = Path(file).read_text().splitlines()
    n = int(lines[1])
    x = np.asarray([[float(v) for v in line[20:].split()[:3]] for line in lines[2 : 2 + n]])
    box = np.asarray(list(map(float, lines[2 + n].split())))
    assert len(box) == 3
    return x, box


def stressed(code, sweep=False):
    # Change one rotatable bond, retaining bonded geometry and the original crystallographic core.
    import networkx as nx
    from scipy.spatial.transform import Rotation

    init_md()
    with at("work/md/" + code):
        p = prm.load_file("dry.prmtop")
        start = "emlong.gro" if sweep else "wet.gro"
        x, box = read_gro(start)
        r = p.residues[43] if code == "1UBQ" else p.residues[-1]
        assert r.name == ("ILE" if code == "1UBQ" else "JZ4")
        axis = ("CA", "CB") if code == "1UBQ" else ("C7", "C8")
        i, j = [next(a.idx for a in r.atoms if a.name == n) for n in axis]
        g = nx.Graph((b.atom1.idx, b.atom2.idx) for b in p.bonds)
        g.remove_edge(i, j)
        movable = sorted(nx.node_connected_component(g, j))
        assert len(movable) < 20
        movable_heavy = [a for a in movable if p.atoms[a].atomic_number > 1 and a != j]
        fixed = [a.idx for a in p.atoms if a.residue != r and a.atomic_number > 1]
        vector = x[j] - x[i]
        choices = []
        angles = list(range(-180, 180, 30))
        if sweep and code == "3HTB":
            angles.extend(list(range(-55, -30, 5)) + list(range(35, 60, 5)))
        for deg in angles:
            rot = Rotation.from_rotvec(math.radians(deg) * vector / np.linalg.norm(vector))
            y = x.copy()
            y[movable] = rot.apply(y[movable] - x[i]) + x[i]
            dist = np.linalg.norm(y[movable_heavy, None, :] - y[fixed][None, :, :], axis=2)
            closest = float(np.min(dist) * 10)
            choices.append((closest, deg, y))
        if sweep:
            results = {}
            lines = Path(start).read_text().splitlines()
            for closest, deg, y in choices:
                if deg == 0:
                    continue
                key = f"chi{deg:+d}"
                f = key + ".gro"
                Path(f).write_text(
                    "\n".join(
                        lines[:2]
                        + [
                            line[:20] + "".join(f"{v:14.9f}" for v in xyz)
                            for line, xyz in zip(lines[2:-1], y)
                        ]
                        + lines[-1:]
                    )
                    + "\n"
                )
                results[key] = dict(angle=deg, min_heavy_A=closest, site_A=gate(p, y), input_sha256=digest(f))
            dump("sweep.json", results)
            return
        eligible = [item for item in choices if item[1] != 0]
        closest, deg, y = min(eligible, key=lambda q: abs(q[0] - 1.8))
        x0 = next(q[0] for q in choices if q[1] == 0)
        assert closest < x0
        lines = Path("wet.gro").read_text().splitlines()
        for k in movable:
            lines[k + 2] = lines[k + 2][:20] + "".join(f"{v:14.9f}" for v in y[k])
        Path("rotamer.gro").write_text("\n".join(lines) + "\n")
        info = dict(
            residue=r.idx + 1,
            name=r.name,
            axis=axis,
            angle=deg,
            closest_A=closest,
            original_A=x0,
            gro_sha256=digest("rotamer.gro"),
            scan_A=[[q[1], q[0]] for q in choices],
            site_A=gate(p, y),
        )
        dump("rotamer.json", info)
        print(code, r.name, deg, closest, x0)


def long_minimize(code):
    with at("work/md/" + code):
        Path("emlong.mdp").write_text(mdp(1, 1010, 10000, 1, True))
        m, out = run_gmx("emlong", "wet.gro")
        assert m["mdrun_exit"] == 0
        em_read("emlong", m)


def em_read(prefix, m):
    out = Path(prefix + "_exec.log").read_text()
    maxforce = float(re.search(r"Maximum force\s*=\s*(\S+)", out)[1])
    m.update(
        gro_sha256=digest(prefix + ".gro"),
        max_force=maxforce,
        converged=maxforce < 500,
        summary=[
            s.strip()
            for s in out.splitlines()
            if re.search("Maximum force|Potential Energy|converge.*Fmax", s)
        ],
    )
    dump(prefix + ".json", m)
    return m


def read_trr(file, n):
    import struct

    with open(file, "rb") as f:
        while raw := f.read(24):
            if len(raw) < 24:
                raise ValueError("incomplete frame header")
            assert struct.unpack(">iii12s", raw) == (1993, 13, 12, b"GMX_trn_file")
            h = struct.unpack(">13i2d", f.read(68))
            assert h[2] == 72 and h[7] == 24 * h[10] and not sum(h[0:2] + h[3:7] + h[8:10]), h
            box = np.frombuffer(f.read(72), dtype=">f8").astype(float).reshape(3, 3)
            coords = np.frombuffer(f.read(24 * n), dtype=">f8").astype(float).reshape(n, 3)
            f.seek(h[7] - 24 * n, 1)
            yield h[11], box.diagonal(), coords


def minimage(delta, box):
    return delta - box * np.rint(delta / box)


def centers(p):
    idx = []
    for r in p.residues:
        a = {v.name: v.idx for v in r.atoms}
        if all(k in a for k in ("N", "CA", "C", "CB")):
            idx.append([a[k] for k in ["CA", "N", "C", "CB"]])
        if r.name in ["ILE", "THR"]:
            idx.append([a[k] for k in ["CB", "CA", "CG2", "CG1" if r.name == "ILE" else "OG1"]])
    return np.array(idx)


def diagnostics(trr, p, reference):
    bonds = np.array([[q.atom1.idx, q.atom2.idx] for q in p.bonds])
    expected = np.array([q.type.req / 10 for q in p.bonds])
    hydrogen = np.array([min(q.atom1.atomic_number, q.atom2.atomic_number) == 1 for q in p.bonds])
    c = centers(p)
    ref = np.linalg.det(reference[c[:, 1:]] - reference[c[:, 0], None, :])
    assert np.min(abs(ref)) > 1e-5
    label = lambda i: f"{p.atoms[i].residue.name}{p.atoms[i].residue.idx + 1}/{p.atoms[i].name}"
    flips = defaultdict(list)
    trace = []
    peak = {}
    frames = []
    for step, box, x in read_trr(trr, len(p.atoms)):
        assert np.isfinite(x).all()
        d = np.linalg.norm(minimage(x[bonds[:, 0]] - x[bonds[:, 1]], box), axis=1)
        rel = abs(d - expected) / expected
        vol = np.linalg.det(minimage(x[c[:, 1:]] - x[c[:, 0], None, :], box))
        for k in np.flatnonzero(vol * ref < 0):
            flips[label(c[k, 0])].append(step)
        for key, sel in [("constrained", hydrogen), ("heavy", ~hydrogen)]:
            i = int(np.argmax(rel * sel))
            if step > 0 and rel[i] > peak.get(key, {}).get("relative", -1):
                peak[key] = dict(
                    step=step,
                    relative=float(rel[i]),
                    length_A=float(d[i] * 10),
                    reference_A=float(expected[i] * 10),
                    atoms=[label(j) for j in bonds[i]],
                )
        trace.append(
            [step, float(rel[hydrogen].max()), float(rel[~hydrogen].max()), int((vol * ref < 0).sum())]
        )
        if step % 5 == 0:
            frames.append(x)
    result = dict(
        frames=len(trace),
        centers=len(c),
        flips=dict(flips),
        peak=peak,
        last_step=trace[-1][0] if trace else None,
        final_flips=trace[-1][-1] if trace else None,
        h_gt1pct_steps=sum(s[0] > 0 and s[1] > 0.01 for s in trace),
        h_gt5pct_steps=sum(s[0] > 0 and s[1] > 0.05 for s in trace),
        initial=trace[0] if trace else None,
        trace_sha256=sha(encode(trace)),
    )
    if trace:
        dump("trace.json", trace)
    return result, frames


def dynamics(task):
    init_md()
    code, start, dt, hmr, seed = task
    runid = f"{start}_{dt}fs_m{hmr}_{seed}"
    steps = (1000 if start.startswith("chi") else 2000) // dt
    os.environ["OMP_NUM_THREADS"] = "2"
    with at("work/md/" + code + "/" + runid):
        src = (
            start
            if start.startswith("chi")
            else {"relaxed": "emlong", "raw": "wet", "rotamer": "rotamer"}[start]
        )
        if start == "relaxed":
            assert read("../emlong.json")["converged"]
        gro = "../" + src + ".gro"
        p = prm.load_file("../dry.prmtop")
        x, box = read_gro(gro)
        assert bool(gate(p, x)) == (code == "3HTB")
        site = gate(p, x)
        Path("md.mdp").write_text(mdp(dt, seed, steps, 1 if hmr == "pre" else hmr))
        top = "../prepartitioned.top" if hmr == "pre" else "../wet.top"
        meta, txt = run_gmx("md", gro, top)
        meta["topology_sha256"] = digest(top)
        result = dict(
            system=code,
            start=start,
            dt_fs=dt,
            mass_factor=hmr,
            seed=seed,
            nsteps=steps,
            site_A=site,
            start_sha256=digest(gro),
            **meta,
        )
        log = Path("md.log").read_text(errors="replace") if Path("md.log").exists() else ""
        rotations = [
            float(t)
            for t in re.findall(r"(?m)^\s+\d+\s+\d+\s+(\d+\.\d+)\s+[0-9.]+\s+[0-9.]+\s+[0-9.]+\s*$", txt)
        ]
        steps_warn = [
            int(i) for i in re.findall(r"(?i)Step\s+(\d+),?\s+time\s+[^,\n]+[, ]+\s*LINCS WARNING", txt)
        ]
        stxt = [l.strip() for l in txt.splitlines() if "LINCS WARNING" in l]
        result.update(
            lincs_warnings=len(stxt),
            lincs_log=log.count("LINCS WARNING"),
            steps_warn=steps_warn,
            n_rotation_rows=len(rotations),
            max_rotation_deg=max(rotations, default=None),
            warning_excerpt=stxt[:2],
            fatal="Fatal error" in txt,
        )
        if meta["mdrun_exit"] == 0:
            result["trr_sha256"] = digest("md.trr")
            result["edr_sha256"] = digest("md.edr")
            rc, out = run(
                [GMX, "energy", "-dp", "-f", "md.edr", "-o", "observables.xvg"],
                "energy",
                "Potential\nKinetic-En.\nTotal-Energy\nTemperature\n0\n",
            )
            result["energy_exit"] = rc
            series = np.loadtxt("observables.xvg", comments=("#", "@"), ndmin=2)
            keys = [
                l.split('"')[1]
                for l in Path("observables.xvg").read_text().splitlines()
                if l.startswith("@") and ' legend "' in l
            ]
            assert len(series) == steps + 1 and "Temperature" in keys and np.isfinite(series).all(), keys
            for j, k in enumerate(keys):
                vals = series[:, j + 1]
                result[k] = dict(
                    initial=float(vals[0]),
                    final=float(vals[-1]),
                    max=float(vals.max()),
                    min=float(vals.min()),
                    step_max=int(vals.argmax()),
                    last_quarter_mean=float(vals[-(steps // 4) :].mean()),
                )
            result["geometry"], frames = diagnostics("md.trr", p, x)
            assert result["geometry"]["last_step"] == steps
            if code == "1UBQ" and start == "relaxed" and dt == 2:
                np.save("solute5.npy", np.asarray(frames))
        dump("result.json", result)
        print(
            code,
            runid,
            meta["mdrun_exit"],
            result["lincs_warnings"],
            result["max_rotation_deg"],
            result.get("Temperature", {}).get("max"),
            result.get("geometry", {}).get("h_gt1pct_steps"),
            flush=True,
        )
    return runid


def trials():
    primary = [
        (code, kind, dt, hmr, seed)
        for seed in [1010, 2020, 3030]
        for code in ("1UBQ", "3HTB")
        for kind in ("relaxed", "raw", "rotamer")
        for dt, hmr in [(2, 1), (4, 1), (4, 3)]
    ]
    return primary + [
        (code, "relaxed", dt, hmr, seed)
        for seed in [1010, 2020, 3030]
        for code in ("1UBQ", "3HTB")
        for dt, hmr in [(4, "pre"), (2, 3), (2, "pre")]
    ]


def run_trials(jobs):
    os.environ["OMP_NUM_THREADS"] = "2"
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for step in (solvate, minimize, long_minimize, stressed):
            list(pool.map(step, ["1UBQ", "3HTB"]))
        list(pool.map(dynamics, trials()[:18]))
        list(pool.map(prepartition, ["1UBQ", "3HTB"]))
        list(pool.map(dynamics, trials()[18:]))
        for code in ("1UBQ", "3HTB"):
            for seed in [1010, 2020, 3030]:
                pool.submit(kinetic, code, seed).result()


def loaded_masses(f):
    # Inspect the actual TPR, including SETTLE water. GROMACS dump writes six significant digits.
    proc = subprocess.run([GMX, "dump", "-s", f], capture_output=True, text=True, check=True)
    code, text = proc.returncode, proc.stdout
    amounts = [int(x) for x in re.findall(r"#molecules\s*=\s*(\d+)", text)]
    blocks = re.split(r"(?m)^\s*moltype \(\d+\):", text)[1:]
    assert len(blocks) == len(amounts) > 0
    pieces = [
        np.array([float(v) for v in re.findall(r"atom\[\s*\d+\]=\{type=.*?\bm=\s*([^,]+)", part)])
        for part in blocks
    ]
    v = np.array(
        [[float(x) for x in item.split(",")] for item in re.findall(r"(?m)^\s*v\[\s*\d+\]=\{([^}]+)}", text)]
    )
    masses = np.concatenate([np.tile(arr, n) for arr, n in zip(pieces, amounts)])
    assert len(masses) == len(v) and v.shape[1] == 3
    return code, np.concatenate(pieces), masses, v


def prepartition(code):
    init_md()
    with at("work/md/" + code):
        # Copy only the effective masses into the original parameter file before velocity generation.
        _, m, _, _ = loaded_masses("relaxed_4fs_m3_1010/md.tpr")
        output = []
        atoms = False
        i = 0
        for line in Path("wet.top").read_text().splitlines():
            if line.startswith("["):
                atoms = line.strip("[] ") == "atoms"
            if atoms and line.strip() and line.split()[0].isdigit():
                match = list(re.finditer(r"\S+", line))[7]
                line = line[: match.start()] + str(m[i]) + line[match.end() :]
                i += 1
            output.append(line)
        assert i == len(m)
        Path("prepartitioned.top").write_text("\n".join(output) + "\n")


def kinetic(code, seed):
    init_md()
    with at("work/md/" + code):
        refm = refv = hm = None
        info = {}
        for name, dt, h in [
            ("normal", 4, 1),
            ("in_grompp", 4, 3),
            ("prepartitioned", 4, "pre"),
            ("dt2_in_grompp", 2, 3),
            ("dt2_prepartitioned", 2, "pre"),
        ]:
            with at(f"relaxed_{dt}fs_m{h}_{seed}"):
                rc, u, m, v = loaded_masses("md.tpr")
                if name == "normal":
                    refm = m
                    refv = v
                if name == "in_grompp":
                    hm = m
                if h != 1:
                    assert np.array_equal(m, hm)
                hydrogens = refm < 1.2
                e = 0.5 * m[:, None] * v * v
                observed = read("result.json")
                info[name] = dict(
                    exit_code=rc,
                    h_atoms=int(hydrogens.sum()),
                    repartitioned_mass_sum=float(m.sum()),
                    tpr_mass_sha256=sha(m.astype("<f8").tobytes()),
                    tpr_velocity_sha256=sha(v.astype("<f8").tobytes()),
                    preconstraint_kinetic_kj_mol=float(e.sum()),
                    initial_temperature=observed["Temperature"]["initial"],
                    h_kinetic_kj_mol=float(e[hydrogens].sum()),
                    max_abs_dv_nm_ps=float(abs(v - refv).max()),
                    h_mass=float(m[hydrogens].min()),
                    h_rms_speed_nm_ps=float(np.sqrt((v[hydrogens] ** 2).sum() / hydrogens.sum())),
                )
        dump(f"kinetic_{seed}.json", info)
    return info


def sweep_trials():
    return [
        (code, f"chi{angle:+d}", dt, hmr, 1010)
        for code in ("1UBQ", "3HTB")
        for angle in range(-180, 180, 30)
        if angle
        for dt, hmr in [(2, 1), (4, 1), (4, 3)]
    ]


def confirmation_trials():
    return [
        (code, tag, dt, hmr, seed)
        for code, tag in [("1UBQ", "chi+60"), ("3HTB", "chi+40")]
        for seed in (2020, 3030)
        for dt, hmr in [(2, 1), (4, 1), (4, 3)]
    ] + [
        ("3HTB", f"chi{angle:+d}", dt, hmr, 1010)
        for angle in list(range(-55, -30, 5)) + list(range(35, 60, 5))
        for dt, hmr in [(2, 1), (4, 1), (4, 3)]
    ]


def sweep_run(jobs):
    for c in ("1UBQ", "3HTB"):
        stressed(c, True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(dynamics, sweep_trials() + confirmation_trials()))


SIDECHAINS = {
    "ALA": "CB",
    "VAL": "CB CG1 CG2",
    "LEU": "CB CG CD1 CD2",
    "ILE": "CB CG1 CG2 CD1",
    "GLY": "",
    "PRO": "CB CG CD",
    "THR": "CB OG1 CG2",
    "SER": "CB OG",
    "CYS": "CB SG",
    "MET": "CB CG SD CE",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ASP": "CB CG OD1 OD2",
    "GLU": "CB CG CD OE1 OE2",
    "ASN": "CB CG OD1 ND2",
    "GLN": "CB CG CD OE1 NE2",
    "ARG": "CB CG CD NE CZ NH1 NH2",
    "LYS": "CB CG CD CE NZ",
}
RESMAP = {
    "HIE": "HIS",
    "HID": "HIS",
    "HIP": "HIS",
    "HSE": "HIS",
    "HSD": "HIS",
    "HSP": "HIS",
    "ASH": "ASP",
    "GLH": "GLU",
    "CYX": "CYS",
    "CYM": "CYS",
    "LYN": "LYS",
}


def receptor(path, mols):
    from scipy.spatial import cKDTree

    lines = path.read_text().splitlines()
    residues = defaultdict(dict)
    atoms = []
    waters = []
    others = Counter()
    group = 0
    for l in lines:
        if l.startswith("ENDMDL"):
            break
        if l.startswith("TER"):
            group += 1
        if not l.startswith(("ATOM  ", "HETATM")) or l[16] not in " A1":
            continue
        name = l[12:16].strip()
        if l[76:78].strip() in ("H", "D") or name.lstrip("123").startswith("H"):
            continue
        resname = l[17:20].strip()
        ident = (group, l[21], l[22:27].strip(), resname)
        pos = np.asarray([float(l[i : i + 8]) for i in (30, 38, 46)])
        label = "".join(ident[1:]) + "/" + name
        if resname in ("WAT", "HOH", "SOL", "TIP", "H2O"):
            if name.startswith("O"):
                waters.append((label, pos))
            continue
        res = RESMAP.get(resname, resname)
        if res in SIDECHAINS:
            residues[ident][name] = pos
            atoms.append((label, pos))
        else:
            others[resname] += 1
    missing = {}
    gaps = []
    previous = None
    for k, aa in residues.items():
        res = RESMAP.get(k[3], k[3])
        required = set(("N CA C O " + SIDECHAINS[res]).split())
        if res == "ILE" and "CD" in aa:
            required.discard("CD1")
        if "OT1" in aa or "O1" in aa:
            required.discard("O")
        absent = sorted(required - set(aa))
        if absent:
            missing["".join(k[1:])] = absent
        if previous is not None and previous[:2] == k[:2] and "C" in residues[previous] and "N" in aa:
            step = float(np.linalg.norm(residues[previous]["C"] - aa["N"]))
            if step > 1.8:
                gaps.append(["".join(previous[1:]), "".join(k[1:]), step])
        previous = k

    def contact(pool):
        tree = cKDTree([v[1] for v in pool])
        cases = {}
        for name, m in mols.items():
            idx = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
            x = m.GetConformer().GetPositions()[idx]
            dist, ix = tree.query(x)
            i = int(np.argmin(dist))
            cases[name] = [float(dist[i]), idx[i], pool[ix[i]][0], int((dist < 2.0).sum())]
        return cases

    return dict(
        amino_acids=len(residues),
        water_oxygens=len(waters),
        protein_atoms=len(atoms),
        nonstandard_heavy_by_name=dict(others),
        model_count=sum(s.startswith("MODEL") for s in lines) or 1,
        missing_heavy=missing,
        peptide_gaps=gaps,
        nearest_protein=contact(atoms),
        nearest_water=contact(waters) if waters else {},
    )


def extra_cases(info, mols):
    clusters = defaultdict(list)
    for k, m in mols.items():
        clusters[Chem.MolToSmiles(heavy(m), isomericSmiles=False)].append(k)
    extra = []
    for members in clusters.values():
        for u, v in itertools.combinations(sorted(members), 2):
            if smiles(mols[u]) == smiles(mols[v]):
                continue
            sm = [openfe.SmallMoleculeComponent.from_rdkit(mols[k], name=k) for k in (u, v)]
            desc = {k: describe(mols[k]) for k in (u, v)}
            for method, mapper in mapper_data().items():
                m, status, w, log = fresh(mapper, *sm)
                row, det = edge_record(
                    info["series"], u, v, "stereo_pair", method, m, status, w, log, info["ligands"], desc
                )
                extra.append(dict(row=row, witness=det))
    return extra


def audit_structures():
    setup_map()
    Path("raw/receptor").mkdir(exist_ok=True)
    Path("work/structures").mkdir(exist_ok=True)
    for n, d in series():
        stem = n.replace("/", "_") + ".json"
        m = read("work/mapping/" + stem)["info"]
        src, mols, _, path = source(n, d)
        assert m["ligands"] == src["ligands"]
        st = receptor(path, mols)
        st["stereo_pairs"] = extra_cases(m, mols)
        if n.startswith("plb/"):
            p = m["target"].upper()
            f = Path("raw/receptor") / (p + ".pdb")
            url = "https://files.rcsb.org/download/" + f.name
            if not f.exists():
                urllib.request.urlretrieve(url, f)
            lines = f.read_text().splitlines()
            assert lines[0].startswith("HEADER") and p in lines[0]

            def count(flag):
                return [
                    l[10:].strip()
                    for l in lines
                    if re.match(r"^REMARK " + flag + r"\s+(?:\d+\s+)?[A-Z0-9]{3}\s+\w\s+-?\d+", l)
                ]

            st.update(
                pdb_url=url,
                crystal_sha256=digest(f),
                crystal_missing_465=count("465"),
                crystal_incomplete_470=count("470"),
            )
            st["reported_protonation_uncertainty"] = any(
                "protonation" in str(q).lower()
                for q in yaml_data(d / "00_data/target.yml").get("comments") or []
            )
        dump("work/structures/" + stem, st)
        print(
            n,
            st["amino_acids"],
            st["water_oxygens"],
            len(st["missing_heavy"]),
            len(st["peptide_gaps"]),
            min(r[0] for r in st["nearest_protein"].values()),
            len(st["stereo_pairs"]),
            flush=True,
        )


def position_check(task):
    # Isolate OpenFE's actual mapping validator and coordinate methods, before minimization.
    # Only ligand atoms participate. Unmapped solvent and receptor have no influence on these assignments.
    from openfe.protocols.openmm_rfe.hybridtop_protocols import RelativeHybridTopologyProtocol as Protocol
    from openfe.protocols.openmm_rfe._rfe_utils.topologyhelpers import set_and_check_new_positions
    from openfe.protocols.openmm_rfe._rfe_utils.relative import HybridTopologyFactory
    from openmm import System, unit
    from openmm.app import Topology, element
    import inspect

    name, d = task
    stem = name.replace("/", "_") + ".json"
    data = read("work/mapping/" + stem)
    st = read("work/structures/" + stem)
    info, mols, _, _ = source(name, d)
    assert info["ligands"] == data["info"]["ligands"]
    desc = {k: describe(m) for k, m in mols.items()}
    components = {k: openfe.SmallMoleculeComponent.from_rdkit(m, name=k) for k, m in mols.items()}
    tops = {}
    for key, mol in mols.items():
        t = Topology()
        res = t.addResidue("LIG", t.addChain())
        atoms = [
            t.addAtom(
                a.GetSymbol() + str(a.GetIdx()), element.Element.getByAtomicNumber(a.GetAtomicNum()), res
            )
            for a in mol.GetAtoms()
        ]
        for bond in mol.GetBonds():
            t.addBond(atoms[bond.GetBeginAtomIdx()], atoms[bond.GetEndAtomIdx()])
        tops[key] = t

    def check(row):
        a, b = row["ligand_a"], row["ligand_b"]
        da, db = desc[a], desc[b]
        mapping = {int(pair.split(">")[0]): int(pair.split(">")[1]) for pair in row["map0"].split()}
        result = dict(
            mapping_sha256=row["mapping_sha256"],
            protocol_mapping="no_mapping",
            position_warnings=None,
            max_old_bond_change_fraction=None,
            affected_old_bonds=None,
            old_tetra_checked=None,
            old_tetra_sign_changes=None,
        )
        examples = {}
        if not mapping:
            return result, examples
        try:
            comp = openfe.LigandAtomMapping(components[a], components[b], mapping)
            Protocol._validate_mapping(comp, dict(stateA=[components[a]], stateB=[components[b]]))
        except Exception as exc:
            result["protocol_mapping"] = type(exc).__name__
            examples["rejection"] = str(exc)[:240]
            return result, examples
        result["protocol_mapping"] = "accepted"
        # Provide both state topologies with the exact SDF numbering. Use the default 1 A per-axis threshold.
        x = da["x"]
        y = db["x"]
        factory = object.__new__(HybridTopologyFactory)
        factory._old_positions = unit.Quantity(x, unit.angstrom)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            factory._new_positions = set_and_check_new_positions(
                dict(old_to_new_atom_map=mapping, new_mol_indices=list(range(len(y)))),
                tops[a],
                tops[b],
                factory._old_positions,
                unit.Quantity(y, unit.angstrom),
            )
        result["position_warnings"] = sum("deviates by more" in str(w.message) for w in caught)
        assert result["position_warnings"] == sum(
            float(abs(x[i] - y[j]).max()) > 1 for i, j in mapping.items()
        )
        factory._old_to_hybrid_map = {i: i for i in range(len(x))}
        assigned = {v: k for k, v in mapping.items()}
        extra = [j for j in range(len(y)) if j not in assigned]
        assigned.update({j: len(x) + i for i, j in enumerate(extra)})
        factory._new_to_hybrid_map = assigned
        factory._hybrid_system = System()
        for i in range(len(x) + len(extra)):
            factory._hybrid_system.addParticle(1.0)
        mixed = factory._compute_hybrid_positions().value_in_unit(unit.angstrom)[: len(x)]
        # Only heavy-heavy pairs that remain mapped in the heavy-only analysis can move these centers.
        # Omit H-to-heavy substitutions from geometry checks (constraints can demap these later).
        ambiguous = {i for i, j in mapping.items() if db["z"][j] == 1}
        selected = [
            (i, j)
            for i, j in da["bonds"]
            if min(da["z"][i], da["z"][j]) > 1 and i not in ambiguous and j not in ambiguous
        ]
        changes = []
        for i, j in selected:
            before = float(np.linalg.norm(x[i] - x[j]))
            after = float(np.linalg.norm(mixed[i] - mixed[j]))
            changes.append((abs(after / before - 1), [i, j], before, after))
        result["max_old_bond_change_fraction"] = max(changes)[0] if changes else None
        result["affected_old_bonds"] = sum(ch[0] > 0.25 for ch in changes)
        if result["affected_old_bonds"]:
            examples["bonds_over25"] = [list(z) for z in changes if z[0] > 0.25]
        checked = 0
        flips = []
        for i, tag in da["stereo"].items():
            if tag not in ("R", "S", "r", "s") or da["tags"][i] not in (1, 2):
                continue
            ids = sorted(j for j in da["neighbors"][i] if da["z"][j] > 1)
            if len(ids) not in (3, 4) or any(k in ambiguous for k in ids + [i]):
                continue
            center = i if len(ids) == 3 else ids[3]

            def volume(pos):
                return float(np.linalg.det(pos[ids[:3]] - pos[center]))

            before = volume(x)
            after = volume(mixed)
            if min(abs(before), abs(after)) <= 0.1:
                continue
            checked += 1
            if before * after < 0:
                flips.append(dict(old_center=i, neighbors=ids, volume_A3=[before, after], old_cip=tag))
        result.update(old_tetra_checked=checked, old_tetra_sign_changes=len(flips))
        if flips:
            examples["geometry_sign_changes"] = flips
        return result, examples

    output = dict(
        details=[],
        tests=[],
        sources={
            f.__name__: digest(inspect.getfile(f))
            for f in [Protocol, set_and_check_new_positions, HybridTopologyFactory]
        },
    )
    logging.disable(logging.WARNING)
    for i, row in enumerate(data["rows"] + [x["row"] for x in st["stereo_pairs"]]):
        summary, examples = check(row)
        output["tests"].append(summary)
        if examples:
            output["details"].append(dict(index0=i, **examples))
    dump("work/validation/" + stem, output)
    print(name, len(output["tests"]), len(output["details"]), flush=True)


def validate_all(jobs):
    import multiprocessing as mp

    setup_map()
    Path("work/validation").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("fork")) as pool:
        list(pool.map(position_check, list(series())))


def hybrid_replay():
    """Build full, constrained ligand-only Sage hybrids for every sign-change pair, with matched mapper controls."""
    setup_map()
    from openfe.protocols.openmm_rfe._rfe_utils import topologyhelpers as helpers
    from openfe.protocols.openmm_rfe._rfe_utils.relative import HybridTopologyFactory
    from openff.interchange import Interchange
    from openff.toolkit import ForceField, Molecule
    import openmm as mm
    from openmm import unit
    import torch

    torch.set_num_threads(1)
    ff = ForceField("openff-2.3.0.offxml")

    def make(m):
        mol = Molecule.from_rdkit(m, hydrogens_are_explicit=True, allow_undefined_stereo=True)
        mol.name = "LIG"
        for i, atom in enumerate(mol.atoms):
            atom.metadata.update(residue_name="LIG", residue_number="1", chain_id="A")
            atom.name = atom.symbol + str(i + 1)
        ic = Interchange.from_smirnoff(ff, [mol])
        system = ic.to_openmm(combine_nonbonded_forces=True)
        top = ic.topology.to_openmm()
        assert top.getNumResidues() == 1 and top.getNumAtoms() == m.GetNumAtoms()
        assert [atom.element.atomic_number for atom in top.atoms()] == [
            a.GetAtomicNum() for a in m.GetAtoms()
        ]
        return system, top, unit.Quantity(m.GetConformer().GetPositions(), unit.angstrom)

    def identity(m, x):
        tmp = Chem.Mol(m)
        xyz = x.value_in_unit(unit.angstrom)
        for i, v in enumerate(xyz):
            tmp.GetConformer().SetAtomPosition(i, v)
        Chem.AssignStereochemistryFrom3D(tmp, replaceExistingTags=True)
        Chem.AssignStereochemistry(tmp, cleanIt=True, force=True)
        return dict(
            smiles=smiles(tmp),
            stereo=[
                [i, k]
                for i, k in Chem.FindMolChiralCenters(
                    tmp, includeUnassigned=True, useLegacyImplementation=False
                )
            ],
            xyz_A=np.asarray(xyz).tolist(),
            xyz_sha256=sha(np.asarray(xyz, dtype="<f8").tobytes()),
        )

    def evaluate_mapping(row, a, b, mol):
        s, t, x = a
        z, u, y = b
        pairs = {int(e.split(">")[0]): int(e.split(">")[1]) for e in row["map0"].split()}
        mapping = helpers.get_system_mappings(
            pairs, s, t, np.array([0]), z, u, np.array([0]), fix_constraints=True
        )
        core = mapping["old_to_new_core_atom_map"]
        p = helpers.set_and_check_new_positions(mapping, t, u, x, y)
        factory = HybridTopologyFactory(s, x, t, z, p, u, mapping["old_to_new_atom_map"], core)
        system = factory.hybrid_system
        out = dict(
            hybrid_sha256=sha(mm.XmlSerializer.serialize(system).encode()),
            effective_map0=sorted([int(i), int(j)] for i, j in core.items()),
            particles=system.getNumParticles(),
            removed_pairs=len(pairs) - len(core),
            old_input=identity(mol, x),
        )
        ctx = mm.Context(system, mm.VerletIntegrator(0.0005), mm.Platform.getPlatformByName("Reference"))
        ctx.setPositions(factory.hybrid_positions)
        params = dict(ctx.getParameters())
        for key in params:
            if key.startswith("lambda"):
                ctx.setParameter(key, 0)
        out["parameters"] = dict(ctx.getParameters())

        def obs(context):
            state = context.getState(getEnergy=True, getPositions=True, getForces=True)
            f = state.getForces(asNumpy=True)._value
            return dict(
                energy_kJ_mol=state.getPotentialEnergy()._value,
                force_max=float(np.max(np.linalg.norm(f, axis=1))),
                old_projection=identity(mol, factory.old_positions(state.getPositions(asNumpy=True))),
            )

        out["before"] = obs(ctx)
        mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 2000)
        out["after"] = obs(ctx)
        minimized = ctx.getState(getPositions=True).getPositions(asNumpy=True)
        del ctx
        out["short_md"] = []
        for seed in [1010, 2020, 3030]:
            integrator = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.002)
            integrator.setRandomNumberSeed(seed)
            ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
            ctx.setPositions(minimized)
            for k, v in out["parameters"].items():
                ctx.setParameter(k, v)
            ctx.setVelocitiesToTemperature(300.0, seed)
            frames = []
            hasher = hashlib.sha256()
            for step in range(50, 1001, 50):
                integrator.step(50)
                state = ctx.getState(getEnergy=True, getPositions=True)
                coords = state.getPositions(asNumpy=True)
                assert np.isfinite(coords._value).all()
                hasher.update(np.asarray(coords._value, dtype="<f8").tobytes())
                old = identity(mol, factory.old_positions(coords))
                frames.append(
                    dict(
                        step=step,
                        old_stereo=old["stereo"],
                        changed=old["smiles"] != out["old_input"]["smiles"],
                        potential_kJ_mol=state.getPotentialEnergy()._value,
                    )
                )
            out["short_md"].append(
                dict(
                    seed=seed,
                    dt_fs=2,
                    frames=frames,
                    positions_nm_sha256=hasher.hexdigest(),
                    final=old,
                    changed_frames=sum(v["changed"] for v in frames),
                )
            )
            del ctx, integrator
        return out

    positions = []
    logging.disable(logging.WARNING)
    for label, folder in series():
        stem = label.replace("/", "_") + ".json"
        rows = read("work/mapping/" + stem)["rows"]
        tests = read("work/validation/" + stem)["tests"]
        keys = {
            (r["ligand_a"], r["ligand_b"])
            for r, test in zip(rows, tests)
            if test["old_tetra_sign_changes"] or (test["max_old_bond_change_fraction"] or 0) > 6
        }
        if not keys:
            continue
        # Read pristine SDFs. The nonlegacy RDKit CIP annotator used in the audit can leave
        # lowercase pseudoasymmetric descriptors on a Mol, which OpenFF rejects if reused.
        path = folder / ("ligands.sdf" if label.startswith("ib/") else "02_ligands/ligands.sdf")
        mols = {m.GetProp("_Name"): m for m in Chem.SDMolSupplier(str(path), removeHs=False)}
        systems = {name: make(mols[name]) for name in sorted({v for k in keys for v in k})}
        for j, (r, v) in enumerate(zip(rows, tests)):
            pair = r["ligand_a"], r["ligand_b"]
            if pair not in keys or v["protocol_mapping"] != "accepted":
                continue
            a, b = pair
            desc = dict(
                series=label,
                ligand_a=a,
                ligand_b=b,
                index0=j,
                source=r["source"],
                method=r["method"],
                mapping_sha256=r["mapping_sha256"],
                charge_delta=r["charge_delta"],
            )
            with warnings.catch_warnings(record=True) as warnings_seen:
                warnings.simplefilter("always")
                desc.update(evaluate_mapping(r, systems[a], systems[b], mols[a]))
            desc["coordinate_warnings"] = sum("deviates by more" in str(w.message) for w in warnings_seen)
            desc["warning_classes"] = dict(Counter(w.category.__name__ for w in warnings_seen))
            for phase in ["before", "after"]:
                desc[phase]["old_identity_changed"] = (
                    desc[phase]["old_projection"]["smiles"] != desc["old_input"]["smiles"]
                )
            positions.append(desc)
            print(
                label,
                j,
                r["method"],
                desc["coordinate_warnings"],
                desc["before"]["old_identity_changed"],
                desc["after"]["old_identity_changed"],
                round(desc["before"]["energy_kJ_mol"], 4),
                round(desc["after"]["energy_kJ_mol"], 4),
                flush=True,
            )
    dump("work/hybrids.json", positions)


def isolated_controls():
    """Run state A alone through the same minimization and short dynamics, and measure signed volumes from coordinates."""
    setup_map()
    from openff.interchange import Interchange
    from openff.toolkit import ForceField, Molecule
    import openmm as mm
    from openmm import unit
    import torch

    torch.set_num_threads(1)
    ff = ForceField("openff-2.3.0.offxml")
    selected = read("work/hybrids.json")
    controls = {}
    for label, folder in series():
        names = {item["ligand_a"] for item in selected if item["series"] == label}
        if not names:
            continue
        path = folder / ("ligands.sdf" if label.startswith("ib/") else "02_ligands/ligands.sdf")
        mols = {m.GetProp("_Name"): m for m in Chem.SDMolSupplier(str(path), removeHs=False)}
        for name in sorted(names):
            raw = mols[name]
            mol = Molecule.from_rdkit(raw, hydrogens_are_explicit=True, allow_undefined_stereo=True)
            mol.name = "LIG"
            for i, atom in enumerate(mol.atoms):
                atom.metadata.update(residue_name="LIG", residue_number="1", chain_id="A")
                atom.name = atom.symbol + str(i + 1)
            ic = Interchange.from_smirnoff(ff, [mol])
            system = ic.to_openmm(combine_nonbonded_forces=True)
            ctx = mm.Context(system, mm.VerletIntegrator(0.0005), mm.Platform.getPlatformByName("Reference"))
            initial = raw.GetConformer().GetPositions()
            ctx.setPositions(unit.Quantity(initial, unit.angstrom))
            mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 2000)
            minimized = ctx.getState(getPositions=True).getPositions(asNumpy=True)
            del ctx
            record = dict(
                series=label,
                name=name,
                input_smiles=smiles(raw),
                system_sha256=sha(mm.XmlSerializer.serialize(system).encode()),
                centers=[],
                replicates=[],
            )
            for i, cip in Chem.FindMolChiralCenters(
                Chem.Mol(raw), includeUnassigned=False, useLegacyImplementation=False
            ):
                adjacent = sorted(
                    n.GetIdx() for n in raw.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() > 1
                )
                if len(adjacent) in (3, 4):
                    record["centers"].append(
                        dict(center=i, cip=cip, order=adjacent + ([i] if len(adjacent) == 3 else []))
                    )
            for seed in [1010, 2020, 3030]:
                integ = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.002)
                integ.setRandomNumberSeed(seed)
                ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("Reference"))
                ctx.setPositions(minimized)
                ctx.setVelocitiesToTemperature(300.0, seed)
                frames = []
                for step in range(50, 1001, 50):
                    integ.step(50)
                    x = (
                        ctx.getState(getPositions=True)
                        .getPositions(asNumpy=True)
                        .value_in_unit(unit.angstrom)
                    )
                    tmp = Chem.Mol(raw)
                    for i, v in enumerate(x):
                        tmp.GetConformer().SetAtomPosition(i, v)
                    Chem.AssignStereochemistryFrom3D(tmp, replaceExistingTags=True)
                    Chem.AssignStereochemistry(tmp, cleanIt=True, force=True)
                    frames.append(
                        dict(
                            step=step,
                            changed=smiles(tmp) != record["input_smiles"],
                            volumes_A3=volumes(record["centers"], x),
                        )
                    )
                record["replicates"].append(dict(seed=seed, frames=frames, final_A=x.tolist()))
                del ctx, integ
            key = label + "/" + name
            controls[key] = record
            print(key, sum(f["changed"] for rep in record["replicates"] for f in rep["frames"]), flush=True)
    dump("work/isolated.json", controls)


def volumes(centers, xyz):
    def det(v):
        a, b, c, d = v
        x, y, z = ([i - j for i, j in zip(t, d)] for t in [a, b, c])
        return (
            x[0] * (y[1] * z[2] - y[2] * z[1])
            - x[1] * (y[0] * z[2] - y[2] * z[0])
            + x[2] * (y[0] * z[1] - y[1] * z[0])
        )

    return [float(det([xyz[i] for i in item["order"]])) for item in centers]


def load_prepared(path):
    from openmm import app, unit

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        pdb = app.PDBFile(str(path))
        g = openfe.ProteinComponent.from_pdb_file(path)
        ti = g.to_openmm_topology()
        x = np.asarray(g.to_openmm_positions().value_in_unit(unit.nanometer))
    labels = [
        f"{a.residue.chain.id}{a.residue.id}{a.residue.insertionCode.strip()}{a.residue.name}/{a.name}"
        for a in ti.atoms()
    ]

    def peptide(t):
        return sorted(
            [
                sorted((i.index, j.index))
                for i, j in t.bonds()
                if {i.name, j.name} == {"C", "N"} and i.residue != j.residue
            ]
        )

    pairs = peptide(ti)
    original = pdb.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    offset = float(np.max(abs(x - original)))
    assert offset < 1e-6 and ti.getNumAtoms() == len(original)
    long = []
    for i, j in pairs:
        d = float(np.linalg.norm(x[i] - x[j]) * 10)
        if d > 1.8:
            long.append(dict(indices0=[i, j], atoms=[labels[i], labels[j]], length_A=d))
    data = dict(
        pdb_sha256=digest(path),
        positions_sha256=sha(x.astype("<f8").tobytes()),
        atoms=len(labels),
        peptide_count=len(pairs),
        bonds_agree=peptide(pdb.topology) == pairs,
        max_xyz_diff_nm=offset,
        long_bonds=long,
        warnings=dict(Counter(warning.category.__name__ for warning in w)),
    )
    return data, ti, x, labels, pairs


def check_receptor(task):
    label, folder = task
    path = folder / ("protein.pdb" if label.startswith("ib/") else "01_protein/crd/protein.pdb")
    try:
        summary, top, xyz, labels, pairs = load_prepared(path)
    except (ValueError, TypeError, KeyError, RuntimeError) as e:
        summary = dict(
            pdb_sha256=digest(path), read_exception=type(e).__name__, error_sha256=sha(str(e).encode())
        )
        Path("work/peptide/" + label.replace("/", "_") + ".log").write_text(str(e))
    dump("work/peptide/" + label.replace("/", "_") + ".json", summary)
    print(label, summary.get("read_exception"), len(summary.get("long_bonds", [])), flush=True)


def reorder_light_chain():
    # Preserve all lines except the order of four contiguous residue blocks. The order comes from 2ZFF.
    reference = Path("raw/receptor/2ZFF.pdb")
    if not reference.exists():
        reference.parent.mkdir(exist_ok=True)
        urllib.request.urlretrieve("https://files.rcsb.org/download/2ZFF.pdb", reference)
    names = [
        s[17:27]
        for s in reference.read_text().splitlines()
        if s.startswith("ATOM  ") and s[21] == "L" and s[12:16].strip() == "CA" and s[16] in " A"
    ][:4]
    assert [n[:3] for n in names] == ["GLU", "ALA", "ASP", "CYS"]
    source = Path("ib/prepared_structures/jacs_set/thrombin/protein.pdb")
    raw = source.read_text().splitlines(keepends=True)
    ids = [i for i, s in enumerate(raw) if s.startswith("ATOM  ") and s[17:27] in names]
    assert ids == list(range(min(ids), max(ids) + 1)) and len(ids) > 40
    old = list(dict.fromkeys(raw[i][17:27] for i in ids))
    assert old == names[::-1]
    perm = list(range(len(raw)))
    perm[ids[0] : ids[-1] + 1] = sorted(ids, key=lambda i: names.index(raw[i][17:27]))
    changed = Path("work/peptide/reordered.pdb")
    changed.write_text("".join(raw[i] for i in perm))
    atomlines = [i for i, s in enumerate(raw) if s.startswith(("ATOM  ", "HETATM"))]
    idx = {j: i for i, j in enumerate(atomlines)}
    order = [idx[j] for j in perm if j in idx]
    assert len(order) == len(atomlines)
    dump(
        "work/peptide/order.json",
        dict(
            pdb="2ZFF",
            reference_sha256=digest(reference),
            source_sha256=digest(source),
            intervention_sha256=digest(changed),
            old_order=old,
            crystal_order=names,
            new_to_old_atom0=order,
        ),
    )


def receptor_energy(arm):
    import openmm as mm
    from openmm import app

    path = (
        Path("work/peptide/reordered.pdb")
        if arm == "reordered"
        else Path("ib/prepared_structures") / arm / "thrombin/protein.pdb"
    )
    data, t, x, labels, pairs = load_prepared(path)
    resources = ["amber14-all.xml", "amber14/protein.ff14SB.xml", "amber14/tip3p.xml"]
    data["ff_sha256"] = {f: digest(Path(app.__file__).parent / "data" / f) for f in resources}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        system = app.ForceField("amber14-all.xml", "amber14/tip3p.xml").createSystem(
            t, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=True, removeCMMotion=False
        )
    data["build_warnings"] = dict(Counter(q.category.__name__ for q in w))
    data["xml_sha256"] = sha(mm.XmlSerializer.serialize(system).encode())
    bonds = {}
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
        if isinstance(f, mm.HarmonicBondForce):
            for j in range(f.getNumBonds()):
                u, v, r, k = f.getBondParameters(j)
                bonds[tuple(sorted((u, v)))] = (r._value, k._value)
    for q in data["long_bonds"]:
        i, j = q["indices0"]
        r, k = bonds[i, j]
        q.update(r0_nm=r, k_kJ_mol_nm2=k, penalty_kJ_mol=0.5 * k * (q["length_A"] / 10 - r) ** 2)
    ctx = mm.Context(system, mm.VerletIntegrator(0.0005), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(x)

    def obs():
        state = ctx.getState(getEnergy=True, getPositions=True, getForces=True)
        v = state.getPositions(asNumpy=True)._value
        force = state.getForces(asNumpy=True)._value
        groups = {
            type(f).__name__: ctx.getState(getEnergy=True, groups={i}).getPotentialEnergy()._value
            for i, f in enumerate(system.getForces())
        }
        np.save("work/peptide/" + arm + "_" + str(stage) + "_forces.npy", force)
        vals = [(float(np.linalg.norm(v[i] - v[j]) * 10), i, j) for i, j in pairs]
        chosen = [(l, i, j) for l, i, j in vals if i < 55 or l > 1.8]
        return dict(
            total_kJ_mol=state.getPotentialEnergy()._value,
            groups=groups,
            max_CN_A=max(vals)[0],
            witnesses=[[labels[i], labels[j], l] for l, i, j in chosen],
            force_sha256=sha(force.astype("<f8").tobytes()),
            force_max=float(np.linalg.norm(force, axis=1).max()),
            positions_sha256=sha(v.astype("<f8").tobytes()),
            light_CA_A={
                a: (10 * v[j]).tolist()
                for j, a in enumerate(labels)
                if a.startswith("L") and a.endswith("/CA")
            },
        )

    stage = "initial"
    data[stage] = obs()
    if arm in ("jacs_set", "reordered"):
        mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 250)
        stage = "minimized"
        data[stage] = obs()
    dump(f"work/peptide/energy_{arm}.json", data)
    print(arm, data["initial"]["total_kJ_mol"], data.get("minimized", {}).get("total_kJ_mol"), flush=True)


def peptide_audit(jobs):
    import multiprocessing as mp

    setup_map()
    Path("work/peptide").mkdir(exist_ok=True)
    reorder_light_chain()
    with ProcessPoolExecutor(max_workers=min(jobs, 8), mp_context=mp.get_context("fork")) as pool:
        list(pool.map(check_receptor, list(series())))
        list(pool.map(receptor_energy, ["jacs_set", "reordered", "charge_annihilation_set"]))
    result = read("work/peptide/order.json")
    for stage in ["initial", "minimized"]:
        f = np.load(f"work/peptide/jacs_set_{stage}_forces.npy")
        g = np.load(f"work/peptide/reordered_{stage}_forces.npy")
        ix = np.array(result["new_to_old_atom0"])
        d = f[ix] - g
        norm = np.linalg.norm(d, axis=1)
        result[stage] = dict(
            force_max=float(norm.max()),
            force_rms=float(np.sqrt(np.mean(norm**2))),
            atom0_original=int(ix[norm.argmax()]),
        )
    src = Path("ib/prepared_structures/jacs_set/thrombin/protein.pdb")
    _, _, x, names, _ = load_prepared(src)
    _, _, y, newnames, _ = load_prepared(Path("work/peptide/reordered.pdb"))
    assert np.array_equal(x[ix], y) and [names[i] for i in ix] == newnames
    result["max_abs_coordinate_delta_nm"] = float(abs(x[ix] - y).max())
    dump("work/peptide/order.json", result)


def check_jz4():
    with at("work/md/3HTB"):
        v = {}
        for selector in ["1", "2"]:
            path = "jz4_" + selector + ".frcmod"
            rc, _ = run(
                ["parmchk2", "-i", "jz4.mol2", "-f", "mol2", "-o", path, "-s", selector],
                "validate_" + selector,
            )
            v[selector] = dict(exit=rc, frcmod_sha256=digest(path))
            assert digest(path) == digest("jz4.frcmod")
        return v


def check_versions():
    import importlib.metadata as im
    import sys
    import openfe, kartograf, lomap

    base = Path(sys.prefix)
    record = dict(
        python=sys.version.split()[0],
        packages=[
            p.stem
            for k in ("openfe", "kartograf", "lomap2", "gufe", "openff-forcefields", "openff-nagl-models")
            for p in sorted((base / "conda-meta").glob(k + "-*.json"))
        ],
        reported_versions=dict(
            openfe=openfe.__version__, kartograf=kartograf.__version__, lomap=lomap.__version__
        ),
        libraries={
            k: im.version(k)
            for k in (
                "rdkit",
                "numpy",
                "networkx",
                "pyyaml",
                "openmm",
                "openff-toolkit",
                "openff-nagl",
                "openff-interchange",
                "scipy",
            )
        },
    )
    dump("work/openfe_versions.json", record)


def graph_profile(nodes, rows):
    # Distinct undirected reachability. Preserve each separate published network for this comparison.
    def connected(kept):
        parent = {x: x for x in nodes}

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        for r in kept:
            a, b = root(r["ligand_a"]), root(r["ligand_b"])
            parent[b] = a
        sizes = sorted(Counter(root(i) for i in nodes).values(), reverse=True)
        return dict(
            components=len(sizes),
            largest=sizes[0],
            singletons=sizes.count(1),
            comparable_pairs=sum(n * (n - 1) // 2 for n in sizes),
        )

    gate = [r for r in rows if r["protocol_mapping"] == "accepted"]
    geometry = [r for r in gate if r["max_A"] is not None and r["max_A"] <= 3 and not r["affected_old_bonds"]]
    return dict(submitted=connected(rows), accepted=connected(gate), screened=connected(geometry))


def map_summary(rows):
    counts = Counter(r["protocol_mapping"] for r in rows)
    ok = [r for r in rows if r["protocol_mapping"] == "accepted"]
    out = dict(
        rows=len(rows),
        status=dict(Counter(r["status"] for r in rows)),
        protocol_mapping=dict(counts),
        nonzero_charge_delta=sum(r["charge_delta"] != 0 for r in rows),
        delta_G_present=sum(r["dg_B_minus_A"] is not None for r in rows),
        logM_present=sum(r["logM_B_minus_A"] is not None for r in rows),
        checked_tetra=sum(r["checked_tetra"] for r in rows),
        cip_only_centers=sum(r["cip_only"] for r in rows),
        gt1_A=sum(r["gt1_A"] > 0 for r in rows),
        gt3_A=sum(r["gt3_A"] > 0 for r in rows),
        accepted_position_warn=sum(r["position_warnings"] > 0 for r in ok),
        accepted_old_bond_gt25pct=sum(r["affected_old_bonds"] > 0 for r in ok),
        accepted_bond_gt25_no_position_warning=sum(
            r["affected_old_bonds"] > 0 and r["position_warnings"] == 0 for r in ok
        ),
        accepted_tetra_sign_change=sum(r["old_tetra_sign_changes"] > 0 for r in ok),
        max_A=max((r["max_A"] for r in rows if r["max_A"] is not None), default=None),
        max_bond_fraction=max(
            (r["max_old_bond_change_fraction"] for r in ok if r["max_old_bond_change_fraction"] is not None),
            default=None,
        ),
    )
    for k in [
        "inversions",
        "tetra_disagreement",
        "cip_only",
        "lost_bonds",
        "gained_bonds",
        "broken_ring_bonds",
        "partial_rings",
        "h_heavy",
        "order_changes",
        "element_changes",
    ]:
        out[k + "_rows"] = sum(r[k] > 0 for r in rows)
    out["disconnected_core_rows"] = sum(r["common_components"] > 1 for r in rows)
    return out


def inventory(series_data, rows):
    byseries = defaultdict(list)
    for r in rows:
        byseries[r["series"]].append(r)
    combined = Counter()
    for label, record in series_data.items():
        st = record["structure"]
        lig = record["ligands"]
        sets = {}
        for k in ("protein", "water"):
            sets[k] = {n for n, d in st["nearest_" + k].items() if d[0] < 1.8}
        endpoints = sets["protein"] | sets["water"]
        published = [q for q in byseries[label] if q["method"] == "published"]
        summary = dict(
            ligand_records=len(lig),
            protein_lt1_8_A=len(sets["protein"]),
            water_lt1_8_A=len(sets["water"]),
            either_lt1_8_A=len(endpoints),
            incident_published=sum(
                r["ligand_a"] in endpoints or r["ligand_b"] in endpoints for r in published
            ),
            ligand_chemistry_alerts=sum(bool(v["problems"]) for v in lig.values()),
            metadata_charge_diff=sum(v["net"] != v.get("metadata_charge", v["net"]) for v in lig.values()),
            metadata_stereo_diff=sum(v.get("metadata_stereo", False) for v in lig.values()),
            metadata_only=len(record["metadata_only"]),
            missing_heavy_residues=len(st["missing_heavy"]),
            peptide_gaps=len(st["peptide_gaps"]),
            measurements=sum(
                v["measurement"] is not None and v["measurement"]["value"] is not None for v in lig.values()
            ),
            graphml_mismatch=sum("graphml_max_displacement" in v for v in lig.values()),
        )
        combined.update(summary)
        record["structure_counts"] = summary
        networks = defaultdict(list)
        for row in byseries[label]:
            networks[row["source"] if row["method"] == "published" else row["method"]].append(row)
        record["network_coverage"] = {name: graph_profile(lig, rr) for name, rr in networks.items()}
    return dict(combined)


def md_summary(runs):
    out = {}
    for phase in ["all", "relaxed", "raw", "rotamer", "sweep"]:
        arm = [
            r
            for r in runs
            if phase == "all" or r["start"] == phase or (phase == "sweep" and r["start"].startswith("chi"))
        ]
        passed = [r for r in arm if r["mdrun_exit"] == 0]
        out[phase] = dict(
            n=len(arm),
            exit_counts=dict(Counter(str(r["mdrun_exit"]) for r in arm)),
            completed=len(passed),
            continued_with_lincs=sum(bool(r["lincs_warnings"]) for r in passed),
            lincs_failing=sum(bool(r["lincs_warnings"]) and r["mdrun_exit"] != 0 for r in arm),
            frames=sum(r["geometry"]["frames"] for r in passed),
            changed_chirality_runs=sum(bool(r["geometry"]["flips"]) for r in passed),
            max_constrained_fraction=max(
                (r["geometry"]["peak"]["constrained"]["relative"] for r in passed), default=None
            ),
            max_heavy_fraction=max(
                (r["geometry"]["peak"]["heavy"]["relative"] for r in passed), default=None
            ),
        )
    for m, name in [(1, "ordinary"), (3, "grompp_hmr"), ("pre", "prepartitioned")]:
        arm = [r for r in runs if r["start"] == "relaxed" and r["mass_factor"] == m and r["mdrun_exit"] == 0]
        temps = [v["Temperature"]["initial"] for v in arm]
        late = [v["Temperature"]["last_quarter_mean"] for v in arm]
        out[name] = dict(
            n=len(arm),
            start_K=[min(temps), max(temps)],
            last_quarter_mean_K=[min(late), max(late)],
            above_450K=sum(x > 450 for x in temps),
            lincs_warnings=sum(v["lincs_warnings"] for v in arm),
        )
    return out


def md_table(runs):
    for r in runs:
        q = {
            key: r[key]
            for key in [
                "system",
                "start",
                "dt_fs",
                "mass_factor",
                "seed",
                "nsteps",
                "grompp_exit",
                "grompp_warnings",
                "mdrun_exit",
                "lincs_warnings",
                "lincs_log",
                "max_rotation_deg",
                "start_sha256",
                "topology_sha256",
                "mdp_sha256",
                "tpr_sha256",
            ]
        }
        for k in ["Temperature", "Kinetic En.", "Potential", "Total Energy"]:
            for f in ["initial", "max", "final", "last_quarter_mean"]:
                q[k.lower().replace(" ", "_").replace(".", "") + "_" + f] = r.get(k, {}).get(f)
        geo = r.get("geometry", {})
        for k in ["centers", "frames", "h_gt1pct_steps", "final_flips"]:
            q[k] = geo.get(k)
        for name in ["heavy", "constrained"]:
            p = geo.get("peak", {}).get(name, {})
            for k in ["length_A", "reference_A", "relative", "step"]:
                q[name + "_" + k] = p.get(k)
            q[name + "_bond"] = "-".join(p.get("atoms", []))
        yield q


def collect_md():
    import importlib.metadata as im

    gmx = subprocess.run([GMX, "--version"], capture_output=True, text=True, check=True)
    assert re.search(r"Precision:\s+double", gmx.stdout)
    work = Path("work/md")
    runs = []
    systems = {}
    for code in ["1UBQ", "3HTB"]:
        base = work / code
        obj = {k: read(base / (k + ".json")) for k in ("build", "em", "emlong", "rotamer", "sweep")}
        if code == "3HTB":
            obj["jz4_control"] = check_jz4()
        obj.update(
            prepartitioned_sha256=digest(base / "prepartitioned.top"),
            kinetic={str(seed): read(base / f"kinetic_{seed}.json") for seed in (1010, 2020, 3030)},
        )
        systems[code] = obj
    for code, start, dt, factor, seed in trials() + sweep_trials() + confirmation_trials():
        base = work / code
        folder = base / f"{start}_{dt}fs_m{factor}_{seed}"
        run = read(folder / "result.json")
        assert run["mdp_sha256"] == digest(folder / "md.mdp") and run["tpr_sha256"] == digest(
            folder / "md.tpr"
        )
        h = digest(base / ("prepartitioned.top" if factor == "pre" else "wet.top"))
        assert run.get("topology_sha256", h) == h
        run["topology_sha256"] = h
        run["log_sha256"] = {
            f: digest(folder / f) for f in ["md_prep.log", "md_exec.log", "md.log"] if (folder / f).exists()
        }
        txt = (folder / "md_exec.log").read_text(errors="replace")
        run["diagnostic_high_potential"] = "extremely high" in txt and "potential energy" in txt
        run["velocity_setup"] = [
            s.strip()
            for s in (folder / "md_prep.log").read_text().splitlines()
            if "Maxwell distribution" in s or "smallest mass in the system" in s
        ]
        if run["mdrun_exit"] == 0:
            trace = read(folder / "trace.json")
            assert sha(encode(trace)) == run["geometry"]["trace_sha256"]
            # Preserve full series for warning and HMR comparisons, and peak witnesses for every completed run.
            all_values = (folder / "observables.xvg").read_text().splitlines()
            labels = [s.split('"')[1] for s in all_values if s.startswith("@") and ' legend "' in s]
            assert labels == ["Potential", "Kinetic En.", "Total Energy", "Temperature"]
            table = [
                list(map(float, l.split())) for l in all_values if l.strip() and not l.startswith(("@", "#"))
            ]
            assert len(trace) == len(table) == run["nsteps"] + 1
            run["peak_records"] = [
                trace[run["geometry"]["peak"][k]["step"]] for k in ["constrained", "heavy"]
            ]
            if run["lincs_warnings"] or start == "relaxed":
                run["energies"] = table
            if run["lincs_warnings"]:
                run["trace"] = trace
                run["rotation_rows"] = [
                    list(map(float, line.split()))
                    for line in txt.splitlines()
                    if re.match(r"^\s+\d+\s+\d+\s+\d+\.\d+\s+[0-9.]+\s+[0-9.]+\s+[0-9.]+\s*$", line)
                ]
        runs.append(run)
    md = dict(
        systems=systems,
        runs=runs,
        summary=md_summary(runs),
        python=sys.version.split()[0],
        gromacs=re.search(r"GROMACS version:\s+(\S+)", gmx.stdout)[1],
        precision="double",
        binary_sha256=digest(shutil.which(GMX)),
        grompp_source=dict(
            url="https://ftp.gromacs.org/gromacs/gromacs-2026.4.tar.gz",
            archive_sha256="58eda60979b124fcf9dff8b1b63cedfbc72fdb36d99e921dc1bdc310571098b6",
            member="src/gromacs/gmxpreprocess/grompp.cpp",
            sha256="58d7324a9103b8c50d15a8f89c90c23a411309a1e75c8cbb23ef8478766ce8af",
            lines=dict(
                new_status=609, maxwell_speed=828, call_to_new_status=2348, repartitionAtomMasses=2560
            ),
        ),
        libraries={k: im.version(k) for k in ("rdkit", "numpy", "scipy", "parmed", "networkx")},
        energy_columns=["time_ps", "potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol", "temperature_K"],
        trace_columns=[
            "step",
            "largest_relative_constraint_error",
            "largest_relative_heavy_bond_excursion",
            "center_sign_changes",
        ],
        rotation_columns=[
            "atom1_one_based",
            "atom2_one_based",
            "rotation_deg",
            "prior_nm",
            "current_nm",
            "constraint_nm",
        ],
    )
    return md


def add_hybrid_metrics(hybrids, controls):
    summary = {}
    for r in hybrids:
        matches = controls[r["series"] + "/" + r["ligand_a"]]
        centers = matches["centers"]
        assert r["old_input"]["smiles"] == matches["input_smiles"]
        for obj in [
            r["old_input"],
            r["before"]["old_projection"],
            r["after"]["old_projection"],
            *[rep["final"] for rep in r["short_md"]],
        ]:
            obj["volumes_A3"] = volumes(centers, obj["xyz_A"])
        r["persistent_all_frames"] = r["after"]["old_identity_changed"] and all(
            v["changed_frames"] == len(v["frames"]) for v in r["short_md"]
        )
        r["all_final_volume_flips"] = [
            c["center"]
            for j, c in enumerate(centers)
            if all(v["final"]["volumes_A3"][j] * r["old_input"]["volumes_A3"][j] < 0 for v in r["short_md"])
        ]
    for method in ["published", *MODES]:
        selected = [r for r in hybrids if r["method"] == method]
        summary[method] = dict(
            n=len(selected),
            changed_after_min=sum(r["after"]["old_identity_changed"] for r in selected),
            changed_all_frames=sum(r["persistent_all_frames"] for r in selected),
            any_changed_frame=sum(any(z["changed_frames"] for z in r["short_md"]) for r in selected),
            any_change_without_coordinate_warning=sum(
                r["coordinate_warnings"] == 0 and any(z["changed_frames"] for z in r["short_md"])
                for r in selected
            ),
        )
    return summary


def order_metrics(q):
    a, b = q["jacs_set"], q["reordered"]
    result = {}
    for phase in ["initial", "minimized"]:
        left = a[phase]
        right = b[phase]
        ca = left["light_CA_A"]
        dist = {k: math.dist(v, right["light_CA_A"][k]) for k, v in ca.items()}
        result[phase] = dict(
            total_delta_kJ_mol=left["total_kJ_mol"] - right["total_kJ_mol"],
            group_deltas_kJ_mol={k: v - right["groups"][k] for k, v in left["groups"].items()},
            same_label_CA_distance_A=dist,
            light_CA_rms_A=math.sqrt(sum(x * x for x in dist.values()) / len(dist)),
        )
    result["long_bond_penalty_kJ_mol"] = sum(v["penalty_kJ_mol"] for v in a["long_bonds"])
    return result


def peptide_report():
    data = {
        k: read("work/peptide/energy_" + k + ".json")
        for k in ["jacs_set", "reordered", "charge_annihilation_set"]
    }
    data.update(
        order=read("work/peptide/order.json"),
        contrast=order_metrics(data),
        reference="2ZFF",
        minimizer=dict(tolerance=10.0, iteration_limit=250),
        nonbonded="NoCutoff",
        platform="OpenMM Reference",
    )
    return data


def verify_peptide(report):
    data = report["peptide_control"]
    arc = report["series"]
    assert data["order"]["max_abs_coordinate_delta_nm"] == 0
    assert data["order"]["old_order"] == data["order"]["crystal_order"][::-1]
    assert data["order"]["reference_sha256"] == arc["plb/thrombin"]["structure"]["crystal_sha256"]
    assert order_metrics(data) == data["contrast"]
    for q in arc.values():
        t = q["loaded_receptor"]
        assert t["pdb_sha256"] == q["receptor_sha256"]
        assert t["bonds_agree"] and t["max_xyz_diff_nm"] < 1e-6
    for arm in ["jacs_set", "reordered", "charge_annihilation_set"]:
        r = data[arm]
        if arm != "reordered":
            src = arc["ib/" + arm + "/thrombin"]["loaded_receptor"]
            assert src["positions_sha256"] == r["positions_sha256"]
        for bond in r["long_bonds"]:
            val = 0.5 * bond["k_kJ_mol_nm2"] * (bond["length_A"] / 10 - bond["r0_nm"]) ** 2
            assert math.isclose(val, bond["penalty_kJ_mol"], rel_tol=1e-12)
        for k in ["initial", "minimized"]:
            if k in r:
                assert math.isclose(r[k]["total_kJ_mol"], sum(r[k]["groups"].values()), abs_tol=1e-6)
    assert len(data["jacs_set"]["long_bonds"]) == 5 and not data["reordered"]["long_bonds"]


def assemble(dest):
    for name, (_, h) in SOURCES.items():
        assert digest(Path("raw") / name) == h
    rows = []
    archive = {}
    stereo = []
    for label, _ in series():
        stem = label.replace("/", "_") + ".json"
        q = read("work/mapping/" + stem)
        st = read("work/structures/" + stem)
        checks = read("work/validation/" + stem)
        assert q["info"]["series"] == label
        published = q["rows"]
        extra = [d["row"] for d in st["stereo_pairs"]]
        for r, v in zip(published + extra, checks["tests"], strict=True):
            assert r["mapping_sha256"] == v["mapping_sha256"]
            r.update(v)
        q["info"].update(
            structure=st,
            protocol_details=checks["details"],
            method_files_sha256=checks["sources"],
            first_csv_record0=len(rows),
            n_csv_records=len(published),
        )
        rows.extend(published)
        stereo.extend(extra)
        q["info"]["loaded_receptor"] = read("work/peptide/" + stem)
        archive[label] = q["info"]
    md = collect_md()
    table(dest / MDTABLE, list(md_table(md["runs"])))
    keys = [
        "series",
        "source",
        "method",
        "status",
        "ligand_a",
        "ligand_b",
        "protocol_mapping",
        "charge_delta",
        "exp_type",
        "dg_B_minus_A",
        "logM_B_minus_A",
        "n_pairs",
        "heavy",
        "max_A",
        "rms_A",
        "inversions",
        "lost_bonds",
        "gained_bonds",
        "broken_ring_bonds",
        "position_warnings",
        "max_old_bond_change_fraction",
        "old_tetra_sign_changes",
    ]
    keys += sorted(set(rows[0]) - set(keys) - {"mapping_sha256", "map0"}) + ["mapping_sha256", "map0"]
    table(dest / TABLE, [{k: v[k] for k in keys} for v in rows])
    versions = read("work/openfe_versions.json")
    versions["packages"] = sorted(set(versions["packages"]))
    hybrids = read("work/hybrids.json")
    controls = read("work/isolated.json")
    data = dict(
        schema="w10-network-md-v1",
        sources=SOURCES,
        environment=versions,
        series=archive,
        mapping_settings={
            "lomap_2d": [False, 0.0, False],
            "lomap_2d_trim": [False, 1.0, False],
            "lomap_3d": [True, 1.0, False],
            "fields": ["threed", "max3d", "shift"],
            "kartograf": "defaults",
        },
        units=dict(
            length="angstrom",
            energy="kJ/mol unless explicitly kcal/mol",
            force="kJ/mol/nm",
            dg="kcal/mol",
            tetra="signed determinant in angstrom^3",
        ),
        mapping_summary={
            m: map_summary([r for r in rows if r["method"] == m]) for m in ["published", *MODES]
        },
        stereo_pair_summary=map_summary(stereo),
        structure_totals=inventory(archive, rows),
        hybrid_selection="All directed pairs with a projected old tetrahedral volume sign change or relative bond change >6 in the unadjusted coordinate screen",
        hybrid_summary=add_hybrid_metrics(hybrids, controls),
        hybrids=hybrids,
        isolated_controls=controls,
        md=md,
        peptide_control=peptide_report(),
        csv_sha256={f: digest(dest / f) for f in (TABLE, MDTABLE)},
    )
    dump(dest / REPORT, data)


def unpack(row):
    fields = {
        "series",
        "source",
        "method",
        "ligand_a",
        "ligand_b",
        "status",
        "protocol_mapping",
        "mapping_sha256",
        "map0",
        "exp_type",
    }
    floats = {"dg_B_minus_A", "logM_B_minus_A", "max_A", "rms_A", "max_old_bond_change_fraction"}
    return {
        k: (
            (s or None)
            if k == "exp_type"
            else s
            if k in fields
            else None
            if s == ""
            else float(s)
            if k in floats
            else int(s)
        )
        for k, s in row.items()
    }


def check_edge(r, record):
    left, right = (record["ligands"][r[k]] for k in ("ligand_a", "ligand_b"))
    m = [list(map(int, p.split(">"))) for p in r["map0"].split()]
    assert len(m) == r["n_pairs"] == len({a for a, b in m}) == len({b for a, b in m})
    assert sha(encode(sorted(m))) == r["mapping_sha256"]
    assert all(0 <= i < left["n"] and 0 <= j < right["n"] for i, j in m)
    assert right["net"] - left["net"] == r["charge_delta"]
    p, q = potency(left["measurement"]), potency(right["measurement"])
    if p is not None and q is not None:
        k = "dg_B_minus_A" if r["exp_type"] == "dg" else "logM_B_minus_A"
        assert math.isclose(q - p, r[k], abs_tol=1e-10)
    assert (r["protocol_mapping"] == "no_mapping") == (not bool(m))


def check_md(md):
    runs = md["runs"]
    assert md_summary(runs) == md["summary"] and md["gromacs"] == "2026.4"
    assert len(runs) == 180
    ref = trials() + sweep_trials() + confirmation_trials()
    index = {}
    for task, r in zip(ref, runs, strict=True):
        assert task == tuple(r[k] for k in ["system", "start", "dt_fs", "mass_factor", "seed"])
        index[task] = r
        sysm = md["systems"][r["system"]]
        src = r["start"]
        expected = {
            "relaxed": sysm["emlong"]["gro_sha256"],
            "rotamer": sysm["rotamer"]["gro_sha256"],
            "raw": sysm["build"]["sha256"]["wet.gro"],
        }
        h = sysm["sweep"][src]["input_sha256"] if src.startswith("chi") else expected[src]
        assert r["start_sha256"] == h
        top = (
            sysm["prepartitioned_sha256"] if r["mass_factor"] == "pre" else sysm["build"]["sha256"]["wet.top"]
        )
        assert top == r["topology_sha256"] and r["grompp_exit"] == 0
        if r["system"] == "3HTB":
            assert len(r["site_A"]) == 9 and sum(x <= 4.5 for x in r["site_A"].values()) >= 2
        if r["mdrun_exit"] != 0:
            assert "Temperature" not in r
            continue
        assert r["energy_exit"] == 0
        geom = r["geometry"]
        assert geom["last_step"] == r["nsteps"] and geom["frames"] == r["nsteps"] + 1
        for j, k in enumerate(["constrained", "heavy"]):
            z = geom["peak"][k]
            assert math.isclose(z["relative"], abs(z["length_A"] / z["reference_A"] - 1), abs_tol=1e-12)
            same = r["peak_records"][j]
            assert same[0] == z["step"] and same[j + 1] == z["relative"]
        if "energies" in r:
            assert len(r["energies"]) == geom["frames"]
            for j, label in enumerate(["Potential", "Kinetic En.", "Total Energy", "Temperature"], 1):
                v = [t[j] for t in r["energies"]]
                stats = r[label]
                assert (v[0], v[-1], max(v), min(v)) == (
                    stats["initial"],
                    stats["final"],
                    stats["max"],
                    stats["min"],
                )
                assert math.isclose(
                    statistics.mean(v[-(r["nsteps"] // 4) :]), stats["last_quarter_mean"], abs_tol=1e-8
                )
        if r["lincs_warnings"]:
            assert sha(encode(r["trace"])) == geom["trace_sha256"]
            assert r["max_rotation_deg"] == max(item[2] for item in r["rotation_rows"])
            assert all(
                max(q[i] for q in r["trace"][1:]) == geom["peak"][k]["relative"]
                for i, k in [(1, "constrained"), (2, "heavy")]
            )
    for code, v in md["systems"].items():
        assert v["emlong"]["converged"] and v["emlong"]["max_force"] < 500
        for seed, z in v["kinetic"].items():
            normal = z["normal"]
            for dt, prefix in [(2, "dt2_"), (4, "")]:
                hot = z[prefix + "in_grompp"]
                pre = z[prefix + "prepartitioned"]
                assert hot["tpr_mass_sha256"] == pre["tpr_mass_sha256"] != normal["tpr_mass_sha256"]
                assert (
                    hot["tpr_velocity_sha256"] == normal["tpr_velocity_sha256"] != pre["tpr_velocity_sha256"]
                )
                assert hot["max_abs_dv_nm_ps"] == 0.0 and hot["h_mass"] == 3 * normal["h_mass"]
                for factor, r in [(3, hot), ("pre", pre)]:
                    trial = index[(code, "relaxed", dt, factor, int(seed))]
                    assert trial["Temperature"]["initial"] == r["initial_temperature"]
                    assert trial["mdrun_exit"] == trial["lincs_warnings"] == 0
                assert hot["initial_temperature"] > 600 and 295 < pre["initial_temperature"] < 305


def verify(dest):
    report = read(dest / REPORT)
    assert report["sources"] == json.loads(encode(SOURCES))
    for name in [TABLE, MDTABLE]:
        assert digest(dest / name) == report["csv_sha256"][name]
    with (dest / TABLE).open() as f:
        rows = [unpack(r) for r in csv.DictReader(f)]
    with (dest / MDTABLE).open() as f:
        for row, expected in zip(csv.DictReader(f), md_table(report["md"]["runs"]), strict=True):
            assert row == {k: "" if v is None else str(v) for k, v in expected.items()}
    archive = report["series"]
    assert len(archive) == 40 and len(rows) == 11386
    for method in ("published", *MODES):
        select = [r for r in rows if r["method"] == method]
        assert map_summary(select) == report["mapping_summary"][method], method
        assert len(select) == (4382 if method == "published" else 1751)
    extra = []
    for name, q in archive.items():
        start = q["first_csv_record0"]
        local = rows[start : start + q["n_csv_records"]]
        assert len(local) == q["n_edges"] + 4 * q["n_directed"]
        pairs = {(v["ligand_a"], v["ligand_b"]) for v in local if v["method"] == "published"}
        assert len(pairs) == q["n_directed"]
        assert q["n_sdf"] == len(q["ligands"])
        for m in MODES:
            assert {(r["ligand_a"], r["ligand_b"]) for r in local if r["method"] == m} == pairs
        for r in local:
            assert r["series"] == name
            check_edge(r, q)
        for obj in q["structure"]["stereo_pairs"]:
            check_edge(obj["row"], q)
            extra.append(obj["row"])
    assert map_summary(extra) == report["stereo_pair_summary"]
    prior = sha(encode(archive))
    assert inventory(archive, rows) == report["structure_totals"]
    assert sha(encode(archive)) == prior and report["structure_totals"]["ligand_records"] == 841
    ctrls = report["isolated_controls"]
    hy = report["hybrids"]
    before = sha(encode(hy))
    assert add_hybrid_metrics(hy, ctrls) == report["hybrid_summary"] and before == sha(encode(hy))
    for obj in hy:
        r = rows[archive[obj["series"]]["first_csv_record0"] + obj["index0"]]
        assert r["mapping_sha256"] == obj["mapping_sha256"] and r["protocol_mapping"] == "accepted"
        assert [h["seed"] for h in obj["short_md"]] == [1010, 2020, 3030]
        for phase in ["before", "after"]:
            assert obj[phase]["old_identity_changed"] == (
                obj[phase]["old_projection"]["smiles"] != obj["old_input"]["smiles"]
            )
        for h in obj["short_md"]:
            assert h["changed_frames"] == sum(s["changed"] for s in h["frames"])
            assert h["frames"][-1]["old_stereo"] == h["final"]["stereo"]
            assert h["frames"][-1]["changed"] == (h["final"]["smiles"] != obj["old_input"]["smiles"])
        for q in [
            obj["old_input"],
            obj["before"]["old_projection"],
            obj["after"]["old_projection"],
            *[s["final"] for s in obj["short_md"]],
        ]:
            assert sha(b"".join(struct.pack("<3d", *row) for row in q["xyz_A"])) == q["xyz_sha256"]
    check_md(report["md"])
    verify_peptide(report)
    print(
        f"PASS W10-B | 40 series | 4,382 published and 7,004 fresh mapping rows | {len(hy)} hybrids | 180 MD trials"
    )


def witness():
    # Full 1UBQ preparation with the velocity controls for one matched seed.
    prepare({"1UBQ.pdb"})
    os.environ["OMP_NUM_THREADS"] = "2"
    code = "1UBQ"
    solvate(code)
    long_minimize(code)
    for dt, factor in [(4, 1), (4, 3), (2, 3)]:
        dynamics((code, "relaxed", dt, factor, 1010))
    prepartition(code)
    for dt in [2, 4]:
        dynamics((code, "relaxed", dt, "pre", 1010))
    observations = kinetic(code, 1010)
    print("Initial temperatures (K)", {k: r["initial_temperature"] for k, r in observations.items()})


STAGES = ["sources", "mappings", "validate", "hybrids", "peptide", "md", "assemble"]
SELF = Path(__file__).resolve()


def execute(stage, jobs):
    if stage in ("mappings", "validate", "hybrids", "peptide") and os.environ.get("OPENFE_PYTHON"):
        exe = os.environ["OPENFE_PYTHON"]
        if Path(exe).resolve() != Path(sys.executable).resolve():
            subprocess.run([exe, str(SELF), "--stage", stage, "--work", ".", "--jobs", str(jobs)], check=True)
            return
    if stage == "sources":
        prepare()
    elif stage == "mappings":
        run_maps(jobs)
        audit_structures()
    elif stage == "validate":
        check_versions()
        validate_all(jobs)
    elif stage == "hybrids":
        hybrid_replay()
        isolated_controls()
    elif stage == "peptide":
        peptide_audit(jobs)
    elif stage == "md":
        run_trials(jobs)
        sweep_run(jobs)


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
