#!/usr/bin/env python3
"""W13. Prospective total-energy resolution and cross-tool conservation.

Credits: public model and software authors, PubChem, Drugs@FDA, RCSB PDB,
Atlas W2/W3/W6 controls and W11 replay. See accompanying README for
independent environment stages. Run verify for an offline standard-library check.
No downloads or physical accelerator selection in this file.
"""

from __future__ import annotations

import argparse
import base64
import csv
import datetime as dt
import gzip
import hashlib
import io
import itertools
import json
import math
import os
import platform
import re
import statistics
import subprocess
import time
import zipfile
from collections import Counter, defaultdict
from importlib import import_module, metadata
from pathlib import Path

IN, PUBLIC, OUT, WORK = map(Path, ("input", "public", "data", "raw"))
PRE = OUT / "w13_preregistered_ncrit.json"
SOURCES = OUT / "w13_cohort_provenance.json"
PANEL = OUT / "w13_unseen_25_ligands.csv"
DIAGRAM = OUT / "w13_ncrit_phase_diagram.csv"
SUMMARY = OUT / "w13_prospective_ncrit.json"
MATRIX = OUT / "w13_cross_seam_matrix.csv"
AUDIT = OUT / "w13_cross_seam_audit.json"
ORACLE = OUT / "w13_regime3_oracle_audit.json"
TABLE = OUT / "w13_regime3_oracle_table.csv"
PROBES = OUT / "w13_probe_overhead_scaling.csv"
KCAL = 23.06054783061903
BITS = dict(FP32=23, BF16=7, FP64=52)
EPS = (0.1, 1.0)
WEIGHTS = {
    "mp": "2ddb079cee0e131eaaf6912ba581b394551ead283e95c99cfe78c605d10b5736",
    "off": "165cce4cfec5a34b9c64d4ebf95de15d71106bb584b7291c8470f0749977c46f",
    "omol": "9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469",
    "aim": "f0f7c054539ad3261bd36f9b11c56d12f87cb723e25bea7521755bbd3ec24e28",
}
MODELS = {
    "mp": "MACE-MP-0 small",
    "off": "MACE-OFF23 small",
    "omol": "MACE-OMOL-0 extra-large",
    "aim": "AIMNet2 wb97m-d3 0",
}
A_NAMES = "Rivaroxaban Lorlatinib Finasteride Lopinavir Venetoclax Paclitaxel".split()
# Indices here are zero-based in the deposited parent SMILES, before canonicalization.
B_EDIT = {
    "Apixaban": {},
    "Nirmatrelvir": {},
    "Colchicine": {},
    "Olaparib": {},
    "Canagliflozin": {},
    "Ezetimibe": {},
    "Linezolid": {},
    "Fosinopril": {32: -1},
    "Dexlansoprazole": {},
    "Clarithromycin": {40: 1},
    "Fidaxomicin": {},
    "Isotretinoin": {19: -1},
    "Montelukast": {39: -1},
    "Escitalopram": {1: 1},
    "Paroxetine": {2: 1},
    "Saxagliptin": {22: 1},
    "Indomethacin": {24: -1},
    "Pemetrexed": {27: -1, 30: -1},
    "Cefadroxil": {19: 1, 24: -1},
    "Fexofenadine": {13: 1, 36: -1},
    "Cetirizine": {2: 1, 12: -1},
    "Afatinib": {1: 1},
    "Ibrutinib": {},
    "Brinzolamide": {2: 1},
    "Acetazolamide": {12: -1},
}
PDB = {
    "Afatinib": ("4G5J", "0WN", "covale"),
    "Ibrutinib": ("5P9J", "8E8", "covale"),
    "Brinzolamide": ("1A42", "BZU", "metalc"),
    "Acetazolamide": ("3HS4", "AZM", "metalc"),
}
FIELDS = "HeavyGraph BondOrder ChargeSpin StereoCIP AtomResidueIndex CrossEntityEdge".split()
TRANSITIONS = [
    "Canonical SMILES to RDKit",
    "Randomized SMILES to Chemprop 2.3.1",
    "RDKit to SDF V2000 to RDKit",
    "RDKit to SDF V3000 to RDKit",
    "Meeko PDBQT to Meeko template SDF",
    "Meeko PDBQT to raw RDKit",
    "Meeko PDBQT to Open Babel SDF to RDKit",
    "PDB CONECT to RDKit and ProLIF",
    "PDB no CONECT to RDKit and ProLIF",
    "Complex to Gemmi mmCIF",
    "RDKit to ASE default",
    "Sage 2.3.0 via Interchange to OpenMM and GROMACS",
]


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="microseconds")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def hbytes(data):
    return hashlib.sha256(data).hexdigest()


def load(p):
    p = Path(p)
    with gzip.open(p, "rt") if p.suffix == ".gz" else p.open() as f:
        return json.load(f)


def dump(p, x, *, exclusive=False):
    with Path(p).open("x" if exclusive else "w") as f:
        json.dump(x, f, indent=2, allow_nan=False, ensure_ascii=False)
        f.write("\n")


def rows(p):
    with Path(p).open(newline="") as f:
        return list(csv.DictReader(f))


def table(p, data):
    with Path(p).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def versions(*names):
    return {"python": platform.python_version(), **{n: metadata.version(n) for n in names}}


def check_weights(key, path):
    if sha(path) != WEIGHTS[key]:
        raise ValueError("Unexpected checkpoint for " + key)


def e0(key, path):
    """No model invocation. Read only the deposited constants on CPU."""
    import torch

    check_weights(key, path)
    model = torch.load(path, map_location="cpu", weights_only=False)
    if key == "aim":
        shifts = model["state_dict"]["outputs.atomic_shift.shifts.weight"].reshape(-1)
        zs = model["implemented_species"]
        vals = shifts[zs]
        package = "aimnet"
    else:
        zs = model.atomic_numbers.tolist()
        vals = model.atomic_energies_fn.atomic_energies.detach().reshape(-1)
        package = "mace-torch"
    assert not vals.is_cuda and len(zs) == len(vals)
    dump(
        WORK / (key + "_e0.json"),
        dict(
            name=MODELS[key],
            checkpoint=path.name,
            sha256=WEIGHTS[key],
            dtype=str(vals.dtype),
            versions=versions(package, "torch"),
            atomic_eV=dict(zip(map(str, zs), vals.tolist())),
            cpu_read_utc=utc(),
        ),
    )


def normalized(s):
    return re.sub("[^a-z0-9]", "", s.lower())


def exclusions():
    """Use each panel member, including supplemental records, before fixture construction."""
    from rdkit import Chem

    paths = sorted(IN.glob("w[236]*.json")) + [IN / "w2_panel.csv"]
    names, keys, cids, ns = set(), set(), set(), set()
    w2 = rows(paths[-1])
    assert len(w2) == 51 and sum(r["cohort"] == "FDA" for r in w2) == 50

    def add_mol(s, count=False):
        m = Chem.MolFromSmiles(s)
        assert m is not None, s
        keys.add(Chem.MolToInchiKey(m))
        if count:
            ns.add(Chem.AddHs(m).GetNumAtoms())

    for r in w2:
        names.add(r["name"])
        cids.add(int(r["cid"]))
        keys.add(r["inchi_key"])
        add_mol(r["smiles"], True)

    def visit(x):
        if isinstance(x, list):
            for v in x:
                if isinstance(v, (dict, list)):
                    visit(v)
        if not isinstance(x, dict):
            return
        for k, v in x.items():
            if k in ("n_atoms", "N_solute", "n_atoms_total", "natoms", "natom") and type(v) == int:
                ns.add(v)
            if k in ("parent_CID", "cid") and str(v).isdigit():
                cids.add(int(v))
            if k == "name" and isinstance(v, str):
                names.add(v)
            if isinstance(v, str) and re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", v):
                keys.add(v)
            if isinstance(v, (dict, list)):
                visit(v)

    pilots = {}
    for path in paths[:-1]:
        obj = load(path)
        visit(obj)
        if "3htb_inputs" in path.name:
            ligs = obj["manifest"]["ligands"]
            assert len(ligs) == 256
            for r in ligs:
                keys.add(r["inchi_key"])
                sm = re.search(r"REMARK SMILES (\S+)", obj["files"][r["file"]])[1]
                add_mol(sm, True)
        if "mace_off23" in path.name:
            pilots["W3"] = sorted({r["name"] for r in obj["sweep"]})
            for r in obj["CPU"]["structures"].values():
                add_mol(r["smiles"])
        if "mace_omol" in path.name:
            pilots["W6_including_supplement"] = sorted({r["name"] for r in obj["sweep"]["rows"]})
            for r in obj["geometry"]["drugs"] + obj["geometry"]["excluded"]:
                add_mol(r["smiles"])
        if "fairchem" in path.name:
            for r in obj["uma"]["drugs"]:
                add_mol(r["smiles"])
        if "gpu4pyscf" in path.name:
            for r in obj["fixtures"]["pairs"]:
                for k in ("A", "B"):
                    add_mol(r[k]["smiles"])
    assert len(pilots["W3"]) == 10 and len(pilots["W6_including_supplement"]) == 11
    return dict(
        files={p.name: sha(p) for p in paths},
        pilots=pilots,
        W2_including_control=len(w2),
        W2_screen=256,
        names=sorted({normalized(n) for n in names if n}),
        cids=sorted(cids),
        inchi_keys=sorted(k for k in keys if k),
        excluded_N=sorted(ns),
    )


def fda():
    z = zipfile.ZipFile(PUBLIC / "fda.zip")

    def read(name):
        return csv.DictReader(
            io.StringIO(z.read(name + ".txt").decode("latin1")), delimiter="\t", quoting=csv.QUOTE_NONE
        )

    app = {r["ApplNo"]: r["ApplType"] for r in read("Applications")}
    status = {(r["ApplNo"], r["ProductNo"]): r["MarketingStatusID"] for r in read("MarketingStatus")}
    prod = list(read("Products"))

    def select(n):
        good = []
        for r in prod:
            a, b = r["ApplNo"], r["ProductNo"]
            ing = r["ActiveIngredient"]
            if not re.search(r"\b" + n.upper() + r"\b", ing.upper()):
                continue
            if app.get(a) != "NDA" or status.get((a, b)) not in ("1", "2", "3"):
                continue
            good.append((status[a, b] == "3", ";" in ing, a, b, ing))
        _, _, a, b, ing = min(good)
        return dict(application="NDA" + a, product=b, ingredient=ing, status=status[a, b])

    return select


def stereo_counts(m):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler

    c = Chem.Mol(m)
    Chem.AssignStereochemistry(c, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(c)
    ret = Counter()
    for a in c.GetAtoms():
        if a.HasProp("_CIPCode"):
            ret[a.GetSymbol() + "_" + a.GetProp("_CIPCode")] += 1
    for b in c.GetBonds():
        if b.HasProp("_CIPCode"):
            ret[b.GetProp("_CIPCode")] += 1
    return dict(sorted(ret.items()))


def cohort():
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    ex = exclusions()
    pick = fda()
    newkeys = set()
    records = []
    assert len(B_EDIT) == 25 and len(A_NAMES) == 6
    for name in A_NAMES + list(B_EDIT):
        p = PUBLIC / (name + ".json")
        prop = load(p)["PropertyTable"]["Properties"][0]
        m = Chem.MolFromSmiles(prop["SMILES"])
        key = Chem.MolToInchiKey(m)
        assert key == prop["InChIKey"] and Chem.GetFormalCharge(m) == prop["Charge"] == 0
        assert rdMolDescriptors.CalcMolFormula(m) == prop["MolecularFormula"]
        assert normalized(name) not in ex["names"] and normalized(prop["Title"]) not in ex["names"], name
        assert prop["CID"] not in ex["cids"] and key not in ex["inchi_keys"]
        assert key[:14] not in newkeys | {k[:14] for k in ex["inchi_keys"]}, name
        newkeys.add(key[:14])
        parent = Chem.Mol(m)
        edits = B_EDIT.get(name, {})
        for idx, delta in edits.items():
            a = m.GetAtomWithIdx(idx)
            assert a.GetSymbol() in ("N", "O") and a.GetFormalCharge() == 0
            a.SetNumExplicitHs(a.GetTotalNumHs() + delta)
            a.SetFormalCharge(delta)
            a.SetNoImplicit(True)
        Chem.SanitizeMol(m)
        # Select one defined carbon configuration for parents sold as racemates.
        specified = []
        for i, s in Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False):
            a = m.GetAtomWithIdx(i)
            if s == "?" and a.GetSymbol() == "C" and (name, i) in {("Fexofenadine", 9), ("Cetirizine", 13)}:
                a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                specified.append(i)

        def edges(mol):
            return sorted(
                (min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                for b in mol.GetBonds()
            )

        assert edges(parent) == edges(m)
        sm = Chem.MolToSmiles(m, True)
        m = Chem.MolFromSmiles(sm)
        mk = Chem.MolToInchiKey(m)
        assert mk not in ex["inchi_keys"] and mk[:14] not in {k[:14] for k in ex["inchi_keys"]}, name
        assert mk[:14] not in (newkeys - {key[:14]})
        newkeys.add(mk[:14])
        q = Chem.GetFormalCharge(m)
        mh = Chem.AddHs(m)
        ne = sum(a.GetAtomicNum() for a in mh.GetAtoms()) - q
        assert (
            ne % 2 == 0
            and q == sum(edits.values())
            and not any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        )
        ring = max(map(len, m.GetRingInfo().AtomRings()), default=0)
        cls = "cation" if q > 0 else "anion" if q < 0 else "zwitterion" if edits else "neutral"
        pdb, lig, edge = PDB.get(name, ("", "", ""))
        records.append(
            dict(
                name=name,
                cohort="A" if name in A_NAMES else "B",
                cid=prop["CID"],
                parent_inchi_key=key,
                parent_smiles=prop["SMILES"],
                smiles=sm,
                inchi_key=mk,
                formula=rdMolDescriptors.CalcMolFormula(m),
                charge=q,
                electrons=ne,
                multiplicity=1,
                n_atoms=mh.GetNumAtoms(),
                state=cls,
                stereo=json.dumps(stereo_counts(m), sort_keys=True),
                max_ring=ring,
                pdb=pdb,
                component=lig,
                edge=edge,
                selected_carbon_indices=json.dumps(specified),
                proton_edits=json.dumps(edits),
                **pick(name),
                pubchem_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                + name
                + "/property/Title,SMILES,InChIKey,MolecularFormula,Charge/JSON",
                pubchem_sha256=sha(p),
                pubchem_record=prop,
            )
        )
    a, b = records[:6], records[6:]
    table(PANEL, [{k: v for k, v in r.items() if k != "pubchem_record"} for r in b])
    dump(
        SOURCES,
        dict(
            exclusions=ex,
            fda_zip_sha256=sha(PUBLIC / "fda.zip"),
            fda_url="https://www.fda.gov/media/89850/download?attachment",
            versions=versions("rdkit"),
            pdb={n: dict(entry=v[0], sha256=sha(PUBLIC / (v[0] + ".cif"))) for n, v in PDB.items()},
            overlap={
                "names": 0,
                "CID": 0,
                "parent_InChIKey": 0,
                "microstate_InChIKey": 0,
                "connectivity_block": 0,
                "A_vs_B": 0,
            },
            state_scope="A neutral PubChem parents. B fixed pH 7.4 scenarios, not pKa estimates. Indices refer to parent SMILES.",
            A=a,
            B=b,
        ),
    )
    print("Prior N", ex["excluded_N"], "A", [(r["name"], r["n_atoms"]) for r in a])
    print("B", [(r["name"], r["state"], r["stereo"]) for r in b])


GEOM = OUT / "w13_geometries.json"


def embed(r, seed):
    """One deterministic conformer with coordinate stereo re-perceived against input."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    target = Chem.MolFromSmiles(r["smiles"])
    m = Chem.AddHs(target)
    assert m.GetNumAtoms() == r["n_atoms"]
    for i in range(8):
        param = AllChem.ETKDGv3()
        param.randomSeed = seed + i
        param.numThreads = 1
        param.useRandomCoords = bool(i % 2)
        param.maxIterations = 500
        if AllChem.EmbedMolecule(m, param) < 0:
            continue
        if not AllChem.MMFFHasAllMoleculeParams(m):
            ff = "UFF"
            status = AllChem.UFFOptimizeMolecule(m, maxIters=3000)
        else:
            ff = "MMFF94s"
            status = AllChem.MMFFOptimizeMolecule(m, mmffVariant=ff, maxIters=3000)
        if status != 0:
            continue
        test = Chem.Mol(m)
        Chem.RemoveStereochemistry(test)
        Chem.AssignStereochemistryFrom3D(test)
        if not Chem.RemoveHs(test).HasSubstructMatch(target, useChirality=True):
            continue
        xyz = m.GetConformer().GetPositions()
        xyz -= xyz.mean(axis=0)
        return dict(
            seed=seed + i,
            random_coords=param.useRandomCoords,
            ff=ff,
            status=status,
            Z=[a.GetAtomicNum() for a in m.GetAtoms()],
            solute_A=xyz.tolist(),
            formal_charges=[a.GetFormalCharge() for a in m.GetAtoms()],
        )
    raise ValueError("Embedding did not conserve specified stereo for " + r["name"])


def hydrate(g, seed, n=700):
    """Randomly oriented rigid waters on a nested oxygen lattice, no MD or scoring."""
    import numpy as np
    from scipy.spatial import cKDTree
    from scipy.spatial.transform import Rotation

    rng = np.random.default_rng(seed)
    drug = np.array(g["solute_A"])
    heavy = cKDTree(drug[np.array(g["Z"]) != 1])
    all_atoms = cKDTree(drug)
    lattice = np.array(list(itertools.product(range(-10, 11), repeat=3))) * 3.15 + rng.uniform(-1, 1, 3)
    d = heavy.query(lattice)[0]
    lattice = lattice[np.argsort(d)]
    theta = np.deg2rad(104.52)
    w = np.array(
        [[0.0, 0.0, 0.0], [0.9572, 0.0, 0.0], [0.9572 * np.cos(theta), 0.9572 * np.sin(theta), 0.0]]
    )
    shell = []
    for o in lattice:
        if heavy.query(o)[0] < 2.85 or all_atoms.query(o)[0] < 2.10:
            continue
        p = Rotation.random(random_state=rng).apply(w) + o
        if min(all_atoms.query(p[1:])[0]) < 1.60 or min(heavy.query(p[1:])[0]) < 1.95:
            continue
        if (
            shell
            and np.min(np.linalg.norm(np.asarray(shell)[:, 1:, None, :] - p[None, None, 1:, :], axis=3))
            < 1.32
        ):
            continue
        shell.append(p)
        if len(shell) == n:
            break
    assert len(shell) == n
    shell = np.asarray(shell)
    return dict(
        water_seed=seed,
        waters_A=shell.reshape(-1, 3).tolist(),
        min_solute_water_A=float(min(all_atoms.query(shell.reshape(-1, 3))[0])),
        min_OO_A=float(min(cKDTree(shell[:, 0]).query(shell[:, 0], k=2)[0][:, 1])),
    )


def fixtures():
    co = load(SOURCES)
    g = {}
    for i, r in enumerate(co["A"] + co["B"]):
        print("Embedding", r["name"], flush=True)
        g[r["name"]] = v = embed(r, 1300100 + 10 * i)
        if r["cohort"] == "A":
            v.update(hydrate(v, 1310100 + i))
        dump(WORK / (r["name"] + ".json"), v)
    for name, z, d in [
        ("Ar", [18], 0),
        ("He", [2], 0),
        ("H", [1], 0),
        ("H2", [1, 1], 0.7414),
        ("HF", [1, 9], 0.9168),
    ]:
        g[name] = dict(Z=z, solute_A=[[d * i, 0.0, 0.0] for i in range(len(z))], formal_charges=[0] * len(z))
    dump(GEOM, dict(versions=versions("rdkit", "numpy", "scipy"), structures=g))


def system(g, nw):
    import numpy as np

    z = np.array(g["Z"] + [8, 1, 1] * nw, dtype="<i4")
    x = np.array(g["solute_A"] + g.get("waters_A", [])[: 3 * nw], dtype="<f8")
    assert x.shape == (len(z), 3) and np.isfinite(x).all()
    return z, x, hbytes(z.tobytes() + x.tobytes())


def spacing(e, b):
    return math.ldexp(1.0, math.frexp(abs(e))[1] - 1 - b)


def label(flag):
    return "BREACH" if flag else "SAFE"


def projection(total, n, precision):
    b = BITS[precision]
    mean = abs(total) * KCAL / n
    u = spacing(total, b) * KCAL
    boundary = {str(e): math.ldexp(e, b) / mean for e in EPS}
    return dict(
        precision=precision,
        b=b,
        ncrit=boundary,
        ULP_kcal_mol=u,
        hypothetical_kcal_storage_ULP=spacing(total * KCAL, b),
        labels={
            str(e): dict(
                ncrit=label(n > boundary[str(e)]),
                half_ulp=label(u / 2 > e),
                full_ulp=label(u > e),
                twice_ulp=label(2 * u > e),
                half_ncrit=label(n > boundary[str(e)] / 2),
            )
            for e in EPS
        },
    )


def policies(model):
    # FP64 is a matched reference. The protected precision refers to the final sum.
    out = {"fp64": ("FP64", "FP64")}
    if model == "aim":
        out.update(fp32_native=("FP32", "FP64"), bf16_autocast=("BF16", "FP64"))
    else:
        out.update(fp32_raw=("FP32", "FP32"), bf16_raw=("BF16", "BF16"))
        if model != "mp":
            out["fp32_readout64"] = ("FP32", "FP64")
    return out


SIGNALS = {
    "contacts": ["<", 15],
    "clash_pairs": [">", 0],
    "buried_A2": ["<", 400.0],
    "pae_inter_A": [">", 20.0],
    "pae_interface_A": [">", 10.0],
    "within_jaccard": ["<", 0.25],
    "other_seed_best": ["<", 0.25],
    "both_seed_mean": ["<", 0.25],
    "other_top_jaccard": ["<", 0.25],
    "other_seed_same_index": ["<", 0.25],
}
CROSS = {
    "bf16_match": ["<", 0.50],
    "bf16_top": ["<", 0.50],
    "fp32_sample0": ["<", 0.50],
    "fp32_match": ["<", 0.50],
    "fp32_top": ["<", 0.50],
}


def preregister():
    if PRE.exists():
        raise FileExistsError("Use a new study directory")
    co = load(SOURCES)
    gs = load(GEOM)["structures"]
    tables = {k: load(WORK / (k + "_e0.json")) for k in MODELS}
    excluded = set(co["exclusions"]["excluded_N"])
    used = set()
    systems = []

    def total(key, z):
        return math.fsum(tables[key]["atomic_eV"][str(t)] for t in z)

    def add(name, nw, group, request):
        z, _, h = system(gs[name], nw)
        n = len(z)
        assert n not in excluded and n <= 2200
        if group != "atomic_control":
            assert n not in used
            used.add(n)
        systems.append(
            dict(
                id=f"{name}-{nw}",
                name=name,
                waters=nw,
                n_atoms=n,
                group=group,
                design=request,
                geometry_sha256=h,
                composition_Z=dict(sorted(Counter(map(str, z)).items())),
                charge=0,
                multiplicity=2 if name == "H" else 1,
            )
        )

    def eligible(name):
        return [
            nw
            for nw in range(1, 701)
            if nw not in {50, 150, 300, 500}
            and (n := len(gs[name]["Z"]) + 3 * nw) <= 2200
            and n not in excluded | used
        ]

    for name in A_NAMES:
        add(name, 0, "ladder", 0)
    for nw in (15, 40, 80, 150, 300, 500, 700):
        for name in A_NAMES:
            actual = min(eligible(name), key=lambda x: (abs(x - nw), x))
            add(name, actual, "ladder", nw)
    # Additional nearest common SAFE and BREACH points for the two high-offset tables.
    for name in A_NAMES:
        for eps in EPS:
            crosses = []
            for key in ("off", "omol"):
                crosses.append(
                    (math.ldexp(eps, 23) / KCAL - abs(total(key, gs[name]["Z"])))
                    / abs(total(key, [8, 1, 1]))
                )
            if min(crosses) <= 0:
                continue
            for side in ("below", "above"):
                ok = [
                    nw
                    for nw in eligible(name)
                    if (nw <= min(crosses) if side == "below" else nw > max(crosses))
                ]
                if ok:
                    add(name, max(ok) if side == "below" else min(ok), "bracket", f"FP32 {eps} {side}")
    for name in ["Ar", "He", "H", "H2", "HF"]:
        add(name, 0, "atomic_control", "MP only, diagnostic")
    cells = []
    for s in systems:
        for key in ("mp",) if s["group"] == "atomic_control" else tuple(MODELS):
            z, _, _ = system(gs[s["name"]], s["waters"])
            t = total(key, z)
            n = len(z)
            pred = {p: projection(t, n, p) for p in BITS}
            for regime, (compute, storage) in policies(key).items():
                cells.append(
                    dict(
                        id=s["id"],
                        model=key,
                        regime=regime,
                        n_atoms=n,
                        compute=compute,
                        precision=storage,
                        E0_eV=t,
                        mean_abs_E0_kcal_mol_atom=abs(t) * KCAL / n,
                        prediction=pred[storage],
                        compute_only_labels=pred[compute]["labels"],
                    )
                )
    assert len(used & excluded) == 0
    assert sum(s["group"] == "ladder" for s in systems) == 48
    plan = dict(
        schema="W13.1",
        created_utc=utc(),
        stage="CPU metadata and cohorts only, no GPU forward",
        input_sha256={p.name: sha(p) for p in (SOURCES, PANEL, GEOM)},
        checkpoints=tables,
        b=BITS,
        threshold_kcal_mol=EPS,
        kcal_mol_per_eV=KCAL,
        hypothesis="Ncrit = 2^b * epsilon / mean_abs_E0. Predict BREACH iff N > Ncrit. No fitted coefficient.",
        energy="E0 = fsum of signed checkpoint shifts in eV. mean_abs_E0 = |E0| * conversion / N. ULP = 2^(floor(log2|E0|)-b) in eV before conversion.",
        endpoint="|E_total(test) - E_total(own FP64)| * conversion, strict > epsilon. Primary epsilon 1.0. Secondary 0.1. First complete observation per cell. No solvent subtraction.",
        modes="MACE eager true dtype on all floating inputs and parameters, fixed graph. AIMNet2 native and BF16 autocast vs same promoted checkpoint. Protected totals use FP64 labels. Also report compute-only counterfactual.",
        tests="Primary 6x8 ladder. Report brackets and MP atomic controls separately. Include every requested nonreference regime. Also stratify by raw, protected and model. Report first plus dispersion over three FP32 forwards. Single-rounding cast of own FP64 is a diagnostic only.",
        metrics="Confusion counts, FN/(TN+FN), FN/(TP+FN), FN/n. R2 identity and Pearson squared in linear and log10 scales and Spearman with midranks, no log pseudocount. No fitted cutoff. 0.5 ULP tests a single rounding hypothesis. 2 ULP and half Ncrit are tighter abstentions.",
        boundaries="No interpolation below a whole molecule. MP-only atomic and diatomic stress controls are outside drug inference. All system N avoid recorded panel and pilot sizes.",
        controls=dict(
            excluded_N=sorted(excluded),
            N_overlap=[],
            new_drugs=A_NAMES,
            unseen_vs="supplied W2/W3/W6 evidence, not pretraining",
        ),
        part_B=dict(
            rows=TRANSITIONS,
            columns=FIELDS,
            unit="ligand, joint pass for paired consumers. All applicable inputs count, including explicit rejection. N/A for no invariant. Template-free raw PDBQT geometry. Four experimental complex contexts. ASE default and explicit separately.",
            chemprop_random_encodings=8,
            stereo="mapped R/S including lowercase and E/Z. Required on explicitly specified sites. No credit for unassigned labels.",
        ),
        part_C=dict(
            replay="W11 historical 12011 and 12012, second seed already collected. Fixed rules before W13 extraction. No native geometry or precision reference used in single-precision signals.",
            signals=SIGNALS,
            cross_precision_alarms=CROSS,
            definition="W11 collapse vs FP32, positive to zero retained crystal contacts or DockQ loss >0.25. Separate top, matched samples and any of three. Supplementary BF16 baseline.",
            geometry="Antigen vs other chains. Heavy-atom contact residue pairs within 5 A, local clashes below 1.5 A, 1.4 A probe buried area proxy. Jaccard of empty sets = 1. A fallback replaces the specified output with its reference.",
            benchmark="CPU perf_counter_ns, 11 repeats after warmup, N=1,10,100,1000. Compare with measured complete synchronized model calls and simulated step timings only where comparable.",
        ),
        systems=systems,
        cells=cells,
    )
    dump(PRE, plan, exclusive=True)
    (WORK / "sealed.sha256").write_text(sha(PRE) + "\n")
    print(sha(PRE), len(cells), Counter(r["group"] for r in systems), plan["created_utc"])
    for name in A_NAMES:
        print(name, [(s["waters"], s["n_atoms"]) for s in systems if s["name"] == name])


ADDENDUM = OUT / "w13_preregistered_native_control.json"


def native_plan():
    plan = load(PRE)
    assert sha(PRE) == (WORK / "sealed.sha256").read_text().strip()
    cells = []
    for r in plan["cells"]:
        if r["model"] == "omol" and r["regime"] in ("fp32_raw", "bf16_raw"):
            cells.append(
                {
                    **r,
                    "regime": r["regime"].replace("_raw", "_default"),
                    "precision": "FP64",
                    "prediction": projection(r["E0_eV"], r["n_atoms"], "FP64"),
                }
            )
    dump(
        ADDENDUM,
        dict(
            created_utc=utc(),
            parent_sha256=sha(PRE),
            reason="Pre-forward source inspection. The installed OMOL ScaleShiftMACE.forward defaults to float64 graph accumulation. Record this additional unmodified default separately from working-dtype raw (energy_accumulation_dtype=None) and full readout.",
            version="0.3.18",
            commit="79e484ac46e3de5d061caa8be4de885456b41787",
            models_py_sha256="ac1b77dd564c325061c5a8e1fcfd2bf025c276883c5715af50663356ed0d85cf",
            cells=cells,
        ),
        exclusive=True,
    )
    (WORK / "native.sha256").write_text(sha(ADDENDUM) + "\n")
    print(len(cells), sha(ADDENDUM))


def frozen():
    for p, h in [(PRE, "sealed"), (ADDENDUM, "native")]:
        assert sha(p) == (WORK / (h + ".sha256")).read_text().strip()
    plan = load(PRE)
    for name, d in plan["input_sha256"].items():
        assert sha(OUT / name) == d
    extra = load(ADDENDUM)
    assert extra["parent_sha256"] == sha(PRE)
    plan["cells"] += extra["cells"]
    return plan


def setup_mace(key, path, dtype):
    import torch
    from mace.calculators import MACECalculator, mace_omol

    wd = "float64" if dtype == torch.float64 else "float32"
    if key == "omol":
        calc = mace_omol(model=str(path), device="cuda", default_dtype=wd, compute_stress=False)
    else:
        model = torch.load(path, map_location="cpu", weights_only=False)
        calc = MACECalculator(
            models=model, device="cuda", default_dtype=wd, enable_cueq=False, compute_stress=False
        )
    model = calc.models[0].eval()
    if dtype == torch.bfloat16:
        model.to(dtype=dtype)
    assert next(model.parameters()).dtype == dtype
    return calc, model


def mace_evaluator(key, path, regime):
    import mace.modules.models as models
    import torch

    dtype = {"fp64": torch.float64, "fp32": torch.float32, "bf16": torch.bfloat16}[regime.split("_")[0]]
    calc, m = setup_mace(key, path, dtype)
    kwargs = {}
    if key == "omol":
        assert sha(models.__file__) == load(ADDENDUM)["models_py_sha256"]
        if regime.endswith("_raw"):
            kwargs["energy_accumulation_dtype"] = None
    nodes = {}

    def capture(name):
        def hook(module, args, result):
            nodes[name] = result.detach().reshape(-1)

        return hook

    m.scale_shift.register_forward_hook(capture("interaction"))
    if key == "omol":
        m.embedding_readout.register_forward_hook(capture("embedding"))

    def predict(a, r):
        nodes.clear()
        batch = calc._atoms_to_batch(a)
        data = batch.to_dict()
        if key == "omol":
            assert data["total_charge"].item() == 0 and data["total_spin"].item() == 1
        for k, v in data.items():
            if torch.is_tensor(v) and v.is_floating_point():
                data[k] = v.to(dtype=dtype)
        if r.get("diagnostic_quantize_xyz"):
            data["positions"] = data["positions"].bfloat16().float()
        with torch.no_grad():
            out = m(data, training=False, compute_force=False, compute_stress=False, **kwargs)
        e = out["energy"]
        expected = dtype  # Native float64 accumulation ends with a cast back to working dtype.
        assert e.dtype == expected and e.numel() == 1, (e.dtype, regime)
        assert all(len(v) == len(a) for v in nodes.values())
        terms = {k: v.sum(dtype=torch.float64).item() for k, v in nodes.items()}
        full = math.fsum([r["E0_eV"], *terms.values()])
        if dtype == torch.float64:
            assert abs(full - e.item()) < 1.0e-6, (full, e.item())
        return dict(
            energy_eV=e.item(),
            full_readout_eV=full,
            dtypes=dict(
                total=str(e.dtype),
                input=str(data["positions"].dtype),
                interaction=str(nodes["interaction"].dtype),
            ),
            terms_eV=terms,
            n_directed_edges=int(data["edge_index"].shape[1]),
        )

    return predict, dict(
        models_py_sha256=sha(models.__file__),
        versions=versions("torch", "mace-torch", "e3nn", "numpy", "matscipy", "ase"),
    )


def aim_evaluator(path, regime):
    """Use the public W6 driver unchanged, with only W13 inputs."""
    w = import_module("MRE-W6_aimnet2_audit")
    promoted = regime == "fp64"
    base = w.load(path, promoted=promoted)
    mode = "fp64_promoted" if promoted else regime

    def predict(a, r):
        e, _, obs = w.compute(base, a, 0, mode, inspect=True)
        assert obs["total"] == "torch.float64"
        return dict(energy_eV=e, dtypes=obs)

    return predict, dict(driver_sha256=sha(w.__file__), versions=versions("torch", "aimnet", "ase", "numpy"))


def infer(key, path, regime):
    import torch
    from ase import Atoms

    plan = frozen()
    check_weights(key, path)
    assert torch.cuda.device_count() == 1
    torch.set_float32_matmul_precision("highest")
    torch.manual_seed(130381)
    gs = load(GEOM)["structures"]
    systems = {s["id"]: s for s in plan["systems"]}
    cells = [r for r in plan["cells"] if (r["model"], r["regime"]) == (key, regime)]
    assert cells and regime != "fp32_readout64"
    tag = key + "_" + regime
    fn = WORK / (tag + ".jsonl")
    finished = read_jsonlines(fn)
    done = {d["id"] for d in finished}
    assert len(finished) == len(done)
    if len(done) == len(cells):
        return
    runner, meta = aim_evaluator(path, regime) if key == "aim" else mace_evaluator(key, path, regime)
    meta.update(
        cuda=torch.version.cuda,
        device=torch.cuda.get_device_name(),
        capability=list(torch.cuda.get_device_capability()),
        precision=torch.get_float32_matmul_precision(),
        preregistration=sha(PRE),
        addendum=sha(ADDENDUM),
        checkpoint=sha(path),
        model=key,
        regime=regime,
    )
    reps = 3 if regime.startswith("fp32") else 1
    print(tag, utc(), "starting", len(cells) - len(done), "systems", flush=True)
    for r in cells:
        if r["id"] in done:
            continue
        s = systems[r["id"]]
        z, x, h = system(gs[s["name"]], s["waters"])
        assert h == s["geometry_sha256"] and len(z) == r["n_atoms"]
        a = Atoms(numbers=z, positions=x)
        a.info = dict(charge=s["charge"], spin=s["multiplicity"])
        obs = []
        for _ in range(reps):
            torch.cuda.synchronize()
            start = utc()
            tic = time.perf_counter_ns()
            rec = runner(a, r)
            torch.cuda.synchronize()
            elapsed = time.perf_counter_ns() - tic
            assert math.isfinite(rec["energy_eV"])
            obs.append(dict(start_utc=start, wall_ns=elapsed, **rec))
        record = dict(id=r["id"], model=key, regime=regime, geometry_sha256=h, observations=obs)
        with fn.open("a") as file:
            file.write(json.dumps(record, allow_nan=False) + "\n")
        if s["waters"] == 0 or s["n_atoms"] > 2100:
            print(
                tag, s["id"], len(z), obs[0]["dtypes"], round(obs[0]["wall_ns"] / 1e6, 1), "ms", flush=True
            )
    meta.update(ended_utc=utc(), peak_allocated_bytes=torch.cuda.max_memory_allocated())
    dump(WORK / (tag + "_meta.json"), meta)
    print(tag, utc(), "completed", len(cells), flush=True)


def read_jsonlines(path):
    return [json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []


OBS = OUT / "w13_forward_observations.json"


def archive():
    p = frozen()
    meta, records = [], []
    for k in MODELS:
        for reg in dict.fromkeys(r["regime"] for r in p["cells"] if r["model"] == k):
            if reg == "fp32_readout64":
                continue
            tag = k + "_" + reg
            meta.append(load(WORK / (tag + "_meta.json")))
            rec = read_jsonlines(WORK / (tag + ".jsonl"))
            assert len(rec) == sum((r["model"], r["regime"]) == (k, reg) for r in p["cells"])
            records.extend(rec)
    dump(OBS, dict(environments=meta, records=records))


def fraction(n, d):
    return n / d if d else None


def confusion(pairs):
    c = Counter((bool(y), bool(z)) for y, z in pairs)
    tp, fn, tn, fp = c[True, True], c[True, False], c[False, False], c[False, True]
    n = tp + fn + tn + fp
    return dict(
        n=n,
        TP=tp,
        FN=fn,
        TN=tn,
        FP=fp,
        accuracy=fraction(tp + tn, n),
        sensitivity=fraction(tp, tp + fn),
        specificity=fraction(tn, tn + fp),
        false_safe_rate=fraction(fn, tn + fn),
        miss_rate=fraction(fn, tp + fn),
        false_safe_fraction_all=fraction(fn, n),
    )


def correlation(x, y):
    import numpy as np
    from scipy.stats import spearmanr

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)

    def pair(a, b):
        ok = len(a) > 1 and np.ptp(a) > 0 and np.ptp(b) > 0
        den = np.sum((b - b.mean()) ** 2) if len(b) > 0 and np.ptp(b) > 0 else 0
        return dict(
            n=len(a),
            R2_identity=float(1 - np.sum((a - b) ** 2) / den) if den else None,
            R2_pearson=float(np.corrcoef(a, b)[0, 1] ** 2) if ok else None,
            spearman_rho=float(spearmanr(a, b).statistic) if ok else None,
        )

    ok = (x > 0) & (y > 0)
    return dict(
        linear=pair(x, y),
        log10=pair(np.log10(x[ok]), np.log10(y[ok])),
        span_decades=float(np.log10(x.max() / x.min())),
        zero_error=int((y == 0).sum()),
    )


def describe_phase(data):
    x = [r["ULP_pred_kcal_mol"] for r in data]
    y = [r["abs_error_kcal_mol"] for r in data]
    metrics = {}
    for e in EPS:
        tag = str(e)
        metrics[tag] = {
            rule: confusion((v > e, r[rule + "_" + tag] == "BREACH") for v, r in zip(y, data))
            for rule in ("ncrit", "half_ulp", "full_ulp", "twice_ulp", "half_ncrit", "compute_ncrit")
        }
        metrics[tag]["replicate_label_flips"] = sum(
            r["min_abs_error"] <= e < r["max_abs_error"] for r in data
        )
        metrics[tag]["measured_breaches"] = sum(v > e for v in y)
        metrics[tag]["round_only_breaches"] = sum(r["cast_only_error_kcal_mol"] > e for r in data)
        metrics[tag]["cast_only_half_ulp"] = confusion(
            (r["cast_only_error_kcal_mol"] > e, r["half_ulp_" + tag] == "BREACH") for r in data
        )
        metrics[tag]["replicate_median_ncrit"] = confusion(
            (r["median_abs_error"] > e, r["ncrit_" + tag] == "BREACH") for r in data
        )
        metrics[tag]["any_replicate_ncrit"] = confusion(
            (r["max_abs_error"] > e, r["ncrit_" + tag] == "BREACH") for r in data
        )
    return dict(
        n=len(data),
        median_abs_kcal_mol=statistics.median(y),
        max_abs_kcal_mol=max(y),
        predicted_ulp_matches_reference_bin=sum(a == r["ULP_measured_kcal_mol"] for a, r in zip(x, data)),
        predicted_ulp_matches_returned_bin=sum(a == r["ULP_returned_kcal_mol"] for a, r in zip(x, data)),
        above_actual_half_ulp=sum(r["abs_error_kcal_mol"] > 0.5 * r["ULP_measured_kcal_mol"] for r in data),
        correlation=correlation(x, y),
        cast_only_correlation=correlation(x, [r["cast_only_error_kcal_mol"] for r in data]),
        classification=metrics,
    )


def phase_groups(data):
    strata = defaultdict(list)
    for r in data:
        strata["all"].append(r)
        strata["raw" if r["regime"].endswith("_raw") else "protected"].append(r)
        strata[r["model"] + "/" + r["regime"]].append(r)
        if r["regime"].endswith("_raw"):
            strata[r["regime"]].append(r)
            if r["model"] in ("off", "omol") and r["regime"] == "fp32_raw":
                strata["high_offset_fp32_raw"].append(r)
    return {name: describe_phase(v) for name, v in strata.items()}


def phase():
    p = load(PRE)
    extra = load(ADDENDUM)
    assert extra["parent_sha256"] == sha(PRE)
    assert all(sha(OUT / f) == d for f, d in p["input_sha256"].items())
    cases = {s["id"]: s for s in p["systems"]}
    raw = load(OBS)
    for m in raw["environments"]:
        assert m["preregistration"] == sha(PRE) and m["addendum"] == sha(ADDENDUM)
        assert m["checkpoint"] == WEIGHTS[m["model"]]
    obs = {(r["model"], r["id"], r["regime"]): r for r in raw["records"]}
    assert len(obs) == len(raw["records"])
    first = min(u["start_utc"] for r in raw["records"] for u in r["observations"])
    assert first > extra["created_utc"] > p["created_utc"]
    data = []
    for r in p["cells"] + extra["cells"]:
        i, k, reg = r["id"], r["model"], r["regime"]
        s = cases[i]
        corrected = reg == "fp32_readout64"
        base = obs[k, i, "fp32_raw" if corrected else reg]
        assert base["geometry_sha256"] == s["geometry_sha256"]
        rep = base["observations"]
        assert len(rep) == (3 if reg.startswith("fp32") else 1)
        fv = obs[k, i, "fp64"]["observations"][0]
        ref = fv["energy_eV"]
        assert fv["dtypes"]["total"] == "torch.float64"
        if k != "aim":
            assert fv["n_directed_edges"] == rep[0]["n_directed_edges"]
        P = r["prediction"]
        b = BITS[r["precision"]]
        assert (P["precision"], P["b"]) == (r["precision"], b)
        assert P == projection(r["E0_eV"], s["n_atoms"], r["precision"])
        actual_readout = r["compute"] if reg.endswith("_default") else r["precision"]
        q = spacing(ref, BITS[actual_readout])
        cast = round(ref / q) * q
        test = [v["full_readout_eV" if corrected else "energy_eV"] for v in rep]
        errors = [abs(v - ref) * KCAL for v in test]
        assert abs(cast - ref) <= q / 2
        x = dict(
            id=i,
            cohort=s["group"],
            drug=s["name"],
            waters=s["waters"],
            n_atoms=s["n_atoms"],
            model=k,
            regime=reg,
            compute=r["compute"],
            readout=actual_readout,
            preregistered_precision=r["precision"],
            E0_eV=r["E0_eV"],
            mean_abs_E0_kcal_mol_atom=r["mean_abs_E0_kcal_mol_atom"],
            ULP_pred_kcal_mol=P["ULP_kcal_mol"],
            ULP_output_scale_kcal_mol=spacing(r["E0_eV"], BITS[actual_readout]) * KCAL,
            ULP_measured_kcal_mol=q * KCAL,
            ULP_returned_kcal_mol=spacing(test[0], BITS[actual_readout]) * KCAL,
            E_fp64_eV=ref,
            E_test_eV=test[0],
            signed_error_kcal_mol=(test[0] - ref) * KCAL,
            abs_error_kcal_mol=errors[0],
            cast_only_error_kcal_mol=abs(cast - ref) * KCAL,
            replicates=len(test),
            min_abs_error=min(errors),
            max_abs_error=max(errors),
            median_abs_error=statistics.median(errors),
            total_range_kcal_mol=(max(test) - min(test)) * KCAL,
            recorded_output_dtype="float64" if corrected else rep[0]["dtypes"]["total"].split(".")[-1],
            same_forward_readout=corrected,
            geometry_sha256=s["geometry_sha256"],
        )
        assert (
            x["recorded_output_dtype"]
            == {"FP64": "float64", "FP32": "float32", "BF16": "bfloat16"}[actual_readout]
        )
        for threshold in EPS:
            tag = str(threshold)
            x["Ncrit_" + tag] = P["ncrit"][tag]
            for rule, pred in P["labels"][tag].items():
                x[rule + "_" + tag] = pred
            x["compute_ncrit_" + tag] = r["compute_only_labels"][tag]["ncrit"]
            x["observed_" + tag] = label(errors[0] > threshold)
        data.append(x)
    assert len({(r["model"], r["id"], r["regime"]) for r in data}) == len(data)
    table(DIAGRAM, data)

    def study(group):
        return [
            r
            for r in data
            if r["cohort"] == group and r["regime"] != "fp64" and not r["regime"].endswith("_default")
        ]

    main = study("ladder")
    assert len(main) == 480
    br = study("bracket")
    ctl = study("atomic_control")
    defaults = [r for r in data if r["regime"].endswith("_default")]
    export = dict(
        schema="W13.A.1",
        frozen_sha256=sha(PRE),
        native_control_sha256=sha(ADDENDUM),
        observations_sha256=sha(OBS),
        diagram_sha256=sha(DIAGRAM),
        preregistered_utc=p["created_utc"],
        native_preregistered_utc=extra["created_utc"],
        first_forward_start_utc=first,
        last_process_end_utc=max(m["ended_utc"] for m in raw["environments"]),
        forward_calls=sum(len(r["observations"]) for r in raw["records"]),
        requested_cells=len(p["cells"]),
        default_control_cells=len(extra["cells"]),
        completed_cells=len(data),
        drug_systems=len(cases) - 5,
        min_N=min(r["n_atoms"] for r in main),
        max_N=max(r["n_atoms"] for r in main),
        formula=p["hypothesis"],
        endpoint=p["endpoint"],
        unit=p["energy"],
        precision_scope=p["modes"],
        metrics=p["metrics"],
        interpretation={
            "false_safe_rate": "FN divided by predicted SAFE (TN+FN). miss_rate is FN/(TP+FN). Undefined rates are null.",
            "correlation": "One observation per non-reference cell. Pearson squared is descriptive association. Identity R2 = 1 - sum((error-ULP)^2)/sum((error-mean(error))^2).",
            "guard": "0.5 ULP bounds a single final round. Different arithmetic graphs may have additional errors. Full and twice ULP and half Ncrit are additional abstention tests.",
            "observed_spacing": "ULP_measured is the spacing at the FP64 reference magnitude in the actual returned format. ULP_returned uses the magnitude of the returned value. ULP_pred is frozen from checkpoint constants.",
            "replication": "Same-system repeated FP32 forwards quantify dispersion only. Six drugs are independent design units, not hundreds of independent trials.",
        },
        native_control_note="Frozen OMOL default label assumes FP64 storage. Initial output-type assertion failed before saving a value on Rivaroxaban-0 for FP32 and BF16. In this commit accumulation widens then casts back. Retained original FP64 forecast and separately frozen compute_ncrit, measured output ULP and single-cast error use actual output dtype. No change to primary cells.",
        primary=phase_groups(main),
        bracket=phase_groups(br),
        pooled_drugs=phase_groups(main + br),
        atomic_control=phase_groups(ctl),
        omol_default_ladder=phase_groups([r for r in defaults if r["cohort"] == "ladder"]),
        omol_default_bracket=phase_groups([r for r in defaults if r["cohort"] == "bracket"]),
        by_drug={n: describe_phase([r for r in main if r["drug"] == n]) for n in A_NAMES},
    )
    dump(SUMMARY, export)
    for key, m in export["primary"].items():
        print(key, m["n"], m["classification"]["1.0"]["ncrit"], "max", m["max_abs_kcal_mol"])


W11 = (
    "w11_structure_replay.json.gz",
    "w11_structure_trials.json.gz",
    "w11_multichain_precision_samples.csv",
)
FEATURES = OUT / "w13_regime3_signals.json"
SEEDS = (12011, 12012)
MODES = ("fp8", "medium", "bf16", "fp32")


def buried_proxy(x, side, keys):
    """Half of the summed exposed area lost by the two isolated partners."""
    import numpy as np
    from scipy.spatial import cKDTree
    from scipy.spatial.distance import cdist

    radii = {"C": 1.70, "O": 1.52, "N": 1.55, "S": 1.80}
    radius = np.array([radii[a[2][0]] + 1.4 for a in keys])
    n = 96
    u = np.arange(n) + 0.5
    z = 1 - 2 * u / n
    t = u * math.pi * (3 - math.sqrt(5))
    sphere = np.array([np.sqrt(1 - z * z) * np.cos(t), np.sqrt(1 - z * z) * np.sin(t), z]).T
    tree = cKDTree(x)
    cross = cKDTree(x[~side]).sparse_distance_matrix(
        cKDTree(x[side]), 2 * max(radius), output_type="coo_matrix"
    )
    idx = np.unique(np.r_[np.flatnonzero(~side)[cross.row], np.flatnonzero(side)[cross.col]])
    areas = [0.0, 0.0]
    for i, near in zip(idx, tree.query_ball_point(x[idx], radius[idx] + max(radius))):
        near = np.array(near)
        near = near[near != i]
        points = x[i] + radius[i] * sphere
        hits = cdist(points, x[near], "sqeuclidean") < radius[near] ** 2
        own = side[near] == side[i]
        lost = np.sum(~hits[:, own].any(axis=1) & hits[:, ~own].any(axis=1))
        areas[int(side[i])] += 4 * math.pi * radius[i] ** 2 * int(lost) / n
    return areas


def interface(keys, xyz, lengths, pae):
    import numpy as np
    from scipy.spatial import cKDTree

    x = xyz.astype(float)
    ag = len(lengths) - 1
    side = np.array([a[0] == ag for a in keys])
    left, right = np.flatnonzero(~side), np.flatnonzero(side)
    v = cKDTree(x[left]).sparse_distance_matrix(cKDTree(x[right]), 5.0, output_type="coo_matrix")
    contacts = sorted(
        {
            (keys[left[i]][0], keys[left[i]][1], keys[right[j]][1])
            for i, j, d in zip(v.row, v.col, v.data)
            if d < 5
        }
    )
    lost = buried_proxy(x, side, keys)
    k = sum(lengths[:-1])
    offsets = np.cumsum([0] + lengths[:-1])
    block1 = pae[:k, k:]
    block2 = pae[k:, :k]
    pair = [(offsets[i] + j, k + b) for i, j, b in contacts]
    fwd = math.fsum(float(pae[i, j]) for i, j in pair)
    rev = math.fsum(float(pae[j, i]) for i, j in pair)
    bsum = [float(a.sum(dtype=np.float64)) for a in (block1, block2)]
    return dict(
        contacts=len(contacts),
        residue_pairs=contacts,
        clash_pairs=int((v.data < 1.5).sum()),
        buried_A2=sum(lost) / 2,
        area_losses_A2=lost,
        pae_inter_A=sum(bsum) / (2 * block1.size),
        pae_interface_A=fraction(fwd + rev, 2 * len(pair)),
        pae_block_sums=bsum,
        pae_block_size=block1.size,
        pae_contact_sums=[fwd, rev],
    )


def geometry_signals(npz_root):
    """Build signals without loading the endpoint CSV. Only prediction-side arrays enter."""
    import numpy as np

    frozen()
    replay = load(IN / W11[0])
    runs = load(IN / W11[1])["runs"]
    arrays = replay["little_endian_f32"]
    names = sorted(runs["boltz/fp8_12011"]["cases"])
    assert len(names) == 15
    features = []
    for mode, seed, name in itertools.product(MODES, SEEDS, names):
        lid = f"boltz/{mode}_{seed}"
        case = runs[lid]["cases"][name]
        lengths = case["lengths"]
        keys = replay["keys"][case["atom_keys_sha256"]]
        assert (
            hbytes(json.dumps(keys, sort_keys=True, separators=(",", ":")).encode())
            == case["atom_keys_sha256"]
        )
        assert len(case["samples"]) == 3
        missing = any(s["pae_sha256"] not in arrays for s in case["samples"])
        if missing:
            with np.load(npz_root / lid / (name + ".npz"), allow_pickle=False) as z:
                full = z["pae"]
        for j, s in enumerate(case["samples"]):
            xh, ph = s["xyz_sha256"], s["pae_sha256"]
            xraw = base64.b64decode(arrays[xh], validate=True)
            praw = base64.b64decode(arrays[ph], validate=True) if ph in arrays else full[j].tobytes()
            assert hbytes(xraw) == xh and hbytes(praw) == ph and s["sample"] == j
            xyz = np.frombuffer(xraw, dtype="<f4").reshape(len(keys), 3)
            pae = np.frombuffer(praw, dtype="<f4").reshape(sum(lengths), -1)
            assert pae.shape[0] == pae.shape[1] and np.isfinite(pae).all()
            f = interface(keys, xyz, lengths, pae)
            assert f["residue_pairs"] == sorted(map(tuple, s["contacts"]))
            assert f["clash_pairs"] == s["clash_lt_1_5"]
            features.append(
                dict(
                    mode=mode,
                    seed=seed,
                    name=name,
                    sample=j,
                    top=case["top"],
                    lengths=lengths,
                    xyz_sha256=xh,
                    pae_sha256=ph,
                    atom_keys_sha256=case["atom_keys_sha256"],
                    input_sha256=case["feature_sha256"],
                    pae_source="replay" if ph in arrays else "W11 archived NPZ",
                    **f,
                )
            )
        if name == "8K4Q":
            print("Checked", lid, "through", name, flush=True)
    assert len(features) == 360
    dump(
        FEATURES,
        dict(
            sources={n: sha(IN / n) for n in W11[:2]},
            versions=versions("scipy", "numpy"),
            definition="96 Fibonacci directions per atom, probe 1.4 A. Half loss, C/N/O/S radii 1.70/1.55/1.52/1.80 A. Antigen is last chain. PAE means are bidirectional, all inter-partner entries or 5 A residue-contact pairs.",
            verified_xyz=len(features),
            verified_pae=len(features),
            pae_source=Counter(r["pae_source"] for r in features),
            records=features,
        ),
    )


CASES = OUT / "w13_regime3_cases.csv"


def jaccard(a, b):
    return fraction(len(a & b), len(a | b)) if a | b else 1.0


def signals_by_case(records):
    """Compute deployed and escalated signals prior to the endpoint join."""
    db = {(r["name"], r["seed"], r["mode"], r["sample"]): r for r in records}
    sets = {k: set(map(tuple, r["residue_pairs"])) for k, r in db.items()}
    assert len(db) == 360
    pred = {}
    for (n, s, m, i), rec in db.items():
        if m == "fp32":
            continue
        other = sum(SEEDS) - s

        def top(seed, model):
            return db[n, seed, model, 0]["top"]

        a = sets[n, s, m, i]

        def overlap(seed, model, j):
            return jaccard(a, sets[n, seed, model, j])

        within = [overlap(s, m, j) for j in range(3) if i != j]
        between = [overlap(other, m, j) for j in range(3)]
        indicators = {k: rec[k] for k in SIGNALS if k in rec}
        indicators.update(
            within_jaccard=statistics.mean(within),
            other_seed_best=max(between),
            both_seed_mean=statistics.mean(within + between),
            other_top_jaccard=between[top(other, m)],
            other_seed_same_index=between[i],
        )
        assert set(indicators) == set(SIGNALS)
        indicators.update(
            bf16_match=overlap(s, "bf16", i),
            bf16_top=overlap(s, "bf16", top(s, "bf16")),
            fp32_sample0=jaccard(sets[n, s, m, 0], sets[n, s, "fp32", 0]),
            fp32_match=overlap(s, "fp32", i),
            fp32_top=overlap(s, "fp32", top(s, "fp32")),
        )
        assert all(x is not None for x in indicators.values())
        pred[n, s, m, i] = indicators
    return db, pred


def alarms(v, op, t):
    return v < t if op == "<" else v > t


def escalation_stats(flags, truth):
    v = confusion(zip(truth, flags))
    return dict(
        n=v["n"],
        violations=v["TP"] + v["FN"],
        caught=v["TP"],
        missed=v["FN"],
        false_alarms=v["FP"],
        true_negatives=v["TN"],
        fallback_count=v["TP"] + v["FP"],
        fallback_rate=fraction(v["TP"] + v["FP"], v["n"]),
        false_alarm_rate=fraction(v["FP"], v["FP"] + v["TN"]),
        sensitivity=v["sensitivity"],
    )


def grouped_cases(records, unit):
    groups = defaultdict(list)
    for r in records:
        if unit == "top" and r["choice"] != "top":
            continue
        if unit in ("matched", "any3") and r["choice"] == "top":
            continue
        k = (r["seed"], r["mode"], r["name"])
        if unit == "matched":
            k += (r["choice"],)
        groups[k].append(r)
    assert all(
        len(g) == {"top": 1, "matched": 1, "any3": 3, "any3_or_top": 4}[unit] for g in groups.values()
    )
    return groups


def rule_scope(k):
    if k in CROSS:
        return "FP32 check" if k.startswith("fp32") else "BF16 check"
    if k in ("other_seed_best", "both_seed_mean", "other_top_jaccard", "other_seed_same_index"):
        return "two seeds"
    return "single seed"


def escalation_masks(groups, endpoint, rules):
    truth = [any(x[endpoint] for x in v) for v in groups.values()]
    out = {}
    for k, (direction, t) in rules.items():
        out[k] = [any(alarms(x[k], direction, t) for x in v) for v in groups.values()]
    return truth, out


def bitmask(vals):
    return sum(1 << i for i, val in enumerate(vals) if val)


def finite_bounds(groups, endpoint, rules):
    """Exhaust every union of the frozen binary tests, and monotone individual cuts."""
    y, flags = escalation_masks(groups, endpoint, rules)
    positive = bitmask(y)
    if not positive:
        return dict(n=len(y), violations=0, minimum_fallback=0)
    b = {k: bitmask(f) for k, f in flags.items()}
    singleton = {}
    for k, (op, _) in rules.items():
        vals = [max((1 if op == ">" else -1) * r[k] for r in v) for v in groups.values()]
        cutoff = min(a for a, z in zip(vals, y) if z)
        det = [a >= cutoff for a in vals]
        singleton[k] = dict(
            comparison=">=" if op == ">" else "<=",
            cutoff=cutoff if op == ">" else -cutoff,
            **escalation_stats(det, y),
        )
    best = None
    union = 0
    for val in b.values():
        union |= val
    for j in range(1, len(rules) + 1):
        for subset in itertools.combinations(b, j):
            mask = 0
            for k in subset:
                mask |= b[k]
            if mask & positive == positive:
                opt = (mask.bit_count(), len(subset), subset)
                if best is None or opt < best:
                    best = opt
    uncovered = [list(k) for i, k in enumerate(groups) if (positive & ~union) & (1 << i)]
    return dict(
        n=len(y),
        violations=sum(y),
        minimum_fallback=None if not best else best[0],
        minimum_union=None if not best else list(best[2]),
        missed_by_any_union=uncovered,
        singleton_zero_miss_cutoffs=singleton,
        unions_tested=2 ** len(b) - 1,
    )


def oracle():
    src = load(FEATURES)
    assert all(sha(IN / n) == d for n, d in src["sources"].items())
    assert (
        load(PRE)["part_C"]["signals"] == SIGNALS and load(PRE)["part_C"]["cross_precision_alarms"] == CROSS
    )
    db, pred = signals_by_case(src["records"])
    recs = []
    for r in rows(IN / W11[2]):
        m, s, n, i = r["mode"], int(r["seed"]), r["name"], int(r["sample"])
        if r["engine"] != "boltz" or m not in MODES[:3] or s not in SEEDS:
            continue
        j = int(r["ref_sample"])
        a, t = db[n, s, m, i], db[n, s, r["reference"], j]
        assert a["xyz_sha256"] == r["xyz_sha256"] and t["xyz_sha256"] == r["ref_xyz_sha256"]
        assert r["atom_keys_sha256"] == a["atom_keys_sha256"] == t["atom_keys_sha256"]
        assert a["input_sha256"] == t["input_sha256"] == r["input_feature_sha256"]
        if r["choice"] == "top":
            assert (i, j) == (a["top"], t["top"])
        else:
            assert int(r["choice"]) == i == j
        delta = float(r["DockQ"]) - float(r["ref_DockQ"])
        lost = int(r["ref_kept"]) > 0 and int(r["kept"]) == 0
        collapse = lost or delta < -0.25
        violation = lost or abs(delta) > 0.25
        assert collapse == (r["collapse"] == "True") and violation == (r["eps_phi_pass"] == "False")
        recs.append(
            dict(
                name=n,
                seed=s,
                mode=m,
                reference=r["reference"],
                choice=r["choice"],
                sample=i,
                ref_sample=j,
                collapse=collapse,
                epsilon_violation=violation,
                ref_kept=int(r["ref_kept"]),
                kept=int(r["kept"]),
                ref_DockQ=float(r["ref_DockQ"]),
                DockQ=float(r["DockQ"]),
                delta_DockQ=delta,
                **pred[n, s, m, i],
                xyz_sha256=a["xyz_sha256"],
                ref_xyz_sha256=t["xyz_sha256"],
            )
        )
    assert len(recs) == 600
    table(CASES, recs)
    aggregate = []
    bounds = {}
    audit = {}
    for ref in ("fp32", "bf16"):
        for mode in MODES[:3] if ref == "fp32" else MODES[:2]:
            subset = [r for r in recs if r["mode"] == mode and r["reference"] == ref]
            assert len(subset) == 120
            rules = {
                **SIGNALS,
                **{k: v for k, v in CROSS.items() if not (mode == "bf16" and k.startswith("bf16"))},
            }
            for unit in ("matched", "top", "any3", "any3_or_top"):
                for endpoint in ("collapse", "epsilon_violation"):
                    both = grouped_cases(subset, unit)
                    key = "/".join([ref, mode, unit, endpoint])
                    if ref == "fp32" and unit in ("any3", "any3_or_top"):
                        bounds[key] = {
                            scope: finite_bounds(both, endpoint, rr)
                            for scope, rr in (
                                (
                                    "one_seed",
                                    {k: v for k, v in SIGNALS.items() if rule_scope(k) == "single seed"},
                                ),
                                ("reference_free", SIGNALS),
                                ("with_BF16", {k: v for k, v in rules.items() if not k.startswith("fp32")}),
                                ("with_FP32", rules),
                            )
                        }
                    summary = {}
                    for seed in (*SEEDS, "pooled"):
                        group = {k: v for k, v in both.items() if seed == "pooled" or seed == k[0]}
                        y, flags = escalation_masks(group, endpoint, rules)
                        for k, v in flags.items():
                            row = dict(
                                reference=ref,
                                mode=mode,
                                seed=seed,
                                unit=unit,
                                endpoint=endpoint,
                                feature=k,
                                scope=rule_scope(k),
                                operator=rules[k][0],
                                threshold=rules[k][1],
                                **escalation_stats(v, y),
                            )
                            aggregate.append(row)
                            if seed == "pooled":
                                summary[k] = row
                    audit[key] = dict(
                        cases=len(y),
                        violations=sum(y),
                        zero_miss_both_seeds=[k for k, r in summary.items() if r["missed"] == 0],
                        nontrivial_reference_free_zero_miss=[
                            k
                            for k, r in summary.items()
                            if k in SIGNALS
                            and sum(y) > 0
                            and r["missed"] == 0
                            and r["fallback_count"] < r["n"]
                        ],
                        lowest_fallback_zero_miss=min(
                            (r["fallback_count"], k) for k, r in summary.items() if r["missed"] == 0
                        )
                        if any(r["missed"] == 0 for r in summary.values())
                        else None,
                    )
    table(TABLE, aggregate)
    focus = []
    for r in recs:
        if r["name"] == "8K4Q" and r["reference"] == "fp32" and r["choice"] in ("0", "top"):
            focus.append(
                dict(
                    **r,
                    alarms=[
                        k
                        for k, (op, t) in {**SIGNALS, **CROSS}.items()
                        if alarms(r[k], op, t) and not (r["mode"] == "bf16" and k.startswith("bf16"))
                    ],
                )
            )
    shared = {}
    for unit in ("matched", "any3", "top", "any3_or_top"):
        for endpoint in ("collapse", "epsilon_violation"):
            group = grouped_cases([r for r in recs if r["reference"] == "fp32"], unit)
            y, flags = escalation_masks(group, endpoint, SIGNALS)
            shared[unit + "/" + endpoint] = {
                "per_signal": {k: escalation_stats(v, y) for k, v in flags.items()},
                "minimum_union": finite_bounds(group, endpoint, SIGNALS),
            }
    dump(
        ORACLE,
        dict(
            schema="W13.C.1",
            shared_reference_free_across_modes=shared,
            provenance="Retrospective W11 prediction replay. Both seeds existed at the W13 freeze, no third seed or new prediction.",
            input_sha256={
                **src["sources"],
                W11[2]: sha(IN / W11[2]),
                FEATURES.name: sha(FEATURES),
                CASES.name: sha(CASES),
                TABLE.name: sha(TABLE),
            },
            verified_coordinates=src["verified_xyz"],
            pae_sources=src["pae_source"],
            seed=SEEDS,
            reference_free=SIGNALS,
            escalated=CROSS,
            definitions=dict(
                geometry=src["definition"],
                endpoint="Collapse is loss of every native contact from a positive reference or DockQ drop >0.25. Epsilon violation also includes gain >0.25.",
                units="Matched has 45 paired positions, top uses each precision's top pick, any3 groups matched positions by target, any3_or_top includes top. Alarm or endpoint is OR within group. A target alarm substitutes all its outputs.",
                counters="FPR = FP/(FP+TN). Fallback = (TP+FP)/n. Pooled seeds are paired observations on the same targets.",
                jaccard="Within = mean to other two same-seed samples. Other seed best, top and same index use that seed's three predictions. Both-seed mean covers other five. Matched and top checks compare to the indicated precision. FP32 sample0 applies one paired check to all samples.",
                interpretation="Exact minima only over unions of enumerated fixed gates. Post hoc single-variable cuts use the least extreme positive in the frozen direction, with ties. These bounds do not guarantee new targets, prove oracle necessity, or account for the cost of obtaining FP32. Empty violations are vacuous.",
            ),
            eightK4Q=focus,
            fixed_rules=audit,
            posthoc_enumerated_bounds=bounds,
        ),
    )
    for m in MODES[:3]:
        k = f"fp32/{m}/any3/collapse"
        print(
            k, audit[k], {s: (g["minimum_fallback"], g.get("minimum_union")) for s, g in bounds[k].items()}
        )


# Seam tests. Preserve raw observations and explicit rejections separately.
def records_b():
    assert sha(PANEL) == load(PRE)["input_sha256"][PANEL.name]
    data = load(SOURCES)["B"]
    assert [r["name"] for r in data] == [r["name"] for r in rows(PANEL)]
    return data


def mol3(r, geom):
    import numpy as np
    from rdkit import Chem

    m = Chem.AddHs(Chem.MolFromSmiles(r["smiles"]))
    g = geom[r["name"]]
    assert [a.GetAtomicNum() for a in m.GetAtoms()] == g["Z"]
    conf = Chem.Conformer(len(g["Z"]))
    conf.SetPositions(np.asarray(g["solute_A"]))
    m.AddConformer(conf, assignId=True)
    return m


def vector(*values):
    assert len(values) == len(FIELDS)
    return {k: None if x is None else bool(x) for k, x in zip(FIELDS, values)}


def graph(m):
    import networkx as nx
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler

    mol = Chem.RemoveHs(Chem.Mol(m))
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    g = nx.Graph()

    def cip(x):
        return x.GetProp("_CIPCode") if x.HasProp("_CIPCode") else ""

    for a in mol.GetAtoms():
        g.add_node(a.GetIdx(), Z=a.GetAtomicNum(), cip=cip(a))
    for b in mol.GetBonds():
        g.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), order=b.GetBondTypeAsDouble(), cip=cip(b))
    return g, mol


def identity(ref, other, index=None, residue=False):
    """Existence of a common mapped graph, with invariant-specific attributes."""
    import networkx as nx
    import numpy as np
    from rdkit import Chem

    a, ma = graph(ref)
    b, mb = graph(other)
    sameZ = lambda x, y: x["Z"] == y["Z"]
    sameB = lambda x, y: x["order"] == y["order"]
    sameCIP = lambda x, y: not x["cip"] or x["cip"] == y["cip"]
    heavy = nx.is_isomorphic(a, b, node_match=sameZ)
    bond = heavy and nx.is_isomorphic(a, b, node_match=sameZ, edge_match=sameB)
    stereo = None
    if stereo_counts(ma):
        stereo = heavy and nx.is_isomorphic(
            a, b, node_match=lambda x, y: sameZ(x, y) and sameCIP(x, y), edge_match=sameCIP
        )

    def electronic(m):
        q = Chem.GetFormalCharge(m)
        ne = sum(a.GetAtomicNum() for a in Chem.AddHs(m).GetAtoms()) - q
        radicals = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        return q, ne, radicals

    e1, e2 = electronic(ma), electronic(mb)
    qok = e1[0] == e2[0] and e1[1] % 2 == e2[1] % 2 and e1[2] % 2 == e2[2] % 2
    if index is None and ma.GetNumConformers() and mb.GetNumConformers():
        xx, yy = [m.GetConformer().GetPositions() for m in (ma, mb)]
        index = (
            xx.shape == yy.shape
            and np.max(np.abs(xx - yy)) <= 0.0006
            and [x["Z"] for _, x in a.nodes(data=True)] == [x["Z"] for _, x in b.nodes(data=True)]
        )
        if residue:

            def ids(m):
                return [
                    (
                        x.GetSerialNumber(),
                        x.GetName().strip(),
                        x.GetResidueName(),
                        x.GetResidueNumber(),
                        x.GetChainId(),
                    )
                    if (x := atom.GetPDBResidueInfo()) is not None
                    else None
                    for atom in m.GetAtoms()
                ]

            index = index and ids(ma) == ids(mb)
    return dict(
        check=vector(heavy, bond, qok, stereo, index, None),
        status="accepted",
        observed_smiles=Chem.MolToSmiles(mb, True),
        observed_stereo=stereo_counts(mb),
        charge=e2[0],
        electrons=e2[1],
        radicals=e2[2],
        heavy_atoms=len(b),
        heavy_edges=b.number_of_edges(),
        strict_stereo=(stereo and stereo_counts(ma) == stereo_counts(mb)) if stereo is not None else None,
        strict_charge_radicals=qok and e1[2] == e2[2],
        identical_stereo_inventory=stereo_counts(ma) == stereo_counts(mb),
        exact_electron_and_radical_count=e1 == e2,
    )


def rejection(r, reason):
    return dict(
        status="rejected",
        reason=reason,
        check=vector(False, False, False, False if json.loads(r["stereo"]) else None, False, None),
    )


def joint(results):
    return {
        f: all(applicable)
        if (applicable := [r["check"][f] for r in results if r["check"][f] is not None])
        else None
        for f in FIELDS
    }


def reconstruct_chemprop(mg, feat):
    """Decode the ordered graph, independently of the input SMILES or original molecule."""
    import numpy as np
    from rdkit import Chem

    def hot(arr, choices):
        nz = np.flatnonzero(arr)
        assert len(nz) == 1 and nz[0] < len(choices)
        return list(choices)[nz[0]]

    m = Chem.RWMol()
    for v in mg.V:
        offset = 0
        decoded = []
        for choices in feat.atom_featurizer._subfeats:
            end = offset + len(choices) + 1
            decoded.append(hot(v[offset:end], choices))
            offset = end
        z, degree, q, ch, nh, hyb = decoded
        a = Chem.Atom(z)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(nh)
        a.SetFormalCharge(q)
        a.SetChiralTag(Chem.ChiralType.values[ch])
        a.SetIsAromatic(bool(v[-2]))
        m.AddAtom(a)
    db = []
    for j in range(0, len(mg.E), 2):
        u, v = map(int, mg.edge_index[:, j])
        assert tuple(mg.edge_index[:, j + 1]) == (v, u) and np.array_equal(mg.E[j], mg.E[j + 1])
        bond = hot(mg.E[j, 1:5], feat.bond_featurizer.bond_types)
        stereo = hot(mg.E[j, 7:], feat.bond_featurizer.stereo)
        m.AddBond(u, v, bond)
        if stereo:
            db.append((u, v, stereo))
    out = m.GetMol()
    Chem.SanitizeMol(out)
    Chem.AssignStereochemistry(out, force=True, cleanIt=True)
    ranks = Chem.ComputeAtomCIPRanks(out)
    for u, v, tag in db:
        b = out.GetBondBetweenAtoms(u, v)

        def primary(i, j):
            candidates = [a for a in out.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() != j]
            return max(candidates, key=lambda a: ranks[a.GetIdx()]).GetIdx()

        b.SetStereoAtoms(primary(u, v), primary(v, u))
        b.SetStereo(Chem.BondStereo.values[tag])
    Chem.SetDoubleBondNeighborDirections(out)
    Chem.AssignStereochemistry(out, force=True, cleanIt=True)
    return out


def chemprop():
    from chemprop.featurizers import SimpleMoleculeMolGraphFeaturizer
    from rdkit import Chem

    feat = SimpleMoleculeMolGraphFeaturizer()
    assert metadata.version("chemprop") == "2.3.1"
    obs = {}
    for j, r in enumerate(records_b()):
        m = Chem.MolFromSmiles(r["smiles"])
        variants = Chem.MolToRandomSmilesVect(m, 8, randomSeed=137300 + j)
        runs = []
        for s in variants:
            v = Chem.MolFromSmiles(s)
            perm = v.GetSubstructMatch(m, useChirality=True)
            assert len(perm) == v.GetNumAtoms() == m.GetNumAtoms() and Chem.MolToSmiles(
                v
            ) == Chem.MolToSmiles(m)
            g = feat(v)
            decoded = reconstruct_chemprop(g, feat)
            idx_ok = all(
                a.GetAtomicNum() == b.GetAtomicNum()
                for a, b in zip(v.GetAtoms(), decoded.GetAtoms(), strict=True)
            )
            idx_ok = idx_ok and [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in v.GetBonds()] == [
                (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in decoded.GetBonds()
            ]
            record = identity(m, decoded, index=idx_ok)
            flips = sum(
                m.GetAtomWithIdx(i).GetChiralTag() != v.GetAtomWithIdx(n).GetChiralTag()
                for i, n in enumerate(perm)
            )
            runs.append(
                dict(
                    random_smiles=s,
                    source_to_row=list(perm),
                    raw_tetra_tag_differences=flips,
                    features_sha256=hbytes(g.V.tobytes() + g.E.tobytes() + g.edge_index.tobytes()),
                    **record,
                )
            )
        obs[r["name"]] = dict(
            check=joint(runs),
            status="accepted",
            encodings=runs,
            distinct=len(set(variants)),
            any_raw_tag_change=any(v["raw_tetra_tag_differences"] for v in runs),
        )
    dump(WORK / "chemprop.json", dict(versions=versions("chemprop", "rdkit", "numpy", "torch"), rows=obs))


def ase_seam():
    import numpy as np
    from ase import Atoms

    obs = {}
    gs = load(GEOM)["structures"]
    for r in records_b():
        g = gs[r["name"]]
        z, x, _ = system(g, 0)
        a = Atoms(numbers=z, positions=x)

        def score(at):
            q = int(at.info.get("charge", 0))
            mult = int(at.info.get("spin", 1))
            ne = int(sum(at.numbers) - q)
            ok = q == r["charge"] and mult == r["multiplicity"] and (ne + mult) % 2 == 1
            index = np.array_equal(at.positions, x) and np.array_equal(at.numbers, z)
            return dict(
                status="accepted",
                charge=q,
                multiplicity=mult,
                electrons=ne,
                info=dict(at.info),
                check=vector(False, False, ok, False if json.loads(r["stereo"]) else None, index, None),
            )

        default = score(a)
        a.info.update(charge=r["charge"], spin=r["multiplicity"])
        obs[r["name"]] = {**default, "explicit": score(a)}
    dump(WORK / "ase.json", dict(versions=versions("ase", "numpy"), rows=obs))


def read_sdf(block):
    from rdkit import Chem

    mols = list(
        Chem.ForwardSDMolSupplier(
            io.BytesIO(block.encode()), sanitize=True, removeHs=False, strictParsing=True
        )
    )
    if len(mols) != 1 or mols[0] is None:
        raise ValueError("SDF sanitization or record count failed")
    m = mols[0]
    if any(a.HasValenceViolation() for a in m.GetAtoms()):
        raise ValueError("Valence violation")
    return m


def sdf(m, v3=False):
    from rdkit import Chem

    buf = io.StringIO()
    w = Chem.SDWriter(buf)
    w.SetForceV3000(v3)
    w.write(m)
    w.close()
    block = buf.getvalue()
    assert ("V3000" if v3 else "V2000") in block
    return read_sdf(block)


def annotated(m):
    from rdkit import Chem

    mol = Chem.Mol(m)
    for a in mol.GetAtoms():
        i = a.GetIdx() + 1
        info = Chem.AtomPDBResidueInfo()
        info.SetName((a.GetSymbol() + str(i)).rjust(4))
        info.SetSerialNumber(i)
        info.SetResidueName("LIG")
        info.SetResidueNumber(1)
        info.SetChainId("L")
        info.SetIsHeteroAtom(True)
        a.SetMonomerInfo(info)
    return mol


def pdbqt_raw(path):
    import MDAnalysis as mda
    from rdkit import Chem

    u = mda.Universe(str(path), format="PDBQT")
    lines = []
    for a in u.atoms:
        e = str(a.name)
        if e == "G" and re.fullmatch("G[0-9]+", str(a.type)):
            continue
        assert e in {"C", "H", "O", "N", "P", "S", "Cl", "F"}
        xyz = "".join(f"{x:8.3f}" for x in a.position)
        lines.append(
            f"HETATM{len(lines) + 1:5d} {e:>2s}   UNL A   1    {xyz}  1.00  0.00          {e:>2s}  "
        )
    return Chem.MolFromPDBBlock(
        "\n".join(lines + ["END", ""]), proximityBonding=True, removeHs=False, sanitize=True
    )


def from_meeko(q):
    from meeko import PDBQTMolecule, RDKitMolCreate

    ms = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(q, skip_typing=True, poses_to_read=1))
    if len(ms) != 1 or ms[0] is None:
        raise ValueError("Meeko reported no single template molecule")
    return sdf(ms[0])


def assess(r, ref, operation, *, residue=False, index=None):
    try:
        m = operation()
        if m is None:
            return rejection(r, "RDKit returned no sanitized molecule")
        rec = identity(ref, m, index=index, residue=residue)
        rec["valence_valid"] = not any(a.HasValenceViolation() for a in m.GetAtoms())
        rec["dummy_atoms"] = sum(a.GetAtomicNum() == 0 for a in m.GetAtoms())
        return rec
    except (ValueError, RuntimeError) as exc:
        return rejection(r, type(exc).__name__ + ": " + str(exc).splitlines()[0][:160])


def formats(obabel):
    import warnings

    import prolif as plf
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem

    gs = load(GEOM)["structures"]
    data = {}
    for r in records_b():
        n = r["name"]
        print(n, flush=True)
        m = mol3(r, gs)
        h = Chem.RemoveHs(m)
        obj = {}
        can = Chem.MolToSmiles(h, canonical=True, isomericSmiles=True)
        v = Chem.MolFromSmiles(can)
        order = json.loads(h.GetProp("_smilesAtomOutputOrder"))
        index = all(
            v.GetAtomWithIdx(i).GetAtomicNum() == h.GetAtomWithIdx(j).GetAtomicNum()
            for i, j in enumerate(order)
        )
        obj[1] = assess(r, h, lambda: v, index=index)
        obj[1]["canonical_traversal"] = order
        for row in (3, 4):
            obj[row] = assess(r, m, lambda: sdf(m, row == 4))
        try:
            setups = MoleculePreparation().prepare(Chem.Mol(m))
            assert len(setups) == 1
            q, ok, msg = PDBQTWriterLegacy.write_string(setups[0], add_index_map=True)
            if not ok:
                raise ValueError(msg)
        except (ValueError, RuntimeError) as exc:
            for i in (5, 6, 7):
                obj[i] = rejection(r, "Preparation: " + type(exc).__name__)
        else:
            path = WORK / (n + ".pdbqt")
            path.write_text(q)
            obj[5] = assess(r, m, lambda: from_meeko(q))
            obj[5].update(
                pdbqt_sha256=sha(path), closure_pseudoatoms=len(re.findall(r" G\d+\s*$", q, re.MULTILINE))
            )
            with warnings.catch_warnings(record=True) as caught:
                obj[6] = assess(r, m, lambda: pdbqt_raw(path))
            obj[6]["warning_classes"] = sorted(set(w.category.__name__ for w in caught))
            cmd = subprocess.run(
                [str(obabel), "-ipdbqt", str(path), "-osdf"], capture_output=True, text=True
            )
            if cmd.returncode != 0:
                obj[7] = rejection(r, "Open Babel nonzero exit")
            else:
                obj[7] = assess(r, m, lambda: read_sdf(cmd.stdout))
            obj[7].update(
                exit_code=cmd.returncode,
                warning_count=cmd.stderr.count("Warning"),
                sdf_body_sha256=hbytes("\n".join(cmd.stdout.splitlines()[3:]).encode()),
            )
        source = annotated(m)
        pdb = Chem.MolToPDBBlock(source)
        assert "CONECT" in pdb
        for row, block in (
            (8, pdb),
            (9, "".join(s for s in pdb.splitlines(True) if not s.startswith("CONECT"))),
        ):
            v = Chem.MolFromPDBBlock(block, proximityBonding=True, sanitize=True, removeHs=False)
            rd = assess(r, source, lambda: v, residue=True)
            pl = (
                assess(r, source, lambda: plf.Molecule.from_rdkit(v), residue=True)
                if v is not None
                else rejection(r, "No RDKit input")
            )
            obj[row] = dict(
                status="accepted" if rd["status"] == pl["status"] == "accepted" else "rejected",
                check=joint([rd, pl]),
                rdkit=rd,
                prolif=pl,
                conect=block.count("CONECT"),
            )
        data[n] = obj
    dump(
        WORK / "formats.json",
        dict(
            versions=dict(
                **versions("rdkit", "meeko", "MDAnalysis", "prolif", "networkx"),
                openbabel=subprocess.check_output([str(obabel), "-V"], text=True).strip(),
            ),
            rows=data,
        ),
    )


def sage(gmx):
    import warnings

    import networkx as nx
    import numpy as np
    import openmm as mm
    import openmm.app as app
    from openff.interchange import Interchange
    from openff.toolkit import ForceField, Molecule
    from openff.units import unit as ou
    from openmm import unit

    gs = load(GEOM)["structures"]
    forcefield = ForceField("openff-2.3.0.offxml")
    assert "NAGLCharges" in forcefield.registered_parameter_handlers
    gmxver = subprocess.check_output([str(gmx), "--version"], stderr=subprocess.STDOUT, text=True)
    metadata_run = versions(
        "openff-forcefields",
        "openff-toolkit",
        "openff-interchange",
        "openff-nagl",
        "openff-nagl-models",
        "rdkit",
        "openmm",
        "numpy",
    )
    metadata_run["GROMACS"] = re.search(r"GROMACS version:\s+(\S+)", gmxver)[1]
    results = {}
    for r in records_b():
        name = r["name"]
        print(name, flush=True)
        base = mol3(r, gs)
        mol = Molecule.from_rdkit(base, allow_undefined_stereo=True, hydrogens_are_explicit=True)
        mol.name = "LIG"
        for i, a in enumerate(mol.atoms):
            a.name = a.symbol + str(i + 1)
            a.metadata["residue_name"] = "LIG"
            a.metadata["residue_number"] = "1"
            a.metadata["chain_id"] = "L"
        folder = WORK / ("ic_" + name)
        folder.mkdir(exist_ok=True)
        with warnings.catch_warnings(record=True) as caught:
            ic = Interchange.from_smirnoff(forcefield, [mol])
            ic.box = 6 * np.eye(3) * ou.nanometer
            x = ic.positions.m_as(ou.nanometer)
            assert np.max(abs(x)) < 2.9
            ic.positions = (x + 3) * ou.nanometer
            omsys = ic.to_openmm(combine_nonbonded_forces=True, add_constrained_forces=True)
            omtop = ic.to_openmm_topology()
            ic.to_gromacs(str(folder / "sage"), decimal=8)
        # Independent topology parser and native CPU GROMACS preprocessing.
        gt = app.GromacsTopFile(str(folder / "sage.top"))
        gsys = gt.createSystem(nonbondedMethod=app.NoCutoff)
        mdp = "integrator = md\nnsteps = 0\ndt = 0.001\ncutoff-scheme = Verlet\nrcoulomb = 1\nrvdw = 1\ncoulombtype = Cut-off\ncontinuation = yes\ngen-vel = no\nld-seed = 131131\ngen-seed = 131131\n"
        (folder / "check.mdp").write_text(mdp)
        run = subprocess.run(
            [str(gmx), "grompp", "-f", "check.mdp", "-c", "sage.gro", "-p", "sage.top", "-o", "read.tpr"],
            cwd=folder,
            capture_output=True,
            text=True,
            env={**os.environ, "GMX_MAXBACKUP": "-1"},
        )
        (folder / "read.log").write_text(run.stdout + run.stderr)
        if run.returncode:
            raise RuntimeError((run.stdout + run.stderr)[-1200:])

        def check_top(top, sys):
            atoms = list(top.atoms())
            zz = [a.element.atomic_number for a in atoms]
            check_index = (
                all(
                    a.index == i and a.name == b.name and a.residue.name == "LIG" and int(a.residue.id) == 1
                    for i, (a, b) in enumerate(zip(atoms, mol.atoms, strict=True))
                )
                and zz == gs[name]["Z"]
            )
            nb = next(f for f in sys.getForces() if isinstance(f, mm.NonbondedForce))
            charges = [
                nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                for i in range(len(atoms))
            ]
            q = math.fsum(charges)
            parity = (sum(zz) - round(q)) % 2
            zcheck = abs(q - round(q)) < 1e-5 and round(q) == r["charge"] and parity == r["electrons"] % 2
            ge = nx.Graph()
            for a in atoms:
                if zz[a.index] != 1:
                    ge.add_node(a.index, Z=zz[a.index])
            for b in top.bonds():
                i, j = b[0].index, b[1].index
                if 1 not in (zz[i], zz[j]):
                    order = b.order
                    if str(b.type) == "Aromatic":
                        order = 1.5
                    ge.add_edge(i, j, order=order)
            a, _ = graph(base)
            heavy = nx.is_isomorphic(a, ge, node_match=lambda x, y: x["Z"] == y["Z"])
            order_ok = heavy and nx.is_isomorphic(
                a,
                ge,
                node_match=lambda x, y: x["Z"] == y["Z"],
                edge_match=lambda x, y: x["order"] == y["order"],
            )
            native = nx.Graph()
            for i, atom in enumerate(mol.atoms):
                if atom.atomic_number != 1:
                    native.add_node(i, Z=atom.atomic_number)
            for bond in mol.bonds:
                i, j = bond.atom1_index, bond.atom2_index
                if i in native and j in native:
                    native.add_edge(i, j, order=1.5 if bond.is_aromatic else bond.bond_order)
            native_ok = nx.is_isomorphic(
                native,
                ge,
                node_match=lambda x, y: x["Z"] == y["Z"],
                edge_match=lambda x, y: x["order"] == y["order"],
            )
            # Force topologies have no tetrahedral or alkene stereo annotations.
            stereo = False if json.loads(r["stereo"]) else None
            explicit = sum(getattr(a, "formalCharge", None) is not None for a in atoms)
            return dict(
                check=vector(heavy, order_ok, zcheck, stereo, check_index, None),
                bond_order_vs_openff_input=native_ok,
                reported_heavy_edges=sorted((i, j, d["order"]) for i, j, d in ge.edges(data=True)),
                atoms=len(zz),
                heavy_edges=len(ge.edges),
                edge_orders=Counter(str(e["order"]) for _, _, e in ge.edges(data=True)),
                net_partial_charge=q,
                formal_charge_fields=explicit,
                electron_parity=parity,
                atom_names=[a.name for a in atoms],
                residues=[[a.name, a.id] for a in top.residues()],
                partial_charges=charges,
            )

        om, gm = check_top(omtop, omsys), check_top(gt.topology, gsys)
        results[name] = dict(
            status="accepted",
            check=joint([om, gm]),
            openmm=om,
            gromacs=gm,
            grompp=run.returncode,
            top_sha256=sha(folder / "sage.top"),
            gro_sha256=sha(folder / "sage.gro"),
            max_q_difference=max(abs(x - y) for x, y in zip(om["partial_charges"], gm["partial_charges"])),
            warning_classes=sorted({w.category.__name__ for w in caught}),
        )
        dump(WORK / "sage.json", dict(versions=metadata_run, rows=results))


def fixture_cif(r, gs):
    """Explicitly synthetic schema-only polymer, separated from the free ligand."""
    import gemmi
    from rdkit import Chem

    m = annotated(mol3(r, gs))
    lines = ["SEQRES   1 A    3  GLY GLY GLY"]
    for i in range(3):
        for j, (atom, dx, dy) in enumerate([("N", 0, 0), ("CA", 1.4, 0), ("C", 2.0, 1.4), ("O", 1.4, 2.4)]):
            x = 40 + 3.2 * i + dx
            lines.append(
                f"ATOM  {4 * i + j + 1:5d} {atom:>4s} GLY A{i + 1:4d}    {x:8.3f}{dy:8.3f}{0.0:8.3f}  1.00  0.00          {atom[0]:>2s}  "
            )
    lines.append("TER")
    for i, line in enumerate(t for t in Chem.MolToPDBBlock(m).splitlines() if t.startswith("HETATM")):
        lines.append(line[:6] + f"{i + 13:5d}" + line[11:])
    st = gemmi.read_pdb_string("\n".join(lines + ["END", ""]))
    st.setup_entities()
    st.assign_label_seq_id()
    st.name = "schema"
    b = st.make_mmcif_document().sole_block()
    loop = b.init_loop(
        "_chem_comp_atom.", ["comp_id", "atom_id", "type_symbol", "pdbx_stereo_config", "charge"]
    )
    Chem.AssignStereochemistry(m, force=True, cleanIt=True)
    Chem.AssignCIPLabels(m)

    def atomid(i):
        return m.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip()

    def stereo(x):
        return x.GetProp("_CIPCode") if x.HasProp("_CIPCode") else "N"

    for a in m.GetAtoms():
        loop.add_row(["LIG", atomid(a.GetIdx()), a.GetSymbol(), stereo(a), str(a.GetFormalCharge())])
    loop = b.init_loop(
        "_chem_comp_bond.",
        ["comp_id", "atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag", "pdbx_stereo_config"],
    )
    for e in m.GetBonds():
        v = {1.0: "sing", 1.5: "arom", 2.0: "doub", 3.0: "trip"}[e.GetBondTypeAsDouble()]
        loop.add_row(
            [
                "LIG",
                atomid(e.GetBeginAtomIdx()),
                atomid(e.GetEndAtomIdx()),
                v,
                "Y" if e.GetIsAromatic() else "N",
                stereo(e),
            ]
        )
    return b


def cif_summary(b, lig):
    def get(prefix, fields):
        return [tuple(row) for row in b.find("_" + prefix + ".", fields.split())]

    atoms = get(
        "atom_site",
        "label_asym_id label_seq_id label_comp_id label_atom_id label_alt_id auth_asym_id auth_seq_id type_symbol",
    )
    ligand = [a for a in atoms if a[2] == lig]
    entities = dict(get("entity", "id type"))
    ident = get("atom_site", "label_entity_id label_seq_id")
    # A literal dot (inapplicable) is distinct from '?' (unknown).
    invalid = sum(
        (typ == "polymer" and not i.isdigit()) or (typ == "non-polymer" and i != ".")
        for k, i in ident
        if (typ := entities.get(k)) in ("polymer", "non-polymer")
    )
    edge_rows = get(
        "struct_conn",
        "conn_type_id ptnr1_label_asym_id ptnr1_label_comp_id ptnr1_label_atom_id ptnr1_auth_asym_id ptnr1_auth_seq_id ptnr2_label_asym_id ptnr2_label_comp_id ptnr2_label_atom_id ptnr2_auth_asym_id ptnr2_auth_seq_id",
    )
    cross = [
        (row[0], *sorted((row[1:6], row[6:11])))
        for row in edge_rows
        if row[0] in ("metalc", "covale") and row[1] != row[6]
    ]
    at = {
        a: (z, t)
        for c, a, z, t in get("chem_comp_atom", "comp_id atom_id type_symbol pdbx_stereo_config")
        if c == lig
    }
    bond = [
        (*sorted((a, b)), v, ar, t)
        for c, a, b, v, ar, t in get(
            "chem_comp_bond", "comp_id atom_id_1 atom_id_2 value_order pdbx_aromatic_flag pdbx_stereo_config"
        )
        if c == lig and at[a][0] != "H" and at[b][0] != "H"
    ]
    stereo = sorted(
        [(k, t) for k, (_, t) in at.items() if t in ("R", "S", "r", "s")]
        + [(i + "-" + j, t) for i, j, v, ar, t in bond if t in ("E", "Z")]
    )
    sites = get("atom_site", "label_comp_id type_symbol pdbx_formal_charge")
    site_q = sum(int(t) for c, z, t in sites if c == lig and t not in (".", "?"))
    return dict(
        atoms=atoms,
        ligand=ligand,
        invalid=invalid,
        entities=entities,
        site_q=site_q,
        n_polymer=sum(entities.get(k) == "polymer" for k, i in ident),
        index_sha256=hbytes(json.dumps(atoms).encode()),
        edges=sorted(cross),
        same_entity_edges=len(edge_rows) - len(cross),
        stereo=stereo,
        atom_labels=sorted((a, z) for a, (z, t) in at.items() if z != "H"),
        graph=sorted((i, j) for i, j, *rest in bond),
        order=sorted(v[:4] for v in bond),
    )


def gemmi_seam():
    import gemmi

    gs = load(GEOM)["structures"]
    results = {}
    for r in records_b():
        name = r["name"]
        if name in PDB:
            pid, lig, edge = PDB[name]
            path = PUBLIC / (pid + ".cif")
            assert sha(path) == load(SOURCES)["pdb"][name]["sha256"]
            before = gemmi.cif.read_file(str(path)).sole_block()
        else:
            pid, lig, edge = "schema", "LIG", None
            before = fixture_cif(r, gs)
        mid = gemmi.cif.read_string(before.as_string()).sole_block()
        after = gemmi.make_structure_from_block(mid).make_mmcif_document().sole_block()
        a = cif_summary(before, lig)
        assert a == cif_summary(mid, lig)
        b = cif_summary(gemmi.cif.read_string(after.as_string()).sole_block(), lig)
        assert a["ligand"] and a["graph"] and a["n_polymer"] and a["invalid"] == 0
        assert len(a["atom_labels"]) == sum(v != 1 for v in gs[name]["Z"])
        if edge:
            assert any(t == edge and lig in [p[1], q[1]] for t, p, q in a["edges"])
        if not edge:
            assert a["site_q"] == r["charge"] and len(a["ligand"]) == r["n_atoms"]

        def compare(x):
            g = x["graph"] == a["graph"] and x["atom_labels"] == a["atom_labels"]
            # Only synthetic records have an explicitly supplied all-H charge state.
            q = (
                (
                    x["site_q"] == a["site_q"]
                    and Counter(i[7] for i in a["ligand"]) == Counter(i[7] for i in x["ligand"])
                )
                if not edge
                else None
            )
            return vector(
                g,
                g and x["order"] == a["order"],
                q,
                a["stereo"] == x["stereo"] if a["stereo"] else None,
                a["atoms"] == x["atoms"] and x["invalid"] == 0 and x["n_polymer"] == a["n_polymer"],
                x["edges"] == a["edges"] if edge else None,
            )

        def compact(x):
            return dict(
                ligand_sites=len(x["ligand"]),
                n_polymer_sites=x["n_polymer"],
                invalid_label_seq_id=x["invalid"],
                atom_index_sha256=x["index_sha256"],
                cross_entity_edges=x["edges"],
                typed_heavy_bonds=len(x["order"]),
                component_stereo=x["stereo"],
                site_charge=x["site_q"] if not edge else None,
            )

        results[name] = dict(
            status="accepted",
            source=pid,
            component=lig,
            check=compare(b),
            document_roundtrip=compare(a),
            input=compact(a),
            output=compact(b),
        )
        print(name, results[name]["check"], flush=True)
    dump(WORK / "gemmi.json", dict(versions=versions("gemmi", "rdkit"), rows=results))


COST = OUT / "w13_workload_timings.json"


def workload(path):
    """A matched solvent-free simulation baseline for timing the five probes."""
    import numpy as np
    import torch
    from ase import Atoms, units
    from ase.md.velocitydistribution import Stationary, thermalize_momenta
    from ase.md.verlet import VelocityVerlet

    plan = frozen()
    assert torch.cuda.device_count() == 1
    check_weights("off", path)
    torch.set_float32_matmul_precision("highest")
    calc, m = setup_mace("off", path, torch.float32)
    gs = load(GEOM)["structures"]
    cases = {}
    for j, n in enumerate(A_NAMES):
        seed = 134800 + j
        z, x, h = system(gs[n], 0)
        p = next(
            v for v in plan["cells"] if (v["id"], v["model"], v["regime"]) == (n + "-0", "off", "fp32_raw")
        )
        a = Atoms(numbers=z, positions=x)
        a.calc = calc

        def call():
            torch.cuda.synchronize()
            tic = time.perf_counter_ns()
            calc.calculate(a, ["energy", "forces"])
            torch.cuda.synchronize()
            return time.perf_counter_ns() - tic

        for _ in range(5):
            call()
        t = [call() for _ in range(21)]
        rng = np.random.default_rng(seed)
        thermalize_momenta(a, temperature_K=300, exact_temperature=True, rng=rng)
        Stationary(a)
        dyn = VelocityVerlet(a, 0.25 * units.fs, logfile=None)
        f = a.get_forces()
        trace = []
        for step in range(101):
            torch.cuda.synchronize()
            tic = time.perf_counter_ns()
            if step:
                f = dyn.step(f)
            raw = float(a.get_potential_energy())
            fixed = p["E0_eV"] + float(calc.results["node_energy"].sum(dtype=np.float64))
            kin = float(a.get_kinetic_energy())
            torch.cuda.synchronize()
            elapsed = time.perf_counter_ns() - tic
            trace.append(
                dict(
                    step=step,
                    time_fs=step * 0.25,
                    raw_potential_eV=raw,
                    potential_eV=fixed,
                    kinetic_eV=kin,
                    total_eV=fixed + kin,
                    wall_ns=elapsed if step else 0,
                )
            )
        cases[n] = dict(
            seed=seed,
            sha256=h,
            n_atoms=len(z),
            inference_ns=t,
            nve_total_ns=sum(u["wall_ns"] for u in trace),
            nve_steps=100,
            trace=trace,
            end_A=a.positions.tolist(),
        )
        print(n, statistics.median(t) / 1.0e6, cases[n]["nve_total_ns"] / 1.0e6, flush=True)
    dump(
        COST,
        dict(
            versions=versions("torch", "mace-torch", "ase", "numpy"),
            device=torch.cuda.get_device_name(),
            reference="MACE-OFF23 small, FP32 eager ASE energy + forces, 5 warmups then 21 synchronized uncached calls. 100 Velocity Verlet steps from frozen dry geometry, 0.25 fs, 300 K initial, no thermostat. E0 plus node interactions summed in FP64 for the NVE trace. Timings only.",
            cases=cases,
        ),
    )


DIAGNOSTIC = OUT / "w13_error_decomposition.json"


def stress(path):
    """Post hoc isolated checks of the largest finite bfloat16 deviations."""
    import numpy as np
    import torch
    from ase import Atoms

    plan = frozen()
    assert torch.cuda.device_count() == 1
    check_weights("omol", path)
    torch.set_float32_matmul_precision("highest")
    gs = load(GEOM)["structures"]
    cases = {s["id"]: s for s in plan["systems"]}
    large = sorted(
        [
            r
            for r in rows(DIAGRAM)
            if r["model"] == "omol" and r["regime"] == "bf16_raw" and r["cohort"] == "ladder"
        ],
        key=lambda r: -float(r["abs_error_kcal_mol"]),
    )[:3]
    ids = [r["id"] for r in large] + [r["drug"] + "-0" for r in large]
    output = defaultdict(dict)
    for mode in ("fp32_raw", "bf16_raw"):
        runner, meta = mace_evaluator("omol", path, mode)
        for i in dict.fromkeys(ids):
            s = cases[i]
            r = next(c for c in plan["cells"] if (c["id"], c["model"], c["regime"]) == (i, "omol", mode))
            z, x, h = system(gs[s["name"]], s["waters"])
            a = Atoms(numbers=z, positions=x)
            a.info = dict(charge=0, spin=1)
            obs = []
            for j in range(3):
                obs.append(runner(a, r))
            output[i][mode] = obs
            if mode == "fp32_raw":
                # Keep the original neighbor graph. Quantize only the position tensor.
                xr = torch.as_tensor(x).float().bfloat16().double().numpy()
                output[i]["max_position_quantization_A"] = float(np.abs(xr - x).max())
                output[i]["rounded_coordinate_fp32"] = runner(a, {**r, "diagnostic_quantize_xyz": True})
            print(i, mode, [float(x["terms_eV"]["interaction"]) for x in obs], flush=True)
        del runner
    dump(WORK / "stress.json", output)


PROBE_RAW = OUT / "w13_probe_trials.json"


def mdp_fields(s):
    values = {}
    for line in s.splitlines():
        item = line.split(";", 1)[0].strip()
        if not item:
            continue
        key, value = [v.strip().lower() for v in item.split("=", 1)]
        key = key.replace("_", "-")
        if key in values:
            raise ValueError("Duplicate MDP key")
        values[key] = value
    return values


def chemical_signature(smiles):
    from rdkit import Chem

    m = Chem.MolFromSmiles(smiles)
    tags = stereo_counts(m)
    q = Chem.GetFormalCharge(m)
    ne = sum(a.GetAtomicNum() + a.GetTotalNumHs() for a in m.GetAtoms()) - q
    # Canonical isomeric serialization covers connectivity, bond orders and mapped stereo.
    return (Chem.MolToSmiles(m, canonical=True, isomericSmiles=True), tags, q, ne % 2)


def value_seed(name):
    return int.from_bytes(hashlib.sha256(("W13:1361:" + name).encode()).digest()[:8], "little")


def probe_inputs():
    import xml.etree.ElementTree as et

    import gemmi
    import numpy as np
    import openmm.app

    source = Path(openmm.app.__file__).parent / "data" / "amber19" / "protein.ff19SB.xml"
    maps = et.parse(source).getroot().findall("CMAPTorsionForce/Map")
    grid = np.fromstring(maps[0].text, sep=" ", dtype="<f8").reshape(24, 24)
    mdp = (WORK / "ic_Apixaban" / "sage_pointenergy.mdp").read_text()
    gs = load(GEOM)["structures"]
    costs = load(COST)["cases"]
    plan = load(PRE)
    info = []
    reference = {}
    for r in load(SOURCES)["A"]:
        name = r["name"]
        v = costs[name]
        z, x, h = system(gs[name], 0)
        assert h == v["sha256"]
        y = np.array(v["end_A"])
        m = mol3(r, gs)
        bonds = np.array([(e.GetBeginAtomIdx(), e.GetEndAtomIdx()) for e in m.GetBonds()])
        ring = np.unique([b for cycle in m.GetRingInfo().BondRings() for b in cycle])
        assert len(ring) > 0
        lengths = np.linalg.norm(x[bonds[:, 0]] - x[bonds[:, 1]], axis=1)
        energy = np.array([item["total_eV"] for item in v["trace"]])
        t = np.array([item["time_fs"] for item in v["trace"]])
        raw = fixture_cif(r, gs).as_string()
        block = gemmi.cif.read_string(raw).sole_block()
        mask = tuple(v == "LIG" for v in block.find_values("_atom_site.label_comp_id"))
        assert sum(mask) == len(z)
        p = next(
            c
            for c in plan["cells"]
            if (c["model"], c["regime"], c["id"]) == ("off", "fp32_raw", name + "-0")
        )
        seed = value_seed(r["inchi_key"])
        item = dict(
            name=name,
            smiles=r["smiles"],
            key=r["inchi_key"],
            N=len(z),
            bonds=bonds,
            ring=ring,
            expected=(r["smiles"], json.loads(r["stereo"]), r["charge"], r["electrons"] % 2),
            lengths=lengths,
            positions=y,
            t=t,
            e=energy,
            E0=p["E0_eV"],
            margin=1.0,
            cif=raw,
            mask=mask,
            grid=grid,
            grid_sha=hbytes(grid.tobytes()),
            mdp=mdp,
            mdp_ref=mdp_fields(mdp),
            draw=int(np.random.default_rng(seed).integers(2**31)),
            inference=statistics.median(v["inference_ns"]),
            nve=v["nve_total_ns"],
            nve_warm=100 * statistics.median(ev["wall_ns"] for ev in v["trace"][1:]),
        )
        reference[name] = dict(
            atoms=len(z),
            bonds=len(bonds),
            ring_bonds=len(ring),
            mmcif_sha256=hbytes(raw.encode()),
            seed=seed,
            prng_draw=item["draw"],
        )
        info.append(item)
    return info, dict(
        molecules=reference,
        ff19SB_xml_sha256=sha(source),
        grid_index=0,
        grid_sha256=hbytes(grid.tobytes()),
        pointenergy_mdp=mdp,
        scope="Components are a synthetic audit bundle. The force-field metadata fixtures are independent of the dry NVE simulation.",
    )


def bench_probes():
    import random

    import gemmi
    import numpy as np

    info, inputs = probe_inputs()

    def chem(a):
        return chemical_signature(a["smiles"]) == a["expected"]

    def phys(a):
        i, j = a["bonds"].T
        x = a["positions"]
        dist = np.linalg.norm(x[i] - x[j], axis=1)
        delta = abs(dist / a["lengths"] - 1)
        ring = delta[a["ring"]]
        t = a["t"] - a["t"].mean()
        slope = float(t @ (a["e"] - a["e"].mean()) / (t @ t)) * KCAL * 1000 / a["N"]
        return bool(
            np.max(delta) < 0.30 and np.max(ring) < 0.20 and math.isfinite(slope) and abs(slope) < 1.0
        )

    def num(a):
        total = a["E0"]
        mean = abs(total) * KCAL / a["N"]
        ncrit = (1 << 23) / mean
        ulp = spacing(total, 23) * KCAL
        return bool(a["N"] <= ncrit and 0.5 * ulp <= a["margin"])

    def meta(a):
        b = gemmi.cif.read_string(a["cif"]).sole_block()
        sites = b.find("_atom_site.", ["label_comp_id", "label_seq_id", "label_atom_id"])
        ids = [(row[0], row[1], row[2]) for row in sites]
        mask = tuple(c == "LIG" for c, i, n in ids)
        valid = all(i == "." if c == "LIG" else i.isdigit() for c, i, n in ids)
        grid = a["grid"]
        ok = grid.shape == (24, 24) and np.isfinite(grid).all() and hbytes(grid.tobytes()) == a["grid_sha"]
        mdp = mdp_fields(a["mdp"])
        return bool(
            valid
            and mask == a["mask"]
            and sum(mask) == a["N"]
            and len(ids) == len(set(ids))
            and ok
            and mdp == a["mdp_ref"]
            and float(mdp["rvdw-switch"]) < float(mdp["rvdw"])
        )

    def det(a):
        expected = info[a["manifest_idx"] % len(info)]["key"]
        seed = value_seed(a["key"])
        draw = int(np.random.default_rng(seed).integers(2**31))
        return a["key"] == expected and draw == a["draw"]

    probes = dict(Phi_chem=chem, Phi_phys=phys, Phi_num=num, Phi_meta=meta, Phi_det=det)

    def batch(n, offset):
        return [dict(info[i % len(info)], manifest_idx=i) for i in range(offset, offset + n)]

    sample = batch(1, 0)[0]
    assert all(f(sample) for f in probes.values())
    # Include nontrivial negative checks for each component before starting the clock.
    flip = sample["positions"].copy()
    flip[sample["bonds"][sample["ring"][0]][0]] += 3
    bad_grid = sample["grid"].copy()
    bad_grid[0, 0] += 1
    mutants = [
        ("chem_graph", chem, dict(smiles="C")),
        (
            "chem_stereo",
            chem,
            dict(
                smiles=sample["smiles"].replace("@@", "@")
                if "@@" in sample["smiles"]
                else sample["smiles"].replace("@", "@@")
            ),
        ),
        ("charge", chem, dict(smiles="[NH4+]")),
        ("ring", phys, dict(positions=flip)),
        ("slope", phys, dict(e=sample["e"] + sample["t"])),
        ("margin", num, dict(margin=0.0)),
        ("ncrit", num, dict(E0=1.0e9)),
        ("mask", meta, dict(mask=sample["mask"][::-1])),
        ("grid", meta, dict(grid=bad_grid)),
        ("mdp", meta, dict(mdp=sample["mdp"].replace("0.12", "0.15"))),
        ("manifest", det, dict(manifest_idx=1)),
        ("rng", det, dict(draw=-1)),
    ]
    b = gemmi.cif.read_string(sample["cif"]).sole_block()
    ids = b.find_values("_atom_site.label_seq_id")
    ids[len(ids) - 1] = "1"
    mutants.append(("schema", meta, dict(cif=b.as_string())))
    controls = {key: not f({**sample, **edit}) for key, f, edit in mutants}
    assert all(controls.values()), controls
    for f in probes.values():
        assert all(f(x) for x in batch(6, 0)), f.__name__

    def all_five(a):
        return sum(f(a) for f in probes.values()) == 5

    jobs = {**probes, "all_five": all_five}
    rng = random.Random(134140)
    tests = list(itertools.product((1, 10, 100, 1000), jobs))
    trials = []
    for rep in range(11):
        rng.shuffle(tests)
        for n, k in tests:
            items = batch(n, rep)
            f = jobs[k]
            start = time.perf_counter_ns()
            ok = sum(f(x) for x in items)
            elapsed = time.perf_counter_ns() - start
            assert ok == n
            trials.append(
                dict(
                    N=n,
                    probe=k,
                    replicate=rep,
                    wall_ns=elapsed,
                    passed=ok,
                    inference_ns=sum(x["inference"] for x in items),
                    simulation_ns=sum(x["nve"] for x in items),
                    warm_simulation_ns=sum(x["nve_warm"] for x in items),
                )
            )
        print("Probe block", rep + 1, flush=True)
    cpu = "unknown"
    if Path("/proc/cpuinfo").is_file():
        cpu = re.search(r"model name\s*:\s*(.+)", Path("/proc/cpuinfo").read_text())[1]
    dump(
        PROBE_RAW,
        dict(
            cpu=cpu,
            threads={
                k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
            },
            versions=versions("rdkit", "gemmi", "numpy", "openmm"),
            workload_sha256=sha(COST),
            inputs=inputs,
            negative_controls_detected=controls,
            order_seed=134140,
            trials=trials,
        ),
    )
    probe_summary()


def probe_summary():
    import numpy as np

    raw = load(PROBE_RAW)
    assert sha(COST) == raw["workload_sha256"]
    result = []
    for n in (1, 10, 100, 1000):
        for k in ("Phi_chem", "Phi_phys", "Phi_num", "Phi_meta", "Phi_det", "all_five"):
            trial = [r for r in raw["trials"] if r["N"] == n and r["probe"] == k]
            assert len(trial) == 11
            t = np.asarray([r["wall_ns"] for r in trial], dtype=float)
            q1, med, q3 = np.percentile(t, [25, 50, 75])
            out = dict(
                N=n,
                probe=k,
                repeats=len(t),
                median_ms_molecule=med / (1e6 * n),
                Q1_ms_molecule=q1 / (1e6 * n),
                Q3_ms_molecule=q3 / (1e6 * n),
                IQR_ms_molecule=(q3 - q1) / (1e6 * n),
                median_total_s=med / 1e9,
                Q1_total_s=q1 / 1e9,
                Q3_total_s=q3 / 1e9,
                IQR_total_s=(q3 - q1) / 1e9,
            )
            for col in ("inference", "simulation", "warm_simulation"):
                den = np.array([r[col + "_ns"] for r in trial])
                ratio = 100 * t / den
                out[col + "_median_baseline_s"] = float(np.median(den)) / 1e9
                out[col + "_overhead_pct"] = float(np.median(ratio))
                out[col + "_Q3_pct"] = float(np.percentile(ratio, 75))
                out[col + "_under_1pct"] = bool(np.median(ratio) < 1)
            result.append(out)
    table(PROBES, result)
    print(
        [
            (
                r["N"],
                r["probe"],
                round(r["median_ms_molecule"], 4),
                round(r["inference_overhead_pct"], 3),
                round(r["simulation_overhead_pct"], 3),
            )
            for r in result
            if r["N"] == 1000
        ]
    )


def decomposition():
    """Secondary readout isolation without relabelling a primary cell."""
    raw = load(OBS)
    obs = {(r["model"], r["id"], r["regime"]): r["observations"][0] for r in raw["records"]}
    series = []
    for r in rows(DIAGRAM):
        m, i, reg = r["model"], r["id"], r["regime"]
        if m == "aim" or not reg.endswith("_raw"):
            continue
        v = obs[m, i, reg]
        full = v["full_readout_eV"]
        ref = float(r["E_fp64_eV"])
        err = (v["energy_eV"] - ref) * KCAL
        before = (full - ref) * KCAL
        readout = (v["energy_eV"] - full) * KCAL
        assert math.isclose(err, readout + before, abs_tol=1.0e-10, rel_tol=1.0e-12)
        series.append(
            dict(
                id=i,
                model=m,
                regime=reg,
                group=r["cohort"],
                N=int(r["n_atoms"]),
                full_node_readout_eV=full,
                internal_kcal_mol=before,
                readout_kcal_mol=readout,
                total_kcal_mol=err,
            )
        )
    result = {}
    for m, reg in itertools.product(["mp", "off", "omol"], ["fp32_raw", "bf16_raw"]):
        v = [s for s in series if s["model"] == m and s["regime"] == reg and s["group"] == "ladder"]
        result[m + "/" + reg] = dict(
            n=len(v),
            raw_gt_1=sum(abs(s["total_kcal_mol"]) > 1 for s in v),
            same_forward_wide_gt_1=sum(abs(s["internal_kcal_mol"]) > 1 for s in v),
            max_abs_wide_kcal_mol=max(abs(s["internal_kcal_mol"]) for s in v),
            smallest_breaching_N=min((s["N"] for s in v if abs(s["total_kcal_mol"]) > 1), default=None),
            max_abs_readout_gap_kcal_mol=max(abs(s["readout_kcal_mol"]) for s in v),
        )
    tests = load(WORK / "stress.json")
    for i, s in tests.items():
        edges = {
            v["n_directed_edges"] for v in s["bf16_raw"] + s["fp32_raw"] + [s["rounded_coordinate_fp32"]]
        }
        assert len(edges) == 1
    data = [
        r
        for r in rows(DIAGRAM)
        if r["cohort"] == "ladder" and not r["regime"].endswith("_default") and r["regime"] != "fp64"
    ]
    metrics = {}
    for name in A_NAMES:
        group = [v for v in data if v["drug"] != name]
        metrics[name] = confusion((r["observed_1.0"] == "BREACH", r["ncrit_1.0"] == "BREACH") for r in group)
    dump(
        DIAGNOSTIC,
        dict(
            stage="Secondary diagnostics, all primary observations retained.",
            signed_identity="Total = (returned - same-forward wide) + (same-forward wide - FP64). Wide combines original checkpoint E0 and per-node interaction and, for OMOL, embedding terms. Upstream differences include all input, weight, operation and representation changes.",
            stress_scope="Three largest OMOL BF16 primary deviations and corresponding dry drugs. Three true BF16 repeats and three FP32 repeats. Additional FP32 run with only positions rounded through BF16 at fixed graph. No causal attribution to an individual kernel.",
            primary_ladder=result,
            leave_one_drug_out_1=metrics,
            stress=tests,
            records=series,
        ),
    )
    print(result)


def kn(values):
    v = [x for x in values if x is not None]
    assert all(type(x) == bool for x in v)
    return f"{sum(v)}/{len(v)}" if v else "N/A"


def matrix_for(records):
    table_rows = []
    for i, title in enumerate(TRANSITIONS, 1):
        entries = [r["transitions"][str(i)] for r in records]
        assert len(entries) == 25
        table_rows.append(dict(transition=title, **{k: kn(v["check"][k] for v in entries) for k in FIELDS}))
    return table_rows


def cross_summary():
    bundle = {n: load(WORK / (n + ".json")) for n in ("formats", "chemprop", "gemmi", "ase", "sage")}
    details = []
    for r in records_b():
        name = r["name"]
        obj = bundle["formats"]["rows"][name]
        for row, src in [(2, "chemprop"), (10, "gemmi"), (11, "ase"), (12, "sage")]:
            obj[str(row)] = bundle[src]["rows"][name]
        assert len(obj) == 12
        transitions = {str(i): obj[str(i)] for i in range(1, 13)}
        details.append(dict(name=name, cid=r["cid"], inchi_key=r["inchi_key"], transitions=transitions))
    matrix = matrix_for(details)
    table(MATRIX, matrix)

    def select(row):
        return [r["transitions"][str(row)] for r in details]

    def summarize(v):
        return {f: kn(x[f] for x in v) for f in FIELDS}

    alternate = {}
    for row, method in (
        (8, "rdkit"),
        (8, "prolif"),
        (9, "rdkit"),
        (9, "prolif"),
        (11, "explicit"),
        (12, "openmm"),
        (12, "gromacs"),
    ):
        alternate[f"{row}/{method}"] = summarize([x[method]["check"] for x in select(row)])
    alternate["10/document"] = summarize([x["document_roundtrip"] for x in select(10)])
    for k in ("openmm", "gromacs"):
        alternate["12/" + k + "/bond_order_vs_OpenFF_aromaticity"] = kn(
            x[k]["bond_order_vs_openff_input"] for x in select(12)
        )
    strict = {}
    for i in (1, 3, 4, 5, 6, 7, 8, 9):
        entries = [x["rdkit"] if i in (8, 9) else x for x in select(i)]
        strict[str(i)] = dict(
            identical_radical_count_and_net_parity=kn(
                x.get("strict_charge_radicals", False) for x in entries
            ),
            identical_mapped_stereo_with_no_additions=kn(
                x.get("strict_stereo", x["check"]["StereoCIP"]) for x in entries
            ),
            no_change_in_electron_or_radical_count=kn(
                x.get("exact_electron_and_radical_count", False) for x in entries
            ),
        )
    statuses = {}
    for i in range(1, 13):
        recs = select(i)
        for r in recs:
            assert list(r["check"]) == FIELDS
        statuses[str(i)] = dict(
            counts=Counter(x["status"] for x in recs),
            among_accepted=summarize([x["check"] for x in recs if x["status"] == "accepted"]),
            failures={
                k: [rec["name"] for rec, x in zip(details, recs) if x["check"][k] is False] for k in FIELDS
            },
        )
    groups = Counter(r["state"] for r in records_b())
    dump(
        AUDIT,
        dict(
            schema="W13.B.1",
            panel_sha256=sha(PANEL),
            matrix_sha256=sha(MATRIX),
            geometries_sha256=sha(GEOM),
            versions={n: v["versions"] for n, v in bundle.items()},
            states=groups,
            ligands=25,
            rules=dict(
                unit="One vote per applicable ligand. Explicit rejections count against the attempted denominator. Null means N/A. Paired routes must both pass. No docking or biological efficacy claim.",
                HeavyGraph="Element-labelled heavy graph isomorphism. An untyped or missing internal graph is not recoverable by the record alone. No external component dictionary.",
                BondOrder="Exact order with source aromatic labels. OpenFF aromaticity is separately compared as a localization control.",
                ChargeSpin="Net formal charge and electron parity plus radical parity for molecules. Missing ASE fields interpreted as neutral singlet. Engine net is reconstructed from partial charges within 1e-5 e of an integer and electron parity from atom types. No direct spin measurement. Deposited structures without a complete charged H state are N/A.",
                StereoCIP="Every specified input R/S, r/s and E/Z must be mapped correctly. Unmarked inputs are N/A. Extra labels and radical counts are also scored with the stricter inventory test.",
                AtomResidueIndex="SMILES traversal and tensor order within each serialization, heavy element/order and coordinates within 0.0006 A per component for coordinate round trips, PDB identities, mmCIF atom and sequence keys, ASE array order, and topology particle names/residue IDs.",
                CrossEntityEdge="All deposited inter-entity covalent and coordination partners and edge kinds, including cofactor contacts. Four deposited complexes applicable.",
                form="RDKit explicit H for coordinate serialization. Meeko adds index map and merged nonpolar H. Raw parser uses MDAnalysis element and positions, removes closure ghosts, then RDKit proximity bonding. Open Babel SDF undergoes strict sanitization without template repair.",
                structure="Gemmi Structure regeneration versus document-level control. Four deposited bound forms with native chemistry dictionaries. Twenty-one synthetic tri-glycine contexts are schema-only controls with supplied ligand dictionaries.",
                engines="Sage 2.3.0 NAGL charges, OpenMM topology/System and GROMACS topology parsed with OpenMM, independently preprocessed by native grompp at zero steps. Engine topology alone contains no stereo assignment.",
            ),
            matrix=matrix,
            transitions={str(i): name for i, name in enumerate(TRANSITIONS, 1)},
            status_by_row=statuses,
            additional_checks=alternate,
            strict_inventory_checks=strict,
            chemprop=dict(
                randomizations=8,
                n_encodings=sum(len(x["encodings"]) for x in select(2)),
                ligands_with_changed_raw_tags=sum(x["any_raw_tag_change"] for x in select(2)),
                encodings_with_changed_raw_tags=sum(
                    bool(o["raw_tetra_tag_differences"]) for x in select(2) for o in x["encodings"]
                ),
                method="Decode ordered V, E and edge_index. Restore bonds in edge-pair order and reassign CIP. No original graph passed into decoder. Raw tag changes are a separate metric.",
            ),
            grompp_success=sum(x["grompp"] == 0 for x in select(12)),
            records=details,
        ),
    )
    print(MATRIX.read_text())
    print(alternate)


def ranked(xs):
    order = sorted(range(len(xs)), key=xs.__getitem__)
    result = [None] * len(xs)
    cursor = 1
    for _, g in itertools.groupby(order, key=xs.__getitem__):
        group = list(g)
        for i in group:
            result[i] = cursor + (len(group) - 1) / 2
        cursor += len(group)
    return result


def verify_energy():
    """Independent standard-library replay, including unrounded geometry bytes."""
    import struct

    p = load(PRE)
    a = load(ADDENDUM)
    summary = load(SUMMARY)
    validated = load(OUT / "w13_preregistration_receipt.json")
    assert sha(PRE) == summary["frozen_sha256"] == a["parent_sha256"] == validated["sha256"]
    assert sha(ADDENDUM) == summary["native_control_sha256"] == validated["native_control_sha256"]
    assert all(sha(OUT / f) == d for f, d in p["input_sha256"].items())
    assert sha(DIAGRAM) == summary["diagram_sha256"] and sha(OBS) == summary["observations_sha256"]
    assert p["created_utc"] < a["created_utc"] < validated["paired_run"] < summary["first_forward_start_utc"]
    frozen_rows = {(r["id"], r["model"], r["regime"]): r for r in p["cells"] + a["cells"]}
    obs = load(OBS)
    record = {(r["id"], r["model"], r["regime"]): r for r in obs["records"]}
    assert len(record) == len(obs["records"])
    assert (
        min(v["start_utc"] for r in record.values() for v in r["observations"])
        == summary["first_forward_start_utc"]
    )
    assert sum(len(r["observations"]) for r in record.values()) == summary["forward_calls"]
    for env in obs["environments"]:
        assert env["checkpoint"] == WEIGHTS[env["model"]]
        assert env["preregistration"] == sha(PRE) and env["addendum"] == sha(ADDENDUM)
    gs = load(GEOM)["structures"]
    cases = {s["id"]: s for s in p["systems"]}
    assert len(cases) == 67 and len(frozen_rows) == 1007
    co = load(SOURCES)
    assert set(s["n_atoms"] for s in cases.values()).isdisjoint(co["exclusions"]["excluded_N"])
    assert len({s["n_atoms"] for s in cases.values() if s["group"] != "atomic_control"}) == 62
    for n in A_NAMES:
        assert sum(s["group"] == "ladder" and s["name"] == n for s in cases.values()) == 8
    for i, s in cases.items():
        g = gs[s["name"]]
        z = g["Z"] + [8, 1, 1] * s["waters"]
        x = g["solute_A"] + g.get("waters_A", [])[: 3 * s["waters"]]
        assert len(z) == len(x) == s["n_atoms"]
        assert Counter(map(str, z)) == s["composition_Z"]
        assert (
            hbytes(struct.pack(f"<{len(z)}i", *z) + b"".join(struct.pack("<ddd", *v) for v in x))
            == s["geometry_sha256"]
        )
    used = set()
    data = rows(DIAGRAM)
    assert len(data) == len(frozen_rows) == len({(r["id"], r["model"], r["regime"]) for r in data})
    for x in data:
        i, k, reg = x["id"], x["model"], x["regime"]
        pred = frozen_rows[i, k, reg]
        s = cases[i]
        n = s["n_atoms"]
        e0 = math.fsum(
            p["checkpoints"][k]["atomic_eV"][a] for a, v in s["composition_Z"].items() for _ in range(v)
        )
        assert e0 == pred["E0_eV"] == float(x["E0_eV"])
        assert n == pred["n_atoms"] == int(x["n_atoms"]) and x["cohort"] == s["group"]
        assert x["drug"] == s["name"] and int(x["waters"]) == s["waters"]
        b = BITS[pred["precision"]]
        assert pred["prediction"] == projection(e0, n, pred["precision"])
        assert float(x["ULP_pred_kcal_mol"]) == 2.0 ** (math.floor(math.log2(abs(e0))) - b) * KCAL
        source = i, k, ("fp32_raw" if reg == "fp32_readout64" else reg)
        used.add(source)
        series = record[source]["observations"]
        assert record[source]["geometry_sha256"] == s["geometry_sha256"] == x["geometry_sha256"]
        ref = record[i, k, "fp64"]["observations"][0]["energy_eV"]
        energies = [v["full_readout_eV" if reg == "fp32_readout64" else "energy_eV"] for v in series]
        if k != "aim":
            for v in series:
                assert math.fsum([e0, *v["terms_eV"].values()]) == v["full_readout_eV"]
                assert (k == "omol") == ("embedding" in v["terms_eV"])
        errors = [abs(e - ref) * KCAL for e in energies]
        assert float(x["E_fp64_eV"]) == ref and float(x["E_test_eV"]) == energies[0]
        assert float(x["abs_error_kcal_mol"]) == errors[0] and float(
            x["median_abs_error"]
        ) == statistics.median(errors)
        assert float(x["min_abs_error"]) == min(errors) and float(x["max_abs_error"]) == max(errors)
        assert int(x["replicates"]) == len(series)
        for e in EPS:
            tag = str(e)
            assert x["ncrit_" + tag] == label(abs(e0) * KCAL > (1 << b) * e)
            assert x["observed_" + tag] == label(errors[0] > e)
            assert all(x[pol + "_" + tag] == v for pol, v in pred["prediction"]["labels"][tag].items())
            assert x["compute_ncrit_" + tag] == pred["compute_only_labels"][tag]["ncrit"]
    assert used == set(record)
    for name, group in (("primary", "ladder"), ("bracket", "bracket"), ("atomic_control", "atomic_control")):
        subset = [
            r
            for r in data
            if r["cohort"] == group and r["regime"] != "fp64" and not r["regime"].endswith("_default")
        ]
        metrics = summary[name]["all"]
        assert len(subset) == metrics["n"]
        for eps in EPS:
            t = str(eps)
            for policy in ("ncrit", "half_ulp", "full_ulp", "half_ncrit", "twice_ulp", "compute_ncrit"):
                c = confusion(
                    (float(r["abs_error_kcal_mol"]) > eps, r[policy + "_" + t] == "BREACH") for r in subset
                )
                assert c == metrics["classification"][t][policy]
        x, y = ([float(r[k]) for r in subset] for k in ("ULP_pred_kcal_mol", "abs_error_kcal_mol"))
        if name == "primary":
            assert len(x) == 480 and max(x) / min(x) > 1.0e4
        for scale in ("linear", "log10"):
            if scale == "log10":
                pairs = [(math.log10(u), math.log10(v)) for u, v in zip(x, y) if u > 0 and v > 0]
                x, y = zip(*pairs)
            values = metrics["correlation"][scale]
            assert math.isclose(
                statistics.correlation(ranked(x), ranked(y)), values["spearman_rho"], abs_tol=1e-12
            )
            assert math.isclose(statistics.correlation(x, y) ** 2, values["R2_pearson"], abs_tol=1e-12)
    print("A verified:", len(data), "cells,", summary["forward_calls"], "recorded forwards")


def verify_seams():
    co = load(SOURCES)
    a = load(AUDIT)
    panel = rows(PANEL)
    assert len(panel) == len(a["records"]) == 25 and len(co["A"]) == 6
    assert a["panel_sha256"] == sha(PANEL) and a["matrix_sha256"] == sha(MATRIX)
    assert a["geometries_sha256"] == sha(GEOM)
    assert [v["name"] for v in panel] == [v["name"] for v in co["B"]] == [v["name"] for v in a["records"]]
    ex = co["exclusions"]
    seen = set()
    for r in co["A"] + co["B"]:
        keys = {k[:14] for k in (r["parent_inchi_key"], r["inchi_key"])}
        assert not keys & seen and not keys & {k[:14] for k in ex["inchi_keys"]}
        seen.update(keys)
        assert normalized(r["name"]) not in ex["names"] and r["cid"] not in ex["cids"]
        assert (
            r["parent_inchi_key"] == r["pubchem_record"]["InChIKey"]
            and r["cid"] == r["pubchem_record"]["CID"]
        )
        assert r["electrons"] % 2 == 0 and r["multiplicity"] == 1
    assert a["matrix"] == rows(MATRIX) == matrix_for(a["records"])
    for rec in a["records"]:
        t = rec["transitions"]
        assert (
            len(t) == 12 and len(t["2"]["encodings"]) == 8 and joint(t["2"]["encodings"]) == t["2"]["check"]
        )
        assert t["12"]["grompp"] == 0
        for n, x in t.items():
            assert set(x["check"]) == set(FIELDS)
            if n in ("8", "9"):
                assert joint([x["rdkit"], x["prolif"]]) == x["check"]
            if n == "12":
                assert joint([x["openmm"], x["gromacs"]]) == x["check"]
    assert set(PDB) == {
        v["name"] for v in a["records"] if v["transitions"]["10"]["check"]["CrossEntityEdge"] is not None
    }
    print("B verified: 31 disjoint identities, 300 transitions, 72 matrix entries")


def verify_oracle():
    a = load(ORACLE)
    assert sha(CASES) == a["input_sha256"][CASES.name] and sha(TABLE) == a["input_sha256"][TABLE.name]
    assert sha(FEATURES) == a["input_sha256"][FEATURES.name]
    features = load(FEATURES)["records"]
    db, pred = signals_by_case(features)
    assert len(db) == 360 and len(pred) == 270
    for r in features:
        assert r["pae_inter_A"] == sum(r["pae_block_sums"]) / (2 * r["pae_block_size"])
        assert r["pae_interface_A"] == sum(r["pae_contact_sums"]) / (2 * r["contacts"])
        assert r["buried_A2"] == sum(r["area_losses_A2"]) / 2
    groups = defaultdict(list)
    cases = rows(CASES)
    assert len(cases) == 600
    for r in cases:
        n, m, s, i = r["name"], r["mode"], int(r["seed"]), int(r["sample"])
        assert all(float(r[k]) == value for k, value in pred[n, s, m, i].items())
        assert r["xyz_sha256"] == db[n, s, m, i]["xyz_sha256"]
        assert r["ref_xyz_sha256"] == db[n, s, r["reference"], int(r["ref_sample"])]["xyz_sha256"]
        lost = int(r["ref_kept"]) > 0 and int(r["kept"]) == 0
        delta = float(r["DockQ"]) - float(r["ref_DockQ"])
        assert float(r["delta_DockQ"]) == delta
        assert (r["collapse"] == "True") == (lost or delta < -0.25)
        assert (r["epsilon_violation"] == "True") == (lost or abs(delta) > 0.25)
        for seed in (r["seed"], "pooled"):
            groups[r["reference"], m, seed].append(r)
    checks = rows(TABLE)
    for row in checks:
        units = grouped_cases(groups[row["reference"], row["mode"], row["seed"]], row["unit"])
        y = [any(r[row["endpoint"]] == "True" for r in v) for v in units.values()]
        k = row["feature"]
        direction, t = {**SIGNALS, **CROSS}[k]
        f = [any(alarms(float(r[k]), direction, t) for r in v) for v in units.values()]
        stat = escalation_stats(f, y)
        assert all(row[key] == ("" if value is None else str(value)) for key, value in stat.items())
    print(
        "C verified:",
        len(features),
        "structures,",
        len(cases),
        "endpoint comparisons,",
        len(checks),
        "rule rows",
    )


def verify_cost():
    raw = load(PROBE_RAW)
    costs = load(COST)["cases"]
    assert all(raw["negative_controls_detected"].values()) and raw["workload_sha256"] == sha(COST)
    assert all(len(v["trace"]) == 101 and len(v["inference_ns"]) == 21 for v in costs.values())
    assert len(raw["trials"]) == 264 and len(rows(PROBES)) == 24
    for r in rows(PROBES):
        n = int(r["N"])
        tr = [v for v in raw["trials"] if (v["N"], v["probe"]) == (n, r["probe"])]
        assert len(tr) == 11 and all(x["passed"] == n for x in tr)
        t = sorted(v["wall_ns"] for v in tr)
        q1 = (t[2] + t[3]) / 2
        q3 = (t[7] + t[8]) / 2
        assert math.isclose(float(r["median_total_s"]), t[5] / 1e9)
        assert math.isclose(float(r["median_ms_molecule"]), t[5] / (1e6 * n))
        assert math.isclose(float(r["IQR_ms_molecule"]), (q3 - q1) / (1e6 * n))
        for k in ("inference", "simulation", "warm_simulation"):
            ratio = statistics.median(100 * v["wall_ns"] / v[k + "_ns"] for v in tr)
            assert math.isclose(float(r[k + "_overhead_pct"]), ratio)
    print("C verified: 264 timing blocks and", len(raw["negative_controls_detected"]), "failure injections")


def verify():
    checks = OUT / "SHA256SUMS"
    if checks.exists():
        for line in checks.read_text().splitlines():
            digest, name = line.split("  ", 1)
            assert sha(OUT.resolve().parents[1] / name) == digest, name
    inputs = {**load(SOURCES)["exclusions"]["files"], **{n: load(ORACLE)["input_sha256"][n] for n in W11}}
    for name, d in inputs.items():
        path = OUT.parent / ("codex_" + name.split("_")[0]) / name
        if path.exists():
            assert sha(path) == d, name
    verify_energy()
    verify_seams()
    verify_oracle()
    verify_cost()


def point_to(folder):
    """Redirect evidence reads without changing the process working directory."""
    global OUT
    for name in (
        "PRE",
        "SOURCES",
        "PANEL",
        "DIAGRAM",
        "SUMMARY",
        "MATRIX",
        "AUDIT",
        "ORACLE",
        "TABLE",
        "PROBES",
        "GEOM",
        "ADDENDUM",
        "OBS",
        "FEATURES",
        "CASES",
        "COST",
        "DIAGNOSTIC",
        "PROBE_RAW",
    ):
        globals()[name] = folder / globals()[name].name
    OUT = folder


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    parsers = ap.add_subparsers(dest="command")
    v = parsers.add_parser("verify", help="Check the released bundle with the standard library alone.")
    v.add_argument("--evidence", type=Path)
    actions = {
        "cohort": cohort,
        "fixtures": fixtures,
        "freeze": preregister,
        "native-plan": native_plan,
        "archive": archive,
        "phase": phase,
        "chemprop": chemprop,
        "ase": ase_seam,
        "gemmi": gemmi_seam,
        "cross-summary": cross_summary,
        "oracle": oracle,
        "bench": bench_probes,
        "bench-summary": probe_summary,
        "decompose": decomposition,
    }
    for step in actions:
        parsers.add_parser(step)
    for step in ("e0", "infer"):
        sub = parsers.add_parser(step)
        sub.add_argument("model", choices=MODELS)
        sub.add_argument("path", type=Path)
        if step == "infer":
            sub.add_argument("regime")
    path_actions = {
        "workload": workload,
        "stress": stress,
        "formats": formats,
        "sage": sage,
        "signals": geometry_signals,
    }
    for step in path_actions:
        parsers.add_parser(step).add_argument("path", type=Path)
    args = ap.parse_args()
    cmd = args.command
    if cmd in (None, "verify"):
        base = Path(__file__).resolve().parents[1] / "evidence" / "codex_w13"
        point_to(getattr(args, "evidence", None) or (base if base.is_dir() else OUT))
        verify()
        return
    OUT.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    if cmd in actions:
        actions[cmd]()
    elif cmd in path_actions:
        path_actions[cmd](args.path.resolve())
    elif cmd == "e0":
        e0(args.model, args.path)
    elif cmd == "infer":
        infer(args.model, args.path, args.regime)


if __name__ == "__main__":
    main()
