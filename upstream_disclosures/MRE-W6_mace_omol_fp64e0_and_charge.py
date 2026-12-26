#!/usr/bin/env python3
"""Embargoed. OMOL readout, molecular metadata and explicit-solvent tests.

Run fixtures once using w2_panel.csv, then run the indicated model stages.
Inputs are fixed pH 7.4 scenarios. CIDs refer to parent drugs. All computations
are single-graph, unpadded and nonperiodic. The checkpoint must match SHA256.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import platform
import time
import warnings
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import numpy as np
import torch
from ase import Atoms

URL = (
    "https://github.com/ACEsuit/mace-foundations/releases/download/"
    "mace_omol_0/MACE-omol-0-extra-large-1024.model"
)
SHA256 = "9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469"
KCAL = 23.06054783061903
WATERS = (0, 50, 150, 300, 500)
SOLUTES = (
    "Cyclophosphamide",
    "Esomeprazole",
    "Ibuprofen",
    "Naproxen",
    "Propranolol",
    "Fluoxetine",
    "Gabapentin",
    "Fosphenytoin",
    "Azithromycin",
    "Rosuvastatin",
)
EXTRA = "Brompheniramine"
MD = "Rosuvastatin"
# Edit explicit sites on the PubChem parent. For unspecified racemates use one fixed isomer.
W2 = {
    "Cyclophosphamide": (0, [("CNP(", "CN[P@](")]),
    "Esomeprazole": (0, []),
    "Ibuprofen": (-1, [("C(C)C(=O)O", "[C@H](C)C(=O)[O-]")]),
    "Naproxen": (-1, [("C(=O)O", "C(=O)[O-]")]),
    "Propranolol": (1, [("NCC(", "[NH2+]C[C@H](")]),
    "Fluoxetine": (1, [("CNCCC(", "C[NH2+]CC[C@H](")]),
    "Gabapentin": (0, [("C(=O)O", "C(=O)[O-]"), ("CN", "C[NH3+]")]),
    "Fosphenytoin": (-2, [("P(=O)(O)O", "P(=O)([O-])[O-]")]),
    "Azithromycin": (2, [("N(C)C", "[NH+](C)C"), ("(N(C[", "([N@H+](C[")]),
    "Rosuvastatin": (-1, [("C(=O)O", "C(=O)[O-]")]),
    "Atorvastatin": (-1, [("C(=O)O", "C(=O)[O-]")]),
    "Oseltamivir": (1, [(")N)C(=O)", ")[NH3+])C(=O)")]),
    "Sertraline": (1, [("CN[", "C[NH2+][")]),
    "Duloxetine": (1, [("CNC", "C[NH2+]C")]),
    "Metoprolol": (1, [("NCC(", "[NH2+]C[C@H](")]),
    "Fosamprenavir": (-2, [("P(=O)(O)O", "P(=O)([O-])[O-]")]),
    "Tamoxifen": (1, [("N(C)C", "[NH+](C)C")]),
    "Enalapril": (-1, [("2C(=O)O", "2C(=O)[O-]")]),
}
# W3 panel members with explicit stereochemical choices and CID-checked connectivity.
MORE = {
    "Aspirin": (2244, -1, "CC(=O)Oc1ccccc1C(=O)[O-]"),
    "Diclofenac": (3033, -1, "O=C([O-])Cc1ccccc1Nc1c(Cl)cccc1Cl"),
    "Ketoprofen": (3825, -1, "C[C@H](C(=O)[O-])c1cccc(C(=O)c2ccccc2)c1"),
    "Flurbiprofen": (3394, -1, "C[C@H](C(=O)[O-])c1ccc(-c2ccccc2)c(F)c1"),
    "Valproate": (3121, -1, "CCCC(CCC)C(=O)[O-]"),
    "Probenecid": (4911, -1, "CCCN(CCC)S(=O)(=O)c1ccc(C(=O)[O-])cc1"),
    "Fenoprofen": (3342, -1, "C[C@H](C(=O)[O-])c1cccc(Oc2ccccc2)c1"),
    "Gemfibrozil": (3463, -1, "Cc1ccc(C)c(OCCCC(C)(C)C(=O)[O-])c1"),
    "Mefenamic acid": (4044, -1, "Cc1cccc(Nc2ccccc2C(=O)[O-])c1C"),
    "Tolmetin": (5509, -1, "Cn1c(CC(=O)[O-])ccc1C(=O)c1ccc(C)cc1"),
    "Lidocaine": (3676, 1, "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C"),
    "Atenolol": (2249, 1, "CC(C)[NH2+]C[C@H](O)COc1ccc(CC(N)=O)cc1"),
    "Diphenhydramine": (3100, 1, "C[NH+](C)CCOC(c1ccccc1)c1ccccc1"),
    "Venlafaxine": (5656, 1, "COc1ccc([C@H](C[NH+](C)C)C2(O)CCCCC2)cc1"),
    "Amitriptyline": (2160, 1, "C[NH+](C)CCC=C1c2ccccc2CCc2ccccc21"),
    "Dextroamphetamine": (5826, 1, "C[C@@H](Cc1ccccc1)[NH3+]"),
    "Phenylephrine": (6041, 1, "C[NH2+]C[C@@H](c1cccc(O)c1)O"),
    "Azelaic acid": (2266, -2, "O=C([O-])CCCCCCCC(=O)[O-]"),
    "Succimer": (2724354, -2, "[C@@H]([C@@H](C(=O)[O-])S)(C(=O)[O-])S"),
    "Cromolyn": (2882, -2, "O=C([O-])c1cc(=O)c2c(OCC(O)COc3cccc4oc(C(=O)[O-])cc(=O)c34)cccc2o1"),
    "Methotrexate": (
        126941,
        -2,
        "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]",
    ),
    "Succinylcholine": (5314, 2, "C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C"),
    "Pentamidine": (4735, 2, "NC(=[NH2+])c1ccc(OCCCCCOc2ccc(C(N)=[NH2+])cc2)cc1"),
    "Ambenonium": (2131, 2, "CC[N+](CC)(CCNC(=O)C(=O)NCC[N+](CC)(CC)Cc1ccccc1Cl)Cc1ccccc1Cl"),
    EXTRA: (6834, 1, "C[NH+](C)CC[C@H](c1ccc(Br)cc1)c1ccccn1"),
}


def read(path):
    return json.loads(Path(path).read_text())


def write(path, obj):
    dest = Path(path)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def geometry_hash(atoms):
    x = atoms.numbers.astype("<i4").tobytes() + atoms.positions.astype("<f8").tobytes()
    return hashlib.sha256(x).hexdigest()


def microstates(panel):
    from rdkit import Chem

    with open(panel) as fp:
        w2 = {d["name"]: d for d in csv.DictReader(fp) if d["cohort"] == "FDA"}
    inputs = {}
    for name, (q, changes) in W2.items():
        d = w2[name]
        smi = d["smiles"]
        assert Chem.MolToInchiKey(Chem.MolFromSmiles(smi)) == d["inchi_key"]
        for old, new in changes:
            assert smi.count(old) == 1, (name, old, smi)
            smi = smi.replace(old, new)
        assert Chem.MolToInchiKey(Chem.MolFromSmiles(smi))[:14] == d["inchi_key"][:14], name
        inputs[name] = (int(d["cid"]), q, smi)
    return {**inputs, **MORE}


def solvent(drug, seed):
    """Finite nested shells. The order and orientations are frozen before inference."""
    theta = math.radians(104.52)
    water = 0.9572 * np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [math.cos(theta), math.sin(theta), 0.0]])
    grid = np.indices((17, 17, 17)).reshape(3, -1).T - 8
    rng = np.random.default_rng(seed)
    sites = 3.10 * (grid + rng.uniform(-0.5, 0.5, 3))
    d = np.linalg.norm(sites[:, None, :] - drug.positions[None, :, :], axis=2)
    heavy = drug.numbers > 1
    ok = (d[:, heavy].min(1) >= 2.90) & (d[:, ~heavy].min(1) >= 2.15)
    sites = sites[ok][np.argsort(d[ok].min(axis=1), kind="stable")]
    xyz = np.empty((500, 3, 3))
    n = 0
    for oxygen in sites:
        for _ in range(32):
            x, y = rng.normal(size=(2, 3))
            x /= np.linalg.norm(x)
            y -= np.dot(y, x) * x
            y /= np.linalg.norm(y)
            trial = oxygen + water @ np.stack((x, y, np.cross(x, y)))
            h = trial[1:]
            r = np.linalg.norm(h[:, None, :] - drug.positions[None, :, :], axis=2)
            if r[:, heavy].min() < 1.85 or r[:, ~heavy].min() < 1.55:
                continue
            prev = xyz[:n, 1:].reshape(-1, 3)
            if n and np.linalg.norm(h[:, None, :] - prev[None, :, :], axis=2).min() < 1.55:
                continue
            xyz[n] = trial
            n += 1
            break
        if n == 500:
            break
    assert n == 500
    return Atoms(numbers=[8, 1, 1] * 500, positions=xyz.reshape(-1, 3))


def fixtures(panel, folder):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors

    recs, excluded = [], []
    for j, (name, (cid, q, smi)) in enumerate(microstates(panel).items()):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        z = [a.GetAtomicNum() for a in m.GetAtoms()]
        fc = [a.GetFormalCharge() for a in m.GetAtoms()]
        assert sum(fc) == q and (sum(z) - q) % 2 == 0
        if name == "Gabapentin":
            assert min(fc) < 0 < max(fc)
        p = AllChem.ETKDGv3()
        p.randomSeed = 74200 + j
        p.numThreads = 1
        ids = list(
            AllChem.EmbedMultipleConfs(m, numConfs=(48 if len(z) < 41 else 16) if q else 3, params=p)
        )
        status = AllChem.MMFFOptimizeMoleculeConfs(m, numThreads=1, maxIters=3000, mmffVariant="MMFF94s")
        good = sorted((e, idx) for idx, (ok, e) in zip(ids, status) if not ok)
        assert good, name
        heavy = Chem.RemoveHs(m)
        selected = [good[0]]
        rms = None
        if q:
            for pair in good[1:]:
                rms = rdMolAlign.GetBestRMS(Chem.Mol(heavy), heavy, pair[1], good[0][1])
                if rms >= 0.2 and pair[0] - good[0][0] >= 0.05:
                    selected.append(pair)
                    break
            if len(selected) != 2:
                assert name not in (*SOLUTES, EXTRA)
                print("No second conformer passing geometry and energy filters", name)
                excluded.append(
                    dict(
                        name=name,
                        parent_CID=cid,
                        q=q,
                        seed=p.randomSeed,
                        MMFF_converged=len(good),
                        smiles=smi,
                    )
                )
                continue
        items = []
        for e, idx in selected:
            pos = m.GetConformer(idx).GetPositions()
            a = Atoms(numbers=z, positions=pos - pos.mean(0))
            items.append(
                dict(
                    id=idx, MMFF94s_kcal_mol=e, sha256=geometry_hash(a), positions_A=a.positions.tolist()
                )
            )
        r = dict(
            name=name,
            parent_CID=cid,
            smiles=smi,
            q=q,
            multiplicity=1,
            n_atoms=len(z),
            formula=rdMolDescriptors.CalcMolFormula(m),
            microstate_InChIKey=Chem.MolToInchiKey(m),
            stereocenters=Chem.FindMolChiralCenters(m, useLegacyImplementation=False),
            seed=p.randomSeed,
            n_MMFF_converged=len(good),
            heavy_RMSD_A=rms,
            Z=z,
            formal_charges=fc,
            conformers=items,
        )
        if name in (*SOLUTES, EXTRA):
            d = Atoms(numbers=z, positions=items[0]["positions_A"])
            w = solvent(d, 75400 + j)
            r.update(
                solvent_seed=75400 + j, solvent_A=w.positions.tolist(), solvent_sha256=geometry_hash(w)
            )
        recs.append(r)
        print(name, q, len(z), rms, r["stereocenters"], flush=True)
    write(
        folder / "fixtures.json",
        dict(rdkit=version("rdkit"), numpy=np.__version__, excluded=excluded, drugs=recs),
    )


def systems(folder):
    return read(folder / "fixtures.json")["drugs"]


def structure(r, idx=0):
    a = Atoms(numbers=r["Z"], positions=r["conformers"][idx]["positions_A"])
    assert geometry_hash(a) == r["conformers"][idx]["sha256"]
    return a


def cluster(r, nw):
    d = structure(r)
    w = Atoms(numbers=[8, 1, 1] * 500, positions=r["solvent_A"])
    assert geometry_hash(w) == r["solvent_sha256"]
    a = d + w[: 3 * nw]
    return a, a[len(d) :], a[: len(d)]


def compact(r):
    d = {k: v for k, v in r.items() if k not in ("solvent_A", "conformers")}
    d["conformers"] = [{k: v for k, v in item.items() if k != "positions_A"} for item in r["conformers"]]
    return d


def environment(packages):
    if torch.cuda.device_count() != 1:
        raise ValueError("Expose one authorized accelerator")
    return dict(
        python=platform.python_version(),
        device=torch.cuda.get_device_name(),
        capability=list(torch.cuda.get_device_capability()),
        cuda=torch.version.cuda,
        matmul_precision=torch.get_float32_matmul_precision(),
        packages={k: version(k) for k in ("torch", "numpy", "ase", "rdkit", *packages)},
    )


def force_errors(f, ref):
    df = np.asarray(f, dtype=np.float64) - np.asarray(ref, dtype=np.float64)
    assert np.isfinite(df).all()
    return dict(
        max_component_eV_A=float(np.max(np.abs(df))),
        max_vector_eV_A=float(np.linalg.norm(df, axis=1).max()),
        rmse_components_eV_A=float(np.mean(df * df) ** 0.5),
    )


def describe(xs):
    a = np.array(xs, dtype=float)
    if not len(a):
        return dict(n=0)
    assert np.isfinite(a).all()
    return dict(
        n=len(a), min=float(a.min()), median=float(np.median(a)), mean=float(a.mean()), max=float(a.max())
    )


def charge_panel(folder, predict, extras=()):
    """A new Atoms for each call. No implicit transfer of state between rows."""
    panel = [r for r in systems(folder) if r["q"] and r["name"] != EXTRA]
    cases = []
    for r in panel:
        q = r["q"]
        routes = {
            "reference": dict(charge=q, spin=1),
            "zero": dict(charge=0, spin=1),
            "omitted": {},
            "initial_charges": {},
            "charge": dict(charge=q),
            "total_charge": dict(total_charge=q),
            "spin_only": dict(spin=3),
            "charge_spin3": dict(charge=q, spin=3),
            "charge_total_spin3": dict(charge=q, total_spin=3),
        }
        routes.update(extras)
        obs = {k: [] for k in routes}
        for idx in (0, 1):
            stored = {}
            for route, info in routes.items():
                a = structure(r, idx)
                a.info = info.copy()
                if route == "initial_charges":
                    a.set_initial_charges(r["formal_charges"])
                with warnings.catch_warnings(record=True) as ws:
                    warnings.simplefilter("always")
                    try:
                        e, f, meta = predict(a, route, q)
                    except ValueError as error:
                        if route not in ("total_charge", "charge_total_spin3") or "is read" not in str(
                            error
                        ):
                            raise
                        obs[route].append(
                            dict(exception=type(error).__name__, reason="inconsistent input spelling")
                        )
                        continue
                if not (math.isfinite(e) and np.isfinite(f).all()):
                    raise FloatingPointError((r["name"], idx, route))
                stored[route] = (e, f)
                eref, fref = stored["reference"]
                rec = dict(
                    energy_eV=e, delta_vs_Q_kcal_mol=(e - eref) * KCAL, **force_errors(f, fref), **meta
                )
                rec["warnings"] = dict(Counter(w.category.__name__ for w in ws))
                if "zero" in stored:
                    e0, f0 = stored["zero"]
                    rec["delta_vs_zero_kcal_mol"] = (e - e0) * KCAL
                    rec["vs_zero_max_component_eV_A"] = float(np.abs(f - f0).max())
                obs[route].append(rec)
        ans = {}
        for route, data in obs.items():
            entry = dict(conformers=data)
            if not any("exception" in x for x in data):
                gap = (data[1]["energy_eV"] - data[0]["energy_eV"]) * KCAL
                if route == "reference":
                    base = gap
                entry.update(
                    gap_B_minus_A_kcal_mol=gap,
                    gap_error_kcal_mol=gap - base,
                    abs_gap_error_kcal_mol=abs(gap - base),
                    strict_flip=bool(gap * base < 0),
                    exact_tie=bool(gap * base == 0),
                )
            ans[route] = entry
        cases.append(
            dict(
                name=r["name"],
                parent_CID=r["parent_CID"],
                q=q,
                odd_electrons_if_zero=bool(q % 2),
                routes=ans,
            )
        )
        print(r["name"], q, "gap", base, "zero", ans["zero"]["gap_B_minus_A_kcal_mol"], flush=True)
    return dict(
        n_drugs=len(cases), n_conformers=2 * len(cases), cases=cases, summary=summarize_charge(cases)
    )


def summarize_charge(cases):
    stats = {}
    for k in cases[0]["routes"]:
        rows = [c["routes"][k] for c in cases if "strict_flip" in c["routes"][k]]
        conf = [x for row in rows for x in row["conformers"]]
        gaps = [x["abs_gap_error_kcal_mol"] for x in rows]
        stats[k] = dict(
            n_pairs=len(rows),
            rejected_pairs=len(cases) - len(rows),
            n_geometry_calls=len(conf),
            n_warnings=sum(sum(x["warnings"].values()) for x in conf),
            abs_E_error_kcal_mol=describe([abs(x["delta_vs_Q_kcal_mol"]) for x in conf]),
            max_force_component_eV_A=describe([x["max_component_eV_A"] for x in conf]),
            max_force_vector_eV_A=describe([x["max_vector_eV_A"] for x in conf]),
            abs_gap_error_kcal_mol=describe(gaps),
            above_1=sum(g > 1 for g in gaps),
            flips=sum(x["strict_flip"] for x in rows),
            ties=sum(x["exact_tie"] for x in rows),
            flips_and_above_1=sum(x["strict_flip"] and x["abs_gap_error_kcal_mol"] > 1 for x in rows),
            effective_charges=dict(Counter(str(x["effective_charge"]) for x in conf)),
            effective_spins=dict(Counter(str(x["effective_spin"]) for x in conf)),
        )
        if k != "reference":
            stats[k].update(
                abs_E_vs_zero_kcal_mol=describe([abs(x["delta_vs_zero_kcal_mol"]) for x in conf]),
                force_vs_zero_eV_A=describe([x["vs_zero_max_component_eV_A"] for x in conf]),
            )
    return stats


def scalar_spacing(e):
    return abs(float(np.spacing(np.float32(e)))) * KCAL


def interaction(energies):
    x, w, d = energies
    return (float(x) - float(w) - float(d)) * KCAL


def panel_summary(rows):
    result = {}
    for label in rows[0]["variants"]:
        entry = {}
        for n in (*WATERS, "hydrated", "brominated_hydrated"):
            selected = [
                r
                for r in rows
                if (
                    r["supplement"] and r["waters"] > 0
                    if n == "brominated_hydrated"
                    else not r["supplement"]
                    and (r["waters"] > 0 if n == "hydrated" else r["waters"] == n)
                )
            ]
            values = [r["variants"][label] for r in selected if "error_kcal_mol" in r["variants"][label]]
            errs = [v["error_kcal_mol"] for v in values]
            v = dict(planned=len(selected), n=len(values), failed=len(selected) - len(values))
            if values:
                v.update(
                    signed_mean=float(np.mean(errs)),
                    abs_error_kcal_mol=describe(np.abs(errs)),
                    rms_kcal_mol=float(np.mean(np.square(errs)) ** 0.5),
                    above_1=sum(abs(x) > 1 for x in errs),
                    below_0_01=sum(abs(x) < 0.01 for x in errs),
                    force_max_component_eV_A=max(x["max_component_eV_A"] for x in values),
                    force_max_vector_eV_A=max(x["max_vector_eV_A"] for x in values),
                )
            entry[str(n)] = v
        result[label] = entry
    return result


def assemble(r, nw, values, ref):
    base = interaction(values[ref]["energies_eV"])
    ref_force = values[ref]["forces"]
    a, w, d = cluster(r, nw)
    for item in values.values():
        if "energies_eV" not in item:
            continue
        e = item["energies_eV"]
        proxy = interaction(e)
        item.update(
            proxy_kcal_mol=proxy,
            error_kcal_mol=proxy - base,
            abs_error_kcal_mol=abs(proxy - base),
            fp32_ulp_kcal_mol=scalar_spacing(e[0]),
            **force_errors(item.pop("forces"), ref_force),
        )
    return dict(
        name=r["name"],
        waters=nw,
        q=r["q"],
        n_atoms=len(a),
        supplement=r["name"] == EXTRA,
        geometry_sha256=geometry_hash(a),
        solvent_sha256=geometry_hash(w),
        solute_sha256=geometry_hash(d),
        variants=values,
    )


def new_result(folder):
    f = read(folder / "fixtures.json")
    return dict(
        kcal_mol_per_eV=KCAL,
        fixtures_sha256=digest(folder / "fixtures.json"),
        geometry=dict(
            rdkit=f["rdkit"],
            numpy=f["numpy"],
            target_pH=7.4,
            selection="Fixed microstates. Two distinct MMFF94s minima per ion. "
            "No pKa estimation. Unspecified mixtures represented by one isomer.",
            excluded=f["excluded"],
            drugs=[compact(r) for r in f["drugs"]],
        ),
        energy_order=["drug_plus_water", "water", "drug"],
        reference_note="Frozen coordinates and matching formal charge. "
        "Water-free controls cancel by construction. No binding free energy.",
    )


def mace_model(path, dtype="float64", cueq=False, **kwargs):
    from mace.calculators import mace_omol

    return mace_omol(
        model=str(path),
        device="cuda",
        default_dtype=dtype,
        enable_cueq=cueq,
        compute_stress=False,
        **kwargs,
    )


def mace_charge(folder, path, calc):
    remap = mace_model(path, info_keys={"total_charge": "total_charge", "total_spin": "total_spin"})

    def predict(a, route, q):
        c = remap if route == "mapped_totals" else calc
        if c is remap:
            a.info.update(total_charge=q, total_spin=1)
        c.calculate(a, ["energy", "forces"])
        b = c._atoms_to_batch(a)
        meta = dict(
            effective_charge=int(b["total_charge"].item()), effective_spin=int(b["total_spin"].item())
        )
        return float(c.results["energy"]), c.results["forces"].copy(), meta

    return charge_panel(folder, predict, {"mapped_totals": {}})


def mace_header(folder, path):
    if digest(path) != SHA256:
        raise ValueError("Unexpected checkpoint digest")
    from ase.data import chemical_symbols
    from mace.calculators import mace_omol

    model = mace_omol(model=str(path), device="cpu", return_raw_model=True)
    z = model.atomic_numbers.cpu().numpy()
    values = model.atomic_energies_fn.atomic_energies.detach().cpu().numpy()
    assert list(model.heads) == ["omol"] and values.shape == (1, len(z))
    assert values.dtype == np.float64
    table = np.full(int(max(z)) + 1, np.nan)
    table[z] = values[0]
    header = new_result(folder)
    header.update(
        environment=environment(
            (
                "mace-torch",
                "e3nn",
                "matscipy",
                "cuequivariance",
                "cuequivariance-torch",
                "cuequivariance-ops-torch-cu12",
                "cuequivariance-ops-cu12",
            )
        ),
        checkpoint=dict(
            url=URL,
            filename=URL.split("/")[-1],
            sha256=SHA256,
            class_name=type(model).__name__,
            dtype=str(next(model.parameters()).dtype),
            embeddings=model.embedding_specs,
            cutoff_A=float(model.r_max.item()),
            E0_eV={chemical_symbols[i]: float(table[i]) for i in z},
        ),
    )
    return header, table


class Readout:
    """All partial sums are observations from one unmodified model call."""

    def __init__(self, calc, table):
        self.calc, self.table = calc, table
        m = calc.models[0]
        assert len(calc.models) == 1 and list(m.heads) == ["omol"]
        self.outputs = {}

        def capture(key):
            def hook(module, inputs, value):
                self.outputs[key] = value.detach().reshape(-1)

            return hook

        def dtype_hook(module, inputs, value):
            self.outputs["dtype"] = str(value["energy"].dtype)

        self.hooks = [
            m.embedding_readout.register_forward_hook(capture("embedding")),
            m.scale_shift.register_forward_hook(capture("interaction")),
            m.register_forward_hook(dtype_hook),
        ]

    def close(self):
        for hook in self.hooks:
            hook.remove()

    def __call__(self, a, q):
        a.info = dict(charge=q, spin=1)
        self.outputs.clear()
        self.calc.calculate(a, ["energy", "forces"])
        result = self.calc.results
        e0 = self.table[a.numbers].sum(dtype=np.float64)
        emb = self.outputs["embedding"].cpu().numpy()
        interaction_nodes = self.outputs["interaction"].cpu().numpy()
        assert len(emb) == len(interaction_nodes) == len(a)
        emb64 = emb.sum(dtype=np.float64)
        inter64 = interaction_nodes.sum(dtype=np.float64)
        node_sum = result["node_energy"].sum(dtype=np.float64)
        corrected = float(e0 + emb64 + inter64)
        raw = float(result["energy"])
        if self.outputs["dtype"] == "torch.float64":
            assert abs(corrected - raw) < 1e-7, (corrected, raw)
        rec = dict(
            raw_eV=raw,
            dtype=self.outputs["dtype"],
            E0_eV=float(e0),
            embedding_eV=float(emb64),
            interaction_eV=float(inter64),
            fp64_e0_eV=corrected,
            ase_node_only_eV=float(e0 + node_sum),
            raw_minus_fp64_e0_eV=raw - corrected,
        )
        return rec, result["forces"].copy()


def mace_values(reader, parts, q):
    a, w, d = parts
    complex_data, forces = reader(a, q)
    if len(w):
        water, _ = reader(w, 0)
        solute, _ = reader(d, q)
    else:
        water, solute = None, complex_data
    pieces = [complex_data, water, solute]

    def mode(key):
        return dict(energies_eV=[p[key] if p else 0.0 for p in pieces], forces=forces)

    raw = mode("raw_eV")
    raw["components"] = pieces
    return raw, mode("fp64_e0_eV"), mode("ase_node_only_eV")


def mace_sweep(folder, table, calcs):
    readers = {k: Readout(c, table) for k, c in calcs.items()}
    rows = []
    for r in systems(folder):
        if r["name"] not in (*SOLUTES, EXTRA):
            continue
        for nw in WATERS:
            parts = cluster(r, nw)
            values = {}
            for label, reader in readers.items():
                raw, fixed, node = mace_values(reader, parts, r["q"])
                values[label] = raw
                if label == "fp32_cueq":
                    values["fp32_cueq_fp64_e0"] = fixed
                    values["ase_node_only_control"] = node
                if label == "fp32_eager":
                    values["fp32_eager_fp64_e0"] = fixed
            row = assemble(r, nw, values, "fp64_eager")
            rows.append(row)
            print(r["name"], nw, [round(v["error_kcal_mol"], 7) for v in values.values()], flush=True)
        write(folder / ("partial_" + version("mace-torch") + ".json"), rows)
    for reader in readers.values():
        reader.close()
    return dict(
        rows=rows, summary=panel_summary(rows), max_reserved_GiB=torch.cuda.max_memory_reserved() / 2**30
    )


def init_md(a, calc, seed=74310):
    from ase import units
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import Stationary, thermalize_momenta
    from ase.optimize import FIRE

    a.calc = calc
    relax = FIRE(a, maxstep=0.08, logfile=None)
    converged = relax.run(fmax=0.1, steps=200)
    peak = float(np.linalg.norm(a.get_forces(), axis=1).max())
    rng = np.random.default_rng(seed)
    thermalize_momenta(a, temperature_K=300, exact_temperature=True, rng=rng)
    Stationary(a)
    warm = Langevin(
        a, 0.5 * units.fs, temperature_K=300, friction=0.02 / units.fs, fixcm=False, rng=rng, logfile=None
    )
    warm.run(160)
    Stationary(a)
    record = dict(
        name=MD,
        q=a.info["charge"],
        waters=300,
        seed=seed,
        n_atoms=len(a),
        FIRE_steps=relax.nsteps,
        FIRE_converged=bool(converged),
        FIRE_final_max_force_eV_A=peak,
        temperature_K=float(a.get_temperature()),
        geometry_sha256=geometry_hash(a),
        Z=a.numbers.tolist(),
        positions_A=a.positions.tolist(),
        momenta_ase=a.get_momenta().tolist(),
    )
    return record


def restart_md(rec):
    a = Atoms(numbers=rec["Z"], positions=rec["positions_A"])
    a.set_momenta(rec["momenta_ase"])
    a.info.update(charge=rec["q"], spin=1)
    assert len(a) == 960 and geometry_hash(a) == rec["geometry_sha256"]
    return a


def trace_stats(trace, field="E_pot_eV"):
    p = np.array([d[field] for d in trace])
    e = p + np.array([d["E_kin_eV"] for d in trace])
    dev = (e - e[0]) * KCAL
    ulp = abs(float(np.spacing(np.float32(p[0]))))
    d = np.diff(p) / ulp
    assert np.all(np.isfinite(e)) and len(trace) == 481
    lattice = int((d == np.rint(d)).sum())
    return dict(
        n_steps=len(d),
        n_frames=len(e),
        potential_ulp_kcal_mol=ulp * KCAL,
        potential_integer_ulp_steps=lattice,
        potential_lattice_fraction=lattice / len(d),
        zero_potential_steps=int((d == 0).sum()),
        total_energy_sd_kcal_mol=float(dev.std()),
        endpoint_change_kcal_mol=float(dev[-1]),
        max_abs_change_kcal_mol=float(np.abs(dev).max()),
        range_kcal_mol=float(np.ptp(dev)),
        linear_drift_kcal_mol_ps=float(np.polyfit(np.arange(len(e)) * 0.0005, dev, 1)[0]),
    )


def paired_timing(blocks, labels):
    data = np.array([[b[k] for k in labels] for b in blocks])
    boot = np.random.default_rng(671).integers(0, len(blocks), size=(10000, len(blocks)))
    draws = data[boot].mean(axis=1)
    means = data.mean(axis=0)

    def metric(value, sims):
        return dict(estimate=float(value), CI95=np.percentile(sims, [2.5, 97.5]).tolist())

    r = dict(
        mean_step_ms={k: metric(means[i], draws[:, i]) for i, k in enumerate(labels)},
        speedup_vs_first={
            k: metric(means[0] / means[i], draws[:, 0] / draws[:, i]) for i, k in enumerate(labels[1:], 1)
        },
        bootstrap=f"10000 paired resamples of {len(blocks)} blocks of 10 steps, seed 671",
        blocks=blocks,
    )
    if "fp32_cueq_fp64_e0" in labels:
        r["overhead_pct_vs_raw_cueq"] = metric(
            100 * (means[2] / means[1] - 1), 100 * (draws[:, 2] / draws[:, 1] - 1)
        )
    return r


def nve(initial, calcs, correction=None):
    from ase import units
    from ase.md.verlet import VelocityVerlet

    labels = list(calcs)
    orders = list(itertools.permutations(labels))
    assert 48 % len(orders) == 0
    states, traces, blocks = {}, {k: [] for k in labels}, []
    for key, c in calcs.items():
        a = restart_md(initial)
        a.calc = c
        dyn = VelocityVerlet(a, 0.5 * units.fs, logfile=None)
        states[key] = [a, dyn, a.get_forces()]

    def step(key, pos, block):
        a, dyn, f = states[key]
        torch.cuda.synchronize()
        t0 = time.perf_counter_ns()
        if pos:
            states[key][2] = dyn.step(f)
        raw = float(a.get_potential_energy())
        kin = float(a.get_kinetic_energy())
        fixed = key == "fp32_cueq_fp64_e0"
        if fixed:
            pot = correction(key, a, True)
        else:
            pot = raw
        torch.cuda.synchronize()
        elapsed = (time.perf_counter_ns() - t0) * 1e-6 if pos else 0.0
        row = dict(
            variant=key,
            step=pos,
            time_fs=pos * 0.5,
            block=block,
            E_pot_eV=pot,
            E_kin_eV=kin,
            E_tot_eV=pot + kin,
            temperature_K=float(a.get_temperature()),
            wall_ms=elapsed,
        )
        if correction:
            alt = pot if fixed else correction(key, a, False)
            row.update(same_frame_raw_eV=raw, same_frame_repaired_eV=alt)
        if not math.isfinite(pot + kin):
            raise FloatingPointError((key, pos))
        traces[key].append(row)
        return elapsed

    for key in labels:
        step(key, 0, -1)
    for b in range(48):
        order = orders[b % len(orders)]
        block = dict(block=b, order=list(order))
        for key in order:
            block[key] = float(np.mean([step(key, 10 * b + i, b) for i in range(1, 11)]))
        blocks.append(block)
        print("NVE", b, [(k, round(block[k], 3)) for k in order], flush=True)
    info = dict(
        dt_fs=0.5,
        steps=480,
        initial=initial,
        stats={k: trace_stats(t) for k, t in traces.items()},
        timing=paired_timing(blocks, labels),
    )
    if correction:
        info["same_frame_readout"] = {
            k: {name: trace_stats(t, "same_frame_" + name + "_eV") for name in ("raw", "repaired")}
            for k, t in traces.items()
        }
    return info, traces, {k: states[k][0] for k in labels}


def mace_static(folder, path):
    header, table = mace_header(folder, path)
    tag = version("mace-torch")
    calc = mace_model(path)
    header["charge"] = mace_charge(folder, path, calc)
    write(folder / ("charge_" + tag + ".json"), header)
    print("charge done", flush=True)
    calcs = dict(
        fp64_eager=calc,
        fp32_eager=mace_model(path, "float32"),
        fp32_cueq=mace_model(path, "float32", True),
    )
    header["cueq_modules"] = sorted(
        {
            type(m).__module__
            for m in calcs["fp32_cueq"].models[0].modules()
            if type(m).__module__.startswith("cuequivariance")
        }
    )
    assert header["cueq_modules"]
    header["sweep"] = mace_sweep(folder, table, calcs)
    write(folder / ("static_" + tag + ".json"), header)
    print("complete", tag, flush=True)


def mace_md(folder, path, start=None):
    """The embedding depends only on composition, Q and multiplicity.

    Cache only that offset for 0.3.17, whose ASE node result omits it.
    For 0.3.18 both learned terms are already in the ASE node result.
    Check against fresh hooks at both trajectory endpoints.
    """
    header, table = mace_header(folder, path)
    tag = version("mace-torch")
    assert tag in ("0.3.17", "0.3.18")
    raw = mace_model(path, "float32", True)
    if start is None:
        r = next(r for r in systems(folder) if r["name"] == MD)
        a = cluster(r, 300)[0]
        a.info = {"charge": r["q"], "spin": 1}
        initial = init_md(a, raw)
        initial["preparation"] = "MACE-OMOL-0 " + tag + " FP32 cuEq"
        write(folder / ("start_" + tag + ".json"), initial)
    else:
        initial = read(start)
        if "nve" in initial:
            initial = initial["nve"]["initial"]
    calcs = dict(
        fp64_eager=mace_model(path), fp32_cueq=raw, fp32_cueq_fp64_e0=mace_model(path, "float32", True)
    )
    offsets = {}
    checks = {}
    for key, c in calcs.items():
        a = restart_md(initial)
        r = Readout(c, table)
        vals, _ = r(a, initial["q"])
        embedding = r.outputs["embedding"].double().cpu().numpy().copy()
        r.close()
        refs = table[a.numbers].copy()
        if tag == "0.3.17":
            refs += embedding
        offsets[key] = (refs, float(refs.sum()))
        checks[key] = dict(initial=vals)

    def correction(key, a, apply):
        refs, constant = offsets[key]
        results = a.calc.results
        local = results["node_energy"]
        assert local.dtype == np.float64 and local.shape == refs.shape
        repaired = float(constant + local.sum(dtype=np.float64))
        if apply:
            results.update(energy=repaired, free_energy=repaired, energies=refs + local)
        return repaired

    info, traces, endpoints = nve(initial, calcs, correction)
    for key, a in endpoints.items():
        r = Readout(a.calc, table)
        vals, _ = r(a, initial["q"])
        r.close()
        check = correction(key, a, False)
        checks[key].update(
            final=vals,
            initial_reconstruction_error_eV=traces[key][0]["same_frame_repaired_eV"]
            - checks[key]["initial"]["fp64_e0_eV"],
            final_reconstruction_error_eV=check - vals["fp64_e0_eV"],
            embedding_change_eV=vals["embedding_eV"] - checks[key]["initial"]["embedding_eV"],
        )
        assert abs(checks[key]["initial_reconstruction_error_eV"]) < 1e-7
        assert abs(checks[key]["final_reconstruction_error_eV"]) < 1e-7
    info["readout_checks"] = checks
    info["environment"] = header["environment"]
    write(folder / ("nve_" + tag + ".json"), info)
    with open(folder / ("trace_" + tag + ".csv"), "w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=["mace_version", *traces["fp64_eager"][0]])
        writer.writeheader()
        for seq in traces.values():
            writer.writerows(dict(mace_version=tag, **r) for r in seq)


def charge_sensitivity(experiment):
    """Stratification fixed by the input or the reference, without re-ranking."""
    cases = experiment["cases"]
    result = {}
    for label, subset in {
        "all": cases,
        "odd_electrons_at_zero": [r for r in cases if r["odd_electrons_if_zero"]],
        "even_electrons_at_zero": [r for r in cases if not r["odd_electrons_if_zero"]],
        "absolute_reference_gap_at_least_0_1": [
            r for r in cases if abs(r["routes"]["reference"]["gap_B_minus_A_kcal_mol"]) >= 0.1
        ],
    }.items():
        values = [r["routes"]["initial_charges"] for r in subset]
        result[label] = dict(
            n=len(subset),
            above_1=sum(r["abs_gap_error_kcal_mol"] > 1 for r in values),
            flipped=[r["name"] for r in subset if r["routes"]["initial_charges"]["strict_flip"]],
        )
    experiment["initial_charges_sensitivity"] = result


def rounding_test(run):
    # Count each of D+W, W, D once per hydrated main-panel triple.
    rows = [r for r in run["sweep"]["rows"] if r["waters"] and not r["supplement"]]
    refs = run["checkpoint"]["E0_eV"]
    check = dict(
        n_elements=len(refs), exact_fp32_elements=sum(float(np.float32(e)) == e for e in refs.values())
    )
    for label in ("fp32_eager", "fp32_cueq", "fp64_eager"):
        pieces = [p for row in rows for p in row["variants"][label]["components"]]
        distances = [
            abs(p["raw_minus_fp64_e0_eV"]) / abs(float(np.spacing(np.float32(p["raw_eV"]))))
            for p in pieces
        ]
        check[label] = dict(
            n_components=len(pieces),
            equals_fp32_cast_of_repair=sum(
                p["raw_eV"] == float(np.float32(p["fp64_e0_eV"])) for p in pieces
            ),
            max_abs_raw_minus_repair_eV=max(abs(p["raw_minus_fp64_e0_eV"]) for p in pieces),
            max_abs_delta_fp32_ulps=max(distances),
        )
    run["sweep"]["rounding_check"] = check
    charge_sensitivity(run["charge"])


def merge(folder):
    runs = {k: read(folder / ("static_" + k + ".json")) for k in ("0.3.18", "0.3.17")}
    for run in runs.values():
        rounding_test(run)
    answer = runs["0.3.18"]
    answer["environment"]["archived_mace_commit"] = "79e484ac46e3de5d061caa8be4de885456b41787"
    other = runs["0.3.17"]
    assert answer["fixtures_sha256"] == other["fixtures_sha256"]
    assert answer["checkpoint"] == other["checkpoint"]
    answer["nve"] = read(folder / "nve_0.3.18.json")
    answer["comparison_0_3_17"] = {
        k: other[k] for k in ("environment", "charge", "sweep", "cueq_modules")
    }
    answer["comparison_0_3_17"]["nve"] = read(folder / "nve_0.3.17.json")
    assert answer["nve"]["initial"] == answer["comparison_0_3_17"]["nve"]["initial"]
    for run in (answer, answer["comparison_0_3_17"]):
        md = run["nve"]
        assert md["environment"]["packages"] == run["environment"]["packages"]
        # Keep all 480 steps as the primary estimate. One complete six-order
        # cycle is omitted only in this separate timing sensitivity check.
        late = paired_timing(md["timing"]["blocks"][6:], list(md["stats"]))
        late.pop("blocks")
        md["timing_after_first_cycle"] = late
    write(folder / "w6_mace_omol_fp32_and_charge.json", answer)
    with open(folder / "w6_mace_omol_nve_trace.csv", "w", newline="") as dst:
        writer = None
        for key in runs:
            p = folder / ("trace_" + key + ".csv")
            with open(p, newline="") as src:
                rows = csv.DictReader(src)
                if writer is None:
                    writer = csv.DictWriter(dst, fieldnames=rows.fieldnames)
                    writer.writeheader()
                data = list(rows)
                assert len(data) == 3 * 481 and all(row["mace_version"] == key for row in data)
                writer.writerows(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("fixtures", "static", "md", "merge"))
    p.add_argument("--folder", type=Path, default=Path("."))
    p.add_argument("--panel", type=Path, default=Path("evidence/codex_w2/w2_panel.csv"))
    p.add_argument("--model", type=Path)
    p.add_argument("--start", type=Path, help="Saved initial state or merged primary JSON")
    a = p.parse_args()
    a.folder.mkdir(parents=True, exist_ok=True)
    if a.stage == "fixtures":
        fixtures(a.panel, a.folder)
    elif a.stage == "static":
        mace_static(a.folder, a.model)
    elif a.stage == "md":
        mace_md(a.folder, a.model, a.start)
    else:
        merge(a.folder)


if __name__ == "__main__":
    main()
