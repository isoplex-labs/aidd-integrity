"""Embargoed. OpenFF charge controls on the FDA rows of the frozen public panel.

The charges stage reuses the Chemprop JSON for order-matched SMILES and
stereopairs. See the evidence README for the staged CPU and accelerator runs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib.metadata import version
from pathlib import Path

import numpy as np
from openff.toolkit import Molecule
from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper, RDKitToolkitWrapper
from openff.units import unit
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

SEED = 12011
COUNT = 600
MODEL = "openff-gnn-am1bcc-1.0.0.pt"
FLEX = (
    "Remdesivir",
    "Sofosbuvir",
    "Tenofovir alafenamide",
    "Atorvastatin",
    "Fosamprenavir",
    "Rosuvastatin",
    "Enalapril",
    "Lisinopril",
    "Valacyclovir",
    "Metoprolol",
    "Propranolol",
    "Fluoxetine",
    "Warfarin",
    "Tamoxifen",
    "Oseltamivir",
)
PANEL_HASH = "9f6e40ad5ec0588e02a3b6d5ae10dc872c3901e6efeaadae3e336463cea6fe47"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write(path, data):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
    tmp.replace(path)


def panel(path):
    assert sha(path.read_bytes()) == PANEL_HASH
    drugs = [r for r in csv.DictReader(path.open()) if r["cohort"] == "FDA"]
    assert len(drugs) == 50 and set(FLEX) <= {r["name"] for r in drugs}
    return drugs


def off(mol):
    m = Molecule.from_rdkit(mol, hydrogens_are_explicit=True, allow_undefined_stereo=True)
    assert [a.atomic_number for a in m.atoms] == [a.GetAtomicNum() for a in mol.GetAtoms()]
    assert {tuple(sorted((b.atom1_index, b.atom2_index))) for b in m.bonds} == {
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()
    }
    return m


def constrained_stereo(smiles):
    # Lock undefined centers once so conformer variation cannot mix configurations.
    mol = Chem.MolFromSmiles(smiles)
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=0)
    candidates = list(EnumerateStereoisomers(mol, options=opts))
    m = min(candidates, key=Chem.MolToSmiles) if candidates else mol
    assert Chem.MolToSmiles(m, isomericSmiles=False) == Chem.MolToSmiles(mol, isomericSmiles=False)
    return Chem.AddHs(m), len(candidates)


def generate(job):
    row, work = job
    d = work / row["cid"]
    d.mkdir(exist_ok=True)
    info = d / "pool.json"
    if info.exists():
        return json.loads(info.read_text())
    mol, n_options = constrained_stereo(row["smiles"])
    p = AllChem.ETKDGv3()
    p.useRandomCoords = True
    p.randomSeed = SEED
    p.numThreads = 2
    p.maxIterations = 100
    p.pruneRmsThresh = -1.0
    requested = row.get("requested", COUNT)
    ids = list(AllChem.EmbedMultipleConfs(mol, requested, p))
    if len(ids) < 5:
        raise RuntimeError((row["name"], "ETKDGv3 embeddings", len(ids)))
    xyz = np.asarray([mol.GetConformer(i).GetPositions() for i in ids])
    m = off(mol)
    assert m.n_conformers == len(xyz)
    sel = RDKitToolkitWrapper()
    result = dict(
        cid=row["cid"],
        name=row["name"],
        requested=requested,
        embedded=len(ids),
        fixed_smiles=Chem.MolToSmiles(Chem.RemoveHs(mol)),
        stereo_options=n_options,
        pool_sha256=sha(xyz.astype("<f8").tobytes()),
        n_atoms=m.n_atoms,
        selected=[],
        selection_error=None,
        first_five=list(range(5)) if row["name"] in FLEX and not row.get("state") else [],
    )
    try:
        sel.apply_elf_conformer_selection(m, percentage=2.0, limit=10, rms_tolerance=0.05 * unit.angstrom)
    except AttributeError as exc:
        if "GetMMFFPartialCharge" not in str(exc) or row["category"] != "organoboron":
            raise
        result["selection_error"] = "AttributeError: MMFF charges unavailable during ELF ranking"
    except (ValueError, RuntimeError) as exc:
        result["selection_error"] = type(exc).__name__
    else:
        for c in m.conformers or []:
            match = np.flatnonzero(np.max(abs(xyz - c.m_as(unit.angstrom)), axis=(1, 2)) < 1e-7)
            assert len(match) >= 1
            result["selected"].append(int(match[0]))
    assert len(set(result["selected"])) == len(result["selected"])
    np.save(d / "pool.npy", xyz, allow_pickle=False)
    write(info, result)
    return result


def amber_job(job):
    row, work, idx = job
    d = work / row["cid"]
    dst = d / f"am1_{idx}.json"
    xyz = np.load(d / "pool.npy", mmap_mode="r")[idx].copy()
    h = sha(xyz.astype("<f8").tobytes())
    if dst.exists():
        data = json.loads(dst.read_text())
        assert data["xyz_sha256"] == h
        return data
    mol, _ = constrained_stereo(row["smiles"])
    c = Chem.Conformer(len(xyz))
    c.SetPositions(xyz)
    mol.AddConformer(c)
    m = off(mol)
    formal = Chem.GetFormalCharge(mol)
    assert m.n_conformers == 1 and m.total_charge.m_as(unit.elementary_charge) == formal
    rec = dict(index=idx, xyz_sha256=h)
    try:
        m.assign_partial_charges(
            "am1bcc",
            toolkit_registry=AmberToolsToolkitWrapper(),
            use_conformers=m.conformers,
            strict_n_conformers=True,
        )
    except Exception as exc:
        rec.update(error=type(exc).__name__, stage="AmberTools am1bcc")
        print(row["name"], idx, type(exc).__name__, str(exc)[:260], flush=True)
    else:
        q = np.asarray(m.partial_charges.m_as(unit.elementary_charge), float)
        assert len(q) == len(xyz) and np.isfinite(q).all() and abs(q.sum() - formal) < 1e-5
        rec.update(q_e=q.tolist(), abs_sum_e=abs(float(q.sum())))
    write(dst, rec)
    return rec


def conformers(rows, work, jobs):
    work.mkdir(parents=True, exist_ok=True)
    order = sorted(rows, key=lambda r: -Chem.MolFromSmiles(r["smiles"]).GetNumHeavyAtoms())
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        pending = {pool.submit(generate, (r, work)): r for r in order}
        amber = {}
        for f in as_completed(pending):
            row = pending[f]
            meta = f.result()
            print("ELF", row["name"], meta["embedded"], meta["selected"], meta["selection_error"], flush=True)
            direct = [0] if row["category"] == "organoboron" else []
            for i in sorted(set(meta["selected"] + meta["first_five"] + direct)):
                amber[pool.submit(amber_job, (row, work, i))] = row
        for f in as_completed(amber):
            res = f.result()
            print("AM1", amber[f]["name"], res["index"], res.get("error", "ok"), flush=True)


def model_path():
    from openff.nagl_models import list_available_nagl_models

    (f,) = [p for p in list_available_nagl_models() if p.name == MODEL]
    return f


def model_info():
    from openff.toolkit import ForceField

    ff = ForceField("openff-2.3.0.offxml")
    spec = ff["NAGLCharges"].to_dict()
    assert spec["model_file"] == MODEL
    assert spec["model_file_hash"] == sha(model_path().read_bytes())
    return dict(
        sage="openff-2.3.0.offxml",
        NAGLCharges=spec,
        amber_methods=sorted(AmberToolsToolkitWrapper().supported_charge_methods),
    )


def assign(m, normalize=True):
    from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper

    m.assign_partial_charges(
        MODEL, toolkit_registry=NAGLToolkitWrapper(), normalize_partial_charges=normalize
    )
    q = np.asarray(m.partial_charges.m_as(unit.elementary_charge), dtype=float)
    assert q.shape == (m.n_atoms,) and np.isfinite(q).all()
    return q.copy()


def charge(mol, raw=True):
    m = off(mol)
    formal = Chem.GetFormalCharge(mol)
    assert formal == m.total_charge.m_as(unit.elementary_charge)
    record = dict(formal_e=formal, elements=[a.GetSymbol() for a in mol.GetAtoms()], n_atoms=m.n_atoms)
    try:
        q = assign(m)
    except ValueError as exc:
        if "forbidden element 5" not in str(exc) or "B" not in record["elements"]:
            raise
        return dict(record, error="ValueError", reason="forbidden element 5")
    record.update(q_e=q.tolist(), sum_e=float(q.sum()), abs_error_e=abs(float(q.sum()) - formal))
    if raw:
        u = assign(m, normalize=False)
        record.update(
            pre_normalization_e=u.tolist(),
            pre_abs_error_e=abs(float(u.sum()) - formal),
            normalization_max_abs_e=float(abs(q - u).max()),
        )
    return record


def explicit(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Chem.AddHs(mol)


def extend_map(heavy, mol, ref):
    perm = list(heavy)
    assert len(perm) == mol.GetNumHeavyAtoms() == ref.GetNumHeavyAtoms()
    for a in mol.GetAtoms():
        i = a.GetIdx()
        if a.GetAtomicNum() != 1:
            continue
        assert i == len(perm) and a.GetDegree() == 1
        anchor = a.GetNeighbors()[0]
        target = ref.GetAtomWithIdx(heavy[anchor.GetIdx()])

        def h(center):
            return sorted(x.GetIdx() for x in center.GetNeighbors() if x.GetAtomicNum() == 1)

        perm.append(h(target)[h(anchor).index(i)])
    assert sorted(perm) == list(range(ref.GetNumAtoms()))
    assert all(
        a.GetAtomicNum() == ref.GetAtomWithIdx(perm[a.GetIdx()]).GetAtomicNum() for a in mol.GetAtoms()
    )
    for b in mol.GetBonds():
        i, j = perm[b.GetBeginAtomIdx()], perm[b.GetEndAtomIdx()]
        assert ref.GetBondBetweenAtoms(i, j).GetBondType() == b.GetBondType()
    return perm


def kekule_code(smiles, perm):
    raw = Chem.MolFromSmiles(smiles, sanitize=False)
    return sorted(
        [
            sorted([perm[b.GetBeginAtomIdx()], perm[b.GetEndAtomIdx()]])
            for b in raw.GetBonds()
            if b.GetBondType() == Chem.BondType.DOUBLE
        ]
    )


def order_charges(d, ref, qref):
    out = []
    orig_k = kekule_code(d["smiles"], list(range(ref.GetNumHeavyAtoms())))
    for k, form in enumerate(d["random5"]):
        for source, field, mode in [
            ("smiles", "new_to_parent", "random"),
            ("kekule_smiles", "kekule_to_parent", "kekule"),
        ]:
            s = form[source]
            mol = explicit(s)
            assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(ref)
            perm = extend_map(form[field], mol, ref)
            res = charge(mol, raw=False)
            rec = dict(draw=k + 1, mode=mode, smiles=s, to_parent_all_atoms=perm)
            if mode == "kekule":
                v = kekule_code(s, form[field])
                rec.update(kekule_double_edges=v, alternate_vs_input=v != orig_k)
            if "error" in res:
                rec.update(error=res["error"], reason=res["reason"])
                assert "error" in qref
            else:
                q = np.array(res["q_e"])[np.argsort(perm)]
                err = abs(q - np.array(qref["q_e"]))
                rec.update(
                    aligned_q_e=q.tolist(),
                    abs_error_e=res["abs_error_e"],
                    max_abs_delta_e=float(err.max()),
                    argmax=int(err.argmax()),
                )
            out.append(rec)
    assert len(out) == 10
    return out


def stereocharges(entry):
    a, b = [explicit(s) for s in entry["smiles"]]
    p1, p2 = entry["new_to_common"]
    # Align the second parse to the first, with ordinal matching of attached H.
    mapping = [int(np.argsort(p1)[k]) for k in p2]
    perm = extend_map(mapping, b, a)
    l, r = charge(a, raw=False), charge(b, raw=False)
    result = dict(
        name=entry["name"], kind=entry["kind"], smiles=entry["smiles"], right_to_left=perm, left=l, right=r
    )
    if "q_e" in l and "q_e" in r:
        e = abs(np.asarray(l["q_e"]) - np.asarray(r["q_e"])[np.argsort(perm)])
        result.update(max_abs_delta_e=float(e.max()), argmax=int(e.argmax()))
    return result


def conformer_nagl(row, d):
    m, _ = constrained_stereo(row["smiles"])
    xyz = np.load(d / "pool.npy", mmap_mode="r")
    records = []
    for i in range(5):
        c = Chem.Conformer(m.GetNumAtoms())
        c.SetPositions(xyz[i])
        m.RemoveAllConformers()
        m.AddConformer(c)
        rec = charge(m, raw=False)
        assert "q_e" in rec
        records.append(rec["q_e"])
    return records


def charge_job(job):
    row, d, micro, pairs, work = job
    path = work / row["cid"] / "neural.json"
    if path.exists():
        return json.loads(path.read_text())
    ref = explicit(row["smiles"])
    parent = charge(ref)
    variants = order_charges(d, ref, parent)
    forms = []
    for m in micro:
        record = charge(explicit(m["smiles"]))
        assert record["formal_e"] == m["net"]
        forms.append(
            dict(
                method=m["method"],
                primary=m["primary"],
                smiles=m["smiles"],
                charged_atoms=m["charged_atoms"],
                **record,
            )
        )
    stereo = [stereocharges(r) for r in pairs]
    obj = dict(
        cid=int(row["cid"]),
        name=row["name"],
        category=row["category"],
        smiles=row["smiles"],
        parent=parent,
        microstates=forms,
        orders=variants,
        stereopairs=stereo,
    )
    if row["name"] in FLEX:
        obj["nagl_first_five_e"] = conformer_nagl(row, path.parent)
    write(path, obj)
    return obj


def neural(args, rows):
    payload = json.loads((args.out / "w7_chemprop_v2_audit.json").read_text())
    assert payload["model"]["panel_sha256"] == PANEL_HASH
    inputs = []
    for row, drug in zip(rows, payload["drugs"], strict=True):
        assert int(row["cid"]) == drug["cid"] and row["smiles"] == drug["smiles"]

        def select(k, name=row["name"]):
            return [x for x in payload[k] if x["name"] == name]

        inputs.append((row, drug, select("microstates"), select("stereopairs"), args.work))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        pending = [pool.submit(charge_job, j) for j in inputs]
        for f in as_completed(pending):
            r = f.result()
            print("NAGL", r["name"], r["parent"].get("abs_error_e", r["parent"].get("reason")), flush=True)


def kekule_supplement(r):
    # Enumerate bond-order alternatives even when a randomized writer sampled
    # only one matching. Compare mapped double edges before RDKit sanitization.
    m = Chem.MolFromSmiles(r["smiles"])
    out = dict(has_aromatic_bond=any(b.GetIsAromatic() for b in m.GetBonds()), supplies_alternate=False)
    if not out["has_aromatic_bond"]:
        return out
    ref = Chem.AddHs(m)
    code = kekule_code(r["smiles"], list(range(m.GetNumAtoms())))
    for candidate in Chem.ResonanceMolSupplier(m, flags=Chem.ResonanceFlags.KEKULE_ALL, maxStructs=256):
        for x in list(candidate.GetAtoms()) + list(candidate.GetBonds()):
            x.SetIsAromatic(False)
        s = Chem.MolToSmiles(candidate, canonical=False, kekuleSmiles=True)
        perm = json.loads(candidate.GetProp("_smilesAtomOutputOrder"))
        edges = kekule_code(s, perm)
        if code == edges or Chem.MolToSmiles(Chem.MolFromSmiles(s)) != Chem.MolToSmiles(m):
            continue
        new = explicit(s)
        full = extend_map(perm, new, ref)
        rec = charge(new, raw=False)
        out.update(
            smiles=s,
            to_parent_all_atoms=full,
            supplies_alternate=True,
            parent_double_edges=code,
            alt_double_edges=edges,
            result=rec,
        )
        if "q_e" in rec:
            delta = abs(np.asarray(rec["q_e"])[np.argsort(full)] - np.asarray(r["parent"]["q_e"]))
            out.update(max_abs_delta_e=float(delta.max()), argmax=int(delta.argmax()))
        break
    return out


def runtime_error(exc):
    s = str(exc)
    for key, label in (
        ("am1bccelf10", "am1bccelf10 unavailable via AmberTools"),
        ("Hard failure due to fullgraph", "fullgraph recompilation limit reached"),
        ("shape mismatch", "shape mismatch in tensor property assembly"),
        ("Got unsupported ScalarType BFloat16", "unsupported BFloat16 conversion"),
        ("to_homogenous", "to_homogenous unavailable on graph batch"),
        ("application_registry", "Dynamo guard on Pint application_registry"),
        ("dispatch key set mismatch", "Dynamo dispatch key guard on degree tensor"),
        ("same device", "mixed tensor devices"),
        ("not compiled with CUDA", "CUDA unavailable"),
        ("numpy", "array conversion failed"),
        ("Expected all tensors", "mixed tensor devices"),
        ("CUDA", "CUDA execution error"),
    ):
        if key in s:
            return dict(error=type(exc).__name__, reason=label)
    print(type(exc).__name__, s[:380], flush=True)
    return dict(error=type(exc).__name__, reason="see failing API and mode")


def api_call(call):
    try:
        x = call()
    except Exception as exc:
        return runtime_error(exc)
    return dict(shape=list(x.shape), dtype=str(x.dtype))


def forward_row(y, reference):
    dtype = str(y.dtype)
    y = y.detach().reshape(-1).double().cpu().numpy()
    assert y.shape == reference.shape and np.isfinite(y).all()
    formal_e = round(float(reference.sum()))
    assert abs(float(reference.sum()) - formal_e) < 1e-4
    return dict(
        dtype=dtype,
        q_e=y.tolist(),
        formal_e=formal_e,
        sum_e=float(y.sum()),
        abs_error_e=abs(float(y.sum()) - formal_e),
        max_abs_vs_cpu_raw_e=float(np.max(abs(y - reference))),
        rmse_vs_cpu_raw_e=float(np.mean((y - reference) ** 2) ** 0.5),
    )


def probe_forward(net, graphs, refs, device, amp, inference=True):
    import torch

    rec = []
    context = torch.inference_mode if inference else torch.no_grad
    for g, a in zip(graphs, refs, strict=True):
        try:
            with context(), torch.autocast(device, dtype=torch.bfloat16, enabled=amp):
                y = net(g)["am1bcc_charges"]
                y2 = net(g)["am1bcc_charges"]
        except Exception as exc:
            rec.append(runtime_error(exc))
        else:
            row = forward_row(y, a)
            row["repeat_max_abs_e"] = float((y.double() - y2.double()).abs().max().item())
            rec.append(row)
    return rec


def runtime(args, rows):
    import torch
    from openff.nagl.molecule._graph.molecule import GraphMolecule, GraphMoleculeBatch
    from openff.nagl.nn._models import GNNModel

    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("highest")
    device = "cuda" if args.stage.startswith("cuda") else "cpu"
    context_only = args.stage.endswith("_context")
    if device == "cuda":
        assert torch.cuda.device_count() == 1
    net = GNNModel.load(str(model_path())).eval()
    obj = dict(device=device, version=torch.__version__, model=model_info(), calls=[], modes={})
    if device == "cuda":
        obj.update(device_name=torch.cuda.get_device_name(), cuda=torch.version.cuda)
    graphs, refs, names, inputs = [], [], [], []
    for row in rows:
        p = args.work / row["cid"] / "neural.json"
        r = json.loads(p.read_text())
        if device == "cpu" and not context_only and "kekule_control" not in r:
            r["kekule_control"] = kekule_supplement(r)
            write(p, r)
        if "q_e" not in r["parent"]:
            continue
        inputs.append(dict(name=row["name"], smiles=row["smiles"], kind="parent", q=r["parent"]))
        for state in r["microstates"]:
            if state["primary"]:
                inputs.append(dict(name=row["name"], smiles=state["smiles"], kind="state", q=state))
    inputs.sort(key=lambda x: x["kind"])
    for sample in inputs:
        m = off(explicit(sample["smiles"]))
        names.append(sample["name"])
        g = GraphMolecule.from_openff(
            m, atom_features=net.config.atom_features, bond_features=net.config.bond_features
        )
        refs.append(np.asarray(sample["q"]["pre_normalization_e"]))
        if device == "cpu" and not context_only:
            rec = dict(name=sample["name"], kind=sample["kind"])
            with torch.inference_mode():
                for as_np in [True, False]:
                    rec["numpy" if as_np else "tensor"] = api_call(
                        lambda m=m, as_np=as_np: net.compute_properties(
                            m, as_numpy=as_np, check_domains=True
                        )["am1bcc_charges"]
                    )
                with torch.autocast("cpu", dtype=torch.bfloat16):
                    rec["numpy_amp"] = api_call(
                        lambda m=m: net.compute_properties(m, as_numpy=True, check_domains=True)[
                            "am1bcc_charges"
                        ]
                    )
                    rec["toolkit_amp"] = api_call(lambda m=m: assign(m))
            obj["calls"].append(rec)
        graphs.append(g)
    obj["names"] = names
    obj["kind"] = [x["kind"] for x in inputs]
    assert obj["kind"] == ["parent"] * 47 + ["state"] * 33
    if context_only:
        return context_check(net, graphs, refs, names, device, args.work)
    if device == "cpu":
        batch = GraphMoleculeBatch.from_nx_molecules(graphs[:4])
        with torch.inference_mode():
            obj["internal_batch_first_four"] = api_call(lambda: net(batch)["am1bcc_charges"])
        m = off(explicit(rows[0]["smiles"]))
        obj["am1bccelf10_api"] = api_call(
            lambda: m.assign_partial_charges("am1bccelf10", toolkit_registry=AmberToolsToolkitWrapper())
        )
    else:
        net.to(device)
        graphs = [g.to(device) for g in graphs]
    for amp in (False, True):
        key = "amp_bf16" if amp else "fp32"
        obj["modes"][key] = probe_forward(net, graphs, refs, device, amp)
        valid = [r for r in obj["modes"][key] if "q_e" in r]
        print(device, key, len(valid), max((r["abs_error_e"] for r in valid), default=None), flush=True)
    # Full-module compile is probed before the narrower Linear-only experiment.
    # No eager fallback flag is enabled.
    for amp in (False, True):
        label = "bf16" if amp else "fp32"
        obj["modes"]["no_grad_" + label] = probe_forward(net, graphs, refs, device, amp, inference=False)
        for dynamic, inference in [(True, True), (None, True), (True, False), (None, False)]:
            torch._dynamo.reset()
            torch._dynamo.utils.counters.clear()
            compiled = torch.compile(net, backend="inductor", dynamic=dynamic)
            key = (
                "compile_"
                + ("dynamic_" if dynamic else "default_")
                + ("inference_" if inference else "no_grad_")
                + label
            )
            smoke = names.index("Naproxen")
            first = probe_forward(compiled, [graphs[smoke]], [refs[smoke]], device, amp, inference)[0]
            obj[key] = dict(smoke_name=names[smoke], smoke=first)
            if "q_e" in first:
                values = probe_forward(compiled, graphs, refs, device, amp, inference)
                control = ("amp_bf16" if amp else "fp32") if inference else "no_grad_" + label
                for curr, ref in zip(values, obj["modes"][control], strict=True):
                    if "q_e" in curr and "q_e" in ref:
                        curr["max_abs_vs_matched_eager_e"] = float(
                            np.max(abs(np.asarray(curr["q_e"]) - ref["q_e"]))
                        )
                obj["modes"][key] = values
            obj[key]["unique_graphs"] = int(torch._dynamo.utils.counters["stats"]["unique_graphs"])
            obj[key]["graph_breaks"] = int(sum(torch._dynamo.utils.counters["graph_break"].values()))
            print(key, first.get("reason", "ok"), flush=True)
    torch._dynamo.reset()
    torch._dynamo.utils.counters.clear()
    linear = [module for module in net.modules() if isinstance(module, torch.nn.Linear)]
    obj["compiled_linear_count"] = len(linear)
    for module in linear:
        module.compile(backend="inductor", dynamic=True, fullgraph=True)
    for amp in (False, True):
        key = "linear_compile_bf16" if amp else "linear_compile_fp32"
        obj["modes"][key] = probe_forward(net, graphs, refs, device, amp)
        print(key, len([x for x in obj["modes"][key] if "q_e" in x]), flush=True)
        if amp and any(x.get("error") == "FailOnRecompileLimitHit" for x in obj["modes"][key]):
            obj["linear_amp_after_fp32_without_reset"] = obj["modes"][key]
            torch._dynamo.reset()
            obj["modes"][key] = probe_forward(net, graphs, refs, device, amp)
            print(key, "fresh cache", sum("q_e" in x for x in obj["modes"][key]), flush=True)
    obj["linear_unique_graphs"] = int(torch._dynamo.utils.counters["stats"]["unique_graphs"])
    obj["linear_graph_breaks"] = int(sum(torch._dynamo.utils.counters["graph_break"].values()))
    for k, records in obj["modes"].items():
        for v, base in zip(records, obj["modes"]["fp32"], strict=True):
            if "q_e" in v and "q_e" in base:
                v["max_abs_vs_device_fp32_e"] = float(np.max(abs(np.array(v["q_e"]) - base["q_e"])))
                v["abs_signed_sum_change_vs_device_fp32_e"] = abs(
                    float(np.sum(v["q_e"]) - np.sum(base["q_e"]))
                )
    write(args.work / (device + "_runtime.json"), obj)


# These are descriptive electrostatic diagnostics, not force-field energies.
DEBYE = 4.80320471257
COULOMB = 332.0637133
MOTIFS = {
    "phosphoramidate": "[NX3,NX4+]-[P](=[O])(-[O])-[O]",
    "P_N": "[P]~[N]",
    "phosphate": "[O]~[P](~[O])(~[O])~[O]",
    "sulfonamide": "[S](=[O])(=[O])~[N]",
    "sulfoxide": "[#6]~[S;X3](=[O])~[#6]",
    "carboxylate": "[O-]-[C](=[O])",
    "carboxylic_acid": "[O;H1]-[C](=[O])",
    "amide": "[O]=[C]-[N]",
    "ester": "[O]=[C]-[O;H0;+0]-[#6]",
    "protonated_N": "[#7;+1]",
    "amine": "[N;X3;!$(N-[C,S,P]=[O,S])]",
    "hydroxyl": "[O;H1]",
    "carbonyl": "[O]=[#6]",
    "organoboron": "[B]~[O]",
    "halogen": "[F,Cl,Br,I]",
}


def atom_groups(mol):
    groups = [set() for _ in mol.GetAtoms()]
    for label, smarts in MOTIFS.items():
        q = Chem.MolFromSmarts(smarts)
        assert q is not None
        for match in mol.GetSubstructMatches(q):
            for i in match:
                groups[i].add(label)
    for ring in mol.GetRingInfo().AtomRings():
        if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in ring):
            for i in ring:
                groups[i].add("heterocycle")
    for a in mol.GetAtoms():
        i = a.GetIdx()
        if a.GetIsAromatic():
            groups[i].add("aromatic")
        if a.GetFormalCharge():
            groups[i].add("formal_charge_site")
        if a.GetAtomicNum() == 1:
            groups[i].add("H_on_" + a.GetNeighbors()[0].GetSymbol())
    return [sorted(x) for x in groups]


def descriptor(q, xyz, mask):
    # Use the centroid of all atoms for both charge sets on the same geometry.
    mu = ((xyz - xyz.mean(0)) * q[:, None]).sum(0) * DEBYE
    i, j = np.triu_indices(len(q), 1)
    dist = np.linalg.norm(xyz[i] - xyz[j], axis=1)
    assert np.all(dist > 0)
    terms = COULOMB * q[i] * q[j] / dist
    return dict(
        mu_vector_D=mu.tolist(),
        mu_D=float(np.linalg.norm(mu)),
        pair_sum_kcal_mol=float(terms.sum()),
        nonlocal_sum_kcal_mol=float(terms[mask[i, j]].sum()),
    )


def spread(q, xyz, mol):
    assert q.shape == xyz.shape[:2] and len(q) == 5
    mask = Chem.GetDistanceMatrix(mol) > 2
    varying = [descriptor(v, x, mask) for v, x in zip(q, xyz, strict=True)]
    fixed = [descriptor(v, xyz[0], mask) for v in q]

    def ranges(records):
        return {
            k: float(np.ptp([x[k] for x in records]))
            for k in ("mu_D", "pair_sum_kcal_mol", "nonlocal_sum_kcal_mol")
        }

    return dict(
        max_atom_range_e=float(np.ptp(q, axis=0).max()),
        per_atom_range_e=np.ptp(q, axis=0).tolist(),
        varying_geometry=varying,
        fixed_geometry=fixed,
        range_varying_geometry=ranges(varying),
        range_fixed_geometry=ranges(fixed),
    )


def pool_data(path):
    info = json.loads((path / "pool.json").read_text())
    xyz = np.load(path / "pool.npy", mmap_mode="r")
    assert info["pool_sha256"] == sha(xyz.astype("<f8").tobytes())
    return info, xyz


def charge_files(d, ids, xyz):
    results = []
    for i in ids:
        r = json.loads((d / f"am1_{i}.json").read_text())
        assert i == r["index"] and sha(xyz[i].astype("<f8").tobytes()) == r["xyz_sha256"]
        results.append(r)
    return results


def ensemble(path, row, neural, five=None):
    info, xyz = pool_data(path)
    mol, nopt = constrained_stereo(neural["smiles"])
    assert info["fixed_smiles"] == Chem.MolToSmiles(Chem.RemoveHs(mol))
    assert info["stereo_options"] == nopt
    assert [x.GetSymbol() for x in mol.GetAtoms()] == neural["elements"]
    assert Chem.GetFormalCharge(mol) == neural["formal_e"]
    selected = info["selected"]
    obj = dict(
        pool=info,
        atom_groups=atom_groups(mol),
        element_order=neural["elements"],
        bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in mol.GetBonds()],
        formal_charges=[x.GetFormalCharge() for x in mol.GetAtoms()],
    )
    if not selected:
        assert row["category"] == "organoboron"
        obj["single_am1bcc_probe"] = charge_files(path, [0], xyz)[0]
        obj["status"] = "ELF_selection_failed"
        return obj
    sets = charge_files(path, selected, xyz)
    if len(sets) < 10:
        obj["initial_short_selection"] = sets
        path = path.parent / "expanded" / path.name
        info, xyz = pool_data(path)
        selected = info["selected"]
        assert len(selected) == 10 and info["requested"] == 3 * COUNT
        sets = charge_files(path, selected, xyz)
        obj["expanded_pool"] = info
    obj.update(elf_conformers=sets, elf_xyz_A=xyz[selected].tolist())
    if any("error" in x for x in sets):
        obj["status"] = "incomplete_AM1BCC"
        return obj
    assert len(sets) == 10
    qbatch = np.asarray([x["q_e"] for x in sets])
    qm = qbatch.mean(0)
    q = np.asarray(neural["q_e"])
    # The original and the unassigned-stereo-fixed graphs must keep the same
    # parent indices and atomic connectivity. No charge-based remapping.
    start = explicit(neural["smiles"])
    assert np.array_equal(Chem.GetAdjacencyMatrix(start), Chem.GetAdjacencyMatrix(mol))
    assert np.isfinite(qbatch).all() and np.max(abs(qbatch.sum(1) - neural["formal_e"])) < 1e-5
    diff = q - qm
    idx = int(abs(diff).argmax())
    where = np.flatnonzero(abs(diff) > 0.10).tolist()
    outliers = []
    for i in where:
        a = mol.GetAtomWithIdx(i)
        outliers.append(
            dict(
                index=i,
                element=a.GetSymbol(),
                formal_charge=a.GetFormalCharge(),
                neighbors=sorted(x.GetIdx() for x in a.GetNeighbors()),
                motifs=obj["atom_groups"][i],
                nagl_e=float(q[i]),
                elf_e=float(qm[i]),
                signed_delta_e=float(diff[i]),
            )
        )
    mask = Chem.GetDistanceMatrix(mol) > 2
    mus = [(descriptor(q, x, mask), descriptor(qm, x, mask)) for x in xyz[selected]]
    delta_mu = [a["mu_D"] - b["mu_D"] for a, b in mus]
    dvec = [np.array(a["mu_vector_D"]) - b["mu_vector_D"] for a, b in mus]
    obj.update(
        status="complete",
        elf_mean_e=qm.tolist(),
        elf_abs_sum_error_e=abs(float(qm.sum()) - neural["formal_e"]),
        elf_n=10,
        elf_max_atom_range_e=float(np.ptp(qbatch, axis=0).max()),
        signed_delta_e=diff.tolist(),
        max_abs_delta_e=float(abs(diff[idx])),
        mae_e=float(abs(diff).mean()),
        atom_rmse_e=float(np.mean(diff**2) ** 0.5),
        argmax=idx,
        argmax_element=mol.GetAtomWithIdx(idx).GetSymbol(),
        argmax_groups=obj["atom_groups"][idx],
        n_gt_0_10_e=len(outliers),
        outliers=outliers,
        dipole_pairs_NAGL_ELF=mus,
        dipole_magnitude_rmse_D=float(np.sqrt(np.mean(np.square(delta_mu)))),
        dipole_vector_rmse_D=float(np.sqrt(np.mean(np.sum(np.square(dvec), axis=1)))),
    )
    if five is not None:
        # Expanded pools retain the first five ETKDG coordinates. Always take
        # AM1-BCC results from the exact same five inputs used in the NAGL call.
        initial = path.parent.parent / path.name if "expanded_pool" in obj else path
        startinfo, original = pool_data(initial)
        assert startinfo["first_five"] == list(range(5))
        assert np.array_equal(original[:5], xyz[:5])
        qs = charge_files(initial, list(range(5)), original)
        flex = dict(ETKDGv3_xyz_A=original[:5].tolist(), single_AM1BCC=qs)
        if all("q_e" in x for x in qs):
            flex["AM1BCC"] = spread(np.asarray([x["q_e"] for x in qs]), original[:5], mol)
        flex["NAGL"] = spread(np.asarray(five), original[:5], mol)
        flex["ELF10"] = spread(np.tile(qm, (5, 1)), original[:5], mol)
        flex["NAGL_vs_parent_max_abs_e"] = float(np.max(abs(np.asarray(five) - q)))
        obj["first_five"] = flex
    return obj


def form_report(records):
    good = [r for r in records if r["status"] == "complete"]
    if not good:
        return dict(n_input=len(records), n_complete=0)
    v = np.asarray([r["max_abs_delta_e"] for r in good])
    n = [r["n_gt_0_10_e"] for r in good]

    def pooled_mu(k):
        return float(np.sqrt(np.mean([r[k] ** 2 for r in good])))

    return dict(
        n_input=len(records),
        n_complete=len(good),
        n_gt_0_10_e=int(sum(v > 0.10)),
        n_atoms=sum(len(r["elf_mean_e"]) for r in good),
        n_atoms_gt_0_10_e=sum(n),
        mean_max_delta_e=float(v.mean()),
        median_max_delta_e=float(np.median(v)),
        max_delta_e=float(v.max()),
        pooled_atom_rmse_e=float(
            np.sqrt(np.mean(np.square(np.concatenate([r["signed_delta_e"] for r in good]))))
        ),
        dipole_magnitude_rmse_D=pooled_mu("dipole_magnitude_rmse_D"),
        dipole_vector_rmse_D=pooled_mu("dipole_vector_rmse_D"),
    )


def flat(drugs):
    for r in drugs:
        p = r["parent"]
        e = r["am1bcc"]
        st = next((x for x in r["microstates"] if x["primary"]), None)

        def order(mode, forms=r["orders"]):
            return max(
                (x["max_abs_delta_e"] for x in forms if x["mode"] == mode and "max_abs_delta_e" in x),
                default=None,
            )

        row = dict(
            name=r["name"],
            cid=r["cid"],
            category=r["category"],
            n_atoms=p["n_atoms"],
            status=p.get("reason", "ok"),
            formal_e=p["formal_e"],
            sum_e=p.get("sum_e"),
            abs_sum_error_e=p.get("abs_error_e"),
            raw_abs_sum_error_e=p.get("pre_abs_error_e"),
            random_max_atom_delta_e=order("random"),
            kekule_max_atom_delta_e=order("kekule"),
            alternate_kekule_delta_e=r["kekule_control"].get("max_abs_delta_e"),
            primary_state_method=st["method"] if st else None,
            primary_state_net_e=st["formal_e"] if st else None,
            primary_state_abs_error_e=st["abs_error_e"] if st else None,
            primary_state_raw_abs_error_e=st["pre_abs_error_e"] if st else None,
            elf_status=e["status"],
            elf_count=e.get("elf_n"),
            max_abs_NAGL_minus_ELF_e=e.get("max_abs_delta_e"),
            n_atoms_gt_0_10_e=e.get("n_gt_0_10_e"),
            argmax=e.get("argmax"),
            argmax_element=e.get("argmax_element"),
            argmax_groups="|".join(e.get("argmax_groups", [])),
            atom_rmse_e=e.get("atom_rmse_e"),
            dipole_magnitude_rmse_D=e.get("dipole_magnitude_rmse_D"),
            dipole_vector_rmse_D=e.get("dipole_vector_rmse_D"),
            state_max_abs_NAGL_minus_ELF_e=r.get("state_am1bcc", {}).get("max_abs_delta_e"),
            state_dipole_magnitude_rmse_D=r.get("state_am1bcc", {}).get("dipole_magnitude_rmse_D"),
            state_n_atoms_gt_0_10_e=r.get("state_am1bcc", {}).get("n_gt_0_10_e"),
            state_elf_status=r.get("state_am1bcc", {}).get("status"),
        )
        for k in ("AM1BCC", "NAGL", "ELF10"):
            x = e.get("first_five", {}).get(k, {})
            row[k + "_5_max_atom_range_e"] = x.get("max_atom_range_e")
            row[k + "_5_mu_range_D"] = x.get("range_varying_geometry", {}).get("mu_D")
            row[k + "_5_pair_sum_range_kcal_mol"] = x.get("range_varying_geometry", {}).get(
                "pair_sum_kcal_mol"
            )
        yield row


def audit(args, rows):
    obj = dict(
        versions={
            k: version(k)
            for k in (
                "numpy",
                "scipy",
                "rdkit",
                "torch",
                "openff-toolkit",
                "openff-units",
                "openff-forcefields",
                "openff-nagl",
                "openff-nagl-models",
                "omsf-ambertools",
                "openmm",
                "pint",
                "pytorch-lightning",
                "networkx",
            )
        },
        panel_sha256=PANEL_HASH,
        model=model_info(),
        ensemble_method=dict(
            source="OpenFF RDKit ELF selection followed by AmberTools am1bcc per geometry",
            selector="lowest 2%, up to 10, 0.05 angstrom RMS tolerance",
            pool=COUNT,
            underfilled_pool=3 * COUNT,
            etkdg="ETKDGv3 random coordinates, no pruning, maxIterations 100",
            seed=SEED,
            aggregation="unweighted atom mean over 10 successful assignments",
            dipole="magnitude and vector in D, all-atom centroid origin, paired ETKDG input coordinates",
            dipole_eA_to_D=DEBYE,
            pair_sum_constant_kcal_A_per_mol_e2=COULOMB,
            pair_sum="all unordered point-charge pairs, vacuum, no cutoff, no exclusions",
            nonlocal_sum="pairs separated by more than two covalent bonds, unscaled",
            indices="zero-based RDKit input order plus Chem.AddHs, H matched by parent and ordinal",
        ),
        motifs=MOTIFS,
        comparator_order=json.loads((args.work / "amber_order.json").read_text()),
        sage_charges=json.loads((args.work / "sage.json").read_text()),
        drugs=[],
        runtime={},
    )
    obj["versions"]["python"] = platform.python_version()
    for d in ("cpu", "cuda"):
        path = args.work / (d + "_runtime.json")
        if d == "cpu" or path.exists():
            obj["runtime"][d] = json.loads(path.read_text())
            ctx = args.work / (d + "_context.json")
            if ctx.exists():
                obj["runtime"][d]["device_context"] = json.loads(ctx.read_text())
    for r in rows:
        folder = args.work / r["cid"]
        rec = json.loads((folder / "neural.json").read_text())
        assert rec["cid"] == int(r["cid"]) and "kekule_control" in rec
        rec["am1bcc"] = ensemble(
            folder, r, dict(smiles=r["smiles"], **rec["parent"]), rec.get("nagl_first_five_e")
        )
        st = [s for s in rec["microstates"] if s["primary"]]
        if st:
            (s,) = st
            rec["state_am1bcc"] = ensemble(args.work / "states" / r["cid"], r, s)
        obj["drugs"].append(rec)
    obj["parent_comparison"] = form_report([r["am1bcc"] for r in obj["drugs"]])
    obj["state_comparison"] = form_report([r["state_am1bcc"] for r in obj["drugs"] if "state_am1bcc" in r])
    tab = list(flat(obj["drugs"]))
    assert len(tab) == 50 and len([r for r in tab if r["primary_state_method"]]) == 33
    args.out.mkdir(exist_ok=True, parents=True)
    write(args.out / "w7_openff_nagl_charges.json", obj)
    with (args.out / "w7_openff_nagl_50drugs.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tab[0]))
        w.writeheader()
        w.writerows(tab)
    print(obj["parent_comparison"], obj["state_comparison"])


def example(path):
    """Single parent. Compare the public property API and the neural forward."""
    import torch
    from openff.nagl.molecule._graph.molecule import GraphMolecule
    from openff.nagl.nn._models import GNNModel

    row = next(r for r in panel(path) if r["name"] == "Naproxen")
    m = off(explicit(row["smiles"]))
    net = GNNModel.load(str(model_path())).eval()
    normal = assign(m)
    g = GraphMolecule.from_openff(
        m, atom_features=net.config.atom_features, bond_features=net.config.bond_features
    )
    with torch.inference_mode():
        tensor = api_call(
            lambda: net.compute_properties(m, as_numpy=False, check_domains=True)["am1bcc_charges"]
        )
        fp = net(g)["am1bcc_charges"].flatten().double()
        with torch.autocast("cpu", dtype=torch.bfloat16):
            api = api_call(lambda: assign(m))
            bf = net(g)["am1bcc_charges"].flatten().double()
    print(
        json.dumps(
            dict(
                name=row["name"],
                n_atoms=m.n_atoms,
                official_normalized_sum_e=float(normal.sum()),
                as_numpy_false=tensor,
                toolkit_under_autocast=api,
                raw_fp32_sum_e=float(fp.sum()),
                raw_amp_sum_e=float(bf.sum()),
                max_atom_delta_e=float((bf - fp).abs().max()),
            )
        )
    )


COMPARATOR_CONTROLS = {"Tenofovir alafenamide", "Omeprazole", "Esomeprazole", "Famotidine", "Naproxen"}


def comparator_order(job):
    """Post hoc atom-order check on one fixed geometry of each selected control."""
    row, work, draw = job
    folder = work / row["cid"]
    res = json.loads((folder / "neural.json").read_text())
    (form,) = [x for x in res["orders"] if x["mode"] == "random" and x["draw"] == draw]
    perm = form["to_parent_all_atoms"]
    info, xyz = pool_data(folder)
    if len(info["selected"]) < 10:
        folder = work / "expanded" / row["cid"]
        info, xyz = pool_data(folder)
    idx = info["selected"][0]
    (ref,) = charge_files(folder, [idx], xyz)
    mol, _ = constrained_stereo(row["smiles"])
    c = Chem.Conformer(mol.GetNumAtoms())
    c.SetPositions(xyz[idx].copy())
    mol.AddConformer(c)
    alt = Chem.RenumberAtoms(mol, perm)
    assert Chem.MolToSmiles(alt) == Chem.MolToSmiles(mol)
    assert np.array_equal(alt.GetConformer().GetPositions(), xyz[idx][perm])
    m = off(alt)
    m.assign_partial_charges(
        "am1bcc",
        toolkit_registry=AmberToolsToolkitWrapper(),
        use_conformers=m.conformers,
        strict_n_conformers=True,
    )
    y = m.partial_charges.m_as(unit.elementary_charge)[np.argsort(perm)]
    assert np.isfinite(y).all() and abs(y.sum()) < 1e-5
    return dict(
        name=row["name"],
        index=idx,
        draw=draw,
        xyz_sha256=ref["xyz_sha256"],
        aligned_e=y.tolist(),
        aligned_max_abs_delta_e=float(np.max(abs(y - ref["q_e"]))),
        max_abs_vs_nagl_e=float(np.max(abs(y - res["parent"]["q_e"]))),
    )


def comparator(args, rows):
    jobs = [(r, args.work, j) for r in rows if r["name"] in COMPARATOR_CONTROLS for j in range(1, 6)]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(comparator_order, jobs))
    assert len(results) == 25
    write(args.work / "amber_order.json", results)
    print("Fixed geometry, AM1-BCC order max", max(x["aligned_max_abs_delta_e"] for x in results))


def forcefield_chunk(job):
    from openff.toolkit import ForceField

    work, rows = job
    ff = ForceField("openff-2.3.0.offxml")
    results = []
    for row in rows:
        rec = json.loads((work / row["cid"] / "neural.json").read_text())
        variants = [("parent", dict(smiles=row["smiles"], **rec["parent"]))]
        variants.extend(("state", x) for x in rec["microstates"] if x["primary"])
        for kind, v in variants:
            mol = off(explicit(v["smiles"]))
            out = dict(name=row["name"], kind=kind, formal_e=v["formal_e"])
            try:
                charges = ff.get_partial_charges(mol)
            except Exception as exc:
                out["error"] = type(exc).__name__
                print(row["name"], kind, type(exc).__name__, str(exc).splitlines()[0][:120])
            else:
                q = np.asarray(charges.m_as(unit.elementary_charge), dtype=float)
                assert len(q) == len(v["q_e"]) and np.isfinite(q).all()
                out.update(
                    q_e=q.tolist(),
                    abs_error_e=abs(float(q.sum()) - v["formal_e"]),
                    max_abs_vs_toolkit_e=float(np.max(abs(q - v["q_e"]))),
                )
            results.append(out)
    return results


def forcefield(args, rows):
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        chunks = list(
            pool.map(forcefield_chunk, [(args.work, rows[i :: args.jobs]) for i in range(args.jobs)])
        )
    by_name = {row["name"]: i for i, row in enumerate(rows)}
    results = sorted([r for chunk in chunks for r in chunk], key=lambda v: (v["kind"], by_name[v["name"]]))
    assert len(results) == 83
    write(args.work / "sage.json", results)
    print(
        "Sage",
        sum("q_e" in r for r in results),
        max(r["max_abs_vs_toolkit_e"] for r in results if "q_e" in r),
    )


def context_check(net, graphs, refs, names, device, work):
    """Hold the graph and weights fixed, place new tensors explicitly."""
    from contextlib import nullcontext

    import torch

    net.to(device)
    graphs = [g.to(device) for g in graphs]
    idx = names.index("Naproxen")
    g = graphs[idx]
    result = dict(
        name=names[idx],
        model_device=next(net.parameters()).device.type,
        atom_features_device=g.atom_features.device.type,
        probes={},
        modes={},
    )
    for context in ("move_model_and_graph", "explicit_tensor_context"):
        rec = {}

        def record_input(layer, args, rec=rec):
            rec["last_linear_input_device"] = args[0].device.type
            rec["last_linear_weight_device"] = layer.weight.device.type
            rec["linear_calls"] = rec.get("linear_calls", 0) + 1

        handles = [
            mod.register_forward_pre_hook(record_input)
            for mod in net.modules()
            if isinstance(mod, torch.nn.Linear)
        ]
        try:
            with (
                torch.no_grad(),
                torch.device(device) if context == "explicit_tensor_context" else nullcontext(),
            ):
                q = net(g)["am1bcc_charges"]
                rec.update(forward_row(q, refs[idx]), output_device=q.device.type)
        except Exception as exc:
            rec.update(runtime_error(exc))
            trace = exc.__traceback__
            rec["nagl_call_path"] = []
            while trace is not None:
                mod = trace.tb_frame.f_globals.get("__name__", "")
                if mod.startswith("openff.nagl."):
                    rec["nagl_call_path"].append(mod + "." + trace.tb_frame.f_code.co_name)
                trace = trace.tb_next
            print(context, type(exc).__name__, str(exc).splitlines()[0][:250])
        finally:
            for handle in handles:
                handle.remove()
        result["probes"][context] = rec
        print(
            context,
            rec.get("reason", "ok"),
            rec.get("nagl_call_path", []),
            rec.get("linear_calls"),
            flush=True,
        )
    if "q_e" in result["probes"]["explicit_tensor_context"]:
        with torch.device(device):
            for amp in (False, True):
                label = "bf16" if amp else "fp32"
                scores = probe_forward(net, graphs, refs, device, amp, inference=False)
                result["modes"][label] = scores
                print("explicit", label, sum("q_e" in s for s in scores), flush=True)
    write(work / (device + "_context.json"), result)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "example":
        example(Path(sys.argv[2]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        choices=[
            "conformers",
            "charges",
            "runtime",
            "sage",
            "comparator",
            "audit",
            "cuda",
            "cpu_context",
            "cuda_context",
        ],
    )
    parser.add_argument("panel", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--exclude-cid", type=str, help="Conformer stage only, for disjoint shards")
    parser.add_argument("--only-cid", type=str, help="Conformer stage only, for disjoint shards")
    parser.add_argument("--state", action="store_true", help="Primary ionized input conformer pools")
    parser.add_argument("--expand", action="store_true", help="Expand underfilled ELF pools threefold")
    args = parser.parse_args()
    rows = panel(args.panel)
    if args.stage == "conformers":
        if args.state:
            for r in rows:
                x = json.loads((args.work / r["cid"] / "neural.json").read_text())
                primary = [s for s in x["microstates"] if s["primary"]]
                if primary:
                    (s,) = primary
                    r.update(smiles=s["smiles"], state=True)
            rows = [r for r in rows if r.get("state")]
            assert len(rows) == 33
            args.work = args.work / "states"
        if args.expand:
            rows = [
                dict(r, requested=3 * COUNT)
                for r in rows
                if 0 < len(json.loads((args.work / r["cid"] / "pool.json").read_text())["selected"]) < 10
            ]
            args.work = args.work / "expanded"
        if args.exclude_cid:
            rows = [r for r in rows if r["cid"] != args.exclude_cid]
        if args.only_cid:
            rows = [r for r in rows if r["cid"] == args.only_cid]
        assert rows
        conformers(rows, args.work, args.jobs)
    elif args.stage == "charges":
        neural(args, rows)
    elif args.stage == "sage":
        forcefield(args, rows)
    elif args.stage == "comparator":
        comparator(args, rows)
    elif args.stage in ("runtime", "cuda", "cpu_context", "cuda_context"):
        runtime(args, rows)
    else:
        audit(args, rows)


if __name__ == "__main__":
    main()
