"""Embargoed. Paired tests of Chemprop v2 on a fixed public FDA panel.

Train two deterministic regressions on RDKit descriptors solely as numerical
probes. All inference comparisons use the trained Chemprop MPNN. No physical
property measurements or out-of-sample claims are involved.
"""

from __future__ import annotations

import argparse
import ast
import contextlib
import csv
import hashlib
import io
import json
import math
import platform
import re
import subprocess
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
from pathlib import Path

import numpy as np
import torch
from chemprop import data, featurizers, models, nn
from rdkit import Chem
from rdkit.Chem import Crippen, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy.stats import kendalltau, spearmanr

SEED = 12011
TASKS = ("MolLogP", "TPSA")
PANEL_HASH = "9f6e40ad5ec0588e02a3b6d5ae10dc872c3901e6efeaadae3e336463cea6fe47"
SEAMS_HASH = "059ee067da804e9bc50b31fe8c1fa8bed8333f7bf74ad08d089eb073b3222841"
CHIRAL = {Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW}
FEAT = featurizers.SimpleMoleculeMolGraphFeaturizer()
MIRRORS = (
    "Remdesivir",
    "Sofosbuvir",
    "Tenofovir alafenamide",
    "Esomeprazole",
    "Sotorasib",
    "Adagrasib",
    "Bortezomib",
    "Ixazomib",
    "Naproxen",
    "Atorvastatin",
    "Oseltamivir",
    "Levofloxacin",
    "Amoxicillin",
    "Ampicillin",
    "Cephalexin",
    "Lisinopril",
    "Enalapril",
    "Sertraline",
    "Duloxetine",
    "Levodopa",
)
SALT = {
    n: "[Cl-]" for n in ("Propranolol", "Fluoxetine", "Sertraline", "Duloxetine", "Metformin", "Valacyclovir")
}
SALT.update(
    {
        "Warfarin": "[Na+]",
        "Fosphenytoin": "[Na+].[Na+]",
        "Fosamprenavir": "[Ca+2]",
        "Oseltamivir": "O=P(O)(O)[O-]",
        "Naproxen": "[Na+]",
        "Ibuprofen": "[Na+]",
    }
)
TAUT = (
    "Omeprazole",
    "Esomeprazole",
    "Warfarin",
    "Sofosbuvir",
    "Thalidomide",
    "Metformin",
    "Fosphenytoin",
    "Remdesivir",
    "Tenofovir alafenamide",
    "Valacyclovir",
)
EXTRA_PRIMARY = {"Warfarin", "Remdesivir", "Sofosbuvir", "Tenofovir alafenamide"}


def sha(x):
    return hashlib.sha256(x).hexdigest()


def read(w2):
    p, s = w2 / "w2_panel.csv", w2 / "w2_chem_seams_50drugs.json"
    assert sha(p.read_bytes()) == PANEL_HASH and sha(s.read_bytes()) == SEAMS_HASH
    panel = [r for r in csv.DictReader(p.open()) if r["cohort"] == "FDA"]
    seams = json.loads(s.read_text())
    assert len(panel) == 50 and len({r["cid"] for r in panel}) == 50
    assert [(r["name"], r["smiles"]) for r in panel] == [(r["name"], r["smiles"]) for r in seams["drugs"]]
    return panel, seams


def write(path, obj):
    temp = path.with_suffix(".part")
    temp.write_text(json.dumps(obj, allow_nan=False, separators=(",", ":")) + "\n")
    temp.replace(path)


def parsed(s):
    m = Chem.MolFromSmiles(s)
    assert m is not None and m.GetNumAtoms()
    return m


def tags(m):
    return {a.GetIdx(): str(a.GetChiralTag()) for a in m.GetAtoms() if a.GetChiralTag() in CHIRAL}


def to_smi(m, order=None, kekule=False):
    if order is None:
        order = list(range(m.GetNumAtoms()))
    x = Chem.RenumberAtoms(m, order)
    s = Chem.MolToSmiles(x, canonical=False, isomericSmiles=True, kekuleSmiles=kekule)
    mapping = [order[i] for i in ast.literal_eval(x.GetProp("_smilesAtomOutputOrder"))]
    assert sorted(mapping) == list(range(m.GetNumAtoms()))
    return s, mapping


def mapped_edges(g, perm):
    return {(perm[int(a)], perm[int(b)]): v for (a, b), v in zip(g.edge_index.T, g.E, strict=True)}


def random_forms(m, cid):
    rng = np.random.default_rng(SEED + int(cid))
    n = m.GetNumAtoms()
    identity = list(range(n))
    seen = {Chem.MolToSmiles(m), to_smi(m)[0]}
    ref = FEAT(m)
    orig = tags(m)
    ref_edge = mapped_edges(ref, identity)
    results, controls = [], []
    for _ in range(500):
        order = rng.permutation(n).tolist()
        s, perm = to_smi(m, order)
        if s in seen:
            continue
        new = parsed(s)
        assert Chem.MolToSmiles(new) == Chem.MolToSmiles(m)
        seen.add(s)
        g = FEAT(new)
        assert np.array_equal(g.V, FEAT(data.MoleculeDatapoint.from_smi(s).mol).V)
        now = {perm[i]: v for i, v in tags(new).items()}
        assert set(now) == set(orig)
        flips = sorted(i for i in orig if orig[i] != now[i])
        changed = np.flatnonzero(np.any(ref.V != g.V[np.argsort(perm)], axis=1)).tolist()
        assert flips == changed
        edge = mapped_edges(g, perm)
        assert edge.keys() == ref_edge.keys()
        changed_bonds = [list(k) for k in edge if not np.array_equal(edge[k], ref_edge[k])]
        # A pure graph permutation keeps the original neighbor insertion order.
        # It is a numerical control distinct from parsing the alternative SMILES.
        ctrl = Chem.RenumberAtoms(m, perm)
        gc = FEAT(ctrl)
        assert np.array_equal(gc.V, ref.V[perm])
        assert all(np.array_equal(v, ref_edge[k]) for k, v in mapped_edges(gc, list(perm)).items())
        controls.append(ctrl)
        ks, kp = to_smi(m, order, kekule=True)
        assert Chem.MolToSmiles(parsed(ks)) == Chem.MolToSmiles(m)
        results.append(
            dict(
                smiles=s,
                new_to_parent=perm,
                flipped_indices=flips,
                flipped_elements=[m.GetAtomWithIdx(i).GetSymbol() for i in flips],
                changed_directed_edges=changed_bonds,
                kekule_smiles=ks,
                kekule_to_parent=kp,
            )
        )
        if len(results) == 5:
            break
    assert len(results) == 5
    return results, controls


def metrics(a, b, names):
    a, b = np.array(a, dtype=float), np.array(b, dtype=float)
    assert len(a) == len(b) == len(names) and np.isfinite(a).all() and np.isfinite(b).all()
    i, j = [np.argsort(-x, kind="stable")[:10].tolist() for x in (a, b)]
    diff = abs(a - b)
    return dict(
        n=len(a),
        max_abs=float(diff.max()),
        max_drug=names[int(diff.argmax())],
        rmse=float(np.mean(diff**2) ** 0.5),
        nonzero=int(np.count_nonzero(diff)),
        n_gt_1e_5=int(sum(diff > 1e-5)),
        spearman=float(spearmanr(a, b).statistic),
        kendall_tau_b=float(kendalltau(a, b).statistic),
        top10_jaccard=len(set(i) & set(j)) / len(set(i) | set(j)),
        top10_replacements=len(set(i) - set(j)),
        top10_positions_changed=sum(u != v for u, v in zip(i, j, strict=True)),
        enter=[names[k] for k in j if k not in i],
        leave=[names[k] for k in i if k not in j],
        top10=[names[k] for k in j],
    )


def compare(a, b, names):
    return {t: metrics(a[:, i], b[:, i], names) for i, t in enumerate(TASKS)}


def batchset(mols, size=64, workers=0, y=None):
    pts = [data.MoleculeDatapoint(m, None if y is None else y[i]) for i, m in enumerate(mols)]
    ds = data.MoleculeDataset(pts, FEAT)
    return data.build_dataloader(ds, batch_size=size, num_workers=workers, shuffle=False, drop_last=False)


@torch.inference_mode()
def predict(model, mols, size=64, workers=0, device="cpu", amp=False):
    y = []
    for b in batchset(mols, size, workers):
        b.bmg.to(device)
        with torch.autocast(device, dtype=torch.bfloat16, enabled=amp):
            out = model(b.bmg)
        y.append(out.float().cpu().numpy())
    a = np.concatenate(y).astype(float)
    assert a.shape == (len(mols), 2) and np.isfinite(a).all()
    return a


def fit(mols, target, seed=SEED):
    torch.manual_seed(seed)
    np.random.seed(seed)
    mu, scale = target.mean(0), target.std(0)
    z = ((target - mu) / scale).astype(np.float32)
    mp = nn.BondMessagePassing(d_h=64, depth=3, dropout=0)
    head = nn.RegressionFFN(
        n_tasks=2,
        input_dim=64,
        hidden_dim=64,
        n_layers=1,
        dropout=0,
        output_transform=nn.UnscaleTransform(mu, scale),
    )
    model = models.MPNN(mp, nn.MeanAggregation(), head, batch_norm=False)
    opt = torch.optim.Adam(model.parameters(), lr=0.004, foreach=False)
    (batch,) = batchset(mols, y=z)
    loss = []
    model.train()
    for epoch in range(320):
        if epoch in (220, 290):
            opt.param_groups[0]["lr"] *= 0.25
        opt.zero_grad(set_to_none=True)
        pred = model(batch.bmg)
        v = torch.mean((pred - batch.Y) ** 2)
        v.backward()
        opt.step()
        loss.append(float(v.detach()))
    model.eval()
    state = sha(
        b"".join(
            k.encode() + v.detach().cpu().numpy().tobytes() for k, v in sorted(model.state_dict().items())
        )
    )
    return model, state, loss


def train(mols, panel, work):
    labels = np.array([[Crippen.MolLogP(m), rdMolDescriptors.CalcTPSA(m)] for m in mols])
    table = "cid,MolLogP,TPSA\n" + "".join(
        f"{r['cid']},{x!r},{y!r}\n" for r, (x, y) in zip(panel, labels.tolist(), strict=True)
    )
    model, state, curve = fit(mols, labels)
    other, repeat, curve2 = fit(mols, labels)
    assert state == repeat and curve == curve2
    p = work / "probe.pt"
    models.save_model(p, model, output_columns=list(TASKS))
    torch.save(model.state_dict(), work / "state.pt")
    loaded = models.MPNN.load_from_file(p, map_location="cpu").eval()
    base = predict(model, mols)
    assert np.array_equal(base, predict(loaded, mols)) and np.array_equal(base, predict(other, mols))
    return loaded, dict(
        architecture="BondMessagePassing(64,depth=3), MeanAggregation, RegressionFFN(64,2)",
        dataset_url_template="https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
        panel_sha256=PANEL_HASH,
        target_csv_sha256=sha(table.encode()),
        target_csv=table,
        descriptor_calls=["Crippen.MolLogP", "rdMolDescriptors.CalcTPSA"],
        task_order=TASKS,
        seed=SEED,
        epochs=len(curve),
        batch_size=len(mols),
        targets_zscored=True,
        adam_lr=[0.004, 0.001, 0.00025],
        zero_based_lr_steps=[220, 290],
        state_sha256=state,
        second_training_state_sha256=repeat,
        training_mse_z=curve,
        in_sample_rmse=np.sqrt(np.mean((base - labels) ** 2, axis=0)).tolist(),
        reload_max_abs=float(np.max(abs(base - predict(loaded, mols)))),
        scope="In-sample descriptor fitting only. No measured solubility, LogD or ADMET labels.",
    )


def sensitivity(obj, mols, names):
    """Separate sensitivity to initialization from the exact graph test."""
    labels = np.array([[Crippen.MolLogP(m), rdMolDescriptors.CalcTPSA(m)] for m in mols])
    draws = [[parsed(d["random5"][k]["smiles"]) for d in obj["drugs"]] for k in range(5)]
    records = []
    for seed in range(SEED + 1, SEED + 5):
        net, state, losses = fit(mols, labels, seed=seed)
        base = predict(net, mols, 1)
        ys = [predict(net, x, 1) for x in draws]
        records.append(
            dict(
                seed=seed,
                state_sha256=state,
                final_mse_z=losses[-1],
                in_sample_rmse=np.sqrt(np.mean((base - labels) ** 2, axis=0)).tolist(),
                parent_y=base.tolist(),
                draw_y=[y.tolist() for y in ys],
                vs_parent=[compare(base, y, names) for y in ys],
            )
        )
    return records


def experiment_modes(model, mols, names, device):
    # Shape changes in DataLoader workers are kept out of the compiled call.
    model.to(device)
    torch.set_float32_matmul_precision("highest")
    base = predict(model, mols, 1, device=device)
    tests = []
    config = [(b, w, False, False) for b in (1, 32, 64) for w in (0, 4)]
    config += [(b, 0, True, False) for b in (1, 32, 64)]
    config += [(64, 0, False, True), (64, 0, True, True)]
    for bs, w, amp, compiled in config:
        row = dict(batch=bs, num_workers=w, amp_bfloat16=amp, compiled=compiled)
        print(device, row, flush=True)
        m = model
        if compiled:
            torch._dynamo.reset()
            torch._dynamo.utils.counters.clear()
            m = torch.compile(model, backend="inductor", dynamic=False)
        try:
            y = predict(m, mols, bs, w, device, amp)
            y2 = predict(m, mols, bs, w, device, amp)
        except Exception as e:
            if not (compiled or amp):
                raise
            row.update(failure=type(e).__name__, message=short_error(str(e)))
            print("failed", type(e).__name__, str(e)[:420])
        else:
            row.update(
                predictions=y.tolist(),
                vs_fp32_batch1=compare(base, y, names),
                repeat_max_abs=float(np.max(abs(y - y2))),
            )
        if compiled:
            row["unique_graphs"] = int(torch._dynamo.utils.counters["stats"]["unique_graphs"])
            row["graph_break_count"] = int(sum(torch._dynamo.utils.counters["graph_break"].values()))
        tests.append(row)
    return tests


def short_error(msg):
    msg = next((s for s in msg.splitlines() if s.strip()), "")
    msg = re.sub(r"(/[^ \n\"']+)+", "<path>", msg)
    return re.sub(r"0x[0-9a-fA-F]+", "<address>", msg)[:200]


def vector_rows(a, b):
    return [
        {
            "index": int(i),
            "columns": np.flatnonzero(a[i] != b[i]).tolist(),
            "left": a[i].tolist(),
            "right": b[i].tolist(),
        }
        for i in np.flatnonzero(np.any(a != b, axis=1))
    ]


def graph(m):
    g = FEAT(m)
    return dict(
        atom_vectors=g.V.tolist(),
        directed_bond_vectors=g.E.tolist(),
        edge_index=g.edge_index.tolist(),
        reverse=g.rev_edge_index.tolist(),
    )


def pair(model, name, kind, a, b, **meta):
    left, right = FEAT(a), FEAT(b)
    # CX bond directions may reverse the storage order of a directed pair.
    rev = {tuple(v): i for i, v in enumerate(right.edge_index.T)}
    perm = [rev[tuple(v)] for v in left.edge_index.T]
    assert len(set(perm)) == right.E.shape[0]
    aligned = right.E[perm]
    assert np.array_equal(left.rev_edge_index, right.rev_edge_index)
    assert Chem.MolToSmiles(a, isomericSmiles=False) == Chem.MolToSmiles(b, isomericSmiles=False)
    if kind == "axial":
        sa, sb = meta["cx"]
        pa = pb = list(range(a.GetNumAtoms()))
    else:
        sa, pa = to_smi(a)
        sb, pb = to_smi(b)
        assert Chem.MolToSmiles(a) != Chem.MolToSmiles(b)
        assert Chem.MolToSmiles(parsed(sa)) == Chem.MolToSmiles(a)
        assert Chem.MolToSmiles(parsed(sb)) == Chem.MolToSmiles(b)
    atom_changes = vector_rows(left.V, right.V)
    bond_changes = vector_rows(left.E, aligned)
    y = predict(model, [a, b], 1)
    ys = predict(model, [data.MoleculeDatapoint.from_smi(s).mol for s in (sa, sb)], 1)
    return dict(
        name=name,
        kind=kind,
        smiles=[sa, sb],
        new_to_common=[pa, pb],
        graph_equal=not atom_changes and not bond_changes,
        right_edge_order_for_left=perm if not np.array_equal(left.edge_index, right.edge_index) else None,
        changed_atom_vectors=atom_changes,
        changed_directed_bond_vectors=bond_changes,
        atom_max_abs=float(np.max(abs(left.V - right.V))),
        bond_max_abs=float(np.max(abs(left.E - aligned))),
        input_order_predictions=y.tolist(),
        abs_delta=abs(y[1] - y[0]).tolist(),
        written_smiles_predictions=ys.tolist(),
        written_smiles_abs_delta=abs(ys[1] - ys[0]).tolist(),
        **meta,
    )


def stereopairs(model, rows, mols, seams):
    result = []
    de = Chem.BondStereo
    for r, m in zip(rows, mols, strict=True):
        name = r["name"]
        centers = list(tags(m))
        if name in MIRRORS:
            other = Chem.Mol(m)
            assert centers
            for i in centers:
                other.GetAtomWithIdx(i).InvertChirality()
            Chem.AssignStereochemistry(other, cleanIt=True, force=True)
            result.append(
                pair(
                    model,
                    name,
                    "mirror",
                    m,
                    other,
                    centers=centers,
                    elements=[m.GetAtomWithIdx(i).GetSymbol() for i in centers],
                )
            )
        for element in ("C", "P", "S"):
            sites = [i for i in centers if m.GetAtomWithIdx(i).GetSymbol() == element]
            if sites:
                other = Chem.Mol(m)
                other.GetAtomWithIdx(sites[0]).InvertChirality()
                Chem.AssignStereochemistry(other, cleanIt=True, force=True)
                result.append(
                    pair(
                        model,
                        name,
                        "single_" + element,
                        m,
                        other,
                        centers=sites[:1],
                        relation="mirror" if len(centers) == 1 else "epimer",
                    )
                )
        for bond in m.GetBonds():
            if bond.GetStereo() not in (de.STEREOE, de.STEREOZ):
                continue
            i = bond.GetIdx()
            other = Chem.Mol(m)
            bo = other.GetBondWithIdx(i)
            bo.SetStereo(de.STEREOZ if bond.GetStereo() == de.STEREOE else de.STEREOE)
            for x in other.GetBonds():
                if x.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT):
                    x.SetBondDir(Chem.BondDir.NONE)
            Chem.SetDoubleBondNeighborDirections(other)
            kind = (
                "alkene_EZ"
                if {bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol()} == {"C"}
                else "imine_EZ"
            )
            result.append(
                pair(model, name, kind, m, other, bond=i, stereo=[str(bond.GetStereo()), str(bo.GetStereo())])
            )
    for r in seams["axial_controls"]["cases"]:
        a, b = (parsed(s) for s in r["cx"])
        axial = [[str(q.GetStereo()) for q in x.GetBonds() if "ATROP" in str(q.GetStereo())] for x in (a, b)]
        assert axial == r["parsed_axis_labels"] and axial[0] != axial[1]
        (i,) = [q.GetIdx() for q in a.GetBonds() if "ATROP" in str(q.GetStereo())]
        result.append(
            pair(
                model,
                r["name"],
                "axial",
                a,
                b,
                cx=r["cx"],
                stereo=axial,
                bond=i,
                axis_vector_left=FEAT(a).E[2 * i].tolist(),
                axis_vector_right=FEAT(b).E[2 * i].tolist(),
            )
        )
    assert sum(r["kind"] == "mirror" for r in result) == 20
    return result


def predict_smi(model, s):
    return predict(model, [data.MoleculeDatapoint.from_smi(s).mol], 1)[0]


def representation(model, rows, mols, seams):
    forms, salts, tautomers = [], [], []
    for r, m, d in zip(rows, mols, seams["drugs"], strict=True):
        name = r["name"]
        parent = Chem.MolToSmiles(m)
        base = predict_smi(model, parent)
        for method in ("openbabel", "dimorphite"):
            x = d["pH7_4"][method]
            if not x["charged_atoms"]:
                continue
            ion = Chem.MolToSmiles(parsed(x["smiles"]))
            assert Chem.GetFormalCharge(parsed(ion)) == x["net"]
            active = method == "openbabel" or name in EXTRA_PRIMARY
            y = predict_smi(model, ion)
            forms.append(
                dict(
                    name=name,
                    cid=int(r["cid"]),
                    primary=active,
                    method=method,
                    smiles=ion,
                    original_rule_smiles=x["smiles"],
                    net=x["net"],
                    charged_atoms=x["charged_atoms"],
                    canonical_parent=parent,
                    parent_prediction=base.tolist(),
                    prediction=y.tolist(),
                    abs_delta=abs(y - base).tolist(),
                )
            )
        if name in SALT:
            ion = Chem.MolToSmiles(parsed(d["pH7_4"]["dimorphite"]["smiles"]))
            ion_y = predict_smi(model, ion)
            counter = [SALT[name]]
            if name == "Propranolol":
                counter.append("CS(=O)(=O)[O-]")
            for anion in counter:
                salt = ion + "." + anion
                with (
                    warnings.catch_warnings(record=True) as warns,
                    contextlib.redirect_stderr(io.StringIO()) as err,
                ):
                    warnings.simplefilter("always")
                    sm = data.MoleculeDatapoint.from_smi(salt).mol
                    y = predict(model, [sm], 1)[0]
                fragments = Chem.GetMolFrags(sm)
                assert len(fragments) >= 2 and Chem.GetFormalCharge(sm) == 0
                assert FEAT(sm).V.shape[0] == sum(map(len, fragments))
                salts.append(
                    dict(
                        name=name,
                        salt_smiles=salt,
                        ion_smiles=ion,
                        counterion=anion,
                        ion_net=Chem.GetFormalCharge(parsed(ion)),
                        neutral_parent=parent,
                        component_atom_counts=list(map(len, fragments)),
                        graph_atoms=len(FEAT(sm).V),
                        python_warning_types=[w.category.__name__ for w in warns],
                        python_stderr_chars=len(err.getvalue()),
                        neutral_y=base.tolist(),
                        ion_y=ion_y.tolist(),
                        salt_y=y.tolist(),
                        abs_delta_vs_ion=abs(y - ion_y).tolist(),
                        abs_delta_vs_parent=abs(y - base).tolist(),
                    )
                )
        if name in TAUT:
            t = rdMolStandardize.TautomerEnumerator()
            t.SetRemoveSp3Stereo(False)
            t.SetRemoveBondStereo(False)
            options = []
            for x in t.Enumerate(m):
                if Chem.MolToSmiles(x) == parent or tags(x) != tags(m):
                    continue
                assert rdMolDescriptors.CalcMolFormula(m) == rdMolDescriptors.CalcMolFormula(x)
                # Prefer the fewest changed bond orders, then lexical SMILES.
                changed = sum(
                    a.GetBondType() != b.GetBondType()
                    for a, b in zip(m.GetBonds(), x.GetBonds(), strict=True)
                )
                options.append((changed, Chem.MolToSmiles(x), x))
            k, s, x = min(options, key=lambda z: z[:2])
            y = predict(model, [m, x], 1)
            ys = predict_smi(model, s)
            tautomers.append(
                dict(
                    name=name,
                    smiles=[parent, s],
                    changed_bond_orders=k,
                    matched_index_y=y.tolist(),
                    abs_delta=abs(y[1] - y[0]).tolist(),
                    canonical_y=[base.tolist(), ys.tolist()],
                    canonical_abs_delta=abs(ys - base).tolist(),
                )
            )
    assert sum(x["primary"] for x in forms) == 33 and len(tautomers) == 10
    return dict(microstates=forms, salts=salts, tautomers=tautomers)


def order_test(model, rows, mols, names):
    records, controls = zip(
        *(random_forms(m, r["cid"]) for r, m in zip(rows, mols, strict=True)), strict=True
    )
    base = predict(model, mols, 1)
    canon = predict(model, [parsed(Chem.MolToSmiles(m)) for m in mols], 1)
    trial = []
    for k in range(5):
        shuffled = [data.MoleculeDatapoint.from_smi(f[k]["smiles"]).mol for f in records]
        canonical = [parsed(Chem.MolToSmiles(m)) for m in shuffled]
        ctrl = [c[k] for c in controls]
        y, yp, yc = [predict(model, x, 1) for x in (shuffled, ctrl, canonical)]
        assert np.array_equal(yc, canon)
        trial.append(
            dict(
                draw=k + 1,
                vs_panel=compare(base, y, names),
                pure_permutation=compare(base, yp, names),
                canonical_vs_canonical=compare(canon, yc, names),
            )
        )
        for i in range(len(mols)):
            records[i][k].update(
                prediction=y[i].tolist(),
                abs_delta=abs(y[i] - base[i]).tolist(),
                permutation_y=yp[i].tolist(),
                permutation_abs_delta=abs(yp[i] - base[i]).tolist(),
                canonical_y=yc[i].tolist(),
            )
    drugs = []
    for i, (r, m, f) in enumerate(zip(rows, mols, records, strict=True)):
        ys = np.array([x["prediction"] for x in f])
        drugs.append(
            dict(
                name=r["name"],
                cid=int(r["cid"]),
                category=r["category"],
                smiles=r["smiles"],
                canonical=Chem.MolToSmiles(m),
                chiral_tags=tags(m),
                parent_y=base[i].tolist(),
                canonical_y=canon[i].tolist(),
                random5=f,
                max_abs_delta=np.abs(ys - base[i]).max(0).tolist(),
                random_range=np.ptp(ys, axis=0).tolist(),
                max_flip_count=max(len(x["flipped_indices"]) for x in f),
                graph=graph(m),
            )
        )
    return drugs, trial


# Each invocation is a fresh interpreter with its own process exit status.
# The only files loaded here are the probe and state_dict written by train().
CHILD = """
import csv, json, sys, torch
from pathlib import Path
kind, path, source = sys.argv[1:4]
if kind.startswith('torch_'):
    flag = kind.split('_')[1]
    opt = {} if flag == 'default' else {'weights_only':flag=='true'}
    result = torch.load(path, map_location='cpu', **opt)
    print('RESULT '+json.dumps({'loaded':type(result).__name__}))
else:
    from chemprop import data,models
    model = models.MPNN.load_from_file(path, map_location='cpu').eval()
    if kind == 'official':
        print('RESULT '+json.dumps({'loaded':type(model).__name__}))
    else:
        rows = list(csv.DictReader(open(source)))
        ds = data.MoleculeDataset([data.MoleculeDatapoint.from_smi(r['smiles']) for r in rows])
        loader = data.build_dataloader(ds, shuffle=False, batch_size=int(sys.argv[4]), num_workers=0, drop_last=False)
        with torch.inference_mode():
            y = torch.cat([model(b.bmg) for b in loader]).numpy().tolist()
        print('RESULT '+json.dumps({'predictions':y, 'rdkit_atoms':[r.mol.GetNumAtoms() for r in ds.data],
          'graph_nodes':[len(ds[i].mg.V) for i in range(len(ds))],
          'nonzero_node_entries':[int((ds[i].mg.V!=0).sum()) for i in range(len(ds))]}))
"""


def cli_tests(work, rows, reps):
    inputs = {x["name"]: x["smiles"] for x in rows}
    normal = [(r["name"], r["smiles"]) for r in rows if r["category"] in ("organoboron", "macrocycle")]
    normal += [
        ("Naproxen sodium", next(x["salt_smiles"] for x in reps["salts"] if x["name"] == "Naproxen")),
        (
            "Fosamprenavir calcium",
            next(x["salt_smiles"] for x in reps["salts"] if x["name"] == "Fosamprenavir"),
        ),
    ]
    base = ("Ibuprofen", inputs["Ibuprofen"])
    # The malformed example is this same parent with an unclosed ring.
    cases = dict(
        edge_and_duplicates=[base] + normal + [base],
        bad_ring=[base, ("unclosed_ring", base[1] + "1"), base],
        empty_cell=[base, ("empty", ""), base],
        salts=[(r["name"], r["salt_smiles"]) for r in reps["salts"]],
    )
    tasks = []
    for key, vals in cases.items():
        path = work / (key + ".csv")
        with path.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["id", "smiles"])
            w.writerows((i, s) for i, (_, s) in enumerate(vals))
        for tool in ("api", "cli"):
            tasks.append((tool, key, path, vals))
    for tag, vs in [
        ("first", [("empty", ""), base, base]),
        ("last", [base, base, ("empty", "")]),
        ("alone", [("empty", "")]),
        ("middle_singleton", cases["empty_cell"]),
    ]:
        key = "empty_" + tag
        path = work / (key + ".csv")
        with path.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["id", "smiles"])
            w.writerows((i, s) for i, (_, s) in enumerate(vs))
        tasks.append(("api", key, path, vs))
    tasks += [
        (f"torch_{flag}", stem, None, [])
        for stem in ("probe", "state")
        for flag in ("default", "true", "false")
    ]
    tasks.append(("official", "probe", None, []))

    def invoke(job):
        tool, key, path, vals = job
        output = work / (key + "_pred.csv")
        probe = work / ("state.pt" if key == "state" else "probe.pt")
        bs = 1 if key == "empty_middle_singleton" else 32
        if tool == "cli":
            output.unlink(missing_ok=True)
            cmd = [
                str(Path(sys.executable).with_name("chemprop")),
                "predict",
                "-i",
                str(path),
                "-o",
                str(output),
                "-s",
                "smiles",
                "--model-paths",
                str(probe),
                "--accelerator",
                "cpu",
                "-n",
                "0",
                "-b",
                "32",
            ]
        else:
            cmd = [sys.executable, "-B", "-c", CHILD, tool, str(probe), str(path), str(bs)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        logs = proc.stderr + "\n" + proc.stdout
        lines = [z for z in logs.splitlines() if re.match(r"^([\w.]+(?:Error|Exception)):", z)]
        result = dict(
            tool=tool,
            case=key,
            exit_code=proc.returncode,
            exception=lines[-1].split(":", 1)[0] if lines else None,
            warnings=sorted(set(re.findall(r"(\w*Warning):", logs))),
            parse_error_observed="SMILES Parse Error" in logs,
            salt_warning=any(
                re.search(r"salt|fragment|disconnect", line, re.I)
                for line in logs.splitlines()
                if "warn" in line.lower()
            ),
        )
        if vals:
            result.update(
                n_input=len(vals),
                rows=vals,
                batch_size=bs,
                n_returned=0,
                predictions=None,
                nonfinite_rows=None,
                row_ids=None,
            )
        pred = None
        if tool == "cli" and output.exists():
            with output.open() as f:
                recs = list(csv.DictReader(f))
            result["row_ids"] = [int(r["id"]) for r in recs]
            pred = [[float(r[t]) if r[t] else math.nan for t in TASKS] for r in recs]
        elif tool != "cli" and proc.returncode == 0:
            (res,) = [json.loads(z[7:]) for z in proc.stdout.splitlines() if z.startswith("RESULT ")]
            if "predictions" in res:
                pred = res["predictions"]
                result.update(
                    rdkit_atoms=res["rdkit_atoms"],
                    graph_nodes=res["graph_nodes"],
                    nonzero_node_entries=res["nonzero_node_entries"],
                )
            else:
                result.update(res)
        if pred is not None:
            result.update(
                n_returned=len(pred),
                nonfinite_rows=[i for i, p in enumerate(pred) if not np.isfinite(p).all()],
                predictions=[[v if math.isfinite(v) else None for v in p] for p in pred],
            )
        if proc.returncode:
            print("exit", tool, key, proc.returncode, lines[-1][:180] if lines else logs[-150:])
        return result

    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(invoke, tasks))
    return records


def summary(obj):
    results = []
    for r in obj["drugs"]:

        def sel(seq, name=r["name"]):
            return [x for x in seq if x["name"] == name]

        stereo = sel(obj["stereopairs"])
        states = sel(obj["microstates"])
        primary = next((x for x in states if x["primary"]), None)
        f = r["random5"]
        results.append(
            dict(
                name=r["name"],
                cid=r["cid"],
                category=r["category"],
                chiral_centers=len(r["chiral_tags"]),
                n_orderings_with_tag_flip=sum(bool(x["flipped_indices"]) for x in f),
                n_total_flipped_tags=sum(len(x["flipped_indices"]) for x in f),
                n_orderings_with_bond_change=sum(bool(x["changed_directed_edges"]) for x in f),
                MolLogP=r["parent_y"][0],
                TPSA=r["parent_y"][1],
                max_abs_order_MolLogP=r["max_abs_delta"][0],
                max_abs_order_TPSA=r["max_abs_delta"][1],
                range5_MolLogP=r["random_range"][0],
                range5_TPSA=r["random_range"][1],
                max_abs_permutation_MolLogP=max(x["permutation_abs_delta"][0] for x in f),
                mirror_abs_MolLogP=next((x["abs_delta"][0] for x in stereo if x["kind"] == "mirror"), None),
                single_P_abs_MolLogP=next(
                    (x["abs_delta"][0] for x in stereo if x["kind"] == "single_P"), None
                ),
                max_EZ_abs_MolLogP=max(
                    (x["abs_delta"][0] for x in stereo if x["kind"] == "alkene_EZ"), default=None
                ),
                axial_graph_equal=next((x["graph_equal"] for x in stereo if x["kind"] == "axial"), None),
                primary_pH_rule=primary["method"] if primary else None,
                state_abs_MolLogP=primary["abs_delta"][0] if primary else None,
                max_salt_vs_ion_abs_MolLogP=max(
                    (x["abs_delta_vs_ion"][0] for x in sel(obj["salts"])), default=None
                ),
                tautomer_abs_MolLogP=next((x["abs_delta"][0] for x in sel(obj["tautomers"])), None),
            )
        )
    return results


def cip(m):
    # RDKit's CIP labeler gives an order-independent test orthogonal to the
    # SMILES writer and to the local chiral tag consumed by the featurizer.
    u = Chem.Mol(m)
    for a in u.GetAtoms():
        if a.HasProp("_CIPCode"):
            a.ClearProp("_CIPCode")
    Chem.AssignCIPLabels(u)
    return {
        i: u.GetAtomWithIdx(i).GetProp("_CIPCode") for i in tags(m) if u.GetAtomWithIdx(i).HasProp("_CIPCode")
    }


def order_controls(obj, model, mols, names):
    by_name = {x["name"]: x for x in obj["drugs"]}
    # Neutralize the parsed state *in its current atom order*. This isolates
    # protonation differences from an independently written parent SMILES.
    uncharger = rdMolStandardize.Uncharger()
    for item in obj["microstates"]:
        ion = parsed(item["smiles"])
        neutral = uncharger.uncharge(ion)
        assert Chem.MolToSmiles(neutral) == item["canonical_parent"]
        assert tags(neutral) == tags(ion)
        a, b = FEAT(neutral), FEAT(ion)
        assert np.array_equal(a.edge_index, b.edge_index)
        left = predict(model, [neutral], 1)[0]
        item.update(
            matched_neutral_y=left.tolist(),
            matched_abs_delta=abs(np.array(item["prediction"]) - left).tolist(),
            changed_atom_indices=np.flatnonzero(np.any(a.V != b.V, axis=1)).tolist(),
        )

    def reparse(s):
        return data.MoleculeDatapoint.from_smi(s, reorder_atoms=True).mol

    reordered_base = predict(model, [reparse(by_name[k]["smiles"]) for k in names], 1)
    for k in range(5):
        y = predict(model, [reparse(by_name[n]["random5"][k]["smiles"]) for n in names], 1)
        obj["order_rank"][k]["chemprop_reorder_atoms"] = compare(reordered_base, y, names)
        for i, n in enumerate(names):
            d = by_name[n]
            f = d["random5"][k]
            original = cip(mols[i])
            now = {f["new_to_parent"][j]: label for j, label in cip(parsed(f["smiles"])).items()}
            assert original == now, (n, f["smiles"])
            d["parent_CIP"] = original
            f["CIP_matches"] = True
            d["reorder_atoms_y"] = reordered_base[i].tolist()
            f["reorder_atoms_y"] = y[i].tolist()
    # Can the *opposite* graph be made feature-identical to the parent by
    # changing only the atom order? No fitted weights enter the identity test.
    for case in obj["stereopairs"]:
        if case["kind"] not in ("mirror", "single_P"):
            continue
        parent = by_name[case["name"]]
        m = parsed(parent["smiles"])
        opp = Chem.Mol(m)
        for j in case["centers"]:
            opp.GetAtomWithIdx(j).InvertChirality()
        Chem.AssignStereochemistry(opp, cleanIt=True, force=True)
        assert Chem.MolToSmiles(opp) == Chem.MolToSmiles(parsed(case["smiles"][1]))
        orig = FEAT(m)
        edge = mapped_edges(orig, list(range(m.GetNumAtoms())))
        records, _ = random_forms(opp, parent["cid"])
        case["opposite_CIP"] = cip(opp)
        case["opposite_random5"] = []
        for rec in records:
            alt = parsed(rec["smiles"])
            perm = rec["new_to_parent"]
            g = FEAT(alt)
            v = np.array_equal(orig.V, g.V[np.argsort(perm)])
            edges = mapped_edges(g, perm)
            equal = v and edge.keys() == edges.keys() and all(np.array_equal(edge[k], edges[k]) for k in edge)
            y = predict(model, [alt], 1)[0]
            case["opposite_random5"].append(
                dict(
                    smiles=rec["smiles"],
                    new_to_parent=perm,
                    graph_equal_to_parent=equal,
                    prediction=y.tolist(),
                    abs_delta_vs_parent=abs(y - parent["parent_y"]).tolist(),
                )
            )
    return obj


def example(w2):
    """Minimal graph collision, independent of training and accelerators."""
    r = next(x for x in read(w2)[0] if x["name"] == "Naproxen")
    parent = parsed(r["smiles"])
    (i,) = tags(parent)
    mirror = Chem.Mol(parent)
    mirror.GetAtomWithIdx(i).InvertChirality()
    Chem.AssignStereochemistry(mirror, cleanIt=True, force=True)
    base = FEAT(parent)
    assert not np.array_equal(base.V, FEAT(mirror).V)
    identity = list(range(parent.GetNumAtoms()))
    e = mapped_edges(base, identity)
    for x in random_forms(mirror, r["cid"])[0]:
        m = parsed(x["smiles"])
        p = x["new_to_parent"]
        g = FEAT(m)
        if np.array_equal(g.V[np.argsort(p)], base.V):
            assert cip(m)[p.index(i)] != cip(parent)[i]
            alt = mapped_edges(g, p)
            assert e.keys() == alt.keys() and all(np.array_equal(e[k], alt[k]) for k in e)
            print(
                json.dumps(
                    dict(
                        parent=r["smiles"],
                        opposite=x["smiles"],
                        new_to_parent=p,
                        cip=[cip(parent)[i], cip(m)[p.index(i)]],
                        mapped_graph_equal=True,
                    )
                )
            )
            return
    raise AssertionError("Graph collision absent in the frozen five writes")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "example":
        example(Path(sys.argv[2]))
        return
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["cpu", "cuda", "interfaces", "order", "seeds"])
    for d in ("w2", "work", "out"):
        p.add_argument(d, type=Path)
    args = p.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    rows, seams = read(args.w2)
    names = [r["name"] for r in rows]
    mols = [data.MoleculeDatapoint.from_smi(r["smiles"]).mol for r in rows]
    assert all(Chem.MolToInchiKey(m) == r["inchi_key"] for r, m in zip(rows, mols, strict=True))
    dest = args.out / "w7_chemprop_v2_audit.json"
    if args.stage == "cpu":
        model, meta = train(mols, rows, args.work)
        drugs, trials = order_test(model, rows, mols, names)
        reps = representation(model, rows, mols, seams)
        pair_rows = stereopairs(model, rows, mols, seams)
        versions = {
            k: version(k)
            for k in [
                "chemprop",
                "torch",
                "lightning",
                "rdkit",
                "numpy",
                "scipy",
                "pytorch-lightning",
                "cuik-molmaker-pin",
            ]
        }
        versions.update(python=platform.python_version(), torch_build=torch.__version__)
        obj = dict(
            versions=versions,
            model=meta,
            w2_seams_sha256=SEAMS_HASH,
            drugs=drugs,
            order_rank=trials,
            stereopairs=pair_rows,
            **reps,
            runtime={},
            cli_and_load=[],
        )
        obj["cli_and_load"] = cli_tests(args.work, rows, reps)
        obj["runtime"]["cpu"] = experiment_modes(model, mols, names, "cpu")
        order_controls(obj, model, mols, names)
        obj["initialization_sensitivity"] = sensitivity(obj, mols, names)
        tab = summary(obj)
        with (args.out / "w7_chemprop_v2_summary.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(tab[0]))
            w.writeheader()
            w.writerows(tab)
    elif args.stage == "seeds":
        obj = json.loads(dest.read_text())
        obj["initialization_sensitivity"] = sensitivity(obj, mols, names)
    elif args.stage == "order":
        obj = json.loads(dest.read_text())
        model = models.MPNN.load_from_file(args.work / "probe.pt", map_location="cpu").eval()
        order_controls(obj, model, mols, names)
    elif args.stage == "interfaces":
        obj = json.loads(dest.read_text())
        obj["cli_and_load"] = cli_tests(args.work, rows, obj)
    else:
        assert torch.cuda.device_count() == 1
        obj = json.loads(dest.read_text())
        model = models.MPNN.load_from_file(args.work / "probe.pt", map_location="cpu").eval()
        cpu = np.array([r["parent_y"] for r in obj["drugs"]])
        assert np.array_equal(cpu, predict(model, mols, 1))
        obj["runtime"]["cuda"] = experiment_modes(model, mols, names, "cuda")
        for row in obj["runtime"]["cuda"]:
            if "predictions" in row:
                row["vs_cpu_fp32_batch1"] = compare(cpu, np.array(row["predictions"]), names)
        obj["versions"].update(cuda=torch.version.cuda, device=torch.cuda.get_device_name())
    write(dest, obj)


if __name__ == "__main__":
    main()
