#!/usr/bin/env python3
"""Embargoed. Stock-CLI cost control for sample-selective Boltz-2 fallback.

    python MRE-W1_boltz2_selective_fallback.py --workdir my_run --cache "$BOLTZ_CACHE"

Run in a Boltz 2.2.1 environment with cached weights, Gemmi, RDKit and NumPy.
The caller selects one CUDA device. With --energy, CUDA_VISIBLE_DEVICES must
contain one physical index. Output identifiers are confidence ranks, starting at
zero. Each flagged sample gets one new draw. Failed replacements are withheld.
External 6OIM dihedral sign is a separate Sotorasib criterion. This script
measures elapsed wall time. Paired numerical tails need a separate reference.
"""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDistGeom, rdMolTransforms


RECEPTOR = "MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPDLNAAKSELDKAIGRNCNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRCAAINQVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPDRAKRVITTFRTGTWDAYKNL"
PANEL = {
    "S_Ibuprofen": "C[C@@H](C1=CC=C(C=C1)CC(C)C)C(=O)O",  # CID 39912
    "R_Thalidomide": "C1CC(=O)NC(=O)[C@@H]1N2C(=O)C3=CC=CC=C3C2=O",  # CID 75792
    "Z_Tamoxifen": "CC/C(=C(\\C1=CC=CC=C1)/C2=CC=C(C=C2)OCCN(C)C)/C3=CC=CC=C3",  # CID 2733526
    "Remdesivir": "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@@H]1[C@H]([C@H]([C@](O1)(C#N)C2=CC=C3N2N=CN=C3N)O)O)OC4=CC=CC=C4",  # CID 121304016
    "Sofosbuvir": "C[C@@H](C(=O)OC(C)C)N[P@](=O)(OC[C@@H]1[C@H]([C@@]([C@@H](O1)N2C=CC(=O)NC2=O)(C)F)O)OC3=CC=CC=C3",  # CID 45375808
    "Tenofovir_alafenamide": "C[C@H](CN1C=NC2=C(N=CN=C21)N)OC[P@@](=O)(N[C@@H](C)C(=O)OC(C)C)OC3=CC=CC=C3",  # CID 9574768
    "S_Cyclophosphamide": "C1CN[P@](=O)(OC1)N(CCCl)CCCl",  # CID 9554281
    "Oseltamivir": "CCC(CC)O[C@@H]1C=C(C[C@@H]([C@H]1NC(=O)C)N)C(=O)OCC",  # CID 65028
    "Atorvastatin": "CC(C)C1=C(C(=C(N1CC[C@H](C[C@H](CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4",  # CID 60823
    "Sotorasib": "C[C@H]1CN(CCN1C2=NC(=O)N(C3=NC(=C(C=C32)F)C4=C(C=CC=C4F)O)C5=C(C=CN=C5C(C)C)C)C(=O)C=C",  # CID 137278711
    "Nirmatrelvir": "CC1([C@@H]2[C@H]1[C@H](N(C2)C(=O)[C@H](C(C)(C)C)NC(=O)C(F)(F)F)C(=O)N[C@@H](C[C@@H]3CCNC3=O)C#N)C",  # CID 155903259
    "Simvastatin": "CCC(C)(C)C(=O)O[C@H]1C[C@H](C=C2[C@H]1[C@H]([C@H](C=C2)C)CC[C@@H]3C[C@H](CC(=O)O3)O)C",  # CID 54454
}


def labels(mol):
    copy = Chem.Mol(mol)
    for item in [*copy.GetAtoms(), *copy.GetBonds()]:
        item.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(copy)
    return {(kind, item.GetIdx()): item.GetProp("_CIPCode")
            for kind, items in [("atom", copy.GetAtoms()), ("bond", copy.GetBonds())]
            for item in items if item.HasProp("_CIPCode")}


def read(cif, ref):
    ranks = Chem.CanonicalRankAtoms(Chem.AddHs(ref))
    names = [a.GetSymbol().upper() + str(ranks[a.GetIdx()] + 1) for a in ref.GetAtoms()]
    block = gemmi.cif.read_file(str(cif)).sole_block()
    rows = block.find("_atom_site.", ["label_asym_id", "label_atom_id", "type_symbol",
                                     "Cartn_x", "Cartn_y", "Cartn_z"])
    ligand, ca = {}, []
    for ch, atom, element, x, y, z in rows:
        xyz = (float(x), float(y), float(z))
        if ch == "A" and atom == "CA":
            ca.append(xyz)
        if ch == "B":
            if atom in ligand:
                raise ValueError(f"Duplicate atom {atom}")
            ligand[atom] = (element.title(), xyz)
    if len(ca) != len(RECEPTOR) or set(names) != set(ligand):
        raise ValueError(f"Missing or unexpected atoms in {cif.name}")
    if [ligand[n][0] for n in names] != [a.GetSymbol() for a in ref.GetAtoms()]:
        raise ValueError(f"Element mismatch in {cif.name}")
    xyz = np.array([ligand[n][1] for n in names])
    if not np.isfinite(xyz).all() or not np.isfinite(ca).all():
        raise ValueError("Nonfinite coordinates")
    return xyz, np.array(ca)


def chemistry(ref, xyz, key):
    m = Chem.Mol(ref)
    Chem.RemoveStereochemistry(m)
    conf = Chem.Conformer(len(xyz))
    conf.SetPositions(xyz)
    m.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    Chem.AssignStereochemistry(m, force=True, cleanIt=True)
    observed = labels(m)
    why = []
    if any(observed.get(k) != v for k, v in labels(ref).items()):
        why.append("stereo")
    if Chem.MolToInchiKey(m) != Chem.MolToInchiKey(ref):
        why.append("key")
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(ref)
    for b in ref.GetBonds():
        i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        d = np.linalg.norm(xyz[i] - xyz[j])
        if max(bounds[j, i] - d, d - bounds[i, j]) > 0.25:
            why.append("bond")
            break
    if key == "Sotorasib":
        # 6OIM MOV bound form, C8-N4-C9-C10, signed reference -85.508 degrees.
        angle = rdMolTransforms.GetDihedralDeg(m.GetConformer(), 9, 11, 27, 32)
        if not np.isfinite(angle) or angle >= 0 or min(abs(angle), 180 - abs(angle)) < 15:
            why.append("axis")
    return why


def distance(one, other):
    x, a = one
    y, b = other
    u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    delta = (x - a.mean(0)) @ (u @ vt) + b.mean(0) - y
    return float(np.sqrt((delta**2).sum(1).mean()))


def scan(tag, group, key, n, numerical):
    t0 = time.perf_counter()
    ref = Chem.MolFromSmiles(PANEL[key])
    poses, scores, reasons, times = [], [], [], []
    folder = Path(tag, "boltz_results_" + group, "predictions", key)
    for i in range(n):
        stem = f"{key}_model_{i}"
        poses.append(read(folder / (stem + ".cif"), ref))
        tic = time.perf_counter_ns()
        reasons.append(chemistry(ref, poses[-1][0], key))
        times.append((time.perf_counter_ns() - tic) / 1e6)
        scores.append(json.loads((folder / f"confidence_{stem}.json").read_text())["confidence_score"])
    if scores != sorted(scores, reverse=True) or not np.isfinite(scores).all():
        raise ValueError("Unusable ranking")
    gap = scores[0] - scores[1] if n > 1 else None
    nearest = None
    if numerical:
        if gap < 0.005:
            for why in reasons[:2]:
                why.append("margin")
        nearest = [min(distance(a, b) for j, b in enumerate(poses) if i != j)
                   for i, a in enumerate(poses)]
        for why, d in zip(reasons, nearest, strict=True):
            if d > 2:
                why.append("pose")
    return dict(reasons=reasons, confidence=scores, gamma=gap, nearest_A=nearest, chem_ms=times,
                probe_including_IO_s=time.perf_counter() - t0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=os.getenv("BOLTZ_CACHE"))
    parser.add_argument("--energy", action="store_true")
    args = parser.parse_args()
    assets = ["mols", "mols.tar", "boltz2_conf.ckpt", "boltz2_aff.ckpt"]
    if not args.cache or any(not (args.cache / p).exists() for p in assets):
        parser.error("A complete local Boltz-2 cache is required")
    cache = args.cache.resolve()
    args.workdir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.workdir)
    if any(Path(p).exists() for p in ("cli12", "cold_all", "cold_fast", "cold_route.json", "cold_traces.json")):
        parser.error("Choose a fresh working directory")
    if args.energy:
        import pynvml
        pynvml.nvmlInit()
        device = pynvml.nvmlDeviceGetHandleByIndex(int(os.environ["CUDA_VISIBLE_DEVICES"]))

    def meter():
        return pynvml.nvmlDeviceGetTotalEnergyConsumption(device) if args.energy else 0

    def predict(tag, group, n, guarded):
        cmd = ["boltz", "predict", group, "--out_dir", tag, "--cache", str(cache),
               "--seed", "1042" if guarded else "42", "--diffusion_samples", str(n)]
        if guarded:
            cmd.append("--use_potentials")
        with open(f"{tag}.log", "w") as log:
            energy = meter()
            start = time.perf_counter()
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
            seconds = time.perf_counter() - start
            joules = (meter() - energy) / 1000 if args.energy else None
        if len(list(Path(tag).rglob("*.cif"))) != n * len(list(Path(group).glob("*.yaml"))):
            raise ValueError(f"Incomplete export in {tag}")
        return dict(name=tag, rc=0, elapsed_seconds=seconds, nvml_J=joules)

    Path("cli12").mkdir()
    for key, smiles in PANEL.items():
        yaml = (f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {RECEPTOR}\n"
                f"      msa: empty\n  - ligand:\n      id: B\n      smiles: '{smiles}'\n")
        Path("cli12", key + ".yaml").write_text(yaml)
    unconditional = predict("cold_all", "cli12", 5, True)
    groups, rows, blocks = defaultdict(list), {}, []
    initial_energy = meter()
    start = time.perf_counter()
    fast = predict("cold_fast", "cli12", 5, False)
    for key in PANEL:
        pre = scan("cold_fast", "cli12", key, 5, True)
        asks = [i for i, why in enumerate(pre["reasons"]) if why]
        rows[key] = dict(pre=pre, triggered=asks)
        if asks:
            groups[len(asks)].append(key)
    for n, keys in sorted(groups.items()):
        tag, group = f"cold_g{n}", f"failed_{n}"
        Path(group).mkdir()
        for key in keys:
            shutil.copyfile(Path("cli12", key + ".yaml"), Path(group, key + ".yaml"))
        blocks.append(dict(timing=predict(tag, group, n, True), group=keys, draws_each=n))
        for key in keys:
            rows[key]["post"] = scan(tag, group, key, n, False)
    for record in rows.values():
        outputs = []
        asks = record["triggered"]
        for i in range(5):
            if i in asks:
                j = asks.index(i)
                outputs.append(dict(tag=f"cold_g{len(asks)}", rank=j,
                                    accepted=not record["post"]["reasons"][j]))
            else:
                outputs.append(dict(tag="cold_fast", rank=i, accepted=True))
        record["outputs"] = outputs
    Path("cold_route.json").write_text(json.dumps(rows, allow_nan=False))
    wall = time.perf_counter() - start
    energy = (meter() - initial_energy) / 1000 if args.energy else None
    report = dict(unconditional=unconditional, fast=fast, guard_groups=blocks, rows=rows,
                  wall_s=wall, energy_J=energy)
    Path("cold_traces.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(dict(triggered=sum(len(r["triggered"]) for r in rows.values()),
                          accepted=sum(p["accepted"] for r in rows.values() for p in r["outputs"]),
                          wall_s=wall, vs_guard=unconditional["elapsed_seconds"] / wall,
                          vs_eager=fast["elapsed_seconds"] / wall)))


if __name__ == "__main__":
    main()
