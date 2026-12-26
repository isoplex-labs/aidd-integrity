#!/usr/bin/env python3
"""Embargoed until coordinated disclosure. Boltz 2.2.1, fixed-seed batch control.

Run in a Boltz environment with NumPy, RDKit, Gemmi and locally cached weights.
    python MRE-W1_boltz2_batch_rng_and_stereo.py --workdir ./repro --cache "$BOLTZ_CACHE"
Use --structure-only for the shorter control. Use --read-existing with the same
flags to re-score a completed run. The actual order comes from the manifest.
Only the caller selects an accelerator. No upload or MSA web service is used.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler


SEQUENCE = "MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPDLNAAKSELDKAIGRNCNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRCAAINQVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPDRAKRVITTFRTGTWDAYKNL"  # 3HTB, entity 1
CASES = {
    "S_Ibuprofen": "C[C@@H](C1=CC=C(C=C1)CC(C)C)C(=O)O",  # CID 39912
    "R_Thalidomide": "C1CC(=O)NC(=O)[C@@H]1N2C(=O)C3=CC=CC=C3C2=O",  # CID 75792
    "Z_Tamoxifen": "CC/C(=C(\\C1=CC=CC=C1)/C2=CC=C(C=C2)OCCN(C)C)/C3=CC=CC=C3",  # CID 2733526
    "Remdesivir": "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@@H]1[C@H]([C@H]([C@](O1)(C#N)C2=CC=C3N2N=CN=C3N)O)O)OC4=CC=CC=C4",  # CID 121304016
    "Sofosbuvir": "C[C@@H](C(=O)OC(C)C)N[P@](=O)(OC[C@@H]1[C@H]([C@@]([C@@H](O1)N2C=CC(=O)NC2=O)(C)F)O)OC3=CC=CC=C3",  # CID 45375808
    "Oseltamivir": "CCC(CC)O[C@@H]1C=C(C[C@@H]([C@H]1NC(=O)C)N)C(=O)OCC",  # CID 65028
}


def labels(mol):
    m = Chem.Mol(mol)
    for item in [*m.GetAtoms(), *m.GetBonds()]:
        item.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(m)
    return {
        f"{label}{a.GetIdx()}": a.GetProp("_CIPCode")
        for label, group in (("atom", m.GetAtoms()), ("bond", m.GetBonds()))
        for a in group if a.HasProp("_CIPCode")
    }


def mapping(smiles, affinity):
    ref = Chem.MolFromSmiles(smiles)
    if affinity:
        from boltz.data.parse.schema import standardize
        smiles = standardize(smiles)
    generated = Chem.MolFromSmiles(smiles)
    order = generated.GetSubstructMatch(ref, useChirality=True)
    if (Chem.MolToInchiKey(ref) != Chem.MolToInchiKey(generated)
            or len(order) != generated.GetNumAtoms()):
        raise ValueError("Ligand changed during input processing")
    ranks = Chem.CanonicalRankAtoms(Chem.AddHs(generated))
    names = [a.GetSymbol().upper() + str(ranks[j] + 1)
             for a, j in zip(ref.GetAtoms(), order, strict=True)]
    return ref, names


def read(folder, key, rank, ref, names):
    directory = folder / "predictions" / key
    stem = f"{key}_model_{rank}"
    block = gemmi.cif.read_file(str(directory / f"{stem}.cif")).sole_block()
    rows = block.find("_atom_site.", ["label_asym_id", "label_atom_id", "type_symbol",
                                       "Cartn_x", "Cartn_y", "Cartn_z"])
    ligand, ca = {}, []
    for chain, atom, symbol, x, y, z in rows:
        xyz = [float(x), float(y), float(z)]
        if chain == "A" and atom == "CA":
            ca.append(xyz)
        elif chain == "B":
            if atom in ligand:
                raise ValueError(f"Duplicate atom {atom}")
            ligand[atom] = (symbol.title(), xyz)
    if (len(ca) != len(SEQUENCE) or set(ligand) != set(names)
            or [ligand[n][0] for n in names] != [a.GetSymbol() for a in ref.GetAtoms()]):
        raise ValueError(f"Atom mapping failed for {key}")
    coords = np.array([ligand[n][1] for n in names])
    mol = Chem.Mol(ref)
    Chem.RemoveStereochemistry(mol)
    conf = Chem.Conformer(len(coords))
    conf.SetPositions(coords)
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    observed = labels(mol)
    changes = {k: [v, observed.get(k)] for k, v in labels(ref).items() if v != observed.get(k)}
    score = json.loads((directory / f"confidence_{stem}.json").read_text())["confidence_score"]
    return np.array(ca), coords, observed, changes, score


def compare(args):
    batch = args.workdir / "bbatch" / "boltz_results_six"
    order = json.loads((batch / "processed" / "manifest.json").read_text())["records"]
    if sorted(r["id"] for r in order) != sorted(CASES):
        raise ValueError("Missing or duplicate batch entry")
    results = []
    for pos, record in enumerate(order, 1):
        key = record["id"]
        solo = args.workdir / f"bsingle_{key}" / f"boltz_results_{key}"
        ref, names = mapping(CASES[key], not args.structure_only)
        row = {"position": pos, "case": key, "ranks": []}
        for rank in range(args.samples):
            a, x, la, da, sa = read(solo, key, rank, ref, names)
            b, y, lb, db, sb = read(batch, key, rank, ref, names)
            u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
            if np.linalg.det(u @ vt) < 0:
                u[:, -1] *= -1
            delta = (x - a.mean(0)) @ (u @ vt) + b.mean(0) - y
            row["ranks"].append({
                "rank": rank, "ca_aligned_rmsd_A": float(np.sqrt((delta**2).sum(1).mean())),
                "identical_xyz": np.array_equal(x, y) and np.array_equal(a, b),
                "solo_vs_input": da, "batch_vs_input": db,
                "stereo_changes": [k for k in labels(ref) if la.get(k) != lb.get(k)],
                "confidence_batch_minus_solo": sb - sa,
            })
        if not args.structure_only:
            def affinity(d):
                return json.loads((d / "predictions" / key / f"affinity_{key}.json").read_text())
            single, multiple = affinity(solo), affinity(batch)
            row["pIC50_batch_minus_solo"] = single["affinity_pred_value"] - multiple["affinity_pred_value"]
            row["probability_batch_minus_solo"] = multiple["affinity_probability_binary"] - single["affinity_probability_binary"]
        results.append(row)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path)
    parser.add_argument("--cache", default=os.getenv("BOLTZ_CACHE"))
    parser.add_argument("--samples", type=int, default=3)
    parser.add_argument("--structure-only", action="store_true")
    parser.add_argument("--read-existing", action="store_true")
    args = parser.parse_args()
    if not args.read_existing:
        assets = ["mols", "mols.tar", "boltz2_conf.ckpt", "boltz2_aff.ckpt"]
        if not args.cache or any(not (Path(args.cache) / name).exists() for name in assets):
            parser.error("A complete local Boltz-2 cache is required")
        inputs = args.workdir / "six"
        inputs.mkdir(parents=True, exist_ok=False)
        for name, smiles in CASES.items():
            content = (f"version: 1\nsequences:\n  - protein:\n      id: A\n"
                       f"      sequence: {SEQUENCE}\n      msa: empty\n"
                       f"  - ligand:\n      id: B\n      smiles: '{smiles}'\n")
            if not args.structure_only:
                content += "properties:\n  - affinity:\n      binder: B\n"
            (inputs / f"{name}.yaml").write_text(content)
        for entry in [inputs, *sorted(inputs.glob("*.yaml"))]:
            out = args.workdir / ("bbatch" if entry == inputs else f"bsingle_{entry.stem}")
            if out.exists():
                raise FileExistsError(out)
            subprocess.run(["boltz", "predict", str(entry), "--cache", args.cache,
                            "--out_dir", str(out), "--seed", "42",
                            "--diffusion_samples", str(args.samples)], check=True)
    print(json.dumps(compare(args), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
