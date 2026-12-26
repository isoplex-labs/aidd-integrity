#!/usr/bin/env python3
"""Embargoed prospective and reference-aware test on deliberately different isomers."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import runpy

import pandas as pd
from posebusters import PoseBusters
from posebusters.modules.identity import check_identity
from rdkit import Chem
from vina import Vina

PREP = runpy.run_path(str(Path(__file__).with_name("MRE-W2_chemical_identity.py")))


def checks(mode, mol, receptor, true=None):
    config = PoseBusters(config=mode).config
    for mod in config["modules"]:
        if mod["function"] == "energy_ratio":
            mod["parameters"]["num_threads"] = 2
    table = PoseBusters(config=config).bust(mol_pred=Chem.Mol(mol), mol_true=true,
                                          mol_cond=None if mode == "mol" else receptor)
    assert len(table) == 1
    row = table.iloc[0].to_dict()
    missing = [k for k, v in row.items() if pd.isna(v)]
    failed = [k for k, v in row.items() if not pd.isna(v) and not v]
    return dict(tests=len(row), passed=len(row)-len(missing)-len(failed), failed=failed,
                missing=missing, all_pass=not (missing or failed))


def identity(pred, ref):
    x = check_identity(pred, ref, inchi_options="w")["results"]
    return {k: x.get(k) for k in ("inchi_overall", "formula", "connections", "stereo_dbond",
                                   "stereo_tetrahedral", "inchi_crystal_valid", "inchi_docked_valid")}


def bare(m):
    block = Chem.MolToPDBBlock(Chem.RemoveHs(m), flavor=10)
    assert "CONECT" not in block
    return PREP["pdb_read"](block)


def paired_pdb(m, receptor):
    loose = bare(m)
    if loose is None:
        return {"parsed": False}
    return {"parsed": True, "same_isomeric_smiles": PREP["smiles"](loose) == PREP["smiles"](m),
            "dock": checks("dock", loose, receptor)}


def dock(q, data, cpu=2, exhaustiveness=4):
    manifest = json.loads((data / "manifest.json").read_text())
    v = Vina(sf_name="vina", cpu=cpu, seed=12011, verbosity=0)
    v.set_receptor(str(data / "receptor.pdbqt"))
    v.set_ligand_from_string(q)
    v.compute_vina_maps(center=manifest["box_center_A"], box_size=[20]*3, spacing=.375)
    v.dock(exhaustiveness=exhaustiveness, n_poses=5)
    text = v.poses(n_poses=1)
    return text, float(v.energies(n_poses=1)[0, 0])


def one(folder, data):
    dst = folder / "pb.json"
    r = json.loads((folder / "seams.json").read_text())
    a = r["challenge"]
    if not a:
        return
    ref, _ = PREP["embed"](Chem.MolFromSmiles(a["reference_smiles"]))
    ref = Chem.RemoveHs(ref)
    wrong = Chem.MolFromMolFile(str(folder / "wrong.mol"))
    assert PREP["smiles"](wrong) == a["challenge_smiles"] and a["coordinate_match"]
    receptor = data / "receptor.pdb"
    x = dict(name=r["name"], mol=checks("mol", wrong, receptor), identity=identity(wrong, ref),
             unplaced_template=checks("dock", wrong, receptor),
             unplaced_bond_order_free_pdb=paired_pdb(wrong, receptor))
    if a["prepared"]:
        try:
            qt, score = dock((folder / "wrong.pdbqt").read_text(), data)
        except TypeError as e:
            if "Atom type B is not a valid AutoDock type" not in str(e):
                raise
            x["vina"] = dict(accepted=False, reason="AutoDock atom type B unsupported")
        else:
            (folder / "wrong_out.pdbqt").write_text(qt)
            top = PREP["restore"](qt)
            assert PREP["smiles"](top) == a["challenge_smiles"]
            coords = Chem.Mol(top)
            Chem.AssignStereochemistryFrom3D(coords, replaceExistingTags=True)
            obs = PREP["smiles"](coords)
            x["vina"] = dict(accepted=True, score_kcal_mol=score,
                             pose_sha256=hashlib.sha256(qt.encode()).hexdigest(),
                             coordinate_smiles=obs, coordinate_match=obs == a["challenge_smiles"],
                             identity=identity(top, ref), dock=checks("dock", top, receptor),
                             redock=checks("redock", top, receptor, ref),
                             bond_order_free_pdb=paired_pdb(top, receptor))
    dst.write_text(json.dumps(x, indent=2, allow_nan=False))
    return r["name"], x["mol"]["all_pass"], x.get("vina", {}).get("dock", {}).get("all_pass")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("compounds", type=Path)
    p.add_argument("data", type=Path)
    p.add_argument("--jobs", type=int, default=6)
    args = p.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        jobs = [pool.submit(one, f.parent, args.data) for f in
                sorted(args.compounds.glob("*/seams.json"), key=lambda f: -f.stat().st_size)]
        for f in as_completed(jobs):
            print(f.result(), flush=True)


if __name__ == "__main__":
    main()
