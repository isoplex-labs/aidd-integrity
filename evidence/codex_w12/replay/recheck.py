"""Optional CPU replay of molecular graphs, hydrogen-aware interaction bits and stereochemistry.

Needs the MDA package set in w12_versions.json. Reads the released archives, not the
original work tree. A single report may be written with --save in a staging directory.
"""

import argparse, csv, io, json, tempfile
from pathlib import Path as P
from zipfile import ZipFile
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
import prolif as plf

from chemistry import recover, aligned, probe, lattice
from s2 import TYPES, bits
from atommap import receptor_mol
from check_screen import compare
from mdread import ids


def textmol(buf, **kwargs):
    return Chem.MolFromMolBlock(buf.decode(), removeHs=False, **kwargs)


def coords_check(a, b):
    for k in (
        "expected",
        "observed",
        "changes",
        "failed",
        "key_differs",
        "stereo_error",
        "inchikey_3d",
        "smiles_3d",
    ):
        assert a[k] == b[k], (k, a[k], b[k])
    assert abs(a["max_bond_excess_A"] - b["max_bond_excess_A"]) < 1.0e-5


def check_screen(raw, screen, protein, panel):
    ref_data = json.loads(raw.read("w12_pose_audit.json"))
    ablation = {v["id"]: v for v in json.loads(raw.read("w12_H_ablation.json"))}
    fp = plf.Fingerprint(interactions=TYPES)
    count = Counter()
    for s in "ABC":
        for k, r in panel.items():
            ref = Chem.MolFromSmiles(r["smiles_pH74"])
            audit = ref_data[s][k]
            for rep in [1, 2, 3]:
                path = f"s1/{s}{rep}/poses/{k}"
                pose = recover(screen.read(path + ".pdbqt").decode())
                _, result = probe(ref, aligned(ref, pose))
                coords_check(result, audit["replicates"][rep - 1])
                assert Chem.MolToSmiles(Chem.RemoveHs(pose)) == r["smiles_pH74"]
                if s != "A":
                    export = textmol(screen.read(path + ".sdf"))
                    assert lattice(export) == lattice(pose)
                if rep == 1:
                    template = pose
                count["checked_poses"] += 1
            if s == "A":
                ifp = Chem.MolFromPDBBlock(screen.read("s2/A/" + k + ".pdb").decode(), removeHs=False)
                heavy = Chem.RemoveHs(textmol(screen.read("s2/matched/" + k + ".sdf")))
                assert bits(fp, heavy, protein) == ablation[k]["template_heavy"]
                count["checked_ablation"] += 1
            else:
                ifp = textmol(screen.read(f"s1/{s}1/poses/{k}.sdf"))
            assert compare(template, ifp) == audit["ifp_graph"]
            gn = textmol(screen.read(f"s2/{s}/{k}.scored.sdf"), sanitize=False)
            assert lattice(gn) == lattice(template)
            status = Chem.SanitizeMol(gn, catchErrors=True)
            if int(status) == 0:
                assert compare(template, gn) == audit["gnina_export"]
            else:
                assert str(status) == audit["gnina_export"]["sanitize_error"]
            count["checked_scored_files"] += 1
    for s in ["A", "B", "C", "matched"]:
        for r in json.loads(raw.read("w12_s2_" + s + ".json"))["rows"]:
            k = r["id"]
            if s == "A":
                m = Chem.MolFromPDBBlock(screen.read("s2/A/" + k + ".pdb").decode(), removeHs=False)
            elif s == "matched":
                m = textmol(screen.read("s2/matched/" + k + ".sdf"))
            else:
                m = textmol(screen.read(f"s1/{s}1/poses/{k}.sdf"))
            assert bits(fp, m, protein) == r["ifp"], (s, k)
            count["checked_IFP"] += 1
    return dict(count)


def check_folds(raw, folds, panel):
    n = 0
    items = []
    for job in ("A", "B", "C", "A_common"):
        items.extend(json.loads(raw.read("w12_s3_" + job + ".json"))["attempts"])
    for s in "ABC":
        items.append(json.loads(raw.read("w12_repeat_" + s + ".json"))["audit"])
    for r in items:
        k = r["id"]
        j = r["job"]
        folder = f"{j}/round{r['cycle']}/{k}/"
        ref = Chem.MolFromMolBlock(r["ligand"]["ordered_molblock"], removeHs=False)
        parent = Chem.MolFromSmiles(panel[k]["smiles_pH74"])
        assert Chem.MolToSmiles(ref) == r["ligand"]["model_smiles"]
        for key in ["structure", "affinity"]:
            p = r[key]
            xyz = np.load(io.BytesIO(folds.read(folder + key + ".npy")), allow_pickle=False)
            if key == "structure":
                _, handoff = probe(parent, xyz[0, p["ligand_indices"]])
                coords_check(handoff, r["handoff_check"])
                if p["retry"]:
                    initial = np.load(io.BytesIO(folds.read(folder + "initial.npy")), allow_pickle=False)
                    coords_check(probe(ref, initial[p["ligand_indices"]])[1], p["initial_probe"])
                    n += 1
            for points, test in zip(xyz, p["probes"], strict=True):
                coords_check(probe(ref, points[p["ligand_indices"]])[1], test)
                n += 1
    return dict(attempts=len(items), checked_draws_and_initial=n)


def check_shells(raw, shells, panel):
    output = {}
    for s in "ABC":
        records = json.loads(raw.read("w12_s4_" + s + ".json"))
        values = {}
        for row in records["rows"]:
            k = row["id"]
            ref = Chem.MolFromSmiles(panel[k]["smiles_pH74"])
            with np.load(io.BytesIO(shells.read(f"{s}/{k}.npz")), allow_pickle=False) as data:
                z = data["z"]
                co = data["xyz"]
                q = data["charges"]
            n = ref.GetNumAtoms()
            assert list(z[:n]) == [x.GetAtomicNum() for x in ref.GetAtoms()]
            assert list(q[:n]) == [x.GetFormalCharge() for x in ref.GetAtoms()]
            _, result = probe(ref, co[:n])
            values[k] = {
                x: result[x]
                for x in (
                    "stereo_error",
                    "inverted",
                    "key_differs",
                    "smiles_differs",
                    "max_bond_excess_A",
                )
            }
        output[s] = values
    return output


def frame_check(buf, ligand_block, record, protein, ref):
    fp = plf.Fingerprint(interactions=TYPES)
    mol = textmol(ligand_block)
    n = record["ff"]["n_protein"]
    trajectory = record["trajectory"]
    lig = plf.Molecule.from_rdkit(mol)
    residue = next(iter(lig.residues.values()))
    lmap = ids(residue) + n
    selected = trajectory["active_residues"]
    keep = [rid for rid in protein.residues if str(rid) in selected]
    assert [str(r) for r in keep] == selected
    counts = Counter()
    with np.load(io.BytesIO(buf), allow_pickle=False) as z:
        to_index = {old: new for new, old in enumerate(z["indices"])}
        remap = lambda order: np.array([to_index[i] for i in order])
        pmap = {rid: remap(ids(protein[rid])) for rid in keep}
        lmap = remap(lmap)
        heavy = z["heavy_ligand"]
        assert list(z["indices"][heavy]) == list(range(n, n + ref.GetNumAtoms()))
        for kind in ["raw", "imaged"]:
            coords = z[kind].astype(float)
            for frame, c in zip(trajectory["frames"], coords, strict=True):
                for rid, local in pmap.items():
                    protein[rid].GetConformer().SetPositions(np.ascontiguousarray(c[local]))
                residue.GetConformer().SetPositions(np.ascontiguousarray(c[lmap]))
                hit = fp.generate(lig, protein, residues=keep, metadata=True)
                actual = sorted(f"{rid}|{x}" for (_, rid), ix in hit.items() for x in ix)
                assert actual == frame[kind]["bits"], (
                    record["id"],
                    kind,
                    frame["i"],
                    set(actual) ^ set(frame[kind]["bits"]),
                )
                counts["IFP_frames"] += 1
                if kind == "imaged" and frame["production"]:
                    _, test = probe(ref, c[heavy])
                    counts["production_frames"] += 1
                    for item in ("stereo_error", "inverted", "key_differs", "smiles_differs", "failed"):
                        counts[item] += int(test[item])
    return dict(counts)


def check_md(raw, pockets, protein, panel):
    results = {}
    for job in ("A", "B", "C", "A_on_B", "C_on_B"):
        results[job] = {}
        for r in json.loads(raw.read(f"w12_s5_{job}.json"))["rows"]:
            k = r["id"]
            base = job + "/" + k + "/"
            ref = Chem.MolFromSmiles(panel[k]["smiles_pH74"])
            results[job][k] = frame_check(
                pockets.read(base + "md_pocket.npz"), pockets.read(base + "lig.sdf"), r, protein, ref
            )
            assert results[job][k]["IFP_frames"] == 222
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=P, default=P(__file__).resolve().parents[1])
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--screen-only", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Keep Python assertions enabled.")
    RDLogger.DisableLog("rdApp.warning")
    root = args.directory
    panel = {r["id"]: r for r in csv.DictReader((root / "w12_cohort_120.csv").open())}
    report = {}
    with ZipFile(root / "w12_observations.zip") as raw, ZipFile(root / "w12_screen.zip") as screen:
        with tempfile.TemporaryDirectory() as tmp:
            path = P(tmp) / "protein.pdb"
            path.write_bytes(screen.read("receptor/protonated.pdb"))
            prot = plf.Molecule(receptor_mol(path))
        report["screen"] = check_screen(raw, screen, prot, panel)
        print("Rebuilt", report["screen"], flush=True)
        if args.screen_only:
            return
        with ZipFile(root / "w12_folds.zip") as folds:
            report["folds"] = check_folds(raw, folds, panel)
        print("Rebuilt", report["folds"], flush=True)
        with ZipFile(root / "w12_shells.zip") as shells:
            report["shells"] = check_shells(raw, shells, panel)
        with ZipFile(root / "w12_pockets.zip") as pockets:
            report["MD"] = check_md(raw, pockets, prot, panel)
        print(
            "Rebuilt",
            sum(v["IFP_frames"] for g in report["MD"].values() for v in g.values()),
            "frame fingerprints",
        )
    saved = root / "w12_graph_replay.json"
    if args.save:
        saved.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(saved.read_bytes()) == report


if __name__ == "__main__":
    main()
