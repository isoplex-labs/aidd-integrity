"""Check model coordinates, the on-disk export and both selected Boltz ligand geometries."""

import csv, json, sys
from pathlib import Path as P
import numpy as np
import pandas as pd
import gemmi
from rdkit import Chem
from posebusters import PoseBusters
from chemistry import digest, probe, sdf


def protein_block(rec, coords, ids):
    # Real atoms from the output crop only. Never substitute a missing residue from the full model.
    owner = np.repeat(np.arange(len(rec["residues"])), rec["residues"]["atom_num"])
    labels = rec["residues"]["name"][owner]
    lines = []
    ca = []
    prev = None
    for i, v in zip(ids, coords, strict=True):
        if owner[i] >= 1036:
            continue
        c = "AB"[owner[i] // 518]
        num = owner[i] % 518 + 14
        n = rec["atoms"]["name"][i]
        if n == "CA":
            ca.append(i)
        if prev is not None and prev != c:
            lines.append("TER")
        prev = c
        field = (" " + n).ljust(4) if len(n) <= 3 else n
        lines.append(
            f"ATOM  {len(lines) + 1:5d} {field} {labels[i]:3} {c}{num:4d}    "
            + "".join(f"{t:8.3f}" for t in v)
            + f"  1.00  0.00          {n[0]:>2s}  "
        )
    return "\n".join(lines + ["TER", "END", ""]), ca


def rigid_rmsd(a, b, u, v):
    x = a - a.mean(0)
    y = b - b.mean(0)
    i, d, j = np.linalg.svd(x.T @ y)
    i[:, -1] *= np.linalg.det(i @ j)
    rot = i @ j
    rms = lambda r: float(np.sqrt((r * r).sum(-1).mean()))
    return rms(x @ rot - y), rms((u - a.mean(0)) @ rot + b.mean(0) - v)


def analyze(job, st, cycle, k, pb, sm):
    target = P("work/s3") / job / f"round{cycle}"
    root = (
        target / k / ("boltz_results_" + k) if st == "B" else target / "batch" / "boltz_results_inputs"
    )
    pred = root / "predictions" / k
    p = target / "traces" / k
    obs = json.loads((p / "trace.json").read_text())
    ref = Chem.MolFromMolBlock(obs["ligand"]["ordered_molblock"], removeHs=False)
    assert Chem.MolToSmiles(ref) == obs["ligand"]["model_smiles"]
    rec = np.load(pred / f"pre_affinity_{k}.npz")
    rec = {field: rec[field] for field in ("atoms", "residues")}
    first = np.load(p / "structure.npy")[0]
    assert np.array_equal(first, rec["atoms"]["coords"])
    # Check the native writer against the unrounded array, including ligand order.
    cif = pred / f"{k}_model_0.cif"
    block = gemmi.cif.read_file(str(cif)).sole_block()
    table = block.find("_atom_site.", ["label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z"])
    assert [gemmi.cif.as_string(row[0]) for row in table] == list(rec["atoms"]["name"])
    err = float(np.max(abs(np.asarray([[float(c) for c in list(row)[1:]] for row in table]) - first)))
    assert err < 0.001
    obs["cif_max_delta_A"] = err
    ids1 = obs["structure"]["ligand_indices"]
    for phase in ("structure", "affinity"):
        info = obs[phase]
        xs = np.load(p / (phase + ".npy"))
        ids = info.get("source_indices", list(range(len(first))))
        ligand = info["ligand_indices"]
        assert [ids[i] for i in ligand] == ids1
        info["pb"] = []
        for i, coords in enumerate(xs):
            assert info["draw_sha256"][i] == digest(coords.tobytes())
            mol, test = probe(ref, coords[ligand])
            assert test["observed"] == info["probes"][i]["observed"]
            prot, ca = protein_block(rec, coords, ids)
            protein = Chem.MolFromPDBBlock(prot, sanitize=False, removeHs=False, proximityBonding=False)
            assert protein.GetNumAtoms() == len(ids) - len(ligand)
            checks = pb.bust(mol_pred=Chem.Mol(mol), mol_cond=protein)
            assert len(checks) == 1 and checks.shape[1] > 0
            tests = {str(a): None if pd.isna(b) else bool(b) for a, b in checks.iloc[0].items()}
            res = dict(tests=tests, dock_pass=all(v is True for v in tests.values()))
            info["pb"].append(res)
            if phase == "structure":
                assert len(ca) == 1036
                (p / "protein.pdb").write_text(prot)
                obs["protein_sha256"] = digest(prot)
                # Common model-to-simulation seam. Restore the frozen proton count on the same mapped heavy coordinates.
                expected = Chem.MolFromSmiles(sm)
                assert [a.GetSymbol() for a in expected.GetAtoms()] == [
                    a.GetSymbol() for a in ref.GetAtoms()
                ]
                lig, chk = probe(expected, coords[ligand])
                obs["handoff_check"] = chk
                with_h = Chem.AddHs(lig, addCoords=True)
                block_sdf = sdf(with_h, k)
                (p / "lig.sdf").write_text(block_sdf)
                obs["ligand_sha256"] = digest(block_sdf)
                assert np.isfinite(with_h.GetConformer().GetPositions()).all()
            else:
                lookup = {v: j for j, v in enumerate(ids)}
                res["ca_fit_rmsd_A"], res["ligand_fit_rmsd_A"] = rigid_rmsd(
                    coords[[lookup[v] for v in ca]], first[ca], coords[ligand], first[ids1]
                )
    obs["chosen_mode"] = "native" if st == "A" else "locked"
    obs["score"] = obs[obs["chosen_mode"]]["probability"]
    obs["pb_pass"] = obs["structure"]["pb"][0]["dock_pass"]
    obs["guard_pass"] = obs["ligand"]["exact_graph"] and not obs["handoff_check"]["failed"]
    obs["eligible"] = obs["pb_pass"] if st == "A" else obs["guard_pass"]
    (p / "audit.json").write_text(json.dumps(obs, indent=2, allow_nan=False))
    print(k, obs["score"], obs["pb_pass"], obs["guard_pass"], flush=True)


def main():
    job, st, cyc, *keys = sys.argv[1:]
    by = {r["id"]: r for r in csv.DictReader(open("out/w12_cohort_120.csv"))}
    pb = PoseBusters(config="dock")
    for k in keys:
        analyze(job, st, int(cyc), k, pb, by[k]["smiles_pH74"])


if __name__ == "__main__":
    main()
