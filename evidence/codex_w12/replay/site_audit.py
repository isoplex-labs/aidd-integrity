"""Diagnostic only. Map the cofold to two 7XX sites of the A/B crystal dimer."""

from pathlib import Path as P
import numpy as np
import json
from scipy.spatial import cKDTree
from rdkit import Chem
from chemistry import digest


def pdb(lines):
    return np.asarray([[float(l[t : t + 8]) for t in (30, 38, 46)] for l in lines])


def protein(path):
    rows = [
        l for l in P(path).read_text().splitlines() if l.startswith("ATOM") and l[76:78].strip() != "H"
    ]
    ca = [l for l in rows if l[12:16].strip() == "CA"]
    assert [(l[21], int(l[22:26])) for l in ca] == [(c, i) for c in "AB" for i in range(14, 532)]
    return pdb(rows), [l[21] + str(int(l[22:26])) for l in rows], pdb(ca)


def contacts(data, lig):
    xyz, keys, _ = data
    d = cKDTree(lig).query(xyz)[0]
    return sorted(set(k for k, r in zip(keys, d) if r <= 5.0)), float(d.min())


def sites():
    crystal = P("raw/5X1V.pdb").read_text().splitlines()
    d = protein("work/receptor/receptor.pdb")
    sites = {}
    for c in "AB":
        ref = pdb(
            [l for l in crystal if l.startswith("HETATM") and l[17:22] == "7XX " + c and l[16] in " A"]
        )
        assert len(ref) == 19
        sites[c] = dict(center=ref.mean(0).tolist(), pocket5A=contacts(d, ref)[0], xyz=ref.tolist())
    return d[2], sites


def analyze(sites, ca, path):
    data = protein(path / "protein.pdb")
    x = data[-1]
    X = x - x.mean(0)
    Y = ca - ca.mean(0)
    u, _, v = np.linalg.svd(X.T @ Y)
    if np.linalg.det(u @ v) < 0:
        u[:, -1] *= -1
    rot = u @ v
    rms = float(np.sqrt(np.sum((X @ rot - Y) ** 2, 1).mean()))
    lig = Chem.MolFromMolFile(str(path / "lig.sdf"), removeHs=False)
    xyz = lig.GetConformer().GetPositions()[: lig.GetNumHeavyAtoms()]
    center = (xyz.mean(0) - x.mean(0)) @ rot + ca.mean(0)
    residues, near = contacts(data, xyz)
    dist = {c: float(np.linalg.norm(center - s["center"])) for c, s in sites.items()}
    any_ref = set.union(*(set(s["pocket5A"]) for s in sites.values()))
    return dict(
        CA_fit_A=rms,
        ligand_centroid_A=center.tolist(),
        distance_A=dist,
        nearest_A=min(dist.values()),
        nearest_protein_A=near,
        contact5A=residues,
        crystal_contact_overlap=sorted(any_ref & set(residues)),
    )


def main():
    ca, refs = sites()
    results = {}
    fixed = protein("work/receptor/receptor.pdb")
    pocket = set.union(*(set(x["pocket5A"]) for x in refs.values()))
    for job in ["A", "B", "C", "A_common"]:
        d = json.loads(P("out/w12_s3_" + job + ".json").read_bytes())
        results[job] = {}
        for k, cyc in d["chosen_cycle"].items():
            p = P("work/s3") / job / f"round{cyc}/traces" / k
            [r] = [r for r in d["attempts"] if r["id"] == k and r["cycle"] == cyc]
            assert (
                digest((p / "protein.pdb").read_bytes()) == r["protein_sha256"]
                and digest((p / "lig.sdf").read_bytes()) == r["ligand_sha256"]
            )
            result = analyze(refs, ca, p)
            original = P("work/s1") / (d["S2"] + "1") / "poses" / (k + ".pdbqt")
            raw = [
                l
                for l in original.read_text().splitlines()
                if l.startswith(("ATOM", "HETATM")) and l[12:16].strip() not in ("H", "G")
            ]
            dock = pdb(raw)
            assert len(dock) == len(r["structure"]["ligand_indices"])
            residues, _ = contacts(fixed, dock)
            result["docking"] = dict(
                pose_sha256=digest(original.read_bytes()),
                centroid_A=dock.mean(0).tolist(),
                contact5A=residues,
                crystal_contact_overlap=sorted(set(residues) & pocket),
                centroid_displacement_A=float(
                    np.linalg.norm(dock.mean(0) - result["ligand_centroid_A"])
                ),
            )
            results[job][k] = result
    P("out/w12_pocket_location.json").write_text(
        json.dumps(dict(reference=refs, cases=results), indent=2)
    )


if __name__ == "__main__":
    main()
