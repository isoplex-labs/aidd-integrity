"""Independent same-coordinate audit. Compare every primary raw pose with the template on that pose."""

import csv, json, itertools
import numpy as np
from pathlib import Path as P
from rdkit import Chem
from chemistry import digest, lattice, aligned, probe, recover, lattice_sha


def snapshot(m):
    coords = m.GetConformer().GetPositions()
    key = {
        a.GetIdx(): (a.GetSymbol(), *(int(round(v * 1000)) for v in coords[a.GetIdx()]))
        for a in m.GetAtoms()
        if a.GetAtomicNum() > 1
    }
    order = {v: i for i, v in enumerate(sorted(key.values()))}
    assert len(key) == len(order)
    atoms = sorted((v, m.GetAtomWithIdx(k).GetFormalCharge()) for k, v in key.items())
    edges = {}
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in key and j in key:
            edges[tuple(sorted([order[key[i]], order[key[j]]]))] = float(b.GetBondTypeAsDouble())
    return atoms, edges


def compare(template, m):
    if m is None:
        return dict(parsed=False)
    a, b = snapshot(template)
    c, d = snapshot(m)
    assert [x[0] for x in a] == [x[0] for x in c], (a, c)
    return dict(
        parsed=True,
        lattice_identical=True,
        n_explicit_h=m.GetNumAtoms() - m.GetNumHeavyAtoms(),
        formal_charge=Chem.GetFormalCharge(m),
        charge_preserved=Chem.GetFormalCharge(m) == Chem.GetFormalCharge(template),
        atom_charges_preserved=a == c,
        bonds_preserved=b == d,
        edges_lost=len(b.keys() - d.keys()),
        edges_gained=len(d.keys() - b.keys()),
        order_changes=sum(b[k] != d[k] for k in b.keys() & d.keys()),
    )


def hbits(v):
    return {x for x in v if x.split("|")[-1] in {"HBDonor", "HBAcceptor"}}


def main():
    rows = list(csv.DictReader(open("out/w12_cohort_120.csv")))
    s1 = {
        (st, i): json.loads(P(f"out/w12_s1_{st}{i}.json").read_text())["rows"]
        for st in "ABC"
        for i in range(1, 4)
    }
    s2 = {
        st: json.loads(P(f"out/w12_s2_{st}.json").read_text())["rows"]
        for st in ("A", "B", "C", "matched")
    }
    diag = {}
    for st in "ABC":
        diag[st] = {}
        for j, v in enumerate(rows):
            k = v["id"]
            ref = Chem.MolFromSmiles(v["smiles_pH74"])
            checks = []
            xyz = []
            for i in range(1, 4):
                q = P(f"work/s1/{st}{i}/poses/{k}.pdbqt").read_text()
                assert digest(q) == s1[st, i][j]["pose_sha256"]
                mol = recover(q)
                assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(ref)
                co = aligned(ref, mol)
                xyz.append(co)
                _, test = probe(ref, co)
                checks.append(dict(**test, lattice_sha256=lattice_sha(mol)))
                if i == 1:
                    template = mol
            rmsd = [
                float(np.sqrt(np.mean(((a - b) ** 2).sum(1)))) for a, b in itertools.combinations(xyz, 2)
            ]
            m = s2[st][j]
            assert m["id"] == k
            if st == "A":
                reference = s2["matched"][j]
                m_ifp = Chem.MolFromPDBFile(f"work/s2/A/{k}.pdb", removeHs=False)
                aux = Chem.MolFromMolFile(f"work/s2/matched/{k}.scored.sdf", removeHs=False)
                assert reference["pose_sha256"] == m["pose_sha256"]
            else:
                reference = m
                m_ifp = Chem.MolFromMolFile(f"work/s1/{st}1/poses/{k}.sdf", removeHs=False)
            score = P(f"work/s2/{st}/{k}.scored.sdf")
            assert digest(score.read_bytes()) == m["output_sha256"]
            raw = Chem.MolFromMolFile(str(score), removeHs=False, sanitize=False)
            assert raw is not None and lattice(raw) == lattice(template), k
            status = Chem.SanitizeMol(raw, catchErrors=True)
            gu = m["guard"]
            ifp = compare(template, m_ifp)
            out = (
                compare(template, raw)
                if int(status) == 0
                else dict(
                    parsed=False,
                    lattice_identical=True,
                    formal_charge=Chem.GetFormalCharge(raw),
                    charge_preserved=Chem.GetFormalCharge(raw) == int(v["charge_pH74"]),
                    sanitize_error=str(status),
                )
            )
            hb = hbits(m["ifp"])
            hb0 = hbits(reference["ifp"])
            diag[st][k] = dict(
                replicates=checks,
                heavy_rmsd_A=rmsd,
                ifp_graph=ifp,
                gnina_export=out,
                hb_gained=sorted(hb - hb0),
                hb_lost=sorted(hb0 - hb),
                hb_shared=sorted(hb & hb0),
                ifp_gained=sorted(set(m["ifp"]) - set(reference["ifp"])),
                ifp_lost=sorted(set(reference["ifp"]) - set(m["ifp"])),
                reference_ifp_sha256=digest(json.dumps(reference["ifp"])),
                guard_flag=gu["failed"] if gu else False,
            )
            if st == "A":
                diag[st][k]["same_pose_template_export"] = compare(template, aux)
        print(
            st,
            ">2A",
            sum(max(t["heavy_rmsd_A"]) > 2 for t in diag[st].values()),
            "ifp_q",
            sum(not t["ifp_graph"]["charge_preserved"] for t in diag[st].values()),
            "ifp_bonds",
            sum(not t["ifp_graph"]["bonds_preserved"] for t in diag[st].values()),
            "hb_lost",
            sum(len(t["hb_lost"]) for t in diag[st].values()),
            "hb_new",
            sum(len(t["hb_gained"]) for t in diag[st].values()),
            "gn_q",
            sum(not t["gnina_export"]["charge_preserved"] for t in diag[st].values()),
            "gn_b",
            sum(t["gnina_export"].get("bonds_preserved") == False for t in diag[st].values()),
            "gn_parse",
            sum(not t["gnina_export"]["parsed"] for t in diag[st].values()),
        )
    P("out/w12_pose_audit.json").write_text(json.dumps(diag, indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
