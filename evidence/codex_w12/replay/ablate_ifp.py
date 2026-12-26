"""Unmetered, paired ligand-H ablation with fixed graph, heavy coordinates and protein."""

from pathlib import Path as P
import json
from rdkit import Chem
from s2 import TYPES, pocket, bits
from check_screen import compare
import prolif as plf


def main():
    seq = lambda name: json.loads(P("out/w12_s2_" + name + ".json").read_bytes())["rows"]
    fp = plf.Fingerprint(interactions=TYPES)
    protein = pocket()
    rows = []
    for a, b in zip(seq("A"), seq("matched"), strict=True):
        k = a["id"]
        assert a["pose_sha256"] == b["pose_sha256"]
        explicit = Chem.MolFromMolFile("work/s2/matched/" + k + ".sdf", removeHs=False)
        single = Chem.RemoveHs(explicit)
        assert all(t.GetAtomicNum() > 1 for t in single.GetAtoms())
        check = compare(explicit, single)
        assert all(check[f] for f in ["atom_charges_preserved", "bonds_preserved", "lattice_identical"])
        assert bits(fp, explicit, protein) == b["ifp"]
        raw = Chem.MolFromPDBFile("work/s2/A/" + k + ".pdb", removeHs=False)
        assert bits(fp, raw, protein) == a["ifp"]
        rows.append(
            dict(
                id=k,
                source_pose_sha256=a["pose_sha256"],
                template_heavy=bits(fp, single, protein),
                graph=check,
            )
        )
    P("out/w12_H_ablation.json").write_text(json.dumps(rows, indent=1))
    for title, group in [("A", seq("A")), ("no_H", rows), ("template", seq("matched"))]:
        print(
            title,
            {
                name: sum(
                    v.endswith("|" + name) for x in group for v in x.get("ifp", x.get("template_heavy"))
                )
                for name in TYPES
            },
        )


if __name__ == "__main__":
    main()
