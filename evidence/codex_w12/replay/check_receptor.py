"""Paired raw PDB receptor charge controls, without changing the frozen ligand coordinates or CNNs."""

import json
import prolif as plf
from pathlib import Path as P
from rdkit import Chem
from s2 import bits, TYPES


def main():
    m = Chem.MolFromPDBFile("work/receptor/protonated.pdb", removeHs=False)
    assert Chem.GetFormalCharge(m) == 136
    for atom in m.GetAtoms():
        pdb = atom.GetPDBResidueInfo()
        i = pdb.GetResidueNumber() - 1
        pdb.SetChainId("AB"[i // 518])
        pdb.SetResidueNumber(14 + i % 518)
    protein = plf.Molecule(m)
    fp = plf.Fingerprint(interactions=TYPES)
    cv = {}
    for st in ["A", "B", "C", "matched"]:
        rows = json.loads(P(f"out/w12_s2_{st}.json").read_text())["rows"]
        out = []
        for r in rows:
            k = r["id"]
            if st == "A":
                m = Chem.MolFromPDBFile(f"work/s2/A/{k}.pdb", removeHs=False)
            elif st == "matched":
                m = Chem.MolFromMolFile(f"work/s2/matched/{k}.sdf", removeHs=False)
            else:
                m = Chem.MolFromMolFile(f"work/s1/{st}1/poses/{k}.sdf", removeHs=False)
            new = bits(fp, m, protein)
            out.append(
                dict(
                    id=k,
                    ifp=new,
                    eligible=bool(new) and not (r["guard"] or {}).get("failed", False),
                    changed=new != r["ifp"],
                    eligibility_change=(bool(new) and not (r["guard"] or {}).get("failed", False))
                    != r["eligible"],
                )
            )
        cv[st] = out
        print(st, sum(t["changed"] for t in out), sum(t["eligibility_change"] for t in out), flush=True)
    P("out/w12_receptor_control.json").write_text(
        json.dumps(
            dict(
                raw_charge=136,
                amber_charge=4,
                corrected_charge=4,
                corrections={"GLU_OE2": 72, "ASP_OD2": 58, "Cterm_OXT": 2},
                paired_raw=cv,
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
