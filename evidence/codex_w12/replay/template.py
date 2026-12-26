"""Set the SEQRES fields for the resolved 14..531 construct, validate dimer registration."""

import os, csv, json
from pathlib import Path as P
from boltz.data.parse.pdb import parse_pdb
from boltz.data.parse.schema import standardize
from boltz.data.mol import load_canonicals
from rdkit import Chem
from chemistry import digest


def build():
    r = P("work/receptor")
    lines = (r / "receptor.pdb").read_text().splitlines()
    header = []
    for ch in "AB":
        seq = [
            l[17:20] for l in lines if l.startswith("ATOM") and l[21] == ch and l[12:16].strip() == "CA"
        ]
        assert len(seq) == 518
        for i in range(0, 518, 13):
            header.append(f"SEQRES {1 + i // 13:3d} {ch}  518  " + " ".join(seq[i : i + 13]))
    path = r / "dimer.pdb"
    path.write_text("\n".join([line.ljust(80) for line in header] + lines) + "\n")
    d = P(os.environ["BOLTZ_CACHE"]) / "mols"
    s = parse_pdb(str(path), load_canonicals(d), d, False, False)
    print(s.data.chains, flush=True)
    print(list(s.sequences.keys()), flush=True)
    assert len(s.data.chains) == 2
    assert all(
        z == json.loads((r / "receptor.json").read_text())["sequence"] for z in s.sequences.values()
    )
    v = {}
    for row in csv.DictReader(open("out/w12_cohort_120.csv")):
        a = row["smiles_pH74"]
        b = standardize(a)
        m = Chem.MolFromSmiles(b)
        v[row["id"]] = dict(
            input=a,
            native=b,
            changed=a != b,
            formal_charge=Chem.GetFormalCharge(m),
            charge_changed=Chem.GetFormalCharge(m) != int(row["charge_pH74"]),
        )
    print(sum(k["changed"] for k in v.values()), sum(k["charge_changed"] for k in v.values()))
    P("out/w12_boltz_preflight.json").write_text(
        json.dumps(
            dict(
                template_ids=list(s.sequences.keys()), template_sha256=digest(path.read_bytes()), cases=v
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    build()
