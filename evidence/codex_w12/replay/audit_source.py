"""Supplementary normalized parent and linked SID audit. No ranking or sampling here."""

import csv, json, hashlib
from pathlib import Path as P
from rdkit import Chem
from rdkit.Chem.MolStandardize.rdMolStandardize import LargestFragmentChooser, Uncharger
from pool import flat


def sha(s):
    return hashlib.sha256(s if isinstance(s, bytes) else s.encode()).hexdigest()


def main():
    meta = json.loads(P("out/w12_source.json").read_text())
    block = json.loads(P("raw/w10.json").read_text())["lit"]
    banned = set()
    sids = set()
    normalized = set()
    chooser = LargestFragmentChooser(preferOrganic=True)
    un = Uncharger()

    def parent(s):
        m = un.uncharge(chooser.choose(Chem.MolFromSmiles(s)))
        Chem.SanitizeMol(m)
        return flat(m)

    for t in block.values():
        for group in t["opposite_labels"].values():
            for k, rows in group.items():
                banned.add(flat(Chem.MolFromSmiles(k)))
                normalized.add(parent(k))
                for _, sid, _, sm in rows:
                    sids.add(sid)
                    banned.add(flat(Chem.MolFromSmiles(sm)))
                    normalized.add(parent(sm))
    assert sha(json.dumps([sorted(banned), sorted(sids)])) == meta["block_sha256"]
    records = list(csv.DictReader(open("out/w12_cohort_120.csv")))
    assay = meta["public_assay"]
    source = {
        i: P("raw/" + s + ".smi").read_text().splitlines()
        for i, s in enumerate(["inactives", "actives"])
    }
    rows = []
    for t in records:
        a = assay[t["sid"]]
        r = source[int(t["active"])][int(t["source_row"]) - 1]
        assert (
            a["PUBCHEM_CID"] == t["cid"]
            and a["PUBCHEM_ACTIVITY_OUTCOME"] == t["assay_outcome"]
            and t["sid"] not in sids
        )
        assert sha(r) == t["source_line_sha256"] and r.split() == [t["source_smiles"], t["sid"]]
        assert t["sha256"] == sha(t["smiles_pH74"])
        keys = [
            parent(v)
            for v in (
                t["source_smiles"],
                t["canonical_isomeric_smiles"],
                t["smiles_pH74"],
                a["PUBCHEM_EXT_DATASOURCE_SMILES"],
            )
        ]
        assert len(set(keys)) == 1 and keys[0] not in normalized
        rows.append(dict(id=t["id"], parent=keys[0], source_line=r))
    assert len(set(t["parent"] for t in rows)) == len(rows) == 120
    # Additional cross-dataset check over the separate W10 ADMET witness collection.
    tdc = json.loads(P("raw/w10.json").read_text())["tdc"]
    witnesses = {k: [r["smiles"] for r in data["witnesses"].values()] for k, data in tdc.items()}
    other = {parent(sm) for group in witnesses.values() for sm in group}
    assert not any(v["parent"] in other for v in rows)
    cross = dict(
        case_counts={k: len(v) for k, v in witnesses.items()},
        neutral_parents=len(other),
        sha256=sha(json.dumps(sorted(other))),
        collisions=0,
    )
    report = dict(
        w10_TDC_witness_check=cross,
        block_sids=sorted(sids),
        block_flat=sorted(banned),
        block_neutral_parent=sorted(normalized),
        records=rows,
    )
    P("out/w12_identity_check.json").write_text(json.dumps(report, indent=2))
    print(
        "W10 normalized parent, blocked SID, BioAssay and source-row checks",
        len(sids),
        len(normalized),
        len(rows),
    )


if __name__ == "__main__":
    main()
