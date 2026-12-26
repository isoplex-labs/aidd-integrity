"""Blind stratification, public PubChem BioAssay reconciliation and cohort freeze."""

import collections, csv, gzip, hashlib, io, json, os, subprocess, time
from pathlib import Path as P
from rdkit import Chem
from rdkit.Chem.MolStandardize.rdMolStandardize import Uncharger, LargestFragmentChooser
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.warning")
un = Uncharger()
chooser = LargestFragmentChooser(preferOrganic=True)


def sha(s):
    return hashlib.sha256(s if isinstance(s, bytes) else s.encode()).hexdigest()


def parent(m):
    t = un.uncharge(chooser.choose(m))
    Chem.SanitizeMol(t)
    return Chem.MolToSmiles(t)


def pug(sids):
    path = P("raw") / ("aid_" + sha(",".join(sids))[:16] + ".csv")
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1631/CSV?sid=" + ",".join(sids)
    if not path.exists():
        time.sleep(0.5)
        data = subprocess.check_output(["curl", "-LfSs", "--max-time", "90", "--retry", "3", url])
        assert data.startswith(b"PUBCHEM_RESULT_TAG,")
        path.write_bytes(data)
    rows = list(csv.DictReader(io.StringIO(path.read_text())))
    return [x for x in rows if x["PUBCHEM_SID"]]


def main():
    pool = json.load(gzip.open("work/pool.json.gz"))
    source = {
        i: P("raw/" + stem + ".smi").read_text().splitlines()
        for i, stem in enumerate(["inactives", "actives"])
    }
    filtered = []
    groups = collections.Counter()
    for a in pool:
        hashkey, cat, y, ring, sid, n, can, nt, _, nz, nh, rot = a
        if groups[y, cat] >= (200 if cat == "other" else 65):
            continue
        if nh > 36 or rot > 9:
            continue
        if cat == "macro" and ring > 18:
            continue
        groups[y, cat] += 1
        filtered.append(a)
    sids = [r[4] for r in filtered]
    assert len(sids) == len(set(sids))
    print(len(sids), groups, flush=True)
    assay = collections.defaultdict(list)
    for i in range(0, len(sids), 60):
        for row in pug(sids[i : i + 60]):
            assay[row["PUBCHEM_SID"]].append(row)
    cmd = [os.environ["OBABEL"], "-ismi", "-osmi", "-p", "7.4"]
    result = subprocess.run(
        cmd,
        input="".join(f"{r[6]} {r[4]}\n" for r in filtered),
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    ph = {l.split()[1]: l.split()[0] for l in result.stdout.splitlines()}
    reject = collections.Counter()
    ready = []
    for hashkey, cat, y, ring, sid, n, can, nt, _, nz, nh, rot in filtered:
        inp = source[y][n - 1]
        assert inp.split()[1] == sid
        if len(assay[sid]) != 1:
            reject["no_unique_row"] += 1
            continue
        a = assay[sid][0]
        if (
            a["PUBCHEM_ACTIVITY_OUTCOME"] != ["Inactive", "Active"][y]
            or not a["PUBCHEM_CID"].isdigit()
            or (y and a["Phenotype"] != "Activator")
        ):
            reject["assay_outcome_or_CID"] += 1
            continue
        m = Chem.MolFromSmiles(can)
        m2 = Chem.MolFromSmiles(a["PUBCHEM_EXT_DATASOURCE_SMILES"])
        if m2 is None or parent(m) != parent(m2):
            reject["different_deposited_stereo_parent"] += 1
            continue
        p = Chem.MolFromSmiles(ph[sid]) if sid in ph else None
        if p is None or parent(p) != parent(m):
            reject["different_pH_parent"] += 1
            continue
        q = Chem.GetFormalCharge(p)
        if abs(q) > 2:
            reject["charge_range"] += 1
            continue
        psm = Chem.MolToSmiles(p)
        if cat == "other":
            cat = "ion" if q else "neutral"
        r = dict(
            sid=sid,
            cid=a["PUBCHEM_CID"],
            target="PKM2",
            aid=1631,
            active=y,
            assay_outcome=a["PUBCHEM_ACTIVITY_OUTCOME"],
            phenotype=a["Phenotype"],
            source_row=n,
            source_smiles=inp.split()[0],
            canonical_isomeric_smiles=can,
            smiles_pH74=psm,
            charge_pH74=q,
            spin_multiplicity=1,
            inchikey_pH74=Chem.MolToInchiKey(p),
            stratum=cat,
            tetra=nt,
            ez=nz,
            max_ring=ring,
            heavy_atoms=nh,
            rotatable=rot,
            source_line_sha256=sha(inp),
            sha256=sha(psm),
        )
        ready.append(r)
    print(
        "eligible", collections.Counter((r["active"], r["stratum"]) for r in ready), reject, flush=True
    )
    chosen = []
    counts = collections.Counter()
    for y, slots in [
        (1, [("tetra", 3), ("ez", 10), ("ion", 12), ("neutral", None)]),
        (0, [("macro", 4), ("tetra", 20), ("ez", 16), ("ion", 20), ("neutral", None)]),
    ]:
        total = [80, 40][y]
        for cat, quota in slots:
            remain = total - sum(r["active"] == y for r in chosen)
            if quota is None:
                quota = remain
            for r in ready:
                if r["active"] != y or r["stratum"] != cat:
                    continue
                if counts[y, cat] == quota:
                    break
                if any(
                    t["inchikey_pH74"][:14] == r["inchikey_pH74"][:14] or t["cid"] == r["cid"]
                    for t in chosen
                ):
                    continue
                chosen.append(r)
                counts[y, cat] += 1
            if counts[y, cat] != quota and not (y and cat == "tetra"):
                raise RuntimeError((cat, quota, counts))
    chosen.sort(key=lambda r: sha(f"12012|order|{r['sid']}"))
    assert len(chosen) == 120 and sum(r["active"] for r in chosen) == 40
    records = [dict(id=f"p{i:03}", **r) for i, r in enumerate(chosen, 1)]
    with open("out/w12_cohort_120.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    meta = json.loads(P("work/pool_summary.json").read_text())
    meta.update(
        selection=dict(
            screened=len(sids),
            excluded=reject,
            kept={f"{y}_{k}": n for (y, k), n in counts.items()},
            charges=collections.Counter(r["charge_pH74"] for r in records),
        ),
        files={
            f: sha(P("raw", f).read_bytes())
            for f in ["5X1V.pdb", "actives.smi", "inactives.smi", "w10.json", "aid1631.json"]
        },
        cohort_sha256=sha(P("out/w12_cohort_120.csv").read_bytes()),
        public_assay={r["sid"]: assay[r["sid"]][0] for r in records},
    )
    P("out/w12_source.json").write_text(json.dumps(meta, indent=2))
    print(meta["selection"], meta["cohort_sha256"])


if __name__ == "__main__":
    main()
