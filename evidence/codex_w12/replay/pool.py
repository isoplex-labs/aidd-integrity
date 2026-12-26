"""Create the blinded chemistry strata from both PKM2 source files."""

import collections, hashlib, json, multiprocessing, pathlib, gzip
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors as desc
from rdkit.Chem.MolStandardize.rdMolStandardize import Uncharger
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.warning")
P = pathlib.Path
uncharge = Uncharger()
sha = lambda s: hashlib.sha256(s.encode()).hexdigest()


def flat(m):
    u = Chem.Mol(m)
    Chem.RemoveStereochemistry(u)
    return Chem.MolToSmiles(u)


def scan(line):
    y, n, sid, sm = line
    m = Chem.MolFromSmiles(sm)
    if not m:
        raise ValueError(line)
    can = Chem.MolToSmiles(m)
    key = flat(m)
    # PKM2 has no disconnected records in the original release.
    assert "." not in can
    parent = flat(uncharge.uncharge(m)) if any(a.GetFormalCharge() for a in m.GetAtoms()) else key
    ring = max([len(r) for r in m.GetRingInfo().AtomRings()] or [0])
    het = set(a.GetSymbol() for a in m.GetAtoms())
    if (
        not het <= set("CHNOFPS") | {"Br", "Cl"}
        or m.GetNumHeavyAtoms() not in range(12, 42)
        or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in m.GetAtoms())
    ):
        return (key, parent, sid, ring, y, None)
    tags = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    unresolved = len([k for i, k in tags if k == "?"])
    assigned = len(tags) - unresolved
    ez = sum(
        b.GetStereo()
        in [
            Chem.BondStereo.STEREOE,
            Chem.BondStereo.STEREOZ,
            Chem.BondStereo.STEREOCIS,
            Chem.BondStereo.STEREOTRANS,
        ]
        for b in m.GetBonds()
    )
    return (
        key,
        parent,
        sid,
        ring,
        y,
        [sid, n, can, assigned, unresolved, ez, m.GetNumHeavyAtoms(), desc.CalcNumRotatableBonds(m)],
    )


def main():
    lit = json.loads(P("raw/w10.json").read_text())["lit"]
    danger = set()
    sid_block = set()
    for t in lit.values():
        for group in t["opposite_labels"].values():
            for k, rows in group.items():
                danger.add(flat(Chem.MolFromSmiles(k)))
                for _, sid, _, sm in rows:
                    sid_block.add(sid)
                    danger.add(flat(Chem.MolFromSmiles(sm)))
    lines = []
    for y, f in [(1, "actives"), (0, "inactives")]:
        for n, l in enumerate(P(f"raw/{f}.smi").read_text().splitlines(), 1):
            sm, sid = l.split()
            lines.append((y, n, sid, sm))
    cnt = collections.Counter()
    kept = []
    with multiprocessing.get_context("fork").Pool(12) as pool:
        for key, parent, sid, ring, y, r in pool.imap(scan, lines, 256):
            cnt[f"raw_{y}"] += 1
            if ring >= 12:
                cnt[f"macro_ge12_{y}"] += 1
            if key in danger or parent in danger or sid in sid_block:
                cnt[f"w10_block_{y}"] += 1
                continue
            if r is None:
                continue
            if ring >= 12:
                cnt[f"macro_elements_size_{y}"] += 1
            if r[4] > 0 or r[-1] > 11:
                continue
            cat = "macro" if ring >= 12 else "tetra" if r[3] else "ez" if r[5] else "other"
            cnt[cat + str(y)] += 1
            kept.append([sha(f"12012|{sid}|{r[2]}"), cat, y, ring, *r])
    print(cnt, flush=True)
    with gzip.open("work/pool.json.gz", "wt") as f:
        json.dump(sorted(kept), f)
    obj = dict(
        scan=cnt,
        rdkit=rdBase.rdkitVersion,
        blocked_2d_keys=len(danger),
        blocked_sid=len(sid_block),
        block_sha256=sha(json.dumps([sorted(danger), sorted(sid_block)])),
    )
    P("work/pool_summary.json").write_text(json.dumps(obj, indent=2))


if __name__ == "__main__":
    main()
