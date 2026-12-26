"""Score the explicit first-replay poses, with native or graph-aware IFP routes."""

import csv, json, sys, re, os, subprocess as sp, math, time
from pathlib import Path as P
from rdkit import Chem
import prolif as plf
from chemistry import digest, aligned, recover, probe, sdf, lattice

W = P.cwd()
TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic", "VdWContact"]


def pocket():
    from atommap import receptor_mol

    mol = receptor_mol(P("work/receptor/protonated.pdb"))
    protein = plf.Molecule(mol)
    assert len(protein.residues) == 1036
    return protein


def bits(fp, m, protein):
    if not m:
        return None
    f = fp.generate(plf.Molecule.from_rdkit(m), protein, metadata=True)
    return sorted(f"{res}|{name}" for (_, res), values in f.items() for name in values)


def raw_pdb(q):
    atoms = []
    for l in q.splitlines():
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = l[12:16].strip()
        if el in ("H", "G"):
            continue
        assert el in ("C", "N", "O", "F", "P", "S", "Cl", "Br"), el
        atoms.append(
            f"HETATM{len(atoms) + 1:5d} {el:>2}   UNL L   1    "
            + l[30:54]
            + f"  1.00  0.00          {el:>2}  "
        )
    return "\n".join(atoms + ["END", ""])


def ob_input(q, d, key):
    # Virtual closure sites are not atoms. Export real atom positions and atom types only.
    ls = []
    for l in q.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            if re.fullmatch(r"G[0-9]+", l.split()[-1]):
                continue
            l = re.sub(r"CG[0-9]+\s*$", "C ", l)
        ls.append(l)
    f = d / (key + ".pdbqt")
    f.write_text("\n".join(ls) + "\n")
    path = d / (key + ".sdf")
    ob = sp.run([os.environ["OBABEL"], f.name, "-O", path.name], cwd=d, capture_output=True, check=True)
    (d / (key + ".ob.log")).write_bytes(ob.stderr)
    block = path.read_text().splitlines()
    block[:2] = [key, "  OpenBabel       3D"]
    path.write_text("\n".join(block) + "\n")
    return path


def score(d, items, title):
    outf = d / (title + ".sdf")
    cmd = [
        os.environ["GNINA"],
        "--cpu",
        "1",
        "--seed",
        "12012",
        "--score_only",
        "--cnn_verbose",
        "-r",
        "work/receptor/receptor.pdbqt",
        "-o",
        str(outf),
    ]
    for k, f in items:
        cmd += ["-l", str(f)]
    run = sp.run(
        cmd,
        env=dict(os.environ, LD_LIBRARY_PATH=os.environ["GN_LIBS"]),
        stdout=sp.PIPE,
        stderr=sp.STDOUT,
    )
    (d / (title + ".log")).write_bytes(run.stdout)
    log = run.stdout.decode(errors="replace")
    assert "No GPU detected" not in log and "CUDA error" not in log
    scores = re.findall(
        r"^CNNscore: ([^\n ]+)\s*\nCNNaffinity: ([^\n ]+)\s*\nAffinity: ([^\n ]+) \(kcal/mol\)",
        log,
        re.M,
    )
    blocks = outf.read_text().split("$$$$\n")[:-1] if outf.exists() else []
    job = dict(
        tag=title,
        n=len(items),
        exit=run.returncode,
        n_scores=len(scores),
        n_sdf=len(blocks),
        sha256=digest(run.stdout),
        warnings=len(re.findall("warning", log, re.I)),
    )
    if run.returncode or len(scores) != len(items) or len(blocks) != len(items):
        if len(items) == 1:
            raise RuntimeError((items[0][0], job))
        half = len(items) // 2
        l, a = score(d, items[:half], title + "L")
        r, b = score(d, items[half:], title + "R")
        return l + r, [job, *a, *b]
    results = []
    for (key, path), vals, block in zip(items, scores, blocks, strict=True):
        x, y, z = map(float, vals)
        assert all(math.isfinite(v) for v in (x, y, z))
        assert abs(float(re.search(r">\s+<CNNscore>\s+(\S+)", block)[1]) - x) < 1e-5
        (d / (key + ".scored.sdf")).write_text(block + "$$$$\n")
        results.append(
            dict(
                id=key,
                route=path.suffix[1:],
                input_sha256=digest(path.read_bytes()),
                output_sha256=digest(block + "$$$$\n"),
                CNNscore=x,
                CNNaffinity=y,
                Vina=z,
            )
        )
    return results, [job]


def rank(x):
    return (not x["eligible"], -x["CNNscore"], x["id"])


def main(st, src, job):
    d = W / "work/s2" / job
    d.mkdir(parents=True, exist_ok=False)
    base = W / "work/s1" / f"{src}1" / "poses"
    rows = list(csv.DictReader(open("out/w12_cohort_120.csv")))
    prev = json.loads(P(f"out/w12_s1_{src}1.json").read_text())
    assert len(prev["rows"]) == len(rows) == 120
    fp = plf.Fingerprint(interactions=TYPES)
    protein = pocket()
    items = []
    extra = []
    t0 = time.monotonic()
    for r, stage in zip(rows, prev["rows"], strict=True):
        key = r["id"]
        qpath = base / (key + ".pdbqt")
        q = qpath.read_text()
        assert key == stage["id"] and digest(q) == stage["pose_sha256"]
        rec = dict(pose_sha256=digest(q))
        if st == "A":
            path = qpath if not stage["n_closure_pseudoatoms"] else ob_input(q, d, key)
            block = raw_pdb(q)
            (d / (key + ".pdb")).write_text(block)
            assert "CONECT" not in block
            m = Chem.MolFromPDBBlock(block, removeHs=False)
            rec.update(guard=None, ifp_file_sha256=digest(block))
        else:
            if src == "A":
                path = d / (key + ".sdf")
                path.write_text(sdf(recover(q), key))
            else:
                path = base / (key + ".sdf")
                assert digest(path.read_bytes()) == stage["sdf_sha256"]
            m = Chem.MolFromMolFile(str(path), removeHs=False)
            assert m is not None and m.GetNumAtoms() > m.GetNumHeavyAtoms()
            ref = Chem.MolFromSmiles(r["smiles_pH74"])
            _, info = probe(ref, aligned(ref, m))
            info.update(
                graph_pass=Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.MolToSmiles(ref),
                charge_pass=Chem.GetFormalCharge(m) == int(r["charge_pH74"]),
                lattice_pass=lattice(m) == lattice(recover(q)),
            )
            info["failed"] |= not all(info[t] for t in ["graph_pass", "charge_pass", "lattice_pass"])
            rec.update(guard=info, ifp_file_sha256=digest(path.read_bytes()))
        rec.update(
            ifp=bits(fp, m, protein),
            ifp_parse_failure=m is None,
            ifp_charge=Chem.GetFormalCharge(m) if m else None,
        )
        extra.append(rec)
        items.append((key, path))
    t1 = time.monotonic()
    result, calls = score(d, items, "scores")
    for record, meta in zip(result, extra, strict=True):
        record.update(meta)
        record["eligible"] = bool(meta["ifp"]) and not (meta["guard"] or {}).get("failed", False)
    queue = sorted(result, key=rank)
    assert sum(r["eligible"] for r in result) >= 24
    for i, r in enumerate(queue, 1):
        r["rank"] = i
    obj = dict(
        stack=st,
        s1_source=src,
        job=job,
        ifp_types=TYPES,
        ifp_and_guard_s=t1 - t0,
        gnina_s=time.monotonic() - t1,
        rows=result,
        calls=calls,
        next_ids=[x["id"] for x in queue[:24]],
    )
    P(f"out/w12_s2_{job}.json").write_text(json.dumps(obj, indent=2, allow_nan=False))
    print(
        job,
        len(queue),
        sum(r["eligible"] for r in result),
        sum(r["ifp_parse_failure"] for r in result),
        calls,
        flush=True,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
