"""Independent ligand preparation and three equal-manifest Uni-Dock replays."""

import csv, json, os, re, sys, time, subprocess as sp, multiprocessing
from pathlib import Path as P
from concurrent.futures import ThreadPoolExecutor
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
import meeko
from chemistry import digest, aligned, recover, probe, sdf

W = P.cwd()
SEED = 12012


def prep(job):
    st, d, r = job
    key = r["id"]
    mol = Chem.AddHs(Chem.MolFromSmiles(r["smiles_pH74"]))
    mol.SetProp("_Name", key)
    prm = AllChem.ETKDGv3()
    prm.numThreads = 1
    prm.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, prm):
        prm.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, prm):
            raise ValueError("embedding " + key)
    if AllChem.MMFFHasAllMoleculeParams(mol):
        forcefield = "MMFF94s"
        rc = AllChem.MMFFOptimizeMolecule(mol, mmffVariant=forcefield, maxIters=1000)
    else:
        forcefield = "UFF"
        if not AllChem.UFFHasAllMoleculeParams(mol):
            raise ValueError(key)
        rc = AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    if rc < 0:
        raise ValueError((key, forcefield, rc))
    # Avoid the cut-ring representation on guarded routes (W2). No bonds outside rings are frozen.
    rigid = st != "A" and int(r["max_ring"]) >= 7
    (setup,) = meeko.MoleculePreparation(rigid_macrocycles=rigid).prepare(mol)
    qt, ok, msg = meeko.PDBQTWriterLegacy.write_string(setup)
    if not ok or re.search(r"\b(nan|inf)\b", qt, re.I):
        raise ValueError((key, msg))
    (d / (key + ".pdbqt")).write_text(qt)
    return dict(
        id=key,
        minimization=forcefield,
        minimization_rc=rc,
        input_sha256=digest(qt),
        use_random_coords=prm.useRandomCoords,
        rigid_ring=rigid,
        n_closure_pseudoatoms=len(re.findall(r"^ATOM.*\sG\d+\s*$", qt, re.M)),
    )


def run(st, rep, trial=False):
    label = f"{st}{rep}"
    d = W / "work" / ("pilot1" if trial else "s1") / label
    out = d / "poses"
    out.mkdir(parents=True, exist_ok=False)
    cohort = W / "out/w12_cohort_120.csv"
    rows = list(csv.DictReader(cohort.open()))
    rec = W / "work/receptor"
    center = json.loads((rec / "receptor.json").read_text())["center_A"]
    started = time.monotonic()
    jobs = [(st, d, r) for r in rows]
    if st == "C":
        with multiprocessing.get_context("fork").Pool(4) as p:
            records = p.map(prep, jobs)
    else:
        records = list(map(prep, jobs))
    t1 = time.monotonic()
    if trial:
        print([r for r in records if r["n_closure_pseudoatoms"]])
    flags = [
        "--scoring",
        "vina",
        "--search_mode",
        "fast",
        "--num_modes",
        "3",
        "--seed",
        str(SEED),
        "--cpu",
        "1",
        "--spacing",
        "0.375",
        "--energy_range",
        "3",
    ]
    for axis, v in zip("xyz", center, strict=True):
        flags.extend(["--center_" + axis, str(v), "--size_" + axis, "26"])
    threads = 6 if st == "A" else 1

    def call(j):
        names = [x["id"] + ".pdbqt" for x in rows[j : j + 30]]
        cmd = [
            os.environ["UD"],
            "--receptor",
            str(rec / "receptor.pdbqt"),
            "--gpu_batch",
            *names,
            "--dir",
            "poses",
            *flags,
        ]
        stime = time.monotonic()
        log = sp.run(
            cmd,
            cwd=d,
            env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
            stdout=sp.PIPE,
            stderr=sp.STDOUT,
        )
        (d / f"{j}.log").write_bytes(log.stdout)
        if log.returncode or b"CUDA error" in log.stdout:
            raise RuntimeError((label, j, log.returncode))
        return dict(
            offset=j,
            files=names,
            exit=log.returncode,
            log_sha256=digest(log.stdout),
            start_s=stime - started,
            end_s=time.monotonic() - started,
        )

    with ThreadPoolExecutor(max_workers=4 if st == "C" else 1) as pool:
        calls = list(pool.map(call, range(0, 120, 30)))
    t2 = time.monotonic()
    for r, original in zip(records, rows, strict=True):
        key = r["id"]
        body = (out / (key + "_out.pdbqt")).read_text()
        if not body.startswith("MODEL 1\n") or "ENDMDL" not in body:
            raise ValueError(("invalid output", label, key))
        first = body.split("ENDMDL")[0].split("\n", 1)[1]
        (out / (key + ".pdbqt")).write_text(first)
        score = float(re.search(r"REMARK VINA RESULT:\s+([-\d.]+)", first)[1])
        r.update(score=score, pose_sha256=digest(first), models=body.count("ENDMDL"))
        if st != "A":
            mol = recover(first)
            block = sdf(mol, key)
            (out / (key + ".sdf")).write_text(block)
            r.update(sdf_sha256=digest(block))
            if st == "C":
                ref = Chem.MolFromSmiles(original["smiles_pH74"])
                _, info = probe(ref, aligned(ref, mol))
                info["graph_pass"] = Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(ref)
                r["guard"] = info
    obj = dict(
        stack=st,
        replicate=int(rep),
        cohort_sha256=digest(cohort.read_bytes()),
        unidock_sha256=digest(P(os.environ["UD"]).read_bytes()),
        rdkit=rdBase.rdkitVersion,
        meeko=meeko.__version__,
        flags=flags,
        omp=threads,
        calls=calls,
        rows=records,
        preparation_s=t1 - started,
        docking_s=t2 - t1,
        export_s=time.monotonic() - t2,
    )
    path = d / "results.json" if trial else W / "out" / f"w12_s1_{label}.json"
    path.write_text(json.dumps(obj, allow_nan=False, indent=2))
    print(
        label,
        "guard alerts",
        [
            (r["id"], r["guard"]["changes"], r["guard"]["max_bond_excess_A"])
            for r in records
            if "guard" in r and r["guard"]["failed"]
        ],
    )


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), "--pilot" in sys.argv)
