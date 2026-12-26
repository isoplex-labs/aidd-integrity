"""Build, equilibrate and analyze all six incoming molecular identities without substitution."""

import os, sys, subprocess as sp, time, datetime, re, shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path as P
from mdprep import digest, read, dump

ROOT = P.cwd()


def log(*args):
    print(datetime.datetime.now(datetime.timezone.utc).isoformat(), *args, flush=True)


def execute(argv, cwd, tag, device=False, threads=1):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    if not device:
        env.update(CUDA_VISIBLE_DEVICES="", GMX_DISABLE_GPU_DETECTION="1")
    logpath = cwd / (tag + ".txt")
    with logpath.open("w") as h:
        process = sp.run(argv, cwd=cwd, env=env, stdout=h, stderr=sp.STDOUT)
    if process.returncode:
        print(logpath.read_text()[-1800:], flush=True)
        raise RuntimeError((tag, cwd.name, process.returncode))


def ffpath(st, origin, job, k):
    return ROOT / "work/s5" / job / k


def prepare(st, origin, job, k, trial=False):
    d = ffpath(st, origin, job, k)
    s4 = read(f"out/w12_s4_{origin}.json")
    [r] = [v for v in s4["rows"] if v["id"] == k]
    src = ROOT / "work/s3" / origin / f"round{r['source_cycle']}/traces" / k
    assert (
        digest(src / "protein.pdb") == r["source_protein_sha256"]
        and digest(src / "lig.sdf") == r["source_ligand_sha256"]
    )
    t = time.monotonic()
    if origin != st:
        assert origin == "B" and st in "AC"
        b = ROOT / "work/s5/B" / k
        d.mkdir()
        for name in (
            "ff.json",
            "wet.json",
            "em.gro",
            "wet.top",
            "index.ndx",
            "mapping.json",
            "lig.sdf",
            "ligand.top",
            "relax.mdp",
            "em.mdp",
        ):
            shutil.copyfile(b / name, d / name)
        assert digest(d / "em.gro") == read(b / "setup.json")["em_gro_sha256"]
        assert digest(d / "wet.top") == read(b / "wet.json")["top_sha256"]
        assert digest(d / "lig.sdf") == r["source_ligand_sha256"]
        execute([os.environ["MDA"], "-u", str(ROOT / "src/mdprep.py"), str(d), st], d, "set_md")
        common = read(b / "prep.json")
        meta = dict(
            id=k,
            minimization=common["minimization"],
            reuse_minimized="B",
            tpr_and_copy_s=time.monotonic() - t,
            prepared_unix=time.time(),
        )
        dump(d / "prep.json", meta)
        log("frozen reference restart", job, k)
        return meta
    execute([os.environ["MD"], "-u", "src/ff.py", str(src), str(d), k], ROOT, f"logs/ff_{job}_{k}")
    return prepare_after_export(d, st, t, trial)


def prepare_after_export(d, st, t, trial=False):
    k = d.name
    afterff = time.monotonic()
    exe = os.environ["GMX"]
    execute([os.environ["MDA"], "-u", str(ROOT / "src/mdprep.py"), str(d), "prep"], d, "solvate")
    postwater = time.monotonic()
    setup = [
        "-ntmpi",
        "1",
        "-ntomp",
        "12",
        "-pin",
        "off",
        "-nb",
        "cpu",
        "-pme",
        "cpu",
        "-bonded",
        "cpu",
        "-update",
        "cpu",
    ]
    info = {}
    for part in ("relax", "em"):
        if part == "em":
            execute(
                [exe, "grompp", "-f", "em.mdp", "-c", "relax.gro", "-p", "wet.top", "-o", "em.tpr"],
                d,
                "em_grompp2",
            )
        execute([exe, "mdrun", "-deffnm", part, *setup], d, part, threads=12)
        text = (d / (part + ".txt")).read_text()
        assert not re.search(r"can not be settled|LINCS WARNING|Fatal error", text, re.I)
        force = float(re.search(r"Maximum force\s*=\s*(\S+)", text)[1])
        pot = float(re.search(r"Potential Energy\s*=\s*(\S+)", text)[1])
        info[part] = dict(
            max_force=force,
            potential_kJ_mol=pot,
            steps=int(re.search(r"in (\d+) steps", text)[1]),
            converged="converged to Fmax" in text,
            tpr_sha256=digest(d / (part + ".tpr")),
        )
    assert info["em"]["max_force"] < 1000, (k, info)
    afterem = time.monotonic()
    execute(
        [os.environ["MDA"], "-u", str(ROOT / "src/mdprep.py"), str(d), st, *(["1000"] if trial else [])],
        d,
        "set_md",
    )
    meta = dict(
        id=k,
        minimization=info,
        ff_s=afterff - t,
        solvation_s=postwater - afterff,
        minimization_s=afterem - postwater,
        tpr_s=time.monotonic() - afterem,
        prepared_unix=time.time(),
    )
    dump(d / "prep.json", meta)
    log("prepared", k, info["em"]["steps"], info["em"]["max_force"])
    return meta


def md(st, d, prefix="md", cpu_only=False):
    t = time.monotonic()
    unix = time.time()
    flags = ["-ntmpi", "1", "-ntomp", "6", "-pin", "off", "-tunepme" if st == "A" else "-notunepme"]
    mode = "cpu" if cpu_only else "gpu"
    flags += ["-nb", mode, "-pme", mode, "-bonded", mode, "-update", mode]
    execute(
        [os.environ["GMX"], "mdrun", "-s", "md.tpr", "-deffnm", prefix, *flags],
        d,
        prefix + "_run",
        device=not cpu_only,
        threads=6,
    )
    meta = dict(start_unix=unix, finish_unix=time.time(), elapsed_s=time.monotonic() - t, flags=flags)
    dump(d / (prefix + "_run.json"), meta)
    log("ran", st, d.name, meta["elapsed_s"])
    return meta


def observe(st, d):
    t = time.monotonic()
    execute(
        [os.environ["MDA"], "-u", "src/mdread.py", str(d), st],
        ROOT,
        "logs/audit_" + d.parent.name + "_" + d.name,
    )
    v = read(d / "md_read.json")
    result = dict(
        id=d.name,
        reading_s=time.monotonic() - t,
        ff=read(d / "ff.json"),
        wet=read(d / "wet.json"),
        prep=read(d / "prep.json"),
        setup=read(d / "setup.json"),
        run=read(d / "md_run.json"),
        trajectory=v,
    )
    assert not any(v["thermo"]["log_warnings"].values())
    assert v["production_frames"] == 100
    log("read", d.name, v["thermo"]["t0_K"], v["decision"], v[v["decision"]]["stable_frames"])
    return result


def main(st, origin, job):
    s4 = read(f"out/w12_s4_{origin}.json")
    ids = s4["next_ids"]
    assert len(set(ids)) == len(ids) == 6 and s4["origin"] == origin
    d = ROOT / "work/s5" / job
    d.mkdir(parents=True, exist_ok=False)
    n = 1 if st == "B" else 4
    t = time.monotonic()
    with ThreadPoolExecutor(n) as pool:
        list(pool.map(lambda k: prepare(st, origin, job, k), ids))
        t1 = time.monotonic()
        list(pool.map(lambda k: md(st, d / k), ids))
        t2 = time.monotonic()
        records = list(pool.map(lambda k: observe(st, d / k), ids))
    passed = [r["id"] for r in records if r["trajectory"][r["trajectory"]["decision"]]["survives"]]
    dump(
        f"out/w12_s5_{job}.json",
        dict(
            stack=st,
            origin=origin,
            job=job,
            workers=n,
            mdrun_s=t2 - t1,
            preparation_s=t1 - t,
            analysis_s=time.monotonic() - t2,
            input_ids=ids,
            rows=records,
            next_ids=passed,
        ),
    )
    log("complete", job, len(passed))


if __name__ == "__main__":
    main(*sys.argv[1:])
