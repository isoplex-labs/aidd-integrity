#!/usr/bin/env python3
"""Embargoed Uni-Dock/Vina replay on 3HTB. CPU and accelerator stages are separate.

Use the frozen public inputs, a fresh work directory and a single reserved device
for the unidock stage. No device probing or reservation is performed here.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess

BUNDLE_SHA256 = "6bc9503cc7fa661978d4586d45cfea1441ca7970f7914a95ef3a55b08ec11af4"
SEED = 12011
CENTER = [22.7142, -25.2627, -3.283]
SPACING = 0.375
N_MODES = 3


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def unpack(bundle, work):
    if digest(bundle) != BUNDLE_SHA256:
        raise ValueError("Unexpected public fixture digest")
    pack = json.loads(bundle.read_bytes())
    data = work / "data"
    data.mkdir(exist_ok=False, parents=True)
    manifest = pack["manifest"]
    if manifest["pdb"] != "3HTB" or manifest["box_center_A"] != CENTER:
        raise ValueError("Unexpected target")
    (data / "manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    for file, text in pack["files"].items():
        if Path(file).name != file:
            raise ValueError("Expected basenames")
        (data / file).write_text(text)
    assert digest(data/"receptor.pdbqt") == manifest["receptor_sha256"]
    for ligand in manifest["ligands"]:
        assert digest(data/ligand["file"]) == ligand["sha256"]
    for mode in ["flex", "rigid"]:
        folder = data / mode
        folder.mkdir()
        for row in pack["macrocycles"]:
            q = row[mode]
            if (mode == "flex") != (" G0" in q and " CG0" in q):
                raise ValueError(f"Unexpected closure types in {row['name']}")
            (folder/("cid"+row["cid"]+".pdbqt")).write_text(q)
    (data/"names.json").write_text(json.dumps({"cid"+x["cid"]: x["name"] for x in pack["macrocycles"]}))


def inputs(work, mode="flex"):
    d = work/"data"
    files = [d/f"lig{i:04d}.pdbqt" for i in range(50)]
    files += [d/mode/(name+".pdbqt") for name in json.loads((d/"names.json").read_text())]
    assert len(files) == 56 and all(x.is_file() for x in files)
    return files


def vina_one(work, path, mode, size=30):
    from vina import Vina
    v = Vina(sf_name="vina", cpu=4, seed=SEED, verbosity=0)
    v.set_receptor(str(work/"data/receptor.pdbqt"))
    v.set_ligand_from_file(str(path))
    v.compute_vina_maps(center=CENTER, box_size=[size]*3, spacing=SPACING)
    v.dock(exhaustiveness=4, n_poses=N_MODES)
    text = v.poses(n_poses=N_MODES, energy_range=3)
    if "REMARK VINA RESULT:" not in text:
        raise RuntimeError("Missing reported score for "+path.name)
    output = work/"vina"/mode/(path.stem+"_out.pdbqt")
    output.write_text(text)
    return path.stem, v.energies(n_poses=1)[0, 0]


def run_vina(work, jobs, size, rigid_only=False):
    # Rigid sensitivity test reuses the unchanged, independently evaluated 50 controls.
    if rigid_only and size != 28:
        raise ValueError("Use the separate rigid replay only with --vina-size 28")
    modes = ["flex", "rigid"] if size == 30 else ["rigid_28" if rigid_only else "flex_28"]
    for mode in modes:
        (work/"vina"/mode).mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(jobs) as pool:
        tasks = []
        for mode in modes:
            for path in inputs(work, "rigid" if mode.startswith("rigid") else "flex")[50:]:
                tasks.append(pool.submit(vina_one, work, path, mode, size))
        if not rigid_only:
            for path in inputs(work)[:50]:
                tasks.append(pool.submit(vina_one, work, path, modes[0], size))
        for task in as_completed(tasks):
            print(*task.result(), flush=True)


def run_unidock(work, binary):
    visible = os.environ.get("CUDA_VISIBLE_DEVICES", "")
    if not visible or "," in visible or visible in ("-1", "all"):
        raise RuntimeError("Select one authorized device before starting")
    if os.getenv("OMP_NUM_THREADS") != "1":
        raise RuntimeError("This replay requires OMP_NUM_THREADS=1")
    runs = []
    for mode, sizes, n in [("flex", [28, 30], 3), ("rigid", [28, 30], 1)]:
        paths = inputs(work, mode)
        for size in sizes:
            for rep in range(n):
                d = work/"uni"/f"{mode}_{size}_r{rep}"
                d.mkdir(exist_ok=False, parents=True)
                cmd = [str(binary), "--receptor", str(work/"data/receptor.pdbqt"),
                       "--gpu_batch", *map(str, paths), "--dir", str(d), "--scoring", "vina",
                       "--search_mode", "fast", "--num_modes", str(N_MODES), "--seed", str(SEED),
                       "--cpu", "1", "--spacing", str(SPACING), "--energy_range", "3"]
                for axis, c in zip("xyz", CENTER):
                    cmd.extend(["--center_"+axis, str(c), "--size_"+axis, str(size)])
                run = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT, timeout=240)
                (d/"run.log").write_text(run.stdout)
                version = re.search(r"Uni-Dock v([\d.]+)", run.stdout)
                missing = [p.stem for p in paths if not (d/(p.stem+"_out.pdbqt")).exists()]
                info = dict(mode=mode, size=size, rep=rep, rc=run.returncode,
                            version=version.group(1) if version else None, missing=missing,
                            errors=len(re.findall(r"(?im)^.*(?:error|failed|warning).*?$", run.stdout)))
                runs.append(info)
                print(json.dumps(info), flush=True)
                (work/"uni/runs.json").write_text(json.dumps(runs, indent=2))
    (work/"uni/binary.sha256").write_text(digest(binary))
    if any(r["rc"] or r["missing"] for r in runs):
        raise RuntimeError("Incomplete Uni-Dock replay, inspect retained run logs")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["unpack", "vina", "unidock", "check-rifampicin"])
    p.add_argument("work", type=Path)
    p.add_argument("--bundle", type=Path, default=Path("evidence/codex_w2/w2_3htb_inputs.json"))
    p.add_argument("--binary", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--vina-size", type=int, choices=(28, 30), default=30)
    p.add_argument("--rigid-only", action="store_true")
    args = p.parse_args()
    work = args.work.resolve()
    if args.stage == "unpack":
        unpack(args.bundle, work)
    elif args.stage == "vina":
        run_vina(work, args.jobs, args.vina_size, args.rigid_only)
    elif args.stage == "check-rifampicin":
        # Post hoc confirmation of the long reconstructed bond. Keep it out of the primary ranking.
        mode = "confirm" if args.vina_size == 30 else "confirm_28"
        (work/"vina"/mode).mkdir(parents=True, exist_ok=False)
        print(vina_one(work, work/"data/flex/cid135398735.pdbqt", mode, args.vina_size))
    elif args.binary:
        run_unidock(work, args.binary.resolve())
    else:
        p.error("unidock requires --binary")


if __name__ == "__main__":
    main()
