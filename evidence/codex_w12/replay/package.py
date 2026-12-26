"""Collect only the requested experiment. Do not bring paths, host logs, or pilot trajectories into the evidence."""

import sys, json
from pathlib import Path as P
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import hashlib

OUT = P("out")
D = P("release")
D.mkdir(exist_ok=True)


def read(p):
    return json.loads(P(p).read_bytes())


def zip_output(label):
    return ZipFile(D / f"w12_{label}.zip", "w", compression=ZIP_DEFLATED, compresslevel=6)


def add(z, name, p, sha=None):
    zinfo = ZipInfo(str(name))
    zinfo.external_attr = 0o644 << 16
    data = P(p).read_bytes()
    if sha:
        assert hashlib.sha256(data).hexdigest() == sha, (name, sha)
    assert not name.startswith("/") and ".." not in P(name).parts
    if not str(name).endswith((".npy", ".npz", ".gz")):
        data.decode()
        assert str(P.cwd()).encode() not in data, name
    z.writestr(zinfo, data, compress_type=ZIP_DEFLATED, compresslevel=6)


def screen():
    rec = read(OUT / "w12_receptor.json")
    with zip_output("screen") as z:
        add(z, "receptor/5X1V.pdb", "raw/5X1V.pdb", read(OUT / "w12_source.json")["files"]["5X1V.pdb"])
        for name, sha in rec["sha256"].items():
            add(z, "receptor/" + name, P("work/receptor") / name, sha)
        add(
            z,
            "receptor/dimer.pdb",
            "work/receptor/dimer.pdb",
            read(OUT / "w12_boltz_preflight.json")["template_sha256"],
        )
        for p in sorted(P("raw").glob("aid_*.csv")):
            add(z, "assay/" + p.name, p)
        for st in "ABC":
            for rep in "123":
                job = st + rep
                name = "s1/" + job + "/"
                root = P("work/s1") / job
                for t in read(OUT / ("w12_s1_" + job + ".json"))["rows"]:
                    k = t["id"]
                    add(z, name + k + ".pdbqt", root / (k + ".pdbqt"), t["input_sha256"])
                    add(
                        z,
                        name + "poses/" + k + ".pdbqt",
                        root / "poses" / (k + ".pdbqt"),
                        t["pose_sha256"],
                    )
                    add(z, name + "poses/" + k + "_out.pdbqt", root / "poses" / (k + "_out.pdbqt"))
                    if st != "A":
                        add(
                            z,
                            name + "poses/" + k + ".sdf",
                            root / "poses" / (k + ".sdf"),
                            t["sdf_sha256"],
                        )
        for job in ["A", "B", "C", "matched"]:
            root = P("work/s2") / job
            for row in read(OUT / ("w12_s2_" + job + ".json"))["rows"]:
                k = row["id"]
                name = "s2/" + job + "/" + k
                add(z, name + ".scored.sdf", root / (k + ".scored.sdf"), row["output_sha256"])
                if job == "A":
                    add(z, name + ".pdb", root / (k + ".pdb"), row["ifp_file_sha256"])
                    if row["route"] == "sdf":
                        add(z, name + ".pdbqt", root / (k + ".pdbqt"))
                        add(z, name + ".sdf", root / (k + ".sdf"), row["input_sha256"])
                if job == "matched":
                    add(z, name + ".sdf", root / (k + ".sdf"), row["input_sha256"])


def observations():
    for n in [
        "cohort_120.csv",
        "source.json",
        "protocol.json",
        "md_amendment.json",
        "receptor.json",
        "versions.json",
    ]:
        p = OUT / ("w12_" + n)
        (D / p.name).write_bytes(p.read_bytes())
    with zip_output("observations") as z:
        for p in sorted(OUT.glob("w12_*.json")):
            if not (D / p.name).exists():
                add(z, p.name, p)
        for p in sorted((OUT / "meters").glob("*.json")):
            assert read(p)["exit"] == 0
            add(z, "meters/" + p.name, p)
            add(z, "meters/" + p.name + ".gz", str(p) + ".gz")


def folds():
    with zip_output("folds") as z:
        for job in ["A", "B", "C", "A_common", "A_repeat", "B_repeat", "C_repeat"]:
            v = (
                read(OUT / ("w12_s3_" + job + ".json"))
                if not job.endswith("_repeat")
                else dict(attempts=[read(OUT / ("w12_repeat_" + job[0] + ".json"))["audit"]])
            )
            for t in v["attempts"]:
                k = t["id"]
                folder = job + "/round" + str(t["cycle"])
                target = P("work/s3") / folder
                root = (
                    target / k / ("boltz_results_" + k)
                    if job.startswith("B")
                    else target / "batch" / "boltz_results_inputs"
                )
                pred = root / "predictions" / k
                r = target / "traces" / k
                n = folder + "/" + k + "/"
                for fname in ["structure.npy", "affinity.npy", "source_indices.npy"] + (
                    ["initial.npy"] if t["structure"]["retry"] else []
                ):
                    add(z, n + fname, r / fname)
                add(z, n + "input.yaml", root.parent / "inputs" / (k + ".yaml"), t["yaml_sha256"])
                add(z, n + "model.cif", pred / (k + "_model_0.cif"), t["model_sha256"])
                add(z, n + "protein.pdb", r / "protein.pdb", t["protein_sha256"])
                add(z, n + "lig.sdf", r / "lig.sdf", t["ligand_sha256"])


def shells():
    with zip_output("shells") as z:
        add(z, "tip3p.pdb", "raw/tip3p.pdb", read(OUT / "w12_mace_meta.json")["tip3p_sha256"])
        for st in "ABC":
            for k in read(OUT / ("w12_s4_" + st + ".json"))["input_ids"]:
                f = st + "/" + k + ".npz"
                add(z, f, P("work/s4") / f)
        for path in sorted(OUT.glob("w12_s4_*.json")):
            records = read(path)
            for row in records["rows"]:
                for term, suffix in zip(row["terms"], ["combo", "water", "drug"], strict=True):
                    f = records["job"] + "/" + row["id"] + "_" + suffix + ".npz"
                    add(z, f, P("work/s4") / f, term["node_sha256"])


def pockets():
    checks = read(OUT / "w12_trajectory_audit.json")["runs"]
    with zip_output("pockets") as z:
        for path in sorted(OUT.glob("w12_s5_*.json")):
            job = read(path)
            for row in job["rows"]:
                folder = job["job"] + "/" + row["id"] + "/"
                d = P("work/s5") / folder
                kinetic = checks[job["job"]][row["id"]]["velocities"]
                add(
                    z,
                    folder + "sum_v2.npy",
                    P("work/verification") / job["job"] / (row["id"] + ".npy"),
                    kinetic["sum_v2_sha256"],
                )
                add(z, folder + "md_pocket.npz", d / "md_pocket.npz", row["trajectory"]["pocket_sha256"])
                add(z, folder + "md.mdp", d / "md.mdp", row["setup"]["md_mdp_sha256"])
                add(z, folder + "tpr_masses.json", d / "tpr_masses.json", row["setup"]["mass_sha256"])
                for name in [
                    "relax.mdp",
                    "em.mdp",
                    "mapping.json",
                    "lig.sdf",
                    "md_temp.xvg",
                    "ligand.top",
                ]:
                    add(z, folder + name, d / name)
                if job["stack"] == "C":
                    add(z, folder + "mass.mdp", d / "mass.mdp")


def systems():
    seen = set()
    with zip_output("systems") as z:
        for file in sorted(OUT.glob("w12_s5_*.json")):
            job = read(file)
            for row in job["rows"]:
                path = P("work/s5") / job["job"] / row["id"]
                names = [
                    ("em.gro", row["setup"]["em_gro_sha256"]),
                    ("wet.top", row["wet"]["top_sha256"]),
                ]
                if job["stack"] == "C":
                    names.append(("pre.top", row["setup"]["md_top_sha256"]))
                for name, key in names:
                    if key in seen:
                        continue
                    add(z, key + P(name).suffix, path / name, key)
                    seen.add(key)


if __name__ == "__main__":
    for t in sys.argv[1:]:
        {
            "screen": screen,
            "observations": observations,
            "folds": folds,
            "shells": shells,
            "pockets": pockets,
            "systems": systems,
        }[t]()
        print(t, (D / ("w12_" + t + ".zip")).stat().st_size)
