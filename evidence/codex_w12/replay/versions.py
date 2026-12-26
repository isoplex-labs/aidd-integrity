"""Record portable public asset identifiers and package versions without environment paths."""

import os, hashlib, json, subprocess as sp
from pathlib import Path as P


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    wanted = {
        "CHEM": "rdkit posebusters gemmi scipy pandas meeko numpy openmm",
        "DOCK": "rdkit meeko vina numpy",
        "MDA": "mdanalysis prolif rdkit meeko numpy scipy",
        "BOL": "boltz rdkit torch pytorch-lightning lightning numpy",
        "OMOL": "mace-torch torch ase cuequivariance cuequivariance-torch e3nn nvidia-ml-py numpy scipy rdkit",
        "MD": "openff-interchange openff-toolkit openff-forcefields openff-nagl openff-nagl-models openmm parmed numpy rdkit",
    }
    prog = """from importlib.metadata import version,PackageNotFoundError
import json,platform,sys
seen={'python':platform.python_version()}
for n in sys.argv[1:]:
    try: seen[n]=version(n)
    except PackageNotFoundError: pass
print(json.dumps(seen))
"""
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "GMX_DISABLE_GPU_DETECTION": "1"}
    versions = {
        k: json.loads(sp.check_output([env[k], "-c", prog, *v.split()], env=env))
        for k, v in wanted.items()
    }
    binaries = {
        x: {"sha256": sha(env[x]), "version": v}
        for x, v in [("UD", "1.2.0"), ("GNINA", "1.3.3"), ("GMX", "2026.4"), ("OBABEL", "3.1.0")]
    }
    cache = P(env["BOLTZ_CACHE"])
    files = [cache / n for n in ("boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols.tar")]
    files += [
        P(env["MACE_MODEL"]),
        P(env["AMBERHOME"]) / "dat/leap/parm/frcmod.ionsjc_tip3p",
        P(env["AMBERHOME"]) / "dat/leap/cmd/leaprc.protein.ff14SB",
    ]
    root = P(env["AMBERHOME"])
    for fname in ["openff-2.3.0.offxml", "openff-gnn-am1bcc-1.0.0.pt"]:
        major_minor = ".".join(versions["MD"]["python"].split(".")[:2])
        [p] = root.glob("lib/python" + major_minor + "/site-packages/**/" + fname)
        files.append(p)
    for name in ["ambertools", "openff-forcefields"]:
        [p] = (root / "conda-meta").glob(name + "-*.json")
        versions["MD"][name] = json.loads(p.read_text())["version"]
    assets = {p.name: sha(p) for p in files}
    meta = dict(
        packages=versions,
        executables=binaries,
        assets=assets,
        stages={
            "1": ["DOCK", "UD"],
            "2": ["MDA", "GNINA", "OBABEL"],
            "3": ["BOL", "CHEM"],
            "4": ["OMOL"],
            "5": ["MD", "MDA", "GMX"],
        },
        release={
            "archive": "LIT-PCBA full_data.tgz",
            "sha256": "93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d",
        },
    )
    P("out/w12_versions.json").write_text(json.dumps(meta, indent=2))
    print(versions)


if __name__ == "__main__":
    main()
