"""Start from released experimental inputs only. Predictions and timing are never imported."""

from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import sys
import json
import shutil


def main(source, dest):
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    src, root = Path(source).resolve(), Path(dest).resolve()
    if root.exists() and any(root.iterdir()):
        raise SystemExit("Choose an empty working directory for the independent run.")
    for d in ("raw", "src", "work/receptor", "out/meters", "logs", "tmp"):
        (root / d).mkdir(exist_ok=True, parents=True)
    for p in (src / "replay").glob("*.py"):
        shutil.copyfile(p, root / "src" / p.name)
    for n in ("cohort_120.csv", "source.json", "protocol.json", "md_amendment.json", "receptor.json"):
        filename = "w12_" + n
        shutil.copyfile(src / filename, root / "out" / filename)
    shutil.copyfile(src / "w12_receptor.json", root / "work/receptor/receptor.json")
    with ZipFile(src / "w12_observations.zip") as records:
        for f in (
            "w12_identity_check.json",
            "w12_boltz_preflight.json",
            "w12_analysis_plan.json",
            "w12_mace_meta.json",
        ):
            (root / "out" / f).write_bytes(records.read(f))
    with ZipFile(src / "w12_screen.zip") as screen:
        for f in screen.namelist():
            if f.startswith("assay/") or f == "receptor/5X1V.pdb":
                (root / "raw" / Path(f).name).write_bytes(screen.read(f))
            elif f.startswith("receptor/"):
                (root / "work/receptor" / Path(f).name).write_bytes(screen.read(f))
    with ZipFile(src / "w12_shells.zip") as water:
        (root / "raw/tip3p.pdb").write_bytes(water.read("tip3p.pdb"))
    read = lambda p: json.loads((root / "out" / p).read_bytes())
    assert (
        sha256((root / "out/w12_cohort_120.csv").read_bytes()).hexdigest()
        == read("w12_protocol.json")["cohort_sha256"]
    )
    assert (
        sha256((root / "raw/5X1V.pdb").read_bytes()).hexdigest()
        == read("w12_source.json")["files"]["5X1V.pdb"]
    )
    for n, digest in read("w12_receptor.json")["sha256"].items():
        assert sha256((root / "work/receptor" / n).read_bytes()).hexdigest() == digest
    print("Initialized a separate working copy of the frozen panel, receptor and water library.")


if __name__ == "__main__":
    main(*sys.argv[1:])
