#!/bin/sh
# Run from any working directory with the selected pre-provisioned interpreter.
set -eu
cd "$(dirname "$0")/.."
PYTHON=${PYTHON:-python3}
export PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
export CUDA_VISIBLE_DEVICES="" TORCHINDUCTOR_COMPILE_THREADS=1 MPLBACKEND=Agg MPL_IGNORE_SYSTEM_FONTS=1
scratch=$(mktemp -d "$PWD/repro/.offline.XXXXXXXX")
trap '"$PYTHON" -c "import shutil, sys; shutil.rmtree(sys.argv[1])" "$scratch"' EXIT
export TMPDIR="$scratch" TORCHINDUCTOR_CACHE_DIR="$scratch/inductor" MPLCONFIGDIR="$scratch/mpl"
"$PYTHON" - <<'PY'
import json, platform
from importlib.metadata import version
lock = json.load(open("repro/environment_lock.json"))
print("Offline CPU verification with Python", platform.python_version())
for name, pinned in lock["packages"].items():
    installed = version(name).split("+")[0]
    if installed != pinned:
        print(f"Environment differs from reference: {name} {installed}, recorded {pinned}")
PY
"$PYTHON" -m pytest -p no:cacheprovider -v -o addopts="" tests
"$PYTHON" repro/check_evidence.py
"$PYTHON" repro/scripts/run_public_campaign_eval.py --check
"$PYTHON" manuscript/figures/build_all_figures.py
"$PYTHON" scripts/verify_all.py
