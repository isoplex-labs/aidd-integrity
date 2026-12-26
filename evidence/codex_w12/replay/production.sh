#!/usr/bin/env bash
# Optional independent run on a user-allocated device. Does not modify the original evidence.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
if [[ $# != 2 ]]; then
  echo "Usage: bash production.sh {init|screen|fold|solvent|md|collect} WORK" >&2
  exit 2
fi
if [[ $1 == init ]]; then
  python3 -B "$here/bootstrap.py" "$here/.." "$2"
  exit
fi
cd "$2"
test -f out/w12_cohort_120.csv
test -d src
for v in CHEM DOCK MDA BOL OMOL MD GMX UD GNINA OBABEL BOLTZ_CACHE MACE_MODEL GN_LIBS AMBERHOME; do
  printenv "$v" >/dev/null || { echo "Missing $v" >&2; exit 2; }
done
if [[ $1 != collect ]]; then
  [[ $CUDA_VISIBLE_DEVICES =~ ^[0-9]+$ ]] || { echo "Allocate exactly one exclusive device" >&2; exit 2; }
fi
export W="$PWD" HOME="$PWD/home" TMPDIR="$PWD/tmp"
export PATH="$(dirname "$MD"):$(dirname "$GMX"):$PATH"
export XDG_CACHE_HOME="$PWD/cache" CUDA_CACHE_PATH="$PWD/cache/cuda" TORCH_HOME="$PWD/cache/torch"
export TRITON_CACHE_DIR="$PWD/cache/triton" TORCHINDUCTOR_CACHE_DIR="$PWD/cache/inductor"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONHASHSEED=12012 GMX_MAXBACKUP=-1
export WANDB_MODE=disabled WANDB_DISABLED=true AWS_EC2_METADATA_DISABLED=true CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_MPS_PIPE_DIRECTORY="$PWD/tmp/pipe" CUDA_MPS_LOG_DIRECTORY="$PWD/logs/mps"
mkdir -p "$HOME" "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY" "$XDG_CACHE_HOME"
measure() {
  local log="logs/${1/#repeat_/control_}.log"
  "$OMOL" src/meter.py "$@" > "$log" 2>&1 || { tail -30 "$log"; exit 1; }
  tail -1 "$log"
}
case "$1" in
  screen)
    "$CHEM" src/versions.py
    for tag in A1 B1 C1 B2 C2 A2 C3 A3 B3; do
      stack=$(echo "$tag" | cut -c1)
      rep=$(echo "$tag" | cut -c2)
      mode=serial
      if [[ $stack == C ]]; then mode=mps; fi
      measure "s1_$tag" "$mode" "$DOCK" -u src/s1.py "$stack" "$rep"
    done
    for s in A B C; do measure "s2_$s" serial "$MDA" -u src/s2.py "$s" "$s" "$s"; done
    measure s2_matched serial "$MDA" -u src/s2.py B A matched
    "$MDA" src/check_screen.py
    "$MDA" src/check_receptor.py
    "$MDA" src/ablate_ifp.py
    ;;
  fold)
    for j in B C A A_common; do
      s=$(echo "$j" | cut -c1)
      measure "s3_$j" serial "$CHEM" -u src/s3.py "$s" "$j"
    done
    "$CHEM" src/site_audit.py
    "$CHEM" src/retry_dock.py
    for s in B C A; do measure "repeat_$s" serial "$CHEM" -u src/repeat.py "$s"; done
    ;;
  solvent)
    for j in B C A B_on_A B_on_C A_on_B C_on_B C_on_A A_on_C; do
      s=$(echo "$j" | cut -c1)
      src=$(echo "$j" | tail -c 2)
      measure "s4_$j" serial "$OMOL" -u src/s4.py "$s" "$src" "$j"
    done
    ;;
  md)
    for j in C A B A_on_B C_on_B; do
      s=$(echo "$j" | cut -c1)
      src=$(echo "$j" | tail -c 2)
      mode=mps
      if [[ $s == B ]]; then mode=serial; fi
      measure "s5_$j" "$mode" "$CHEM" -u src/s5.py "$s" "$src" "$j"
    done
    ;;
  collect)
    export CUDA_VISIBLE_DEVICES='' GMX_DISABLE_GPU_DETECTION=1
    "$CHEM" src/diagnostics.py
    "$MD" src/trajectory_audit.py
    "$CHEM" src/package.py screen observations folds shells pockets systems
    "$MDA" src/recheck.py release --save
    "$MDA" src/stereo.py release --save
    ;;
  *) echo "Unknown phase $1" >&2; exit 2 ;;
esac
