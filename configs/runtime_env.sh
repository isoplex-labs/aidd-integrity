#!/usr/bin/env bash
# Self-contained remote runtime environment for aidd-integrity.
# All environments, caches, datasets, and outputs reside under $AIDD_ROOT on NVMe (/mnt/datadisk1),
# never writing heavy artifacts to the root filesystem (/).

export AIDD_ROOT="${AIDD_ROOT:-/mnt/datadisk1/ai4bio/aidd-integrity}"
export AIDD_ENVS="$AIDD_ROOT/envs"
export AIDD_REPOS="$AIDD_ROOT/repos"
export AIDD_DATA="$AIDD_ROOT/datasets"
export AIDD_CACHE="$AIDD_ROOT/caches"
export AIDD_RUNS="$AIDD_ROOT/runs"
export AIDD_BIN="$AIDD_ROOT/bin"
export AIDD_REF_ENVS="${AIDD_REF_ENVS:-/mnt/datadisk0/ai4bio/envs}"

export HOME="$AIDD_CACHE/home"
export TMPDIR="$AIDD_ROOT/tmp"
export XDG_CACHE_HOME="$AIDD_CACHE/xdg"
export XDG_CONFIG_HOME="$AIDD_CACHE/config"
export XDG_DATA_HOME="$AIDD_CACHE/share"
export UV_CACHE_DIR="$AIDD_CACHE/uv"
export UV_PYTHON_INSTALL_DIR="$AIDD_CACHE/python"
export PIP_CACHE_DIR="$AIDD_CACHE/pip"
export MAMBA_ROOT_PREFIX="$AIDD_CACHE/mamba"
export CONDA_PKGS_DIRS="$AIDD_CACHE/conda"
export CUDA_CACHE_MAXSIZE=4294967296
export CUDA_CACHE_PATH="$AIDD_CACHE/cuda"
export TORCH_HOME="$AIDD_CACHE/torch"
export HF_HOME="$AIDD_CACHE/hf"
export MPLCONFIGDIR="$AIDD_CACHE/mpl"
export NUMBA_CACHE_DIR="$AIDD_CACHE/numba"
export TRITON_CACHE_DIR="$AIDD_CACHE/triton"
export TORCHINDUCTOR_CACHE_DIR="$AIDD_CACHE/inductor"
export JAX_COMPILATION_CACHE_DIR="$AIDD_CACHE/xla"

export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_HOME="${CUDA_HOME:-/usr/local/cuda}"
export PATH="$AIDD_BIN:$CUDA_HOME/bin:$PATH"
export PYTHONHASHSEED=0
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export UV_LINK_MODE=copy
export UV_HTTP_TIMEOUT=300
export UV_CONCURRENT_DOWNLOADS=4

mkdir -p "$HOME" "$TMPDIR" "$AIDD_ENVS" "$AIDD_REPOS" "$AIDD_DATA" \
         "$AIDD_CACHE"/{xdg,config,share,uv,python,pip,mamba,conda,cuda,torch,hf,mpl,numba,triton,inductor,xla} \
         "$AIDD_RUNS" "$AIDD_BIN" "$AIDD_ROOT/logs"
