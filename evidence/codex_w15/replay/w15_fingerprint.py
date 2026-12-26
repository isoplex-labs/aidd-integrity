#!/usr/bin/env python3
"""Collect standardized W15 hardware, driver, CUDA, and package fingerprints."""
from __future__ import annotations

import argparse
import importlib.metadata as md
import json
import os
import platform
import subprocess
import sys
from pathlib import Path


def run(cmd: str) -> str:
    try:
        return subprocess.check_output(cmd, shell=True, text=True, stderr=subprocess.STDOUT).strip()
    except Exception as exc:
        return f"ERR: {exc}"


def pkg_ver(name: str) -> str | None:
    try:
        return md.version(name)
    except Exception:
        return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    info: dict = {
        "arch": args.arch,
        "label": args.label or args.arch,
        "hostname": platform.node(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "python_full": sys.version,
        "executable": sys.executable,
        "cpu_count": os.cpu_count(),
        "cpu_model": run("lscpu | grep 'Model name' | head -n1 | cut -d: -f2").strip(),
        "ram_total": run("free -h | awk '/Mem:/ {print $2}'"),
        "nvidia_smi": run(
            "nvidia-smi --query-gpu=name,compute_cap,memory.total,driver_version,power.draw,power.limit,pstate --format=csv,noheader"
        ),
        "nvcc": run("nvcc --version | tail -n 2"),
    }
    nvml_ok = False
    try:
        import pynvml

        pynvml.nvmlInit()
        h = pynvml.nvmlDeviceGetHandleByIndex(0)
        e_mj = pynvml.nvmlDeviceGetTotalEnergyConsumption(h)
        p_mw = pynvml.nvmlDeviceGetPowerUsage(h)
        info["nvml"] = {
            "readable": True,
            "energy_mJ": int(e_mj),
            "power_W": round(p_mw / 1000.0, 2),
            "name": pynvml.nvmlDeviceGetName(h),
        }
        nvml_ok = True
    except Exception as exc:
        info["nvml"] = {"readable": False, "error": str(exc)}
    info["nvml_power_readable"] = nvml_ok

    try:
        import torch

        info["torch"] = torch.__version__
        info["torch_cuda"] = torch.version.cuda
        info["cuda_avail"] = torch.cuda.is_available()
        if torch.cuda.is_available():
            props = torch.cuda.get_device_properties(0)
            info["gpu_name"] = props.name
            info["compute_cap"] = [props.major, props.minor]
            info["vram_bytes"] = int(props.total_memory)
            info["sm_count"] = int(props.multi_processor_count)
            info["bf16_supported"] = bool(torch.cuda.is_bf16_supported())
            info["fp8_native_tc"] = (props.major, props.minor) >= (8, 9)
    except Exception as exc:
        info["torch_error"] = str(exc)

    pkgs = [
        "torch",
        "triton",
        "cuequivariance",
        "cuequivariance-torch",
        "mace-torch",
        "aimnet",
        "openmm",
        "pdbfixer",
        "boltz",
        "gpu4pyscf-cuda12x",
        "gpu4pyscf-cuda13x",
        "pyscf",
        "cupy-cuda12x",
        "cupy-cuda13x",
        "rdkit",
        "numpy",
        "scipy",
        "ase",
        "e3nn",
        "matscipy",
        "pytorch-lightning",
        "pynvml",
    ]
    info["packages"] = {p: pkg_ver(p) for p in pkgs if pkg_ver(p) is not None}

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
