#!/usr/bin/env python3
"""W15-A2: MACE-OFF23 cuEquivariance acceleration & numerical parity check on sm_80+."""
from __future__ import annotations

import argparse
import importlib.metadata as md
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def build_atoms(geom_data: dict, sys_rec: dict):
    from ase import Atoms

    g = geom_data["structures"][sys_rec["name"]]
    nw = int(sys_rec["waters"])
    z = list(g["Z"])
    pos = list(g["solute_A"])
    if nw > 0:
        z.extend([8, 1, 1] * nw)
        pos.extend(g["waters_A"][: 3 * nw])
    a = Atoms(numbers=z, positions=np.asarray(pos, dtype=np.float64), pbc=False)
    a.info["charge"] = 0
    a.info["spin"] = 1
    return a


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--geom", type=Path, required=True)
    ap.add_argument("--model-path", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--iters", type=int, default=10)
    args = ap.parse_args()

    import torch
    from mace.calculators import MACECalculator

    geom = json.loads(args.geom.read_text())
    # Pick small/mid/large representative geometries across W13 ladder
    by_n = sorted(geom["systems"], key=lambda s: s["n_atoms"])
    picks = [by_n[0], by_n[len(by_n) // 3], by_n[2 * len(by_n) // 3], by_n[-1]]
    props = torch.cuda.get_device_properties(0)
    out = {
        "arch": args.arch,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "gpu_name": props.name,
        "compute_cap": [props.major, props.minor],
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "mace_torch": md.version("mace-torch"),
        "cuequivariance": md.version("cuequivariance"),
        "cuequivariance_torch": md.version("cuequivariance-torch"),
        "cuequivariance_ops_torch_cu12": md.version("cuequivariance-ops-torch-cu12"),
        "runs": [],
    }
    KCAL = 23.06054783061903
    for dtype_str in ("float32", "float64"):
        raw = {False: {}, True: {}}
        for use_cueq in (False, True):
            try:
                m_cpu = torch.load(args.model_path, map_location="cpu", weights_only=False)
                calc = MACECalculator(
                    models=m_cpu, device="cuda", default_dtype=dtype_str, enable_cueq=use_cueq, compute_stress=False
                )
                for s in picks:
                    a = build_atoms(geom, s)
                    # warmup
                    calc.calculate(a, properties=["energy", "forces"])
                    torch.cuda.synchronize()
                    t0 = time.perf_counter()
                    for _ in range(args.iters):
                        calc.calculate(a, properties=["energy", "forces"])
                    torch.cuda.synchronize()
                    ms = (time.perf_counter() - t0) * 1000.0 / args.iters
                    e = float(calc.results["energy"])
                    f = np.asarray(calc.results["forces"], dtype=np.float64)
                    raw[use_cueq][s["id"]] = (ms, e, f, s["n_atoms"])
                    print(
                        f"[mace_cueq {dtype_str} cueq={use_cueq}] {s['id']} (N={s['n_atoms']}) "
                        f"{ms:.2f} ms/step E={e:.6f} eV",
                        flush=True,
                    )
                del calc, m_cpu
                torch.cuda.empty_cache()
            except Exception as exc:
                raw[use_cueq]["_error"] = f"{type(exc).__name__}: {str(exc)[:240]}"
                print(f"[mace_cueq {dtype_str} cueq={use_cueq}] ERROR: {raw[use_cueq]['_error']}", flush=True)
        for s in picks:
            sid = s["id"]
            if sid in raw[False] and sid in raw[True]:
                ms0, e0, f0, nat = raw[False][sid]
                ms1, e1, f1, _ = raw[True][sid]
                out["runs"].append({
                    "id": sid,
                    "n_atoms": nat,
                    "dtype": dtype_str,
                    "e3nn_ms": round(ms0, 4),
                    "cueq_ms": round(ms1, 4),
                    "speedup": round(ms0 / ms1, 4) if ms1 > 0 else None,
                    "abs_dE_kcal_mol": float(abs(e1 - e0) * KCAL),
                    "max_dF_kcal_mol_A": float(np.max(np.abs(f1 - f0)) * KCAL),
                })
            else:
                out["runs"].append({
                    "id": sid,
                    "n_atoms": s["n_atoms"],
                    "dtype": dtype_str,
                    "status": "error",
                    "e3nn_err": raw[False].get("_error"),
                    "cueq_err": raw[True].get("_error"),
                })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
