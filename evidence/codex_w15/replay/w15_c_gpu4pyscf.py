#!/usr/bin/env python3
"""W15-C2: Cross-architecture GPU4PySCF stream safety + FP64 DF speedup vs CPU."""
from __future__ import annotations

import argparse
import importlib.metadata as md
import json
import math
import os
import subprocess
import sys
import time
from contextlib import nullcontext
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

METHODS = {"B3LYP": "6-31g*", "wb97x-d": "def2-svp"}
AUX = "def2-universal-jkfit"
H2KCAL = 627.5094740631


def run_one_scf(f: dict, xc: str, grid: int, fit: bool, mode: str, grad: bool, *, catch_exc: bool = False):
    from pyscf import dft, gto

    gpu = mode != "cpu"
    if gpu:
        import cupy as cp
        from gpu4pyscf.dft import rks

        cp.cuda.runtime.deviceSynchronize()
        stream = (
            cp.cuda.Stream.null
            if mode in ("default", "gradient", "gradient_first", "gradient_first_blocked")
            else cp.cuda.Stream(non_blocking=True)
        )
    else:
        stream = nullcontext()

    mol = gto.M(
        atom=list(zip(f["Z"], f["xyz_A"])),
        basis=METHODS[xc],
        unit="Angstrom",
        charge=f["charge"],
        spin=0,
        max_memory=6000,
        verbose=0,
    )
    row = dict(
        geometry=f["sha256"],
        xc=xc,
        basis=METHODS[xc],
        grid=grid,
        df=fit,
        stream=mode,
        nao=int(mol.nao),
        converged=False,
        exception=None,
        exception_stage=None,
    )
    with stream:
        mf = rks.RKS(mol) if gpu else dft.RKS(mol)
        mf.xc = "HYB_GGA_XC_WB97X_D" if xc == "wb97x-d" else xc
        if fit:
            mf = mf.density_fit(auxbasis=AUX)
        mf.grids.level = grid
        mf.conv_tol = 1e-10 if grid == 4 else 1e-9
        mf.chkfile = None
        if gpu and mode in ("default", "sync", "gradient", "gradient_first", "gradient_first_blocked", "blocking_launch"):
            cp.cuda.runtime.deviceSynchronize()
        t0 = time.perf_counter_ns()
        try:
            e = mf.kernel()
            if gpu and mode in ("default", "sync", "gradient", "gradient_first", "gradient_first_blocked", "blocking_launch"):
                stream.synchronize()
                cp.cuda.runtime.deviceSynchronize()
        except Exception as exc:
            if not catch_exc:
                raise
            row["SCF_s"] = (time.perf_counter_ns() - t0) * 1e-9
            row["converged"] = bool(getattr(mf, "converged", False))
            row["exception"] = f"{type(exc).__name__}: {str(exc)[:240]}"
            row["exception_stage"] = "scf"
            return row
        scf_s = (time.perf_counter_ns() - t0) * 1e-9
        row["converged"] = bool(mf.converged)
        row["cycles"] = int(mf.cycles)
        row["SCF_s"] = scf_s
        if isinstance(e, (float, np.floating)) and math.isfinite(float(e)):
            row["SCF_Eh"] = float(e)
        row["MO_dtype"] = str(mf.mo_coeff.dtype)
        if grad and mf.converged:
            t1 = time.perf_counter_ns()
            try:
                if mode in ("gradient_first", "gradient_first_blocked"):
                    ds = cp.cuda.Stream(non_blocking=True)
                    with ds:
                        g = mf.nuc_grad_method().kernel()
                        ds.synchronize()
                else:
                    g = mf.nuc_grad_method().kernel()
                if gpu:
                    stream.synchronize()
                    cp.cuda.runtime.deviceSynchronize()
            except Exception as exc:
                if not catch_exc:
                    raise
                # Preserve SCF convergence state (converged=True, cycles, SCF_s, SCF_Eh) when gradient throws!
                row["grad_s"] = (time.perf_counter_ns() - t1) * 1e-9
                row["exception"] = f"{type(exc).__name__}: {str(exc)[:240]}"
                row["exception_stage"] = "gradient"
                return row
            row["grad_s"] = (time.perf_counter_ns() - t1) * 1e-9
            g = np.asarray(cp.asnumpy(g) if gpu else g)
            row["grad_finite"] = bool(np.isfinite(g).all())
            if row["grad_finite"]:
                row["gradient_Eh_bohr"] = g.tolist()
            if mode == "gradient":
                replays = []
                for lbl in ("nonblocking", "default_after"):
                    s = cp.cuda.Stream(non_blocking=True) if lbl == "nonblocking" else cp.cuda.Stream.null
                    obs = dict(stream=lbl, exception=None)
                    try:
                        cp.cuda.runtime.deviceSynchronize()
                        with s:
                            val = mf.nuc_grad_method().kernel()
                            s.synchronize()
                        cp.cuda.runtime.deviceSynchronize()
                        val = cp.asnumpy(val)
                        obs["finite"] = bool(np.isfinite(val).all())
                        if obs["finite"]:
                            obs["max_delta_vs_default_Eh_bohr"] = float(np.abs(val - g).max())
                    except Exception as exc:
                        obs["exception"] = f"{type(exc).__name__}: {str(exc)[:180]}"
                    replays.append(obs)
                row["gradient_replay"] = replays
    return row


def run_worker(args) -> None:
    fx = json.loads(args.fixtures.read_text())
    pair = next(p for p in fx["pairs"] if p["name"] == args.name)
    f = pair[args.side]
    try:
        row = run_one_scf(f, args.xc, args.grid, args.df, args.stream_mode, grad=True, catch_exc=True)
        row["name"] = args.name
        row["side"] = args.side
        row["exit_code"] = 0
    except Exception as exc:
        row = dict(
            name=args.name,
            side=args.side,
            xc=args.xc,
            stream=args.stream_mode,
            converged=None,
            exception=f"{type(exc).__name__}: {str(exc)[:240]}",
            exception_stage="setup",
        )
    Path(args.worker_out).write_text(json.dumps(row, indent=2) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--fixtures", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--stream-pairs", default="Fluorouracil,Aspirin")
    ap.add_argument("--bench-pairs", default="Fluorouracil,Aspirin,Cyclophosphamide,Valproate,Propylthiouracil,Metronidazole,Guaifenesin,Gabapentin,Ibuprofen,Brompheniramine")
    ap.add_argument("--cpu-pairs", default="", help="Optional subset for local CPU PySCF timing (default: all bench-pairs)")
    ap.add_argument("--cpu-threads", type=int, default=0)
    # internal isolated worker mode
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--name", default="")
    ap.add_argument("--side", default="A")
    ap.add_argument("--xc", default="B3LYP")
    ap.add_argument("--grid", type=int, default=4)
    ap.add_argument("--df", action="store_true")
    ap.add_argument("--stream-mode", default="default")
    ap.add_argument("--worker-out", default="")
    args = ap.parse_args()

    if args.worker:
        run_worker(args)
        return

    import cupy as cp
    import gpu4pyscf
    import pyscf

    dev_props = cp.cuda.runtime.getDeviceProperties(0)
    gpu_name = dev_props["name"].decode() if isinstance(dev_props["name"], bytes) else str(dev_props["name"])
    fx = json.loads(args.fixtures.read_text())
    pair_map = {p["name"]: p for p in fx["pairs"]}
    cpu_thr = args.cpu_threads or max(1, os.cpu_count() or 1)
    os.environ["OMP_NUM_THREADS"] = str(cpu_thr)
    os.environ["MKL_NUM_THREADS"] = str(cpu_thr)
    out = dict(
        arch=args.arch,
        label=args.label or args.arch,
        created_utc=datetime.now(timezone.utc).isoformat(),
        gpu_name=gpu_name,
        compute_cap=[dev_props["major"], dev_props["minor"]],
        gpu4pyscf=md.version("gpu4pyscf-cuda12x") if _has("gpu4pyscf-cuda12x") else getattr(gpu4pyscf, "__version__", "?"),
        pyscf=pyscf.__version__,
        cupy=cp.__version__,
        cpu_threads=cpu_thr,
        stream_tests=[],
        benchmark_pairs=[],
    )

    # 1. Warmup GPU4PySCF on Fluorouracil A
    _ = run_one_scf(pair_map["Fluorouracil"]["A"], "B3LYP", 1, True, "default", grad=False)

    # 2. Matched DF4 benchmark across B3LYP/6-31G* pairs (GPU default vs optional CPU local subset)
    bench_names = [x for x in args.bench_pairs.split(",") if x]
    cpu_names = set(x for x in args.cpu_pairs.split(",") if x) if args.cpu_pairs else set(bench_names)
    for name in bench_names:
        p = pair_map[name]
        rec = dict(name=name, parent_CID=p["parent_CID"], kind=p["kind"], xc="B3LYP", basis="6-31g*", grid=4, df=True)
        gA = run_one_scf(p["A"], "B3LYP", 4, True, "default", grad=False)
        gB = run_one_scf(p["B"], "B3LYP", 4, True, "default", grad=False)
        gpu_pair_s = gA["SCF_s"] + gB["SCF_s"]
        rec.update(
            nao=gA["nao"],
            gpu_A_Eh=gA.get("SCF_Eh"), gpu_B_Eh=gB.get("SCF_Eh"),
            gpu_conv=gA["converged"] and gB["converged"],
            gpu_pair_s=gpu_pair_s,
            cpu_A_Eh=None, cpu_B_Eh=None, cpu_conv=None, cpu_pair_s=None, speedup_vs_local_cpu=None,
        )
        if name in cpu_names:
            cA = run_one_scf(p["A"], "B3LYP", 4, True, "cpu", grad=False)
            cB = run_one_scf(p["B"], "B3LYP", 4, True, "cpu", grad=False)
            cpu_pair_s = cA["SCF_s"] + cB["SCF_s"]
            rec.update(
                cpu_A_Eh=cA.get("SCF_Eh"), cpu_B_Eh=cB.get("SCF_Eh"),
                cpu_conv=cA["converged"] and cB["converged"],
                cpu_pair_s=cpu_pair_s,
                speedup_vs_local_cpu=cpu_pair_s / gpu_pair_s if gpu_pair_s > 0 else None,
            )
            if rec["gpu_conv"] and rec["cpu_conv"]:
                ggap = (gB["SCF_Eh"] - gA["SCF_Eh"]) * H2KCAL
                cgap = (cB["SCF_Eh"] - cA["SCF_Eh"]) * H2KCAL
                rec.update(gpu_gap_kcal_mol=ggap, cpu_gap_kcal_mol=cgap, abs_gap_err_kcal_mol=abs(ggap - cgap))
        out["benchmark_pairs"].append(rec)
        cpu_str = f"{rec['cpu_pair_s']:.2f}s" if rec["cpu_pair_s"] is not None else "skip"
        spd_str = f"{rec['speedup_vs_local_cpu']:.2f}x" if rec["speedup_vs_local_cpu"] is not None else "-"
        print(
            f"[qm DF4] {name:18s} nao={rec['nao']:3d} gpu={gpu_pair_s:.2f}s "
            f"cpu({cpu_thr}t)={cpu_str} spd={spd_str} "
            f"|dGap|={rec.get('abs_gap_err_kcal_mol', -1):.2e}",
            flush=True,
        )

    # 3. Isolated-process non-blocking CuPy stream safety tests
    import tempfile

    stream_modes = ("default", "nonblocking", "sync", "blocking_launch", "gradient", "gradient_first")
    with tempfile.TemporaryDirectory(prefix="w15_qm_") as td:
        tdp = Path(td)
        for name in [x for x in args.stream_pairs.split(",") if x]:
            for side in ("A", "B"):
                cpu_ref = run_one_scf(pair_map[name][side], "B3LYP", 4, True, "cpu", grad=True)
                cg = np.asarray(cpu_ref["gradient_Eh_bohr"], dtype=np.float64)
                for sm in stream_modes:
                    wout = tdp / f"{name}_{side}_{sm}.json"
                    env = dict(os.environ)
                    if sm == "blocking_launch":
                        env["CUDA_LAUNCH_BLOCKING"] = "1"
                    cmd = [
                        sys.executable, __file__, "--worker",
                        "--arch", args.arch, "--fixtures", str(args.fixtures),
                        "--name", name, "--side", side, "--xc", "B3LYP", "--grid", "4", "--df",
                        "--stream-mode", sm, "--worker-out", str(wout),
                    ]
                    pr = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
                    item = dict(name=name, side=side, xc="B3LYP", stream=sm, exit_code=pr.returncode)
                    if wout.exists():
                        row = json.loads(wout.read_text())
                        item.update({k: v for k, v in row.items() if k != "gradient_Eh_bohr"})
                        if row.get("gradient_Eh_bohr") is not None:
                            gg = np.asarray(row["gradient_Eh_bohr"], dtype=np.float64)
                            item["max_grad_err_vs_cpu_Eh_bohr"] = float(np.abs(gg - cg).max())
                    else:
                        item["stderr_tail"] = (pr.stderr or "")[-300:]
                    out["stream_tests"].append(item)
                    print(
                        f"[qm stream] {name}/{side} {sm:16s} rc={pr.returncode} "
                        f"conv={item.get('converged')} exc={item.get('exception')} "
                        f"gerr={item.get('max_grad_err_vs_cpu_Eh_bohr')}",
                        flush=True,
                    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")


def _has(pkg: str) -> bool:
    try:
        md.version(pkg)
        return True
    except Exception:
        return False


if __name__ == "__main__":
    main()
