#!/usr/bin/env python3
"""W15-C3: cuEquivariance 0.14.1 triangle-attention L=100->101 determinism boundary (sm_80+).

Replicates MRE-W1_cueq_dbias.py directly on cuequivariance_torch (without requiring OpenFold3).
Also tests OpenFold3's documented cueq_would_fall_back threshold (seq_len <= 100 -> torch).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata as md
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path

os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"


def pad(x, length: int):
    bigger = x.new_zeros((*x.shape[:-2], length, x.shape[-1]))
    bigger[..., :100, :] = x
    return bigger


def torch_tri_attn(q, k, v, biases):
    import torch
    import torch.nn.functional as F

    # q,k,v: (B, S, H, N, D); biases: [mask (B, S, 1, 1, N), bias (B, 1, H, N, N)]
    attn = torch.matmul(q, k.transpose(-1, -2))
    for b in biases:
        attn = attn + b
    probs = F.softmax(attn, dim=-1)
    return torch.matmul(probs, v)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--repeats", type=int, default=30)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    import torch
    import cuequivariance_torch as cuet
    import cuequivariance_ops_torch.triangle_attention as ta_mod

    tri_attn = getattr(cuet, "triangle_attention", None) or getattr(ta_mod, "triangle_attention")
    props = torch.cuda.get_device_properties(0)
    torch.use_deterministic_algorithms(True)
    torch.manual_seed(42)

    shape = (1, 100, 4, 100, 32)
    def draw(dims):
        return torch.randn(dims, dtype=torch.bfloat16, device="cuda")

    fixed = [draw(shape) for _ in range(4)] + [draw((1, 1, 4, 100, 100))]
    scale = 1.0 / math.sqrt(32)

    def measure(length: int, route: str):
        q0, k0, v0, up0, b0 = fixed
        q, k, v = [pad(t, length).detach().requires_grad_() for t in (q0, k0, v0)]
        grad = pad(up0, length)
        bias = q.new_zeros((1, 1, 4, length, length))
        bias[..., :100, :100] = b0
        bias = bias.detach().requires_grad_()
        mask = q.new_zeros((1, 100, 1, 1, length))
        mask[..., 100:] = -1e4

        def once():
            if route == "torch":
                out = torch_tri_attn(q * scale, k, v, [mask, bias])
            else:
                # cueq triangle_attention expects (B, S, H, N, D), bias (B, 1, H, N, N), mask boolean/additive
                # Match OpenFold3 _cueq_triangle_attn signature cleanly
                try:
                    out = tri_attn(q, k, v, bias=bias, mask=(mask == 0), scale=scale)
                except TypeError:
                    # Fallback for cueq 0.14.1 positional/bool-mask API
                    m_bool = torch.ones((1, 100, 1, 1, length), dtype=torch.bool, device="cuda")
                    m_bool[..., 100:] = False
                    out = tri_attn(q, k, v, bias, m_bool, scale)
            dq, db = torch.autograd.grad(out, (q, bias), grad)
            return (out.detach()[..., :100, :], dq.detach()[..., :100, :], db.detach()[..., :100, :100])

        once()
        base = once()
        tally = {name: {"changed_runs": 0, "max_changed_elems": 0, "max_abs": 0.0, "samples": []}
                 for name in ("forward", "dQ", "dBias")}
        for _ in range(args.repeats):
            trial = once()
            for name, a, b in zip(("forward", "dQ", "dBias"), base, trial, strict=True):
                if not torch.isfinite(b).all():
                    raise ValueError(f"Nonfinite {name} at L={length} route={route}")
                cnt = int((a != b).sum().item())
                mx = float((a.float() - b.float()).abs().max().item())
                t = tally[name]
                if cnt > 0:
                    t["changed_runs"] += 1
                t["max_changed_elems"] = max(t["max_changed_elems"], cnt)
                t["max_abs"] = max(t["max_abs"], mx)
                t["samples"].append([cnt, mx])
        return tally, base

    reports = []
    ref = None
    # L=100 torch baseline (matching OpenFold3 dispatch <=100 -> torch), plus L=100..256 direct cueq
    plan = [
        (100, "torch"),
        (100, "cueq"),
        (101, "cueq"),
        (104, "cueq"),
        (128, "cueq"),
        (192, "cueq"),
        (256, "cueq"),
    ]
    for length, route in plan:
        try:
            tally, tensors = measure(length, route)
            if ref is None:
                ref = tensors
            rel = {
                name: float((a.float() - b.float()).abs().max().item())
                for name, a, b in zip(("forward", "dQ", "dBias"), ref, tensors, strict=True)
            }
            rec = {
                "length": length,
                "route": route,
                "status": "ok",
                "changed_summary": {k: {kk: vv for kk, vv in v.items() if kk != "samples"} for k, v in tally.items()},
                "max_abs_relative_to_L100_torch": rel,
            }
            print(
                f"[cueq {props.name}] L={length} route={route} "
                f"fwd_diff={rel['forward']:.5g} "
                f"dBias_changed={tally['dBias']['changed_runs']}/{args.repeats} "
                f"dQ_changed={tally['dQ']['changed_runs']}/{args.repeats} "
                f"dBias_max={tally['dBias']['max_abs']:.5g}",
                flush=True,
            )
        except Exception as exc:
            rec = {"length": length, "route": route, "status": "error", "error": f"{type(exc).__name__}: {str(exc)[:300]}"}
            print(f"[cueq {props.name}] L={length} route={route} ERROR: {rec['error']}", flush=True)
        reports.append(rec)

    import inspect
    ta_sha = hashlib.sha256(Path(inspect.getfile(ta_mod)).read_bytes()).hexdigest()
    out = {
        "arch": args.arch,
        "label": args.label or args.arch,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "gpu_name": props.name,
        "compute_cap": [props.major, props.minor],
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "cuequivariance": md.version("cuequivariance"),
        "cuequivariance_torch": md.version("cuequivariance-torch"),
        "cuequivariance_ops_torch_cu12": md.version("cuequivariance-ops-torch-cu12"),
        "triangle_attention_py_sha256": ta_sha,
        "deterministic_algorithms": True,
        "repeats": args.repeats,
        "results": reports,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
