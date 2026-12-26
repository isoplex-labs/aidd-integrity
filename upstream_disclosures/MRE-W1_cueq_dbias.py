#!/usr/bin/env python3
"""Embargoed. OpenFold3 and cuEquivariance 0.14.1 padding control.

Run in the pinned OpenFold3 environment with one caller-selected CUDA device.
The 100 real rows and columns, bias, and backward seed tensor remain fixed.
Extra keys are masked. The output gradient for padded queries is zero.
"""
import json
import math
import os

os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"

import torch
from openfold3.core.model.primitives import attention as of3


def pad(x, length):
    bigger = x.new_zeros((*x.shape[:-2], length, x.shape[-1]))
    bigger[..., :100, :] = x
    return bigger


def measure(length, problem, repeats=30):
    q, k, v, upstream, original_bias = problem
    q, k, v = [pad(t, length).requires_grad_() for t in (q, k, v)]
    grad = pad(upstream, length)
    bias = q.new_zeros((1, 1, 4, length, length))
    bias[..., :100, :100] = original_bias
    bias.requires_grad_()
    mask = q.new_zeros((1, 100, 1, 1, length))
    mask[..., 100:] = -1e4
    scale = 1 / math.sqrt(32)
    use_torch = of3.cueq_would_fall_back(length, 32, q.dtype)

    def once():
        if use_torch:
            out = of3._attention(q * scale, k, v, [mask, bias])
        else:
            # Undo the helper's final S,H transpose for the shared upstream gradient.
            out = of3._cueq_triangle_attn(q, k, v, [mask, bias], scale=scale).transpose(-2, -3)
        dq, db = torch.autograd.grad(out, (q, bias), grad)
        return (out.detach()[..., :100, :], dq[..., :100, :], db[..., :100, :100])

    once()
    baseline = once()
    tally = {name: [] for name in ("forward", "dQ", "dBias")}
    for _ in range(repeats):
        trial = once()
        for name, a, b in zip(tally, baseline, trial, strict=True):
            if not torch.isfinite(b).all():
                raise ValueError(f"Nonfinite result at {length}")
            tally[name].append([int((a != b).sum()), float((a - b).abs().max())])
    return {"length": length, "route": "torch" if use_torch else "cueq",
            "changed_count_and_max_abs": tally}, baseline


def main():
    torch.use_deterministic_algorithms(True)
    torch.manual_seed(42)
    shape = (1, 100, 4, 100, 32)
    def draw(dims):
        return torch.randn(dims, dtype=torch.bfloat16, device="cuda")
    fixed = [draw(shape) for _ in range(4)] + [draw((1, 1, 4, 100, 100))]
    reports = []
    reference = None
    for length in (100, 101, 104, 128, 192, 256):
        result, tensors = measure(length, fixed)
        if reference is None:
            reference = tensors
        result["max_abs_relative_to_unpadded"] = {
            name: float((a.float() - b.float()).abs().max())
            for name, a, b in zip(("forward", "dQ", "dBias"), reference, tensors, strict=True)
        }
        reports.append(result)
    print(json.dumps(reports, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
