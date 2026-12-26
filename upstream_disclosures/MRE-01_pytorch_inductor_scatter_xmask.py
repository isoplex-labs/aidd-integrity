#!/usr/bin/env python3
"""EMBARGOED UNTIL PREPRINT — Minimal Reproducible Example (MRE-01).

Target: pytorch/pytorch (2.11.0+cu128) + triton (3.6.0)
Impacts: ACEsuit/mace (0.3.17 & HEAD 79e484a), facebookresearch/fairchem (HEAD 881a9a2)

Demonstrates that constant-folding a 1-slot destination tensor in PyTorch Inductor:
  - On CUDA (Triton backend): silently omits `xmask` in `tl.atomic_add`, corrupting
    single-graph sums for every non-block-aligned length N while leaving gradients exact.
  - On CPU (C++ backend): triggers `AssertionError` at `codegen/cpp.py:2980` on `index_add_`.
  - Fix (2-slot destination buffer + slice `[:1]`): restores exact sums on CUDA & CPU.
"""

from __future__ import annotations

import torch


def raw_scatter_add(x: torch.Tensor, idx: torch.Tensor) -> torch.Tensor:
    z = x + 1.0
    out = torch.zeros((1,), dtype=z.dtype, device=z.device)
    out.scatter_add_(0, idx, z)
    return out


def guarded_scatter_add(x: torch.Tensor, idx: torch.Tensor) -> torch.Tensor:
    z = x + 1.0
    out = torch.zeros((2,), dtype=z.dtype, device=z.device)
    out.scatter_add_(0, idx, z)
    return out[:1]


def raw_index_add(x: torch.Tensor, idx: torch.Tensor) -> torch.Tensor:
    z = x + 1.0
    out = torch.zeros((1,), dtype=z.dtype, device=z.device)
    out.index_add_(0, idx, z)
    return out


def main() -> None:
    print(f"PyTorch {torch.__version__}, CUDA available={torch.cuda.is_available()}")
    devices = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])
    for dev in devices:
        c_raw = torch.compile(raw_scatter_add)
        c_grd = torch.compile(guarded_scatter_add)
        print(f"\n--- Device: {dev} ---")
        for n in (33, 99, 501, 511, 512, 513):
            idx = torch.zeros((n,), dtype=torch.long, device=dev)
            x1 = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
            e = float(raw_scatter_add(x1, idx).item())
            x2 = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
            r_t = c_raw(x2, idx).sum()
            r_t.backward()
            r_gerr = float((x2.grad - 1.0).abs().max().item())
            x3 = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
            g_t = c_grd(x3, idx).sum()
            g_t.backward()
            print(f"  N={n:4d} | eager={e:6.1f} | compiled_raw={float(r_t.item()):6.1f} (grad_err={r_gerr:.1e}) | guarded={float(g_t.item()):6.1f}")

        c_idx = torch.compile(raw_index_add)
        try:
            out = c_idx(torch.zeros((501,), device=dev), torch.zeros((501,), dtype=torch.long, device=dev))
            print(f"  index_add_ N=501 ({dev}): {float(out.item()):.1f}")
        except Exception as exc:
            print(f"  index_add_ N=501 ({dev}): CRASHED with {type(exc).__name__}: {str(exc).splitlines()[0]}")


if __name__ == "__main__":
    main()
