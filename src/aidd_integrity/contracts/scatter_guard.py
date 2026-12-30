"""L1 Compiler/Kernel Guard: PyTorch Inductor single-graph scatter_add_ xmask omission.

Background:
  In PyTorch 2.11.0+cu128 with Triton 3.6.0, compiling a single-graph (B=1)
  all-zero-index ``scatter_add_`` (and the related ``index_add_`` / ``scatter_reduce_("sum")``
  lowering family) into a 1-slot output tensor causes Inductor to constant-fold the
  destination address and emit ``tl.atomic_add`` with ``mask=None`` (dropping ``xmask``).
  For any non-block-aligned atom count N (e.g., N=501 padded to 512), the tail padding
  lanes silently contribute ``(512 - 501) * shift_const`` to the total energy while
  gradients remain 0. Fixed upstream in PyTorch 2.12+ and verified resolved in
  PyTorch 2.14.1+cu130 / Triton 3.8.0 (pytorch#178871).

Guard mechanism:
  When reducing into a single graph slot (``num_graphs == 1``), allocate a 2-slot
  destination buffer and slice ``out[:1]`` after ``scatter_add_``. Preventing
  single-slot address constant folding forces Inductor to preserve ``xmask``.
  Both NumPy and eager PyTorch paths strictly enforce ``values.ndim == 1``,
  ``index.shape == values.shape``, and ``0 <= index < num_graphs`` so out-of-bounds
  indices (such as ``index == 1`` when ``num_graphs == 1``) are never silently absorbed
  into the dummy slot.
"""

from __future__ import annotations

import numbers
from typing import Any

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


def guarded_single_graph_scatter_sum(
    values: Any,
    index: Any,
    num_graphs: int,
    *,
    force_guard: bool = True,
) -> Any:
    """Reduce per-node 1D values into per-graph sums without triggering Inductor xmask drop.

    Supports both ``torch.Tensor`` (CUDA/CPU) and ``numpy.ndarray`` (for offline unit tests).
    Validates ``values.ndim == 1``, ``index.shape == values.shape``, integer index dtype,
    and ``0 <= index < num_graphs`` in NumPy and eager PyTorch execution.
    """
    if isinstance(num_graphs, bool) or not isinstance(num_graphs, numbers.Integral) or int(num_graphs) <= 0:
        raise ValueError(f"num_graphs must be a positive integer, got {num_graphs!r}")
    n_graphs = int(num_graphs)

    if isinstance(values, np.ndarray):
        if values.ndim != 1:
            raise ValueError(f"Expected 1D per-node array, got shape {tuple(values.shape)}")
        idx = np.asarray(index)
        if idx.ndim != 1 or idx.shape != values.shape:
            raise ValueError(f"Shape mismatch: values={tuple(values.shape)} vs index={tuple(idx.shape)}")
        if idx.dtype.kind not in "iu":
            raise ValueError(f"Expected integer index array, got dtype {idx.dtype}")
        if idx.size > 0 and (int(idx.min()) < 0 or int(idx.max()) >= n_graphs):
            raise IndexError(
                f"Scatter index out of bounds [{int(idx.min())}, {int(idx.max())}] for num_graphs={n_graphs}"
            )
        out = np.zeros(n_graphs, dtype=values.dtype)
        np.add.at(out, idx.astype(np.int64, copy=False), values)
        return out

    # PyTorch tensor path (imported lazily so unit tests run without torch installed)
    import torch

    if not isinstance(values, torch.Tensor):
        raise TypeError(f"Unsupported values type: {type(values).__name__}")
    if not isinstance(index, torch.Tensor):
        raise TypeError(f"Unsupported index type: {type(index).__name__}")
    if values.ndim != 1:
        raise ValueError(f"Expected 1D per-node tensor, got shape {tuple(values.shape)}")
    if index.shape != values.shape:
        raise ValueError(f"Shape mismatch: values={tuple(values.shape)} vs index={tuple(index.shape)}")
    if index.dtype == torch.bool or index.is_floating_point() or index.is_complex():
        raise ValueError(f"Expected integer index tensor, got dtype {index.dtype}")

    idx_long = index.to(dtype=torch.long)
    is_compiling = bool(getattr(getattr(torch, "compiler", None), "is_compiling", lambda: False)())
    if not is_compiling and idx_long.numel() > 0:
        min_idx = int(idx_long.min().item())
        max_idx = int(idx_long.max().item())
        if min_idx < 0 or max_idx >= n_graphs:
            raise IndexError(
                f"Scatter index out of bounds [{min_idx}, {max_idx}] for num_graphs={n_graphs}"
            )

    if n_graphs == 1 and force_guard:
        buf = torch.zeros((2,), dtype=values.dtype, device=values.device)
        buf.scatter_add_(0, idx_long, values)
        return buf[:1]

    out = torch.zeros((n_graphs,), dtype=values.dtype, device=values.device)
    out.scatter_add_(0, idx_long, values)
    return out


def verify_scatter_sum_equivalence(
    observed_sum: float,
    reference_sum: float,
    n_atoms: int,
    *,
    tol_mev_per_atom: float = 0.01,
    energy_unit_ev: bool = True,
) -> ContractViolation | None:
    """Check whether observed graph reduction deviates from eager reference beyond tolerance."""
    if n_atoms <= 0:
        raise ValueError(f"n_atoms must be positive, got {n_atoms}")
    if not np.isfinite([observed_sum, reference_sum, tol_mev_per_atom]).all() or tol_mev_per_atom < 0:
        raise ValueError("Expected finite scatter sums and a nonnegative tolerance")
    scale = 1000.0 if energy_unit_ev else 1.0
    delta_per_atom = abs(observed_sum - reference_sum) * scale / n_atoms
    if delta_per_atom > tol_mev_per_atom:
        return ContractViolation(
            contract="L1_SCATTER_SUM_GUARD",
            layer=IntegrityLayer.L1_COMPILER_KERNEL,
            severity=Severity.CRITICAL,
            code="INDUCTOR_XMASK_DROP_OR_REDUCTION_DRIFT",
            message=(
                f"Graph scatter-sum energy drift {delta_per_atom:.6f} meV/atom "
                f"exceeds threshold {tol_mev_per_atom:.6f} meV/atom at N={n_atoms}"
            ),
            details={
                "n_atoms": n_atoms,
                "observed_sum": observed_sum,
                "reference_sum": reference_sum,
                "delta_mev_per_atom": delta_per_atom,
                "tolerance_mev_per_atom": tol_mev_per_atom,
            },
        )
    return None
