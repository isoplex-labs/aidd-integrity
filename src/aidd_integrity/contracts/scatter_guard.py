"""L1 Compiler/Kernel Guard: PyTorch Inductor single-graph scatter_add_ xmask omission.

Background:
  In PyTorch 2.11.0+cu128 with Triton 3.6.0, compiling a single-graph (B=1)
  all-zero-index ``scatter_add_`` into a 1-slot output tensor causes Inductor
  to constant-fold the destination address and emit ``tl.atomic_add`` with
  ``mask=None`` (dropping ``xmask``). For any non-block-aligned atom count N
  (e.g., N=501 padded to 512), the tail padding lanes silently contribute
  ``(512 - 501) * shift_const`` to the total energy while gradients remain 0.

Guard mechanism:
  When reducing into a single graph slot (num_graphs == 1), allocate a 2-slot
  destination buffer and slice ``out[:1]`` after ``scatter_add_``. Preventing
  single-slot address constant folding forces Inductor to preserve ``xmask``.
"""

from __future__ import annotations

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
    """
    if num_graphs <= 0:
        raise ValueError(f"num_graphs must be positive, got {num_graphs}")

    if isinstance(values, np.ndarray):
        idx = np.asarray(index, dtype=np.int64)
        out = np.zeros(num_graphs, dtype=values.dtype)
        np.add.at(out, idx, values)
        return out

    # PyTorch tensor path (imported lazily so unit tests run without torch installed)
    import torch

    if not isinstance(values, torch.Tensor):
        raise TypeError(f"Unsupported values type: {type(values).__name__}")
    if values.ndim != 1:
        raise ValueError(f"Expected 1D per-node tensor, got shape {tuple(values.shape)}")
    if index.shape != values.shape:
        raise ValueError(f"Shape mismatch: values={tuple(values.shape)} vs index={tuple(index.shape)}")

    if num_graphs == 1 and force_guard:
        buf = torch.zeros((2,), dtype=values.dtype, device=values.device)
        buf.scatter_add_(0, index.to(dtype=torch.long), values)
        return buf[:1]

    out = torch.zeros((num_graphs,), dtype=values.dtype, device=values.device)
    out.scatter_add_(0, index.to(dtype=torch.long), values)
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
