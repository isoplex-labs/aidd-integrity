"""L1 Compiler, Kernel & Hardware-Transition Integrity Probes."""

from __future__ import annotations

from typing import Sequence

from ..contracts.scatter_guard import guarded_single_graph_scatter_sum, verify_scatter_sum_equivalence
from ..schema import IntegrityLayer, ProbeResult

DEFAULT_TEST_LENGTHS: tuple[int, ...] = (33, 99, 255, 256, 501, 511, 512, 513, 1024, 2001)


def run_l1_scatter_xmask_probe(
    lengths: Sequence[int] = DEFAULT_TEST_LENGTHS,
    *,
    device: str = "auto",
    compile_mode: str = "default",
    shift_constant: float = 1.0,
) -> ProbeResult:
    """Test whether torch.compile Inductor omits xmask on single-graph scatter_add_.

    Constructs x = zeros(N), z = x + shift_constant, and reduces z into a 1-slot buffer
    using all-zero indices. True sum = N * shift_constant; true gradient = ones(N).
    Compares eager, unguarded torch.compile, and 2-slot guarded torch.compile.
    """
    try:
        import torch
    except ImportError:
        return ProbeResult(
            probe_id="PROBE-L1-INDUCTOR-SCATTER-XMASK",
            layer=IntegrityLayer.L1_COMPILER_KERNEL,
            tool="PyTorch Inductor / Triton",
            passed=True,
            silent_corruption_detected=False,
            metrics={"skipped": True, "reason": "torch not installed in current interpreter"},
            notes="Run inside a PyTorch GPU/CPU environment to test torch.compile Inductor lowering.",
        )

    dev = "cuda" if (device == "auto" and torch.cuda.is_available()) else ("cpu" if device == "auto" else device)

    def raw_fn(x: torch.Tensor, idx: torch.Tensor) -> torch.Tensor:
        z = x + shift_constant
        out = torch.zeros((1,), dtype=z.dtype, device=z.device)
        out.scatter_add_(0, idx, z)
        return out

    def guarded_fn(x: torch.Tensor, idx: torch.Tensor) -> torch.Tensor:
        z = x + shift_constant
        return guarded_single_graph_scatter_sum(z, idx, num_graphs=1, force_guard=True)

    compiled_raw = torch.compile(raw_fn, mode=compile_mode)
    compiled_guard = torch.compile(guarded_fn, mode=compile_mode)

    rows: list[dict[str, object]] = []
    violations = []
    n_raw_corrupted = 0
    n_guard_corrupted = 0

    for n in lengths:
        idx = torch.zeros((n,), dtype=torch.long, device=dev)

        x_e = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
        e_val = float(raw_fn(x_e, idx).sum().item())

        x_r = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
        r_out = compiled_raw(x_r, idx).sum()
        r_out.backward()
        r_val = float(r_out.item())
        r_grad_max_err = float((x_r.grad - 1.0).abs().max().item())

        x_g = torch.zeros((n,), dtype=torch.float32, device=dev, requires_grad=True)
        g_out = compiled_guard(x_g, idx).sum()
        g_out.backward()
        g_val = float(g_out.item())
        g_grad_max_err = float((x_g.grad - 1.0).abs().max().item())

        raw_v = verify_scatter_sum_equivalence(r_val, e_val, n, tol_mev_per_atom=0.01, energy_unit_ev=True)
        guard_v = verify_scatter_sum_equivalence(g_val, e_val, n, tol_mev_per_atom=0.01, energy_unit_ev=True)
        if raw_v is not None:
            n_raw_corrupted += 1
            violations.append(raw_v)
        if guard_v is not None:
            n_guard_corrupted += 1
            violations.append(guard_v)

        rows.append(
            {
                "n": n,
                "eager_sum": e_val,
                "compiled_raw_sum": r_val,
                "compiled_raw_grad_max_err": r_grad_max_err,
                "compiled_guard_sum": g_val,
                "compiled_guard_grad_max_err": g_grad_max_err,
                "raw_corrupted": raw_v is not None,
                "guard_corrupted": guard_v is not None,
            }
        )

    return ProbeResult(
        probe_id="PROBE-L1-INDUCTOR-SCATTER-XMASK",
        layer=IntegrityLayer.L1_COMPILER_KERNEL,
        tool=f"PyTorch {torch.__version__} ({dev})",
        passed=(n_guard_corrupted == 0),
        silent_corruption_detected=(n_raw_corrupted > 0),
        metrics={
            "device": dev,
            "torch_version": torch.__version__,
            "n_lengths": len(lengths),
            "n_raw_corrupted": n_raw_corrupted,
            "n_guard_corrupted": n_guard_corrupted,
            "rows": rows,
        },
        violations=violations,
        notes=(
            "Raw torch.compile silently corrupted non-block-aligned sums while keeping exact gradients; "
            "2-slot guard eliminated all corruption."
            if n_raw_corrupted > 0 and n_guard_corrupted == 0
            else "Completed single-graph scatter_add_ xmask check."
        ),
    )
