#!/usr/bin/env python3
"""Embargoed. Sofosbuvir control for Boltz-2 2.2.1 guarded replay.

Use the processed/ folder from the fast arm of the companion CLI fallback MRE.
    python MRE-W1_boltz2_guard_cache.py --processed cli12_run/cold_fast/boltz_results_cli12/processed

Run with a single caller-selected CUDA device and BOLTZ_CACHE set. Use only
trusted, locally generated inputs and checkpoints. The output contains hashes
and elapsed seconds. The model installation and input files are never modified.
"""
import argparse
from contextlib import contextmanager
from copy import copy
from dataclasses import asdict
from hashlib import sha256
import json
import os
from pathlib import Path
from time import perf_counter

os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
os.environ["CUEQ_DEFAULT_CONFIG"] = "1"
os.environ["CUEQ_DISABLE_AOT_TUNING"] = "1"

import torch
from boltz.data.module.inferencev2 import Boltz2InferenceDataModule, collate
from boltz.main import (
    Boltz2, Boltz2DiffusionParams, BoltzSteeringParams, Manifest,
    MSAModuleArgs, PairformerArgsV2,
)
from boltz.model.modules import diffusionv2
from boltz.model.potentials.potentials import AbsDihedralPotential, DihedralPotential


STATIC_TERMS = {
    "VDWOverlapPotential", "PoseBustersPotential", "ConnectionsPotential",
    "ChiralAtomPotential", "StereoBondPotential", "PlanarBondPotential",
}


def derivative(value, k, lower, upper, negation_mask=None, compute_derivative=False):
    if not compute_derivative or negation_mask is not None:
        raise ValueError("This helper supports only simple bounded gradients")
    d = torch.zeros_like(value)
    if lower is not None:
        d = torch.where(value < lower, -k, d)
    if upper is not None:
        d = torch.where(value > upper, k, d)
    # Energy still goes through the original implementation.
    return None, d


def abs_variable(term):
    def variable(coords, index, ref_coords=None, ref_mask=None, compute_gradient=False):
        if not compute_gradient:
            raise ValueError("Expected a gradient evaluation")
        phi, grad = DihedralPotential.compute_variable(
            term, coords, index, ref_coords=ref_coords, ref_mask=ref_mask, compute_gradient=True
        )
        return phi.abs(), torch.where((phi < 0)[..., None, :, None], -grad, grad)
    return variable


def capture(fn):
    stream = torch.cuda.Stream()
    stream.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(stream):
        for _ in range(2):
            fn()
    torch.cuda.current_stream().wait_stream(stream)
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph, stream=stream):
        output = fn()
    return graph, output


def cache_gradient(term, checks):
    original = term.compute_gradient
    state = None

    def gradient(x, feats, params):
        nonlocal state
        key = (id(feats), tuple(x.shape), tuple((k, v) for k, v in params.items() if "buffer" in k))
        if state is None:
            args = term.compute_args(feats, params)
            if args[0].shape[1] == 0:
                state = key, None, None, None, args
            else:
                if any(v is not None for v in args[2:]):
                    raise ValueError("Unsupported collective constraint")
                expected = original(x, feats, params)
                temp = copy(term)
                temp.compute_args = lambda *_: args
                temp.compute_gradient = original.__func__.__get__(temp)
                temp.compute_function = derivative
                if isinstance(term, AbsDihedralPotential):
                    temp.compute_variable = abs_variable(term)
                static = x.clone()
                g, y = capture(lambda: temp.compute_gradient(static, feats, params))
                g.replay()
                torch.testing.assert_close(y, expected, atol=2e-5, rtol=2e-5)
                checks[type(term).__name__] = float((y - expected).abs().max())
                state = key, g, static, y, args
        previous, g, static, y, keep_alive = state
        if previous != key:
            raise ValueError("Feature identity or constraint bounds changed")
        if g is None:
            return torch.zeros_like(x)
        static.copy_(x)
        g.replay()
        return y
    term.compute_gradient = gradient


@contextmanager
def cached_forward(model, checks):
    """In-process, single-forward scope. The input and conditioning stay fixed."""
    sm = model.structure_module
    original = sm.preconditioned_network_forward
    get_terms = diffusionv2.get_potentials
    terms = []
    state = None

    def prepare(*args, **kwargs):
        items = get_terms(*args, **kwargs)
        for item in items:
            if type(item).__name__ in STATIC_TERMS:
                cache_gradient(item, checks)
                terms.append(item)
        return items

    def denoise(noised_atom_coords, sigma, network_condition_kwargs):
        nonlocal state
        if state is None:
            static = noised_atom_coords.clone()
            level = static.new_full((len(static),), sigma)
            graph, result = capture(lambda: original(static, level, network_condition_kwargs))
            state = graph, result, static, level, network_condition_kwargs
        graph, result, static, level, keep_alive = state
        static.copy_(noised_atom_coords)
        level.fill_(sigma)
        graph.replay()
        return result

    sm.preconditioned_network_forward = denoise
    diffusionv2.get_potentials = prepare
    try:
        yield
    finally:
        torch.cuda.synchronize()
        diffusionv2.get_potentials = get_terms
        sm.preconditioned_network_forward = original
        for item in terms:
            del item.compute_gradient


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--processed", type=Path, required=True)
    args = parser.parse_args()
    d = args.processed
    cache = Path(os.environ["BOLTZ_CACHE"])
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.set_float32_matmul_precision("highest")
    torch.manual_seed(42)
    model = Boltz2.load_from_checkpoint(
        cache / "boltz2_conf.ckpt", map_location="cpu", strict=True,
        predict_args=dict(recycling_steps=3, sampling_steps=200, diffusion_samples=5,
                          max_parallel_samples=None, write_confidence_summary=True,
                          write_full_pae=False, write_full_pde=False),
        diffusion_process_args=asdict(Boltz2DiffusionParams(step_scale=1.5)),
        ema=False, use_kernels=True, pairformer_args=asdict(PairformerArgsV2()),
        msa_args=asdict(MSAModuleArgs(subsample_msa=False)),
        steering_args=asdict(BoltzSteeringParams(fk_steering=True, physical_guidance_update=True)),
    ).to("cuda").eval()
    model.setup("predict")
    manifest = Manifest.load(d / "manifest.json")
    module = Boltz2InferenceDataModule(
        manifest=manifest, target_dir=d / "structures", msa_dir=d / "msa",
        mol_dir=cache / "mols", num_workers=0, constraints_dir=d / "constraints",
        template_dir=d / "templates", extra_mols_dir=d / "mols", override_method=None,
    )
    index, = [i for i, r in enumerate(manifest.records) if r.id == "Sofosbuvir"]
    ds = module.predict_dataloader().dataset
    torch.manual_seed(42)
    batch = collate([ds[index]])
    if batch["record"][0].id != "Sofosbuvir":
        raise ValueError("Unexpected dataset substitution")

    def run():
        b = module.transfer_batch_to_device(dict(batch), torch.device("cuda"), 0)
        torch.cuda.manual_seed(1042)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            pred = model.predict_step(b, 0)
        return pred["coords"][:, pred["masks"][0].bool()].float().cpu().contiguous()

    checks = {}
    torch.cuda.synchronize()
    t = perf_counter()
    baseline = run()
    t1 = perf_counter()
    with cached_forward(model, checks):
        optimized = run()
    t2 = perf_counter()
    if not torch.isfinite(baseline).all() or not torch.isfinite(optimized).all():
        raise ValueError("Nonfinite prediction")
    print(json.dumps(dict(
        baseline_s=t1 - t, cached_s=t2 - t1, first_gradient_max_abs=checks,
        original_sha256=sha256(baseline.numpy().tobytes()).hexdigest(),
        cached_sha256=sha256(optimized.numpy().tobytes()).hexdigest(),
        exact=torch.equal(baseline, optimized),
        max_abs=float((baseline - optimized).abs().max()),
    ), indent=2))


if __name__ == "__main__":
    main()
