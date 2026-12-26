#!/usr/bin/env python3
"""W15-B: Cross-hardware Boltz-2 multi-chain inference (matched to W11 seed/config)."""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
import random
import time
from dataclasses import asdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np


def dumps(x) -> str:
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False)


def stable(x) -> str:
    return hashlib.sha256(dumps(x).encode()).hexdigest()


def seed_all(seed: int) -> None:
    import torch

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def tensor_digest(x) -> str:
    import torch

    return hashlib.sha256(x.detach().contiguous().view(torch.uint8).cpu().numpy().tobytes()).hexdigest()


def tensors_info(feats):
    import torch

    return {
        k: dict(shape=list(v.shape), dtype=str(v.dtype), sha256=tensor_digest(v.reshape(-1)))
        for k, v in feats.items()
        if torch.is_tensor(v)
    }


def rng_hash() -> dict:
    import torch

    return {
        "cpu": hashlib.sha256(torch.get_rng_state().numpy().tobytes()).hexdigest(),
        "cuda": hashlib.sha256(torch.cuda.get_rng_state().cpu().numpy().tobytes()).hexdigest(),
    }


def make_yaml(work: Path, name: str, seqs: list[str]) -> Path:
    inp = work / "inputs"
    inp.mkdir(parents=True, exist_ok=True)
    p = inp / f"{name}.yaml"
    doc = dict(
        version=1,
        sequences=[dict(protein=dict(id=c, sequence=s, msa="empty")) for c, s in zip("ABC", seqs)],
    )
    p.write_text(dumps(doc) + "\n")
    return p


def qlinear(torch, layer):
    class ScaledLinear(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.w, self.sw = self.cast(layer.weight.detach())
            self.calls = 0

        @staticmethod
        def cast(x):
            scale = (x.abs().amax().float() / 448.0).clamp_min(1e-12).reshape(1)
            return (x.float() / scale).clamp_(-448, 448).to(torch.float8_e4m3fn), scale

        def forward(self, x):
            self.calls += 1
            shape = x.shape
            x = x.reshape(-1, shape[-1])
            rows = x.shape[0]
            with torch.autocast("cuda", enabled=False):
                if rows % 16:
                    x = torch.nn.functional.pad(x, (0, 0, 0, 16 - rows % 16))
                x, sx = self.cast(x)
                out = torch._scaled_mm(
                    x, self.w.t(), scale_a=sx, scale_b=self.sw,
                    out_dtype=torch.bfloat16, use_fast_accum=False,
                )
            return out[:rows].view(*shape[:-1], self.w.shape[0])

    return ScaledLinear()


def convert_fp8(model, torch):
    trunk = model.pairformer_module
    selected = [
        (n, v) for n, v in trunk.named_modules()
        if isinstance(v, torch.nn.Linear)
        and v.bias is None
        and v.in_features % 32 == 0
        and v.out_features % 16 == 0
        and ".transition_" in n
    ]
    mods = []
    for n, v in selected:
        m = qlinear(torch, v)
        mods.append(m)
        trunk.set_submodule(n, m)
    return len(selected), mods


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--panel", type=Path, required=True)
    ap.add_argument("--targets", required=True, help="Comma-separated PDB names, ordered smallest-first")
    ap.add_argument("--modes", default="fp32")
    ap.add_argument("--seed", type=int, default=12011)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--cycles", type=int, default=3)
    ap.add_argument("--samples", type=int, default=3)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    os.environ["BOLTZ_CACHE"] = str(args.cache)
    os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"

    import boltz.main as bm
    import torch
    from boltz.data.module.inferencev2 import Boltz2InferenceDataModule, collate
    from boltz.data.types import StructureV2

    panel = json.loads(args.panel.read_text())["crystals"]
    names = [t.strip() for t in args.targets.split(",") if t.strip()]
    for n in names:
        make_yaml(args.work, n, [c["sequence"] for c in panel[n]["chains"]])

    d = args.work / "boltz_prep"
    d.mkdir(parents=True, exist_ok=True)
    p = d / "processed"
    bm.process_inputs(
        data=[args.work / "inputs" / f"{n}.yaml" for n in names],
        out_dir=d,
        ccd_path=args.cache / "ccd.pkl",
        mol_dir=args.cache / "mols",
        msa_server_url="",
        msa_pairing_strategy="greedy",
        boltz2=True,
        preprocessing_threads=1,
    )
    manifest = bm.Manifest.load(p / "manifest.json")
    ds = Boltz2InferenceDataModule(
        manifest=manifest,
        target_dir=p / "structures",
        msa_dir=p / "msa",
        mol_dir=args.cache / "mols",
        num_workers=0,
        constraints_dir=p / "constraints",
        template_dir=p / "templates",
        extra_mols_dir=p / "mols",
    )
    dataset = ds.predict_dataloader().dataset
    index = {r.id: i for i, r in enumerate(manifest.records)}

    nvml = None
    try:
        import pynvml
        pynvml.nvmlInit()
        nvml = (pynvml, pynvml.nvmlDeviceGetHandleByIndex(0))
    except Exception:
        pass

    props = torch.cuda.get_device_properties(0)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for mode in [m.strip() for m in args.modes.split(",") if m.strip()]:
        if mode == "fp8" and (props.major, props.minor) < (8, 9):
            print(f"[boltz] skipping fp8 on {props.name} (sm_{props.major}{props.minor})", flush=True)
            continue
        torch.set_float32_matmul_precision("medium" if mode == "medium" else "highest")
        seed_all(args.seed)
        opt = dict(
            recycling_steps=args.cycles,
            sampling_steps=args.steps,
            diffusion_samples=args.samples,
            max_parallel_samples=args.samples,
            write_confidence_summary=True,
            write_full_pae=True,
            write_full_pde=False,
        )
        model = bm.Boltz2.load_from_checkpoint(
            args.cache / "boltz2_conf.ckpt",
            strict=True,
            predict_args=opt,
            map_location="cpu",
            diffusion_process_args=asdict(bm.Boltz2DiffusionParams()),
            ema=False,
            use_kernels=False,
            pairformer_args=asdict(bm.PairformerArgsV2()),
            msa_args=asdict(bm.MSAModuleArgs()),
            steering_args=asdict(bm.BoltzSteeringParams()),
        ).eval().cuda()

        fp8_mods = []
        fp8_linears = 0
        if mode == "fp8":
            fp8_linears, fp8_mods = convert_fp8(model, torch)

        ac_enabled = mode != "fp32"
        ac_dtype = torch.bfloat16
        # Untimed warmup on smallest requested target (8 steps)
        warm_n = names[0]
        warm = ds.transfer_batch_to_device(collate([dataset[index[warm_n]]]), torch.device("cuda"), 0)
        model.predict_args["sampling_steps"] = 8
        with torch.inference_mode(), torch.autocast("cuda", enabled=ac_enabled, dtype=ac_dtype):
            _ = model.predict_step(warm, 0)
        torch.cuda.synchronize()
        del warm
        model.predict_args["sampling_steps"] = args.steps
        opt["sampling_steps"] = args.steps

        mode_dir = args.out_dir / f"boltz_{mode}_{args.seed}"
        mode_dir.mkdir(parents=True, exist_ok=True)
        meta_env = dict(
            arch=args.arch,
            label=args.label or args.arch,
            mode=mode,
            seed=args.seed,
            gpu_name=props.name,
            compute_cap=[props.major, props.minor],
            vram_bytes=int(props.total_memory),
            torch=torch.__version__,
            cuda=torch.version.cuda,
            boltz=version("boltz"),
            numpy=version("numpy"),
            fp8_linears=fp8_linears,
            options=opt,
            use_kernels=False,
            created_utc=datetime.now(timezone.utc).isoformat(),
        )
        (mode_dir / "env.json").write_text(json.dumps(meta_env, indent=2) + "\n")

        for n in names:
            out_f = mode_dir / f"{n}.json"
            if out_f.exists():
                continue
            seqs = [c["sequence"] for c in panel[n]["chains"]]
            lens = [len(s) for s in seqs]
            t = StructureV2.load(p / "structures" / f"{n}.npz").remove_invalid_chains()
            atom_keys = []
            for ci, c in enumerate(t.chains):
                for ri in range(lens[ci]):
                    r = t.residues[c["res_idx"] + ri]
                    for a in t.atoms[r["atom_idx"] : r["atom_idx"] + r["atom_num"]]:
                        atom_keys.append([ci, ri, str(a["name"]).strip()])
            seed_all(args.seed)
            feat = collate([dataset[index[n]]])
            fh = stable(tensors_info(feat))
            batch = ds.transfer_batch_to_device(feat, torch.device("cuda"), 0)
            seed_all(args.seed)
            r0 = rng_hash()
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            e0 = nvml[0].nvmlDeviceGetTotalEnergyConsumption(nvml[1]) if nvml else None
            t0 = time.perf_counter_ns()
            try:
                nc = sum(m.calls for m in fp8_mods)
                with torch.inference_mode(), torch.autocast("cuda", enabled=ac_enabled, dtype=ac_dtype):
                    pred = model.predict_step(batch, 0)
                torch.cuda.synchronize()
                wall_ns = time.perf_counter_ns() - t0
                e1 = nvml[0].nvmlDeviceGetTotalEnergyConsumption(nvml[1]) if nvml else None
                r1 = rng_hash()
                calls = sum(m.calls for m in fp8_mods) - nc
                if pred.get("exception"):
                    raise RuntimeError(f"Boltz predict_step exception flag on {n}")
                coords = pred["coords"][:, pred["masks"][0].bool()].detach().cpu().numpy().astype("<f4")
                # Encode float32 C-contiguous coordinates cleanly for exact DockQ/iRMSD/LRMSD replay
                sample_xyz_sha = [hashlib.sha256(coords[i].tobytes()).hexdigest() for i in range(coords.shape[0])]
                scores = []
                for i in range(args.samples):
                    s = {k: float(pred[k][i]) for k in ("iptm", "ptm", "complex_plddt", "confidence_score")}
                    s["rank_score"] = s["confidence_score"]
                    s["plddt"] = 100.0 * s["complex_plddt"]
                    s["pair_iptm"] = [
                        [float(pred["pair_chains_iptm"][j][k][i]) for k in range(len(lens))]
                        for j in range(len(lens))
                    ]
                    scores.append(s)
                rec = dict(
                    name=n,
                    status="ok",
                    mode=mode,
                    seed=args.seed,
                    lengths=lens,
                    total_res=sum(lens),
                    feature_sha256=fh,
                    atom_keys_sha256=stable(atom_keys),
                    atom_keys=atom_keys,
                    rng_start=r0,
                    rng_end=r1,
                    wall_ns=wall_ns,
                    energy_mJ=int(e1 - e0) if (e0 is not None and e1 is not None) else None,
                    peak_mem_bytes=int(torch.cuda.max_memory_allocated()),
                    fp8_calls=calls,
                    scores=scores,
                    xyz_shape=list(coords.shape),
                    xyz_sha256=sample_xyz_sha,
                    xyz_f32_b64=base64.b64encode(coords.tobytes()).decode("ascii"),
                )
                print(
                    f"[boltz {mode}] {n} (L={sum(lens)}) ok {wall_ns/1e9:.1f}s "
                    f"peak={rec['peak_mem_bytes']/1e9:.2f}GB iptm={[round(s['iptm'],3) for s in scores]}",
                    flush=True,
                )
                del pred
            except Exception as exc:
                torch.cuda.empty_cache()
                rec = dict(
                    name=n,
                    status="oom" if "out of memory" in str(exc).lower() else "error",
                    mode=mode,
                    seed=args.seed,
                    lengths=lens,
                    total_res=sum(lens),
                    error=f"{type(exc).__name__}: {str(exc)[:300]}",
                )
                print(f"[boltz {mode}] {n} (L={sum(lens)}) {rec['status']}: {rec['error']}", flush=True)
            out_f.write_text(json.dumps(rec) + "\n")
            del batch, feat
            torch.cuda.empty_cache()
        del model
        torch.cuda.empty_cache()


if __name__ == "__main__":
    main()
