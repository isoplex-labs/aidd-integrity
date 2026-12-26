#!/usr/bin/env python3
"""W15-A: Cross-architecture P1 boundary (W13 ladder slice) + PyTorch Inductor modular test."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata as md
import json
import math
import os
import re
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

KCAL = 23.06054783061903
EXPECTED_SHA = {
    "off": "165cce4cfec5a34b9c64d4ebf95de15d71106bb584b7291c8470f0749977c46f",
    "omol": "9b64b4fd5153ca578c694abc57806d8111050de6ff652e695c9b525bc4d36469",
    "aim": "f0f7c054539ad3261bd36f9b11c56d12f87cb723e25bea7521755bbd3ec24e28",
}
PAIRS = [
    (100, 25), (139, 88), (176, 80), (205, 52), (241, 39),
    (256, 64), (319, 108), (362, 47), (405, 92), (451, 77),
    (480, 32), (501, 99), (512, 33), (556, 120), (601, 56),
    (648, 110), (702, 66), (759, 43), (824, 97), (900, 115),
]
OPS = ("scatter_add_", "index_add_", "scatter_reduce_")


def utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pad(n: int, b: int) -> int:
    return (-n) % b


def reduce_shift(x, index, op: str, slots: int):
    src = x + 1.0
    out = src.new_zeros((slots,))
    if op == "scatter_add_":
        out.scatter_add_(0, index, src)
    elif op == "index_add_":
        out.index_add_(0, index, src)
    elif op == "scatter_reduce_":
        out.scatter_reduce_(0, index, src, reduce="sum")
    else:
        raise ValueError(op)
    return out if slots == 1 else out[:1]


def extract_snippets(paths):
    found = {}
    for path in sorted(paths):
        lines = path.read_text().splitlines()
        for i, line in enumerate(lines):
            if "tl.atomic_add(" not in line:
                continue
            start = next(j for j in range(i, -1, -1) if lines[j].startswith("def triton_"))
            name = lines[start].split("(")[0].split()[-1]
            body = "\n".join(lines[start : i + 1])
            mask = re.search(r",\s*(None|xmask)\s*,\s*sem=", line)
            digest = hashlib.sha256(body.encode()).hexdigest()
            found[digest] = dict(
                kernel=name,
                mask=mask.group(1) if mask else "other",
                snippet=[
                    s.strip()
                    for s in lines[start : i + 1]
                    if any(t in s for t in ("xmask =", "tl.load(", "tl.atomic_add(", " + ", " = tl.full("))
                ],
                through_atomic_sha256=digest,
            )
    return list(found.values())


def run_inductor(args) -> None:
    cache = Path(tempfile.mkdtemp(prefix="inductor_w15_"))
    os.environ["TORCHINDUCTOR_CACHE_DIR"] = str(cache)
    os.environ["TORCHINDUCTOR_FX_GRAPH_CACHE"] = "0"
    os.environ["TORCHINDUCTOR_AUTOGRAD_CACHE"] = "0"
    import torch
    import triton

    props = torch.cuda.get_device_properties(0)
    res = dict(
        arch=args.arch,
        label=args.label or args.arch,
        created_utc=utc(),
        torch=torch.__version__,
        triton=triton.__version__,
        cuda=torch.version.cuda,
        device=props.name,
        compute_cap=[props.major, props.minor],
        runs=[],
    )
    for op in OPS:
        for slots in (1, 2):
            def fn(x, index, _op=op, _slots=slots):
                return reduce_shift(x, index, _op, _slots)

            before = set(cache.rglob("*.py"))
            compiled = torch.compile(fn, backend="inductor", dynamic=True, fullgraph=True)

            def measure(n: int, patterned: bool = False):
                idx = torch.zeros(n, dtype=torch.long, device="cuda")
                x = (
                    (torch.arange(n, device="cuda", dtype=torch.float32) % 7 - 3) / 8
                    if patterned
                    else torch.zeros(n, dtype=torch.float32, device="cuda")
                )
                x.requires_grad_()
                eager = fn(x, idx).sum()
                actual = compiled(x, idx).sum()
                (de,) = torch.autograd.grad(eager, x)
                (da,) = torch.autograd.grad(actual, x)
                return dict(
                    n=n,
                    eager=eager.item(),
                    compiled=actual.item(),
                    extra=(actual - eager).item(),
                    grad_max_abs_err=(de - da).abs().max().item(),
                )

            cal = measure(1025)
            proposed = int(cal["compiled"] - 1024)
            block = proposed if proposed > 1 and proposed & (proposed - 1) == 0 else None
            controls = [measure(n) for n in (127, 128, 129, 255, 256, 257, 511, 512, 513)]
            pat = measure(501, patterned=True)
            lengths = sorted({n for h, g in PAIRS for n in (h, g, h + g)})
            samples = {n: measure(n) for n in lengths}
            snips = extract_snippets(set(cache.rglob("*.py")) - before)
            pairs = []
            for h, g in PAIRS:
                a, b, c = samples[h], samples[g], samples[h + g]
                delta = c["extra"] - a["extra"] - b["extra"]
                exp = pad(h + g, block) - pad(h, block) - pad(g, block) if block else 0
                pairs.append(
                    dict(
                        N_h=h, N_g=g, N_hg=h + g,
                        extra_h=a["extra"], extra_g=b["extra"], extra_hg=c["extra"],
                        delta_phantom=delta, prediction=exp,
                        noncancel=delta != 0,
                        grad_max_abs_err=max(r["grad_max_abs_err"] for r in (a, b, c)),
                    )
                )
            cnt = sum(p["noncancel"] for p in pairs)
            all_s = list(samples.values()) + controls + [cal, pat]
            rec = dict(
                op=op,
                variant="single" if slots == 1 else "guarded2",
                slots=slots,
                block_from_calibration=block,
                calibration=cal,
                boundary_controls=controls,
                nonzero_input_control=pat,
                triton=snips,
                n_pairs=len(pairs),
                noncancel_count=cnt,
                noncancel_fraction=cnt / len(pairs),
                grad_max_abs_err=max(s["grad_max_abs_err"] for s in all_s),
                all_length_predictions_match=all(
                    s["extra"] == (pad(s["n"], block) if block else 0) for s in all_s
                ),
                all_pair_predictions_match=all(p["delta_phantom"] == p["prediction"] for p in pairs),
                pairs=pairs,
            )
            res["runs"].append(rec)
            print(
                f"[inductor {res['torch']} / {props.name}] {op} slots={slots} B={block} "
                f"noncancel={cnt}/20 mask={[s['mask'] for s in snips]} "
                f"pred_ok={rec['all_length_predictions_match']}/{rec['all_pair_predictions_match']}",
                flush=True,
            )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2) + "\n")


def build_atoms(geom_data: dict, sys_rec: dict):
    import numpy as np
    from ase import Atoms

    g = geom_data["structures"][sys_rec["name"]]
    nw = int(sys_rec["waters"])
    z = list(g["Z"])
    pos = list(g["solute_A"])
    if nw > 0:
        z.extend([8, 1, 1] * nw)
        pos.extend(g["waters_A"][: 3 * nw])
    assert len(z) == sys_rec["n_atoms"], (sys_rec["id"], len(z), sys_rec["n_atoms"])
    a = Atoms(numbers=z, positions=np.asarray(pos, dtype=np.float64), pbc=False)
    a.info["charge"] = 0
    a.info["spin"] = 1
    return a


def geom_sha(atoms) -> str:
    import numpy as np

    h = hashlib.sha256()
    h.update(np.asarray(atoms.numbers, dtype="<i4").tobytes())
    h.update(np.asarray(atoms.positions, dtype="<f8").tobytes())
    return h.hexdigest()


def run_mace(args, key: str) -> None:
    import numpy as np
    import torch
    from mace.calculators import MACECalculator, mace_omol
    import mace.modules.models as mace_models

    ckpt = args.model_path
    digest = sha256_file(ckpt)
    assert digest == EXPECTED_SHA[key], f"SHA mismatch {digest} != {EXPECTED_SHA[key]}"
    geom = json.loads(args.geom.read_text())
    systems = geom["systems"]
    if args.max_atoms:
        systems = [s for s in systems if s["n_atoms"] <= args.max_atoms]
    if args.ids:
        wanted = set(args.ids.split(","))
        systems = [s for s in systems if s["id"] in wanted]

    props = torch.cuda.get_device_properties(0)
    precs = args.precisions.split(",")
    out = dict(
        arch=args.arch,
        label=args.label or args.arch,
        model=key,
        checkpoint_sha256=digest,
        models_py_sha256=sha256_file(Path(mace_models.__file__)),
        created_utc=utc(),
        gpu_name=props.name,
        compute_cap=[props.major, props.minor],
        torch=torch.__version__,
        cuda=torch.version.cuda,
        mace_torch=md.version("mace-torch"),
        numpy=md.version("numpy"),
        ase=md.version("ase"),
        records=[],
    )
    dtype_map = {
        "fp64": torch.float64,
        "fp32_raw": torch.float32,
        "fp32_default": torch.float32,
        "fp16_raw": torch.float16,
        "bf16_raw": torch.bfloat16,
        "bf16_default": torch.bfloat16,
    }
    for reg in precs:
        dt_key = reg
        dtype = dtype_map[dt_key]
        wd = "float64" if dtype == torch.float64 else "float32"
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        # Extract TRUE un-narrowed E0 from checkpoint BEFORE default_dtype='float32' narrows it!
        raw_ckpt = torch.load(ckpt, map_location="cpu", weights_only=False)
        ae_t = raw_ckpt.atomic_energies_fn.atomic_energies.detach().to(dtype=torch.float64).cpu().numpy()
        z_table = [int(z) for z in raw_ckpt.atomic_numbers.detach().cpu().tolist()]
        ae_row = ae_t[0] if ae_t.ndim == 2 else ae_t
        assert len(ae_row) == len(z_table), (ae_t.shape, len(z_table))
        e0_map = {z: float(ae_row[i]) for i, z in enumerate(z_table)}
        del raw_ckpt
        if key == "omol":
            calc = mace_omol(model=str(ckpt), device="cuda", default_dtype=wd, compute_stress=False)
        else:
            raw_m = torch.load(ckpt, map_location="cpu", weights_only=False)
            calc = MACECalculator(
                models=raw_m, device="cuda", default_dtype=wd, enable_cueq=False, compute_stress=False
            )
        m = calc.models[0].eval()
        if dtype in (torch.float16, torch.bfloat16):
            m.to(dtype=dtype)
        kwargs = {}
        if key == "omol" and reg.endswith("_raw"):
            kwargs["energy_accumulation_dtype"] = None
        nodes: dict = {}

        def capture(name):
            def hook(module, _args, result):
                nodes[name] = result.detach().reshape(-1)
            return hook

        h1 = m.scale_shift.register_forward_hook(capture("interaction"))
        h2 = m.embedding_readout.register_forward_hook(capture("embedding")) if key == "omol" else None
        for s in systems:
            a = build_atoms(geom, s)
            gsha = geom_sha(a)
            assert gsha == s["geometry_sha256"], (s["id"], gsha, s["geometry_sha256"])
            e0_ev = math.fsum(e0_map[int(z)] for z in a.numbers)
            rec = dict(
                id=s["id"],
                name=s["name"],
                waters=s["waters"],
                n_atoms=s["n_atoms"],
                geometry_sha256=gsha,
                regime=reg,
                E0_eV=e0_ev,
                status="ok",
            )
            try:
                nodes.clear()
                batch = calc._atoms_to_batch(a)
                data = batch.to_dict()
                for k, v in data.items():
                    if torch.is_tensor(v) and v.is_floating_point():
                        data[k] = v.to(dtype=dtype)
                torch.cuda.synchronize()
                t0 = time.perf_counter_ns()
                with torch.no_grad():
                    res = m(data, training=False, compute_force=False, compute_stress=False, **kwargs)
                torch.cuda.synchronize()
                wall_ns = time.perf_counter_ns() - t0
                e = res["energy"]
                terms = {k: float(v.sum(dtype=torch.float64).item()) for k, v in nodes.items()}
                full = math.fsum([e0_ev, *terms.values()])
                e_val = float(e.item())
                rec.update(
                    wall_ns=wall_ns,
                    energy_eV=e_val if math.isfinite(e_val) else str(e_val),
                    full_readout_eV=full if math.isfinite(full) else str(full),
                    energy_finite=math.isfinite(e_val),
                    full_finite=math.isfinite(full),
                    total_dtype=str(e.dtype),
                    input_dtype=str(data["positions"].dtype),
                    interaction_dtype=str(nodes["interaction"].dtype),
                    terms_eV={k: (v if math.isfinite(v) else str(v)) for k, v in terms.items()},
                    n_directed_edges=int(data["edge_index"].shape[1]),
                    peak_mem_bytes=int(torch.cuda.max_memory_allocated()),
                )
            except Exception as exc:
                rec["status"] = "error"
                rec["error"] = f"{type(exc).__name__}: {str(exc)[:240]}"
                torch.cuda.empty_cache()
            out["records"].append(rec)
        h1.remove()
        if h2:
            h2.remove()
        del m, calc
        torch.cuda.empty_cache()
        done = [r for r in out["records"] if r["regime"] == reg]
        ok = sum(r["status"] == "ok" and r.get("energy_finite", False) for r in done)
        err = sum(r["status"] != "ok" for r in done)
        nonfin = sum(r["status"] == "ok" and not r.get("energy_finite", False) for r in done)
        print(f"[{key} {reg}] total={len(done)} ok_finite={ok} nonfinite={nonfin} errors={err}", flush=True)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=2) + "\n")


def run_aimnet(args) -> None:
    import torch
    from aimnet.calculators import AIMNet2Calculator

    ckpt = args.model_path
    digest = sha256_file(ckpt)
    assert digest == EXPECTED_SHA["aim"], f"SHA mismatch {digest} != {EXPECTED_SHA['aim']}"
    geom = json.loads(args.geom.read_text())
    systems = geom["systems"]
    if args.max_atoms:
        systems = [s for s in systems if s["n_atoms"] <= args.max_atoms]
    if args.ids:
        wanted = set(args.ids.split(","))
        systems = [s for s in systems if s["id"] in wanted]

    props = torch.cuda.get_device_properties(0)
    precs = args.precisions.split(",")
    out = dict(
        arch=args.arch,
        label=args.label or args.arch,
        model="aim",
        checkpoint_sha256=digest,
        created_utc=utc(),
        gpu_name=props.name,
        compute_cap=[props.major, props.minor],
        torch=torch.__version__,
        cuda=torch.version.cuda,
        aimnet=md.version("aimnet"),
        numpy=md.version("numpy"),
        records=[],
    )
    for reg in precs:
        promoted = reg == "fp64"
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        base = AIMNet2Calculator(str(ckpt), device="cuda")
        if promoted:
            base.model.double()
            base.external_coulomb.double()
            base.external_dftd3.double()
            for field in ("_required_keys_dtype", "_optional_keys_dtype"):
                setattr(
                    base.model,
                    field,
                    [torch.float64 if t == torch.float32 else t for t in getattr(base.model, field)],
                )
        for s in systems:
            a = build_atoms(geom, s)
            gsha = geom_sha(a)
            assert gsha == s["geometry_sha256"]
            rec = dict(
                id=s["id"],
                name=s["name"],
                waters=s["waters"],
                n_atoms=s["n_atoms"],
                geometry_sha256=gsha,
                regime=reg,
                status="ok",
            )
            try:
                data = dict(
                    coord=torch.as_tensor(a.positions, dtype=torch.float32, device="cuda").unsqueeze(0),
                    numbers=torch.as_tensor(a.numbers, dtype=torch.long, device="cuda").unsqueeze(0),
                    charge=torch.tensor([0.0], device="cuda", dtype=torch.float32),
                    mult=torch.tensor([1.0], device="cuda", dtype=torch.float32),
                )
                torch.cuda.synchronize()
                t0 = time.perf_counter_ns()
                if promoted:
                    data = base.prepare_input(data)
                    x = data["coord"].double()
                    x.reshape(-1, 3)[: len(a)] = torch.as_tensor(a.positions, device="cuda", dtype=torch.float64)
                    data["charge"] = data["charge"].double()
                    data["coord"] = x
                    with torch.no_grad():
                        o = base.model(data)
                        o = base.external_coulomb(o, hessian=False)
                        o = base.external_dftd3(o, hessian=False)
                else:
                    ac_dtype = torch.float16 if reg == "fp16_autocast" else torch.bfloat16
                    ac_on = reg in ("fp16_autocast", "bf16_autocast")
                    with torch.no_grad(), torch.autocast("cuda", dtype=ac_dtype, enabled=ac_on):
                        o = base.eval(data, forces=False)
                torch.cuda.synchronize()
                wall_ns = time.perf_counter_ns() - t0
                e_val = float(o["energy"].detach().item())
                rec.update(
                    wall_ns=wall_ns,
                    energy_eV=e_val if math.isfinite(e_val) else str(e_val),
                    full_readout_eV=e_val if math.isfinite(e_val) else str(e_val),
                    energy_finite=math.isfinite(e_val),
                    total_dtype=str(o["energy"].dtype),
                    peak_mem_bytes=int(torch.cuda.max_memory_allocated()),
                )
            except Exception as exc:
                rec["status"] = "error"
                rec["error"] = f"{type(exc).__name__}: {str(exc)[:240]}"
                torch.cuda.empty_cache()
            out["records"].append(rec)
        del base
        torch.cuda.empty_cache()
        done = [r for r in out["records"] if r["regime"] == reg]
        ok = sum(r["status"] == "ok" and r.get("energy_finite", False) for r in done)
        nonfin = sum(r["status"] == "ok" and not r.get("energy_finite", False) for r in done)
        print(f"[aim {reg}] total={len(done)} ok_finite={ok} nonfinite={nonfin}", flush=True)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=2) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["inductor", "mace_off", "mace_omol", "aimnet2"], required=True)
    ap.add_argument("--arch", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--geom", type=Path)
    ap.add_argument("--model-path", type=Path)
    ap.add_argument("--precisions", default="fp64,fp32_raw,fp16_raw,bf16_raw")
    ap.add_argument("--max-atoms", type=int, default=0)
    ap.add_argument("--ids", default="")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.mode == "inductor":
        run_inductor(args)
    elif args.mode == "mace_off":
        run_mace(args, "off")
    elif args.mode == "mace_omol":
        run_mace(args, "omol")
    elif args.mode == "aimnet2":
        run_aimnet(args)


if __name__ == "__main__":
    main()
