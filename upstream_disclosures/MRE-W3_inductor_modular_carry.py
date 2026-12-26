#!/usr/bin/env python3
"""Embargoed W3 reproducer. CUDA, PyTorch Inductor and a fresh local cache.

The input is a one-dimensional shift-plus-reduction microbenchmark. It does
not run a learned model. Dynamic shapes keep all three lengths on one launch
policy. A calibration size independent of the test set measures the block.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import tempfile
from pathlib import Path

# Fixed before compilation. Include aligned hosts, exact sums and near misses.
PAIRS = [(100,25), (139,88), (176,80), (205,52), (241,39),
         (256,64), (319,108), (362,47), (405,92), (451,77),
         (480,32), (501,99), (512,33), (556,120), (601,56),
         (648,110), (702,66), (759,43), (824,97), (900,115)]
OPS = ("scatter_add_", "index_add_", "scatter_reduce_")


def reduce_shift(x, index, op, slots):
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


def pad(n, block):
    return (-n) % block


def public_context(tier):
    """Separate the archived MACE results from the new scalar reproducer."""
    names = ["mace_parity.csv", "cuda_phase2_mace.csv", "inductor_scatter.json",
             "inductor_lowering.json"]
    hashes = {name: hashlib.sha256((tier/name).read_bytes()).hexdigest() for name in names}
    manifest = (tier/"SHA256SUMS").read_text().splitlines()
    assert all(f"{h}  {name}" in manifest for name,h in hashes.items())
    with (tier/names[0]).open() as src:
        rows = [r for r in csv.DictReader(src) if "compile" in r["variant"]]
    def describe(rs):
        return dict(n=len(rs), passed=sum(r["check"] == "True" for r in rs),
                    energy_range_meV_atom=[fn(float(r["max_meV_atom"]) for r in rs)
                                           for fn in (min,max)],
                    max_force_component_meV_A=max(float(r["max_component_meV_A"]) for r in rs))
    single = [r for r in rows if r["case"] == "n501_b1"]
    by_variant = {v:describe([r for r in single if r["variant"] == v])
                  for v in sorted({r["variant"] for r in single})}
    with (tier/names[1]).open() as src:
        timing = [dict(case=r["case"], n=int(r["n"]), windows=int(r["windows"]),
                       vs_e3nn=float(r["vs_e3nn"]),
                       worst_dE_meV_atom=float(r["worst_dE_meV_atom"]),
                       worst_max_dF_meV_A=float(r["worst_max_dF_meV_A"]))
                  for r in csv.DictReader(src) if r["mode"] == "cueq_compile_guard"]
    synthetic = json.loads((tier/names[2]).read_text())["cases"]
    lowering = json.loads((tier/names[3]).read_text())
    return dict(sha256=hashes, source="Previously archived tier1_public MACE and synthetic data. "
                "No checkpoint was run in this part of the analysis.",
                n501_b1=by_variant,
                guarded_batch_one=describe([r for r in rows if r["variant"].endswith("_guard")]),
                unguarded_batch_one=describe([r for r in rows if r["case"].endswith("_b1")
                                              and not r["variant"].endswith("_guard")]),
                unguarded_multigraph=describe([r for r in rows if not r["case"].endswith("_b1")
                                               and not r["variant"].endswith("_guard")]),
                guarded_timings=timing,
                archived_scalar_controls=[r for r in synthetic if r["n"] in (99,501,513)],
                archived_mace_masks=[dict(n=r["n"],mask=r["mask"],
                    constant_destination=r["constant_destination"],sha256=r["body_sha256"])
                    for r in lowering if r["stage"] == "MACE"])


def attach_context(out, tier):
    evidence = json.loads(out.read_text())
    assert len(evidence["runs"]) == len(OPS)*2
    blocks = {r["block_from_calibration"] for r in evidence["runs"]
              if r["variant"] == "single" and r["block_from_calibration"]}
    population = {}
    for block in sorted(blocks):
        count = 0
        for h in range(100,901):
            for g in range(25,121):
                delta = pad(h+g,block)-pad(h,block)-pad(g,block)
                assert delta == (-block if pad(h,block)+pad(g,block)>=block else 0)
                count += int(delta != 0)
        population[str(block)] = dict(total=801*96, predicted_noncancel=count,
                                       predicted_fraction=count/(801*96))
    evidence["integer_grid_prediction_only"] = population
    evidence["tier1_public"] = public_context(tier)
    out.write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")


def snippets(paths):
    """Read only the generated Python Triton call site and launch metadata."""
    found = {}
    for path in sorted(paths):
        lines = path.read_text().splitlines()
        for i, line in enumerate(lines):
            if "tl.atomic_add(" not in line:
                continue
            start = next(j for j in range(i,-1,-1) if lines[j].startswith("def triton_"))
            name = lines[start].split("(")[0].split()[-1]
            body = "\n".join(lines[start:i+1])
            mask = re.search(r",\s*(None|xmask)\s*,\s*sem=", line)
            digest = hashlib.sha256(body.encode()).hexdigest()
            # The cache can contain both the Python wrapper and its kernel copy.
            found[digest] = dict(kernel=name, mask=mask.group(1) if mask else "other",
                                 snippet=[s.strip() for s in lines[start:i+1]
                                          if any(t in s for t in ("xmask =", "tl.load(",
                                              "tl.atomic_add(", " + ", " = tl.full("))],
                                 through_atomic_sha256=digest)
    return list(found.values())


def one_variant(torch, cache, op, slots):
    def fn(x, index):
        return reduce_shift(x, index, op, slots)
    before = set(cache.rglob("*.py"))
    compiled = torch.compile(fn, backend="inductor", dynamic=True, fullgraph=True)

    def measure(n, patterned=False):
        idx = torch.zeros(n, dtype=torch.long, device="cuda")
        x = torch.zeros(n, dtype=torch.float32, device="cuda")
        if patterned:
            x = (torch.arange(n, device="cuda", dtype=torch.float32) % 7 - 3) / 8
        x.requires_grad_()
        eager = fn(x,idx).sum()
        actual = compiled(x,idx).sum()
        de, = torch.autograd.grad(eager,x)
        da, = torch.autograd.grad(actual,x)
        return dict(n=n, eager=eager.item(), compiled=actual.item(),
                    extra=(actual-eager).item(), grad_max_abs_err=(de-da).abs().max().item())

    # For a power-of-two block B <= 1024, ceil(1025/B)*B = 1024 + B.
    calibration = measure(1025)
    proposed = int(calibration["compiled"]-1024)
    block = proposed if proposed > 1 and proposed & (proposed-1) == 0 else None
    controls = [measure(n) for n in (127,128,129,255,256,257,511,512,513)]
    patterned = measure(501, patterned=True)
    lengths = sorted({n for h,g in PAIRS for n in (h,g,h+g)})
    samples = {n:measure(n) for n in lengths}
    snippets_ = snippets(set(cache.rglob("*.py"))-before)
    pairs = []
    for h,g in PAIRS:
        a,b,c = samples[h],samples[g],samples[h+g]
        delta = c["extra"] - a["extra"] - b["extra"]
        expected = pad(h+g,block)-pad(h,block)-pad(g,block) if block else 0
        pairs.append(dict(N_h=h,N_g=g,N_hg=h+g, extra_h=a["extra"],extra_g=b["extra"],
                          extra_hg=c["extra"],delta_phantom=delta, prediction=expected,
                          noncancel=delta != 0,
                          grad_max_abs_err=max(r["grad_max_abs_err"] for r in (a,b,c))))
    count = sum(p["noncancel"] for p in pairs)
    all_samples = list(samples.values())+controls+[calibration,patterned]
    result = dict(op=op, variant="single" if slots == 1 else "guarded2", slots=slots,
                  block_from_calibration=block, calibration=calibration, boundary_controls=controls,
                  nonzero_input_control=patterned, triton=snippets_, n_pairs=len(pairs),
                  noncancel_count=count, noncancel_fraction=count/len(pairs),
                  grad_max_abs_err=max(s["grad_max_abs_err"] for s in all_samples),
                  all_length_predictions_match=all(
                      s["extra"] == (pad(s["n"],block) if block else 0) for s in all_samples),
                  all_pair_predictions_match=all(p["delta_phantom"] == p["prediction"] for p in pairs),
                  unique_sizes=list(samples.values()), pairs=pairs)
    print(op, slots, "B",block,"noncancel",count,"grad",result["grad_max_abs_err"],
          "predictions",result["all_length_predictions_match"],result["all_pair_predictions_match"],
          [k["mask"] for k in snippets_],flush=True)
    return result


def shape_controls(torch):
    """Check two limits on transferring the scalar result to other graphs."""
    def static_scatter(x, idx):
        return reduce_shift(x,idx,"scatter_add_",1)

    fixed = torch.compile(static_scatter, backend="inductor", dynamic=False, fullgraph=True)
    shapes = []
    for n in (501,99,600):
        idx = torch.zeros(n,dtype=torch.long,device="cuda")
        x = torch.zeros(n,dtype=torch.float32,device="cuda",requires_grad=True)
        y = fixed(x,idx).sum()
        grad, = torch.autograd.grad(y,x)
        shapes.append(dict(n=n,eager=static_scatter(x,idx).item(),compiled=y.item(),
                           extra=y.item()-n,grad_max_abs_err=(grad-1).abs().max().item()))

    def channel_sum(emb, batch, shift):
        channels = emb[:,0,:]
        if shift:
            channels = channels + 1.0
        out = channels.new_zeros((1,channels.shape[-1]))
        return out.index_add_(0,batch,channels)

    compiled = torch.compile(channel_sum, backend="inductor", dynamic=True, fullgraph=True)
    records = []
    for width in (1,4):
        for shift in (False,True):
            idx = torch.zeros(501,dtype=torch.long,device="cuda")
            x = torch.ones((501,1,width),device="cuda",requires_grad=True)
            y = compiled(x,idx,shift)
            grad, = torch.autograd.grad(y.sum(),x)
            ref = channel_sum(x,idx,shift)
            records.append(dict(channels=width,shift=int(shift),eager=ref.detach().tolist(),
                                compiled=y.detach().tolist(),max_abs_err=(y-ref).abs().max().item(),
                                grad_max_abs_err=(grad-1).abs().max().item()))
    return dict(static_scatter=shapes,
                static_delta_phantom=shapes[2]["extra"]-shapes[0]["extra"]-shapes[1]["extra"],
                index_add_channels_ones_501=records,
                scope="Static specialization may change block widths. The rank-two index_add_ "
                      "probe tests a channel slice with and without a fused literal shift. "
                      "It does not exercise distributed training or a full UMA model.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("w3_inductor_modular_noncancel.json"))
    parser.add_argument("--attach-public",type=Path,
                        help="CPU only. Add archived results and integer counts to existing --out.")
    args = parser.parse_args()
    if args.attach_public:
        attach_context(args.out, args.attach_public)
        return
    cache = Path(tempfile.mkdtemp(prefix="inductor_w3_"))
    os.environ["TORCHINDUCTOR_CACHE_DIR"] = str(cache)
    os.environ["TORCHINDUCTOR_FX_GRAPH_CACHE"] = "0"
    os.environ["TORCHINDUCTOR_AUTOGRAD_CACHE"] = "0"
    import torch
    import triton
    assert torch.cuda.device_count() == 1, "Expose only one authorized device"
    assert len(set(PAIRS)) == 20 and all(100<=h<=900 and 25<=g<=120 for h,g in PAIRS)
    result = dict(torch=torch.__version__,triton=triton.__version__,
                  cuda=torch.version.cuda,device=torch.cuda.get_device_name(),
                  method="FP32 CUDA, eager vs torch.compile(dynamic=True, fullgraph=True), "
                  "unit shift, zero input and externally supplied all-zero int64 destinations. "
                  "Patterned input control uses (i%7-3)/8. Guard returns the first of two slots.",
                  scope="Operator analogues only. MACE scatter_add_, UMA index_add_ and "
                  "scatter_reduce_ sum. No inference about incidence in whole models.",
                  prediction="pad_B(n)=(-n) mod B. delta=pad_B(h+g)-pad_B(h)-pad_B(g). "
                  "For a shared B this is -B iff pad_B(h)+pad_B(g) >= B, otherwise zero.",
                  runs=[])
    for op in OPS:
        for slots in (1,2):
            result["runs"].append(one_variant(torch,cache,op,slots))
            args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    result["shape_controls"] = shape_controls(torch)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
