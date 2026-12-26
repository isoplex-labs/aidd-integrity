#!/usr/bin/env python3
"""Local embargo. Public crystal pairing, score calibration and numerical replay.

See evidence/codex_w11/README.md for environments, stages and offline verification.
No network access, online MSA, template search or ligand input in inference.
"""

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import os
from pathlib import Path
import random
import statistics as st
import subprocess
import sys
import time
from dataclasses import asdict
from importlib.metadata import version

SEED = 12011
SAMPLES = 3
# PDB auth chain, inclusive 1-based label_seq_id slice. 0 end means full extent.
# Fv domains end at the conserved J/constant junction. ACE is a cap in 1WEJ.
AB = {
    "1VFB": [("B", 1, 0), ("A", 1, 0), ("C", 1, 0)],
    "9HO4": [("C", 1, 0), ("A", 1, 0)],
    "1WEJ": [("H", 1, 117), ("L", 1, 107), ("F", 2, 0)],
    "7D4B": [("B", 1, 0), ("A", 1, 0)],
    "9GOX": [("H", 1, 121), ("L", 1, 107), ("A", 1, 0)],
    "2P49": [("B", 1, 0), ("A", 1, 0)],
    "8RP8": [("A", 1, 116), ("B", 1, 108), ("C", 1, 0)],
    "7EOW": [("B", 1, 0), ("A", 1, 0)],
    "1AHW": [("B", 1, 117), ("A", 1, 107), ("C", 1, 0)],
    "8K4Q": [("B", 1, 0), ("A", 1, 0)],
}
DIMERS = {
    k: [(c, 1, 0) for c in v]
    for k, v in {
        "2PTC": "EI",
        "1IRA": "YX",
        "6XGU": "AB",
        "1A22": "BA",
        "8CR8": "AB",
    }.items()
}
PANEL = {**AB, **DIMERS}
B1 = "w11_abag_decoy_audit.json"
B2 = "w11_multichain_precision_pareto.json"
T1 = "w11_abag_decoy_table.csv"
T2 = "w11_multichain_precision_pareto.csv"


def dumps(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False)


def read(p):
    return json.loads(Path(p).read_bytes())


def write(p, x):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(dumps(x) + "\n")
    tmp.replace(p)


def sha(x):
    return hashlib.sha256(x if isinstance(x, bytes) else x.encode()).hexdigest()


def digest(p):
    with Path(p).open("rb") as f:
        return (
            hashlib.file_digest(f, "sha256").hexdigest()
            if hasattr(hashlib, "file_digest")
            else sha(f.read())
        )


def stable(x):
    return sha(dumps(x))


def norm(x):
    return "".join(x.split())


def combs():
    ks = list(AB)
    for i, p in enumerate(ks):
        for offset in (0, 1, 4):
            q = ks[(i + offset) % len(ks)]
            yield (p if p == q else p + "_" + q), p, q
    for p in DIMERS:
        yield p, p, p


def seqs(f):
    return [c["sequence"] for c in f["chains"]]


def inputs(panel):
    result = {}
    for name, p, q in combs():
        chains = panel[p]["chains"][:-1] + [panel[q]["chains"][-1]]
        result[name] = dict(
            partner=p,
            antigen=q,
            cognate=p == q,
            kind=("dimer" if p in DIMERS else ("Fv" if len(chains) == 3 else "VHH")),
            chains=chains,
        )
    return result


def make_files(w, n, f):
    ss = seqs(f)
    yaml = (
        dumps(
            dict(
                version=1,
                sequences=[
                    dict(protein=dict(id=c, sequence=s, msa="empty"))
                    for c, s in zip("ABC", ss)
                ],
            )
        )
        + "\n"
    )
    pro = (
        dumps(
            [
                dict(
                    name=n,
                    sequences=[
                        dict(proteinChain=dict(sequence=s, count=1)) for s in ss
                    ],
                )
            ]
        )
        + "\n"
    )
    fa = "".join(f">protein|name={c}\n{s}\n" for c, s in zip("ABC", ss))
    files = {n + ".yaml": yaml, n + ".json": pro, n + ".fasta": fa}
    if w:
        for k, v in files.items():
            (w / "inputs" / k).write_text(v)
    return {k: sha(v) for k, v in files.items()}


def atoms_from_mmcif(block, chains):
    import gemmi

    # Indices follow model input. Missing residues remain missing, never renumbered.
    selected = {c["auth_chain"]: i for i, c in enumerate(chains)}
    keyed = {}
    query = "auth_asym_id label_asym_id label_seq_id label_atom_id label_comp_id type_symbol label_alt_id Cartn_x Cartn_y Cartn_z pdbx_PDB_model_num occupancy"
    for row in block.find("_atom_site.", query.split()):
        a, la, j, an, comp, el, alt, x, y, z, m, occ = row
        if (
            a not in selected
            or j in (".", "?")
            or el in ("H", "D")
            or m != "1"
            or float(occ) <= 0
            or alt not in (".", "A")
        ):
            continue
        i = selected[a]
        c = chains[i]
        k = int(j) - c["start"]
        if not 0 <= k < len(c["sequence"]):
            continue
        c["label_chain"] = la
        if comp in ("CAF", "PCA"):
            c.setdefault("modified", {})[str(int(j))] = comp
        key = (i, k, gemmi.cif.as_string(an))
        assert key not in keyed, (a, j, an)
        keyed[key] = [float(x), float(y), float(z)]
    return [[i, j, a, *v] for (i, j, a), v in sorted(keyed.items())]


def contacts(atoms, ng, cut=5.0, restrict=None):
    import numpy as np
    from scipy.spatial import cKDTree

    part = [[], []]
    for i, j, a, *xyz in atoms:
        if restrict is not None and (i, j) not in restrict:
            continue
        part[int(i == ng)].append((i, j, xyz))
    l, r = part
    if not l or not r:
        return set(), 0, None
    x, y = [np.array([a[2] for a in t], dtype=float) for t in part]
    cand = cKDTree(x).sparse_distance_matrix(cKDTree(y), cut, output_type="coo_matrix")
    pairs = {
        (l[i][0], l[i][1], r[j][1])
        for i, j, d in zip(cand.row, cand.col, cand.data)
        if d < cut
    }
    return (
        pairs,
        int((cand.data < 1.5).sum()),
        float(cand.data.min()) if cand.nnz else None,
    )


def curate(w):
    import gemmi
    from Bio import Align

    panel = {}
    (w / "inputs").mkdir(exist_ok=True, parents=True)
    for p, sel in PANEL.items():
        path = w / "rcsb" / (p + ".cif")
        block = gemmi.cif.read_file(str(path)).sole_block()

        def one(key):
            return gemmi.cif.as_string(block.find_value(key))

        assert one("_entry.id") == p and one("_exptl.method") == "X-RAY DIFFRACTION"
        desc = {
            i: gemmi.cif.as_string(d)
            for i, d in block.find("_entity.", ["id", "pdbx_description"])
        }
        pol = {
            chain: (i, norm(gemmi.cif.as_string(s)))
            for i, cs, s in block.find(
                "_entity_poly.",
                ["entity_id", "pdbx_strand_id", "pdbx_seq_one_letter_code_can"],
            )
            for chain in cs.split(",")
        }
        roles = (
            ["receptor", "partner"]
            if p in DIMERS
            else (["H", "L", "Ag"] if len(sel) == 3 else ["VHH", "Ag"])
        )
        cs = []
        for role, (a, start, end) in zip(roles, sel):
            i, s = pol[a]
            end = end or len(s)
            ss = s[start - 1 : end]
            assert ss and set(ss) <= set("ACDEFGHIKLMNPQRSTVWY")
            cs.append(
                dict(
                    role=role,
                    auth_chain=a,
                    entity=i,
                    name=desc[i],
                    canonical_sequence=s,
                    start=start,
                    end=end,
                    sequence=ss,
                    sha256=sha(ss),
                    length=len(ss),
                )
            )
        atoms = atoms_from_mmcif(block, cs)
        assembly = next(
            asym.split(",")
            for assembly_id, op, asym in block.find(
                "_pdbx_struct_assembly_gen.",
                ["assembly_id", "oper_expression", "asym_id_list"],
            )
            if assembly_id == "1" and op == "1"
        )
        identity_op = next(
            gemmi.cif.as_string(t)
            for i, t in block.find("_pdbx_struct_oper_list.", ["id", "type"])
            if i == "1"
        )
        assert identity_op == "identity operation" and all(
            c["label_chain"] in assembly for c in cs
        )
        for i, c in enumerate(cs):
            c["observed_ca"] = sum(ii == i and a == "CA" for ii, _, a, *_ in atoms)
            assert c["observed_ca"] > 0.7 * c["length"]
        pairs, clash, mn = contacts(atoms, len(cs) - 1)
        assert len(pairs) > 10
        release = list(block.find_values("_pdbx_audit_revision_history.revision_date"))[
            0
        ]
        panel[p] = dict(
            pdb=p,
            url=f"https://files.rcsb.org/download/{p}.cif",
            sha256=digest(path),
            release=release,
            title=one("_struct.title"),
            assembly_1=dict(op=1, type=identity_op, label_asym_ids=assembly),
            resolution_A=float(one("_refine.ls_d_res_high")),
            chains=cs,
            length=sum(c["length"] for c in cs),
            contacts=[list(t) for t in sorted(pairs)],
            n_contacts=len(pairs),
            clash_pairs=clash,
            min_A=mn,
            atoms_sha256=stable(atoms),
        )
        write(w / "xtal" / (p + ".json"), atoms)
        print(p, release, [x["length"] for x in cs], len(pairs), clash, flush=True)
    aligner = Align.PairwiseAligner(
        mode="global",
        match_score=2,
        mismatch_score=-1,
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    identity = {}
    for p, q in itertools.combinations(AB, 2):
        s, t = seqs(panel[p])[-1], seqs(panel[q])[-1]
        aln = aligner.align(s, t)[0]
        matches = sum(a == b for a, b in zip(aln[0], aln[1]))
        identity[p + "_" + q] = dict(
            matches=matches,
            alignment_columns=aln.shape[1],
            fraction=matches / aln.shape[1],
        )
    hashes = {n: make_files(w, n, f) for n, f in inputs(panel).items()}
    write(w / "panel.json", dict(crystals=panel, identity=identity, files=hashes))
    print("Max Ag sequence identity", max(t["fraction"] for t in identity.values()))


def seed_all(seed):
    import numpy as np, torch

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def device():
    import torch

    slot = os.environ["CUDA_VISIBLE_DEVICES"]
    assert slot.isdigit() and torch.cuda.device_count() == 1
    return torch.device("cuda")


class Meter:
    def __init__(self):
        import pynvml as p

        p.nvmlInit()
        self.h = p.nvmlDeviceGetHandleByIndex(int(os.environ["CUDA_VISIBLE_DEVICES"]))
        self.energy = p.nvmlDeviceGetTotalEnergyConsumption

    def start(self):
        import torch

        torch.cuda.synchronize()
        torch.cuda.reset_peak_memory_stats()
        self.a = self.energy(self.h)
        self.t = time.perf_counter_ns()

    def end(self):
        import torch

        torch.cuda.synchronize()
        dt = time.perf_counter_ns() - self.t
        b = self.energy(self.h)
        assert dt > 0 and b > self.a
        return dict(
            wall_ns=dt,
            initial_mJ=self.a,
            final_mJ=b,
            Wh=(b - self.a) / 3600000,
            peak_alloc_bytes=torch.cuda.max_memory_allocated(),
        )


def assets(paths):
    return {
        str(n): {"sha256": digest(p), "bytes": p.stat().st_size}
        for n, p in paths.items()
    }


def environment(engine, paths):
    import torch

    return dict(
        engine=engine,
        python=sys.version.split()[0],
        torch=str(torch.__version__),
        cuda=torch.version.cuda,
        hardware=torch.cuda.get_device_name(),
        capability=list(torch.cuda.get_device_capability()),
        assets=assets(paths),
    )


def qmode(mode):
    return mode.removeprefix("fused_").split("_repeat")[0].split("_rescue")[0]


def precision(mode):
    import torch

    torch.backends.cudnn.allow_tf32 = False
    torch.set_float32_matmul_precision("medium" if mode == "medium" else "highest")
    if mode == "fp32":
        assert not torch.backends.cuda.matmul.allow_tf32
    return dict(
        matmul=torch.get_float32_matmul_precision(),
        allow_tf32=bool(torch.backends.cuda.matmul.allow_tf32),
        cudnn_tf32=bool(torch.backends.cudnn.allow_tf32),
    )


def package(path, meta, atom_keys, xyz, pae, plddt, summary):
    import numpy as np

    # Preserve sample index before selecting the native top-ranked model.
    def f32(x):
        return np.asarray(x, dtype="<f4", order="C")

    xyz, pae, plddt = map(f32, (xyz, pae, plddt))
    n = sum(meta["lengths"])
    assert xyz.shape == (len(summary), len(atom_keys), 3) and pae.shape == (
        len(summary),
        n,
        n,
    )
    assert (
        np.isfinite(xyz).all() and np.isfinite(pae).all() and np.isfinite(plddt).all()
    )
    assert len({(i, j) for i, j, a in atom_keys if a == "CA"}) == n
    assert len(set(map(tuple, atom_keys))) == len(atom_keys)
    for i, s in enumerate(summary):
        s.update(
            sample=i,
            xyz_sha256=sha(xyz[i].tobytes()),
            pae_sha256=sha(pae[i].tobytes()),
            plddt_sha256=sha(plddt[i].tobytes()),
        )
    meta.update(samples=summary, atom_keys_sha256=stable(atom_keys))
    path.parent.mkdir(exist_ok=True, parents=True)
    np.savez(
        path.with_suffix(".npz"),
        xyz=xyz,
        pae=pae,
        plddt=plddt,
        atom_keys=np.array(dumps(atom_keys)),
    )
    write(path.with_suffix(".json"), meta)
    print(
        path.stem,
        meta["mode"],
        meta["seed"],
        [round(s["iptm"], 5) for s in summary],
        round(meta["meter"]["wall_ns"] / 1e9, 3),
        flush=True,
    )


def tensor_digest(x):
    import torch

    return sha(x.detach().contiguous().view(torch.uint8).cpu().numpy().tobytes())


def tensors_info(feats):
    import torch

    return {
        k: dict(
            shape=list(v.shape), dtype=str(v.dtype), sha256=tensor_digest(v.reshape(-1))
        )
        for k, v in feats.items()
        if torch.is_tensor(v)
    }


def rng():
    import torch

    return [
        tensor_digest(torch.get_rng_state()),
        tensor_digest(torch.cuda.get_rng_state()),
    ]


def boltz_data(w, names, cache):
    import boltz.main as bm
    from boltz.data.module.inferencev2 import Boltz2InferenceDataModule

    d = w / "boltz_prep"
    d.mkdir(exist_ok=True)
    p = d / "processed"
    bm.process_inputs(
        data=[w / "inputs" / (n + ".yaml") for n in names],
        out_dir=d,
        ccd_path=cache / "ccd.pkl",
        mol_dir=cache / "mols",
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
        mol_dir=cache / "mols",
        num_workers=0,
        constraints_dir=p / "constraints",
        template_dir=p / "templates",
        extra_mols_dir=p / "mols",
    )
    dataset = ds.predict_dataloader().dataset
    index = {r.id: i for i, r in enumerate(manifest.records)}
    assert set(index) == set(names)
    return ds, dataset, index


def boltz_model(cache, args):
    import boltz.main as bm

    opt = dict(
        recycling_steps=args.cycles or 3,
        sampling_steps=args.steps,
        diffusion_samples=args.samples,
        max_parallel_samples=args.samples,
        write_confidence_summary=True,
        write_full_pae=True,
        write_full_pde=False,
    )
    model = bm.Boltz2.load_from_checkpoint(
        cache / "boltz2_conf.ckpt",
        strict=True,
        predict_args=opt,
        map_location="cpu",
        diffusion_process_args=asdict(bm.Boltz2DiffusionParams()),
        ema=False,
        use_kernels=False,
        pairformer_args=asdict(bm.PairformerArgsV2()),
        msa_args=asdict(bm.MSAModuleArgs()),
        steering_args=asdict(bm.BoltzSteeringParams()),
    )
    return model.eval().cuda(), opt


def qlinear(torch, layer):
    # Dynamic, per-tensor E4M3 weights and activations. No floating-point emulation.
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
                    x,
                    self.w.t(),
                    scale_a=sx,
                    scale_b=self.sw,
                    out_dtype=torch.bfloat16,
                    use_fast_accum=False,
                )
            return out[:rows].view(*shape[:-1], self.w.shape[0])

    return ScaledLinear()


def convert(model, mode):
    import torch

    trunk = model.pairformer_module
    selected = [
        (n, v)
        for n, v in trunk.named_modules()
        if isinstance(v, torch.nn.Linear)
        and v.bias is None
        and v.in_features % 32 == 0
        and v.out_features % 16 == 0
        and ".transition_" in n
    ]
    info = {
        "linears": len(selected),
        "parameters": sum(v.weight.numel() for _, v in selected),
        "names_sha256": stable([n for n, v in selected]),
    }
    assert len(selected) > 0
    modules = []
    for n, v in selected:
        if mode == "fp8":
            m = qlinear(torch, v)
            modules.append(m)
            trunk.set_submodule(n, m)
        elif mode == "int4":
            x = v.weight.detach().view(-1, 32)
            step = x.abs().amax(-1, keepdim=True).clamp_min(1e-12) / 7
            x.copy_((x / step).round().clamp(-7, 7) * step)
    return info, modules


def make_keys_boltz(w, n, lens):
    from boltz.data.types import StructureV2

    t = StructureV2.load(
        w / "boltz_prep/processed/structures" / (n + ".npz")
    ).remove_invalid_chains()
    keys = []
    for i, c in enumerate(t.chains):
        assert int(c["res_num"]) == lens[i]
        for j in range(lens[i]):
            r = t.residues[c["res_idx"] + j]
            for a in t.atoms[r["atom_idx"] : r["atom_idx"] + r["atom_num"]]:
                keys.append([i, j, str(a["name"]).strip()])
    return keys


def to_np(v):
    return v.detach().float().cpu().numpy()


def boltz_run(args, w, names, fixtures, out):
    import torch
    from boltz.data.module.inferencev2 import collate

    dev = device()
    meter = Meter()
    cache = Path(os.environ["BOLTZ_CACHE"])
    env = environment(
        "Boltz-" + version("boltz"), {"boltz2_conf.ckpt": cache / "boltz2_conf.ckpt"}
    )
    ds, dataset, index = boltz_data(w, list(fixtures), cache)
    mode = qmode(args.mode)
    policy = precision(mode)
    seed_all(args.seed)
    model, opt = boltz_model(cache, args)
    info, modules = convert(model, mode)
    env.update(
        quant_scope=info,
        precision=policy,
        options=opt,
        use_kernels=False,
        autocast=mode != "fp32",
    )
    # This untimed warm-up is discarded. Re-seed before each measured model call.
    warm = ds.transfer_batch_to_device(collate([dataset[index["1VFB"]]]), dev, 0)
    model.predict_args["sampling_steps"] = 8
    probe = dtype_probe(model, modules)
    with (
        torch.inference_mode(),
        torch.autocast("cuda", enabled=mode != "fp32", dtype=torch.bfloat16),
    ):
        z = model.predict_step(warm, 0)
    assert not z["exception"]
    env["warmup_forward_types"] = probe()
    torch.cuda.synchronize()
    del z, warm
    model.predict_args["sampling_steps"] = args.steps
    opt["sampling_steps"] = args.steps
    env["warmup"] = "1VFB, 8 steps, discarded"
    write(out / "env.json", env)
    for n in names:
        path = out / n
        if path.with_suffix(".json").exists():
            continue
        lens = list(map(len, seqs(fixtures[n])))
        keys = make_keys_boltz(w, n, lens)
        seed_all(args.seed)
        feat = collate([dataset[index[n]]])
        assert feat["record"][0].id == n
        fh = stable(tensors_info(feat))
        batch = ds.transfer_batch_to_device(feat, dev, 0)
        seed_all(args.seed)
        before = rng()
        nc = sum(m.calls for m in modules)
        meter.start()
        with (
            torch.inference_mode(),
            torch.autocast("cuda", enabled=mode != "fp32", dtype=torch.bfloat16),
        ):
            pred = model.predict_step(batch, 0)
        meterdata = meter.end()
        after = rng()
        calls = sum(m.calls for m in modules) - nc
        assert not pred["exception"] and (mode != "fp8" or calls > 0)
        scores = []
        for i in range(args.samples):
            s = {
                k: float(pred[k][i])
                for k in ("iptm", "ptm", "complex_plddt", "confidence_score")
            }
            s.update(
                rank_score=s["confidence_score"],
                plddt=100 * s["complex_plddt"],
                pair_iptm=[
                    [float(pred["pair_chains_iptm"][j][k][i]) for k in range(len(lens))]
                    for j in range(len(lens))
                ],
            )
            scores.append(s)
        meta = dict(
            name=n,
            engine="boltz",
            mode=args.mode,
            seed=args.seed,
            lengths=lens,
            feature_sha256=fh,
            rng_start=before,
            rng_end=after,
            meter=meterdata,
            fp8_calls=calls,
        )
        package(
            path,
            meta,
            keys,
            to_np(pred["coords"][:, pred["masks"][0].bool()]),
            to_np(pred["pae"]),
            to_np(pred["plddt"]),
            scores,
        )
        del batch, feat, pred


def protenix_config(args, w, n, out):
    import copy
    from runner import inference as inf

    base = copy.deepcopy(
        {**inf.configs_base, "data": inf.data_configs, **inf.inference_configs}
    )

    def update(x, y):
        for k, v in y.items():
            if isinstance(v, dict) and isinstance(x.get(k), dict):
                update(x[k], v)
            else:
                x[k] = v

    update(base, inf.model_configs[base["model_name"]])
    cfg = inf.parse_configs(
        configs=base,
        arg_str=f"--input_json_path {w / 'inputs' / (n + '.json')} --dump_dir {out / 'scratch'} --use_msa false --use_template false --use_rna_msa false --num_workers 0 --model.N_cycle {args.cycles or 10} --sample_diffusion.N_step {args.steps} --sample_diffusion.N_sample {args.samples} --need_atom_confidence true",
        fill_required_with_null=True,
    )
    cfg = inf.update_gpu_compatible_configs(cfg)
    mode = qmode(args.mode)
    assert mode in ("default", "det", "fp32", "bf16", "medium")
    cfg.deterministic = mode in ("det", "fp32", "bf16", "medium")
    if mode in ("fp32", "bf16", "medium"):
        cfg.triangle_attention = cfg.triangle_multiplicative = "torch"
        cfg.enable_tf32 = False
        cfg.dtype = "fp32" if mode == "fp32" else "bf16"
    return cfg


def protenix_run(args, w, names, fixtures, out):
    fused = args.mode.startswith("fused_")
    os.environ["LAYERNORM_TYPE"] = "fast_layernorm" if fused else "torch"
    if fused:
        import importlib.util

        spec = importlib.util.find_spec("protenix")
        assert Path(spec.origin).resolve().is_relative_to(w / "fused"), (
            "Use the isolated build"
        )
    if qmode(args.mode) in ("det", "fp32", "bf16", "medium"):
        os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
    import torch
    from runner import inference as inf

    device()
    meter = Meter()
    cfg = protenix_config(args, w, names[0], out)
    inf.seed_everything(args.seed, cfg.deterministic)
    runner = inf.InferenceRunner(cfg)
    policy = None
    if qmode(args.mode) in ("fp32", "bf16", "medium"):
        policy = precision(qmode(args.mode))
    files = {
        p.name: p
        for p in (Path(os.environ["PROTENIX_ROOT_DIR"]) / "common").glob("*")
        if p.is_file()
    }
    ckpt = Path(cfg.load_checkpoint_dir) / (cfg.model_name + ".pt")
    files[ckpt.name] = ckpt
    if fused:
        import fast_layer_norm_cuda_v2 as kernel

        folder = Path(kernel.__file__).resolve().parent
        assert folder.is_relative_to(w / "fused")
        files.update(
            {
                p.name: p
                for p in [
                    Path(kernel.__file__),
                    folder / "torch_ext_compile.py",
                    *sorted((folder / "kernel").glob("*")),
                ]
                if p.is_file()
            }
        )
    env = environment("Protenix-" + version("protenix"), files)
    env.update(
        model_name=cfg.model_name,
        packages={
            x: version(x)
            for x in (
                "numpy",
                "fair-esm",
                "rdkit",
                "biotite",
                "cuequivariance",
                "cuequivariance-torch",
                "cuequivariance-ops-torch-cu12",
            )
        },
        cycles=cfg.model.N_cycle,
        steps=cfg.sample_diffusion.N_step,
        samples=cfg.sample_diffusion.N_sample,
        ac=cfg.dtype,
        tf32=torch.backends.cuda.matmul.allow_tf32,
        layernorm=os.environ["LAYERNORM_TYPE"],
        triangle=[cfg.triangle_attention, cfg.triangle_multiplicative],
        mc_dropout_apply_rate=cfg.mc_dropout_apply_rate,
        policy=policy,
        deterministic=torch.are_deterministic_algorithms_enabled(),
        cudnn_det=torch.backends.cudnn.deterministic,
        warmup="1VFB, 8 steps, discarded",
    )
    write(out / "env.json", env)

    def prepare(n):
        cfg.input_json_path = str(w / "inputs" / (n + ".json"))
        inf.seed_everything(args.seed, cfg.deterministic)
        loader = inf.get_inference_dataloader(configs=cfg)
        data, aa, error = next(iter(loader))[0]
        if error:
            raise ValueError(error)
        assert n == data["sample_name"] and data["N_token"].item() == sum(
            map(len, seqs(fixtures[n]))
        )
        runner.update_model_configs(
            inf.update_inference_configs(cfg, data["N_token"].item())
        )
        return data, aa

    cfg.sample_diffusion.N_step = 8
    warm, _ = prepare("1VFB")
    observed = {}

    def observe_dtype(module, xs):
        observed.update(
            autocast=torch.is_autocast_enabled("cuda"),
            parameter_dtype=str(next(module.parameters()).dtype),
            autocast_dtype=str(torch.get_autocast_dtype("cuda")),
            matmul=torch.get_float32_matmul_precision(),
            tf32=torch.backends.cuda.matmul.allow_tf32,
            cudnn_tf32=torch.backends.cudnn.allow_tf32,
        )

    linear_types = {}

    def record_linear(module, xs, value):
        dtype = str(value.dtype)
        linear_types[dtype] = linear_types.get(dtype, 0) + 1

    handle = runner.model.register_forward_pre_hook(observe_dtype)
    probes = (
        [
            module.register_forward_hook(record_linear)
            for module in runner.model.modules()
            if isinstance(module, torch.nn.Linear)
        ]
        if policy
        else []
    )
    z = runner.predict(warm)
    handle.remove()
    for h in probes:
        h.remove()
    observed["linear_output_dtypes"] = linear_types
    env.update(forward_probe=observed)
    write(out / "env.json", env)
    if cfg.dtype == "fp32":
        assert (
            not observed["autocast"] or observed["autocast_dtype"] == "torch.float32"
        ), observed
        assert set(linear_types) == {"torch.float32"}, observed
    else:
        assert (
            observed["autocast"] and observed["autocast_dtype"] == "torch.bfloat16"
        ), observed
    if policy is not None:
        assert not observed["tf32"] and not observed["cudnn_tf32"]
    torch.cuda.synchronize()
    del z, warm
    cfg.sample_diffusion.N_step = args.steps
    for n in names:
        path = out / n
        if path.with_suffix(".json").exists():
            continue
        data, aa = prepare(n)
        lens = list(map(len, seqs(fixtures[n])))
        fh = stable(tensors_info(data["input_feature_dict"]))
        ch = list(dict.fromkeys(map(str, aa.chain_id)))
        assert len(ch) == len(lens)
        keys = [
            (ch.index(str(c)), int(r) - 1, str(a))
            for c, r, a in zip(aa.chain_id, aa.res_id, aa.atom_name)
        ]
        assert all(0 <= j < lens[i] for i, j, a in keys)
        before = rng()
        meter.start()
        pred = runner.predict(data)
        pred["coordinate"] = inf.fix_cterminal_carboxyl_oxygens(pred["coordinate"], aa)
        md = meter.end()
        after = rng()
        scores = []
        for s in pred["summary_confidence"]:
            score = {
                k: float(s[k])
                for k in ("iptm", "ptm", "plddt", "ranking_score", "has_clash")
            }
            score.update(
                rank_score=score["ranking_score"],
                pair_iptm=to_np(s["chain_pair_iptm"]).tolist(),
            )
            scores.append(score)
        assert len(scores) == args.samples
        meta = dict(
            name=n,
            engine=args.action,
            mode=args.mode,
            seed=args.seed,
            lengths=lens,
            feature_sha256=fh,
            rng_start=before,
            rng_end=after,
            meter=md,
        )

        def stack(k, values):
            return to_np(torch.stack([s[k] for s in values]))

        package(
            path,
            meta,
            keys,
            to_np(pred["coordinate"]),
            stack("token_pair_pae", pred["full_data"]),
            stack("atom_plddt", pred["full_data"]),
            scores,
        )
        del pred, data, aa


def cif_coords(fp, seq):
    import gemmi

    b = gemmi.cif.read_file(str(fp)).sole_block()
    ids = {}
    keys = []
    xyz = []
    for c, j, a, res, el, x, y, z in b.find(
        "_atom_site.",
        "label_asym_id label_seq_id label_atom_id label_comp_id type_symbol Cartn_x Cartn_y Cartn_z".split(),
    ):
        if el in ("H", "D"):
            continue
        i = ids.setdefault(c, len(ids))
        j = int(j) - 1
        assert (
            0 <= j < len(seq[i])
            and gemmi.find_tabulated_residue(res).one_letter_code == seq[i][j]
        ), (i, j, res)
        keys.append((i, j, a))
        xyz.append((float(x), float(y), float(z)))
    assert len(ids) == len(seq)
    return keys, xyz


def chai_run(args, w, names, fixtures, out):
    import torch
    from chai_lab import chai1

    dev = device()
    meter = Meter()
    root = Path(os.environ["CHAI_DOWNLOADS_DIR"])
    files = {
        p.relative_to(root).as_posix(): p
        for p in root.rglob("*")
        if p.suffix in (".pt", ".apkl")
    }
    env = environment("Chai-" + version("chai_lab"), files)
    opt = dict(
        use_esm_embeddings=True,
        use_msa_server=False,
        use_templates_server=False,
        num_trunk_recycles=args.cycles or 3,
        num_diffn_timesteps=args.steps,
        num_diffn_samples=args.samples,
        seed=args.seed,
        device=str(dev),
        low_memory=False,
    )
    env.update(
        options=opt, scope="run_inference including ESM, loading and file output"
    )
    write(out / "env.json", env)
    chai1.plot_msa = lambda **kw: None
    for n in names:
        path = out / n
        if path.with_suffix(".json").exists():
            continue
        seq = seqs(fixtures[n])
        f = w / "inputs" / (n + ".fasta")
        seed_all(args.seed)
        before = rng()
        meter.start()
        cand = chai1.run_inference(fasta_file=f, output_dir=out / "outputs" / n, **opt)
        md = meter.end()
        after = rng()
        assert len(cand.cif_paths) == args.samples
        scores = []
        xyz = []
        for j, (p, s) in enumerate(zip(cand.cif_paths, cand.ranking_data)):
            keys0, points = cif_coords(p, seq)
            if not xyz:
                keys = keys0
            assert keys0 == keys
            xyz.append(points)
            pt = s.ptm_scores
            scores.append(
                dict(
                    iptm=float(pt.interface_ptm.item()),
                    ptm=float(pt.complex_ptm.item()),
                    rank_score=float(s.aggregate_score.item()),
                    plddt=float(cand.plddt[j].float().mean() * 100),
                    pair_iptm=to_np(pt.per_chain_pair_iptm)
                    .reshape(len(seq), len(seq))
                    .tolist(),
                    has_clash=bool(s.clash_scores.has_inter_chain_clashes.item()),
                    cif_sha256=digest(p),
                )
            )
        meta = dict(
            name=n,
            engine=args.action,
            mode=args.mode,
            seed=args.seed,
            lengths=list(map(len, seq)),
            input_sha256=digest(f),
            rng_start=before,
            rng_end=after,
            meter=md,
        )
        package(path, meta, keys, xyz, to_np(cand.pae), to_np(cand.plddt), scores)
        del cand
        torch.cuda.empty_cache()


BACKBONE = ("N", "CA", "C", "O")
EPS = 0.25


def dockq(fnat, i, l):
    if fnat is None or i is None or l is None:
        return None
    return (fnat + 1 / (1 + (i / 1.5) ** 2) + 1 / (1 + (l / 8.5) ** 2)) / 3


def geom(atoms, ng):
    pairs, clash, mn = contacts(atoms, ng)
    interface = contacts(atoms, ng, 10.0)[0]
    mask = {(i, j) for i, j, k in interface} | {(ng, k) for i, j, k in interface}
    bb = {(i, j, a): row for i, j, a, *row in atoms if a in BACKBONE}
    sizes = [
        len({(i, j) for i, j, a, *_ in atoms if (i == ng) == part})
        for part in (False, True)
    ]
    return dict(
        ng=ng,
        ct=pairs,
        bb=bb,
        iface=mask,
        clash=clash,
        nearest=mn,
        rec=int(sizes[1] >= sizes[0]),
    )


def fit_rms(m, r, fit, measure):
    import numpy as np

    if len(fit) < 3 or len(measure) < 1:
        return None

    def arr(d, idx):
        return np.asarray([d[k] for k in idx], dtype=np.float64)

    a, b = arr(m, fit), arr(r, fit)
    x, y = a.mean(0), b.mean(0)
    u, _, v = np.linalg.svd((a - x).T @ (b - y))
    if np.linalg.det(u @ v) < 0:
        u[:, -1] *= -1
    delta = (arr(m, measure) - x) @ (u @ v) + y - arr(r, measure)
    return float(np.sqrt(np.mean(np.sum(delta * delta, axis=1))))


def quality(sample, ref):
    assert sample["ng"] == ref["ng"]
    x, y = sample["bb"], ref["bb"]
    idx = sorted(x.keys() & y.keys())
    ir = [k for k in idx if k[:2] in ref["iface"]]
    r = [k for k in idx if (k[0] == ref["ng"]) == bool(ref["rec"])]
    l = [k for k in idx if (k[0] == ref["ng"]) != bool(ref["rec"])]
    i = fit_rms(x, y, ir, ir)
    lr = fit_rms(x, y, r, l)
    ct = ref["ct"]
    keep = len(ct & sample["ct"])
    f = keep / len(ct) if ct else None
    by_chain = [[k for k in idx if k[0] == i] for i in range(ref["ng"] + 1)]
    return dict(
        native=len(ct),
        kept=keep,
        fnat=f,
        iRMSD_A=i,
        LRMSD_A=lr,
        DockQ=dockq(f, i, lr),
        n_interface_atoms=len(ir),
        n_fit=len(r),
        n_ligand=len(l),
        chain_backbone_rmsd_A=[fit_rms(x, y, z, z) for z in by_chain],
    )


def ip_sae(pae, lens):
    """Dunbrack version 4, protein d0res, strict PAE <10. Exclude intra-Fv scores from maximum."""
    import numpy as np

    x = np.asarray(pae, dtype=float)
    c = [0, *itertools.accumulate(lens)]
    detail = {}
    for a, b in itertools.permutations(range(len(lens)), 2):
        p = x[c[a] : c[a + 1], c[b] : c[b + 1]]
        valid = p < 10
        n = valid.sum(axis=1)
        d = np.maximum(1.0, 1.24 * (np.maximum(n, 26) - 15.0) ** (1 / 3) - 1.8)
        row = (valid / (1 + (p / d[:, None]) ** 2)).sum(axis=1) / np.maximum(n, 1)
        ix = int(row.argmax())
        label = "ABC"[a] + "ABC"[b]
        detail[label] = dict(
            score=float(row[ix]),
            n=int(n[ix]),
            index=ix,
            pairs=int(n.sum()),
            winning_pae=p[ix, valid[ix]].tolist(),
        )
    return max(
        v["score"] for k, v in detail.items() if "ABC"[len(lens) - 1] in k
    ), detail


def predicted(keys, coords):
    return [[*k, *x] for k, x in zip(keys, coords.tolist(), strict=True)]


def read_case(path):
    import numpy as np

    rec = read(path.with_suffix(".json"))
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as z:
        keys = json.loads(z["atom_keys"].item())
        assert stable(keys) == rec["atom_keys_sha256"]
        xyz, pae, pl = [z[k] for k in ("xyz", "pae", "plddt")]
    for j, s in enumerate(rec["samples"]):
        for a, x in zip(("xyz", "pae", "plddt"), (xyz, pae, pl)):
            assert sha(x[j].tobytes()) == s[a + "_sha256"]
    return rec, keys, xyz, pae, pl


def ordered(scores):
    return sorted(range(len(scores)), key=lambda j: (-scores[j]["rank_score"], j))


def agreement(a, b):
    return len(a & b) / len(a | b) if a | b else 1.0


def risk(scores, pairs, clash):
    i, j = ordered(scores)[:2]
    return dict(
        margin=scores[i]["rank_score"] - scores[j]["rank_score"],
        disagreement=1
        - st.mean(agreement(a, b) for a, b in itertools.combinations(pairs, 2)),
        top_iptm=scores[i]["iptm"],
        top_clash=clash[i],
        top_contacts=len(pairs[i]),
        top=i,
    )


def alert(policy, r):
    tiny = r["margin"] < 0.01
    diffuse = r["disagreement"] > 0.90
    flags = dict(
        direct=False,
        reference=False,
        margin=tiny,
        variance=diffuse,
        screen=diffuse and r["top_iptm"] >= 0.70,
        union=tiny or diffuse or r["top_contacts"] < 10 or r["top_clash"] > 0,
        cautious=r["margin"] < 0.03
        or r["disagreement"] > 0.75
        or r["top_contacts"] < 10
        or r["top_clash"] > 0,
    )
    return flags[policy]


def violates(a, b):
    return abs(a["DockQ"] - b["DockQ"]) > EPS or (b["kept"] > 0 and a["kept"] == 0)


def violates_panel(vals, ref, tops):
    return any(violates(x, y) for x, y in zip(vals, ref, strict=True)) or violates(
        vals[tops[0]], ref[tops[1]]
    )


LIVE = (
    "reference",
    "fp8_direct",
    "fp8_margin",
    "fp8_variance",
    "fp8_screen",
    "fp8_union",
    "fp8_cautious",
    "fp8_witness",
    "bf16_direct",
    "bf16_screen",
    "bf16_union",
    "bf16_witness",
    "medium_direct",
    "medium_variance",
    "medium_screen",
    "medium_witness",
)
# The screen rule was explored after looking at the first seed. Check it unchanged on a second seed.
LIVE_REPEAT = tuple(
    m for m in LIVE if m == "reference" or m.endswith(("_direct", "_screen"))
)


def live_run(args, w, names, fixtures, out):
    """Timed policies. Only the explicitly marked witness accesses cached reference quality."""
    import torch
    import numpy as np
    from boltz.data.module.inferencev2 import collate

    assert args.seed in (SEED, SEED + 1) and args.samples == SAMPLES
    assert args.mode in (LIVE if args.seed == SEED else LIVE_REPEAT)
    fast, policy = args.mode.split("_") if "_" in args.mode else ("fp32", "reference")
    dev = device()
    meter = Meter()
    cache = Path(os.environ["BOLTZ_CACHE"])
    ds, dataset, index = boltz_data(w, list(fixtures), cache)
    env = environment(
        "Boltz-" + version("boltz"), {"boltz2_conf.ckpt": cache / "boltz2_conf.ckpt"}
    )
    env.update(
        precision=precision(fast),
        rescue_precision=dict(matmul="highest", allow_tf32=False, cudnn_tf32=False),
        policy=policy,
        first=fast,
        reference_aided=policy == "witness",
        eps=EPS,
    )
    models = {}
    ctr = {}

    def forward(batch, mode):
        with (
            torch.inference_mode(),
            torch.autocast("cuda", enabled=mode != "fp32", dtype=torch.bfloat16),
        ):
            pred = models[mode].predict_step(batch, 0)
        assert not pred["exception"]
        return pred

    for mode in dict.fromkeys([fast, "fp32"]):
        precision(mode)
        seed_all(args.seed)
        model, opt = boltz_model(cache, args)
        scope, ctr[mode] = convert(model, mode)
        if mode == fast:
            info = scope
        models[mode] = model
        warm = ds.transfer_batch_to_device(collate([dataset[index["1VFB"]]]), dev, 0)
        model.predict_args["sampling_steps"] = 8
        probe = dtype_probe(model, ctr[mode])
        tmp = forward(warm, mode)
        env.setdefault("warmup_forward_types", {})[mode] = probe()
        torch.cuda.synchronize()
        del tmp, warm
        model.predict_args["sampling_steps"] = args.steps
    env.update(
        quant_scope=info,
        warmup="1VFB, 8 steps per resident model, discarded",
        options=models[fast].predict_args,
    )
    write(out / "env.json", env)
    for n in names:
        dest = out / n
        if dest.with_suffix(".json").exists():
            continue
        lengths = list(map(len, seqs(fixtures[n])))
        ng = len(lengths) - 1
        keys = make_keys_boltz(w, n, lengths)
        seed_all(args.seed)
        f = collate([dataset[index[n]]])
        fh = stable(tensors_info(f))
        assert f["record"][0].id == n
        if policy == "witness":
            # Public panel regression only. This pre-existing compact witness is unavailable on novel targets.
            crystal = geom(read(w / "xtal" / (n + ".json")), ng)
            ref, ref_keys, ref_xyz, _, _ = read_case(
                w / "runs" / "boltz" / f"fp32_{args.seed}" / n
            )
            assert ref_keys == keys and ref["feature_sha256"] == fh
            ref_q = [quality(geom(predicted(keys, x), ng), crystal) for x in ref_xyz]
            ref_top = ordered(ref["samples"])[0]
            witness_sha = stable([ref_q, ref_top])

        def call(mode, batch):
            settings = precision(mode)
            seed_all(args.seed)
            before = rng()
            c = sum(m.calls for m in ctr[mode])
            t = time.perf_counter_ns()
            pred = forward(batch, mode)
            torch.cuda.synchronize()
            elapsed = time.perf_counter_ns() - t
            after = rng()
            calls = sum(m.calls for m in ctr[mode]) - c
            assert mode != "fp8" or calls > 0
            result = []
            for j in range(args.samples):
                s = {
                    k: float(pred[k][j])
                    for k in ("iptm", "ptm", "complex_plddt", "confidence_score")
                }
                s.update(
                    rank_score=s["confidence_score"],
                    plddt=100 * s["complex_plddt"],
                    pair_iptm=[
                        [
                            float(pred["pair_chains_iptm"][a][b][j])
                            for b in range(ng + 1)
                        ]
                        for a in range(ng + 1)
                    ],
                )
                result.append(s)
            arr = [
                to_np(pred["coords"][:, pred["masks"][0].bool()]),
                to_np(pred["pae"]),
                to_np(pred["plddt"]),
            ]
            assert all(np.isfinite(v).all() for v in arr)
            audit = dict(
                mode=mode,
                numerical_settings=settings,
                rng_start=before,
                rng_end=after,
                fp8_calls=calls,
                infer_ns=elapsed,
            )
            return arr, result, audit

        def check(arr, scores):
            if policy in ("direct", "reference"):
                return None, False
            if policy == "witness":
                vals = [quality(geom(predicted(keys, x), ng), crystal) for x in arr[0]]
                return dict(
                    witness_sha256=witness_sha,
                    qualities=vals,
                    baseline=ref_q,
                    reference_top=ref_top,
                ), violates_panel(vals, ref_q, (ordered(scores)[0], ref_top))
            c = [contacts(predicted(keys, x), ng) for x in arr[0]]
            r = risk(scores, [x[0] for x in c], [x[1] for x in c])
            return r, alert(policy, r)

        meter.start()
        batch = ds.transfer_batch_to_device(f, dev, 0)
        first = call(fast, batch)
        t = time.perf_counter_ns()
        probes, flag = check(*first[:2])
        guard = time.perf_counter_ns() - t
        replay = None
        post = None
        if flag:
            replay = call("fp32", batch)
            assert (
                replay[2]["rng_start"] == first[2]["rng_start"]
                and replay[2]["rng_end"] == first[2]["rng_end"]
            )
            t = time.perf_counter_ns()
            post, post_alert = check(*replay[:2])
            guard += time.perf_counter_ns() - t
            if policy == "witness":
                assert not post_alert
        meterdata = meter.end()
        for trial, path, label in (
            [(first, out / "first" / n, "first"), (replay, dest, "rescue")]
            if flag
            else [(first, dest, "first")]
        ):
            arr, scores, audit = trial
            meta = dict(
                name=n,
                engine="live",
                policy=args.mode,
                seed=args.seed,
                lengths=lengths,
                feature_sha256=fh,
                meter=meterdata,
                probe=probes,
                post=post,
                flagged=flag,
                guard_ns=guard,
                label=label,
                **audit,
            )
            package(path, meta, keys, *arr, scores)
        del f, batch, first, replay


IPSAE_SHA = "10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27"


def pdbtext(atoms, seq, join, mask=None):
    from Bio.Data.PDBData import protein_letters_1to3

    lines = []
    ordered_xyz = []
    for i, j, a, *xyz in sorted(atoms):
        if mask is not None and (i, j) not in mask:
            continue
        chain = "ABC"[i] if not join else ("B" if i == len(seq) - 1 else "A")
        number = j + 1 + (sum(map(len, seq[:i])) if join and chain == "A" else 0)
        aa = protein_letters_1to3[seq[i][j]]
        tag = (" " + a)[:4]
        lines.append(
            f"ATOM  {len(lines) + 1:5} {tag:<4s} {aa:>3s} {chain}{number:4d}    "
            + "".join(f"{v:8.3f}" for v in xyz)
            + f"  1.00 75.00          {a[0]:>2}"
        )
        ordered_xyz.append(xyz)
    return "\n".join(lines + ["END", ""]), ordered_xyz


def dockq_check(folder, seq, ref, x):
    from DockQ import DockQ as dq
    import numpy as np

    mask = {(i, j) for i, j, *_ in ref}

    def load(a, k):
        p = folder / (k + ".pdb")
        txt, points = pdbtext(a, seq, True, mask)
        p.write_text(txt)
        m = dq.load_PDB(str(p))
        for atom, v in zip(m.get_atoms(), points, strict=True):
            assert np.max(np.abs(atom.coord - v)) < 0.001
            atom.set_coord(np.asarray(v, dtype=np.float32))
        return m["A"], m["B"]

    r = load(ref, "reference")
    model = load(x, "model")
    val = dq.run_on_chains(model, r, no_align=True, small_molecule=False)
    for f in vars(dq).values():
        if hasattr(f, "cache_clear"):
            f.cache_clear()
    return {k: float(val[k]) for k in ("DockQ", "fnat", "iRMSD", "LRMSD")}


def crosscheck(args, w):
    import numpy as np
    from DockQ import DockQ as dq

    script = w / "src/ipsae.py"
    assert digest(script) == IPSAE_SHA and version("DockQ") == "2.1.3"
    panel = read(w / "panel.json")
    fixtures = inputs(panel["crystals"])
    src = w / args.stage / args.engine / (args.mode + "_" + str(args.seed))
    dest = w / "cross" / args.engine / src.name
    dest.mkdir(exist_ok=True, parents=True)
    write(
        dest / "versions.json",
        dict(
            DockQ=version("DockQ"),
            DockQ_sha256=digest(Path(dq.__file__)),
            ipsae_sha256=digest(script),
            numpy=np.__version__,
            bio=version("biopython"),
            python=sys.version.split()[0],
        ),
    )
    names = (
        list(fixtures)
        if args.group == "all"
        else (
            list(PANEL)
            if args.group == "precision"
            else (
                list(fixtures)[:30] if args.group == "pairs" else args.group.split(",")
            )
        )
    )
    for n in names:
        case = fixtures[n]
        seq = seqs(case)
        rec, keys, xyz, pae, pl = read_case(src / n)
        j = ordered(rec["samples"])[0]
        folder = dest / n
        folder.mkdir(exist_ok=True)
        x = predicted(keys, xyz[j])
        text, _ = pdbtext(x, seq, False)
        (folder / "trial.pdb").write_text(text)
        np.savez(folder / "pae_trial.npz", pae=pae[j])
        proc = subprocess.run(
            [sys.executable, str(script), "pae_trial.npz", "trial.pdb", "10", "15"],
            cwd=folder,
            capture_output=True,
        )
        assert proc.returncode == 0, proc.stderr[-600:]
        data = (folder / "trial_10_15.txt").read_text()
        native = {
            r[0] + r[1]: float(r[5])
            for r in map(str.split, data.splitlines())
            if len(r) > 5 and r[4] == "asym"
        }
        ipsae, d = ip_sae(pae[j], rec["lengths"])
        assert native.keys() == d.keys(), (n, data[:650])
        delta = max(abs(s - d[k]["score"]) for k, s in native.items())
        assert delta < 0.000002, (n, delta)
        check = dict(
            name=n,
            sample=j,
            xyz_sha256=rec["samples"][j]["xyz_sha256"],
            pae_sha256=rec["samples"][j]["pae_sha256"],
            official_ipSAE=native,
            max_abs_error=delta,
            ipsae_exit=proc.returncode,
            ipsae_output_sha256=sha(data),
            pdb_sha256=sha(text),
        )
        if case["cognate"]:
            ref = read(w / "xtal" / (n + ".json"))
            obs = dockq_check(folder, seq, ref, x)
            check["official"] = obs
            ng = len(seq) - 1
            q = quality(geom(x, ng), geom(ref, ng))
            check["abs_errors"] = {
                k: abs(v - q[k if k in q else k + "_A"]) for k, v in obs.items()
            }
            assert max(check["abs_errors"].values()) < 0.0001, (n, check["abs_errors"])
        write(dest / (n + ".json"), check)
        print(n, round(delta, 8), check.get("abs_errors", {}).get("DockQ"), flush=True)


def ofquery(n, f):
    return dict(
        query_name=n,
        chains=[
            dict(molecule_type="protein", chain_ids=[c], sequence=s)
            for c, s in zip("ABC", seqs(f))
        ],
        use_msas=False,
        use_paired_msas=False,
        use_main_msas=False,
    )


def openfold_run(args, w, names, fixtures, out):
    import torch, numpy as np
    from openfold3.run_openfold import _configure_torch_backend

    _configure_torch_backend()
    from openfold3.entry_points.experiment_runner import InferenceExperimentRunner
    from openfold3.entry_points.validator import InferenceExperimentConfig
    from openfold3.projects.of3_all_atom.config.inference_query_format import (
        InferenceQuerySet,
    )
    from openfold3.core.runners.writer import _take_sample_dim, _take_batch_dim

    device()
    meter = Meter()
    mode = qmode(args.mode)
    seed_all(args.seed)
    ckpt = Path(os.environ["OPENFOLD_CACHE"]) / "of3-ob-2025-06-30-174k.pt"
    ac = "32-true" if mode == "fp32" else "bf16-mixed"
    shared = dict(
        num_recycles=args.cycles or 3,
        diffusion=dict(
            no_full_rollout_steps=args.steps, no_full_rollout_samples=args.samples
        ),
    )
    opt = dict(
        inference_ckpt_path=ckpt,
        experiment_settings=dict(
            seeds=[args.seed],
            output_dir=out / "pred",
            fp32_matmul_precision="highest",
            use_msa_server=False,
            use_templates=False,
        ),
        pl_trainer_args=dict(cluster_environment="local", devices=1, precision=ac),
        data_module_args=dict(
            num_workers=0,
            num_workers_validation=0,
            multiprocessing_context=None,
            data_seed=args.seed,
        ),
        model_update=dict(custom=dict(architecture=dict(shared=shared))),
    )
    cfg = InferenceExperimentConfig.model_validate(opt)
    query = dict(seeds=[args.seed], queries={n: ofquery(n, fixtures[n]) for n in names})
    write(out / "query.json", query)
    qs = InferenceQuerySet.from_json(out / "query.json")
    runner = InferenceExperimentRunner(cfg)
    runner.setup()
    env = environment("OpenFold3-" + version("openfold3"), {ckpt.name: ckpt})
    env.update(
        policy=precision(mode),
        ac=ac,
        architecture=shared,
        biotite=version("biotite"),
        query_sha256=digest(out / "query.json"),
        scope="predict_step including confidence. Initial query also counts linear output types. No warmup.",
    )
    write(out / "env.json", env)
    step = runner.lightning_module.predict_step

    def observe(batch, batch_idx):
        n = batch["query_id"][0]
        assert n in names and batch["seed"].item() == args.seed
        seq = seqs(fixtures[n])
        lens = list(map(len, seq))
        fh = stable(tensors_info(batch))
        seed_all(args.seed)
        before = rng()
        probe = (
            dtype_probe(runner.lightning_module) if "forward_types" not in env else None
        )
        meter.start()
        value = step(batch, batch_idx)
        md = meter.end()
        if probe:
            env["forward_types"] = dict(name=n, **probe())
            write(out / "env.json", env)
        after = rng()
        assert value is not None, n
        b, o = value
        aa = b["atom_array"][0]
        ch = list(dict.fromkeys(map(str, aa.chain_id)))
        keys = [
            (ch.index(str(c)), int(i) - 1, str(a))
            for c, i, a in zip(aa.chain_id, aa.res_id, aa.atom_name)
        ]
        assert len(ch) == len(lens) and all(0 <= j < lens[i] for i, j, a in keys)
        xyz = to_np(o["atom_positions_predicted"][0])
        conf = _take_batch_dim(o["confidence_scores"], 0)
        scores = []
        pae = []
        pl = []
        for j in range(args.samples):
            s = _take_sample_dim(conf, j)
            p = np.zeros((len(lens), len(lens)))
            for k, val in s["chain_pair_iptm"].items():
                a, b0 = [int(i) - 1 for i in k.strip("()").split(",")]
                assert 0 <= a < b0 < len(lens)
                p[a, b0] = p[b0, a] = float(val)
            pae.append(s["pae"])
            pl.append(s["plddt"])
            scores.append(
                dict(
                    iptm=float(s["iptm"]),
                    ptm=float(s["ptm"]),
                    rank_score=float(s["sample_ranking_score"]),
                    plddt=float(np.mean(s["plddt"])),
                    pair_iptm=p.tolist(),
                    has_clash=bool(s["has_clash"]),
                )
            )
        meta = dict(
            name=n,
            engine=args.action,
            mode=args.mode,
            seed=args.seed,
            lengths=lens,
            feature_sha256=fh,
            rng_start=before,
            rng_end=after,
            meter=md,
            autocast=torch.is_autocast_enabled("cuda"),
            autocast_dtype=str(torch.get_autocast_dtype("cuda")),
            matmul=torch.get_float32_matmul_precision(),
            tf32=torch.backends.cuda.matmul.allow_tf32,
            cudnn_tf32=torch.backends.cudnn.allow_tf32,
        )
        assert (
            meta["autocast"] == (ac == "bf16-mixed")
            and (not meta["autocast"] or meta["autocast_dtype"] == "torch.bfloat16")
            and meta["matmul"] == "highest"
            and not meta["tf32"]
            and not meta["cudnn_tf32"]
        )
        package(out / n, meta, keys, xyz, pae, pl, scores)
        return value

    runner.lightning_module.predict_step = observe
    runner.run(qs)
    runner.cleanup()
    assert all((out / (n + ".json")).is_file() for n in names)


RAW_B = "w11_structure_trials.json.gz"
PRECISION_SAMPLES = "w11_multichain_precision_samples.csv"
PRIMARY = {"boltz": "bf16", "protenix": "fused_default", "chai": "native"}
PRO_RUNS = [
    (mode, seed) for mode in ("default", "det") for seed in (SEED, SEED + 1)
] + [(mode + "_repeat", SEED) for mode in ("default", "det")]
PRO_RUNS += [("fused_" + mode, seed) for mode, seed in PRO_RUNS]
PREC = {
    "boltz": ["fp32", "bf16", "medium", "fp8", "int4"],
    "protenix": ["fp32", "bf16"],
    "openfold": ["fp32", "bf16"],
}
DECISION = {"iptm": [0.70, 0.75, 0.80], "ipsae": [0.50, 0.60]}
FIELDS_B = ("iptm", "ipsae", "pair_ag", "combined", "ptm", "rank_score", "plddt")


def label(engine, mode, seed=SEED):
    return f"{engine}/{mode}_{seed}"


def sample_contacts(s):
    return set(map(tuple, s["contacts"]))


def combine(s):
    # Fixed, untrained screen. One severe overlap halves the score.
    return s["ipsae"] * min(1.0, len(s["contacts"]) / 25.0) / (1 + s["clash_lt_1_5"])


def annotate(path, crystal=None, against=None, check=None):
    rec, keys, xyz, pae, pl = read_case(path)
    n = rec["name"]
    assert len(rec["samples"]) == SAMPLES
    lens = rec["lengths"]
    ng = len(lens) - 1
    model = []
    for j, s in enumerate(rec["samples"]):
        atoms = predicted(keys, xyz[j])
        g = geom(atoms, ng)
        model.append(g)
        v, d = ip_sae(pae[j], lens)
        p = s["pair_iptm"]
        ag = max(max(p[i][ng], p[ng][i]) for i in range(ng))
        s.update(
            ipsae=v,
            ipsae_detail=d,
            pair_ag=ag,
            contacts=[list(pair) for pair in sorted(g["ct"])],
            clash_lt_1_5=g["clash"],
            min_lt_5_A=g["nearest"],
        )
        if ng == 2:
            s["pair_hl"] = max(p[0][1], p[1][0])
        s["combined"] = combine(s)
        if crystal is not None:
            s["crystal"] = quality(g, crystal)
    top = ordered(rec["samples"])[0]
    rec["top"] = top
    if check is not None:
        c = read(check / (n + ".json"))
        assert (
            rec["samples"][top]["xyz_sha256"] == c["xyz_sha256"]
            and rec["samples"][top]["pae_sha256"] == c["pae_sha256"]
        )
        rec["crosscheck"] = c
    if against is not None:
        base, ref = against
        rec["reference_geometry"] = dict(
            matched=[quality(x, y) for x, y in zip(model, ref, strict=True)],
            top=quality(model[top], ref[base["top"]]),
        )
    return rec, model


def structure_runs(w):
    panel = read(w / "panel.json")
    fs = inputs(panel["crystals"])
    crystals = {}
    for p in PANEL:
        raw = read(w / "xtal" / (p + ".json"))
        assert stable(raw) == panel["crystals"][p]["atoms_sha256"]
        crystals[p] = geom(raw, len(fs[p]["chains"]) - 1)
    runs = {}
    bf_geometry = {}

    def capture(engine, mode, seed, group, checks=False):
        lid = label(engine, mode, seed)
        folder = w / "runs" / lid
        proc = read(folder / "process.json")
        assert proc["exit_code"] == 0 and proc["seed"] == seed and proc["mode"] == mode
        check = w / "cross" / lid if checks else None
        info = dict(env=read(folder / "env.json"), process=proc, cases={})
        if checks:
            info["validation"] = read(check / "versions.json")
        runs[lid] = info
        for n in group:
            key = ("boltz" if engine == "live" else engine, n, seed)
            paired = engine == "live" or (
                engine in PREC and mode in PREC[engine] and mode != "fp32"
            )
            against = base.get(key) if paired else None
            if paired and n in PANEL:
                assert against is not None
            rec, g = annotate(folder / n, crystals.get(n), against, check)
            if mode == "fp32":
                base[key] = (rec, g)
            if engine == "boltz" and n in PANEL:
                if mode == "bf16":
                    bf_geometry[key] = (rec, g)
                if mode in ("fp8", "medium", "int4"):
                    bfr, bfg = bf_geometry[key]
                    rec["bf_geometry"] = dict(
                        matched=[quality(x, y) for x, y in zip(g, bfg, strict=True)],
                        top=quality(g[rec["top"]], bfg[bfr["top"]]),
                    )
            if engine == "live" and rec["flagged"]:
                before, _ = annotate(folder / "first" / n, crystals[n], against)
                rec["before"] = before
            info["cases"][n] = rec
        print("collected", lid, len(group), flush=True)

    base = {}
    for engine, modes in PREC.items():
        for mode in modes:
            capture(
                engine,
                mode,
                SEED,
                list(fs) if (engine, mode) == ("boltz", "bf16") else list(PANEL),
                checks=True,
            )
    for mode in ("fp32", "bf16", "fp8", "medium"):
        capture("boltz", mode, SEED + 1, list(PANEL), checks=True)
    for m, s in PRO_RUNS:
        capture(
            "protenix",
            m,
            s,
            list(fs)[:30],
            checks=True,
        )
    capture("chai", PRIMARY["chai"], SEED, list(fs)[:30], checks=True)
    for seed, policies in ((SEED, LIVE), (SEED + 1, LIVE_REPEAT)):
        for m in policies:
            capture("live", m, seed, list(PANEL), checks=True)
    witness = w / "dtype" / label("protenix", "bf16")
    c, _ = annotate(witness / "1VFB", crystals["1VFB"])
    probe = dict(
        env=read(witness / "env.json"), process=read(witness / "process.json"), case=c
    )
    return dict(
        panel=panel, runs=runs, protenix_dtype=probe, protenix_cli=collect_cli(w)
    )


def propensity(cases, n, which="top"):
    r = cases[n]
    if which == "top":
        return r["samples"][r["top"]]
    return r["samples"][which]


def classification(cases, ids, f):
    labels = {n: "_" not in n for n in ids}
    vals = {n: propensity(cases, n)[f] for n in ids}
    pos = [n for n in ids if labels[n]]
    neg = [n for n in ids if not labels[n]]
    order = sorted(ids, key=lambda n: (-vals[n], n))
    auc = st.mean(
        1.0 if vals[a] > vals[b] else 0.5 if vals[a] == vals[b] else 0.0
        for a in pos
        for b in neg
    )
    # Non-interpolated average precision, advance the whole group of tied scores.
    ap = 0.0
    tp = seen = 0
    for _, g in itertools.groupby(order, key=vals.get):
        members = list(g)
        npos = sum(labels[n] for n in members)
        tp += npos
        seen += len(members)
        ap += npos / len(pos) * (tp / seen)
    threshold = vals[order[9]]
    above = [n for n in ids if vals[n] > threshold]
    ties = [n for n in ids if vals[n] == threshold]
    base = sum(labels[n] for n in above)
    slots = 10 - len(above)
    available = sum(labels[n] for n in ties)
    lo = base + max(0, slots - len(ties) + available)
    hi = base + min(slots, available)
    return dict(
        precision_at_10_tie_range=[lo / 10, hi / 10],
        precision_at_10_tie_random_expectation=(base + slots * available / len(ties))
        / 10,
        tied_at_cutoff=len(ties),
        AUROC=auc,
        AUPRC=ap,
        precision_at_10=sum(labels[n] for n in order[:10]) / 10,
        top10=order[:10],
        tie_at_10=vals[order[9]] == vals[order[10]],
        order=order,
    )


def threshold_report(cases, ids, f, cut, which="top"):
    pos = [n for n in ids if "_" not in n]
    neg = [n for n in ids if "_" in n]

    def ok(n):
        return propensity(cases, n, which)[f] >= cut

    hits = [n for n in pos if ok(n)]
    false = [n for n in neg if ok(n)]
    tp = len(hits)
    fp = len(false)
    total = tp + fp
    return dict(
        tp=tp,
        fp=fp,
        fn=len(pos) - tp,
        tn=len(neg) - fp,
        FPR=fp / len(neg),
        TPR=tp / len(pos),
        precision=tp / total if total else None,
        passed_cognates=hits,
        passed_swaps=false,
        hypothetical_swap_cost_USD=[5000 * fp, 15000 * fp],
    )


def performance(cases):
    report = {}
    for group in ("all", "Fv", "VHH"):
        ids = [
            n
            for n, p, q in combs()
            if p in AB and (group == "all" or (len(AB[p]) == 3) == (group == "Fv"))
        ]
        assert len(ids) == (30 if group == "all" else 15)
        m = {f: classification(cases, ids, f) for f in FIELDS_B}
        thr = {
            f: {f"{cut:.2f}": threshold_report(cases, ids, f, cut) for cut in cuts}
            for f, cuts in DECISION.items()
        }
        native = {n: propensity(cases, n) for n in ids if n in AB}
        geometry = dict(
            n=len(native),
            median_DockQ=st.median(v["crystal"]["DockQ"] for v in native.values()),
            acceptable_0_23=[
                n for n, v in native.items() if v["crystal"]["DockQ"] >= 0.23
            ],
            high_iptm_bad_geometry=[
                n
                for n, v in native.items()
                if v["iptm"] >= 0.70 and v["crystal"]["DockQ"] < 0.23
            ],
            high_ipsae_bad_geometry=[
                n
                for n, v in native.items()
                if v["ipsae"] >= 0.50 and v["crystal"]["DockQ"] < 0.23
            ],
        )
        report[group] = dict(n=len(ids), ranking=m, thresholds=thr, geometry=geometry)
    return report


def robust_pairs(x, y):
    ids = [n for n, p, q in combs() if p in AB]
    same = lambda f: sum(x[n].get(f) == y[n].get(f) for n in ids)
    summary = dict(
        pairs=len(ids),
        same_features=same("feature_sha256"),
        same_rng_start=same("rng_start"),
        same_rng_end=same("rng_end"),
        changed_top_sample=[n for n in ids if x[n]["top"] != y[n]["top"]],
        bit_identical_xyz=sum(
            a["xyz_sha256"] == b["xyz_sha256"]
            for n in ids
            for a, b in zip(x[n]["samples"], y[n]["samples"], strict=True)
        ),
    )
    for f in ["iptm", "ipsae", "rank_score"]:
        a = {n: propensity(x, n)[f] for n in ids}
        b = {n: propensity(y, n)[f] for n in ids}
        flips = [
            [n, m]
            for n, m in itertools.combinations(ids, 2)
            if (a[n] - a[m]) * (b[n] - b[m]) < 0
        ]
        tied = sum(
            (a[n] == a[m]) or (b[n] == b[m]) for n, m in itertools.combinations(ids, 2)
        )
        order = lambda s: sorted(ids, key=lambda n: (-s[n], n))
        c, d = order(a), order(b)
        crossings = {
            str(t): [n for n in ids if (a[n] >= t) != (b[n] >= t)]
            for t in DECISION.get(f, ())
        }
        winner = max(ids, key=lambda n: abs(a[n] - b[n]))
        summary[f] = dict(
            largest_selected_shift=dict(
                name=winner,
                left=a[winner],
                right=b[winner],
                left_choice=x[winner]["top"],
                right_choice=y[winner]["top"],
            ),
            max_paired_index_shift=max(
                abs(propensity(x, n, j)[f] - propensity(y, n, j)[f])
                for n in ids
                for j in range(SAMPLES)
            ),
            reversed_pairs=len(flips),
            n_compared=math.comb(len(ids), 2) - tied,
            tied_either=tied,
            flips=flips,
            max_abs=max(abs(a[n] - b[n]) for n in ids),
            changed=sum(a[n] != b[n] for n in ids),
            top10_replaced=len(set(c[:10]) - set(d[:10])),
            top10_lost=[k for k in c[:10] if k not in d[:10]],
            top10_gained=[k for k in d[:10] if k not in c[:10]],
            top10_cognates=[sum("_" not in k for k in order[:10]) for order in (c, d)],
            top10_boundary_tie=[a[c[9]] == a[c[10]], b[d[9]] == b[d[10]]],
            threshold_crossings=crossings,
        )
    return summary


def robustness(runs, prefix=""):
    def pro(mode, s=SEED):
        return runs[label("protenix", prefix + mode, s)]["cases"]

    r = {}
    for m in ("default", "det"):
        r[m + "_same_seed"] = robust_pairs(pro(m), pro(m + "_repeat"))
        r[m + "_cross_seed"] = robust_pairs(pro(m), pro(m, SEED + 1))
    for seed in (SEED, SEED + 1):
        r[f"default_vs_det_{seed}"] = robust_pairs(
            pro("default", seed), pro("det", seed)
        )
    return r


def compare_one(base, candidate, i):
    """Two reference frames. Absolute crystal quality and geometry relative to a prediction."""
    which = i if i != "top" else candidate["top"]
    ref_index = i if i != "top" else base["top"]
    a = base["samples"][ref_index]
    b = candidate["samples"][which]
    x = a["crystal"]
    y = b["crystal"]
    z = candidate["reference_geometry"]
    rel = z["top"] if i == "top" else z["matched"][i]
    delta = y["DockQ"] - x["DockQ"]
    lost = x["kept"] > 0 and y["kept"] == 0
    collapsed = lost or delta < -EPS
    accepted = not violates(y, x)
    return dict(
        name=candidate["name"],
        choice=str(i),
        sample=which,
        ref_sample=ref_index,
        ref_xyz_sha256=a["xyz_sha256"],
        xyz_sha256=b["xyz_sha256"],
        ref_DockQ=x["DockQ"],
        DockQ=y["DockQ"],
        delta_DockQ=delta,
        ref_fnat=x["fnat"],
        fnat=y["fnat"],
        delta_fnat=y["fnat"] - x["fnat"],
        ref_kept=x["kept"],
        kept=y["kept"],
        native_contacts=y["native"],
        ref_iRMSD_A=x["iRMSD_A"],
        iRMSD_A=y["iRMSD_A"],
        ref_LRMSD_A=x["LRMSD_A"],
        LRMSD_A=y["LRMSD_A"],
        delta_LRMSD_A=y["LRMSD_A"] - x["LRMSD_A"],
        versus_ref_DockQ=rel["DockQ"],
        versus_ref_fnat=rel["fnat"],
        versus_ref_iRMSD_A=rel["iRMSD_A"],
        versus_ref_LRMSD_A=rel["LRMSD_A"],
        versus_ref_kept=rel["kept"],
        versus_ref_n=rel["native"],
        ref_iptm=a["iptm"],
        iptm=b["iptm"],
        ref_plddt=a["plddt"],
        plddt=b["plddt"],
        ref_ipsae=a["ipsae"],
        ipsae=b["ipsae"],
        rank_score=b["rank_score"],
        ref_rank_score=a["rank_score"],
        clash_lt_1_5=b["clash_lt_1_5"],
        lost_all=lost,
        loss_gt_eps=delta < -EPS,
        collapse=collapsed,
        lost_prediction_contacts=rel["native"] > 0 and rel["kept"] == 0,
        plddt_pass=b["plddt"] >= 80,
        iptm_pass=b["iptm"] >= 0.70,
        ipsae_pass=b["ipsae"] >= 0.50,
        false_pass_plddt=collapsed and b["plddt"] >= 80,
        false_pass_iptm=collapsed and b["iptm"] >= 0.70,
        reference_acceptable=x["DockQ"] >= 0.23,
        phi_pass=(not lost),
        eps_phi_pass=accepted,
        LRMSD_within_2A=rel["LRMSD_A"] <= 2.0,
    )


def dist(vals):
    v = [s for s in vals if s is not None]
    if not v:
        return dict(n=0)
    return dict(n=len(v), min=min(v), median=st.median(v), max=max(v), mean=st.mean(v))


def divide(n, d):
    return n / d if d else None


def failures(rows):
    n = len(rows)
    z = [v for v in rows if v["collapse"]]
    p = [r for r in rows if r["plddt_pass"]]
    count = lambda k: sum(r[k] for r in rows)
    return dict(
        n=n,
        collapse=len(z),
        lost_all=count("lost_all"),
        loss_gt_eps=count("loss_gt_eps"),
        collapsed_ids=[r["name"] + "/" + r["choice"] for r in z],
        plddt_pass=count("plddt_pass"),
        iptm_pass=count("iptm_pass"),
        collapsed_and_plddt80=count("false_pass_plddt"),
        collapsed_and_iptm70=count("false_pass_iptm"),
        P_plddt80_given_collapse=divide(count("false_pass_plddt"), len(z)),
        P_collapse_given_plddt80=divide(count("false_pass_plddt"), len(p)),
        P_iptm70_given_collapse=divide(count("false_pass_iptm"), len(z)),
        P_collapse_given_iptm70=divide(count("false_pass_iptm"), count("iptm_pass")),
        collapsed_and_joint_pass=sum(r["plddt_pass"] and r["iptm_pass"] for r in z),
        collapsed_and_ipsae50=sum(r["ipsae_pass"] for r in z),
        no_prediction_contact_retention=count("lost_prediction_contacts"),
        eps_phi_failure=n - count("eps_phi_pass"),
        LRMSD_over_2A=n - count("LRMSD_within_2A"),
    )


def summarize_precision(rows):
    keys = [
        "DockQ",
        "fnat",
        "ref_DockQ",
        "ref_fnat",
        "delta_DockQ",
        "delta_fnat",
        "delta_LRMSD_A",
        "versus_ref_DockQ",
        "versus_ref_fnat",
        "versus_ref_iRMSD_A",
        "versus_ref_LRMSD_A",
        "iptm",
        "plddt",
    ]
    worst = min(rows, key=lambda r: r["delta_DockQ"])
    return dict(
        distribution={k: dist(r[k] for r in rows) for k in keys},
        median_abs_DockQ_shift=st.median(abs(r["delta_DockQ"]) for r in rows),
        worst=worst,
        all=failures(rows),
        reference_acceptable=failures([r for r in rows if r["reference_acceptable"]]),
        selecting_different_sample=sum(r["sample"] != r["ref_sample"] for r in rows),
    )


def total_cost(cases):
    elapsed = sum(c["meter"]["wall_ns"] for c in cases.values())
    energy = sum(
        c["meter"]["final_mJ"] - c["meter"]["initial_mJ"] for c in cases.values()
    )
    return dict(
        n=len(cases), wall_ns=elapsed, s=elapsed / 1e9, mJ=energy, Wh=energy / 3600000
    )


def make_comparison(ref, run):
    sample = []
    top = []
    for n in PANEL:
        a, b = ref[n], run[n]
        assert (
            a["seed"] == b["seed"]
            and a["lengths"] == b["lengths"]
            and a["atom_keys_sha256"] == b["atom_keys_sha256"]
        ), n
        sample.extend(compare_one(a, b, j) for j in range(SAMPLES))
        top.append(compare_one(a, b, "top"))
    return sample, top


def match_stats(ref, run):
    return {
        k: sum(ref[n][k] == run[n][k] for n in PANEL)
        for k in ("feature_sha256", "rng_start", "rng_end", "atom_keys_sha256")
    }


def precision_analysis(runs):
    comparisons = {}
    samples = []
    for engine, modes in PREC.items():
        ref = runs[label(engine, "fp32")]["cases"]
        for mode in modes:
            if mode == "fp32":
                continue
            lid = label(engine, mode)
            cases = {n: runs[lid]["cases"][n] for n in PANEL}
            sam, top = make_comparison(ref, cases)
            match = match_stats(ref, cases)
            comparisons[lid] = dict(
                matched=match,
                cost=total_cost(cases),
                reference_cost=total_cost(ref),
                paired=summarize_precision(sam),
                top=summarize_precision(top),
            )
            for s in sam + top:
                samples.append(dict(engine=engine, mode=mode, seed=SEED, **s))
    for mode in ("bf16", "fp8", "medium"):
        lid = label("boltz", mode, SEED + 1)
        cases = runs[lid]["cases"]
        ref = runs[label("boltz", "fp32", SEED + 1)]["cases"]
        sam, top = make_comparison(ref, cases)
        comparisons[lid] = dict(
            matched=match_stats(ref, cases),
            cost=total_cost(cases),
            reference_cost=total_cost(ref),
            paired=summarize_precision(sam),
            top=summarize_precision(top),
        )
        samples.extend(
            dict(engine="boltz", mode=mode, seed=SEED + 1, **row) for row in sam + top
        )
    for seed in (SEED, SEED + 1):
        for m in ["medium", "fp8", "int4"] if seed == SEED else ["medium", "fp8"]:
            lid = label("boltz", m, seed)
            ref = runs[label("boltz", "bf16", seed)]["cases"]
            cases = {
                n: {**x, "reference_geometry": x["bf_geometry"]}
                for n, x in runs[lid]["cases"].items()
            }
            sam, top = make_comparison(ref, cases)
            comparisons[lid]["against_bf16"] = dict(
                paired=summarize_precision(sam), top=summarize_precision(top)
            )
            samples.extend(
                dict(engine="boltz", mode=m, seed=seed, reference="bf16", **row)
                for row in sam + top
            )
    for row in samples:
        row.setdefault("reference", "fp32")
    return comparisons, samples


def policy_row(name, cases, ref):
    cost = total_cost(cases)
    initial = {n: r.get("before", r) for n, r in cases.items()}
    flagged = [n for n in PANEL if cases[n]["flagged"]]
    first, first_top = make_comparison(ref, initial)
    last, last_top = make_comparison(ref, cases)

    def bucket(rows, what):
        return {(r["name"], r["choice"]) for r in rows if what(r)}

    collapse = lambda r: r["collapse"]
    pre = bucket(first, collapse)
    post = bucket(last, collapse)
    before_top = bucket(first_top, collapse)
    after_top = bucket(last_top, collapse)
    violations = {r["name"] for r in last + last_top if not r["eps_phi_pass"]}
    missed = {r["name"] for r in first + first_top if not r["eps_phi_pass"]} - set(
        flagged
    )
    recheck = {r["name"] for r in last + last_top if not r["eps_phi_pass"]} & set(
        flagged
    )
    exact = sum(
        all(
            s["xyz_sha256"] == b["xyz_sha256"]
            for s, b in zip(cases[n]["samples"], ref[n]["samples"])
        )
        for n in flagged
    )
    rescue_time = sum(cases[n]["infer_ns"] for n in flagged)
    guard = sum(r["guard_ns"] for r in cases.values())

    def ids(pairs):
        return sorted(n + "/" + k for n, k in pairs)

    return dict(
        policy=name,
        first=initial[next(iter(PANEL))]["mode"],
        reference_aided=name.endswith("_witness"),
        **cost,
        guard_ns=guard,
        fallback_infer_ns=rescue_time,
        flagged=len(flagged),
        rerun_exact=exact,
        flagged_ids=flagged,
        first_collapsed=len(pre),
        recovered=len(pre - post),
        new_collapse=len(post - pre),
        recovered_ids=ids(pre - post),
        residual_ids=ids(post),
        remaining=len(post),
        remaining_high_plddt=sum(r["false_pass_plddt"] for r in last),
        initial_top=len(before_top),
        recovered_top=len(before_top - after_top),
        remaining_top=len(after_top),
        remaining_top_ids=ids(after_top),
        max_abs_dockq_error=max(abs(r["delta_DockQ"]) for r in last + last_top),
        max_interface_shift_A=max(r["versus_ref_LRMSD_A"] for r in last + last_top),
        failure_targets=len(violations),
        violations=sorted(violations),
        false_negatives=sorted(missed),
        failed_rechecks=sorted(recheck),
        finite_panel_eps_phi_pass=not violations,
        matched=match_stats(ref, cases),
    )


def pareto(runs, seed):
    ref = runs[label("boltz", "fp32", seed)]["cases"]
    names = LIVE if seed == SEED else LIVE_REPEAT
    rows = [
        dict(seed=seed, **policy_row(n, runs[label("live", n, seed)]["cases"], ref))
        for n in names
    ]
    for r in rows:
        r.update(
            speedup_vs_resident_fp32=rows[0]["wall_ns"] / r["wall_ns"],
            energy_ratio_vs_fp32=r["mJ"] / rows[0]["mJ"],
        )

        def dominates(q):
            keys = ("wall_ns", "mJ", "failure_targets")
            return all(q[k] <= r[k] for k in keys) and any(q[k] < r[k] for k in keys)

        r["pareto"] = not any(dominates(q) for q in rows)
        r["blind_pareto"] = (
            None
            if r["reference_aided"]
            else not any(dominates(q) for q in rows if not q["reference_aided"])
        )
    return rows


def extended_selection(cases):
    names = [n for n, p, q in combs() if p in AB]
    stats = {}
    for f in ("iptm", "ipsae", "combined"):
        rank_by_parent = {}
        for k in AB:
            subset = [n for n, p, q in combs() if p == k]
            v = propensity(cases, k)[f]
            rank_by_parent[k] = dict(
                cognate=v,
                higher=[n for n in subset if propensity(cases, n)[f] > v],
                tie=[n for n in subset if n != k and propensity(cases, n)[f] == v],
            )
        holdout = {}
        for k in AB:
            ids = [n for n, p, q in combs() if p in AB and k not in (p, q)]
            m = classification(cases, ids, f)
            holdout[k] = {s: m[s] for s in ("AUROC", "AUPRC", "precision_at_10")}
            for t in DECISION.get(f, ()):
                holdout[k][f"FPR_{t:.2f}"] = threshold_report(cases, ids, f, t)["FPR"]
        stats[f] = dict(
            swap_strictly_higher=sum(
                bool(x["higher"]) for x in rank_by_parent.values()
            ),
            within_parent=rank_by_parent,
            leave_both_roles_out=holdout,
        )
    stats["any_of_3"] = {}
    for f, cuts in DECISION.items():
        chosen = {
            n: {
                **cases[n],
                "top": max(range(SAMPLES), key=lambda j: cases[n]["samples"][j][f]),
            }
            for n in names
        }
        stats["any_of_3"][f] = {
            f"{t:.2f}": threshold_report(chosen, names, f, t) for t in cuts
        }
    return stats


def validate_number(a, b, tol=1e-10):
    if a is None or b is None:
        assert a == b
    else:
        assert math.isclose(a, b, abs_tol=tol, rel_tol=tol), (a, b)


def verify_score(s, lens):
    assert all(math.isfinite(s[k]) for k in FIELDS_B)
    assert 0 <= s["plddt"] <= 100.01
    assert all(0 <= s[k] <= 1.00001 for k in ("iptm", "ptm", "ipsae", "pair_ag"))
    end = len(lens) - 1
    matrix = s["pair_iptm"]
    validate_number(
        s["pair_ag"], max(max(matrix[i][end], matrix[end][i]) for i in range(end))
    )
    assert len(s["ipsae_detail"]) == end * (end + 1)
    for name, entry in s["ipsae_detail"].items():
        i, j = map("ABC".index, name)
        valid = entry["winning_pae"]
        assert (
            i != j
            and 0 <= entry["index"] < lens[i]
            and len(valid) == entry["n"] <= lens[j]
        )
        assert all(0 <= a < 10 for a in valid)
        d = max(1.0, 1.24 * (max(len(valid), 26) - 15) ** (1 / 3) - 1.8)
        value = st.mean(1 / (1 + (v / d) ** 2) for v in valid) if valid else 0.0
        validate_number(value, entry["score"])
    validate_number(
        s["ipsae"],
        max(v["score"] for k, v in s["ipsae_detail"].items() if "ABC"[end] in k),
    )
    validate_number(s["combined"], combine(s))
    assert all(
        0 <= i < end and 0 <= j < lens[i] and 0 <= k < lens[-1]
        for i, j, k in s["contacts"]
    )
    assert len(sample_contacts(s)) == len(s["contacts"])
    for k in ("xyz_sha256", "pae_sha256", "plddt_sha256"):
        assert len(bytes.fromhex(s[k])) == 32


def valid_geometry(q, s, ref_ct):
    assert q["native"] == len(ref_ct) and q["kept"] == len(ref_ct & sample_contacts(s))
    validate_number(q["fnat"], divide(q["kept"], q["native"]))
    validate_number(q["DockQ"], dockq(q["fnat"], q["iRMSD_A"], q["LRMSD_A"]))
    assert q["LRMSD_A"] >= 0 and q["n_fit"] > 0 and q["n_ligand"] > 0


def check_record(c, fixtures, panel):
    n = c["name"]
    lengths = list(map(len, seqs(fixtures[n])))
    assert lengths == c["lengths"] and len(c["samples"]) == SAMPLES
    assert c["top"] == ordered(c["samples"])[0]
    assert len(bytes.fromhex(c["atom_keys_sha256"])) == 32
    for j, s in enumerate(c["samples"]):
        assert s["sample"] == j
        verify_score(s, lengths)
        if n in PANEL:
            valid_geometry(
                s["crystal"], s, set(map(tuple, panel["crystals"][n]["contacts"]))
            )
        else:
            assert "crystal" not in s
    if "crosscheck" in c:
        x = c["crosscheck"]
        s = c["samples"][c["top"]]
        assert (
            x["ipsae_exit"] == 0
            and x["sample"] == c["top"]
            and x["xyz_sha256"] == s["xyz_sha256"]
            and x["pae_sha256"] == s["pae_sha256"]
        )
        for k, o in x["official_ipSAE"].items():
            validate_number(o, s["ipsae_detail"][k]["score"], 2e-6)
        if n in PANEL:
            for k, o in x["official"].items():
                validate_number(
                    o, s["crystal"][k if k in ("DockQ", "fnat") else k + "_A"], 1e-4
                )
    m = c["meter"]
    assert m["wall_ns"] > 0 and m["final_mJ"] > m["initial_mJ"] > 0
    validate_number(m["Wh"], (m["final_mJ"] - m["initial_mJ"]) / 3600000)
    if c["mode"] == "fp8":
        assert c["fp8_calls"] == 1536


def check_relative(c, r):
    comp = c["reference_geometry"]
    for k, (s, base) in enumerate(zip(c["samples"], r["samples"], strict=True)):
        valid_geometry(comp["matched"][k], s, sample_contacts(base))
    valid_geometry(
        comp["top"], c["samples"][c["top"]], sample_contacts(r["samples"][r["top"]])
    )


def live_check(policy, c, r):
    fast = c.get("before", c)
    for x in [fast, c]:
        numerics = x["numerical_settings"]
        assert not numerics["cudnn_tf32"]
        assert numerics["matmul"] == ("medium" if x["mode"] == "medium" else "highest")
        assert numerics["allow_tf32"] == (x["mode"] == "medium")
    assert c["policy"] == policy
    assert fast["mode"] == ("fp32" if policy == "reference" else policy.split("_")[0])
    assert fast["feature_sha256"] == c["feature_sha256"] == r["feature_sha256"]
    assert fast["rng_start"] == c["rng_start"] == r["rng_start"]
    assert fast["rng_end"] == c["rng_end"] == r["rng_end"]

    def test(y, obs):
        scores = y["samples"]
        if policy.endswith("_witness"):
            q = [s["crystal"] for s in scores]
            base = [s["crystal"] for s in r["samples"]]
            assert (
                obs["witness_sha256"] == stable([obs["baseline"], r["top"]])
                and obs["reference_top"] == r["top"]
            )
            equivalent(q, obs["qualities"])
            equivalent(base, obs["baseline"])
            return violates_panel(q, base, (y["top"], r["top"]))
        if policy.endswith("_direct") or policy == "reference":
            assert obs is None
            return False
        a = risk(
            scores,
            [sample_contacts(z) for z in scores],
            [z["clash_lt_1_5"] for z in scores],
        )
        assert obs == a
        return alert(policy.split("_")[1], a)

    assert test(fast, c["probe"]) == c["flagged"] == ("before" in c)
    if c["flagged"]:
        assert c["label"] == "rescue" and c["mode"] == "fp32"
        reflag = test(c, c["post"])
        if policy.endswith("_witness"):
            assert not reflag
    else:
        assert c["label"] == "first" and c["post"] is None


def verify_raw(data):
    panel = data["panel"]
    fs = inputs(panel["crystals"])
    assert len(fs) == 35 and set(panel["crystals"]) == set(PANEL)
    for p, sel in PANEL.items():
        v = panel["crystals"][p]
        assert (
            v["pdb"] == p
            and len(v["contacts"]) == v["n_contacts"]
            and len(bytes.fromhex(v["sha256"])) == 32
        )
        for c, (a, j, k) in zip(v["chains"], sel, strict=True):
            assert (a, j, k or len(c["canonical_sequence"])) == (
                c["auth_chain"],
                c["start"],
                c["end"],
            )
            assert (
                c["label_chain"] in v["assembly_1"]["label_asym_ids"]
                and v["assembly_1"]["type"] == "identity operation"
            )
            assert c["sequence"] == c["canonical_sequence"][j - 1 : k or None]
            assert c["length"] == len(c["sequence"]) and c["sha256"] == sha(
                c["sequence"]
            )
    assert len(panel["identity"]) == 45
    for n, f in fs.items():
        assert make_files(None, n, f) == panel["files"][n]
    runs = data["runs"]
    for lid, trial in runs.items():
        proc = trial["process"]
        e, m, seed = proc["engine"], proc["mode"], proc["seed"]
        assert proc["exit_code"] == 0 and lid == label(e, m, seed)
        group = proc["group"]
        expected = {"pairs": list(fs)[:30], "all": list(fs), "precision": list(PANEL)}[
            group
        ]
        assert set(expected) == set(trial["cases"])
        if e == "protenix" and m in ("bf16", "fp32"):
            env = trial["env"]
            probe = env["forward_probe"]
            assert (
                env["deterministic"]
                and env["triangle"] == ["torch", "torch"]
                and env["ac"] == m
            )
            assert (
                probe["parameter_dtype"] == "torch.float32"
                and probe["matmul"] == "highest"
                and not probe["tf32"]
                and not probe["cudnn_tf32"]
            )
            if m == "fp32":
                assert (
                    not probe["autocast"] or probe["autocast_dtype"] == "torch.float32"
                ) and set(probe["linear_output_dtypes"]) == {"torch.float32"}
            else:
                assert probe["autocast"]
        if e == "protenix" and m.startswith("fused_"):
            assert (
                trial["env"]["layernorm"] == "fast_layernorm"
                and "fast_layer_norm_cuda_v2.so" in trial["env"]["assets"]
            )
        if e == "openfold":
            body = {
                "seeds": [seed],
                "queries": {n: ofquery(n, fs[n]) for n in expected},
            }
            assert sha(dumps(body) + "\n") == trial["env"]["query_sha256"]
            viewed = trial["env"]["forward_types"]
            assert (
                viewed["name"] in trial["cases"]
                and not viewed["tf32"]
                and not viewed["cudnn_tf32"]
            )
            assert (
                viewed["parameter_dtype"] == "torch.float32"
                and viewed["matmul"] == "highest"
            )
            assert viewed["linear"].get("torch.float32", 0) > 0
            assert (viewed["linear"].get("torch.bfloat16", 0) > 0) == (m == "bf16")
        for file in trial["env"]["assets"].values():
            assert len(bytes.fromhex(file["sha256"])) == 32 and file["bytes"] > 0
        if e in ("boltz", "live"):
            assert (
                trial["env"]["assets"]["boltz2_conf.ckpt"]["sha256"]
                == "090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1"
            )
            env = trial["env"]
            assert (
                env["options"]["sampling_steps"] == 200
                and env["options"]["diffusion_samples"] == SAMPLES
            )
            assert (
                env["quant_scope"]["linears"] == 384
                and env["quant_scope"]["parameters"] == 125829120
            )
            if e == "live":
                probes = env["warmup_forward_types"]
                assert set(probes) == {env["first"], "fp32"}
            elif seed == SEED + 1 or "warmup_forward_types" in env:
                probes = {m: env["warmup_forward_types"]}
            else:
                probes = {}
            for mode, obs in probes.items():
                assert (
                    obs["parameter_dtype"] == "torch.float32" and not obs["cudnn_tf32"]
                )
                assert obs["tf32"] == (mode == "medium") and obs["matmul"] == (
                    "medium" if mode == "medium" else "highest"
                )
                assert obs["linear"].get("torch.float32", 0) > 0
                assert (obs["linear"].get("torch.bfloat16", 0) > 0) == (mode != "fp32")
                assert obs["scaled_mm"] == (
                    {"torch.float8_e4m3fn->torch.bfloat16": 1536}
                    if mode == "fp8"
                    else {}
                )
        if "validation" in trial:
            assert trial["validation"]["ipsae_sha256"] == IPSAE_SHA
        for n, c in trial["cases"].items():
            assert c["engine"] == e and c["name"] == n and c["seed"] == seed
            assert ("crosscheck" in c) == ("validation" in trial)
            check_record(c, fs, panel)
            if e == "openfold":
                assert (
                    c["autocast"] == (m == "bf16")
                    and (not c["autocast"] or c["autocast_dtype"] == "torch.bfloat16")
                    and c["matmul"] == "highest"
                    and not c["tf32"]
                    and not c["cudnn_tf32"]
                )
            if "reference_geometry" in c:
                ref = runs[label("boltz" if e == "live" else e, "fp32", seed)]["cases"][
                    n
                ]
                assert all(
                    c[x] == ref[x]
                    for x in (
                        "feature_sha256",
                        "atom_keys_sha256",
                        "rng_start",
                        "rng_end",
                    )
                ), (lid, n, "input or RNG mismatch")
                check_relative(c, ref)
            if "bf_geometry" in c:
                bb = runs[label(e, "bf16", seed)]["cases"][n]
                check_relative({**c, "reference_geometry": c["bf_geometry"]}, bb)
            if e == "live":
                if "before" in c:
                    check_record(c["before"], fs, panel)
                    check_relative(c["before"], ref)
                live_check(m, c, ref)
    return fs


def equivalent(a, b, path="result"):
    if a == b:
        return
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        for k, x in a.items():
            equivalent(x, b[k], path + "/" + str(k))
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for k, x in enumerate(a):
            equivalent(x, b[k], path + "/" + str(k))
    elif (
        isinstance(a, float)
        and isinstance(b, float)
        and math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-11)
    ):
        return
    else:
        raise AssertionError((path, str(a)[:120], str(b)[:120]))


def to_csv(rows):
    def scalar(v):
        return dumps(v) if isinstance(v, (dict, list)) else v

    buffer = io.StringIO(newline="")
    cols = list(dict.fromkeys(k for r in rows for k in r))
    dw = csv.DictWriter(buffer, fieldnames=cols, lineterminator="\n")
    dw.writeheader()
    for row in rows:
        dw.writerow({k: scalar(v) for k, v in row.items()})
    return buffer.getvalue()


def run_header(run):
    header = {k: v for k, v in run.items() if k != "cases"}
    checks = [c["crosscheck"] for c in run["cases"].values() if "crosscheck" in c]
    dq = [c["abs_errors"]["DockQ"] for c in checks if "abs_errors" in c]
    if checks:
        header["crosschecks"] = dict(
            ipsae_n=len(checks),
            max_ipsae_delta=max(r["max_abs_error"] for r in checks),
            dockq_n=len(dq),
            max_dockq_delta=max(dq) if dq else None,
        )
    return header


def matchup_table(trial, primary, fixtures, files):
    out = []
    for n, p, q in combs():
        if p not in AB:
            continue
        rec = trial["cases"][n]
        fmt = dict(boltz=".yaml", protenix=".json", chai=".fasta")[rec["engine"]]
        f = fixtures[n]
        for s in rec["samples"]:
            k = s["sample"]
            cry = s.get("crystal", {})
            out.append(
                dict(
                    engine=rec["engine"],
                    mode=rec["mode"],
                    seed=rec["seed"],
                    primary=primary,
                    name=n,
                    antibody=p,
                    antigen=q,
                    kind=f["kind"],
                    cognate=p == q,
                    sample=k,
                    selected=k == rec["top"],
                    iptm=s["iptm"],
                    ptm=s["ptm"],
                    ranking_score=s["rank_score"],
                    plddt=s["plddt"],
                    ipsae=s["ipsae"],
                    pair_ag=s["pair_ag"],
                    pair_hl=s.get("pair_hl"),
                    combined=s["combined"],
                    contacts=len(s["contacts"]),
                    clashes_lt_1_5=s["clash_lt_1_5"],
                    min_lt_5_A=s["min_lt_5_A"],
                    fnat=cry.get("fnat"),
                    kept=cry.get("kept"),
                    native_contacts=cry.get("native"),
                    DockQ=cry.get("DockQ"),
                    LRMSD_A=cry.get("LRMSD_A"),
                    per_chain_backbone_rmsd_A=cry.get("chain_backbone_rmsd_A"),
                    iRMSD_A=cry.get("iRMSD_A"),
                    exit_code=trial["process"]["exit_code"],
                    input_sha256=files[n][n + fmt],
                    feature_sha256=rec.get("feature_sha256"),
                    xyz_sha256=s["xyz_sha256"],
                    pae_sha256=s["pae_sha256"],
                    plddt_sha256=s["plddt_sha256"],
                )
            )
    return out


def b1_report(raw):
    runs = raw["runs"]
    panel = raw["panel"]
    fs = inputs(panel["crystals"])
    experiments = [
        label("boltz", "bf16"),
        label("protenix", PRIMARY["protenix"]),
        label("chai", "native"),
    ] + [
        label("protenix", m, s)
        for m, s in PRO_RUNS
        if (m, s) != (PRIMARY["protenix"], SEED)
    ]
    table = []
    summary = {}
    extended = {}
    for lid in experiments:
        trial = runs[lid]
        primary = lid in experiments[:3]
        summary[lid] = performance(trial["cases"])
        if primary:
            extended[lid] = extended_selection(trial["cases"])
        table.extend(matchup_table(trial, primary, fs, panel["files"]))
    protocol = dict(
        ground_truth="Crystal cognates versus untested label-swapped partners. No measured true-negative or financial outcome.",
        decoys="Offsets 1 and 4 modulo 10 in the recorded antibody order. Distinct sequences do not prove nonbinding.",
        choice="Native top ranking score, ties by original sample index. No selection on crystal match.",
        definitions=dict(
            iptm="Engine complex ipTM including H-L",
            pair_ag="Maximum directional native chain pair ipTM involving the antigen",
            ipsae="Maximum protein ipSAE_d0res across directional antigen-partner pairs at PAE below 10 A, excluding H-L",
            combined="ipSAE multiplied by min(contacts/25,1) divided by one plus interpartner heavy atom pairs below 1.5 A",
        ),
        ranking="Midrank AUROC and non-interpolated AP at distinct thresholds. Precision at 10 breaks ties by case ID.",
        cost="User-supplied scenario of USD 5000 to 15000 per passed swap. No independent replicates or realized costs.",
        coordinates="Chain indices in panel order and zero-based sequence offsets. Crystal contacts are [antibody chain, residue, antigen residue], strict distance below 5 A.",
    )
    result = dict(
        schema="W11-B1.1",
        protocol=protocol,
        seed=SEED,
        antibody_order=list(AB),
        cognate=10,
        swapped=20,
        panel=panel,
        experiments={k: run_header(runs[k]) for k in experiments},
        primary=experiments[:3],
        calibration=summary,
        selection=extended,
        protenix_reproducibility=robustness(runs, "fused_"),
        protenix_torch_layernorm_reproducibility=robustness(runs),
        protenix_layernorm_sensitivity={
            m: robust_pairs(
                runs[label("protenix", m)]["cases"],
                runs[label("protenix", "fused_" + m)]["cases"],
            )
            for m in ("default", "det")
        },
    )
    return result, to_csv(table)


def b2_report(raw):
    runs = raw["runs"]
    comparisons, sample = precision_analysis(runs)
    policies = pareto(runs, SEED)
    replications = pareto(runs, SEED + 1)
    details = {}
    detail_rep = {}
    timing = {}
    for lid, trial in sorted(runs.items()):
        if trial["process"]["group"] != "precision" and lid != label("boltz", "bf16"):
            continue
        cases = {n: trial["cases"][n] for n in PANEL}
        timing[lid] = dict(
            total=total_cost(cases),
            per_target={k: c["meter"] for k, c in cases.items()},
        )
        if trial["process"]["engine"] != "live":
            continue
        m = trial["process"]["mode"]
        seed = trial["process"]["seed"]
        ref = runs[label("boltz", "fp32", seed)]["cases"]
        paired, top = make_comparison(ref, cases)
        first_mode = trial["env"]["first"]
        record = details if seed == SEED else detail_rep
        record[m] = dict(
            first_vs_same_precision=live_repeatability(
                cases, runs[label("boltz", first_mode, seed)]["cases"]
            ),
            guard={
                n: dict(
                    flagged=c["flagged"],
                    probe=c["probe"],
                    recheck=c["post"],
                    guard_ns=c["guard_ns"],
                    first_infer_ns=c.get("before", c)["infer_ns"],
                    rescue_infer_ns=c["infer_ns"] if c["flagged"] else 0,
                )
                for n, c in cases.items()
            },
            paired=summarize_precision(paired),
            top=summarize_precision(top),
        )
        sample.extend(
            dict(engine="live", mode=m, seed=seed, reference="fp32", **s)
            for s in paired + top
        )
    metadata = {k: run_header(runs[k]) for k in timing}
    for row in sample:
        trial = runs[label(row["engine"], row["mode"], row["seed"])]
        c = trial["cases"][row["name"]]
        row.update(
            source_exit_code=trial["process"]["exit_code"],
            input_feature_sha256=c["feature_sha256"],
            atom_keys_sha256=c["atom_keys_sha256"],
            shared_three_sample_wall_ns=c["meter"]["wall_ns"],
            shared_three_sample_Wh=c["meter"]["Wh"],
            escalated=c.get("flagged"),
        )
    protocol = dict(
        reference="Within engine, seed and diffusion index. Top additionally reselects the native top of three independently. No TF32 on FP32 baselines.",
        contacts="Non-hydrogen interpartner residue pairs below 5 A. Empty reference interfaces have undefined retention.",
        DockQ="Fv chains grouped as one partner. Interface backbone fit within 10 A. Smaller partner RMSD after fit on larger. Score denominators 1.5 A and 8.5 A.",
        tail="Crystal fnat drops from positive to zero or crystal DockQ loss greater than 0.25. A separate sensitivity analysis requires reference DockQ at least 0.23.",
        false_pass="pLDDT >=80 or ipTM >=0.70 tabulated independently and jointly on collapsed predictions.",
        guarantee="Observed 15-target regression only. Require absolute crystal DockQ drift <=0.25 and preservation of at least one native contact when the reference has contacts. Test all three indices plus top. A passing regression need not have good docking quality.",
        witness="Only witness policies consult precomputed reference quality and crystal geometry. Other flags are uncalibrated and independently checked after execution.",
        gates="margin below 0.01, disagreement above 0.90, union also flags fewer than ten contacts or any overlap below 1.5 A. Cautious uses 0.03 and 0.75. Disagreement equals one minus mean pairwise contact Jaccard.",
        screen="Exploratory gate chosen after viewing seed 12011. Recompute when native top ipTM >=0.70 and contact disagreement >0.90. Held fixed on seed 12012 using the same targets.",
        pareto="Minimize measured duration, device mJ, and targets failing the observed regression within each seed. Blind frontier omits reference-aided gates.",
        cost="One CUDA-synchronized NVML interval per target, not per diffusion draw. Live runs include transfer, reset, score and geometry probes, CPU array extraction, and any actual re-inference and recheck. Exclude preloading, common warmup, archive writes and offline truth.",
        quantization="Boltz Pairformer transition linears. Native E4M3 for weights and activations with dynamic per-tensor scales or symmetric 4-bit weight round-dequantization in groups of 32. All other layers follow BF16 mixed settings.",
    )
    report = dict(
        schema="W11-B2.1",
        protenix_forward_control=forward_control(raw),
        protenix_native_cli=native_control(raw),
        protocol=protocol,
        seed=SEED,
        epsilon=EPS,
        crystal_ids=list(PANEL),
        inputs={p: raw["panel"]["files"][p] for p in PANEL},
        crystals={p: raw["panel"]["crystals"][p]["sha256"] for p in PANEL},
        experiments=metadata,
        timing=timing,
        comparison=comparisons,
        policies=policies,
        live=details,
        replication=dict(seed=SEED + 1, policies=replications, live=detail_rep),
    )
    return report, to_csv(policies + replications), to_csv(sample)


def derived(raw):
    verify_raw(raw)
    assert all("validation" in run for run in raw["runs"].values())
    assert all(
        len(trial["cases"]) == 15
        for lid, trial in raw["runs"].items()
        if lid.startswith("live/")
    )
    b1, t1 = b1_report(raw)
    b2, t2, ps = b2_report(raw)
    return {B1: b1, B2: b2}, {T1: t1, T2: t2, PRECISION_SAMPLES: ps}


def report(w, out):
    raw = structure_runs(w)
    docs, tables = derived(raw)
    out.mkdir(exist_ok=True, parents=True)
    pack_geometry(w, out, raw)
    (out / RAW_B).write_bytes(
        gzip.compress(dumps(raw).encode(), compresslevel=6, mtime=0)
    )
    for p, s in tables.items():
        (out / p).write_text(s)
    for p, d in docs.items():
        d["file_sha256"] = {
            name: digest(out / name)
            for name in (
                [RAW_B, REPLAY_B, T1]
                if p == B1
                else [RAW_B, REPLAY_B, T2, PRECISION_SAMPLES]
            )
        }
        write(out / p, d)
    verify(out)


def verify(out, compute=False):
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    raw = json.loads(gzip.decompress((out / RAW_B).read_bytes()))
    docs, tables = derived(raw)
    for p, d in docs.items():
        saved = read(out / p)
        checks = saved.pop("file_sha256")
        for name, h in checks.items():
            assert digest(out / name) == h, name
        equivalent(d, saved)
    for name, t in tables.items():
        assert t.encode() == (out / name).read_bytes(), name
    check_geometry(out, raw, compute)
    print(
        f"W11 B verified | {len(raw['runs'])} runs | {len(PANEL)} crystals | 30 pairings | {len(LIVE)} live policies and {len(LIVE_REPEAT)} second-seed repetitions"
    )


def build_layernorm(w):
    """Build only a private, architecture-adjusted copy. Do not modify kernels or the installed environment."""
    import importlib.util
    import shutil

    src = Path(importlib.util.find_spec("protenix").origin).resolve().parent
    dst = w / "fused" / "protenix"
    assert version("protenix") == "2.0.0" and not dst.exists()
    shutil.copytree(
        src,
        dst,
        ignore=shutil.ignore_patterns("__pycache__", "*.so", "*.o", "build.ninja"),
    )
    folder = dst / "model" / "layer_norm"
    file = folder / "torch_ext_compile.py"
    lines = file.read_text()
    file.write_text(
        lines[: lines.index("    _wanted = [")]
        + '    _wanted = [("120", "120")]\n'
        + lines[lines.index("    gencode_flags = []") :]
    )
    assert (
        digest(file)
        == "4372a2d3ea6e8f34e99c3e0e9fd26a8d903211538dbd1f2f18703110718f2d05"
    )
    includes = os.pathsep.join(
        map(str, sorted((src.parent / "nvidia").glob("*/include")))
    )
    env = dict(
        os.environ,
        CPATH=includes,
        CPLUS_INCLUDE_PATH=includes,
        LAYERNORM_TYPE="fast_layernorm",
        MAX_JOBS="2",
        TORCH_EXTENSIONS_DIR=str(w / "cache" / "extensions"),
        TORCH_CUDA_ARCH_LIST="12.0",
        PYTHONPATH=str(dst.parent) + os.pathsep + os.environ.get("PYTHONPATH", ""),
    )
    subprocess.run(
        [
            sys.executable,
            "-c",
            "from protenix.model.layer_norm import layer_norm as ln; print(ln.fast_layer_norm_cuda_v2.__file__)",
        ],
        cwd=w,
        env=env,
        check=True,
    )
    print(digest(folder / "fast_layer_norm_cuda_v2.so"))


# A lossless subset makes the key interface measurements independently reproducible without GPUs.
REPLAY_B = "w11_structure_replay.json.gz"


def geometry_plan(raw):
    runs = raw["runs"]
    plan = {}

    def add(lid, n, j, pae=False):
        slot = plan.setdefault((lid, n), {})
        slot[j] = slot.get(j, False) or pae

    # Insert the matched references first so the offline fit check can stream the remaining cases.
    for e, modes in PREC.items():
        for seed in (SEED, SEED + 1) if e == "boltz" else (SEED,):
            for m in modes:
                lid = label(e, m, seed)
                if lid not in runs:
                    continue
                for n in PANEL:
                    for j in range(SAMPLES):
                        add(
                            lid,
                            n,
                            j,
                            e == "boltz"
                            and (
                                (n == "1AHW" and m in ("fp32", "bf16", "fp8"))
                                or (
                                    n == "8K4Q"
                                    and seed == SEED + 1
                                    and m in ("fp32", "bf16", "medium")
                                    and j == 0
                                )
                            ),
                        )
    for e, m in PRIMARY.items():
        lid = label(e, m)
        cases = runs[lid]["cases"]
        # Archive every PAE matrix used for the primary specificity decisions.
        for n, p, q in combs():
            if p in AB:
                for j in range(SAMPLES):
                    add(lid, n, j, j == cases[n]["top"])
    for lid, run in sorted(runs.items()):
        if not lid.startswith("live/"):
            continue
        for n in PANEL:
            for j in range(SAMPLES):
                add(lid, n, j)
                if "before" in run["cases"][n]:
                    add(lid + "/first", n, j)
    for mode in ("fused_default", "fused_det", "default", "det"):
        lids = [label("protenix", mode + suffix) for suffix in ("", "_repeat")]
        x, y = [runs[k]["cases"] for k in lids]
        n = max(
            sorted(x),
            key=lambda n: abs(propensity(x, n)["iptm"] - propensity(y, n)["iptm"]),
        )
        winners = robust_pairs(x, y)["iptm"]
        for lid in lids:
            for case_id in [n, *winners["top10_lost"], *winners["top10_gained"]]:
                add(lid, case_id, runs[lid]["cases"][case_id]["top"])
    return plan


def geometry_case(raw, lid, n):
    c = raw["runs"][lid.removesuffix("/first")]["cases"][n]
    return c["before"] if lid.endswith("/first") else c


def pack_geometry(w, out, raw):
    import base64

    keys = {}
    arrays = {}
    for (lid, n), group in geometry_plan(raw).items():
        trial = geometry_case(raw, lid, n)
        if (
            not any(group.values())
            and trial["atom_keys_sha256"] in keys
            and all(trial["samples"][j]["xyz_sha256"] in arrays for j in group)
        ):
            continue
        rec, k, xyz, pae, pl = read_case(w / "runs" / lid / n)
        keys[rec["atom_keys_sha256"]] = k
        for j, full in group.items():
            for name, data in (("xyz", xyz), ("pae", pae), ("plddt", pl)):
                if name != "xyz" and not full:
                    continue
                h = rec["samples"][j][name + "_sha256"]
                arrays[h] = base64.b64encode(data[j].tobytes()).decode("ascii")
    xtal = {n: read(w / "xtal" / (n + ".json")) for n in PANEL}
    replay = dict(xtal=xtal, keys=keys, little_endian_f32=arrays)
    (out / REPLAY_B).write_bytes(
        gzip.compress(dumps(replay).encode(), compresslevel=6, mtime=0)
    )


def check_geometry(out, raw, compute=False):
    import base64

    saved = json.loads(gzip.decompress((out / REPLAY_B).read_bytes()))
    panel = raw["panel"]["crystals"]
    for h, v in saved["keys"].items():
        assert stable(v) == h
    arrays = {
        h: base64.b64decode(v, validate=True)
        for h, v in saved["little_endian_f32"].items()
    }
    assert all(sha(v) == h for h, v in arrays.items())
    references = {}
    for n in PANEL:
        atoms = saved["xtal"][n]
        assert stable(atoms) == panel[n]["atoms_sha256"]
        if compute:
            references[n] = geom(atoms, len(PANEL[n]) - 1)
            assert references[n]["ct"] == set(map(tuple, panel[n]["contacts"]))
    n_xyz = n_pae = paired = 0
    used = set()
    models = {}
    for (lid, n), group in geometry_plan(raw).items():
        case = geometry_case(raw, lid, n)
        keys = saved["keys"][case["atom_keys_sha256"]]
        total = sum(case["lengths"])
        for j, full in group.items():
            s = case["samples"][j]

            def data(field):
                k = s[field + "_sha256"]
                used.add(k)
                return arrays[k]

            assert len(data("xyz")) == 12 * len(keys)
            n_xyz += 1
            if full:
                assert len(data("pae")) == 4 * total * total and len(data("plddt")) > 0
                n_pae += 1
            if compute:
                import numpy as np

                coords = np.frombuffer(data("xyz"), dtype="<f4").reshape(-1, 3)
                g = geom(predicted(keys, coords), len(case["lengths"]) - 1)
                if (
                    case["engine"] in PREC
                    and case["mode"] in ("fp32", "bf16")
                    and n in PANEL
                ):
                    models[lid, n, j] = g
                assert g["ct"] == sample_contacts(s) and g["clash"] == s["clash_lt_1_5"]
                validate_number(g["nearest"], s["min_lt_5_A"], 1e-8)
                if n in references:
                    equivalent(quality(g, references[n]), s["crystal"])
                if lid == label("protenix", "bf16") and n in CLI_CONTROLS:
                    model = next(
                        m for m in raw["protenix_cli"][n]["models"] if m["sample"] == j
                    )
                    equivalent(
                        cli_geometry(
                            keys, coords, model["cif_coordinates"], references[n]
                        ),
                        model["geometry"],
                    )
                if full:
                    p = np.frombuffer(data("pae"), dtype="<f4").reshape(total, total)
                    score, detail = ip_sae(p, case["lengths"])
                    validate_number(score, s["ipsae"])
                    equivalent(detail, s["ipsae_detail"])
                e = case["engine"] if case["engine"] != "live" else "boltz"
                for m, field in (
                    ("fp32", "reference_geometry"),
                    ("bf16", "bf_geometry"),
                ):
                    if field not in case:
                        continue
                    base = label(e, m, case["seed"])
                    equivalent(
                        quality(g, models[base, n, j]), case[field]["matched"][j]
                    )
                    paired += 1
                    if j == case["top"]:
                        choice = raw["runs"][base]["cases"][n]["top"]
                        equivalent(
                            quality(g, models[base, n, choice]), case[field]["top"]
                        )
                        paired += 1
    assert used == set(arrays)
    print(
        "Measured geometry" if compute else "Checked array hashes",
        n_xyz,
        "poses",
        n_pae,
        "full PAE matrices",
        paired,
        "paired fits" if compute else "fits requested",
    )
    return saved["xtal"]


def restore_panel(w, out):
    raw = json.loads(gzip.decompress((out / RAW_B).read_bytes()))
    panel = raw["panel"]
    for name, h in read(out / B1)["file_sha256"].items():
        assert digest(out / name) == h, name
    xtal = check_geometry(out, raw)
    (w / "inputs").mkdir(exist_ok=True, parents=True)
    for n, atoms in xtal.items():
        write(w / "xtal" / (n + ".json"), atoms)
    for n, f in inputs(panel["crystals"]).items():
        assert make_files(w, n, f) == panel["files"][n]
    write(w / "panel.json", panel)


def live_repeatability(rows, ref):
    """Separate cross-run variability from precision-induced change before any fallback."""
    same = []
    for n in PANEL:
        a, b = ref[n], rows[n].get("before", rows[n])
        assert a["mode"] == b["mode"] and a["seed"] == b["seed"]
        assert a["atom_keys_sha256"] == b["atom_keys_sha256"]
        for s, t in zip(a["samples"], b["samples"], strict=True):
            same.append((n, s, t))
    return dict(
        n=len(same),
        identical_xyz=sum(x["xyz_sha256"] == y["xyz_sha256"] for _, x, y in same),
        identical_pae=sum(x["pae_sha256"] == y["pae_sha256"] for _, x, y in same),
        identical_plddt=sum(x["plddt_sha256"] == y["plddt_sha256"] for _, x, y in same),
        identical_contacts=sum(x["contacts"] == y["contacts"] for _, x, y in same),
        changed_choice=[
            n for n in PANEL if ref[n]["top"] != rows[n].get("before", rows[n])["top"]
        ],
        max_abs_iptm=max(abs(x["iptm"] - y["iptm"]) for _, x, y in same),
        max_abs_DockQ=max(
            abs(x["crystal"]["DockQ"] - y["crystal"]["DockQ"]) for _, x, y in same
        ),
        regressions=[
            n + "/" + str(x["sample"])
            for n, x, y in same
            if violates(y["crystal"], x["crystal"])
        ],
    )


def inspect_cases(w, args, names):
    """Score an independent one-case run without requiring a completed full panel."""
    root = w / args.stage
    d = root / label(args.engine, args.mode, args.seed)
    proc = read(d / "process.json")
    assert proc["exit_code"] == 0
    for n in names:
        crystal = (
            geom(read(w / "xtal" / (n + ".json")), len(PANEL[n]) - 1)
            if n in PANEL
            else None
        )
        ref = None
        if (
            args.engine in PREC
            and args.mode in PREC[args.engine]
            and args.mode != "fp32"
            and n in PANEL
        ):
            other = root / label(args.engine, "fp32", args.seed)
            if (other / (n + ".json")).exists():
                assert read(other / "process.json")["exit_code"] == 0
                ref = annotate(other / n, crystal)
        obs, _ = annotate(d / n, crystal, ref)
        answer = dict(
            name=n,
            mode=args.mode,
            engine=args.engine,
            seed=args.seed,
            exit_code=proc["exit_code"],
            selected=obs["top"],
            meter=obs["meter"],
            samples=[],
        )
        for s in obs["samples"]:
            answer["samples"].append(
                {
                    k: s[k]
                    for k in (
                        "sample",
                        "iptm",
                        "ptm",
                        "plddt",
                        "rank_score",
                        "pair_ag",
                        "ipsae",
                        "xyz_sha256",
                        "pae_sha256",
                    )
                }
                | dict(contacts=len(s["contacts"]), crystal=s.get("crystal"))
            )
        if ref is not None:
            base = ref[0]
            assert (
                base["feature_sha256"] == obs["feature_sha256"]
                and base["rng_start"] == obs["rng_start"]
            )
            answer["comparison"] = [
                compare_one(base, obs, j) for j in (*range(SAMPLES), "top")
            ]
        print(dumps(answer))


def forward_control(raw):
    """An independently instrumented repeat of the first measured Protenix BF16 case."""
    probe = raw["protenix_dtype"]
    p = probe["process"]
    env = probe["env"]
    d = env["forward_probe"]
    assert (
        p["exit_code"] == 0
        and p["group"] == "1VFB"
        and p["mode"] == env["ac"] == "bf16"
    )
    assert (
        p["seed"] == SEED
        and env["deterministic"]
        and env["triangle"] == ["torch", "torch"]
    )
    assert (
        d["autocast"]
        and d["autocast_dtype"] == "torch.bfloat16"
        and d["linear_output_dtypes"].get("torch.bfloat16", 0) > 0
    )
    assert not d["tf32"] and not d["cudnn_tf32"] and d["matmul"] == "highest"
    main = raw["runs"][label("protenix", "bf16")]
    assert main["env"]["assets"] == env["assets"]
    a, b = probe["case"], main["cases"]["1VFB"]
    panel = raw["panel"]
    check_record(a, inputs(panel["crystals"]), panel)
    assert all(
        a[k] == b[k]
        for k in ("seed", "feature_sha256", "rng_start", "rng_end", "atom_keys_sha256")
    )
    scores = list(zip(a["samples"], b["samples"], strict=True))
    return dict(
        repeat=probe,
        identical_xyz=sum(u["xyz_sha256"] == v["xyz_sha256"] for u, v in scores),
        max_abs_iptm=max(abs(u["iptm"] - v["iptm"]) for u, v in scores),
        same_selected=a["top"] == b["top"],
    )


CLI_CONTROLS = ("2PTC", "1VFB")


def cli_argv(n):
    return [
        "-m",
        "runner.inference",
        "--input_json_path",
        f"inputs/{n}.json",
        "--dump_dir",
        f"cli/{n}",
        "--seeds",
        str(SEED),
        "--use_msa",
        "false",
        "--use_template",
        "false",
        "--use_rna_msa",
        "false",
        "--num_workers",
        "0",
        "--model.N_cycle",
        "10",
        "--sample_diffusion.N_step",
        "200",
        "--sample_diffusion.N_sample",
        "3",
        "--need_atom_confidence",
        "true",
        "--deterministic",
        "true",
        "--triangle_attention",
        "torch",
        "--triangle_multiplicative",
        "torch",
        "--enable_tf32",
        "false",
        "--dtype",
        "bf16",
    ]


def cli_run(w):
    """Separate uninstrumented official CLI processes for two low-score controls."""
    env = dict(os.environ, LAYERNORM_TYPE="torch", CUBLAS_WORKSPACE_CONFIG=":4096:8")
    assert env["CUDA_VISIBLE_DEVICES"].isdigit()
    p = read(w / "panel.json")
    for n in CLI_CONTROLS:
        ip = n + ".json"
        ih = digest(w / "inputs" / ip)
        assert ih == p["files"][n][ip]
        folder = w / "cli" / n
        args = cli_argv(n)
        t = time.perf_counter_ns()
        ret = subprocess.run([sys.executable, *args], cwd=w, env=env)
        write(
            folder / "process.json",
            dict(
                argv=args,
                input_sha256=ih,
                elapsed_ns=time.perf_counter_ns() - t,
                exit_code=ret.returncode,
            ),
        )
        ret.check_returncode()
        assert (
            len(list(folder.rglob(n + "_summary_confidence_sample_*.json"))) == SAMPLES
        )


def collect_cli(w):
    import gemmi

    result = {}
    for n in CLI_CONTROLS:
        d = w / "cli" / n
        crystal = geom(read(w / "xtal" / (n + ".json")), len(PANEL[n]) - 1)
        r, keys, xyz, _, _ = read_case(w / "runs" / label("protenix", "bf16") / n)
        rows = []
        for rank, j in enumerate(ordered(r["samples"])):
            (f,) = d.rglob(f"{n}_summary_confidence_sample_{rank}.json")
            cif = f.with_name(f"{n}_sample_{rank}.cif")
            b = gemmi.cif.read_file(str(cif)).sole_block()
            tab = b.find(
                "_atom_site.",
                "label_asym_id label_seq_id label_atom_id Cartn_x Cartn_y Cartn_z".split(),
            )
            chains, coords, identifiers = {}, [], []
            for c, i, atom, x, y, z in tab:
                identifiers.append(
                    (chains.setdefault(c, len(chains)), int(i) - 1, atom)
                )
                coords.append((float(x), float(y), float(z)))
            assert stable(identifiers) == stable(keys)
            rows.append(
                dict(
                    sample=j,
                    rank=rank,
                    summary=f.read_bytes().decode(),
                    summary_sha256=digest(f),
                    cif_sha256=digest(cif),
                    atom_keys_sha256=stable(keys),
                    n_atoms=len(keys),
                    cif_coordinates=coords,
                    cif_coordinates_sha256=stable(coords),
                    geometry=cli_geometry(keys, xyz[j], coords, crystal),
                )
            )
        result[n] = dict(process=read(d / "process.json"), models=rows)
    return result


def native_control(raw):
    cli = raw["protenix_cli"]
    results = {}
    assert set(cli) == set(CLI_CONTROLS)
    for n in CLI_CONTROLS:
        c = cli[n]
        p = c["process"]
        assert p["exit_code"] == 0 and p["argv"] == cli_argv(n)
        assert p["input_sha256"] == raw["panel"]["files"][n][n + ".json"]
        ref = raw["runs"][label("protenix", "bf16")]["cases"][n]
        rows = []
        for j, (u, i) in enumerate(
            zip(c["models"], ordered(ref["samples"]), strict=True)
        ):
            assert (
                u["rank"] == j
                and u["sample"] == i
                and sha(u["summary"]) == u["summary_sha256"]
            )
            assert u["atom_keys_sha256"] == ref["atom_keys_sha256"]
            assert (
                stable(u["cif_coordinates"]) == u["cif_coordinates_sha256"]
                and len(u["cif_coordinates"]) == u["n_atoms"]
            )
            obs = json.loads(u["summary"])
            scores = {
                k: float(obs[k]) for k in ("plddt", "ptm", "iptm", "ranking_score")
            }
            delta = {k: v - ref["samples"][i][k] for k, v in scores.items()}
            rows.append(
                dict(
                    **{
                        k: v
                        for k, v in u.items()
                        if k not in ("summary", "cif_coordinates")
                    },
                    scores=scores,
                    delta=delta,
                )
            )
        results[n] = dict(process=p, models=rows)
    return results


def dtype_probe(model, scaled=()):
    """Collect actual linear output types, without reading values back from the accelerator."""
    import torch

    observations = dict(
        parameter_dtype=str(next(model.parameters()).dtype), linear={}, scaled_mm={}
    )

    def observe_linear(module, inputs, value):
        key = str(value.dtype)
        seen = observations["linear"]
        seen[key] = seen.get(key, 0) + 1

    def observe_scaled(module, inputs, value):
        key = str(module.w.dtype) + "->" + str(value.dtype)
        seen = observations["scaled_mm"]
        seen[key] = seen.get(key, 0) + 1

    handles = [
        m.register_forward_hook(observe_linear)
        for m in model.modules()
        if isinstance(m, torch.nn.Linear)
    ]
    handles.extend(m.register_forward_hook(observe_scaled) for m in scaled)

    def finish():
        for h in handles:
            h.remove()
        observations.update(
            matmul=torch.get_float32_matmul_precision(),
            tf32=torch.backends.cuda.matmul.allow_tf32,
            cudnn_tf32=torch.backends.cudnn.allow_tf32,
        )
        return observations

    return finish


def cli_geometry(keys, xyz, coords, crystal):
    import numpy as np

    q = np.array(coords, dtype=float)
    assert q.shape == xyz.shape == (len(keys), 3)
    alt = geom(predicted(keys, q), crystal["ng"])
    measured = geom(predicted(keys, xyz), crystal["ng"])
    lengths = np.linalg.norm(q - xyz, axis=1)
    return dict(
        crystal=quality(alt, crystal),
        versus_wrapper=quality(alt, measured),
        contact_symdiff=len(alt["ct"] ^ measured["ct"]),
        max_coordinate_difference_A=float(np.max(np.abs(xyz - q))),
        max_atom_shift_A=float(lengths.max()),
        max_shift_atom=keys[int(lengths.argmax())],
        mean_atom_shift_A=float(lengths.mean()),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "action",
        choices=[
            "verify",
            "geometry",
            "restore_panel",
            "curate",
            "boltz",
            "build_layernorm",
            "native_cli",
            "protenix",
            "chai",
            "openfold",
            "crosscheck",
            "inspect",
            "live",
            "report",
        ],
    )
    ap.add_argument("--inner", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--work", type=Path, default=Path.cwd())
    ap.add_argument("--out", type=Path, default=Path("evidence/codex_w11"))
    ap.add_argument("--engine", default="boltz")
    ap.add_argument("--mode", default="bf16")
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--cycles", type=int)
    ap.add_argument("--samples", type=int, default=SAMPLES)
    ap.add_argument(
        "--group",
        default="all",
        help="all, pairs, precision, or comma-separated case IDs",
    )
    ap.add_argument(
        "--stage",
        default="runs",
        help="Use a separate output tree for single-case replays",
    )
    args = ap.parse_args()
    w = args.work.absolute()
    if args.action == "crosscheck":
        return crosscheck(args, w)
    if args.action == "curate":
        return curate(w)
    if args.action == "native_cli":
        return cli_run(w)
    if args.action == "build_layernorm":
        return build_layernorm(w)
    if args.action in ("verify", "geometry"):
        return verify(args.out, args.action == "geometry")
    if args.action == "restore_panel":
        return restore_panel(w, args.out)
    if args.action == "report":
        return report(w, args.out)
    data = read(w / "panel.json")
    fixtures = inputs(data["crystals"])
    names = {
        "all": list(fixtures),
        "pairs": list(fixtures)[:30],
        "precision": list(PANEL),
    }.get(args.group, args.group.split(","))
    for n in names:
        assert n in fixtures
        for k, h in data["files"][n].items():
            assert digest(w / "inputs" / k) == h
    if args.action == "inspect":
        return inspect_cases(w, args, names)
    out = w / args.stage / args.action / (args.mode + "_" + str(args.seed))
    out.mkdir(exist_ok=True, parents=True)
    if not args.inner:
        t = time.perf_counter_ns()
        result = subprocess.run([sys.executable, "-u", *sys.argv, "--inner"])
        stop = time.perf_counter_ns()
        write(
            out / "process.json",
            dict(
                group=args.group,
                seed=args.seed,
                mode=args.mode,
                engine=args.action,
                exit_code=result.returncode,
                elapsed_ns=stop - t,
            ),
        )
        raise SystemExit(result.returncode)
    if args.action == "boltz":
        return boltz_run(args, w, names, fixtures, out)
    if args.action == "protenix":
        return protenix_run(args, w, names, fixtures, out)
    if args.action == "chai":
        return chai_run(args, w, names, fixtures, out)
    if args.action == "openfold":
        return openfold_run(args, w, names, fixtures, out)
    if args.action == "live":
        return live_run(args, w, names, fixtures, out)
    raise ValueError(args.action)


if __name__ == "__main__":
    main()
