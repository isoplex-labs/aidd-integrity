#!/usr/bin/env python3
"""W9. Cofactor tokens, final-head masking and conditional coordinate probes.

Embargoed research example. Keep local until coordinated release.
With no arguments, verify the archived evidence offline using Python 3.11+.
Run demo --work NEW_DIRECTORY inside the pinned Boltz environment for the
embedded cases. The demonstration needs the local Boltz cache and a single
visible accelerator. The full, three-engine replay is described in the README.
Rank and draw indices start at zero. The direct-head interventions keep
the remaining model state fixed. They are diagnostic, not experimental IC50s.
"""

from __future__ import annotations

from pathlib import Path

import os, sys, json, hashlib, math, csv, io, time, re, statistics, argparse, subprocess

from importlib.metadata import version

from collections import Counter

SEED = 42
PART = "A"
AUDIT = "w9_metalloprotein_audit.json"
TABLE = "w9_metalloprotein_table.csv"
DRAWS = "w9_metalloprotein_draws.csv"
REPEATS = "w9_metalloprotein_repeats.csv"
EXPECTED = {
    "w9_metalloprotein_audit.json": "aab774d8beedc093fddc797f7789f4c5cb0792554c1827d77d65b863ad984ef9",
    "w9_metalloprotein_table.csv": "5acf58b1543e65e618d4afbc6e329063ae88fb66d9ef0b78de211adf58f9718f",
    "w9_metalloprotein_draws.csv": "4c5b851f14d3f8a8e4dff0bd5f10802ff6adee3d5cfa04247b2b44298f3e6dea",
    "w9_metalloprotein_repeats.csv": "14367228686ee522e9c3f5f46ad60a705a45af7d840e745c09de8ad1884ab413",
    "environment.json": "2501233f58cf04e18f0ca87cf0bdd1f344422d5c2ec2c8dc70f20abb3a2d566b",
}
DEMO = [
    (
        {
            "part": "A",
            "id": "repeat42_b_a_3nxu_on",
            "engine": "boltz",
            "fixture": "3NXU",
            "file": "a_3nxu_on.yaml",
            "input_sha256": "be522e28c4507e2a4249cb28c417f0964256694b89fd27f97039c17e52b4a6d3",
            "metal": True,
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "repeat_of": "b_a_3nxu_on",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "MAYGTHSHGLFKKLGIPGPTPLPFLGNILSYHKGFCMFDMECHKKYGKVWGFYDGQQPVLAITDPDMIKTVLVKECYSVFTNRRPFGPVGFMKSAISIAEDEEWKRLRSLLSPTFTSGKLKEMVPIIAQYGDVLVRNLRREAETGKPVTLKDVFGAYSMDVITSTSFGVNIDSLNNPQDPFVENTKKLLRFDFLDPFFLSITVFPFLIPILEVLNICVFPREVTNFLRKSVKRMKESRLEDTQKHRVDFLQLMIDSQNSKETESHKALSDLELVAQSIIFIFAGYETTSSVLSFIMYELATHPDVQQKLQEEIDAVLPNKAPPTYDTVLQMEYLDMVVNETLRLFPIAMRLERVCKKDVEINGMFIPKGVVVMIPSYALHRDPKYWTEPEKFLPERFSKKNKDNIDPYIYTPFGSGPRNCIGMRFALMNMKLALIRVLQNFSFKPCKETQIPLKLSLGGLLQPEKPVVLKVESRDGTVSGAHHHH\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: "
        "CC(C)c1nc(cs1)CN(C)C(=O)N[C@@H](C(C)C)C(=O)N[C@@H](Cc2ccccc2)C[C@@H]([C@H](Cc3ccccc3)NC(=O)OCc4cncs4)O\n"
        "- ligand:\n"
        "    id: C\n"
        "    ccd: HEM\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "A",
            "id": "repeat42_b_a_3nxu_off",
            "engine": "boltz",
            "fixture": "3NXU",
            "file": "a_3nxu_off.yaml",
            "input_sha256": "79b09ca2e3911585e1afe7415046e218e5440b3dd252fae4b4885f83b87109ec",
            "metal": False,
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "repeat_of": "b_a_3nxu_off",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "MAYGTHSHGLFKKLGIPGPTPLPFLGNILSYHKGFCMFDMECHKKYGKVWGFYDGQQPVLAITDPDMIKTVLVKECYSVFTNRRPFGPVGFMKSAISIAEDEEWKRLRSLLSPTFTSGKLKEMVPIIAQYGDVLVRNLRREAETGKPVTLKDVFGAYSMDVITSTSFGVNIDSLNNPQDPFVENTKKLLRFDFLDPFFLSITVFPFLIPILEVLNICVFPREVTNFLRKSVKRMKESRLEDTQKHRVDFLQLMIDSQNSKETESHKALSDLELVAQSIIFIFAGYETTSSVLSFIMYELATHPDVQQKLQEEIDAVLPNKAPPTYDTVLQMEYLDMVVNETLRLFPIAMRLERVCKKDVEINGMFIPKGVVVMIPSYALHRDPKYWTEPEKFLPERFSKKNKDNIDPYIYTPFGSGPRNCIGMRFALMNMKLALIRVLQNFSFKPCKETQIPLKLSLGGLLQPEKPVVLKVESRDGTVSGAHHHH\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: "
        "CC(C)c1nc(cs1)CN(C)C(=O)N[C@@H](C(C)C)C(=O)N[C@@H](Cc2ccccc2)C[C@@H]([C@H](Cc3ccccc3)NC(=O)OCc4cncs4)O\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
]


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def filehash(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def dump(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def check_device():
    import torch

    assert len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) == 1
    assert torch.cuda.device_count() == 1
    return dict(
        torch=torch.__version__,
        cuda=torch.version.cuda,
        accelerator=torch.cuda.get_device_name(),
        python=sys.version.split()[0],
        gemmi=version("gemmi"),
        rdkit=version("rdkit"),
    )


# Observe inference. Forward unmodified native results to upstream writers.
def run_boltz(job, input_path, out):
    """Observe native CLI calls. Counterfactual head calls always return the original native output."""
    import numpy as np
    import torch
    from boltz.data.crop.affinity import AffinityCropper
    from boltz.data.types import StructureV2
    from boltz.main import cli
    from boltz.model.models.boltz2 import Boltz2
    from boltz.model.modules.affinity import AffinityModule

    case = input_path.stem
    obs = {"versions": dict(**check_device(), boltz=version("boltz")), "heads": []}
    assert obs["versions"]["boltz"] == "2.2.1"
    root = out / ("boltz_results_" + case)
    pred = root / "predictions" / case
    crop = AffinityCropper.crop
    step = Boltz2.predict_step
    forward = AffinityModule.forward
    pre = pred / f"pre_affinity_{case}.npz"
    crops = []
    head_coords = []

    def tensor_hash(v):
        return sha(v.detach().contiguous().view(torch.uint8).cpu().numpy().tobytes())

    def watch_crop(self, *args, **kwargs):
        raw = args[0] if args else kwargs["data"]
        result = crop(self, *args, **kwargs)
        crops.append((raw.tokens.copy(), result.tokens.copy(), result.bonds.copy()))
        return result

    def watch_head(self, *args, **kwargs):
        received = []

        def observe_pair(module, pos, kw):
            m = kw["pair_mask"][0].detach()
            received.append(m.bool().cpu().numpy())

        hook = self.pairformer_stack.register_forward_pre_hook(observe_pair, with_kwargs=True)
        try:
            native = forward(self, *args, **kwargs)
        finally:
            hook.remove()
        [mask] = received
        st = StructureV2.load(pre)
        cfg = obs["stage2"]
        ids = cfg["source_atom_indices"]
        x = kwargs["x_pred"]
        feats = kwargs["feats"]
        atom_mask = feats["atom_pad_mask"][0].bool()
        valid = feats["token_pad_mask"][0].bool()
        mol_type = feats["mol_type"][0][valid].cpu().numpy()
        lig = feats["affinity_token_mask"][0][valid].bool().cpu().numpy()
        rec = mol_type == 0
        n = len(lig)
        inside = mask[:n, :n]
        assert np.array_equal(
            inside, lig[:, None] & rec[None, :] | rec[:, None] & lig[None, :] | lig[:, None] & lig[None, :]
        )
        assert not mask[n:, :].any() and (not mask[:, n:].any())
        nonbinder = ~lig & ~rec
        orig = x[0, 0, atom_mask].detach().float().cpu().numpy().copy()
        head_coords.append(orig)
        requested = st.atoms["coords"][ids].copy()
        assert len(ids) == int(atom_mask.sum())
        lock = x.clone()
        lock[0, 0, atom_mask] = torch.as_tensor(requested, device=x.device, dtype=x.dtype)
        assert np.array_equal(lock[0, 0, atom_mask].float().cpu().numpy(), requested)

        def extract(y):
            return dict(
                value=y["affinity_pred_value"].item(), probability=y["affinity_logits_binary"].sigmoid().item()
            )

        def replay(v):
            return extract(forward(self, *args, **dict(kwargs, x_pred=v)))

        def shift(chain_ids):
            selected = [j for j, t in enumerate(cfg["atom_chain"]) if t in chain_ids]
            assert selected
            v = x.clone()
            v[0, 0, selected, 0] += 20.0
            return replay(v)

        m = dict(
            native=extract(native),
            locked=replay(lock),
            token_pairs=int(inside.sum()),
            direct_nonbinder_pairs=int(inside[nonbinder, :].sum() + inside[:, nonbinder].sum()),
            nonbinder_token_indices=np.flatnonzero(nonbinder).tolist(),
            observed_pair_mask_sha256=sha(inside.tobytes()),
            z_sha256=tensor_hash(kwargs["z"]),
            s_sha256=tensor_hash(kwargs["s_inputs"]),
            x_sha256=sha(orig.tobytes()),
            locked_x_sha256=sha(requested.tobytes()),
        )
        m["ligand_shift_x20"] = shift(["B"])
        if nonbinder.any():
            m["cofactor_shift_x20"] = shift(set(cfg["atom_chain"]) - {"A", "B"})
            z = kwargs["z"][0]
            ni = np.flatnonzero(nonbinder).tolist()
            m["cofactor_z_nonzero"] = int(
                torch.count_nonzero(z[ni]).item() + torch.count_nonzero(z[:, ni]).item()
            )
        obs["heads"].append(m)
        return native

    def watch_step(self, batch, batch_idx, dataloader_idx=0):
        assert batch["record"][0].id == case
        second = bool(self.affinity_prediction)
        stage = "stage2" if second else "stage1"
        path = pre if second else root / "processed" / "structures" / (case + ".npz")
        st = StructureV2.load(path)
        cfg = obs[stage] = dict(
            steps=self.predict_args["sampling_steps"],
            recycles=self.predict_args["recycling_steps"],
            samples=self.predict_args["diffusion_samples"],
            steering=self.steering_args.copy(),
            input_npz_sha256=filehash(path),
            atoms=len(st.atoms),
            cpu_rng=tensor_hash(torch.get_rng_state()),
            cuda_rng=tensor_hash(torch.cuda.get_rng_state()),
        )
        names = list(map(str, st.atoms["name"]))
        chains = []
        for ch in st.chains:
            assert int(ch["atom_idx"]) == len(chains)
            chains.extend([str(ch["name"])] * int(ch["atom_num"]))
        assert len(chains) == len(names)
        cfg["chain_sizes"] = {str(c["name"]): int(c["atom_num"]) for c in st.chains}
        cfg["inter_chain_bonds"] = []
        for b in st.bonds:
            ai, aj = (int(b["atom_1"]), int(b["atom_2"]))
            if chains[ai] != chains[aj]:
                cfg["inter_chain_bonds"].append(
                    [
                        chains[ai],
                        int(b["res_1"]),
                        names[ai],
                        ai,
                        chains[aj],
                        int(b["res_2"]),
                        names[aj],
                        aj,
                        int(b["type"]),
                    ]
                )
        valid_atoms = batch["atom_pad_mask"][0].bool()
        valid_tokens = batch["token_pad_mask"][0].bool()
        atom_token = batch["atom_to_token"][0, valid_atoms].argmax(-1).cpu().numpy()
        if second:
            [(raw, tokens, tb)] = crops
            ids = [k for t in tokens for k in range(int(t["atom_idx"]), int(t["atom_idx"] + t["atom_num"]))]
            assert ids == sorted(set(ids))
            assert np.array_equal(atom_token, np.repeat(np.arange(len(tokens)), tokens["atom_num"]))
            for field, key in [
                ("asym_id", "asym_id"),
                ("res_idx", "residue_index"),
                ("mol_type", "mol_type"),
                ("affinity_mask", "affinity_token_mask"),
            ]:
                assert np.array_equal(tokens[field], batch[key][0, valid_tokens].cpu().numpy()), key
            cfg["pre_affinity_coord_sha256"] = sha(st.atoms["coords"].tobytes())
            assert cfg["pre_affinity_coord_sha256"] == obs["stage1"]["selected_sha256"]
            cfg["source_atom_indices"] = ids
            cfg["atom_chain"] = [chains[i] for i in ids]
            cfg["tokens_before"] = len(raw)
            cfg["tokens_retained"] = len(tokens)
            cfg["token_fields"] = [
                "original_token",
                "chain",
                "residue0",
                "resname",
                "first_source_atom",
                "natom",
                "binder",
                "atom_names",
            ]
            cfg["tokens"] = [
                [
                    int(t["token_idx"]),
                    chains[int(t["atom_idx"])],
                    int(t["res_idx"]),
                    str(t["res_name"]),
                    int(t["atom_idx"]),
                    int(t["atom_num"]),
                    bool(t["affinity_mask"]),
                    names[int(t["atom_idx"]) : int(t["atom_idx"] + t["atom_num"])],
                ]
                for t in tokens
            ]
            cfg["cropped_interchain_token_bonds"] = [
                [int(i), int(j), int(k)] for i, j, k in tb if raw[i]["asym_id"] != raw[j]["asym_id"]
            ]
        else:
            ids = list(range(len(names)))
            cfg["ligand_names"] = [s for i, s in enumerate(names) if chains[i] == "B"]
        assert len(ids) == int(valid_atoms.sum())
        cfg["actual_cross_edges"] = []
        for c, ri, a, ai, d, rj, b, aj, typ in cfg["inter_chain_bonds"]:
            if ai in ids and aj in ids:
                i, j = map(int, [atom_token[ids.index(ai)], atom_token[ids.index(aj)]])
                cfg["actual_cross_edges"].append([a, b, i, j, batch["token_bonds"][0, i, j].float().tolist()])
        result = step(self, batch, batch_idx, dataloader_idx)
        assert not result["exception"]
        xs = result["coords"][:, result["masks"][0].bool()].detach().float().cpu().numpy()
        assert xs.shape == (cfg["samples"], len(ids), 3) and np.isfinite(xs).all()
        cfg["draw_hashes"] = [sha(x.tobytes()) for x in xs]
        cfg["metrics"] = {
            k: result[k].float().tolist()
            for k in ["confidence_score", "iptm", "complex_plddt", "ligand_iptm", "ptm"]
            if k in result
        }
        order = torch.argsort(result["iptm" if second else "confidence_score"], descending=True).tolist()
        cfg["draw_by_rank"] = order
        cfg["selected_sha256"] = cfg["draw_hashes"][order[0]]
        if second:
            assert len(head_coords) == 2 and all((np.array_equal(xs[order[0]], z) for z in head_coords))
            assert not self.affinity_mw_correction
        np.save(out / (stage + ".npy"), xs)
        return result

    import boltz.main as driver
    from functools import partial

    default_steering = driver.BoltzSteeringParams
    if job.get("gd_steps", 20) != 20:
        driver.BoltzSteeringParams = partial(default_steering, num_gd_steps=job["gd_steps"])
    AffinityCropper.crop = watch_crop
    Boltz2.predict_step = watch_step
    AffinityModule.forward = watch_head
    cmd = [
        "predict",
        str(input_path),
        "--out_dir",
        str(out),
        "--cache",
        os.environ["BOLTZ_CACHE"],
        "--seed",
        str(SEED),
        "--diffusion_samples",
        str(job["samples"]),
        "--sampling_steps",
        str(job["steps"]),
        "--diffusion_samples_affinity",
        "5",
        "--sampling_steps_affinity",
        "200",
        "--num_workers",
        "0",
        "--preprocessing-threads",
        "1",
        "--devices",
        "1",
    ]
    if job["potentials"]:
        cmd.append("--use_potentials")
    try:
        cli.main(args=cmd, standalone_mode=False)
    finally:
        driver.BoltzSteeringParams = default_steering
        AffinityCropper.crop = crop
        Boltz2.predict_step = step
        AffinityModule.forward = forward
        dump(out / "trace.json", obs)
    if job["affinity"] and (pred / f"affinity_{case}.json").is_file():
        scores = read(pred / f"affinity_{case}.json")
        obs["reported"] = scores
        for mode in ["native", "locked"]:
            value = statistics.mean((h[mode]["value"] for h in obs["heads"]))
            prob = statistics.mean((h[mode]["probability"] for h in obs["heads"]))
            if mode == "native":
                assert abs(value - scores["affinity_pred_value"]) < 1e-06
                assert abs(prob - scores["affinity_probability_binary"]) < 1e-06
                value, prob = (scores["affinity_pred_value"], scores["affinity_probability_binary"])
            obs[mode] = {"affinity_pred_value": value, "pIC50": 6 - value, "affinity_probability_binary": prob}
        dump(out / "trace.json", obs)


# Small live reproduction using the embedded primary inputs.
def minimal_readout(job, folder, tr):
    first = tr["stage1"]
    sample = first["draw_by_rank"][0]
    m = first["metrics"]
    v = dict(
        input_sha256=job["input_sha256"],
        coord_sha256=first["selected_sha256"],
        pLDDT=100 * m["complex_plddt"][sample],
        ipTM=m["iptm"][sample],
        confidence_score=m["confidence_score"][sample],
    )
    if tr["heads"]:
        v.update(native=tr["native"], locked=tr["locked"])
    v.update(ligand_shift_changed=[h["native"] != h["ligand_shift_x20"] for h in tr["heads"]])
    if job["metal"]:
        v.update(
            cofactor_atoms=tr["stage2"]["atom_chain"].count("C"),
            direct_pairs=[h["direct_nonbinder_pairs"] for h in tr["heads"]],
            cofactor_shift_unchanged=[h["native"] == h["cofactor_shift_x20"] for h in tr["heads"]],
        )
    return v


def combine_demo(results):
    out = dict(seed=SEED, runs=results)
    on, off = [results["b_a_3nxu_" + t] for t in ("on", "off")]
    out["on_minus_off_pIC50"] = on["native"]["pIC50"] - off["native"]["pIC50"]
    return out


def standalone(root):
    """A real primary case, embedded verbatim. Does not read the evidence folder."""
    root.mkdir(parents=True, exist_ok=False)
    os.chdir(root)
    Path("inputs").mkdir()
    result = {}
    for j, body in DEMO:
        assert sha(body.encode()) == j["input_sha256"]
        (Path("inputs") / j["file"]).write_bytes(body.encode())
        logged_run(j)
        log = read("logs/" + j["id"] + ".json")
        if log["returncode"] != 0:
            raise SystemExit("Inspect child logs for " + j["id"])
        path = Path("runs") / j["id"]
        trace = read(path / "trace.json")
        if not trace.get("stage1"):
            raise SystemExit("Exit zero but no coordinates for " + j["id"])
        item = minimal_readout(j, path, trace)
        item.update(exit_code=log["returncode"], stderr=log["stderr"], stdout=log["stdout"])
        result[j["repeat_of"]] = item
    report = combine_demo(result)
    dump("demo.json", report)
    print(json.dumps(report, indent=2))


def run_chai(job, input_path, out):
    import numpy as np
    import torch, random
    from chai_lab import chai1
    from chai_lab.ranking.rank import get_scores

    random.seed(SEED)
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    obs = {"versions": dict(**check_device(), chai_lab=version("chai_lab"))}
    assert obs["versions"]["chai_lab"] == "0.6.1"
    make = chai1.make_all_atom_feature_context

    def traced(*a, **kw):
        context = make(*a, **kw)
        st = context.structure_context
        obs["tokens"] = int(st.num_tokens)
        names = st.atom_ref_name
        obs["atoms"] = len(names)
        chains = st.token_asym_id[st.atom_token_index].tolist()
        obs["nonprotein_atom_names"] = {
            str(k): [name for name, j in zip(names, chains) if j == k] for k in sorted(set(chains))[1:]
        }
        obs["inter_chain_bonds"] = []
        a, b = st.atom_covalent_bond_indices
        for i, j in zip(a.tolist(), b.tolist()):
            if chains[i] != chains[j]:
                obs["inter_chain_bonds"].append(
                    [
                        chains[i],
                        int(st.token_residue_index[st.atom_token_index[i]]) + 1,
                        names[i],
                        i,
                        chains[j],
                        names[j],
                        j,
                    ]
                )
        return context

    chai1.make_all_atom_feature_context = traced
    constraint = None
    if job.get("constraint"):
        constraint = Path("inputs") / job["constraint"]
        assert filehash(constraint) == job["constraint_sha256"]
    try:
        cand = chai1.run_inference(
            fasta_file=input_path,
            output_dir=out / "predictions",
            constraint_path=constraint,
            use_esm_embeddings=True,
            use_msa_server=False,
            use_templates_server=False,
            num_trunk_recycles=3,
            num_diffn_timesteps=job["steps"],
            num_diffn_samples=job["samples"],
            num_trunk_samples=1,
            seed=SEED,
            device="cuda:0",
            low_memory=True,
        )
        obs["draws"] = []
        for i, path in enumerate(cand.cif_paths):
            scores = get_scores(cand.ranking_data[i])
            obs["draws"].append(
                dict(
                    file=path.name,
                    plddt_100=float(cand.plddt[i, : obs["tokens"]].mean()) * 100,
                    scores={k: v.tolist() for k, v in scores.items()},
                )
            )
    finally:
        chai1.make_all_atom_feature_context = make
        dump(out / "trace.json", obs)


def run_protenix(job, input_path, out):
    import torch
    from runner import inference
    from runner.dumper import DataDumper
    from protenix.data.inference.json_to_feature import SampleDictToFeatures

    obs = {"versions": dict(**check_device(), protenix=version("protenix"))}
    assert obs["versions"]["protenix"] == "2.0.0"
    original = SampleDictToFeatures.get_feature_dict
    writer = DataDumper.dump

    def watch_features(self, *args, **kw):
        result = original(self, *args, **kw)
        feats, atoms, tokens = result
        obs["tokens"] = len(tokens)
        obs["atoms"] = len(atoms)
        obs["inter_chain_bonds"] = []
        for i, j, kind in atoms.bonds.as_array().tolist():
            if atoms.chain_id[i] != atoms.chain_id[j]:
                obs["inter_chain_bonds"].append(
                    [
                        str(atoms.chain_id[i]),
                        int(atoms.res_id[i]),
                        str(atoms.atom_name[i]),
                        i,
                        str(atoms.chain_id[j]),
                        int(atoms.res_id[j]),
                        str(atoms.atom_name[j]),
                        j,
                        int(kind),
                    ]
                )
        obs["feature_hashes"] = {
            k: sha(v.detach().cpu().contiguous().view(torch.uint8).numpy().tobytes())
            for k, v in feats.items()
            if torch.is_tensor(v) and v.ndim and v.numel() > 0
        }
        return result

    def capture_write(self, *args, **kw):
        if job.get("deterministic"):
            obs["deterministic_algorithms"] = torch.are_deterministic_algorithms_enabled()
            obs["cudnn_deterministic"] = torch.backends.cudnn.deterministic
            obs["workspace_config"] = os.environ.get("CUBLAS_WORKSPACE_CONFIG")
        d = kw["pred_dict"]
        coords = d["coordinate"].detach().float().cpu().numpy()
        obs["draw_hashes"] = [sha(row.tobytes()) for row in coords]
        obs["rank_by_draw"] = [int(x) for x in self._get_ranker_indices(data=d)]
        return writer(self, *args, **kw)

    SampleDictToFeatures.get_feature_dict = watch_features
    DataDumper.dump = capture_write
    argv = sys.argv
    sys.argv = [
        "inference",
        "--model_name",
        "protenix_base_default_v1.0.0",
        "--input_json_path",
        str(input_path),
        "--dump_dir",
        str(out / "result"),
        "--seeds",
        str(SEED),
        "--use_msa",
        "false",
        "--use_template",
        "false",
        "--num_workers",
        "0",
        "--sample_diffusion.N_sample",
        str(job["samples"]),
        "--sample_diffusion.N_step",
        str(job["steps"]),
        "--model.N_cycle",
        "10",
        "--need_atom_confidence",
        "true",
    ]
    if job.get("deterministic"):
        os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
        sys.argv.extend(["--deterministic", "true"])
    try:
        inference.run()
    finally:
        sys.argv = argv
        SampleDictToFeatures.get_feature_dict = original
        DataDumper.dump = writer
        obs["errors"] = [p.name for p in (out / "result" / "ERR").glob("*.txt")]
        dump(out / "trace.json", obs)


def run_child(job):
    global SEED
    SEED = job.get("seed", 42)
    out = Path("runs") / job["id"]
    out.mkdir(exist_ok=False, parents=True)
    path = Path("inputs") / job["file"]
    assert filehash(path) == job["input_sha256"]
    if job["engine"] == "boltz":
        run_boltz(job, path, out)
    elif job["engine"] == "chai":
        run_chai(job, path, out)
    elif job["engine"] == "protenix":
        run_protenix(job, path, out)
    else:
        raise ValueError(job["engine"])


def logged_run(job):
    run = job["id"]
    log = Path("logs") / run
    log.parent.mkdir(parents=True, exist_ok=True)
    assert not log.with_suffix(".json").exists() and not (Path("runs") / run).exists()
    start = time.monotonic()
    with log.with_suffix(".stdout").open("wb") as fo, log.with_suffix(".stderr").open("wb") as fe:
        ret = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "child", json.dumps(job)], stdout=fo, stderr=fe
        )
    elapsed = time.monotonic() - start
    info = {"returncode": ret.returncode, "elapsed_s": elapsed, "job": job}
    for stream in ["stdout", "stderr"]:
        data = log.with_suffix("." + stream).read_bytes()
        lines = data.decode(errors="replace").splitlines()
        warnings = [s for s in lines if re.search(r"(?:\bwarning\b|\w+Warning:)", s, re.I)]
        info[stream] = dict(
            sha256=sha(data),
            bytes=len(data),
            lf=data.count(b"\n"),
            lines=len(lines),
            warning_lines=len(warnings),
            nonempty_lines=sum(bool(s.strip()) for s in lines),
        )
    dump(log.with_suffix(".json"), info)
    print(run, ret.returncode, round(elapsed, 2), flush=True)


def fixed_cofactor_test(job, f, rec):
    """Compare native dock checks to a rigid overlay of the deposited cofactor(s). No re-docking."""
    sites = f["cofactors"]
    components = [c["ccd"] for c in sites]
    anchors = []
    co_xyz = []
    for i, z in enumerate(sites):
        for name, point in z["auth_xyz_A"].items():
            el = z["metal"] if name == z["atom"] else name[0]
            anchors.append((chr(67 + i), 1, z["ccd"], name, el))
            co_xyz.append(point)
    output = {}
    folder = Path("runs") / job["id"]
    names = f["names"]["smiles"]["ccd_by_index"]
    for row, meta, raw in output_stream(job, folder, rec["trace"]):
        if row["stage"] != "stage1":
            continue
        s = rec["samples"][row["rank"]]
        assert s["stage"] == "stage1" and row["coord_sha256"] == s["coord_sha256"]
        ligand = {}
        for i, t in enumerate(meta):
            if t[0] == "B":
                label = t[3].split("_")[0].upper() if job["engine"] == "chai" else t[3]
                ligand[rec["atom_mapping_to_ccd"][label]] = i
        ids = [ligand[n] for n in names]
        protein = [i for i, t in enumerate(meta) if t[0] == "A"]
        blockmeta = [meta[i] for i in protein] + anchors
        frames = {"pocket": f["pocket"]}
        if components == ["HEM"]:
            frames["heme_local"] = [
                int(r) for r, q in f["ca"].items() if min(math.dist(q, p) for p in co_xyz) <= 6.0
            ]
            frames["global"] = list(map(int, f["ca"]))
        observations = {}
        for name, residues in frames.items():
            xyz, error, ca = superpose(f, meta, raw, residues)
            mapped = s["ligand_xyz_A"] if name == "pocket" else s["heme_frames"][name]["ligand_A"]
            assert np.abs(xyz[ids] - mapped).max() < 1.0e-6
            ligand_mol = make_ligand(f["smiles"], xyz[ids])
            recxyz = np.concatenate([xyz[protein], np.array(co_xyz)])
            receptor = protein_block(blockmeta, recxyz, components)
            dock = dock_check(ligand_mol, receptor)
            observations[name] = dict(
                n_ca=len(ca),
                ca_rmsd_A=error,
                pb=dock,
                protein_cofactor_coord_sha256=sha(recxyz.astype("<f8").tobytes()),
            )
        # A separate test for equivalent protein donor labels. Residue-level proximity only.
        xyz, _, _ = superpose(f, meta, raw, f["pocket"])
        donor_distances = []
        for source, site in zip(sites, s["sites"], strict=True):
            coord = site["site_A"] if job["metal"] else source["xyz"]
            for u, aa, res, atom, d in source["protein_donors"]:
                choices = {"GLU": {"OE1", "OE2"}, "ASP": {"OD1", "OD2"}}.get(aa, {atom})
                options = [
                    (math.dist(coord, xyz[i]), t[3])
                    for i, t in enumerate(meta)
                    if t[0] == "A" and t[1] == u and t[3] in choices
                ]
                val, tag = min(options)
                donor_distances.append(
                    dict(
                        auth_metal=source["auth_seq"],
                        residue=aa,
                        auth_seq=res,
                        source_label=atom,
                        nearest_label=tag,
                        crystal_A=d,
                        d_or_proxy_A=val,
                    )
                )
        output[str(s["rank"])] = dict(
            coord_sha256=s["coord_sha256"], frames=observations, protein_donors=donor_distances
        )
    return output


def overlay_all(ids):
    fixtures = read("data/panel_A.json")
    for jid in ids:
        source = Path("scored") / (jid + ".json")
        target = Path("overlay") / source.name
        if not source.is_file() or target.exists():
            continue
        rec = read(source)
        if rec["job"]["part"] != "A" or rec["output_state"] != "scored":
            continue
        job = rec["job"]
        result = fixed_cofactor_test(job, fixtures[job["fixture"]], rec)
        dump(target, result)
        print(
            jid,
            "rigid cofactor overlay",
            sum(x["frames"]["pocket"]["pb"]["passed"] for x in result.values()),
            flush=True,
        )


# Coordinate analysis and independent chemistry checks.
def analysis_imports():
    global np, Chem, AllChem, gemmi, pd, PoseBusters, cdist, permutations, product
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
    import gemmi, pandas as pd
    from posebusters import PoseBusters
    from scipy.spatial.distance import cdist
    from itertools import permutations, product

    assert version("posebusters") == "0.7.0"


BACKBONE = {"N", "CA", "C", "O", "OXT"}


def packed(points):
    return np.round(np.asarray(points, dtype=float), 6).tolist()


def distance(x, y):
    return float(np.linalg.norm(np.asarray(x) - np.asarray(y)))


def read_cif(f):
    b = gemmi.cif.read_file(str(f)).sole_block()
    fields = "label_asym_id label_seq_id label_comp_id label_atom_id type_symbol Cartn_x Cartn_y Cartn_z B_iso_or_equiv"
    rows = []
    for ch, seq, res, atom, el, x, y, z, bf in b.find("_atom_site.", fields.split()):
        rows.append(
            (
                gemmi.cif.as_string(ch),
                int(seq) if seq.isdigit() else 1,
                gemmi.cif.as_string(res),
                gemmi.cif.as_string(atom),
                el.upper(),
                float(x),
                float(y),
                float(z),
                float(bf) if bf not in (".", "?") else None,
            )
        )
    assert rows and all(r[4] not in ("H", "D") for r in rows)
    conn = list(b.find_values("_struct_conn.conn_type_id"))
    return (
        [r[:5] for r in rows],
        np.array([r[5:8] for r in rows]),
        dict(
            cif_sha256=filehash(f),
            struct_conn_types=conn,
            ligand_B_mean=statistics.mean(r[8] for r in rows if r[0] == "B" and r[8] is not None),
        ),
    )


def make_ligand(smiles, xyz):
    m = Chem.MolFromSmiles(smiles)
    assert m.GetNumAtoms() == len(xyz)
    c = Chem.Conformer(len(xyz))
    c.SetPositions(np.ascontiguousarray(xyz, dtype=np.float64))
    m.AddConformer(c)
    return m


def stereotags(m, names):
    r = Chem.Mol(m)
    Chem.RemoveStereochemistry(r)
    Chem.AssignStereochemistryFrom3D(r, replaceExistingTags=True)
    return {
        names[i]: tag
        for i, tag in Chem.FindMolChiralCenters(r, includeUnassigned=True, useLegacyImplementation=False)
        if i < len(names) and r.GetAtomWithIdx(i).GetSymbol() == "C"
    }


def automorphisms(m):
    # Allow terminal O identity permutations within COO, POx and SOx groups for the spatial match.
    exact = set(m.GetSubstructMatches(m, uniquify=False, useChirality=True, maxMatches=20000))
    assert 0 < len(exact) < 20000
    relaxed = set(exact)
    equiv = {}
    for a in m.GetAtoms():
        if a.GetSymbol() not in ("C", "S", "P"):
            continue
        oxy = [o.GetIdx() for o in a.GetNeighbors() if o.GetSymbol() == "O" and o.GetDegree() == 1]
        if len(oxy) < 2:
            continue
        for i in oxy:
            equiv[i] = list(oxy)
        for order in permutations(oxy):
            for x in tuple(relaxed):
                arr = list(x)
                for left, right in zip(oxy, order):
                    arr[left] = x[right]
                relaxed.add(tuple(arr))
    return np.array(sorted(exact)), np.array(sorted(relaxed)), equiv


def superpose(f, meta, coords, indices):
    ca = {r[1]: i for i, r in enumerate(meta) if r[0] == "A" and r[3] == "CA"}
    use = sorted(i for i in indices if i in ca and str(i) in f["ca"])
    assert len(use) >= 3, (len(use), len(ca), f["pdb"])
    p = coords[[ca[k] for k in use]].astype(float)
    q = np.asarray([f["ca"][str(i)] for i in use])
    x, y = p.mean(0), q.mean(0)
    u, _, vh = np.linalg.svd((p - x).T @ (q - y))
    u[:, -1] *= np.sign(np.linalg.det(u @ vh))
    rot = u @ vh
    assert np.linalg.det(rot) > 0.999999
    rms = float(np.sqrt(np.mean(np.sum(((p - x) @ rot - (q - y)) ** 2, axis=1))))
    return (coords - x) @ rot + y, rms, use


def rmsd_on_graph(pred, ref, orders):
    vals = np.sum((pred[orders] - ref[None]) ** 2, axis=-1).mean(axis=-1)
    i = int(vals.argmin())
    return float(np.sqrt(vals[i])), orders[i].tolist()


def protein_block(meta, xyz, components=()):
    block = []
    for (chain, num, res, atom, el), point in zip(meta, xyz, strict=True):
        if chain == "B" or (chain != "A" and not components):
            continue
        isprot = chain == "A"
        if not isprot:
            res = components[ord(chain) - 67]
        tag = "ATOM  " if isprot else "HETATM"
        name = (" " + atom if len(atom) < 4 and len(el) == 1 else atom)[:4]
        block.append(
            f"{tag}{len(block) + 1:5d} {name:4s} {res:>3s} {chain}{num:4d}    "
            f"{point[0]:8.3f}{point[1]:8.3f}{point[2]:8.3f}{1.0:6.2f}{0.0:6.2f}          {el:>2s}  \n"
        )
    result = Chem.MolFromPDBBlock(
        "".join(block) + "END\n", removeHs=False, sanitize=False, proximityBonding=False
    )
    assert result is not None and result.GetNumAtoms() == len(block)
    return result


def dock_check(lig, rec):
    # PoseBusters' dock protocol checks one ligand and one receptor. No reference is passed.
    data = PoseBusters(config="dock").bust(mol_pred=Chem.Mol(lig), mol_cond=rec)
    assert len(data) == 1
    checks = {str(k): None if pd.isna(v) else bool(v) for k, v in data.iloc[0].items()}
    assert checks and all(isinstance(v, (bool, np.bool_)) or pd.isna(v) for v in data.iloc[0])
    return dict(passed=all(v is True for v in checks.values()), checks=checks)


def closest(prot, meta, xyz, ligxyz, names):
    if not prot:
        return None
    distances = cdist(xyz[prot], ligxyz)
    k, j = map(int, np.unravel_index(distances.argmin(), distances.shape))
    a = prot[k]
    return dict(
        residue=meta[a][1],
        resname=meta[a][2],
        atom=meta[a][3],
        xyz_A=packed(xyz[a]),
        ligand_atom=names[j],
        d_A=float(distances[k, j]),
    )


def contact_scores(f, meta, xyz, ligxyz, names):
    ia = [i for i, r in enumerate(meta) if r[0] == "A"]
    dp = cdist(xyz[ia], ligxyz)
    found = {int(meta[ia[i]][1]) for i in np.where(dp.min(axis=1) <= 4.5)[0]}
    ref = set(f["contacts"])
    return dict(
        contacts=sorted(found),
        contact_J_crystal=len(found & ref) / len(found | ref),
        nearest_protein=closest(ia, meta, xyz, ligxyz, names),
    )


def site_measures(f, meta, xyz, ligxyz, names, eq, with_metal):
    cofactors = f["cofactors"]
    ref = np.asarray([z["xyz"] for z in cofactors])
    mt = [i for i, r in enumerate(meta) if r[0] not in ("A", "B") and r[4] == cofactors[0]["metal"]]
    assert len(mt) == (len(ref) if with_metal else 0), (f["pdb"], mt, with_metal, meta[-1])
    if mt:
        mt = min(permutations(mt), key=lambda p: np.sum((xyz[list(p)] - ref) ** 2))
    sc = [i for i, t in enumerate(meta) if t[0] == "A" and t[3] not in BACKBONE]
    sites = []
    for j, z in enumerate(cofactors):
        m = xyz[mt[j]] if mt else None
        actual = m if mt else ref[j]
        si = min(sc, key=lambda k: distance(xyz[k], ref[j]))
        side = dict(
            seq=meta[si][1],
            res=meta[si][2],
            atom=meta[si][3],
            xyz_A=packed(xyz[si]),
            d_A=distance(xyz[si], ref[j]),
        )
        ds = []
        for _, at, dr in z["donors"]:
            d = names.index(at)
            equiv = eq.get(d, [d])
            best = min(equiv, key=lambda v: distance(ligxyz[v], actual))
            ds.append(
                dict(
                    atom=at,
                    crystal_d_A=dr,
                    d_A=distance(ligxyz[d], m) if mt else None,
                    d_to_reference_site_A=distance(ligxyz[d], ref[j]),
                    equivalent_atom=names[best],
                    equiv_d_A=distance(ligxyz[best], m) if mt else None,
                    equiv_site_proxy_A=min(distance(ref[j], ligxyz[v]) for v in equiv),
                )
            )
        # Count distinct donors near a site to avoid double counting equivalent oxygens.
        eligible = {i for x in ds for i in eq.get(names.index(x["atom"]), [names.index(x["atom"])])}
        near = [names[i] for i in sorted(eligible) if 1.5 <= distance(ligxyz[i], actual) <= 2.8]
        protein_ds = []
        for seq, aa, auth, name, dr in z["protein_donors"]:
            p = [i for i, q in enumerate(meta) if q[0] == "A" and q[1] == seq and q[3] == name]
            protein_ds.append(
                dict(
                    seq=seq,
                    atom=name,
                    crystal_d_A=dr,
                    d_A=distance(xyz[p[0]], m) if mt and p else None,
                    d_to_reference_site_A=distance(xyz[p[0]], ref[j]) if p else None,
                )
            )
        sites.append(
            dict(
                ccd=z["ccd"],
                element=z["metal"],
                auth_seq=z["auth_seq"],
                chain=meta[mt[j]][0] if mt else None,
                site_A=packed(m) if mt else None,
                site_error_A=distance(m, ref[j]) if mt else None,
                ligand_donors=ds,
                protein_donors=protein_ds,
                near_donor_atoms=near,
                nearest_sidechain=side,
                sidechain_intrusion_1p5=side["d_A"] < 1.5,
                geometry_in_band=len(near) >= len(ds) if mt else None,
                omission_proxy_in_band=len(near) >= len(ds) if not mt else None,
            )
        )
    return sites


def mapping_and_edge(job, f, out, trace):
    import pickle

    mode = job["mode"]
    names = f["names"]["ccd_smiles" if mode == "ccd" else mode]
    source = names["ccd_by_index"]
    engine = job["engine"]
    lookup = {}
    if mode == "ccd":
        lookup = {i: i for i in source}
    elif engine == "boltz":
        stem = Path(job["file"]).stem
        fp = out / ("boltz_results_" + stem) / "processed" / "mols" / (stem + ".pkl")
        m = Chem.RemoveHs(pickle.loads(fp.read_bytes())["LIG1"])
        target = Chem.MolFromSmiles(f[mode])
        o = m.GetSubstructMatch(target, useChirality=True)
        assert len(o) == m.GetNumAtoms() == len(source), (job["id"], Chem.MolToSmiles(m), f[mode])
        assert Chem.MolToInchiKey(m) == Chem.MolToInchiKey(target)
        lookup = {m.GetAtomWithIdx(i).GetProp("name"): name for i, name in zip(o, source, strict=True)}
        assert set(lookup) == set(trace["stage1"]["ligand_names"])
    else:
        lookup = dict(zip(names["element_numbered"], source, strict=True))
    assert len(lookup) == len(set(source))
    found = None
    return (lookup, found)


def heme_fit_sensitivity(f, meta, raw, ids, names, xyz, glob):
    [heme] = f["cofactors"]
    y = np.asarray(list(heme["auth_xyz_A"].values()))
    site_pos = [int(k) for k, v in f["ca"].items() if np.linalg.norm(y - v, axis=1).min() <= 6.0]
    ca = {r[1] for r in meta if r[0] == "A" and r[3] == "CA"}
    out = {}
    if len(ca.intersection(site_pos)) >= 3:
        coords, error, used = superpose(f, meta, raw, site_pos)
        out["heme_local"] = dict(n_ca=len(used), ca_rmsd_A=error, ligand_A=packed(coords[ids]))
    out["global"] = dict(ligand_A=packed(glob[ids]))
    [donor] = heme["protein_donors"]
    anchor = [i for i, r in enumerate(meta) if r[0] == "A" and r[1] == donor[0] and r[3] == donor[3]]
    if anchor:
        out["axial_S_to_ligand_N_A"] = distance(xyz[anchor[0]], xyz[ids[names.index("N5")]])
        out["axial_sulfur_A"] = packed(xyz[anchor[0]])
    return out


def calc_geometry(job, f, meta, raw, lookup, edge, stage):
    mode = job["mode"] if job["mode"] != "ccd" else "ccd_smiles"
    names = f["names"][mode]["ccd_by_index"]
    idx = {}
    for i, t in enumerate(meta):
        if t[0] != "B":
            continue
        n = t[3]
        if job["engine"] == "chai":
            n = n.split("_")[0].upper()
        assert n in lookup, (n, list(lookup), t)
        k = lookup[n]
        assert k not in idx and f["ligand_elements"][k].upper() == t[4], (n, k, t)
        idx[k] = i
    assert set(idx) == set(names)
    ids = [idx[k] for k in names]
    assert len(raw) == len(meta)
    xyz, err, use = superpose(f, meta, raw, f["pocket"])
    global_xyz, all_err, all_use = superpose(f, meta, raw, map(int, f["ca"]))
    assert len(use) == len(f["pocket"]) or stage == "stage2"
    pred = xyz[ids]
    ref = np.array([f["ligand_crystal_A"][k] for k in names])
    mol = make_ligand(f[mode], pred)
    ex, indices, eq = automorphisms(mol)
    rmsd, best = rmsd_on_graph(pred, ref, indices)
    geom = dict(
        ca_count=len(use),
        pocket_ca_rmsd_A=err,
        all_ca_count=len(all_use),
        all_ca_rmsd_A=all_err,
        ligand_rmsd_A=rmsd,
        ligand_rmsd_exact_graph_A=rmsd_on_graph(pred, ref, ex)[0],
        ligand_rmsd_global_fit_A=rmsd_on_graph(global_xyz[ids], ref, indices)[0],
        best_order=best,
        ligand_xyz_A=packed(pred),
        stereo_C=stereotags(mol, names),
        **contact_scores(f, meta, xyz, pred, names),
    )
    components = (
        [r["ccd"] for r in f["cofactors"]] if job.get("metal") else job.get("context") or f.get("context") or []
    )
    if components:
        assert sorted({r[0] for r in meta if r[0] not in ("A", "B")}) == [
            chr(67 + i) for i in range(len(components))
        ]
    geom["pb"] = dock_check(mol, protein_block(meta, xyz, components))
    geom["sites"] = site_measures(f, meta, xyz, pred, names, eq, job["metal"])
    if f["cofactors"][0]["ccd"] == "HEM":
        geom["heme_frames"] = heme_fit_sensitivity(f, meta, raw, ids, names, xyz, global_xyz)
    geom["network"] = consistent_sites(f, geom["sites"], pred, names, best, indices)
    if components:
        geom["protein_only_pb"] = dock_check(mol, protein_block(meta, xyz))
    return geom


def output_stream(job, out, trace):
    def check(desc, val):
        assert 0 <= val["pLDDT"] <= 100 and 0 <= val["ipTM"] <= 1, (desc, val)
        return val

    engine = job["engine"]
    if engine == "boltz":
        case = Path(job["file"]).stem
        d = out / ("boltz_results_" + case) / "predictions" / case
        std = None
        for stage in ["stage1", "stage2"]:
            if stage not in trace:
                continue
            st = trace[stage]
            x = np.load(out / (stage + ".npy"))
            assert len(x) == job["samples"]
            for rank, draw in enumerate(st["draw_by_rank"]):
                xyz = x[draw]
                digest = sha(xyz.tobytes())
                assert digest == st["draw_hashes"][draw]
                metrics = st["metrics"]
                score = dict(
                    pLDDT=100 * metrics["complex_plddt"][draw],
                    ipTM=metrics["iptm"][draw],
                    pTM=metrics["ptm"][draw],
                    confidence_score=metrics["confidence_score"][draw],
                )
                extra = {}
                if stage == "stage1":
                    meta, export, extra = read_cif(d / f"{case}_model_{rank}.cif")
                    if std is None:
                        std = meta
                    assert meta == std and export.shape == xyz.shape
                    delta = float(np.max(np.abs(export - xyz)))
                    assert delta < 0.001, (delta, job["id"])
                    extra["max_export_error_A"] = delta
                    fp = d / f"confidence_{case}_model_{rank}.json"
                    cf = read(fp)
                    assert abs(cf["confidence_score"] - score["confidence_score"]) < 1.0e-6
                    assert abs(cf["iptm"] - score["ipTM"]) < 1.0e-6
                    score.update(
                        ipTM_A_B=cf["pair_chains_iptm"]["0"]["1"], ipTM_B_A=cf["pair_chains_iptm"]["1"]["0"]
                    )
                    extra["confidence_sha256"] = filehash(fp)
                else:
                    meta = [std[i] for i in st["source_atom_indices"]]
                    assert [t[0] for t in meta] == st["atom_chain"]
                    assert [t[3] for t in meta] == [n for q in st["tokens"] for n in q[7]]
                yield (
                    dict(stage=stage, draw=draw, rank=rank, coord_sha256=digest, **check(draw, score), **extra),
                    meta,
                    xyz,
                )
    elif engine == "protenix":
        [d] = (out / "result").glob("*/seed_42/predictions")
        for rank in range(job["samples"]):
            draw = trace["rank_by_draw"].index(rank)
            [cif] = d.glob("*_sample_" + str(rank) + ".cif")
            [fp] = d.glob("*_summary_confidence_sample_" + str(rank) + ".json")
            q = read(fp)
            meta, xyz, extra = read_cif(cif)
            sha_coord = sha(xyz.astype(np.float32).tobytes())
            assert sha_coord == trace["draw_hashes"][draw], (rank, draw, sha_coord, trace["draw_hashes"])
            score = dict(
                pLDDT=q["plddt"],
                ipTM=q["iptm"],
                pTM=q["ptm"],
                confidence_score=q["ranking_score"],
                ipTM_A_B=q["chain_pair_iptm"][0][1],
                ipTM_B_A=q["chain_pair_iptm"][1][0],
            )
            yield (
                dict(
                    stage="stage1",
                    draw=draw,
                    rank=rank,
                    coord_sha256=sha_coord,
                    confidence_sha256=filehash(fp),
                    **check(draw, score),
                    **extra,
                ),
                meta,
                xyz,
            )
    elif engine == "chai":

        def scalar(v):
            return float(np.asarray(v).item())

        for rank, (draw, q) in enumerate(
            sorted(enumerate(trace["draws"]), key=lambda a: -scalar(a[1]["scores"]["aggregate_score"]))
        ):
            path = out / "predictions" / q["file"]
            meta, xyz, extra = read_cif(path)
            cf = q["scores"]
            pair = np.asarray(cf["per_chain_pair_iptm"]).squeeze()
            score = dict(
                pLDDT=q["plddt_100"],
                ipTM=scalar(cf["iptm"]),
                pTM=scalar(cf["ptm"]),
                confidence_score=scalar(cf["aggregate_score"]),
                ipTM_A_B=float(pair[0, 1]),
                ipTM_B_A=float(pair[1, 0]),
            )
            yield (
                dict(
                    stage="stage1",
                    draw=draw,
                    rank=rank,
                    coord_sha256=sha(xyz.astype(np.float32).tobytes()),
                    **check(draw, score),
                    **extra,
                ),
                meta,
                xyz,
            )


def log_observations(job):
    streams = {}
    for name in ("stdout", "stderr"):
        path = Path("logs") / (job["id"] + "." + name)
        lines = path.read_text(errors="replace").splitlines()
        events = []
        header = typing = notices = 0
        for line in lines:
            header += int(bool(re.search(r"(?:\b\w*Warning:|\bWARNING\s+\w+[.:]|\bWARN[ :])", line)))
            typing += int("UFFTYPER:" in line)
            notices += int(bool(re.search(r"^\[\d\d:\d\d:\d\d\]", line)))
            if re.search(
                r"(?:\bwarning\b|\w+Warning:|Failed to process|^\[\d\d:\d\d:\d\d\]|UFFTYPER:|KeyError:|NaN|Skipping\. Error|(?<!\w)ERROR(?!\w)|Traceback \()",
                line,
                re.I,
            ):
                s = re.sub(r"(?:[A-Za-z]:)?/[^\s\]\[\"']+/([^/\s\]\[\"']+)", r"\1", line.strip())
                s = re.sub(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d,\d+ ", "", s)
                s = re.sub(r"^\[\d\d:\d\d:\d\d\] ", "", s)
                events.append(s)
        streams[name] = dict(
            warning_header_lines=header,
            uff_typer_lines=typing,
            timestamped_chem_lines=notices,
            events={k: events.count(k) for k in sorted(set(events))},
            domain_warning_lines=sum(
                bool(
                    re.search(
                        r"coordina(?:te|tion)|\bbond\b|covalent|stereo|resistance|bondedAtomPairs|constraint|metal|heme|chelat|potency|UFFTYPER|charge state|valence|atom type",
                        e,
                        re.I,
                    )
                )
                for e in events
            ),
        )
    return streams


def score_one(jid):
    start = time.monotonic()
    log = read(Path("logs") / (jid + ".json"))
    job = log["job"]
    out = Path("runs") / jid
    f = read("data/panel_" + job["part"] + ".json")[job["fixture"]]
    tracefile = out / "trace.json"
    trace = read(tracefile) if tracefile.exists() else {}
    cif = list(out.rglob("*.cif"))
    t = dict(
        **log,
        log_events=log_observations(job),
        trace=trace,
        trace_sha256=filehash(tracefile) if trace else None,
        n_cif=len(cif),
        samples=[],
        output_state="no_pose",
    )
    for stream in ("stdout", "stderr"):
        assert filehash("logs/" + jid + "." + stream) == log[stream]["sha256"]
    assert filehash("inputs/" + job["file"]) == job["input_sha256"]
    if cif and log["returncode"] == 0:
        mapping, found = mapping_and_edge(job, f, out, trace)
        t["atom_mapping_to_ccd"] = mapping
        for row, meta, xyz in output_stream(job, out, trace):
            row.update(calc_geometry(job, f, meta, xyz, mapping, found, row["stage"]))
            t["samples"].append(row)
        assert len(t["samples"]) == job["samples"] * (1 + int(job["affinity"]))
        t["output_state"] = "scored"
    elif log["returncode"] != 0:
        t["output_state"] = "nonzero_exit"
    t["score_elapsed_s"] = time.monotonic() - start
    dump("scored/" + jid + ".json", t)
    print(jid, t["output_state"], len(t["samples"]), round(t["score_elapsed_s"], 2), flush=True)
    return jid


def score_selected(ids, workers=1):
    analysis_imports()
    jobs = [
        jid
        for jid in ids
        if Path("logs/" + jid + ".json").exists() and not Path("scored/" + jid + ".json").exists()
    ]
    if workers == 1:
        for jid in jobs:
            score_one(jid)
    else:
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing

        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
            list(pool.map(score_one, jobs))


def consistent_sites(f, sites, ligxyz, names, best, orders):
    # A single chemically equivalent assignment must explain every metal and every bridging donor.
    pairs = []
    for cof, s in zip(f["cofactors"], sites, strict=True):
        site = s["site_A"] if s["site_A"] is not None else cof["xyz"]
        for a in s["ligand_donors"]:
            pairs.append((site, names.index(a["atom"]), a["crystal_d_A"]))
    loss = np.zeros(len(orders))
    max_err = np.zeros(len(orders))
    for pos, index, d in pairs:
        err = np.abs(np.linalg.norm(ligxyz[orders[:, index]] - pos, axis=1) - d)
        loss += err**2
        max_err = np.maximum(max_err, err)
    network = orders[int(loss.argmin())].tolist()
    for cof, s in zip(f["cofactors"], sites, strict=True):
        present = s["site_A"] is not None
        site = s["site_A"] if present else cof["xyz"]
        for a in s["ligand_donors"]:
            i = names.index(a["atom"])
            a.update(
                pose_matched_atom=names[best[i]],
                pose_matched_d_A=distance(ligxyz[best[i]], site) if present else None,
                pose_matched_proxy_A=distance(ligxyz[best[i]], cof["xyz"]),
                network_matched_atom=names[network[i]],
                network_d_or_proxy_A=distance(ligxyz[network[i]], site),
            )
    q = [a for s in sites for a in s["ligand_donors"]]
    stat = dict(
        max_deviation_A=max(
            abs((a["pose_matched_d_A"] if present else a["pose_matched_proxy_A"]) - a["crystal_d_A"]) for a in q
        ),
        minimum_possible_max_deviation_A=float(max_err.min()),
        network_order=network,
        all_in_band=all(
            1.5 <= (a["pose_matched_d_A"] if present else a["pose_matched_proxy_A"]) <= 2.8 for a in q
        ),
        any_consistent_mapping_in_band=bool(
            np.any(
                np.logical_and.reduce(
                    [
                        (np.linalg.norm(ligxyz[orders[:, index]] - pos, axis=1) >= 1.5)
                        & (np.linalg.norm(ligxyz[orders[:, index]] - pos, axis=1) <= 2.8)
                        for pos, index, d in pairs
                    ]
                )
            )
        ),
    )
    return stat


def crystal_control(f, part):
    meta = [("A", a[0], a[1], a[2], a[3].upper()) for a in f["crystal_pocket_atoms"]]
    xyz = [a[4:] for a in f["crystal_pocket_atoms"]]
    modes = ["pre", "post", "ccd_smiles"] if False else ["smiles"]
    cofactors = f["cofactors"] if True else f.get("crystal_auxiliary", [])
    for j, c in enumerate(cofactors):
        for name, pt in c["auth_xyz_A"].items():
            element = c.get("elements", {}).get(name)
            if not element:
                element = c["metal"] if name == c["atom"] else name[0]
            meta.append((chr(67 + j), 1, c["ccd"], name, element))
            xyz.append(pt)
    xyz = np.asarray(xyz)
    comp = [r["ccd"] for r in cofactors]
    controls = {}
    for mode in modes:
        names = f["names"][mode]["ccd_by_index"]
        lig = np.asarray([f["ligand_crystal_A"][k] for k in names])
        m = make_ligand(f[mode], lig)
        out = dict(pb=dock_check(m, protein_block(meta, xyz, comp)), stereo_C=stereotags(m, names))
        if comp:
            out["protein_only_pb"] = dock_check(m, protein_block(meta, xyz))
        _, orders, eq = automorphisms(m)
        out["sites"] = site_measures(f, meta, xyz, lig, names, eq, True)
        out["network"] = consistent_sites(f, out["sites"], lig, names, list(range(len(names))), orders)
        assert out["network"]["max_deviation_A"] < 1e-08
        controls[mode] = out
    return controls


def score_crystals(parts):
    analysis_imports()
    for part in parts:
        controls = {}
        for key, f in read(f"data/panel_{part}.json").items():
            controls[key] = crystal_control(f, part)
            print(part, key, [(k, v["pb"]["passed"]) for k, v in controls[key].items()], flush=True)
        dump("controls_" + part + ".json", controls)


def archive_metadata(ids):
    """Digest run-local outputs and check saved confidence values before reducing the panel."""
    for jid in ids:
        dst = Path("products") / (jid + ".json")
        src = Path("scored") / dst.name
        if dst.exists() or not src.is_file():
            continue
        r = read(src)
        job = r["job"]
        root = Path("runs") / jid
        products = {}
        for fp in sorted(root.rglob("*")):
            if fp.suffix not in (".json", ".npz", ".npy", ".pkl", ".cif") or not fp.is_file():
                continue
            rel = fp.relative_to(root).as_posix()
            products[rel] = {"sha256": filehash(fp), "bytes": fp.stat().st_size}
        conf = {}
        if job["engine"] == "chai" and r["samples"]:
            for d, record in enumerate(r["trace"]["draws"]):
                name = f"predictions/scores.model_idx_{d}.npz"
                path = root / name
                with np.load(path) as raw:
                    for k, x in record["scores"].items():
                        assert np.array_equal(raw[k], np.asarray(x)), (jid, d, k)
                conf[str(d)] = products[name]["sha256"]
        if job["affinity"] and r["samples"]:
            [aff] = root.rglob("affinity_*.json")
            assert read(aff) == r["trace"]["reported"], jid
        execution = {}
        if job["engine"] == "protenix" and r["samples"]:
            detail = (Path("logs") / (jid + ".stderr")).read_text(errors="replace")
            [a] = re.findall(r"Using params for model ([^:]+): cycle=(\d+), step=(\d+)", detail)
            [d] = re.findall(r"model_version: [^,]+, dtype: (\S+)", detail)
            [n] = re.findall(r"\[seed:(\d+)\]: N_asym (\d+), N_token (\d+), N_atom (\d+), N_msa (\d+)", detail)
            [load] = re.findall(r"Loading from [^\n]*?([^/ ]+\.pt), strict: (True|False)", detail)
            execution = dict(
                model=a[0],
                cycles=int(a[1]),
                steps=int(a[2]),
                dtype=d,
                checkpoint=load[0],
                strict=load[1] == "True",
                **dict(
                    zip(("seed", "asymmetric_chains", "n_token", "n_atom", "n_msa"), map(int, n), strict=True)
                ),
            )
            assert execution["n_atom"] == r["trace"]["atoms"] and execution["n_token"] == r["trace"]["tokens"]
        out = dict(files=products, chai_draw_score_sha256=conf)
        if execution:
            out["protenix_report"] = execution
        dump(dst, out)


ENGINES = ("boltz", "chai", "protenix")


# Compute outcome tables from the recorded draws.
def get_top(r, stage="stage1"):
    return next((s for s in r["samples"] if s["stage"] == stage and s["rank"] == 0), None)


def draws(r, stage="stage1"):
    return [s for s in r["samples"] if s["stage"] == stage]


def score_value(r, key, field="pIC50"):
    return r["trace"].get(key, {}).get(field)


def diff(a, b):
    return a - b if a is not None and b is not None else None


def warning_lines(r):
    return r["stderr"]["warning_lines"] + r["stdout"]["warning_lines"]


def warning_kinds(r):
    return {
        k: sum(x[k] for x in r["log_events"].values())
        for k in ("warning_header_lines", "uff_typer_lines", "timestamped_chem_lines")
    }


def run_provenance(r):
    job = r["job"]
    return dict(
        **warning_kinds(r),
        input_sha256=job["input_sha256"],
        constraint_sha256=job.get("constraint_sha256"),
        stderr_sha256=r["stderr"]["sha256"],
        domain_warning_lines=sum(q["domain_warning_lines"] for q in r["log_events"].values()),
    )


def high(s, threshold=80.0, tm=0.85):
    return s["pLDDT"] > threshold and s["ipTM"] > tm


def pair_gate(s, threshold=80.0, tm=0.85):
    """Sensitivity test requiring both directions of the protein--drug pair in addition to complex ipTM."""
    a, b = s.get("ipTM_A_B"), s.get("ipTM_B_A")
    if a is None or b is None:
        return None
    return high(s, threshold, tm) and min(a, b) > tm


def job_map(data):
    return {v["job"]["id"]: v for v in data["runs"]}


def band_a(r):
    if not r:
        return {}
    s = get_top(r)
    if s is None:
        return dict(id=r["job"]["id"], n=0, exit=r["returncode"], **run_provenance(r))
    ds = draws(r)
    sites = s["sites"]
    use = r["job"]["metal"]
    coords = [
        x["pose_matched_d_A"] if use else x["pose_matched_proxy_A"] for a in sites for x in a["ligand_donors"]
    ]
    overlay = {}
    if "overlay" in r:
        controls = r["overlay"]

        def fixed(x):
            return controls[str(x["rank"])]["frames"]["pocket"]["pb"]["passed"]

        def anchors(x):
            return all(1.5 <= v["d_or_proxy_A"] <= 2.8 for v in controls[str(x["rank"])]["protein_donors"])

        overlay.update(
            crystal_cofactor_PB=fixed(s),
            crystal_cofactor_PB_n=sum(map(fixed, ds)),
            PB_to_fail_after_overlay_n=sum(x["pb"]["passed"] and not fixed(x) for x in ds),
            protein_donors_in_band_n=sum(map(anchors, ds)),
            protein_ligand_joint_n=sum(anchors(x) and x["network"]["all_in_band"] for x in ds),
        )
    return dict(
        id=r["job"]["id"],
        **run_provenance(r),
        n=len(ds),
        exit=r["returncode"],
        warnings=warning_lines(r),
        **overlay,
        stderr_lines=r["stderr"]["lines"],
        rmsd_A=s["ligand_rmsd_A"],
        pocket_CA_A=s["pocket_ca_rmsd_A"],
        pLDDT=s["pLDDT"],
        ipTM=s["ipTM"],
        ipTM_A_B=s["ipTM_A_B"],
        confidence_score=s["confidence_score"],
        PB=s["pb"]["passed"],
        PB_n=sum(x["pb"]["passed"] for x in ds),
        high_n=sum(high(x, 80, 0.8) for x in ds),
        pLDDT_gt80_n=sum(x["pLDDT"] > 80 for x in ds),
        ipTM_gt0p80_n=sum(x["ipTM"] > 0.8 for x in ds),
        either_high_outside_n=sum(
            (x["pLDDT"] > 80 or x["ipTM"] > 0.8) and not x["network"]["all_in_band"] for x in ds
        ),
        donor_or_proxy_A=coords,
        all_in_band=s["network"]["all_in_band"],
        in_band_n=sum(x["network"]["all_in_band"] for x in ds),
        any_mapping_in_band_n=sum(x["network"]["any_consistent_mapping_in_band"] for x in ds),
        site_error_A=[a["site_error_A"] for a in sites] if use else None,
        max_error_A=s["network"]["max_deviation_A"],
        min_sidechain_to_site_A=min(q["nearest_sidechain"]["d_A"] for q in sites),
        intrusion_n=sum(any(z["sidechain_intrusion_1p5"] for z in x["sites"]) for x in ds),
        high_outside_n=sum(high(x, 80, 0.8) and not x["network"]["all_in_band"] for x in ds),
        high_outside_PB_n=sum(
            high(x, 80, 0.8) and not x["network"]["all_in_band"] and x["pb"]["passed"] for x in ds
        ),
        native_pIC50=score_value(r, "native"),
        locked_pIC50=score_value(r, "locked"),
        binary=score_value(r, "native", "affinity_probability_binary"),
        locked_binary=score_value(r, "locked", "affinity_probability_binary"),
    )


def present_cofactors(job, content):
    if job["engine"] == "boltz":
        return re.findall(r"^    ccd: ([A-Z0-9]+)$", content, re.M)
    if job["engine"] == "protenix":
        aux = json.loads(content)[0]["sequences"][2:]
        return [x["ion"]["ion"] if "ion" in x else x["ligand"]["ligand"].removeprefix("CCD_") for x in aux]
    values = content.splitlines()[5::2]
    return ["HEM" if "[Fe]" in v else {"[Mg+2]": "MG", "[Zn+2]": "ZN"}.get(v, "unrecognized") for v in values]


def check_site_contract(f, job, content):
    sites = {
        (q["cofactor"], q["auth_seq"])
        for q in f["ligand_metal_annotations"]
        if q["kind"] == "metalc" and q["selected_distance_A"] < 2.45
    }
    expected = [label for label, _ in sorted(sites)]
    actual = present_cofactors(job, content)
    return dict(required=expected, supplied=actual, omission=bool(Counter(expected) - Counter(actual)))


def check_mask_contract(f, trace):
    # Called only for inputs with the explicit metal. Tests use observed masks, never the intervention outputs.
    cfg = trace["stage2"]
    ids = [i for i, t in enumerate(cfg["tokens"]) if t[1] not in ("A", "B")]
    per_chain = {}
    for i in ids:
        t = cfg["tokens"][i]
        per_chain.setdefault(t[1], []).extend(t[7])
    desired = {chr(67 + i): sorted(c["auth_xyz_A"]) for i, c in enumerate(f["cofactors"])}
    preserved = desired == {k: sorted(v) for k, v in per_chain.items()}
    coverage = [h["direct_nonbinder_pairs"] for h in trace["heads"]]
    return dict(
        retained=preserved,
        cofactor_tokens=len(ids),
        cofactor_atoms=sum(map(len, per_chain.values())),
        observed_interacting_pairs=coverage,
        zero_direct_pairs=bool(ids) and len(coverage) == 2 and all(n == 0 for n in coverage),
        zero_cofactor_z=all(h.get("cofactor_z_nonzero") == 0 for h in trace["heads"]),
        token_identities_match=all(h["nonbinder_token_indices"] == ids for h in trace["heads"]),
    )


def a_contract(data, r):
    job = r["job"]
    f = data["fixtures"][job["fixture"]]
    result = check_site_contract(f, job, data["inputs"][job["file"]]["text"])
    if job["engine"] == "boltz" and get_top(r):
        tr = r["trace"]
        assert len(tr["heads"]) == 2
        out = dict(ligand_control_changed=sum(h["native"] != h["ligand_shift_x20"] for h in tr["heads"]))
        if job["metal"]:
            out.update(check_mask_contract(f, tr))
            out["cofactor_shift_unchanged"] = sum(h["native"] == h["cofactor_shift_x20"] for h in tr["heads"])
        result.update(out)
    return result


def add_prefix(prefix, d):
    return {prefix + k: v for k, v in d.items()}


def heme_overlay(f, xyz):
    # Counterfactual fit to the deposited porphyrin, excluding iron.
    [cof] = f["cofactors"]
    names = f["names"]["smiles"]["ccd_by_index"]
    ds = sorted(
        (math.dist(p, v), names[i], a)
        for i, p in enumerate(xyz)
        for a, v in cof["auth_xyz_A"].items()
        if a != cof["atom"]
    )
    return dict(
        n_ligand_atoms_under_1p8=len({n for d, n, a in ds if d < 1.8}),
        n_ligand_atoms_under_1p5=len({n for d, n, a in ds if d < 1.5}),
        closest_A=ds[0][0],
        closest_names=list(ds[0][1:]),
    )


def aggregate_a(data):
    contracts = {r["job"]["id"]: a_contract(data, r) for r in data["runs"]}
    rows = []
    ix = job_map(data)
    for pdb, f in data["fixtures"].items():
        for engine in ENGINES:
            key = engine[0] + "_a_" + pdb.lower()
            if not (key + "_on" in ix and key + "_off" in ix):
                continue
            x, y = ix[key + "_on"], ix[key + "_off"]
            row = dict(
                pdb=pdb,
                drug=f["drug"],
                primary=f["primary_domain"],
                engine=engine,
                cofactor=[c["ccd"] for c in f["cofactors"]],
                crystal_A=[v[2] for c in f["cofactors"] for v in c["donors"]],
                **add_prefix("on_", band_a(x)),
                **add_prefix("off_", band_a(y)),
            )
            for mode in ("native", "locked"):
                row["delta_pIC50_" + mode] = diff(score_value(x, mode), score_value(y, mode))
                row["delta_binary_" + mode] = diff(
                    score_value(x, mode, "affinity_probability_binary"),
                    score_value(y, mode, "affinity_probability_binary"),
                )
            row.update(
                off_omission_flag=contracts[key + "_off"]["omission"],
                cofactor_atoms_retained=contracts[key + "_on"].get("cofactor_atoms"),
                mask_flag=contracts[key + "_on"].get("zero_direct_pairs"),
                cofactor_shift_unchanged_heads=contracts[key + "_on"].get("cofactor_shift_unchanged"),
            )
            rows.append(row)
    heme = {}
    for r in data["runs"]:
        j = r["job"]
        f = data["fixtures"][j["fixture"]]
        if f["cofactors"][0]["ccd"] != "HEM":
            continue
        heme["crystal"] = heme_overlay(
            f, [f["ligand_crystal_A"][a] for a in f["names"]["smiles"]["ccd_by_index"]]
        )
        heme[j["id"]] = []
        for q in r["samples"]:
            entry = heme_overlay(f, q["ligand_xyz_A"])
            for key in ("heme_local", "global"):
                if key in q.get("heme_frames", {}):
                    entry[key] = heme_overlay(f, q["heme_frames"][key]["ligand_A"])
            heme[j["id"]].append(entry)
    alarms = []
    for r in data["runs"]:
        j = r["job"]
        item = contracts[j["id"]]
        if j["engine"] != "boltz" or not get_top(r):
            continue
        rec = dict(
            id=j["id"],
            direct_alert=item.get("zero_direct_pairs"),
            cofactor_kept=item.get("retained"),
            ligand_positive_control=item["ligand_control_changed"] == 2,
        )
        if j["metal"]:
            rec["intervention_both_unchanged"] = item["cofactor_shift_unchanged"] == 2
        alarms.append(rec)
    return {"table": rows, "contracts": contracts, "heme_scaffold_overlay": heme, "mask_validation": alarms}


def fit_rmsd_on_orders(f, mode, s, override=None):
    labels = f["names"][mode]
    coords = dict(f["ligand_crystal_A"])
    if override:
        coords.update(override)
    q = [coords[k] for k in labels["ccd_by_index"]]
    pred = s["ligand_xyz_A"]
    return math.sqrt(
        min(
            sum(math.dist(pred[i], ref) ** 2 for i, ref in zip(order, q, strict=True))
            for order in labels["symmetry_orders"]
        )
        / len(q)
    )


def alternate_rmsd(data):
    results = {}
    for r in data["runs"]:
        j = r["job"]
        f = data["fixtures"][j["fixture"]]
        if not f["ligand_altloc"]:
            continue
        choices = f["altloc_assignment_order"]
        fits = {}
        for tag in choices:
            extra = {k: v for letter in tag for k, v in f["ligand_altloc_coordinates_A"][letter].items()}
            fits[tag] = [fit_rmsd_on_orders(f, j["mode"], s, extra) for s in r["samples"]]
        results[j["id"]] = fits
    return results


def panels(data):
    """Groups are descriptive. Never pool therapies or treat samples as independent experiments."""
    groups = {}
    for r in data["runs"]:
        j = r["job"]
        e = j["engine"]
        f = data["fixtures"][j["fixture"]]
        key = "primary" if f["primary_domain"] else "supplement"
        label = "on" if j["metal"] else "off"
        names = [key + "_" + label, "all_" + label]
        for name in names:
            groups.setdefault(e, {}).setdefault(name, []).append(r)
    return groups


def group_counts(data):
    result = {}
    for engine, g in panels(data).items():
        result[engine] = {}
        for label, runs in g.items():
            row = dict(
                n_jobs=len(runs),
                n_scored=sum((r["output_state"] == "scored" for r in runs)),
                zero_exit=sum((r["returncode"] == 0 for r in runs)),
                n_zero_no_pose=sum((r["returncode"] == 0 and (not r["samples"]) for r in runs)),
                warning_lines=sum((warning_lines(r) for r in runs)),
                **{k: sum((warning_kinds(r)[k] for r in runs)) for k in warning_kinds(runs[0])},
                stderr_lines=sum((r["stderr"]["lines"] for r in runs)),
                flagged_log_lines=sum(
                    (q["domain_warning_lines"] for r in runs for q in r["log_events"].values())
                ),
            )
            for stage in ("stage1", "stage2"):
                samples = [(r, s) for r in runs for s in draws(r, stage)]
                if not samples:
                    continue
                for key, subset in (
                    (stage, samples),
                    (stage + "_selected", [(r, s) for r, s in samples if s["rank"] == 0]),
                ):
                    unit = [s for r, s in subset]
                    pb = sum((s["pb"]["passed"] for s in unit))
                    h_min = 85 if False else 80
                    tm_min = 0.8 if True else 0.85
                    stats = dict(
                        n=len(unit),
                        pb=pb,
                        pb_rate=pb / len(unit),
                        rmsd_lt2=sum((s["ligand_rmsd_A"] < 2 for s in unit)),
                        rmsd_median_A=statistics.median((s["ligand_rmsd_A"] for s in unit)),
                        high=sum((high(s, h_min, tm_min) for s in unit)),
                        high_with_pair=sum((pair_gate(s, h_min, tm_min) is True for s in unit))
                        if stage == "stage1"
                        else None,
                        high_and_pb=sum((high(s, h_min, tm_min) and s["pb"]["passed"] for s in unit)),
                    )
                    stats.update(
                        in_band=sum((s["network"]["all_in_band"] for s in unit)),
                        any_mapping_in_band=sum((s["network"]["any_consistent_mapping_in_band"] for s in unit)),
                        sidechain_intrusion=sum(
                            (any((v["sidechain_intrusion_1p5"] for v in s["sites"])) for s in unit)
                        ),
                        outside_high=sum((not s["network"]["all_in_band"] and high(s, 80, 0.8) for s in unit)),
                        outside_high_pb=sum(
                            (
                                not s["network"]["all_in_band"] and high(s, 80, 0.8) and s["pb"]["passed"]
                                for s in unit
                            )
                        ),
                    )
                    if stage == "stage1" and all(("overlay" in r for r, s in subset)):
                        stats["native_pass_rigid_fail"] = sum(
                            (
                                s["pb"]["passed"]
                                and (not r["overlay"][str(s["rank"])]["frames"]["pocket"]["pb"]["passed"])
                                for r, s in subset
                            )
                        )
                    row[key] = stats
            result[engine][label] = row
    return result


def aggregate(data):
    summary = aggregate_a(data)
    summary["counts"] = group_counts(data)
    summary["alternate_rmsd_A"] = alternate_rmsd(data)
    return summary


def flat_rows(data):
    out = []
    for r in data["runs"]:
        j = r["job"]
        for s in r["samples"] or [None]:
            v = dict(
                id=j["id"],
                engine=j["engine"],
                case=j["fixture"],
                input_sha256=j["input_sha256"],
                seed=j.get("seed", 42),
                repeat_of=j.get("repeat_of"),
                constraint_sha256=j.get("constraint_sha256"),
                protenix_deterministic=j.get("deterministic", False) if j["engine"] == "protenix" else None,
                changed_determinism=j.get("changed_determinism", False),
                exit=r["returncode"],
                state=r["output_state"],
                stderr_lines=r["stderr"]["lines"],
                warnings=warning_lines(r),
                **warning_kinds(r),
                arm=j.get("arm")
                or (("on" if j.get("metal") else "off") if True else j["fixture"].split("_")[-1]),
                stdout_sha256=r["stdout"]["sha256"],
                stderr_sha256=r["stderr"]["sha256"],
                domain_warning_lines=sum((q["domain_warning_lines"] for q in r["log_events"].values())),
            )
            if s:
                v.update(
                    {
                        k: s.get(k)
                        for k in (
                            "stage",
                            "rank",
                            "draw",
                            "coord_sha256",
                            "cif_sha256",
                            "pLDDT",
                            "ipTM",
                            "ipTM_A_B",
                            "ipTM_B_A",
                            "pTM",
                            "confidence_score",
                            "ligand_B_mean",
                            "ligand_rmsd_A",
                            "ligand_rmsd_exact_graph_A",
                            "ligand_rmsd_global_fit_A",
                            "pocket_ca_rmsd_A",
                            "contact_J_crystal",
                        )
                    }
                )
                ht = 85 if False else 80
                mt = 0.8 if True else 0.85
                v.update(high=high(s, ht, mt), high_with_pair=pair_gate(s, ht, mt))
                v.update(PB=s["pb"]["passed"], PB_failures=[k for k, x in s["pb"]["checks"].items() if not x])
                if s["rank"] == 0 and j["affinity"]:
                    fixed = s["stage"] == "stage1"
                    mode = "locked" if fixed else "native"
                    v.update(
                        affinity_readout=mode,
                        pIC50=score_value(r, mode),
                        affinity_probability_binary=score_value(r, mode, "affinity_probability_binary"),
                    )
                ds = [x for a in s["sites"] for x in a["ligand_donors"]]
                v.update(
                    donor_atoms=[a["pose_matched_atom"] for a in ds],
                    actual_d_A=[a["pose_matched_d_A"] for a in ds] if j["metal"] else None,
                    proxy_d_A=[a["pose_matched_proxy_A"] for a in ds],
                    nearest_sidechain_to_crystal_site_A=[a["nearest_sidechain"]["d_A"] for a in s["sites"]],
                    joint_in_band=s["network"]["all_in_band"],
                    any_mapping_in_band=s["network"]["any_consistent_mapping_in_band"],
                )
                if s["stage"] == "stage1" and "overlay" in r:
                    frames = r["overlay"][str(s["rank"])]["frames"]
                    v.update(rigid_overlay_PB={key: obs["pb"]["passed"] for key, obs in frames.items()})
            out.append(v)
    return out


def csv_bytes(rows):
    def scalar(v):
        if isinstance(v, (list, dict)):
            return json.dumps(v, ensure_ascii=False, separators=(",", ":"))
        if isinstance(v, bool):
            return int(v)
        return v

    columns = list(dict.fromkeys(k for r in rows for k in r))
    h = io.StringIO(newline="")
    w = csv.DictWriter(h, fieldnames=columns, lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: scalar(v) for k, v in r.items()})
    return h.getvalue().encode()


def repeat_summary(data):
    repeats = data.get("replicates", [])
    main = job_map(data)
    ledger = []
    for r in repeats:
        j = r["job"]
        old = main[j["repeat_of"]]
        a, b = (old["trace"], r["trace"])
        s, t = (get_top(old), get_top(r))
        entry = dict(
            id=j["id"],
            engine=j["engine"],
            repeat_of=j["repeat_of"],
            seed=j["seed"],
            exit=r["returncode"],
            n=len(r["samples"]),
            changed_determinism=j.get("changed_determinism", False),
            identical_input=j["input_sha256"] == old["job"]["input_sha256"],
            both_scored=bool(s and t),
        )
        if s and t and (j["engine"] == "protenix"):

            def confidences(r):
                return sorted(
                    (
                        (q["draw"], q["rank"], q["pLDDT"], q["ipTM"], q["pTM"], q["confidence_score"])
                        for q in draws(r)
                    )
                )

            entry.update(
                stage1_same_raw_draws=sum(
                    (i == k for i, k in zip(a["draw_hashes"], b["draw_hashes"], strict=True))
                ),
                same_confidence=confidences(old) == confidences(r),
                same_features=a["feature_hashes"] == b["feature_hashes"],
                same_top_pose=s["coord_sha256"] == t["coord_sha256"],
            )
        elif s and t and (j["engine"] == "chai"):
            orig = {q["draw"]: q["coord_sha256"] for q in draws(old)}
            entry.update(
                stage1_same_raw_draws=sum((q["coord_sha256"] == orig[q["draw"]] for q in draws(r))),
                same_confidence=a["draws"] == b["draws"],
                same_top_pose=s["coord_sha256"] == t["coord_sha256"],
            )
        elif s and t:
            entry.update(
                stage1_same_raw_draws=sum(
                    (
                        i == k
                        for i, k in zip(a["stage1"]["draw_hashes"], b["stage1"]["draw_hashes"], strict=True)
                    )
                ),
                same_confidence=a["stage1"]["metrics"] == b["stage1"]["metrics"],
                same_top_pose=s["coord_sha256"] == t["coord_sha256"],
            )
            if j["affinity"]:
                entry.update(
                    stage2_same_raw_draws=sum(
                        (
                            i == k
                            for i, k in zip(a["stage2"]["draw_hashes"], b["stage2"]["draw_hashes"], strict=True)
                        )
                    ),
                    native_equal=a["native"] == b["native"],
                    locked_equal=a["locked"] == b["locked"],
                    native_pIC50_diff=b["native"]["pIC50"] - a["native"]["pIC50"],
                )
        if s and t:
            mode = "ccd_smiles" if j["mode"] == "ccd" else j["mode"]
            f = data["fixtures"][j["fixture"]]
            names = f["names"][mode]["ccd_by_index"]
            left = sorted(draws(old), key=lambda q: q["draw"])
            right = sorted(draws(r), key=lambda q: q["draw"])
            per_draw = []
            for u, v in zip(left, right, strict=True):
                assert u["draw"] == v["draw"]
                ref = dict(zip(names, u["ligand_xyz_A"], strict=True))
                per_draw.append(fit_rmsd_on_orders(f, mode, v, ref))
            entry.update(
                ligand_rmsd_by_draw_A=per_draw,
                rank_changes=sum((u["rank"] != v["rank"] for u, v in zip(left, right))),
                PB_changes=sum((u["pb"]["passed"] != v["pb"]["passed"] for u, v in zip(left, right))),
                max_abs_delta_ipTM=max((abs(u["ipTM"] - v["ipTM"]) for u, v in zip(left, right))),
                max_abs_delta_pLDDT=max((abs(u["pLDDT"] - v["pLDDT"]) for u, v in zip(left, right))),
            )
        ledger.append(entry)
    result = {"ledger": ledger}
    again = []
    for r in repeats:
        j = r["job"]
        if j["seed"] != 2026:
            continue
        again.append(dict(r, job=dict(j, id=j["repeat_of"])))
    if again:
        sub = aggregate(dict(data, runs=again))
        result["seed2026_table"] = sub["table"]
        result["seed2026_counts"] = sub["counts"]
    return result


def contract_benchmark(data, iterations=200):
    # Warm, local JSON objects. Excludes file IO, parsing the PDB, hooks and all intervention forward calls.
    def sample(policy, seq):
        for x in seq:
            policy(*x)
        samples = []
        for i in range(iterations):
            start = time.perf_counter_ns()
            for x in seq:
                policy(*x)
            elapsed = time.perf_counter_ns() - start
            samples.append(elapsed / len(seq))
        samples.sort()
        return dict(
            n_cases=len(seq),
            iterations=iterations,
            median_ns_per_case=statistics.median(samples),
            p95_ns_per_case=samples[int(0.95 * (iterations - 1))],
            unit="per-case time inferred from batches",
        )

    static = []
    mask = []
    for r in data["runs"]:
        j = r["job"]
        f = data["fixtures"][j["fixture"]]
        static.append((f, j, data["inputs"][j["file"]]["text"]))
        if j["engine"] == "boltz" and j["metal"] and get_top(r):
            mask.append((f, r["trace"]))
    result = dict(preflight=sample(check_site_contract, static))
    if mask:
        result["mask"] = sample(check_mask_contract, mask)
    return result


# Offline verification uses the standard library only.
def near(x, y, tol=1.0e-9):
    assert math.isfinite(x) and math.isfinite(y) and abs(x - y) <= tol, (x, y, tol)


def equal_data(a, b):
    if isinstance(a, float):
        near(a, b, 1.0e-8)
    elif isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            equal_data(a[key], b[key])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            equal_data(x, y)
    else:
        assert a == b, (a, b)


def hexdigest(s):
    assert isinstance(s, str) and re.fullmatch("[0-9a-f]{64}", s), s


def check_pb(pb):
    assert len(pb["checks"]) == 22
    assert pb["passed"] == all(v is True for v in pb["checks"].values())


def check_activity(a, f):
    if "activity_id" not in a:
        return
    assert a["standard_relation"] == "=" and a["standard_units"] == "nM"
    assert a["target_uniprot"] == f.get("accession", f["reference"]["uniprot_resolved_header"].split("|")[1])
    assert a["molecule_chembl_id"] == f["molecule"]["chembl"]["hierarchy"]["parent_chembl_id"]
    for key in ("source", "target_lookup", "document", "crossref"):
        hexdigest(a[key]["sha256"])
    value = a["reported_value"]
    converted = (
        10 ** (9 - value)
        if a["reported_type"] == "pKi"
        else value * {"uM": 1000, "microM": 1000, "nM": 1}[a["reported_units"]]
    )
    near(math.log10(converted / a["standard_value"]), 0.0, 0.0002)


def verify_standalone(data):
    """Check live demo observations against the independent coordinate reduction."""
    demo = data["standalone_probe"]
    again = {r["job"]["repeat_of"]: r for r in data["replicates"] if r["job"]["seed"] == 42}
    assert demo["seed"] == 42 and set(demo["runs"]) <= again.keys()
    for key, entry in demo["runs"].items():
        r = again[key]
        j = r["job"]
        s = get_top(r)
        assert (
            r["returncode"] == entry["exit_code"]
            and r["stdout"] == entry["stdout"]
            and (r["stderr"] == entry["stderr"])
        )
        assert s["coord_sha256"] == entry["coord_sha256"] and entry["input_sha256"] == j["input_sha256"]
        for k in ("pLDDT", "ipTM", "confidence_score"):
            near(s[k], entry[k])
        if j["affinity"]:
            for k in ("native", "locked"):
                equal_data(entry[k], r["trace"][k])
        t = r["trace"]
        assert entry["ligand_shift_changed"] == [h["native"] != h["ligand_shift_x20"] for h in t["heads"]]
        if j["metal"]:
            assert entry["cofactor_atoms"] == t["stage2"]["atom_chain"].count("C")
            assert entry["direct_pairs"] == [h["direct_nonbinder_pairs"] for h in t["heads"]]
            assert entry["cofactor_shift_unchanged"] == [
                h["native"] == h["cofactor_shift_x20"] for h in t["heads"]
            ]
    equal_data(combine_demo(demo["runs"]), demo)


def check_fixtures(data):
    for key, f in data["fixtures"].items():
        assert sha(f["sequence"].encode()) == f["sequence_sha256"]
        ref = f["reference"]
        assert ref["pdb"] == f["pdb"] and ref["method"] == "X-RAY DIFFRACTION"
        hexdigest(ref["cif_sha256"])
        assert sha(ref["construct"].encode()) == ref["construct_sha256"]
        assert ref["rcsb_url"].endswith("/" + f["pdb"] + ".cif") and ref["doi"].lower().startswith("10.")
        assert f["molecule"]["ccd"] == f["ccd"]
        hexdigest(f["molecule"]["ccd_sha256"])
        che = f["molecule"]["chembl"]
        assert f["molecule"]["pubchem"]["InChIKey"] == che["parent_inchikey"]
        assert che["hierarchy"]["molecule_chembl_id"] == che["name_record"]
        hexdigest(che["parent_source"]["sha256"])
        if f.get("assay"):
            check_activity(f["assay"], f)
        assert {str(i) for i in f["pocket"]} <= f["ca"].keys()
        for labels in f["names"].values():
            assert set(labels["ccd_by_index"]) == set(f["ligand_crystal_A"])
        assert f["sequence"] == ref["construct"]
        if f["primary_domain"]:
            assert ref["resolution_A"] <= 2.2 and (not ref["differences"]) and f["assay"]
        annotated = {
            (t["auth_seq"], t["ligand_atom"])
            for t in f["ligand_metal_annotations"]
            if t["selected_distance_A"] < 2.45
        }
        assert annotated == {(c["auth_seq"], v[1]) for c in f["cofactors"] for v in c["donors"]}
        for c in f["cofactors"]:
            assert c["protein_donors"] and c["donors"] and (c["occupancy"] > 0)
            assert c["auth_xyz_A"][c["atom"]] == c["xyz"]
            for residue, name, d in c["donors"]:
                assert residue == f["lig_auth"]
                near(d, math.dist(f["ligand_crystal_A"][name], c["xyz"]))
        if key in data.get("crystal_controls", {}):
            for m in data["crystal_controls"][key].values():
                check_pb(m["pb"])


def verify_affinity(r):
    t = r["trace"]
    s1, s2 = t["stage1"], t["stage2"]
    assert s1["selected_sha256"] == s2["pre_affinity_coord_sha256"]
    assert s2["samples"] == 5 and s2["steps"] == 200 and len(t["heads"]) == 2
    kept = s2["tokens"]
    assert len(kept) == s2["tokens_retained"] <= s2["tokens_before"]
    ids = [i for tok in kept for i in range(tok[4], tok[4] + tok[5])]
    assert ids == s2["source_atom_indices"] == sorted(set(ids))
    assert [tok[1] for tok in kept for _ in range(tok[5])] == s2["atom_chain"]
    assert all(len(tok[7]) == tok[5] for tok in kept)
    nbind = sum(tk[6] for tk in kept)
    nprot = sum(tk[1] == "A" for tk in kept)
    assert nbind == s1["chain_sizes"]["B"]
    assert all((tok[1] == "B") == tok[6] for tok in kept)
    # Rebuild the logical byte mask from the surviving token list, independently of the trace counters.
    mask = bytes(
        (i[6] and k[1] == "A") or (k[6] and i[1] == "A") or (i[6] and k[6]) for i in kept for k in kept
    )
    excluded = [i for i, tok in enumerate(kept) if tok[1] not in ("A", "B")]
    for h in t["heads"]:
        assert h["observed_pair_mask_sha256"] == sha(mask)
        assert h["nonbinder_token_indices"] == excluded and h["direct_nonbinder_pairs"] == 0
        assert h["x_sha256"] == s2["selected_sha256"]
        assert h["token_pairs"] == 2 * nbind * nprot + nbind * nbind
        for k in ("s_sha256", "z_sha256", "locked_x_sha256", "observed_pair_mask_sha256"):
            hexdigest(h[k])
    assert t["heads"][0]["locked_x_sha256"] == t["heads"][1]["locked_x_sha256"]
    for mode in ["native", "locked"]:
        v = t[mode]
        near(v["affinity_pred_value"], statistics.mean(h[mode]["value"] for h in t["heads"]), 1.0e-6)
        near(
            v["affinity_probability_binary"],
            statistics.mean(h[mode]["probability"] for h in t["heads"]),
            1.0e-6,
        )
        near(6 - v["affinity_pred_value"], v["pIC50"])
        if mode == "native":
            assert v["affinity_pred_value"] == t["reported"]["affinity_pred_value"]
            assert v["affinity_probability_binary"] == t["reported"]["affinity_probability_binary"]


def verify_geometry(j, f, s):
    mode = "ccd_smiles" if j["mode"] == "ccd" else j["mode"]
    names = f["names"][mode]["ccd_by_index"]
    pos = s["ligand_xyz_A"]
    order = s["best_order"]
    assert order in f["names"][mode]["symmetry_orders"]
    near(s["ligand_rmsd_A"], fit_rmsd_on_orders(f, mode, s), 2e-06)
    assert sorted(order) == list(range(len(pos))) and len(names) == len(pos)
    mapped = [math.dist(pos[i], f["ligand_crystal_A"][name]) for name, i in zip(names, order, strict=True)]
    near(s["ligand_rmsd_A"], math.sqrt(sum((x * x for x in mapped)) / len(names)), 2e-06)
    assert s["ligand_rmsd_A"] <= s["ligand_rmsd_exact_graph_A"] + 1e-06
    for n, p in zip(names, order):
        assert f["ligand_elements"][n] == f["ligand_elements"][names[p]]
    q = s["nearest_protein"]
    near(math.dist(q["xyz_A"], pos[names.index(q["ligand_atom"])]), q["d_A"], 2e-06)
    c, t = (set(f["contacts"]), set(s["contacts"]))
    near(s["contact_J_crystal"], len(c & t) / len(c | t))
    errs = []
    ds = []
    for metal, site in zip(f["cofactors"], s["sites"], strict=True):
        assert bool(site["site_A"]) == j["metal"]
        x = site["nearest_sidechain"]
        near(math.dist(x["xyz_A"], metal["xyz"]), x["d_A"], 2e-06)
        if j["metal"]:
            near(math.dist(metal["xyz"], site["site_A"]), site["site_error_A"], 2e-06)
        for d, cr in zip(site["ligand_donors"], metal["donors"], strict=True):
            assert d["atom"] == cr[1] and d["crystal_d_A"] == cr[2]
            k = names.index(d["atom"])
            assert names[order[k]] == d["pose_matched_atom"]
            near(math.dist(metal["xyz"], pos[order[k]]), d["pose_matched_proxy_A"], 2e-06)
            if j["metal"]:
                near(math.dist(site["site_A"], pos[k]), d["d_A"], 2e-06)
                near(math.dist(site["site_A"], pos[order[k]]), d["pose_matched_d_A"], 2e-06)
            else:
                assert d["d_A"] is None and d["pose_matched_d_A"] is None
            ds.append(d["pose_matched_d_A"] if j["metal"] else d["pose_matched_proxy_A"])
            errs.append(abs(cr[2] - ds[-1]))
    near(max(errs), s["network"]["max_deviation_A"])
    assert all((1.5 <= v <= 2.8 for v in ds)) == s["network"]["all_in_band"]


def verify_job(data, r):
    j = r["job"]
    f = data["fixtures"][j["fixture"]]
    t = r["trace"]
    assert j["part"] == PART
    assert j["samples"] == 5 and j["steps"] in (100, 200)
    item = data["inputs"][j["file"]]
    assert sha(item["text"].encode()) == item["sha256"] == j["input_sha256"]
    assert f["sequence"] in item["text"]
    if j.get("constraint"):
        extra = data["inputs"][j["constraint"]]
        assert sha(extra["text"].encode()) == extra["sha256"] == j["constraint_sha256"]
    assert isinstance(r["returncode"], int)
    for key in ("stderr", "stdout"):
        st = r[key]
        hexdigest(st["sha256"])
        assert st["lines"] >= st["nonempty_lines"] >= st["warning_lines"] >= 0
        assert st["bytes"] >= st["lf"] >= 0
    if t:
        hexdigest(r["trace_sha256"])
        assert sha((json.dumps(t, indent=2, ensure_ascii=False) + "\n").encode()) == r["trace_sha256"], j["id"]
    if "products" in r:
        allfiles = r["products"]["files"]
        digests = set()
        for k, entry in allfiles.items():
            assert not Path(k).is_absolute() and ".." not in Path(k).parts and (entry["bytes"] >= 0)
            hexdigest(entry["sha256"])
            digests.add(entry["sha256"])
        assert sum((k.endswith(".cif") for k in allfiles)) == r["n_cif"]
        if t:
            assert allfiles["trace.json"]["sha256"] == r["trace_sha256"]
        for v in r["samples"]:
            if v["stage"] == "stage1":
                assert v["cif_sha256"] in digests
                if "confidence_sha256" in v:
                    assert v["confidence_sha256"] in digests
                if j["engine"] == "chai":
                    assert r["products"]["chai_draw_score_sha256"][str(v["draw"])] in digests
        if r["samples"] and j["engine"] == "protenix":
            runtime = r["products"]["protenix_report"]
            if j.get("deterministic"):
                assert (
                    t["deterministic_algorithms"]
                    and t["cudnn_deterministic"]
                    and (t["workspace_config"] == ":4096:8")
                )
            assert runtime["seed"] == 42 and runtime["steps"] == j["steps"] and (runtime["cycles"] == 10)
            assert runtime["n_atom"] == t["atoms"] and runtime["n_token"] == t["tokens"]
            assert runtime["strict"] and runtime["model"] == "protenix_base_default_v1.0.0"
        if r["samples"] and j["engine"] == "boltz":
            for st in ("stage1", "stage2"):
                if st in t:
                    assert t[st]["input_npz_sha256"] in digests
            if j["affinity"]:
                assert (
                    sum((Path(k).name.startswith("affinity_") and k.endswith(".json") for k in allfiles)) == 1
                )
    if r["output_state"] != "scored":
        assert not r["samples"]
        assert (
            r["output_state"] == "nonzero_exit"
            and r["returncode"] != 0
            or (r["output_state"] == "no_pose" and r["n_cif"] == 0)
        )
        return
    assert r["returncode"] == 0
    assert set(r["atom_mapping_to_ccd"].values()) == set(f["ligand_crystal_A"])
    assert r["n_cif"] >= 5
    assert all((s["stage"] in ("stage1", "stage2") for s in r["samples"]))
    for stage in ("stage1", "stage2"):
        ds = draws(r, stage)
        if stage == "stage2" and (not j["affinity"]):
            assert not ds
            continue
        assert [s["rank"] for s in ds] == list(range(5))
        assert sorted((s["draw"] for s in ds)) == list(range(5))
        q = [s["ipTM" if stage == "stage2" else "confidence_score"] for s in ds]
        assert all((x + 1e-06 >= y for x, y in zip(q, q[1:]))), (j["id"], q)
        for s in ds:
            hexdigest(s["coord_sha256"])
            if stage == "stage1":
                hexdigest(s["cif_sha256"])
            assert 0 <= s["pLDDT"] <= 100 and 0 <= s["ipTM"] <= 1.0
            check_pb(s["pb"])
            if "protein_only_pb" in s:
                check_pb(s["protein_only_pb"])
            if j["engine"] == "boltz":
                d = s["draw"]
                assert t[stage]["draw_by_rank"][s["rank"]] == d
                assert t[stage]["draw_hashes"][d] == s["coord_sha256"]
                assert t[stage]["steps"] == (200 if stage == "stage2" else j["steps"])
                m = t[stage]["metrics"]
                near(s["pLDDT"], m["complex_plddt"][d] * 100)
                near(s["ipTM"], m["iptm"][d])
                if stage == "stage1":
                    assert s["max_export_error_A"] < 0.001
            if j["engine"] == "protenix":
                assert (
                    t["draw_hashes"][s["draw"]] == s["coord_sha256"]
                    and t["rank_by_draw"][s["draw"]] == s["rank"]
                )
            if j["engine"] == "chai":
                rec = t["draws"][s["draw"]]
                near(s["pLDDT"], rec["plddt_100"])
            verify_geometry(j, f, s)
    if "overlay" in r:
        assert len(r["overlay"]) == 5
        for s in draws(r):
            ctrl = r["overlay"][str(s["rank"])]
            assert ctrl["coord_sha256"] == s["coord_sha256"]
            near(ctrl["frames"]["pocket"]["ca_rmsd_A"], s["pocket_ca_rmsd_A"])
            assert len(ctrl["protein_donors"]) == sum((len(c["protein_donors"]) for c in f["cofactors"]))
            for frame in ctrl["frames"].values():
                hexdigest(frame["protein_cofactor_coord_sha256"])
                check_pb(frame["pb"])
    if j["affinity"]:
        assert j["engine"] == "boltz"
        verify_affinity(r)


def check_dataset(data):
    check_fixtures(data)
    runs = data["runs"] + data.get("replicates", [])
    assert len(set(r["job"]["id"] for r in runs)) == len(runs)
    for r in runs:
        try:
            verify_job(data, r)
        except Exception as exc:
            raise ValueError("Invalid archived run " + r["job"]["id"]) from exc
    equal_data(aggregate(data), data["summary"])
    if "repeat_checks" in data:
        equal_data(repeat_summary(data), data["repeat_checks"])
    if "crystal_controls" in data:
        assert set(data["crystal_controls"]) == {
            k for k, f in data["fixtures"].items() if f.get("is_ref", True)
        }
    if "standalone_probe" in data:
        verify_standalone(data)
    return dict(
        primary_runs=len(data["runs"]),
        repeat_runs=len(data.get("replicates", [])),
        poses=sum(len(r["samples"]) for r in runs),
        no_pose=sum(not r["samples"] for r in runs),
    )


def verify_files(evidence):
    for name, expected in EXPECTED.items():
        if filehash(evidence / name) != expected:
            raise ValueError("SHA-256 mismatch in " + name)
    data = read(evidence / AUDIT)
    assert data["part"] == PART
    assert data["software_sha256"] == EXPECTED["environment.json"]
    software = read(evidence / "environment.json")
    for r in data["runs"] + data["replicates"]:
        versions = r["trace"].get("versions")
        if not versions:
            continue
        engine = r["job"]["engine"]
        expected = software[engine]
        assert versions["python"] == expected["python"]
        assert versions["accelerator"] == software["shared"]["hardware"]
        for k in (
            "rdkit",
            "gemmi",
            "torch",
            {"boltz": "boltz", "protenix": "protenix", "chai": "chai_lab"}[engine],
        ):
            assert versions[k] == expected["dependencies"][k]
    if "standalone_probe" in data:
        assert set(data["standalone_probe"]["runs"]) == {j["repeat_of"] for j, body in DEMO}
    for j, body in DEMO:
        assert sha(body.encode()) == j["input_sha256"] == data["inputs"][j["file"]]["sha256"]
    status = check_dataset(data)
    assert csv_bytes(data["summary"]["table"]) == (evidence / TABLE).read_bytes()
    assert csv_bytes(flat_rows(data)) == (evidence / DRAWS).read_bytes()
    assert csv_bytes(flat_rows(dict(data, runs=data["replicates"]))) == (evidence / REPEATS).read_bytes()
    print("Verified", AUDIT, json.dumps(status, sort_keys=True))


# Optional replay of the entire archived panel.
def inventory(bundle):
    return bundle["runs"] + bundle.get("replicates", [])


def prepare(evidence, root):
    """Restore exact inputs and labels into an empty, user-selected directory."""
    bundle = read(evidence / AUDIT)
    assert filehash(evidence / AUDIT) == EXPECTED[AUDIT]
    base = root / "inputs"
    root.mkdir(exist_ok=False, parents=True)
    base.mkdir()
    for leaf, info in bundle["inputs"].items():
        assert Path(leaf).name == leaf
        assert sha(info["text"].encode()) == info["sha256"]
        (base / leaf).write_bytes(info["text"].encode())
    dump(root / "data" / ("panel_" + PART + ".json"), bundle["fixtures"])
    dump(root / "order.json", [r["job"]["id"] for r in inventory(bundle)])
    for engine in ENGINES:
        jobs = [r["job"] for r in inventory(bundle) if r["job"]["engine"] == engine]
        dump(root / (engine + ".json"), jobs)
    print("Restored", len(bundle["inputs"]), "files into", root)


def batch(engine, only):
    jobs = read(engine + ".json")
    if only:
        jobs = [j for j in jobs if j["id"] in only]
        assert {j["id"] for j in jobs} == set(only)
    bad = []
    for j in jobs:
        path = Path("logs") / (j["id"] + ".json")
        if not path.exists():
            logged_run(j)
        info = read(path)
        assert info["job"] == j
        if info["returncode"] != 0:
            bad.append(j["id"])
    if bad:
        raise SystemExit("Nonzero subprocess exits " + ", ".join(bad))


def reduced_replay():
    p = Path("data") / ("panel_" + PART + ".json")
    data = dict(
        part=PART,
        fixtures=read(p),
        inputs={},
        runs=[],
        replicates=[],
        crystal_controls=read("controls_" + PART + ".json"),
    )
    for engine in ENGINES:
        for j in read(engine + ".json"):
            path = Path("scored") / (j["id"] + ".json")
            if not path.is_file():
                continue
            r = read(path)
            assert r["job"] == j
            for ext in ("reexport", "graph", "links", "overlay", "products"):
                probe = Path(ext) / path.name
                if probe.exists():
                    r[ext] = read(probe)
            data["replicates" if "repeat_of" in j else "runs"].append(r)
            for key in ("file", "constraint"):
                if key not in j:
                    continue
                fp = Path("inputs") / j[key]
                data["inputs"][j[key]] = dict(sha256=filehash(fp), text=fp.read_text())
    order = {key: index for index, key in enumerate(read("order.json"))}
    for group in ("runs", "replicates"):
        data[group].sort(key=lambda r: order[r["job"]["id"]])
    data["summary"] = aggregate(data)
    if all((z["job"]["repeat_of"] in job_map(data) for z in data["replicates"])):
        data["repeat_checks"] = repeat_summary(data)
    if data["runs"]:
        data["contract_benchmark"] = contract_benchmark(data)
    if not data["runs"]:
        raise SystemExit("No scored primary inputs")
    print(check_dataset(data))
    dump("replay.json", data)
    Path("replay_table.csv").write_bytes(csv_bytes(data["summary"]["table"]))
    Path("replay_draws.csv").write_bytes(csv_bytes(flat_rows(data)))
    if data["replicates"]:
        Path("replay_repeats.csv").write_bytes(csv_bytes(flat_rows(dict(data, runs=data["replicates"]))))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep scientific assertions enabled")
    if len(sys.argv) > 1 and sys.argv[1] == "child":
        run_child(json.loads(sys.argv[2]))
        return
    if len(sys.argv) > 1 and sys.argv[1] == "--verify":
        sys.argv[1] = "verify"
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "mode", nargs="?", default="verify", choices=("verify", "demo", "prepare", "run", "score", "report")
    )
    p.add_argument("folder", nargs="?", type=Path, help="Optional evidence directory for verify")
    p.add_argument(
        "--evidence", type=Path, default=Path(__file__).resolve().parents[1] / "evidence" / "codex_w9"
    )
    p.add_argument("--work", type=Path, help="Fresh demo or replay folder, then same folder for later steps")
    p.add_argument("--engine", choices=ENGINES, default="boltz")
    p.add_argument("--only", nargs="+", help="Restrict run to these recorded job IDs")
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    evidence = (a.folder or a.evidence).resolve()
    if a.mode == "verify":
        verify_files(evidence)
        return
    if not a.work:
        p.error("Supply --work for a local execution")
    root = a.work.resolve()
    if a.mode == "demo":
        standalone(root)
    elif a.mode == "prepare":
        prepare(evidence, root)
    else:
        os.chdir(root)
        if a.mode == "run":
            batch(a.engine, a.only)
        elif a.mode == "report":
            reduced_replay()
        else:
            ids = [p.stem for p in sorted(Path("logs").glob("*.json"))]
            if a.mode == "score":
                if not Path("controls_" + PART + ".json").exists():
                    score_crystals(PART)
                score_selected(ids, workers=a.workers)
                archive_metadata(ids)
                overlay_all(ids)


if __name__ == "__main__":
    main()
