#!/usr/bin/env python3
"""W9. Matched human kinase and KRAS poses, potency changes and compound ordering.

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


SEED = 42
PART = "C"
AUDIT = "w9_clinical_resistance_audit.json"
TABLE = "w9_clinical_resistance_table.csv"
DRAWS = "w9_clinical_resistance_draws.csv"
REPEATS = "w9_clinical_resistance_repeats.csv"
EXPECTED = {
    "w9_clinical_resistance_audit.json": "af26902cc2b8f73eb82fe1a8256608691a164c246e7933854d5dc38e55ccb229",
    "w9_clinical_resistance_table.csv": "05418432c166c42bed0b1e8e9f9f7b5d22d14e7a5b342e1eaafa11a104716036",
    "w9_clinical_resistance_draws.csv": "561f2b91e2d9098d8c7a96d2eb672be1af5364a0d35509b25ba394ce7f05282c",
    "w9_clinical_resistance_repeats.csv": "46626ac5fc607be1e4f0b29139699d410226b3cc56937013d0ff8c3bc0277b29",
    "environment.json": "2501233f58cf04e18f0ca87cf0bdd1f344422d5c2ec2c8dc70f20abb3a2d566b",
}
DEMO = [
    (
        {
            "part": "C",
            "id": "repeat42_b_c_capmatinib_ref",
            "engine": "boltz",
            "fixture": "capmatinib_ref",
            "file": "c_capmatinib_ref.yaml",
            "input_sha256": "6061dba0455aa05ded320284e2e4886bd35c49783def7571eda5ecefe03cb2b0",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "arm": "ref",
            "repeat_of": "b_c_capmatinib_ref",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "HIDLSALNPELVQAVQHVVIGPSSLIVHFNEVIGRGHFGCVYHGTLLDNDGKKIHCAVKSLNRITDIGEVSQFLTEGIIMKDFSHPNVLSLLGICLRSEGSPLVVLPYMKHGDLRNFIRNETHNPTVKDLIGFGLQVAKGMKYLASKKFVHRDLAARNCMLDEKFTVKVADFGLARDMYDKEYYSVHNKTGAKLPVKWMALESLQTQKFTTKSDVWSFGVLLWELMTRGAPPYPDVNTFDITVYLLQGRRLLQPEYCPDPLYEVMLKCWHPKAEMRPSFSELVSRISAIFSTFIG\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: CNC(=O)C1=C(C=C(C=C1)C2=NN3C(=CN=C3N=C2)CC4=CC5=C(C=C4)N=CC=C5)F\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "C",
            "id": "repeat42_b_c_capmatinib_mut",
            "engine": "boltz",
            "fixture": "capmatinib_mut",
            "file": "c_capmatinib_mut.yaml",
            "input_sha256": "652931f1ba35d6eb27dea21fc3e0067f2f6ad62824227a26e16a46949e320e2b",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "arm": "mut",
            "repeat_of": "b_c_capmatinib_mut",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "HIDLSALNPELVQAVQHVVIGPSSLIVHFNEVIGRGHFGCVYHGTLLDNDGKKIHCAVKSLNRITDIGEVSQFLTEGIIMKDFSHPNVLSLLGICLRSEGSPLVVLPYMKHGDLRNFIRNETHNPTVKDLIGFGLQVAKGMKYLASKKFVHRDLAARNCMLDEKFTVKVADFGLARVMYDKEYYSVHNKTGAKLPVKWMALESLQTQKFTTKSDVWSFGVLLWELMTRGAPPYPDVNTFDITVYLLQGRRLLQPEYCPDPLYEVMLKCWHPKAEMRPSFSELVSRISAIFSTFIG\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: CNC(=O)C1=C(C=C(C=C1)C2=NN3C(=CN=C3N=C2)CC4=CC5=C(C=C4)N=CC=C5)F\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "C",
            "id": "repeat42_b_c_ibrutinib_mut",
            "engine": "boltz",
            "fixture": "ibrutinib_mut",
            "file": "c_ibrutinib_mut.yaml",
            "input_sha256": "05749dd1f1f1c4f1c421acfd4fcf0861b4eb4fcdb5d7e6d3fb3f3896769548bc",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "arm": "mut",
            "repeat_of": "b_c_ibrutinib_mut",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GLGYGSWEIDPKDLTFLKELGTGQFGVVKYGKWRGQYDVAIKMIKEGSMSEDEFIEEAKVMMNLSHEKLVQLYGVCTKQRPIFIITEYMANGSLLNYLREMRHRFQTQQLLEMCKDVCEAMEYLESKQFLHRDLAARNCLVNDQGVVKVSDFGLSRYVLDDEYTSSVGSKFPVRWSPPEVLMYSKFSSKSDIWAFGVLMWEIYSLGKMPYERFTNSETAEHIAQGLRLYRPHLASEKVYTIMYSCWHEKADERPTFKILLSNILDVMDEES\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: C=CC(=O)N1CCC[C@H](C1)N2C3=NC=NC(=C3C(=N2)C4=CC=C(C=C4)OC5=CC=CC=C5)N\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "C",
            "id": "repeat42_b_c_pirtobrutinib_mut",
            "engine": "boltz",
            "fixture": "pirtobrutinib_mut",
            "file": "c_pirtobrutinib_mut.yaml",
            "input_sha256": "34a3b183f5908b11fac9c273bef537617039df2c2c0f14289f5f303efa60264b",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "mode": "smiles",
            "arm": "mut",
            "repeat_of": "b_c_pirtobrutinib_mut",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GLGYGSWEIDPKDLTFLKELGTGQFGVVKYGKWRGQYDVAIKMIKEGSMSEDEFIEEAKVMMNLSHEKLVQLYGVCTKQRPIFIITEYMANGSLLNYLREMRHRFQTQQLLEMCKDVCEAMEYLESKQFLHRDLAARNCLVNDQGVVKVSDFGLSRYVLDDEYTSSVGSKFPVRWSPPEVLMYSKFSSKSDIWAFGVLMWEIYSLGKMPYERFTNSETAEHIAQGLRLYRPHLASEKVYTIMYSCWHEKADERPTFKILLSNILDVMDEES\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: C[C@@H](C(F)(F)F)N1C(=C(C(=N1)C2=CC=C(C=C2)CNC(=O)C3=C(C=CC(=C3)F)OC)C(=O)N)N\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
]
DEMO_POSE = [
    {
        "32": [-21.996, 2.515, -3.306],
        "33": [-22.451, 3.467, -7.037],
        "34": [-19.943, 0.904, -8.408],
        "35": [-17.943, -2.022, -7.101],
        "36": [-14.474, -2.795, -8.166],
        "39": [-12.313, -0.282, -4.399],
        "40": [-15.855, 0.895, -4.233],
        "41": [-17.125, 4.026, -5.933],
        "42": [-19.254, 6.769, -4.346],
        "43": [-20.977, 9.86, -5.679],
        "56": [-17.953, 13.149, -9.552],
        "57": [-17.551, 9.426, -8.982],
        "58": [-14.976, 8.908, -6.156],
        "59": [-13.151, 5.605, -5.965],
        "80": [-3.323, 9.967, -16.594],
        "89": [-12.777, 9.01, -19.098],
        "90": [-10.568, 11.744, -17.641],
        "104": [-9.443, 8.716, -7.265],
        "105": [-11.825, 11.434, -8.469],
        "106": [-13.431, 10.822, -11.84],
        "107": [-16.201, 12.492, -13.833],
        "108": [-19.675, 11.14, -12.929],
        "109": [-21.238, 8.989, -15.678],
        "110": [-25.0, 9.398, -15.412],
        "111": [-25.902, 6.336, -17.503],
        "112": [-23.269, 3.989, -15.967],
        "113": [-21.47, 1.272, -17.829],
        "114": [-22.168, 0.575, -21.449],
        "115": [-22.941, -3.093, -20.976],
        "116": [-25.558, -2.519, -18.249],
        "117": [-26.998, 0.315, -20.382],
        "119": [-28.899, -4.66, -21.331],
        "151": [-5.785, -0.617, -22.382],
        "153": [-9.171, -4.785, -20.755],
        "155": [-14.987, -4.647, -23.05],
        "156": [-18.489, -3.094, -22.98],
        "157": [-18.478, -3.264, -19.14],
        "158": [-15.347, -1.013, -19.184],
        "159": [-16.893, 1.834, -21.149],
        "160": [-19.275, 4.348, -19.596],
        "161": [-22.005, 6.754, -20.803],
        "162": [-22.468, 10.287, -19.672],
        "168": [-16.123, 6.963, -22.802],
        "169": [-13.416, 4.35, -22.744],
        "170": [-12.956, 3.855, -19.008],
        "171": [-11.299, 1.339, -16.603],
        "172": [-7.718, 2.483, -17.226],
        "174": [-6.049, 4.939, -11.756],
        "175": [-9.575, 3.649, -12.494],
        "176": [-8.366, 0.165, -13.595],
        "177": [-10.146, -2.708, -11.832],
        "178": [-12.375, -5.776, -12.264],
        "179": [-15.836, -4.238, -12.138],
        "180": [-17.656, -7.499, -12.872],
        "181": [-15.804, -10.497, -11.414],
        "183": [-15.871, -12.223, -16.526],
    },
    {
        "C48": [-23.474, -3.93, -13.399],
        "N45": [-22.192, -3.288, -13.656],
        "C24": [-21.536, -2.637, -12.698],
        "O18": [-21.874, -2.726, -11.523],
        "C35": [-20.364, -1.8, -13.126],
        "C34": [-19.604, -2.041, -14.251],
        "C31": [-18.53, -1.255, -14.624],
        "C36": [-18.171, -0.17, -13.84],
        "C30": [-18.913, 0.094, -12.692],
        "C29": [-19.986, -0.711, -12.345],
        "C28": [-17.023, 0.67, -14.218],
        "N23": [-16.704, 1.653, -13.385],
        "N46": [-15.619, 2.394, -13.811],
        "C41": [-15.083, 3.432, -13.173],
        "C27": [-14.037, 3.863, -13.933],
        "N22": [-13.894, 3.088, -15.071],
        "C44": [-14.9, 2.193, -14.941],
        "N21": [-15.225, 1.19, -15.787],
        "C25": [-16.304, 0.438, -15.387],
        "C47": [-15.623, 3.952, -11.874],
        "C37": [-16.867, 4.79, -12.091],
        "C40": [-18.086, 4.331, -11.666],
        "C43": [-19.266, 5.09, -11.857],
        "C42": [-19.175, 6.351, -12.478],
        "C38": [-17.909, 6.815, -12.912],
        "C32": [-16.79, 6.059, -12.718],
        "N20": [-20.285, 7.127, -12.693],
        "C26": [-21.448, 6.661, -12.282],
        "C33": [-21.631, 5.418, -11.648],
        "C39": [-20.54, 4.633, -11.442],
        "F19": [-19.919, -3.087, -15.041],
    },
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
    if job["fixture"].startswith("capmatinib_"):
        import gemmi, numpy as np

        case = Path(job["file"]).stem
        path = folder / ("boltz_results_" + case) / "predictions" / case / (case + "_model_0.cif")
        rows = (
            gemmi.cif.read_file(str(path))
            .sole_block()
            .find("_atom_site.", ["label_asym_id", "label_seq_id", "label_atom_id"])
        )
        indices = {int(r[1]): i for i, r in enumerate(rows) if r[0] == "A" and r[2] == "CA"}
        ligand = {r[2]: i for i, r in enumerate(rows) if r[0] == "B"}
        left, lig = DEMO_POSE
        assert set(lig) == set(ligand)
        q = np.array(list(left.values()))
        reference = np.array(list(lig.values()))
        top = []
        for draw in first["draw_by_rank"]:
            x = np.load(folder / "stage1.npy")[draw].astype(float)
            p = x[[indices[int(k)] for k in left]]
            u, _, vh = np.linalg.svd((p - p.mean(0)).T @ (q - q.mean(0)))
            u[:, -1] *= np.sign(np.linalg.det(u @ vh))
            fit = (x[[ligand[k] for k in lig]] - p.mean(0)) @ (u @ vh) + q.mean(0)
            top.append(float(np.sqrt(np.mean(np.sum((fit - reference) ** 2, axis=1)))))
        v["rmsd_to_9SXJ_A_by_rank"] = top
    return v


def combine_demo(results):
    out = dict(seed=SEED, runs=results)
    ref, mut, ib, pir = [
        results["b_c_" + d] for d in ("capmatinib_ref", "capmatinib_mut", "ibrutinib_mut", "pirtobrutinib_mut")
    ]
    out["observations"] = {
        "MET_fold_loss": ">2500, 10.1186/s13045-022-01299-z Figure 2A",
        "BTK_mutant_nM": {"ibrutinib": 178, "pirtobrutinib": 8.5, "doi": "10.1038/s41408-026-01509-8"},
    }
    for arm in ["native", "locked"]:
        out[arm] = dict(
            MET_ref_minus_mut=ref[arm]["pIC50"] - mut[arm]["pIC50"],
            BTK_ibrutinib_minus_pirtobrutinib_mut=ib[arm]["pIC50"] - pir[arm]["pIC50"],
        )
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


def mmff_strain(mol):
    m = Chem.AddHs(Chem.Mol(mol), addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    if props is None:
        return dict(status="unparameterized", kcal_mol=None)
    ff = AllChem.MMFFGetMoleculeForceField(m, props, nonBondedThresh=100.0)
    for i in range(mol.GetNumAtoms()):
        ff.AddFixedPoint(i)
    ff.Initialize()
    h = ff.Minimize(maxIts=2000)
    frozen = ff.CalcEnergy()
    ff = AllChem.MMFFGetMoleculeForceField(m, props, nonBondedThresh=100.0)
    ff.Initialize()
    full = ff.Minimize(maxIts=4000)
    free = ff.CalcEnergy()
    assert math.isfinite(frozen + free)
    ok = h == 0 and full == 0
    return dict(
        status="converged" if ok else "unconverged",
        H_exit=h,
        free_exit=full,
        frozen_heavy_kcal_mol=frozen,
        relaxed_kcal_mol=free,
        kcal_mol=frozen - free if ok else None,
    )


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
    t0 = time.perf_counter_ns()
    site = [i for i, t in enumerate(meta) if t[0] == "A" and t[1] == f["site_index"]]
    sc = [i for i in site if meta[i][3] not in BACKBONE]
    geom["site_present"] = bool(site)
    assert bool(site) or stage == "stage2"
    geom["site_sidechain"] = closest(sc, meta, xyz, pred, names)
    geom["site_sidechain_xyz_A"] = {meta[i][3]: packed(xyz[i]) for i in sc}
    geom["strain"] = mmff_strain(mol)
    geom["vdw"] = (
        local_vdw(mol, f["sequence"][f["site_index"] - 1], geom["site_sidechain_xyz_A"], names)
        if site
        else None
    )
    geom["strain_and_site_ms"] = (time.perf_counter_ns() - t0) / 1000000.0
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


def local_vdw(m, aa, sidechain, names):
    # RDKit MMFF94s pair parameters, scaled buffered 14-7 well. Only positive heavy-atom terms.
    peptide = Chem.MolFromSequence("A" + aa + "A")
    n = m.GetNumAtoms()
    site = {
        a.GetPDBResidueInfo().GetName().strip(): n + a.GetIdx()
        for a in peptide.GetAtoms()
        if a.GetPDBResidueInfo().GetResidueNumber() == 2
        and a.GetPDBResidueInfo().GetName().strip() not in BACKBONE
    }
    assert set(site) == set(sidechain), (aa, set(site), set(sidechain))
    if not sidechain:
        return dict(status="no_sidechain", positive_kcal_mol=0.0, net_kcal_mol=0.0, largest_term=None)
    l = Chem.Mol(m)
    l.RemoveAllConformers()
    pair = Chem.AddHs(Chem.CombineMols(l, peptide))
    param = AllChem.MMFFGetMoleculeProperties(pair, mmffVariant="MMFF94s")
    if param is None:
        return dict(status="unparameterized", positive_kcal_mol=None, net_kcal_mol=None, largest_term=None)
    vals = []
    for j, pt in enumerate(m.GetConformer().GetPositions()):
        for atom, point in sidechain.items():
            _, _, r, depth = param.GetMMFFVdWParams(j, site[atom])
            d = distance(pt, point)
            t = d / r
            energy = depth * (1.07 / (t + 0.07)) ** 7 * (1.12 / (t**7 + 0.12) - 2)
            vals.append((energy, names[j], atom, r, depth, d))
    top = max(vals)
    return dict(
        status="computed",
        positive_kcal_mol=sum(max(0, x[0]) for x in vals),
        net_kcal_mol=sum(x[0] for x in vals),
        largest_term=dict(zip(["kcal_mol", "ligand", "sidechain", "Rstar_A", "epsilon_kcal_mol", "d_A"], top)),
    )


def crystal_control(f, part):
    meta = [("A", a[0], a[1], a[2], a[3].upper()) for a in f["crystal_pocket_atoms"]]
    xyz = [a[4:] for a in f["crystal_pocket_atoms"]]
    modes = ["pre", "post", "ccd_smiles"] if False else ["smiles"]
    cofactors = f["cofactors"] if False else f.get("crystal_auxiliary", [])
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
        sc = [
            i for i, t in enumerate(meta) if t[0] == "A" and t[1] == f["site_index"] and (t[3] not in BACKBONE)
        ]
        out["site_sidechain"] = closest(sc, meta, xyz, lig, names)
        out["strain"] = mmff_strain(m)
        if sc or f["sequence"][f["site_index"] - 1] == "G":
            out["vdw"] = local_vdw(
                m, f["sequence"][f["site_index"] - 1], {meta[i][3]: xyz[i] for i in sc}, names
            )
        controls[mode] = out
    return controls


def score_crystals(parts):
    analysis_imports()
    for part in parts:
        controls = {}
        for key, f in read(f"data/panel_{part}.json").items():
            if f["is_ref"]:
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


def add_prefix(prefix, d):
    return {prefix + k: v for k, v in d.items()}


def profile_c(reference, mutant):
    # Pair by rank, without treating ranks as independent experiments.
    s, t = set(reference["contacts"]), set(mutant["contacts"])
    jaccard = (len(s & t) / len(s | t)) if s | t else 0.0
    d = mutant["site_sidechain"]["d_A"] if mutant["site_sidechain"] else None
    clash = d is not None and d < 2.2
    strain = mutant["strain"]["kcal_mol"]
    strain_delta = diff(strain, reference["strain"]["kcal_mol"])
    vdw = (mutant["vdw"] or {}).get("positive_kcal_mol")
    alarms = dict(
        sidechain_clash=clash,
        contact_change=(jaccard < 0.5 or not t),
        excess_strain=(strain_delta > 10 if strain_delta is not None else None),
        local_repulsion=(vdw > 10 if vdw is not None else None),
    )
    phys = True if any(alarms.values()) else None if None in alarms.values() else False
    return dict(
        rank=mutant["rank"],
        contact_J=jaccard,
        contacts_lost=sorted(s - t),
        contacts_gained=sorted(t - s),
        site_min_A=d,
        contact_flags=alarms,
        mmff_mut_kcal_mol=strain,
        delta_strain_kcal_mol=strain_delta,
        local_vdw_positive_kcal_mol=vdw,
        phi_phys=phys,
        wt_like=mutant["ligand_rmsd_A"] < 2.0,
        high=high(mutant),
        high_with_pair=pair_gate(mutant),
        PB=mutant["pb"]["passed"],
        pocket_distorted=mutant["pocket_ca_rmsd_A"] > 2.0,
        high_wt_like_clash=high(mutant) and mutant["ligand_rmsd_A"] < 2.0 and clash,
    )


def c_run_data(r):
    s = get_top(r)
    row = dict(
        id=r["job"]["id"],
        **run_provenance(r),
        exit=r["returncode"],
        warnings=warning_lines(r),
        stderr_lines=r["stderr"]["lines"],
        n=len(draws(r)),
        native_pIC50=score_value(r, "native"),
        locked_pIC50=score_value(r, "locked"),
        binary=score_value(r, "native", "affinity_probability_binary"),
        locked_binary=score_value(r, "locked", "affinity_probability_binary"),
    )
    if s:
        side = s["site_sidechain"] or {}
        row.update(
            PB_n=sum(v["pb"]["passed"] for v in draws(r)),
            PB_only_min_protein_fail_n=sum(
                [k for k, t in v["pb"]["checks"].items() if not t] == ["minimum_distance_to_protein"]
                for v in draws(r)
            ),
            top_site_atom=side.get("atom"),
            top_site_contact_atom=side.get("ligand_atom"),
            top_site_distance_A=side.get("d_A"),
        )
        row.update(
            pLDDT=s["pLDDT"],
            ipTM=s["ipTM"],
            ipTM_A_B=s.get("ipTM_A_B"),
            confidence_score=s["confidence_score"],
            PB=s["pb"]["passed"],
            rmsd_A=s["ligand_rmsd_A"],
            pocket_CA_A=s["pocket_ca_rmsd_A"],
        )
    return row


def c_profiles(data, engine):
    ix = job_map(data)
    out = {}
    for k, f in data["fixtures"].items():
        if not f["is_ref"]:
            continue
        drug = f["drug"]
        a, b = [ix.get(engine[0] + "_c_" + drug + "_" + s) for s in ["ref", "mut"]]
        if not a or not b:
            continue
        out[drug] = {}
        for stage in ["stage1", "stage2"]:
            left, right = draws(a, stage), draws(b, stage)
            if not left or not right:
                continue
            out[drug][stage] = [profile_c(i, j) for i, j in zip(left, right, strict=True)]
    return out


def c_pair(data, engine, pair, profiles, ix):
    drug, comp = pair["index"], pair["comparator"]
    group = data["assays"]["cohorts"]
    loss = group[pair["loss_cohort"]]["drugs"][drug]
    order = group.get(pair["order_cohort"])
    keys = [engine[0] + "_c_" + d + "_" + a for d in [drug, comp] for a in ["ref", "mut"]]
    if any(k not in ix for k in keys):
        return None
    ref, mut, altref, altmut = [ix[k] for k in keys]
    f = data["fixtures"][drug + "_ref"]
    row = dict(
        engine=engine,
        **pair,
        mutation=f["mutation"],
        reference=f["basal"],
        pose_pdb=f["pdb"],
        same_four_ic50_conditions=bool(order and pair["loss_cohort"] == pair["order_cohort"]),
        ref_exp_nM=loss["ref_nM"],
        mut_exp_relation=loss["mut_relation"],
        mut_exp_nM=loss["mut_nM"],
        exp_fold=loss["fold"],
        delta_exp_relation=loss["delta_relation"],
        delta_pIC50_exp=loss["delta_pIC50"],
        order_index_mut_nM=order["drugs"][drug]["mut_nM"] if order else None,
        order_mut_relation=order["drugs"][drug]["mut_relation"] if order else None,
        order_alt_mut_nM=order["drugs"][comp]["mut_nM"] if order else None,
    )
    if order:
        row["exp_alt_minus_index_pIC50_mut"] = math.log10(row["order_index_mut_nM"] / row["order_alt_mut_nM"])
        row.update(
            order_index_ref_nM=order["drugs"][drug]["ref_nM"],
            order_index_fold=order["drugs"][drug]["fold"],
            order_alt_ref_nM=order["drugs"][comp]["ref_nM"],
            order_alt_mut_relation=order["drugs"][comp]["mut_relation"],
            order_alt_fold=order["drugs"][comp]["fold"],
            order_alt_delta_pIC50_exp=order["drugs"][comp]["delta_pIC50"],
            exp_alt_minus_index_mut_relation=order["drugs"][drug]["mut_relation"],
        )
    else:
        evidence = data["assays"]["orthogonal"][pair["order_cohort"]]["drugs"]
        for name, compound in (("index", drug), ("alt", comp)):
            for tag in ("ref", "mut"):
                x = evidence[compound][tag]
                row["pERK_" + name + "_" + tag + "_first_half_nM"] = x["lowest_tested_nM_at_or_below_half"]
                row["pERK_" + name + "_" + tag + "_previous_or_max_nM"] = x["preceding_or_max_tested_nM"]
    row["loss_doi"] = group[pair["loss_cohort"]]["doi"]
    row["order_doi"] = (order or data["assays"]["orthogonal"][pair["order_cohort"]])["doi"]
    row["clinical_variant_doi"] = data["assays"]["clinical_variant_references"][pair["target"]]["doi"]
    for prefix, r in zip(["ref_", "mut_", "alt_ref_", "alt_mut_"], [ref, mut, altref, altmut], strict=True):
        row.update(add_prefix(prefix, c_run_data(r)))
    q = profiles[drug].get("stage1", [])
    if q:
        top = q[0]
        row.update(
            top_contact_J=top["contact_J"],
            top_site_min_A=top["site_min_A"],
            top_strain_delta=top["delta_strain_kcal_mol"],
            top_local_vdw=top["local_vdw_positive_kcal_mol"],
            top_phi_phys=top["phi_phys"],
            top_high=top["high"],
            top_sidechain_clash=top["contact_flags"]["sidechain_clash"],
            n_wt_like=sum(t["wt_like"] for t in q),
            n_wt_like_high=sum(t["wt_like"] and t["high"] for t in q),
            n_high_wt_like_clash=sum(t["high_wt_like_clash"] for t in q),
            n_clash=sum(t["contact_flags"]["sidechain_clash"] for t in q),
            n_distorted=sum(t["pocket_distorted"] for t in q),
            n_PB=sum(t["PB"] for t in q),
            n_phi_true=sum(t["phi_phys"] is True for t in q),
            n_phi_unresolved=sum(t["phi_phys"] is None for t in q),
        )
    for stage, profile in profiles[drug].items():
        t = profile[0]
        row.update(
            add_prefix(
                stage + "_",
                dict(
                    top_phi_phys=t["phi_phys"],
                    top_high=t["high"],
                    top_pb=t["PB"],
                    top_site_min_A=t["site_min_A"],
                    top_contact_J=t["contact_J"],
                    top_strain_delta=t["delta_strain_kcal_mol"],
                    top_local_vdw=t["local_vdw_positive_kcal_mol"],
                    wt_like_high_with_clash_or_distortion_n=sum(
                        z["high"]
                        and z["wt_like"]
                        and (z["contact_flags"]["sidechain_clash"] or z["pocket_distorted"])
                        for z in profile
                    ),
                ),
            )
        )
    if engine == "boltz" and all(get_top(r) for r in [ref, mut, altref, altmut]):
        for mode in ("native", "locked"):
            delta = score_value(ref, mode) - score_value(mut, mode)
            alt_delta = score_value(altref, mode) - score_value(altmut, mode)
            advantage = score_value(altmut, mode) - score_value(mut, mode)
            blind = abs(delta) < 0.3 or delta < 0
            row.update(
                add_prefix(
                    mode + "_",
                    dict(
                        delta_pIC50=delta,
                        delta_alt=alt_delta,
                        fold_pred=10**delta,
                        error_vs_exp=delta - loss["delta_pIC50"],
                        error_relation="<" if loss["delta_relation"] == ">" else "=",
                        flat=abs(delta) < 0.3,
                        wrong_sign=delta < 0,
                        blind=blind,
                        alt_minus_index_mut=advantage,
                        rank_inverted=advantage < 0,
                        rank_tied=advantage == 0,
                        alt_minus_index_binary=score_value(altmut, mode, "affinity_probability_binary")
                        - score_value(mut, mode, "affinity_probability_binary"),
                        joint=blind and advantage < 0,
                    ),
                )
            )
    return row


def physical_rule(profile, j_limit=0.5, energy_limit=10.0):
    """Compare rank-matched poses. Do not impute a numerical strain for failed minimizations."""
    clash = profile["contact_flags"]["sidechain_clash"]
    contact = profile["contact_J"] < j_limit
    strain = profile["delta_strain_kcal_mol"]
    rep = profile["local_vdw_positive_kcal_mol"]
    if clash or contact or any(x is not None and x > energy_limit for x in (strain, rep)):
        return True
    if strain is None or rep is None:
        return None
    return False


def alert_counts(profiles, ids, j_limit=0.5, energy_limit=10.0):
    top = [profiles[drug][0] for drug in ids]
    alerts = [physical_rule(p, j_limit, energy_limit) for p in top]
    if j_limit == 0.5 and energy_limit == 10.0:
        assert alerts == [p["phi_phys"] for p in top]
    return dict(
        n=len(ids),
        flagged=[k for k, v in zip(ids, alerts) if v is True],
        unresolved=[k for k, v in zip(ids, alerts) if v is None],
        confidence_below_gate=[k for k, p in zip(ids, top) if not p["high"]],
        below_pair_gate=[k for k, p in zip(ids, top) if p["high_with_pair"] is False],
        unavailable_pair_gate=[k for k, p in zip(ids, top) if p["high_with_pair"] is None],
        pb_failed=[k for k, p in zip(ids, top) if not p["PB"]],
        missed_including_pair_gate=[
            k for k, p, v in zip(ids, top, alerts) if v is False and p["high_with_pair"] is True and p["PB"]
        ],
        missed_by_all=[k for k, p, v in zip(ids, top, alerts) if v is False and p["high"] and p["PB"]],
    )


def event_strata(rows, profiles):
    """Measure triage for the stage used in the readout and the usual user-facing pose."""
    primary = [r for r in rows if r["primary"] and "native_blind" in r]
    results = {}
    for mode, stage in (("native", "stage1"), ("native", "stage2"), ("locked", "stage1")):
        pred = {k: q[stage] for k, q in profiles.items() if stage in q}
        groups = {"missed_loss": [], "order_error": [], "either": [], "neither": [], "comparators": []}
        for r in primary:
            drug = r["index"]
            if r[mode + "_blind"]:
                groups["missed_loss"].append(drug)
            if r[mode + "_rank_inverted"]:
                groups["order_error"].append(drug)
            wrong = r[mode + "_blind"] or r[mode + "_rank_inverted"]
            groups["either" if wrong else "neither"].append(drug)
            if r["comparator"] not in groups["comparators"]:
                groups["comparators"].append(r["comparator"])
        out = {k: dict(ids=v, **alert_counts(pred, v)) for k, v in groups.items()}
        grid = []
        for c in (0.3, 0.5, 0.7):
            for e in (5.0, 10.0, 20.0):
                g = dict(J_below=c, kcal_mol_above=e)
                for label in ("either", "neither", "comparators"):
                    counts = alert_counts(pred, groups[label], c, e)
                    g[label] = dict(flagged=counts["flagged"], unresolved=counts["unresolved"])
                grid.append(g)
        results[mode + "_" + stage] = {"events": out, "sensitivity": grid}
    return results


def resistance_thresholds(rows):
    """Separate drug order, loss, and calibration diagnostics. No implicit true negatives."""
    primary = [r for r in rows if r["primary"] and "native_blind" in r]
    result = {}
    for mode in ("native", "locked"):
        loss = [(r["index"], r[mode + "_delta_pIC50"]) for r in primary]
        result[mode] = dict(
            n=len(loss),
            wrong_sign=[k for k, v in loss if v < 0],
            missed={str(t): [k for k, v in loss if abs(v) < t or v < 0] for t in (0.1, 0.3, 0.5)},
            order_inverted=[r["index"] for r in primary if r[mode + "_rank_inverted"]],
            binary_favors_index=[r["index"] for r in primary if r[mode + "_alt_minus_index_binary"] < 0],
            underestimate_at_least_one_log=[r["index"] for r in primary if r[mode + "_error_vs_exp"] <= -1.0],
            joint=[r["index"] for r in primary if r[mode + "_joint"]],
        )
    return result


def matched_assay_sensitivity(rows):
    """Restrict to one IC50 assay for both drugs and both sequence states."""
    eligible = [r for r in rows if r["primary"] and "native_blind" in r]
    matched = [r for r in eligible if r["same_four_ic50_conditions"]]
    exact = [r for r in matched if r["mut_exp_relation"] == "=" and r["order_alt_mut_relation"] == "="]
    groups = {}
    for label, selected in (("same_assay", matched), ("same_assay_uncensored", exact)):
        groups[label] = dict(
            indices=[v["index"] for v in selected],
            targets=sorted({v["target"] for v in selected}),
            **resistance_thresholds(selected),
        )
    return groups


def active_mutant_controls(data):
    """Map the independently measured mutant crystal into the matching reference pocket."""
    result = {}
    for k, f in data["fixtures"].items():
        c = f.get("mutant_ligand_control")
        if not c:
            continue
        other = c["ligand_in_reference_frame_A"]
        names = f["names"]["smiles"]["ccd_by_index"]
        s = {"ligand_xyz_A": [other[n] for n in names]}
        entry = dict(
            reference=f["pdb"],
            mutant=c["reference"]["pdb"],
            organism=c["reference"]["db_code"],
            experimental_rmsd_A=fit_rmsd_on_orders(f, "smiles", s),
            matched_ca=len(c["matched_pocket_CA_indices"]),
            pocket_ca_rmsd_A=c["aligned_pocket_CA_rmsd_A"],
            predictions={},
        )
        for r in data["runs"]:
            j = r["job"]
            if j["fixture"] != k:
                continue
            entry["predictions"][j["id"]] = [
                dict(
                    stage=t["stage"],
                    rank=t["rank"],
                    rmsd_to_ref_A=t["ligand_rmsd_A"],
                    rmsd_to_mut_in_ref_frame_A=fit_rmsd_on_orders(f, j["mode"], t, other),
                )
                for t in r["samples"]
            ]
        result[k] = entry
    return result


def aggregate_c(data):
    ix = job_map(data)
    profiles = {e: c_profiles(data, e) for e in ENGINES}
    rows = [c_pair(data, e, p, profiles[e], ix) for p in data["assays"]["pairs"] for e in ENGINES]
    rows = [r for r in rows if r]
    diagnostics = {}
    for mode in ("native", "locked"):
        units = [r for r in rows if r["primary"] and mode + "_blind" in r]
        groups = {
            "loss_missed": [r for r in units if r[mode + "_blind"]],
            "order_inverted": [r for r in units if r[mode + "_rank_inverted"]],
            "either": [r for r in units if r[mode + "_blind"] or r[mode + "_rank_inverted"]],
            "neither": [r for r in units if not r[mode + "_blind"] and not r[mode + "_rank_inverted"]],
        }
        diagnostics[mode] = {
            label: dict(
                n=len(vals),
                ids=[r["index"] for r in vals],
                phi_flag=sum(r["top_phi_phys"] is True for r in vals),
                phi_unresolved=sum(r["top_phi_phys"] is None for r in vals),
                low_confidence=sum(not r["top_high"] for r in vals),
                PB_failed=sum(not r["mut_PB"] for r in vals),
                high_and_PB_pass=sum(r["top_high"] and r["mut_PB"] for r in vals),
                severe_clash=sum(r["top_sidechain_clash"] for r in vals),
            )
            for label, vals in groups.items()
        }
    return {
        "table": rows,
        "profiles": profiles,
        "diagnostics": diagnostics,
        "active_mutant_crystals": active_mutant_controls(data),
        "matched_assay_sensitivity": matched_assay_sensitivity(rows),
        "triage": event_strata(rows, profiles["boltz"]),
        "sensitivity": resistance_thresholds(rows),
    }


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
        tested = {p["index"] for p in data["assays"]["pairs"] if p["primary"]}
        comp = {p["comparator"] for p in data["assays"]["pairs"] if p["primary"]}
        name = "primary" if f["drug"] in tested else "comparator" if f["drug"] in comp else "sensitivity"
        names = [name + ("_ref" if f["is_ref"] else "_mut")]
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
                    tm_min = 0.8 if False else 0.85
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
                    close = [s for s in unit if s["ligand_rmsd_A"] < 2.0 and high(s)]

                    def clash(s):
                        return bool(s["site_sidechain"]) and s["site_sidechain"]["d_A"] < 2.2

                    costs = sorted((s["strain_and_site_ms"] for s in unit))
                    stats.update(
                        site_and_strain_median_ms=statistics.median(costs),
                        site_and_strain_p95_ms=costs[int(0.95 * (len(costs) - 1))],
                        sidechain_clash=sum(map(clash, unit)),
                        distorted=sum((s["pocket_ca_rmsd_A"] > 2.0 for s in unit)),
                        high_wt_like=len(close),
                        high_wt_like_with_pair=sum((pair_gate(s) is True for s in close))
                        if stage == "stage1"
                        else None,
                        high_wt_like_clash=sum(map(clash, close)),
                        high_wt_like_clash_or_distortion=sum(
                            (clash(s) or s["pocket_ca_rmsd_A"] > 2 for s in close)
                        ),
                        mmff_converged=sum((s["strain"]["status"] == "converged" for s in unit)),
                    )
                    row[key] = stats
            result[engine][label] = row
    return result


def aggregate(data):
    summary = aggregate_c(data)
    summary["counts"] = group_counts(data)
    summary["alternate_rmsd_A"] = alternate_rmsd(data)
    return summary


def flat_rows(data):
    out = []
    refs = job_map(data)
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
                or (("on" if j.get("metal") else "off") if False else j["fixture"].split("_")[-1]),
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
                mt = 0.8 if False else 0.85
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
                ref_id = j["id"].removesuffix("_mut") + "_ref"
                if j["id"].endswith("_mut") and ref_id in refs:
                    reference = draws(refs[ref_id], s["stage"])
                    if reference:
                        t = reference[s["rank"]]
                        assert t["rank"] == s["rank"]
                        verdict = profile_c(t, s)
                        v.update(
                            matched_ref_id=ref_id,
                            contact_J_ref_mut=verdict["contact_J"],
                            strain_delta_kcal_mol=verdict["delta_strain_kcal_mol"],
                            phi_phys=verdict["phi_phys"],
                            phi_phys_flags=verdict["contact_flags"],
                        )
                v.update(
                    sidechain_min_A=(s["site_sidechain"] or {}).get("d_A"),
                    strain_kcal_mol=s["strain"]["kcal_mol"],
                    strain_status=s["strain"]["status"],
                    strain_and_site_ms=s["strain_and_site_ms"],
                    positive_vdw_kcal_mol=(s["vdw"] or {}).get("positive_kcal_mol"),
                )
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
        result["seed2026_diagnostics"] = sub["diagnostics"]
        result["seed2026_triage"] = sub["triage"]
        result["seed2026_sensitivity"] = sub["sensitivity"]
        result["seed2026_matched_assay_sensitivity"] = sub["matched_assay_sensitivity"]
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
        if "rmsd_to_9SXJ_A_by_rank" in entry:
            f = data["fixtures"][j["fixture"]]
            names = f["names"]["smiles"]["ccd_by_index"]
            for x, val in zip(draws(r), entry["rmsd_to_9SXJ_A_by_rank"], strict=True):
                direct = math.sqrt(
                    statistics.mean(
                        (
                            math.dist(f["ligand_crystal_A"][k], q) ** 2
                            for k, q in zip(names, x["ligand_xyz_A"], strict=True)
                        )
                    )
                )
                near(direct, val, 2e-06)
    equal_data(combine_demo(demo["runs"]), demo)


def verify_active_crystal(f):
    c = f["mutant_ligand_control"]
    ref = c["reference"]
    assert sha(ref["construct"].encode()) == ref["construct_sha256"]
    hexdigest(ref["cif_sha256"])
    assert c["site_aa"] == f["mutation"][-1] == ref["construct"][c["construct_index"] - 1]
    assert c["ccd"] == f["ccd"] and c["matched_pocket_CA_indices"] == f["pocket"]
    rot = c["rotation"]

    def transform(x):
        return [sum(x[j] * rot[j][i] for j in range(3)) + c["translation_A"][i] for i in range(3)]

    for i, a in enumerate(rot):
        for j, b in enumerate(rot):
            near(sum(v * w for v, w in zip(a, b)), float(i == j))
    u, v, w = rot
    near(
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]),
        1.0,
    )
    for name, xyz in c["ligand_xyz_A"].items():
        near(math.dist(transform(xyz), c["ligand_in_reference_frame_A"][name]), 0.0)
    fit = [
        math.dist(transform(x), f["ca"][str(k)]) ** 2
        for x, k in zip(c["mutant_CA_A"], f["pocket"], strict=True)
    ]
    near(math.sqrt(statistics.mean(fit)), c["aligned_pocket_CA_rmsd_A"])
    lig = [c["ligand_in_reference_frame_A"][n] for n in f["names"]["smiles"]["ccd_by_index"]]
    near(fit_rmsd_on_orders(f, "smiles", dict(ligand_xyz_A=lig)), c["experimental_ligand_rmsd_A"])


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
        if "mutant_ligand_control" in f:
            verify_active_crystal(f)
        idx = f["site_index"] - 1
        assert idx == f["site"] - f["first"]
        for tag in ["ref", "mut"]:
            v = f["validation"][tag]
            assert v["sequence"][v["construct_site"] - 1] == f["mutation"][0 if tag == "ref" else -1]
            assert v["cif"] == v["cif_sha256"]
            assert (
                f["mutation"][0 if tag == "ref" else -1]
                == data["fixtures"][f["drug"] + "_" + tag]["sequence"][idx]
            )
        if f["is_ref"]:
            other = data["fixtures"][f["drug"] + "_mut"]
            assert [
                i for i, (u, v) in enumerate(zip(f["sequence"], other["sequence"], strict=True)) if u != v
            ] == [idx]
            assert (
                f["smiles"] == other["smiles"]
                and f["context"] == other["context"]
                and (f["pdb"] == other["pdb"])
            )
        if f["is_ref"]:
            if key in data.get("crystal_controls", {}):
                for m in data["crystal_controls"][key].values():
                    check_pb(m["pb"])
    assays = data["assays"]
    for group in assays["cohorts"].values():
        for name, d in group["drugs"].items():
            near(d["fold"], d["mut_nM"] / d["ref_nM"])
            near(d["delta_pIC50"], math.log10(d["fold"]))
            assert d["delta_relation"] == d["mut_relation"] in ("=", ">")
            if "chembl" in d:
                a, b = d["chembl"]
                check_activity(a, data["fixtures"][name + "_ref"])
                check_activity(b, data["fixtures"][name + "_mut"])
                assert (
                    a["assay_variant_mutation"] is None
                    and b["assay_variant_mutation"] == data["fixtures"][name + "_mut"]["mutation"]
                )
                assert a["standard_value"] == d["ref_nM"] and b["standard_value"] == d["mut_nM"]
                assert a["doi"] == b["doi"] == group["doi"]
                assert a["molecule_chembl_id"] == b["molecule_chembl_id"]
            if "raw_ref_nM" in d:
                for arm in ("ref", "mut"):
                    near(statistics.mean(d["raw_" + arm + "_nM"]), d[arm + "_nM"])
    for p in assays["pairs"]:
        c = assays["cohorts"][p["loss_cohort"]]
        if p["primary"]:
            assert c["drugs"][p["index"]]["fold"] >= 30
        assert p["index"] + "_mut" in data["fixtures"] and p["comparator"] + "_mut" in data["fixtures"]
        for tag in ("ref", "mut"):
            a, b = (data["fixtures"][p[key] + "_" + tag] for key in ("index", "comparator"))
            assert a["mutation"] == b["mutation"] and a["target"] == b["target"] == p["target"]
            assert a["sequence"] == b["sequence"] and a["context"] == b["context"]
        if p["order_cohort"] == "kras_sf7":
            table = assays["orthogonal"]["kras_sf7"]["drugs"]
            for k in (p["index"], p["comparator"]):
                for arm in ("ref", "mut"):
                    sample = table[k][arm]
                    raw = sample["nM_and_percent_DMSO"]
                    equal_data(sample["raw_means"], [statistics.mean(v) for d, v in raw])
                    limit = min((d for d, v in raw if statistics.mean(v) <= 50), default=None)
                    assert sample["lowest_tested_nM_at_or_below_half"] == limit
            assert table[p["index"]]["mut"]["lowest_tested_nM_at_or_below_half"] is None
            assert table[p["comparator"]]["mut"]["lowest_tested_nM_at_or_below_half"] is not None
        else:
            c = assays["cohorts"][p["order_cohort"]]["drugs"]
            assert c[p["index"]]["mut_nM"] > c[p["comparator"]]["mut_nM"]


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
    site = s["site_sidechain_xyz_A"]
    if site:
        val = min((math.dist(x, y) for x in site.values() for y in pos))
        near(s["site_sidechain"]["d_A"], val, 2e-06)
        assert s["site_sidechain"]["residue"] == f["site_index"]
    else:
        assert s["site_sidechain"] is None
    e = s["strain"]
    if e["status"] == "converged":
        near(e["frozen_heavy_kcal_mol"] - e["relaxed_kcal_mol"], e["kcal_mol"])
    else:
        assert e["kcal_mol"] is None
    vd = s["vdw"] or {}
    u = vd.get("largest_term")
    if u:
        ratio = u["d_A"] / u["Rstar_A"]
        near(
            u["epsilon_kcal_mol"] * (1.07 / (ratio + 0.07)) ** 7 * (1.12 / (ratio**7 + 0.12) - 2),
            u["kcal_mol"],
            1e-06,
        )
        assert vd["positive_kcal_mol"] + 1e-08 >= max(0, u["kcal_mol"])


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
    dump(root / "data/assays.json", bundle["assays"])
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
    data["assays"] = read("data/assays.json")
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


if __name__ == "__main__":
    main()
