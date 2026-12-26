"""Run Boltz-2 CLI inference, recording the native crop and both actual affinity-head inputs."""

from pathlib import Path as P
import csv, json, os, pickle, random, sys, time
from importlib.metadata import version
import numpy as np

if __name__ == "__main__" and sys.argv[1] == "B":
    os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
import torch
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem

# This installed RDKit no longer automatically re-exports Descriptors in AllChem.
AllChem.Descriptors = Descriptors
from rdkit.Chem.MolStandardize.rdMolStandardize import Uncharger
from boltz.data.crop.affinity import AffinityCropper
from boltz.data.types import StructureV2
from boltz.data.parse import schema
from boltz.data.module.inferencev2 import PredictionDataset
from boltz.model.models.boltz2 import Boltz2
from boltz.model.modules.affinity import AffinityModule
import boltz.main as bm
from chemistry import probe, digest, labels


def read(p):
    return json.loads(p.read_bytes())


def put(p, x):
    p.write_text(json.dumps(x, indent=2, allow_nan=False))


def sha_arr(x):
    return digest(np.ascontiguousarray(x).tobytes())


def torch_sha(t):
    return sha_arr(t.detach().contiguous().view(torch.uint8).cpu().numpy())


def seed_for(key, slot, cycle):
    return int(digest(f"12012|{key}|{slot}|{cycle}")[:8], 16) % (2**31 - 1)


def reseed(seed):
    np.random.seed(seed)
    random.seed(seed)
    torch.manual_seed(seed)


def create_inputs(folder, keys, by):
    folder.mkdir(exist_ok=False, parents=True)
    seq = read(P("work/receptor/receptor.json"))["sequence"]
    ids = read(P("out/w12_boltz_preflight.json"))["template_ids"]
    assert ids == ["A1", "B1"]
    for k in keys:
        # JSON syntax is also unambiguous YAML.
        packet = dict(
            version=1,
            sequences=[
                dict(protein=dict(id=["A", "B"], sequence=seq, msa="empty")),
                dict(ligand=dict(id="L", smiles=by[k]["smiles_pH74"])),
            ],
            templates=[dict(pdb="work/receptor/dimer.pdb", chain_id=["A", "B"], template_id=ids)],
            properties=[dict(affinity=dict(binder="L"))],
        )
        put(folder / (k + ".yaml"), packet)


def mapmol(root, key, sm, st, guard):
    inp = Chem.MolFromSmiles(sm)
    generated = pickle.loads((root / "processed/mols" / (key + ".pkl")).read_bytes())["LIG1"]
    g = Chem.Mol(generated)
    g.RemoveAllConformers()
    Chem.SanitizeMol(g)
    assert g.GetNumAtoms() == inp.GetNumAtoms()
    exact = Chem.MolToSmiles(g) == Chem.MolToSmiles(inp)
    if guard:
        assert exact, (key, sm, Chem.MolToSmiles(g))
    if exact:
        order = g.GetSubstructMatch(inp, useChirality=True)
    else:
        un = Uncharger()
        a, b = un.uncharge(g), un.uncharge(inp)
        Chem.SanitizeMol(a)
        Chem.SanitizeMol(b)
        assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b)
        order = a.GetSubstructMatch(b, useChirality=True)
    assert len(order) == inp.GetNumAtoms()
    actual = Chem.RenumberAtoms(g, list(order))
    names = [a.GetProp("name") for a in actual.GetAtoms()]
    assert list(st.chains["name"]) == ["A", "B", "L"]
    start = int(st.chains["atom_idx"][-1])
    raw = list(st.atoms["name"][start:])
    assert len(set(names)) == len(names) == len(raw) and set(names) == set(raw)
    indices = [start + raw.index(n) for n in names]
    meta = dict(
        expected_smiles=sm,
        model_smiles=Chem.MolToSmiles(actual),
        model_charge=Chem.GetFormalCharge(actual),
        charge_changed=Chem.GetFormalCharge(actual) != Chem.GetFormalCharge(inp),
        exact_graph=exact,
        model_labels=labels(actual),
        ligand_names=names,
        ligand_indices=indices,
        ordered_molblock=Chem.MolToMolBlock(actual),
    )
    return actual, meta


def launch(st, job, keys, cyc):
    assert version("boltz") == "2.2.1" and torch.cuda.device_count() == 1
    by = {r["id"]: r for r in csv.DictReader(open("out/w12_cohort_120.csv"))}
    target = P("work/s3") / job / f"round{cyc}"
    solo = st == "B"
    guard = st != "A"
    if solo:
        assert len(keys) == 1
        torch.use_deterministic_algorithms(True)
        torch.backends.cudnn.benchmark = False
        torch.backends.cudnn.deterministic = True
    out = target / (keys[0] if solo else "batch")
    folder = out / "inputs"
    create_inputs(folder, keys, by)
    data = folder / (keys[0] + ".yaml") if solo else folder
    root = out / ("boltz_results_" + data.stem)
    reports = {}
    crops = {}
    seen = []
    head_in = []
    live = {}
    for k in keys:
        sd = target / "traces" / k
        sd.mkdir(parents=True, exist_ok=False)
        reports[k] = dict(
            id=k,
            stack=st,
            cycle=cyc,
            job=job,
            boltz=version("boltz"),
            torch=torch.__version__,
            yaml_sha256=digest((folder / (k + ".yaml")).read_bytes()),
            heads=[],
        )
    original_crop = AffinityCropper.crop
    original_head = AffinityModule.forward
    original_step = Boltz2.predict_step
    original_item = PredictionDataset.__getitem__
    original_std = schema.standardize
    original_embed = schema.AllChem.ETKDGv3
    orig_trainer = bm.Trainer
    if guard:
        # Accept the exact frozen microstate after checking that native normalization is parent-equivalent.
        rev = {by[k]["smiles_pH74"]: k for k in keys}

        def locked_smi(sm):
            native = original_std(sm)
            k = rev[sm]
            reports[k]["native_standardized"] = native
            a, b = [Uncharger().uncharge(Chem.MolFromSmiles(x)) for x in [sm, native]]
            assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b)
            live["embed"] = seed_for(k, "embed", cyc)
            return sm

        def seeded_embed(*args, **kwargs):
            options = original_embed(*args, **kwargs)
            options.randomSeed = live["embed"]
            return options

        schema.standardize = locked_smi
        schema.AllChem.ETKDGv3 = seeded_embed
    if solo:

        def trainer(*args, **kw):
            kw["precision"] = "32-true"
            return orig_trainer(*args, **kw)

        bm.Trainer = trainer

    def item(self, idx):
        k = self.manifest.records[idx].id
        live["feature_key"] = k
        if guard:
            reseed(seed_for(k, "feat2" if self.affinity else "feat1", cyc))
        return original_item(self, idx)

    def crop(self, *args, **kw):
        value = original_crop(self, *args, **kw)
        feature_key = live["feature_key"]
        assert feature_key not in crops
        crops[feature_key] = value.tokens.copy()
        return value

    def head(self, *args, **kw):
        x = kw["x_pred"]
        mask = kw["feats"]["atom_pad_mask"][0].bool()
        xyz = x[0, 0, mask].detach().float().cpu().numpy().copy()
        head_in.append(xyz)
        native = original_head(self, *args, **kw)

        def val(y):
            return dict(
                value=y["affinity_pred_value"].item(),
                probability=y["affinity_logits_binary"].sigmoid().item(),
            )

        meta = dict(
            native=val(native),
            native_xyz_sha256=sha_arr(xyz),
            s_sha256=torch_sha(kw["s_inputs"]),
            z_sha256=torch_sha(kw["z"]),
        )
        if guard:
            lock = x.clone()
            coords = live["coords"]
            lock[0, 0, mask] = torch.as_tensor(coords, device=x.device, dtype=x.dtype)
            actual = lock[0, 0, mask].float().cpu().numpy()
            assert np.array_equal(actual, coords)
            replay = original_head(self, *args, **dict(kw, x_pred=lock))
            meta.update(locked=val(replay), locked_xyz_sha256=sha_arr(actual))
        reports[live["key"]]["heads"].append(meta)
        return native

    def step(self, batch, batch_idx, dataloader_idx=0):
        k = batch["record"][0].id
        obs = reports[k]
        p = target / "traces" / k
        aff = self.affinity_prediction
        stage = "affinity" if aff else "structure"
        assert stage not in obs
        seen.append([k, stage])
        live["key"] = k
        tick = time.monotonic()
        if guard:
            reseed(seed_for(k, stage, cyc))
        cfg = dict(
            position=int(batch_idx),
            steps=int(self.predict_args["sampling_steps"]),
            draws=int(self.predict_args["diffusion_samples"]),
            recycles=int(self.predict_args["recycling_steps"]),
            seed=seed_for(k, stage, cyc) if guard else None,
            steering=self.steering_args.copy(),
            rng_before=torch_sha(torch.cuda.get_rng_state()),
            cpu_before=torch_sha(torch.get_rng_state()),
            autocast=torch.is_autocast_enabled("cuda"),
            deterministic_algorithms=torch.are_deterministic_algorithms_enabled(),
            kernels=bool(self.use_kernels),
            matmul=torch.get_float32_matmul_precision(),
        )
        obs[stage] = cfg
        pred = root / "predictions" / k
        path = pred / f"pre_affinity_{k}.npz" if aff else root / "processed/structures" / f"{k}.npz"
        stc = StructureV2.load(path)
        ref, info = mapmol(root, k, by[k]["smiles_pH74"], stc, guard)
        idx = info["ligand_indices"]
        if not aff:
            obs["ligand"] = info
            ids = list(range(len(stc.atoms)))
            assert len(stc.residues) == 1037, len(stc.residues)
        else:
            assert obs["ligand"]["ligand_names"] == info["ligand_names"]
            assert obs["ligand"]["ligand_indices"] == idx
            tokens = crops.pop(k)
            ids = [
                j
                for token in tokens
                for j in range(int(token["atom_idx"]), int(token["atom_idx"]) + int(token["atom_num"]))
            ]
            assert sorted(set(ids)) == ids and set(idx) <= set(ids)
            assert len(ids) == int(batch["atom_pad_mask"][0].sum())
            val = batch["token_pad_mask"][0].bool()
            assert np.array_equal(batch["residue_index"][0, val].cpu().numpy(), tokens["res_idx"])
            assert np.array_equal(batch["asym_id"][0, val].cpu().numpy(), tokens["asym_id"])
            act = batch["atom_to_token"][0, batch["atom_pad_mask"][0].bool()].argmax(-1).cpu().numpy()
            assert np.array_equal(act, np.repeat(np.arange(len(tokens)), tokens["atom_num"]))
            cfg.update(source_indices=ids, n_tokens=len(tokens))
            idx = [ids.index(i) for i in idx]
            assert sha_arr(stc.atoms["coords"]) == obs["structure"]["draw_sha256"][0]
            live["coords"] = stc.atoms["coords"][ids].copy()
            cfg["source_xyz_sha256"] = sha_arr(live["coords"])
            head_in.clear()
        cfg["ligand_indices"] = idx
        cfg["n_atoms"] = len(ids)
        z = batch["ref_element"][0, idx].argmax(-1).cpu().tolist()
        assert z == [a.GetAtomicNum() for a in ref.GetAtoms()], (k, z)
        cfg["ref_charge"] = batch["ref_charge"][0, idx].detach().cpu().numpy().reshape(-1).tolist()
        if guard:
            assert cfg["ref_charge"] == [a.GetFormalCharge() for a in ref.GetAtoms()], (
                k,
                cfg["ref_charge"],
            )

        def forward():
            v = original_step(self, batch, batch_idx, dataloader_idx)
            assert not v["exception"]
            xs = v["coords"][:, v["masks"][0].bool()].detach().float().cpu().numpy().copy()
            assert xs.shape == (cfg["draws"], len(ids), 3) and np.isfinite(xs).all(), xs.shape
            return v, xs, [probe(ref, x[idx])[1] for x in xs]

        result, xs, checks = forward()
        if not aff:
            assert len(xs) == 1 and bool(cfg["steering"]["fk_steering"]) == solo
            cfg.update(initial_probe=checks[0], initial_xyz_sha256=sha_arr(xs[0]), retry=False)
            if st == "C" and checks[0]["failed"]:
                cfg["retry"] = True
                np.save(p / "initial.npy", xs[0])
                prev = self.steering_args
                try:
                    self.steering_args = {**prev, "fk_steering": True, "physical_guidance_update": True}
                    cfg["retry_seed"] = seed_for(k, "guided", cyc)
                    cfg["retry_steering"] = self.steering_args.copy()
                    reseed(cfg["retry_seed"])
                    result, xs, checks = forward()
                finally:
                    self.steering_args = prev
            cfg.update(
                selected=0, confidence=result["confidence_score"].item(), iptm=result["iptm"].item()
            )
        else:
            best = int(torch.argsort(result["iptm"], descending=True)[0])
            assert len(head_in) == 2 and all(np.array_equal(x, xs[best]) for x in head_in)
            assert not self.affinity_mw_correction and not self.steering_args["fk_steering"]
            cfg.update(selected=best, iptm=result["iptm"].tolist(), both_heads_match=True)
            if guard:
                assert all(x["locked_xyz_sha256"] == cfg["source_xyz_sha256"] for x in obs["heads"])
            np.save(p / "source_indices.npy", np.array(ids, dtype=np.int32))
        cfg.update(
            draw_sha256=[sha_arr(x) for x in xs],
            probes=checks,
            rng_after=torch_sha(torch.cuda.get_rng_state()),
            forward_s=time.monotonic() - tick,
        )
        np.save(p / (stage + ".npy"), xs)
        put(p / "trace.json", obs)
        print(
            "W12",
            k,
            stage,
            round(cfg["forward_s"], 2),
            cfg.get("retry"),
            [c["failed"] for c in checks],
            flush=True,
        )
        return result

    PredictionDataset.__getitem__ = item
    AffinityCropper.crop = crop
    AffinityModule.forward = head
    Boltz2.predict_step = step
    cmd = [
        "predict",
        str(data),
        "--cache",
        os.environ["BOLTZ_CACHE"],
        "--out_dir",
        str(out),
        "--seed",
        str(12012 + cyc),
        "--num_workers",
        "0",
        "--preprocessing-threads",
        "1",
        "--devices",
        "1",
    ]
    if solo:
        cmd += ["--use_potentials", "--no_kernels"]
    bm.cli.main(args=cmd, standalone_mode=False)
    assert len(seen) == 2 * len(keys)
    for k, obs in reports.items():
        pred = root / "predictions" / k
        p = target / "traces" / k
        reported = read(pred / f"affinity_{k}.json")
        for mode in ["native", "locked"] if guard else ["native"]:
            value, prob = [
                float(np.mean([h[mode][name] for h in obs["heads"]]))
                for name in ["value", "probability"]
            ]
            if mode == "native":
                assert abs(value - reported["affinity_pred_value"]) < 1e-6
                assert abs(prob - reported["affinity_probability_binary"]) < 1e-6
            obs[mode] = dict(value=value, probability=prob)
        obs["reported"] = reported
        obs["model_sha256"] = digest((pred / f"{k}_model_0.cif").read_bytes())
        obs["peak_model_memory_MiB"] = int(torch.cuda.max_memory_allocated() / 1048576)
        put(p / "trace.json", obs)
    print("completed", job, seen, flush=True)


if __name__ == "__main__":
    launch(sys.argv[1], sys.argv[2], sys.argv[4:], int(sys.argv[3]))
