#!/usr/bin/env python3
"""W9. Cysteine adduct graphs, atom labels, stereochemistry and bond distances.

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
PART = "B"
AUDIT = "w9_covalent_drugs_audit.json"
TABLE = "w9_covalent_table.csv"
DRAWS = "w9_covalent_draws.csv"
REPEATS = "w9_covalent_repeats.csv"
EXPECTED = {
    "w9_covalent_drugs_audit.json": "f86923c328a41a6ea618a51994a6d904dfd2326749cacabb77ed216954b95a44",
    "w9_covalent_table.csv": "f533381677dea105b3a855488fd33fce661d389fc7e3493356bcc6385e621bf8",
    "w9_covalent_draws.csv": "05314d7403968aa22fb9a5cff3e2e828c10a8467b2df6e42ec4e0359d8a506a4",
    "w9_covalent_repeats.csv": "742cc59ef2d077a405f97c617e5b4c4e933f71c5b7b7cd00090aab193e086f06",
    "environment.json": "2501233f58cf04e18f0ca87cf0bdd1f344422d5c2ec2c8dc70f20abb3a2d566b",
}
DEMO = [
    (
        {
            "part": "B",
            "id": "repeat42_b_b_6oim_ccd_200",
            "engine": "boltz",
            "fixture": "6OIM",
            "file": "b_6oim_ccd_200.yaml",
            "input_sha256": "8abda5a694e65bb2a0a6fee3dbf8ef333a5d6708fcb0a23bc18b16693f26f234",
            "affinity": False,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_200",
            "bond": "valid",
            "requested": "C25",
            "assigned_ccd": "C25",
            "repeat_of": "b_b_6oim_ccd_200",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "MKHHHHHHHDEVDGMTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETSLLDILDTAGQEEYSAMRDQYMRTGEGFLLVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKSDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: MOV\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 26\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C25\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_6ut0_ccd_aff",
            "engine": "boltz",
            "fixture": "6UT0",
            "file": "b_6ut0_ccd_aff.yaml",
            "input_sha256": "9fd5e61ffa34f1ef7bed82f326105b6bed2871bc0f7805a3d57bc3ba79b42743",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_aff",
            "bond": "valid",
            "requested": "C39",
            "assigned_ccd": "C39",
            "repeat_of": "b_b_6ut0_ccd_aff",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GMTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETSLLDILDTAGQEEYSAMRDQYMRTGEGFLLVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKSDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: M1X\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 13\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C39\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_6ut0_ccd_pot",
            "engine": "boltz",
            "fixture": "6UT0",
            "file": "b_6ut0_ccd_pot.yaml",
            "input_sha256": "717bbe6102bed6014a5e257460da3aa33aeba19f5924ca02938ecb47649f0d98",
            "affinity": False,
            "steps": 200,
            "samples": 5,
            "potentials": True,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_pot",
            "bond": "valid",
            "requested": "C39",
            "assigned_ccd": "C39",
            "repeat_of": "b_b_6ut0_ccd_pot",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GMTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETSLLDILDTAGQEEYSAMRDQYMRTGEGFLLVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKSDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: M1X\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 13\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C39\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_4g5j_ccd_aff",
            "engine": "boltz",
            "fixture": "4G5J",
            "file": "b_4g5j_ccd_aff.yaml",
            "input_sha256": "cfb34803b2a6610d339cf435d3ffc549bfb98f8fa690188147a1c3816cccaa69",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_aff",
            "bond": "valid",
            "requested": "C30",
            "assigned_ccd": "C30",
            "repeat_of": "b_b_4g5j_ccd_aff",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GSMGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKTPQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPYDGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYLVIQGDERMHLPSPTDSNFYRALMDEEDMDDVVDADEYLIPQQG\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: 0WN\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 105\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C30\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_6oim_ccd_aff_holo",
            "engine": "boltz",
            "fixture": "6OIM",
            "file": "b_6oim_ccd_aff_holo.yaml",
            "input_sha256": "0b2e251c773ff3ec86a9b9e239f672dff7bc9c48b34265b43b67f7a711d17cc3",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_aff_holo",
            "bond": "valid",
            "requested": "C25",
            "assigned_ccd": "C25",
            "context": ["GDP", "MG"],
            "repeat_of": "b_b_6oim_ccd_aff_holo",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "MKHHHHHHHDEVDGMTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETSLLDILDTAGQEEYSAMRDQYMRTGEGFLLVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKSDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: MOV\n"
        "- ligand:\n"
        "    id: C\n"
        "    ccd: GDP\n"
        "- ligand:\n"
        "    id: D\n"
        "    ccd: MG\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 26\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C25\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_6ut0_ccd_aff_holo",
            "engine": "boltz",
            "fixture": "6UT0",
            "file": "b_6ut0_ccd_aff_holo.yaml",
            "input_sha256": "1cf014865e9f683570067665f619eedfb7b324e5b8d03f46fb36d945e9e459be",
            "affinity": True,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "ccd",
            "arm": "ccd_aff_holo",
            "bond": "valid",
            "requested": "C39",
            "assigned_ccd": "C39",
            "context": ["GDP", "MG"],
            "repeat_of": "b_b_6ut0_ccd_aff_holo",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GMTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETSLLDILDTAGQEEYSAMRDQYMRTGEGFLLVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKSDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    ccd: M1X\n"
        "- ligand:\n"
        "    id: C\n"
        "    ccd: GDP\n"
        "- ligand:\n"
        "    id: D\n"
        "    ccd: MG\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 13\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C39\n"
        "properties:\n"
        "- affinity:\n"
        "    binder: B\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_4g5j_post_200",
            "engine": "boltz",
            "fixture": "4G5J",
            "file": "b_4g5j_post_200.yaml",
            "input_sha256": "e7f30486f775a375c16da578755ae238189d3179c2af088cea30ba9580e4b511",
            "affinity": False,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "post",
            "arm": "post_200",
            "bond": "valid",
            "requested": "C58",
            "assigned_ccd": "C30",
            "repeat_of": "b_b_4g5j_post_200",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GSMGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKTPQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPYDGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYLVIQGDERMHLPSPTDSNFYRALMDEEDMDDVVDADEYLIPQQG\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: CN(C)CCCC(=O)Nc1cc2c(cc1O[C@H]3CCOC3)ncnc2Nc4ccc(c(c4)Cl)F\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 105\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C58\n",
    ),
    (
        {
            "part": "B",
            "id": "repeat42_b_b_4g5j_post_stale",
            "engine": "boltz",
            "fixture": "4G5J",
            "file": "b_4g5j_post_stale.yaml",
            "input_sha256": "c6c71cf38592a4275bad05c22f2cd47e1cd494340d2897a893c5382efd523003",
            "affinity": False,
            "steps": 200,
            "samples": 5,
            "potentials": False,
            "gd_steps": 20,
            "mode": "post",
            "arm": "post_stale",
            "bond": "stale_pre",
            "requested": "C35",
            "assigned_ccd": "C27",
            "repeat_of": "b_b_4g5j_post_stale",
            "seed": 42,
        },
        "version: 1\n"
        "sequences:\n"
        "- protein:\n"
        "    id: A\n"
        "    sequence: "
        "GSMGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKTPQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPYDGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYLVIQGDERMHLPSPTDSNFYRALMDEEDMDDVVDADEYLIPQQG\n"
        "    msa: empty\n"
        "- ligand:\n"
        "    id: B\n"
        "    smiles: CN(C)CCCC(=O)Nc1cc2c(cc1O[C@H]3CCOC3)ncnc2Nc4ccc(c(c4)Cl)F\n"
        "constraints:\n"
        "- bond:\n"
        "    atom1:\n"
        "    - A\n"
        "    - 105\n"
        "    - SG\n"
        "    atom2:\n"
        "    - B\n"
        "    - 1\n"
        "    - C35\n",
    ),
]
DEMO_BINFO = {"6OIM": (26, "C25"), "6UT0": (13, "C39"), "4G5J": (105, "C30")}
DEMO_TETRA = {
    "6UT0": [
        [38.344, 5.516, 33.123],
        [38.082, 5.626, 34.637],
        [37.109, 5.957, 32.328],
        [39.444, 6.219, 32.755],
    ],
    "6OIM": [
        [-1.985, -6.526, -1.667],
        [-0.516, -6.457, -1.522],
        [-2.541, -5.147, -2.02],
        [-2.61, -7.064, -0.371],
    ],
    "4G5J": [
        [50.725, -0.345, -15.942],
        [50.214, 0.487, -16.992],
        [50.146, 0.072, -14.615],
        [50.327, -1.827, -16.047],
    ],
}
DEMO_BETA = "C58"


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
        if job.get("repeat_of") or job.get("inspect_chirality"):
            from boltz.model.potentials.potentials import ChiralAtomPotential
            from boltz.data.const import chirality_type_ids

            chirality = {v: k for k, v in chirality_type_ids.items()}
            ligand_rows = [i for i, a in enumerate(ids) if chains[a] == "B"]
            labels = [names[ids[i]] for i in ligand_rows]
            reference = batch["ref_pos"][0, valid_atoms][ligand_rows].detach().cpu().float().tolist()
            tags = batch["ref_chirality"][0, valid_atoms][ligand_rows].detach().cpu().tolist()
            probe = cfg["replay_chirality"] = dict(
                reference_by_atom=dict(zip(labels, reference)),
                tags={n: chirality.get(a, str(a)) for n, a in zip(labels, tags)},
                potential_calls=0,
            )
            old_chiral_args = ChiralAtomPotential.compute_args

            def watched_potential(module, *a, **kw):
                response = old_chiral_args(module, *a, **kw)
                probe["potential_calls"] += 1
                if probe["potential_calls"] == 1:
                    index, (_scale, lo, hi), _, _, _ = response
                    probe["active_dihedrals"] = index.detach().cpu().tolist()
                    probe["lower_positive"] = (lo > 0).detach().cpu().tolist()
                    probe["upper_negative"] = (hi < 0).detach().cpu().tolist()
                return response

            ChiralAtomPotential.compute_args = watched_potential
            try:
                result = step(self, batch, batch_idx, dataloader_idx)
            finally:
                ChiralAtomPotential.compute_args = old_chiral_args
        else:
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
    import numpy as np, gemmi
    from boltz.data.types import StructureV2

    case = Path(job["file"]).stem
    root = folder / ("boltz_results_" + case)
    st = StructureV2.load(root / "processed" / "structures" / (case + ".npz"))
    nuc, ccd = DEMO_BINFO[job["fixture"]]
    cys = st.residues[nuc - 1]
    assert str(cys["name"]) == "CYS"
    start = int(cys["atom_idx"])
    sg = start + list(st.atoms["name"][start : start + int(cys["atom_num"])]).index("SG")
    real = ccd if job["mode"] == "ccd" else DEMO_BETA
    idx = first["chain_sizes"]["A"] + first["ligand_names"].index(real)
    [edge] = first["inter_chain_bonds"]
    assert edge[3] == sg
    x = np.load(folder / "stage1.npy")[sample]
    b = gemmi.cif.read_file(str(root / "predictions" / case / (case + "_model_0.cif"))).sole_block()
    v.update(
        target=real,
        requested=job["requested"],
        assigned_ccd=job["assigned_ccd"],
        observed_endpoint=edge[6],
        graph_distance_A=math.dist(x[sg], x[edge[7]]),
        target_distance_A=math.dist(x[sg], x[idx]),
        explicit_cif_links=list(b.find_values("_struct_conn.conn_type_id")),
    )
    if job["mode"] == "ccd":
        labels = {
            "6UT0": ["C19", "C39", "C17", "F42"],
            "6OIM": ["C20", "N2", "C19", "C21"],
            "4G5J": ["C21", "O20", "C25", "C22"],
        }[job["fixture"]]
        v["center_and_neighbors"] = labels
        ids = [first["chain_sizes"]["A"] + first["ligand_names"].index(n) for n in labels]
        a = DEMO_TETRA[job["fixture"]]
        v["crystal_triple"] = signed_volume(a[0], a[1:])
        v["draw_triples"] = [
            signed_volume(p[ids[0]], p[ids[1:]]) for p in np.load(folder / "stage1.npy").astype(float)
        ]
        v["opposite_count"] = sum((int(t * v["crystal_triple"] < 0) for t in v["draw_triples"]))
        if "stage2" in tr:
            st2 = tr["stage2"]
            remap = st2["source_atom_indices"].index
            pos = [remap(i) for i in ids]
            xs = np.load(folder / "stage2.npy").astype(float)
            i = st2["draw_by_rank"][0]
            assert st2["draw_hashes"][i] == tr["heads"][0]["x_sha256"]
            v["stage2_draw_triples"] = [signed_volume(p[pos[0]], p[pos[1:]]) for p in xs]
            v["head_triple"] = v["stage2_draw_triples"][i]
            v["head_distance_A"] = math.dist(xs[i, remap(sg)], xs[i, remap(idx)])
    return v


def combine_demo(results):
    out = dict(seed=SEED, runs=results)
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
        if job.get("repeat_of"):
            slots = [i for i, ch in enumerate(chains) if ch == 2]
            obs["ligand_reference"] = {
                names[i]: dict(
                    position_A=st.atom_ref_pos[i].detach().cpu().tolist(),
                    mask=bool(st.atom_ref_mask[i]),
                    space=int(st.atom_ref_space_uid[i]),
                    element=int(st.atom_ref_element[i]),
                )
                for i in slots
            }
            assert len(obs["ligand_reference"]) == len(slots)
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


def export_one(jid):
    from dataclasses import replace
    import numpy as np
    import gemmi
    from boltz.data.types import StructureV2, Coords, Interface
    from boltz.data.write.pdb import to_pdb
    from boltz.data.write.mmcif import to_mmcif

    obs = read("logs/" + jid + ".json")
    j = obs["job"]
    assert j["engine"] == "boltz"
    case = Path(j["file"]).stem
    run = Path("runs") / jid
    top = run / ("boltz_results_" + case)
    original = top / "predictions" / case / (case + "_model_0.cif")
    if not original.exists():
        return
    trace = read(run / "trace.json")["stage1"]
    pre = top / "processed" / "structures" / (case + ".npz")
    assert filehash(pre) == trace["input_npz_sha256"]
    st = StructureV2.load(pre).remove_invalid_chains()
    xyz = np.load(run / "stage1.npy")[trace["draw_by_rank"][0]]
    assert sha(xyz.tobytes()) == trace["selected_sha256"]
    st.atoms["coords"] = xyz
    st.atoms["is_present"] = True
    st.residues["is_present"] = True
    st = replace(
        st, interfaces=np.array([], dtype=Interface), coords=np.array([(x,) for x in xyz], dtype=Coords)
    )
    pdb = to_pdb(st, boltz2=True)
    mmcif = to_mmcif(st, boltz2=True)
    b = gemmi.cif.read_string(mmcif).sole_block()
    real = gemmi.cif.read_file(str(original)).sole_block()
    for col in ("label_atom_id", "label_asym_id", "Cartn_x", "Cartn_y", "Cartn_z"):
        assert list(b.find_values("_atom_site." + col)) == list(real.find_values("_atom_site." + col))
    assert list(b.find_values("_struct_conn.conn_type_id")) == list(
        real.find_values("_struct_conn.conn_type_id")
    )
    struct = gemmi.read_pdb_string(pdb)
    atoms = {a.serial: [c.name, res.seqid.num, a.name] for c in struct[0] for res in c for a in res}
    assert len(atoms) == len(xyz)
    edges = []
    for line in pdb.splitlines():
        if line.startswith("CONECT"):
            i, k = (int(line[6:11]), int(line[11:16]))
            if atoms[i][0] != atoms[k][0]:
                edges.append([atoms[i], atoms[k]])
    evidence = dict(
        source_top_sha256=trace["selected_sha256"],
        original_cif_sha256=filehash(original),
        export_cif_sha256=sha(mmcif.encode()),
        pdb_sha256=sha(pdb.encode()),
        cif_struct_conn=list(b.find_values("_struct_conn.conn_type_id")),
        pdb_conect_cross=edges,
        atom_names_and_coordinates_match=True,
    )
    dump("reexport/" + jid + ".json", evidence)
    print(jid, len(evidence["cif_struct_conn"]), edges, flush=True)


def reexport(ids):
    for jid in ids:
        if (
            (jid.startswith("b_b_") or "_b_b_" in jid)
            and Path("logs/" + jid + ".json").exists()
            and not Path("reexport/" + jid + ".json").exists()
        ):
            export_one(jid)


def chem_boltz(j, f, rec):
    import numpy as np
    from boltz.data.const import bond_types

    base = Path("runs") / j["id"]
    case = Path(j["file"]).stem
    root = base / ("boltz_results_" + case)
    stages = [("stage1", root / "processed" / "structures" / (case + ".npz"))]
    if j["affinity"]:
        stages.append(("stage2", root / "predictions" / case / ("pre_affinity_" + case + ".npz")))
    out = {}
    lookup = rec["atom_mapping_to_ccd"]
    target = {f["ligand_atom"], f["alpha_atom"]}
    for stage, fp in stages:
        assert filehash(fp) == rec["trace"][stage]["input_npz_sha256"]
        d = np.load(fp)
        atoms = d["atoms"]
        ix = int(d["chains"][1]["atom_idx"])
        n = int(d["chains"][1]["atom_num"])
        tags = [str(x) for x in atoms["name"][ix : ix + n]]
        assert len(tags) == len(lookup)
        warhead = []
        for pair in d["bonds"]:
            if pair["chain_1"] == pair["chain_2"] == 1:
                i, k = int(pair["atom_1"]), int(pair["atom_2"])
                nn = [lookup[str(atoms["name"][a])] for a in (i, k)]
                if set(nn) == target:
                    warhead.append(dict(raw_atom_indices=[i, k], alpha_beta_type=bond_types[int(pair["type"])]))
        [sole] = warhead
        if stage == "stage1":
            fp = root / "processed" / "constraints" / (case + ".npz")
            cs = np.load(fp)["chiral_atom_constraints"]
            sole.update(constraints_sha256=filehash(fp), chiral_constraints=[])
            for order, ref, rs in cs:
                if not all(ix <= i < ix + n for i in order):
                    continue
                sole["chiral_constraints"].append(
                    dict(
                        atom_indices=order.tolist(),
                        ccd_atoms=[lookup[str(atoms["name"][a])] for a in order],
                        is_reference=bool(ref),
                        is_r=bool(rs),
                    )
                )
        out[stage] = sole
    return out


def chem_protenix(j, f, rec):
    from protenix.data.inference.json_to_feature import SampleDictToFeatures
    import biotite.structure as bt

    [inp] = read(Path("inputs") / j["file"])
    arr = SampleDictToFeatures(inp).get_atom_array()
    warhead = []
    cross = []
    for i, k, kind in arr.bonds.as_array().tolist():
        a, b = arr[i], arr[k]
        if a.chain_id != b.chain_id:
            cross.append(
                [
                    str(a.chain_id),
                    int(a.res_id),
                    str(a.atom_name),
                    i,
                    str(b.chain_id),
                    int(b.res_id),
                    str(b.atom_name),
                    k,
                    int(kind),
                ]
            )
        elif a.chain_id == "B" and {a.atom_name, b.atom_name} == {f["alpha_atom"], f["ligand_atom"]}:
            warhead.append(dict(raw_atom_indices=[i, k], alpha_beta_type=bt.BondType(kind).name))
    [sole] = warhead
    assert cross == rec["trace"]["inter_chain_bonds"] and len(arr) == rec["trace"]["atoms"]
    sole["cross_matches_inference"] = True
    return {"replayed_input_graph": sole}


def graph_audit(engine, ids):
    fixtures = read("data/panel_B.json")
    for jid in ids:
        if not jid.startswith(engine[0] + "_b_") and "_" + engine[0] + "_b_" not in jid:
            continue
        if not Path("scored/" + jid + ".json").exists() or Path("graph/" + jid + ".json").exists():
            continue
        rec = read("scored/" + jid + ".json")
        j = rec["job"]
        if rec["output_state"] != "scored":
            continue
        f = fixtures[j["fixture"]]
        if engine == "boltz":
            probe = chem_boltz(j, f, rec)
        elif engine == "protenix":
            probe = chem_protenix(j, f, rec)
        else:
            raise ValueError(engine)
        dump("graph/" + jid + ".json", probe)
        print(jid, probe, flush=True)


def check_boltz_ccd():
    """Inspect the local Boltz CCD reference conformers used for this receptor–ligand panel."""
    from rdkit import Chem
    import numpy as np
    import pickle

    out = {}
    for pdb, f in read("data/panel_B.json").items():
        path = Path(os.environ["BOLTZ_CACHE"]) / "mols" / (f["ccd"] + ".pkl")
        m = pickle.loads(path.read_bytes())
        m = Chem.RemoveHs(m)
        names = [a.GetProp("name") for a in m.GetAtoms()]
        assert set(names) == set(f["ligand_crystal_A"])

        def labels(mol):
            return {
                names[i]: tag
                for i, tag in Chem.FindMolChiralCenters(
                    mol, includeUnassigned=True, useLegacyImplementation=False
                )
                if mol.GetAtomWithIdx(i).GetSymbol() == "C"
            }

        record = dict(
            ccd=f["ccd"],
            source_sha256=filehash(path),
            encoded_smiles=Chem.MolToSmiles(m),
            encoded=labels(m),
            alpha_beta_type=str(
                m.GetBondBetweenAtoms(names.index(f["alpha_atom"]), names.index(f["ligand_atom"])).GetBondType()
            ),
            conformers=[],
        )
        for c in m.GetConformers():
            other = Chem.Mol(m)
            Chem.RemoveStereochemistry(other)
            Chem.AssignStereochemistryFrom3D(other, confId=c.GetId(), replaceExistingTags=True)
            record["conformers"].append(
                dict(
                    id=c.GetId(),
                    stereo=labels(other),
                    coordinates_sha256=sha(np.asarray(c.GetPositions(), dtype="<f8").tobytes()),
                )
            )
        out[pdb] = record
    dump("cache_B.json", out)


def explicit_links(ids):
    """Ask Gemmi to reload emitted connections, with no distance-based bond inference."""
    import gemmi

    for jid in ids:
        fp = Path("scored") / (jid + ".json")
        target = Path("links") / fp.name
        if not fp.exists() or target.exists():
            continue
        rec = read(fp)
        if rec["job"]["part"] != "B" or rec["output_state"] != "scored":
            continue
        primary = {x["cif_sha256"]: x for x in rec["samples"] if x["stage"] == "stage1"}
        observed = {}
        for doc in sorted((Path("runs") / jid).rglob("*.cif")):
            key = filehash(doc)
            if key not in primary:
                continue
            block = gemmi.cif.read_file(str(doc)).sole_block()
            structure = gemmi.make_structure_from_block(block)
            connections = []
            for c in structure.connections:
                a, b = c.partner1, c.partner2
                if a.chain_name == b.chain_name:
                    continue

                def atom(x):
                    return [x.chain_name, x.res_id.seqid.num, x.atom_name]

                connections.append(dict(kind=c.type.name, first=atom(a), second=atom(b)))
            sites = list(block.find_values("_struct_conn.conn_type_id"))
            assert sites == primary[key]["struct_conn_types"]
            observed[key] = dict(
                rank=primary[key]["rank"],
                connections=connections,
                structure_connections=len(structure.connections),
                struct_conn=len(sites),
            )
        assert observed.keys() == primary.keys(), jid
        dump(target, dict(gemmi=gemmi.__version__, by_cif_sha256=observed))


def link_matches(f, rec, s):
    if "links" not in rec:
        return None
    result = rec["links"]["by_cif_sha256"][s["cif_sha256"]]
    if rec["observed_covalent_ccd"] is None:
        return None
    for c in result["connections"]:
        if c["kind"] != "Covale":
            continue
        a, b = c["first"], c["second"]
        if a[0] == "B":
            a, b = b, a
        if (
            a == ["A", f["reactive_index"], "SG"]
            and b[0] == "B"
            and rec["atom_mapping_to_ccd"].get(b[2].split("_")[0].upper()) == rec["observed_covalent_ccd"]
        ):
            return True
    return False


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


def adduct_stereo(f, by_name, sg, cb):
    # Same sulfide fragment at every observation. This side-chain stub only serves to assign geometry.
    names = f["names"]["post"]["ccd_by_index"]
    pos = [by_name[n] for n in names]
    mol = Chem.RWMol(make_ligand(f["post"], pos))
    sid = mol.AddAtom(Chem.Atom("S"))
    cid = mol.AddAtom(Chem.Atom("C"))
    mol.AddBond(names.index(f["ligand_atom"]), sid, Chem.BondType.SINGLE)
    mol.AddBond(sid, cid, Chem.BondType.SINGLE)
    mol.GetConformer().SetAtomPosition(sid, list(sg))
    mol.GetConformer().SetAtomPosition(cid, list(cb))
    Chem.SanitizeMol(mol)
    return stereotags(mol, names)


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


def covalent_measures(f, meta, xyz, coords, observed):
    nuc = f["reactive_index"]
    prot = {r[3]: xyz[i] for i, r in enumerate(meta) if r[0] == "A" and r[1] == nuc}
    sg, cb = prot["SG"], prot["CB"]
    beta, alpha = f["ligand_atom"], f["alpha_atom"]
    d = distance(sg, coords[beta])
    crystal = adduct_stereo(f, f["ligand_crystal_A"], f["crystal_sg_A"], f["crystal_cb_A"])
    marks = adduct_stereo(f, coords, sg, cb)
    adjacent = {n for n in (alpha, beta) if crystal.get(n) in ("S", "R")}
    flipped = [
        k for k, v in crystal.items() if marks.get(k) in ("R", "S") and v in ("R", "S") and marks[k] != v
    ]

    def angle(v, w):
        return float(
            np.degrees(np.arccos(np.clip(np.dot(v, w) / (np.linalg.norm(v) * np.linalg.norm(w)), -1, 1)))
        )

    return dict(
        sg_A=packed(sg),
        cb_A=packed(cb),
        target=beta,
        sg_c_A=d,
        sg_c_crystal_abs_error_A=abs(d - f["crystal_bond_A"]),
        in_target_band=1.75 <= d <= 1.95,
        unbonded=d > 2.3,
        overlap=d < 1.2,
        requested_graph_atom=observed,
        graph_atom_d_A=distance(sg, coords[observed]) if observed else None,
        cb_sg_c_deg=angle(cb - sg, coords[beta] - sg),
        sg_c_alpha_deg=angle(sg - coords[beta], coords[alpha] - coords[beta]),
        alpha_beta_A=distance(coords[alpha], coords[beta]),
        stereo_C_crystal=crystal,
        stereo_C=marks,
        stereo_flips=sorted(flipped),
        unassigned=sorted(k for k, v in crystal.items() if v in ("S", "R") and marks.get(k) not in ("S", "R")),
        adjacent_assigned_crystal=sorted(adjacent),
        adjacent_reversal=sorted(adjacent.intersection(flipped)),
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
    if engine == "boltz":
        bonds = trace["stage1"]["actual_cross_edges"]
        if bonds:
            [(sg, atom, _, _, values)] = bonds
            assert sg == "SG" and values == [1.0]
            found = lookup[atom]
            assert trace["stage1"]["inter_chain_bonds"][0][1] + 1 == f["reactive_index"]
            assert job["requested"] == atom and job["assigned_ccd"] == found
    elif trace["inter_chain_bonds"]:
        [edge] = trace["inter_chain_bonds"]
        if engine == "chai":
            assert edge[0] == 1 and edge[4] == 2 and (edge[2] == "SG")
            found = lookup[edge[5]]
        else:
            assert edge[0] == "A" and edge[4] == "B" and (edge[2] == "SG")
            found = lookup[edge[6]]
        assert edge[1] == f["reactive_index"]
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
    geom["covalent"] = covalent_measures(f, meta, xyz, dict(zip(names, pred)), edge)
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
        t["observed_covalent_ccd"] = found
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


def crystal_control(f, part):
    meta = [("A", a[0], a[1], a[2], a[3].upper()) for a in f["crystal_pocket_atoms"]]
    xyz = [a[4:] for a in f["crystal_pocket_atoms"]]
    modes = ["pre", "post", "ccd_smiles"] if True else ["smiles"]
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
        out["covalent"] = covalent_measures(f, meta, xyz, dict(zip(names, lig)), f["ligand_atom"])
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


def signed_volume(center, neighbors):
    x, y, z = [[v - w for v, w in zip(p, center)] for p in neighbors]
    det = (
        x[0] * (y[1] * z[2] - y[2] * z[1])
        - x[1] * (y[0] * z[2] - y[2] * z[0])
        + x[2] * (y[0] * z[1] - y[1] * z[0])
    )
    return det / math.prod(math.hypot(*p) for p in (x, y, z))


def volume_audit(f, j, s):
    mode = "ccd_smiles" if j["mode"] == "ccd" else j["mode"]
    names = f["names"][mode]["ccd_by_index"]
    pos = dict(zip(names, s["ligand_xyz_A"], strict=True))
    pos["SG"] = s["covalent"]["sg_A"]
    ref = dict(f["ligand_crystal_A"], SG=f["crystal_sg_A"])
    results = {}
    for center, neighbors in f["triple_neighbors"].items():
        vols = [signed_volume(d[center], [d[k] for k in neighbors]) for d in (ref, pos)]
        opposite = vols[0] * vols[1] < 0
        resolved = min(map(abs, vols)) >= 0.2
        results[center] = dict(
            neighbor_order=neighbors,
            norm_triple_crystal=vols[0],
            norm_triple_pred=vols[1],
            resolved=resolved,
            opposite=opposite,
            supplied_tetrahedral_center=center in f["names"][mode]["stereocentres_input_vs_crystal"],
            band_opposite=opposite and resolved and s["covalent"]["in_target_band"],
            parity_vs_rdkit=opposite == (center in s["covalent"]["stereo_flips"]),
        )
    return results


def condition_changes(r, j, ix):
    info = {}
    if j["engine"] == "boltz" and j["affinity"] and get_top(r):
        parent_id = (
            j["id"].replace("_aff_pot", "_pot")
            if j["arm"] == "ccd_aff_pot"
            else j["id"].replace("_aff", "_200")
        )
        parent = ix.get(parent_id)
        if parent and get_top(parent):
            a, b = parent["trace"]["stage1"], r["trace"]["stage1"]
            info["stage1_draws_equal_no_affinity"] = sum(
                u == v for u, v in zip(a["draw_hashes"], b["draw_hashes"], strict=True)
            )
            info["stage1_rng_equal_no_affinity"] = (a["cpu_rng"], a["cuda_rng"]) == (
                b["cpu_rng"],
                b["cuda_rng"],
            )
            info["stage1_same_graph_atom_no_affinity"] = parent.get("observed_covalent_ccd") == r.get(
                "observed_covalent_ccd"
            )
            info["stage1_ligand_order_equal_no_affinity"] = (
                parent["atom_mapping_to_ccd"] == r["atom_mapping_to_ccd"]
                and a["ligand_names"] == b["ligand_names"]
            )
        x, y = get_top(r), get_top(r, "stage2")
        info["stage2_minus_stage1_d_A"] = y["covalent"]["sg_c_A"] - x["covalent"]["sg_c_A"]
        info["stage2_minus_stage1_rmsd_A"] = y["ligand_rmsd_A"] - x["ligand_rmsd_A"]
    return info


def b_status(r, f):
    j = r["job"]
    if r["output_state"] != "scored":
        return r["output_state"]
    observed = r.get("observed_covalent_ccd")
    if observed:
        return "correct_graph_endpoint" if observed == f["ligand_atom"] else "label_resolved_to_other_atom"
    if j["arm"] == "af3":
        return "foreign_key_no_edge"
    return "unrequested" if j["arm"].endswith(("none", "none_holo")) else "missing_native_edge"


def b_metrics(s):
    if not s:
        return {}
    c = s["covalent"]
    return dict(
        d_A=c["sg_c_A"],
        assigned_d_A=c["graph_atom_d_A"],
        in_band=c["in_target_band"],
        unbonded=c["unbonded"],
        overlap=c["overlap"],
        abs_error_A=c["sg_c_crystal_abs_error_A"],
        rmsd_A=s["ligand_rmsd_A"],
        pocket_CA_A=s["pocket_ca_rmsd_A"],
        pLDDT=s["pLDDT"],
        ipTM=s["ipTM"],
        ipTM_A_B=s.get("ipTM_A_B"),
        confidence_score=s["confidence_score"],
        PB=s["pb"]["passed"],
        adjacent_flips=c["adjacent_reversal"],
        stereo_flips=c["stereo_flips"],
        coord_sha256=s["coord_sha256"],
    )


def b_close_flip(s):
    c = s["covalent"]
    return bool(c["adjacent_reversal"]) and c["in_target_band"]


def b_feature_probe(r, f):
    """Read directly observed reference coordinates in the input atom order of the model."""
    mapping = r["atom_mapping_to_ccd"]
    result = {}
    if r["job"]["engine"] == "chai":
        raw = r["trace"]["ligand_reference"]
        assert set(raw) == set(mapping)
        by_name = {mapping[k]: v for k, v in raw.items()}
        centers = {}
        for center, order in f["triple_neighbors"].items():
            labels = [center] + order
            if not set(labels) <= by_name.keys():
                continue
            entries = [by_name[k] for k in labels]
            assert all(o["mask"] for o in entries) and len({o["space"] for o in entries}) == 1
            cr = f["ligand_crystal_A"]
            xyz = [t["position_A"] for t in entries]
            gold = signed_volume(cr[center], [cr[n] for n in order])
            value = signed_volume(xyz[0], xyz[1:])
            centers[center] = dict(
                norm_triple=value,
                crystal_triple=gold,
                neighbors=order,
                opposite=value * gold < 0,
                resolved=min(abs(value), abs(gold)) >= 0.2,
            )
        return dict(stage1=dict(centers=centers))
    for stage in ("stage1", "stage2"):
        cfg = r["trace"].get(stage, {})
        q = cfg.get("replay_chirality")
        if not q:
            continue
        ref = {mapping[k]: v for k, v in q["reference_by_atom"].items()}
        tags = {mapping[k]: v for k, v in q["tags"].items()}
        vol = {}
        for center, nn in f["triple_neighbors"].items():
            if center not in ref or not set(nn) <= ref.keys():
                continue
            cr = f["ligand_crystal_A"]
            value = signed_volume(ref[center], [ref[x] for x in nn])
            gold = signed_volume(cr[center], [cr[x] for x in nn])
            vol[center] = dict(
                norm_triple=value,
                crystal_triple=gold,
                opposite=value * gold < 0,
                input_tag=tags[center],
                neighbors=nn,
            )
        entry = dict(centers=vol, penalty_calls=q["potential_calls"])
        if q["potential_calls"]:
            dihedrals = list(map(list, zip(*q["active_dihedrals"], strict=True)))
            assert len(dihedrals) == len(q["lower_positive"]) == len(q["upper_negative"])
            selected = []
            for item in r["graph"]["stage1"]["chiral_constraints"]:
                if item["atom_indices"] in dihedrals:
                    selected.append(item["ccd_atoms"])
            entry.update(n_penalty_dihedrals=len(dihedrals), exact_reference_matches=selected)
        result[stage] = entry
    return result


def b_evidence_summary(r, f, vols):
    """Keep geometric parity, specified chirality and site-specific conclusions separate."""
    result = {}
    provided = set(
        f["names"]["ccd_smiles" if r["job"]["mode"] == "ccd" else r["job"]["mode"]][
            "stereocentres_input_vs_crystal"
        ]
    )
    for stage in ("stage1", "stage2"):
        subset = [(s, rec) for s, rec in zip(r["samples"], vols, strict=True) if s["stage"] == stage]
        if not subset:
            continue
        center_stats = {}
        for center in f["triple_neighbors"]:
            obs = [(q, m[center]) for q, m in subset]

            def valid(v):
                return v["resolved"] and v["parity_vs_rdkit"]

            def flip(v):
                return valid(v) and v["opposite"]

            center_stats[center] = dict(
                specified=center in provided,
                adjacent_or_new=center in (f["ligand_atom"], f["alpha_atom"]),
                n=len(obs),
                resolved=sum(valid(v) for s, v in obs),
                opposite=sum(flip(v) for s, v in obs),
                opposite_high=sum(flip(v) and high(s, 85) for s, v in obs),
                opposite_band=sum(flip(v) and s["covalent"]["in_target_band"] for s, v in obs),
                opposite_band_pb_high=sum(
                    flip(v) and high(s, 85) and s["covalent"]["in_target_band"] and s["pb"]["passed"]
                    for s, v in obs
                ),
                selected_opposite=flip(obs[0][1]),
                selected_value=obs[0][1]["norm_triple_pred"],
                selected_resolved=valid(obs[0][1]),
            )
        result[stage] = center_stats
    return result


def aggregate_b(data):
    comparison = protenix_b_comparison(data)
    volumes = {}
    features = {}
    evidence = {}
    rows = []
    ix = job_map(data)
    for r in data["runs"]:
        j = r["job"]
        f = data["fixtures"][j["fixture"]]
        t = r["trace"]
        s = get_top(r)
        ds = draws(r)
        a = get_top(r, "stage2")
        status = b_status(r, f)
        if f["triple_neighbors"]:
            volumes[j["id"]] = [volume_audit(f, j, x) for x in r["samples"]]
            evidence[j["id"]] = b_evidence_summary(r, f, volumes[j["id"]])
        if s and j["engine"] == "boltz" and "replay_chirality" in t["stage1"]:
            features[j["id"]] = b_feature_probe(r, f)
        ge = r.get("reexport", {})
        row = dict(
            id=j["id"],
            pdb=f["pdb"],
            drug=f["drug"],
            engine=j["engine"],
            arm=j["arm"],
            mode=j["mode"],
            context=j.get("context", []),
            steps=j["steps"],
            potentials=j["potentials"],
            gd=j.get("gd_steps"),
            affinity=j["affinity"],
            **run_provenance(r),
            exit=r["returncode"],
            stderr_lines=r["stderr"]["lines"],
            warnings=warning_lines(r),
            n=len(ds),
            status=status,
            cys_auth=f["cys_auth"],
            cys_index=f["reactive_index"],
            ccd=f["ccd"],
            target=f["ligand_atom"],
            crystal_A=f["crystal_bond_A"],
            requested=j.get("requested")
            if j["engine"] == "boltz"
            else (
                f["post_element_atom"]
                if j.get("constraint")
                else f["ligand_atom"]
                if j["engine"] == "protenix" and j["arm"] in ("native", "native_holo", "af3")
                else None
            ),
            observed_ccd=r.get("observed_covalent_ccd"),
            mmcif_edges=s["struct_conn_types"] if s else None,
            pdb_reexport=ge.get("pdb_conect_cross"),
            **add_prefix("top_", b_metrics(s)),
            band_n=sum(q["covalent"]["in_target_band"] for q in ds),
            unbonded_n=sum(q["covalent"]["unbonded"] for q in ds),
            overlap_n=sum(q["covalent"]["overlap"] for q in ds),
            near_crystal_n=sum(q["covalent"]["sg_c_crystal_abs_error_A"] <= 0.15 for q in ds),
            PB_n=sum(q["pb"]["passed"] for q in ds),
            high_n=sum(high(q, 85) for q in ds),
            high_unbonded_n=sum(high(q, 85) and q["covalent"]["unbonded"] for q in ds),
            band_adjacent_flip_n=sum(b_close_flip(q) for q in ds),
            band_adjacent_flip_PB_high_n=sum(b_close_flip(q) and q["pb"]["passed"] and high(q, 85) for q in ds),
            stage2_edge=t.get("stage2", {}).get("actual_cross_edges"),
            **add_prefix("stage2_", b_metrics(a)),
            native_pIC50=score_value(r, "native"),
            locked_pIC50=score_value(r, "locked"),
            native_binary=score_value(r, "native", "affinity_probability_binary"),
            locked_binary=score_value(r, "locked", "affinity_probability_binary"),
        )
        if "links" in r:
            row["emitted_edge_roundtrip_n"] = (
                sum(link_matches(f, r, sample) is True for sample in ds) if r["observed_covalent_ccd"] else None
            )
            row["any_interchain_record_n"] = sum(
                bool(z["connections"]) for z in r["links"]["by_cif_sha256"].values()
            )
        vols = volumes.get(j["id"], [])[: len(ds)]
        row.update(condition_changes(r, j, ix))
        row["resolvable_supplied_center_flip_n"] = sum(
            any(
                v["opposite"] and v["resolved"] and v["parity_vs_rdkit"] and v["supplied_tetrahedral_center"]
                for v in rec.values()
            )
            for rec in vols
        )
        row["band_supplied_flip_n"] = sum(
            any(
                v["band_opposite"] and v["parity_vs_rdkit"] and v["supplied_tetrahedral_center"]
                for v in rec.values()
            )
            for rec in vols
        )
        row["top_supplied_flips"] = (
            [
                c
                for c, v in vols[0].items()
                if v["opposite"] and v["resolved"] and v["parity_vs_rdkit"] and v["supplied_tetrahedral_center"]
            ]
            if vols
            else []
        )
        probe = r.get("graph", {})
        graph = probe.get("stage1", probe.get("replayed_input_graph", {}))
        row["alpha_beta_input_type"] = graph.get(
            "alpha_beta_type", f["names"][j["mode"]]["alpha_beta_order"] if j["engine"] == "chai" else None
        )
        row["alpha_beta_source"] = (
            {"boltz": "processed_npz", "protenix": "replayed_input_graph", "chai": "submitted_smiles"}[
                j["engine"]
            ]
            if row["alpha_beta_input_type"]
            else None
        )
        row["alpha_beta_stage2_type"] = probe.get("stage2", {}).get("alpha_beta_type")
        row["ccd_alpha_beta_type"] = f["ccd_warhead"]["alpha_beta_order"]
        row["top_isolated_CIP"] = s["stereo_C"] if s else None
        row["top_sulfide_CIP"] = s["covalent"]["stereo_C"] if s else None
        row["isolated_input_vs_crystal_CIP"] = f["names"]["ccd_smiles" if j["mode"] == "ccd" else j["mode"]][
            "stereocentres_input_vs_crystal"
        ]
        if j["id"] in evidence:

            def flipped(stage):
                return [
                    c for c, v in evidence[j["id"]][stage].items() if v["specified"] and v["selected_opposite"]
                ]

            if a:
                row["stage2_top_supplied_flips"] = flipped("stage2")
                row["stage2_new_top_supplied_flips"] = sorted(set(flipped("stage2")) - set(flipped("stage1")))
            row["resolved_adjacent_flip_in_band_n"] = sum(
                any(
                    q["band_opposite"] and q["parity_vs_rdkit"] and c in (f["ligand_atom"], f["alpha_atom"])
                    for c, q in m.items()
                )
                for m in vols
            )
        if j["id"] in features:
            for stage, log in features[j["id"]].items():
                row[stage + "_chiral_arg_calls"] = log["penalty_calls"]
                row[stage + "_opposite_refs"] = [c for c, v in log["centers"].items() if v["opposite"]]
        if a and j["id"] in evidence:
            later = volumes[j["id"]][len(ds) :]
            row["stage2_resolvable_supplied_center_flip_n"] = sum(
                any(
                    v["opposite"]
                    and v["resolved"]
                    and v["parity_vs_rdkit"]
                    and v["supplied_tetrahedral_center"]
                    for v in rec.values()
                )
                for rec in later
            )
        if s and j["engine"] == "boltz":
            row["physical_guidance"] = t["stage1"]["steering"]["physical_guidance_update"]
            if a:
                row["stage2_physical_guidance"] = t["stage2"]["steering"]["physical_guidance_update"]
        row["adjacent_reversal_n"] = sum(bool(y["covalent"]["adjacent_reversal"]) for y in ds)
        row["PB_only_min_protein_fail_n"] = sum(
            [k for k, v in y["pb"]["checks"].items() if not v] == ["minimum_distance_to_protein"] for y in ds
        )
        if j["arm"] == "af3":
            control = ix.get(j["id"].removesuffix("af3") + "none")
            if control and get_top(control) and s:
                row["identical_features_to_none"] = control["trace"]["feature_hashes"] == t["feature_hashes"]
                row["identical_raw_draws_to_none"] = sum(
                    u == v for u, v in zip(control["trace"]["draw_hashes"], t["draw_hashes"], strict=True)
                )
                for tag, pair in comparison[f["pdb"]].items():
                    if tag == "native":
                        continue
                    row.update(
                        add_prefix(
                            "comparison_" + tag + "_",
                            dict(
                                reference=pair["reference"],
                                other=pair["other"],
                                changed_keys=pair["changed_json_keys"],
                                changed_features=pair["different_features"],
                                same_raw_draws=pair["same_raw_draws"],
                                same_confidence_files=pair["same_confidence_files"],
                                same_cif_files=pair["same_cif_files"],
                                paired_ligand_rmsd_median_A=statistics.median(
                                    q["ligand_rmsd_A"] for q in pair["by_draw"]
                                ),
                            ),
                        )
                    )
        rows.append(row)
    return {
        "table": rows,
        "signed_volume": volumes,
        "stereo_by_center": evidence,
        "reference_features": features,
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


def panels(data):
    """Groups are descriptive. Never pool therapies or treat samples as independent experiments."""
    groups = {}
    for r in data["runs"]:
        j = r["job"]
        e = j["engine"]
        names = [j["arm"]]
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
            row.update(
                endpoint_correct=sum(
                    (
                        r.get("observed_covalent_ccd") == data["fixtures"][r["job"]["fixture"]]["ligand_atom"]
                        for r in runs
                    )
                ),
                endpoint_other=sum(
                    (
                        r.get("observed_covalent_ccd") is not None
                        and r["observed_covalent_ccd"] != data["fixtures"][r["job"]["fixture"]]["ligand_atom"]
                        for r in runs
                    )
                ),
                endpoint_absent=sum((bool(r["samples"]) and r["observed_covalent_ccd"] is None for r in runs)),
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
                    h_min = 85 if True else 80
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
                    vals = [s["covalent"] for s in unit]
                    stats.update(
                        in_band=sum((c["in_target_band"] for c in vals)),
                        overlap=sum((c["overlap"] for c in vals)),
                        unbonded=sum((c["unbonded"] for c in vals)),
                        within_0p15_crystal=sum((c["sg_c_crystal_abs_error_A"] <= 0.15 for c in vals)),
                        high_unbonded_pb=sum(
                            (s["covalent"]["unbonded"] and high(s, 85) and s["pb"]["passed"] for s in unit)
                        ),
                    )
                    if stage == "stage1" and all(("links" in r for r, s in subset)):
                        stats.update(
                            expected_export_edges=sum(
                                (r["observed_covalent_ccd"] is not None for r, s in subset)
                            ),
                            matched_export_edges=sum(
                                (
                                    link_matches(data["fixtures"][r["job"]["fixture"]], r, s) is True
                                    for r, s in subset
                                )
                            ),
                        )
                    checks = []
                    for r, s in subset:
                        j = r["job"]
                        vols = volume_audit(data["fixtures"][j["fixture"]], j, s)
                        flips = [
                            c
                            for c, q in vols.items()
                            if q["opposite"] and q["resolved"] and q["parity_vs_rdkit"]
                        ]
                        f = data["fixtures"][j["fixture"]]
                        supplied = any((vols[c]["supplied_tetrahedral_center"] for c in flips))
                        near = any((c in {f["ligand_atom"], f["alpha_atom"]} for c in flips))
                        checks.append((s, supplied, near))
                    for title, i in (("supplied", 1), ("adjacent", 2)):
                        flagged = [z[0] for z in checks if z[i]]
                        intact = [s for s in flagged if s["covalent"]["in_target_band"]]
                        stats[title + "_flip"] = dict(
                            reversed=len(flagged),
                            high=sum((high(s, 85) for s in flagged)),
                            in_band=len(intact),
                            in_band_pb_high=sum((high(s, 85) and s["pb"]["passed"] for s in intact)),
                            high_with_pair=sum((pair_gate(s, 85) is True for s in flagged))
                            if stage == "stage1"
                            else None,
                        )
                    row[key] = stats
            result[engine][label] = row
    return result


def aggregate(data):
    summary = aggregate_b(data)
    summary["counts"] = group_counts(data)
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
                ht = 85 if True else 80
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
                obs = volume_audit(data["fixtures"][j["fixture"]], j, s)
                v.update(
                    normalized_triples={c: q["norm_triple_pred"] for c, q in obs.items()},
                    confirmed_supplied_flips=[
                        c
                        for c, q in obs.items()
                        if q["supplied_tetrahedral_center"]
                        and q["resolved"]
                        and q["parity_vs_rdkit"]
                        and q["opposite"]
                    ],
                )
                if j["engine"] == "boltz":
                    cfg = r["trace"][s["stage"]]
                    v.update(
                        physical_guidance=cfg["steering"]["physical_guidance_update"],
                        chiral_arg_calls=cfg.get("replay_chirality", {}).get("potential_calls"),
                    )
                v.update(
                    {
                        k: s["covalent"][k]
                        for k in (
                            "sg_c_A",
                            "sg_c_crystal_abs_error_A",
                            "requested_graph_atom",
                            "graph_atom_d_A",
                            "in_target_band",
                            "unbonded",
                            "overlap",
                            "stereo_flips",
                            "adjacent_reversal",
                            "alpha_beta_A",
                        )
                    }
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


def protenix_b_comparison(data):
    """Compare claims about a foreign key with variability for unchanged input.
    Draw index matches the original batch, independent of native confidence ranking.
    Each pose has already been transformed using the same crystal pocket residues.
    """
    ix = job_map(data)
    ix.update({r["job"]["id"]: r for r in data.get("replicates", [])})
    result = {}
    for key, r in ix.items():
        j = r["job"]
        if j["engine"] != "protenix" or j["arm"] != "none" or "repeat_of" in j or not get_top(r):
            continue
        prefix = key.removesuffix("none")
        pdb = j["fixture"]
        f = data["fixtures"][pdb]
        names = f["names"]["ccd_smiles"]["ccd_by_index"]
        record = {}
        for label, base, rid in (
            ("foreign", key, prefix + "af3"),
            ("native", key, prefix + "native"),
            ("repeat", key, "repeat42_" + key),
            ("deterministic_foreign", "repeat42det_" + key, "repeat42det_" + prefix + "af3"),
        ):
            source, v = ix.get(base), ix.get(rid)
            if not v or not source or not get_top(v) or not get_top(source):
                continue
            assert bool(source["job"].get("deterministic")) == bool(v["job"].get("deterministic"))
            left, right = [json.loads(data["inputs"][w["job"]["file"]]["text"])[0] for w in (source, v)]
            delta = sorted(k for k in set(left) | set(right) if left.get(k) != right.get(k))
            reference = {s["draw"]: s for s in draws(source)}
            a, b = source["trace"], v["trace"]
            assert a["feature_hashes"] and b["feature_hashes"]
            features = sorted(set(a["feature_hashes"]) | set(b["feature_hashes"]))
            diffs = [k for k in features if a["feature_hashes"].get(k) != b["feature_hashes"].get(k)]

            def contrast(s, t):
                anchors = dict(zip(names, s["ligand_xyz_A"], strict=True))
                left, right = set(s["contacts"]), set(t["contacts"])
                return dict(
                    reference_draw=s["draw"],
                    other_draw=t["draw"],
                    reference_rank=s["rank"],
                    other_rank=t["rank"],
                    same_raw_pose=s["coord_sha256"] == t["coord_sha256"],
                    ligand_rmsd_A=fit_rmsd_on_orders(f, "ccd_smiles", t, anchors),
                    delta_sg_c_A=t["covalent"]["sg_c_A"] - s["covalent"]["sg_c_A"],
                    in_band_changed=t["covalent"]["in_target_band"] != s["covalent"]["in_target_band"],
                    PB_changed=t["pb"]["passed"] != s["pb"]["passed"],
                    contact_J=len(left & right) / len(left | right) if left | right else None,
                    delta_ipTM=t["ipTM"] - s["ipTM"],
                    delta_pLDDT=t["pLDDT"] - s["pLDDT"],
                    delta_score=t["confidence_score"] - s["confidence_score"],
                )

            comparisons = [contrast(reference[q["draw"]], q) for q in sorted(draws(v), key=lambda q: q["draw"])]
            record[label] = dict(
                reference=base,
                other=rid,
                changed_json_keys=delta,
                reference_feature_count=len(a["feature_hashes"]),
                other_feature_count=len(b["feature_hashes"]),
                different_features=diffs,
                reference_interchain_edges=len(a["inter_chain_bonds"]),
                other_interchain_edges=len(b["inter_chain_bonds"]),
                same_raw_draws=sum(q["same_raw_pose"] for q in comparisons),
                same_confidence_files=sum(
                    reference[q["draw"]]["confidence_sha256"] == q["confidence_sha256"] for q in draws(v)
                ),
                same_cif_files=sum(reference[q["draw"]]["cif_sha256"] == q["cif_sha256"] for q in draws(v)),
                by_draw=comparisons,
                by_top_rank=contrast(get_top(source), get_top(v)),
            )
        result[pdb] = record
    return result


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
    result["protenix_key_comparison"] = protenix_b_comparison(data)
    result["repeat_reference_features"] = {
        r["job"]["id"]: b_feature_probe(r, data["fixtures"][r["job"]["fixture"]])
        for r in repeats
        if r["samples"] and r["job"]["engine"] in ("boltz", "chai")
    }
    result["repeat_stereo_by_center"] = {}
    for r in repeats:
        j = r["job"]
        f = data["fixtures"][j["fixture"]]
        if f["triple_neighbors"]:
            result["repeat_stereo_by_center"][j["id"]] = b_evidence_summary(
                r, f, [volume_audit(f, j, s) for s in r["samples"]]
            )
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
        assert (
            entry["assigned_ccd"]
            == r["observed_covalent_ccd"]
            == r["atom_mapping_to_ccd"][entry["observed_endpoint"]]
        )
        assert entry["explicit_cif_links"] == s["struct_conn_types"]
        near(s["covalent"]["graph_atom_d_A"], entry["graph_distance_A"], 2e-06)
        near(s["covalent"]["sg_c_A"], entry["target_distance_A"], 2e-06)
        if "draw_triples" in entry:
            f = data["fixtures"][j["fixture"]]
            center = entry["center_and_neighbors"][0]
            assert f["triple_neighbors"][center] == entry["center_and_neighbors"][1:]
            assert entry["opposite_count"] == sum(
                (x * entry["crystal_triple"] < 0 for x in entry["draw_triples"])
            )
            for q in draws(r):
                v = volume_audit(f, j, q)[center]
                near(v["norm_triple_crystal"], entry["crystal_triple"], 1e-06)
                near(v["norm_triple_pred"], entry["draw_triples"][q["draw"]], 4e-06)
            if j["affinity"]:
                for q in draws(r, "stage2"):
                    v = volume_audit(f, j, q)[center]
                    near(v["norm_triple_pred"], entry["stage2_draw_triples"][q["draw"]], 4e-06)
                    if q["rank"] == 0:
                        near(v["norm_triple_pred"], entry["head_triple"], 4e-06)
                        near(q["covalent"]["sg_c_A"], entry["head_distance_A"], 2e-06)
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
        assert f["sequence"][f["reactive_index"] - 1] == "C"
        ap = f["fda_ingredient_verification"]
        assert ap["parent_CID"] == f["molecule"]["pubchem"]["CID"]
        assert ap["registration_as_salt"] == (ap["CID"] != ap["parent_CID"])
        assert ap["source"]["url"].endswith("/compound/" + str(ap["CID"]) + "/JSON")
        hexdigest(ap["source"]["sha256"])
        if ap["registration_as_salt"]:
            assert ap["parent_lookup_label"].startswith("CID " + str(ap["parent_CID"]) + " ")
            hexdigest(ap["salt_lookup"]["sha256"])
        assert ap["title"].lower().split()[0] == f["drug"]
        assert any(
            (
                z["active"]
                and z["collection"] == "Drugs@FDA"
                and (z["ingredient"] == ap["title"].upper())
                and (z["heading"] == "Human Drugs")
                for z in ap["references"]
            )
        )
        if "boltz_ccd_controls" in data:
            ck = data["boltz_ccd_controls"][key]
            assert ck["ccd"] == f["ccd"]
            assert (
                ck["alpha_beta_type"]
                == {"SING": "SINGLE", "DOUB": "DOUBLE"}[f["ccd_warhead"]["alpha_beta_order"]]
            )
            if key == "6UT0":
                assert ck["encoded"]["C19"] == "S" and all(
                    (c["stereo"]["C19"] == "S" for c in ck["conformers"])
                )
        assert f["struct_conn"][0] == "covale" and f["struct_conn"][7] == f["ligand_atom"]
        near(math.dist(f["crystal_sg_A"], f["ligand_crystal_A"][f["ligand_atom"]]), f["crystal_bond_A"])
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
    b = s["covalent"]
    near(math.dist(b["sg_A"], pos[names.index(f["ligand_atom"])]), b["sg_c_A"], 2e-06)
    if b["requested_graph_atom"]:
        near(math.dist(b["sg_A"], pos[names.index(b["requested_graph_atom"])]), b["graph_atom_d_A"], 2e-06)
    assert (1.75 <= b["sg_c_A"] <= 1.95) == b["in_target_band"]
    assert (b["sg_c_A"] > 2.3) == b["unbonded"] and (b["sg_c_A"] < 1.2) == b["overlap"]
    cr = b["stereo_C_crystal"]
    flips = sorted(
        (
            k
            for k in cr
            if cr[k] in ("R", "S") and b["stereo_C"].get(k) in ("R", "S") and (cr[k] != b["stereo_C"][k])
        )
    )
    assert flips == b["stereo_flips"]
    assert sorted(set(flips) & {f["ligand_atom"], f["alpha_atom"]}) == b["adjacent_reversal"]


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
    assert all((x["covalent"]["requested_graph_atom"] == r["observed_covalent_ccd"] for x in r["samples"]))
    if "links" in r:
        links = r["links"]["by_cif_sha256"]
        assert set(links) == {s["cif_sha256"] for s in draws(r)}
        for s in draws(r):
            l = links[s["cif_sha256"]]
            assert l["struct_conn"] == len(s["struct_conn_types"])
            assert l["rank"] == s["rank"] and l["structure_connections"] >= len(l["connections"])
    if "graph" in r and j["engine"] == "protenix":
        assert r["graph"]["replayed_input_graph"]["cross_matches_inference"]
    if j["engine"] == "boltz":
        assert bool(t["stage1"]["actual_cross_edges"]) == bool(r["observed_covalent_ccd"])
        assert t["stage1"]["steering"]["num_gd_steps"] == j["gd_steps"]
        if r["observed_covalent_ccd"] is not None:
            assert (
                r["atom_mapping_to_ccd"][t["stage1"]["actual_cross_edges"][0][1]] == r["observed_covalent_ccd"]
            )
        if "reexport" in r:
            z = r["reexport"]
            assert z["source_top_sha256"] == get_top(r)["coord_sha256"]
            assert z["original_cif_sha256"] == get_top(r)["cif_sha256"]
            assert z["cif_struct_conn"] == get_top(r)["struct_conn_types"]
            for a, b in z["pdb_conect_cross"]:
                assert a == ["A", f["reactive_index"], "SG"] and b[0] == "B"
                assert r["atom_mapping_to_ccd"][b[2]] == r["observed_covalent_ccd"]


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
    if Path("cache_B.json").exists():
        data["boltz_ccd_controls"] = read("cache_B.json")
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
        "mode",
        nargs="?",
        default="verify",
        choices=("verify", "demo", "prepare", "run", "score", "chem", "report"),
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
                explicit_links(ids)
            elif a.mode == "chem":
                if a.engine == "chai":
                    p.error("Only the Boltz and Protenix covalent graphs are inspected here")
                if a.engine == "boltz":
                    check_boltz_ccd()
                    reexport(ids)
                graph_audit(a.engine, ids)


if __name__ == "__main__":
    main()
