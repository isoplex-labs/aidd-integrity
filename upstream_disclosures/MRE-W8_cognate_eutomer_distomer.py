#!/usr/bin/env python3
"""Embargoed. Public same-assay enantiomer cliffs and paired Boltz-2 observations.

curate        validate cached RCSB/ChEMBL records or download with --download
predict       one case and one policy in a fresh Boltz 2.2.1 process
score         inspect all mmCIF poses with PoseBusters and assemble both tables
verify        recompute endpoints offline using Python's standard library
"""

import argparse
import csv
import hashlib
import json
import math
import os
import random
import statistics as stats
import time
from importlib.metadata import version
from pathlib import Path

# Cognate complex, component, measured activity IDs. No potency is hard-coded.
PAIRS = [
    ("1ZGY", "BRL", 588811, 588813),
    ("2Q59", "240", 1419468, 1419465),
    ("2Q8S", "L92", 2191770, 2191769),
    ("3G9E", "RO7", 2509111, 2509124),
    ("6INK", "AKU", 19233828, 19233834),
    ("6IMO", "AJL", 23194897, 23194899),
    ("2VA7", "C27", 2005834, 2005835),
    ("3LHG", "Z81", 3258321, 3258320),
    ("2IIV", "565", 1792476, 1792478),
    ("7W4Y", "8GO", 24896968, 24896969),
    ("8WDN", "W8E", 25899679, 25899680),
    ("6VGL", "RXT", 22812634, 22812635),
]
POLICIES = ("default", "potentials", "selective")
SAMPLES, SEED, BOND_TOL = 5, 42, 0.25
OUTPUT = "w8_cognate_eutomer_distomer.json"
TABLE = "w8_cognate_chiral_pairs.csv"
API = "https://www.ebi.ac.uk/chembl/api/data/"


def sha(raw):
    return hashlib.sha256(raw if isinstance(raw, bytes) else raw.encode()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def dump(p, x):
    p.write_text(json.dumps(x, sort_keys=True, allow_nan=False, indent=2) + "\n")


def labels(m):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler

    m = Chem.Mol(m)
    for a in [*m.GetAtoms(), *m.GetBonds()]:
        a.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(m)
    return {
        f"{key}{v.GetIdx()}": v.GetProp("_CIPCode")
        for key, vs in (("atom", m.GetAtoms()), ("bond", m.GetBonds()))
        for v in vs
        if v.HasProp("_CIPCode")
    }


def probe(ref, xyz):
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom

    assert xyz.shape == (ref.GetNumAtoms(), 3) and np.isfinite(xyz).all()
    m = Chem.Mol(ref)
    m.RemoveAllConformers()
    Chem.RemoveStereochemistry(m)
    c = Chem.Conformer(len(xyz))
    c.Set3D(True)
    c.SetPositions(np.ascontiguousarray(xyz, dtype=float))
    m.AddConformer(c)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    Chem.AssignStereochemistry(m, force=True, cleanIt=True)
    a, b = labels(ref), labels(m)
    changes = {k: [v, b.get(k)] for k, v in a.items() if b.get(k) != v}
    inv = [k for k, (u, v) in changes.items() if {u, v} in ({"R", "S"}, {"E", "Z"})]
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(ref)
    bad = []
    for bond in ref.GetBonds():
        i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        distance = float(np.linalg.norm(xyz[i] - xyz[j]))
        lo, hi = float(bounds[j, i]), float(bounds[i, j])
        bad.append([max(0.0, lo - distance, distance - hi), i, j, distance, lo, hi])
    worst = max(bad)
    ik = Chem.MolToInchiKey(m)
    wrong_key = ik != Chem.MolToInchiKey(ref)
    return m, dict(
        observed=b,
        changes=changes,
        inverted=bool(inv),
        stereo_error=bool(changes),
        inchi_key_3d=ik,
        key_differs=wrong_key,
        max_bond_excess_A=worst[0],
        worst_bond=worst if worst[0] else None,
        failed=bool(changes or wrong_key or worst[0] > BOND_TOL),
    )


def pdb_reference(pdb, lig, accession, ref, asset):
    import gemmi
    import networkx as nx
    import numpy as np
    from rdkit import Chem

    def block(name, url):
        return gemmi.cif.read_file(str(asset(name, url))).sole_block()

    b = block(pdb + ".cif", f"https://files.rcsb.org/download/{pdb}.cif")
    c = block("ccd/" + lig + ".cif", f"https://files.rcsb.org/ligands/download/{lig}.cif")
    assert b.name.upper() == pdb and c.name == lig
    ki = [
        gemmi.cif.as_string(v)
        for k, v in c.find("_pdbx_chem_comp_descriptor.", ["type", "descriptor"])
        if k == "InChIKey"
    ]
    assert ki == [Chem.MolToInchiKey(ref)]
    entries = b.find("_entity_poly.", ["entity_id", "pdbx_strand_id", "pdbx_seq_one_letter_code_can"])
    [(entity, seq)] = [
        (e, "".join(gemmi.cif.as_string(s).split()))
        for e, ids, s in entries
        if "A" in gemmi.cif.as_string(ids).split(",")
    ]
    assert set(seq) <= set("ACDEFGHIKLMNPQRSTVWY")
    assert [entity, accession] in [
        list(r) for r in b.find("_struct_ref.", ["entity_id", "pdbx_db_accession"])
    ]
    regions = b.find(
        "_struct_ref_seq.",
        [
            "pdbx_strand_id",
            "pdbx_db_accession",
            "seq_align_beg",
            "seq_align_end",
            "db_align_beg",
            "db_align_end",
        ],
    )
    [(i, j, k, l)] = [
        tuple(map(int, row[2:])) for row in map(list, regions) if row[0] == "A" and row[1] == accession
    ]
    fasta = (
        asset(accession + ".fasta", f"https://rest.uniprot.org/uniprotkb/{accession}.fasta")
        .read_text()
        .splitlines()
    )
    assert f"|{accession}|" in fasta[0] and "OX=9606" in fasta[0]
    native = "".join(fasta[1:])[k - 1 : l]
    assert len(native) == j - i + 1
    diffs = [[u + i, v, w] for u, (v, w) in enumerate(zip(native, seq[i - 1 : j], strict=True)) if v != w]
    assert len(diffs) <= 3
    fields = [
        "auth_asym_id",
        "label_comp_id",
        "label_atom_id",
        "type_symbol",
        "label_alt_id",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "label_seq_id",
        "auth_seq_id",
        "label_entity_id",
    ]
    coords, ca = {}, {}
    other = []
    for ch, res, name, el, alt, x, y, z, rid, _auth, ent in b.find("_atom_site.", fields):
        if ch != "A" or alt not in (".", "A") or el in ("H", "D"):
            continue
        v = list(map(float, [x, y, z]))
        if res == lig:
            assert name not in coords
            coords[name] = v
        if ent == entity:
            other.append(v)
            if name == "CA":
                ca[int(rid) - 1] = v
    # A component identifier alone does not check which stereoisomer was placed.
    g, h = nx.Graph(), nx.Graph()
    for n, el in c.find("_chem_comp_atom.", ["atom_id", "type_symbol"]):
        if el not in ("H", "D"):
            g.add_node(n, el=el.title())
    for u, v in c.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2"]):
        if u in g and v in g:
            g.add_edge(u, v)
    for a in ref.GetAtoms():
        h.add_node(a.GetIdx(), el=a.GetSymbol())
    for bond in ref.GetBonds():
        h.add_edge(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    assert set(coords) == set(g), (pdb, set(g) - set(coords))
    mappings = list(nx.isomorphism.GraphMatcher(h, g, node_match=lambda a, b: a == b).isomorphisms_iter())
    assert mappings
    xyz = np.array([coords[mappings[0][i]] for i in range(len(h))])
    _, stereo = probe(ref, xyz)
    assert not stereo["failed"], (pdb, stereo)
    near = np.linalg.norm(np.asarray(other)[:, None] - xyz, axis=-1).min(1)
    assert sum(near < 5) >= 5
    primary = gemmi.cif.as_string(b.find_values("_citation.pdbx_database_id_DOI")[0])
    print(pdb, lig, len(seq), diffs, stereo["changes"], len(mappings), flush=True)
    return dict(
        pdb=pdb,
        component=lig,
        auth_chain="A",
        entity=entity,
        sequence=seq,
        sequence_sha256=sha(seq),
        uniprot=accession,
        aligned_range_pdb=[i, j],
        aligned_range_uniprot=[k, l],
        substitutions_uniprot_to_pdb=diffs,
        crystal_doi=primary,
        crystal_key=ki[0],
        resolution_A=float(b.find_values("_refine.ls_d_res_high")[0]),
        heavy_atoms=len(coords),
        protein_atoms_within_5A=int(sum(near < 5)),
        ca_coverage=len(ca),
        xyz_stereo=stereo,
        graph_mappings=len(mappings),
    )


def curate(base, download=False):
    from rdkit import Chem, rdBase
    from rdkit.Chem import Descriptors

    sources = {}

    def asset(name, url):
        path = base / name
        if download and not path.exists():
            from urllib.request import urlopen

            path.parent.mkdir(parents=True, exist_ok=True)
            with urlopen(url, timeout=120) as r:
                assert r.status == 200
                path.write_bytes(r.read())
        raw = path.read_bytes()
        assert raw
        sources[name] = dict(url=url, sha256=sha(raw), bytes=len(raw))
        return path

    def fetch(name, ids, key, file=None):
        url = API + name + "/set/" + ";".join(map(str, ids)) + ".json"
        obj = read(asset(file or f"verified_{name}.json", url))
        rows = obj["activities" if name == "activity" else name + "s"]
        assert len(rows) == len(ids) and set(r[key] for r in rows) == set(ids)
        return {x[key]: x for x in rows}

    activities = fetch("activity", [i for p in PAIRS for i in p[2:]], "activity_id", "verified_acts.json")

    def metadata(t):
        k = t + "_chembl_id"
        return fetch(t, sorted({x[k] for x in activities.values()}), k)

    assays, docs, targets, molecules = map(metadata, ("assay", "document", "target", "molecule"))
    inputs = base / "inputs"
    inputs.mkdir(exist_ok=True)
    panel = []
    for pdb, lig, aid, bid in PAIRS:
        a, b = activities[aid], activities[bid]
        for f in (
            "assay_chembl_id",
            "document_chembl_id",
            "target_chembl_id",
            "standard_type",
            "standard_units",
        ):
            assert a[f] == b[f]
        assay = assays[a["assay_chembl_id"]]
        doc = docs[a["document_chembl_id"]]
        target = targets[a["target_chembl_id"]]
        assert assay["target_chembl_id"] == a["target_chembl_id"] and assay["assay_type"] == "B"
        assert assay["document_chembl_id"] == doc["document_chembl_id"] and assay["confidence_score"] >= 8
        assert target["target_type"] == "SINGLE PROTEIN" and target["organism"] == "Homo sapiens"
        [comp] = target["target_components"]
        doi = doc["doi"]
        cross = read(asset(a["document_chembl_id"] + "_doi.json", "https://api.crossref.org/works/" + doi))
        assert cross["message"]["DOI"].lower() == doi.lower()
        members = {}
        for role, x in (("e", a), ("d", b)):
            assert x["standard_relation"] == x["relation"] == "=" and x["standard_units"] == "nM"
            assert x["standard_type"] == x["type"] == "IC50" and x["assay_type"] == "B"
            assert x["target_organism"] == "Homo sapiens" and str(x["src_id"]) == "1"
            assert not any(
                x.get(v)
                for v in (
                    "assay_variant_mutation",
                    "data_validity_comment",
                    "activity_comment",
                    "potential_duplicate",
                    "standard_upper_value",
                )
            )
            value = float(x["standard_value"])
            assert math.isclose(float(x["value"]) * {"uM": 1000, "nM": 1}[x["units"]], value)
            p_offset = float(x["pchembl_value"]) - (9 - math.log10(value))
            assert abs(p_offset) < 0.01
            s = x["canonical_smiles"]
            ref = Chem.MolFromSmiles(s)
            mo = molecules[x["molecule_chembl_id"]]
            ik = Chem.MolToInchiKey(ref)
            assert mo["molecule_structures"]["standard_inchi_key"] == ik
            mw = Descriptors.MolWt(ref)
            assert abs(float(mo["molecule_properties"]["full_mwt"]) - mw) < 0.2
            assert all(
                k != "?"
                for _, k in Chem.FindMolChiralCenters(
                    ref, includeUnassigned=True, useLegacyImplementation=False
                )
            )
            members[role] = dict(
                id=pdb.lower() + "_" + role,
                activity_id=x["activity_id"],
                molecule=x["molecule_chembl_id"],
                smiles=s,
                inchi_key=ik,
                labels=labels(ref),
                heavy_atoms=ref.GetNumAtoms(),
                mw=round(mw, 4),
                original_value=x["value"],
                original_units=x["units"],
                ic50_nM=value,
                pchembl=x["pchembl_value"],
                pchembl_minus_exact=p_offset,
                pIC50_exp=9 - math.log10(value),
            )
        ref = Chem.MolFromSmiles(a["canonical_smiles"])
        mir = Chem.Mol(ref)
        for atom in mir.GetAtoms():
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                atom.InvertChirality()
        assert (
            labels(ref) and Chem.MolToInchiKey(mir) == members["d"]["inchi_key"] != members["e"]["inchi_key"]
        )
        assert Chem.MolToSmiles(mir) == Chem.MolToSmiles(Chem.MolFromSmiles(b["canonical_smiles"]))
        ratio = members["d"]["ic50_nM"] / members["e"]["ic50_nM"]
        assert ratio >= 10
        template = pdb_reference(pdb, lig, comp["accession"], ref, asset)
        for member in members.values():
            yaml = (
                f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {template['sequence']}\n"
                f"      msa: empty\n  - ligand:\n      id: B\n      smiles: '{member['smiles']}'\n"
                "properties:\n  - affinity:\n      binder: B\n"
            )
            (inputs / (member["id"] + ".yaml")).write_text(yaml)
            member["yaml_sha256"] = sha(yaml)
        panel.append(
            dict(
                template=template,
                assay=a["assay_chembl_id"],
                assay_description=assay["description"],
                assay_species=assay["assay_organism"],
                confidence=assay["confidence_score"],
                document=a["document_chembl_id"],
                doi=doi,
                pmid=doc["pubmed_id"],
                title=cross["message"]["title"][0],
                target=target["target_chembl_id"],
                target_name=target["pref_name"],
                endpoint="IC50",
                relation="=",
                fold=ratio,
                delta_pIC50_exp=math.log10(ratio),
                members=members,
            )
        )
    dump(base / "panel.json", dict(sources=sources, pairs=panel, rdkit=rdBase.rdkitVersion))


def mappings(root, case, smiles, atoms, chains):
    """Bijective ligand map through the actual local Boltz processed molecule."""
    import pickle

    from rdkit import Chem

    ref = Chem.MolFromSmiles(smiles)
    generated = pickle.loads((root / "processed" / "mols" / (case + ".pkl")).read_bytes())["LIG1"]
    generated.RemoveAllConformers()
    Chem.SanitizeMol(generated)
    assert Chem.MolToInchiKey(generated) == Chem.MolToInchiKey(ref)
    order = generated.GetSubstructMatch(ref, useChirality=True)
    names = [generated.GetAtomWithIdx(j).GetProp("name") for j in order]
    assert list(chains["name"]) == ["A", "B"]
    start = int(chains["atom_idx"][1])
    raw = list(atoms["name"][start:])
    assert set(names) == set(raw) and len(names) == len(set(names)) == len(raw) == ref.GetNumAtoms()
    indices = [start + raw.index(n) for n in names]
    for a, n in zip(ref.GetAtoms(), names, strict=True):
        a.SetProp("atom_name", n)
    return ref, names, indices


def archive_hashes(cache):
    urls = {}
    for name in ["boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols.tar"]:
        with (cache / name).open("rb") as f:
            urls[name] = dict(
                url="https://huggingface.co/boltz-community/boltz-2/resolve/main/" + name,
                sha256=hashlib.file_digest(f, "sha256").hexdigest(),
            )
    return urls


def predict(base, case, policy, cache):
    import gemmi
    import numpy as np
    import torch
    from boltz.data.crop.affinity import AffinityCropper
    from boltz.data.types import StructureV2
    from boltz.main import cli
    from boltz.model.models.boltz2 import Boltz2
    from boltz.model.modules.affinity import AffinityModule

    assert version("boltz") == "2.2.1" and torch.cuda.device_count() == 1
    assert len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) == 1
    panel = read(base / "panel.json")
    [member] = [q for pair in panel["pairs"] for q in pair["members"].values() if q["id"] == case]
    inp = base / "inputs" / (case + ".yaml")
    assert sha(inp.read_bytes()) == member["yaml_sha256"]
    out = base / "runs" / policy / case
    out.mkdir(exist_ok=False, parents=True)
    root = out / ("boltz_results_" + case)
    d = root / "predictions" / case
    captured = out / "stage2"
    captured.mkdir()
    obs = dict(
        case=case,
        policy=policy,
        boltz=version("boltz"),
        torch=torch.__version__,
        seed=SEED,
        samples=SAMPLES,
        yaml_sha256=member["yaml_sha256"],
        heads=[],
    )
    head = AffinityModule.forward
    head_xyz = []

    def tensor_sha(v):
        return sha(v.detach().contiguous().view(torch.uint8).cpu().numpy().tobytes())

    original = Boltz2.predict_step
    original_crop = AffinityCropper.crop
    crops = []

    def watched_crop(self, *args, **kw):
        data = original_crop(self, *args, **kw)
        crops.append(data.tokens.copy())
        return data

    def watched_head(self, *args, **kwargs):
        current = head(self, *args, **kwargs)
        x = kwargs["x_pred"]
        head_xyz.append(x[0, 0].detach().float().cpu().numpy().copy())
        pre = StructureV2.load(d / f"pre_affinity_{case}.npz")
        mask = kwargs["feats"]["atom_pad_mask"][0].bool()
        selected = obs["stage2"]["source_atom_indices"]
        assert len(selected) == int(mask.sum())
        lock = x.clone()
        q = pre.atoms["coords"][selected].copy()
        lock[0, 0, mask] = torch.as_tensor(q, device=x.device, dtype=x.dtype)
        assert np.array_equal(lock[0, 0, mask].float().cpu().numpy(), q)
        replay = head(self, *args, **dict(kwargs, x_pred=lock))

        def scores(y):
            return dict(
                value=y["affinity_pred_value"].item(),
                probability=y["affinity_logits_binary"].sigmoid().item(),
            )

        obs["heads"].append(
            dict(
                native=scores(current),
                locked=scores(replay),
                s_inputs_sha256=tensor_sha(kwargs["s_inputs"]),
                z_sha256=tensor_sha(kwargs["z"]),
            )
        )
        return current

    def state():
        return sha(torch.cuda.get_rng_state().cpu().numpy().tobytes())

    def replace_draws(v, w, ix):
        if isinstance(v, dict):
            return {k: replace_draws(v[k], w[k], ix) for k in v}
        assert v.shape[0] == SAMPLES and w.shape[0] == len(ix)
        z = v.clone()
        z[ix] = w
        return z

    def watched_step(self, batch, batch_idx, dataloader_idx=0):
        assert batch["record"][0].id == case
        is_aff = self.affinity_prediction
        stage = "stage2" if is_aff else "stage1"
        cfg = dict(
            steering=self.steering_args.copy(),
            diffusion_samples=self.predict_args["diffusion_samples"],
            steps=self.predict_args["sampling_steps"],
            recycles=self.predict_args["recycling_steps"],
            rng_before=state(),
        )
        obs[stage] = cfg
        p = d / f"pre_affinity_{case}.npz" if is_aff else root / "processed" / "structures" / f"{case}.npz"
        st = StructureV2.load(p)
        ref, names, idx = mappings(root, case, member["smiles"], st.atoms, st.chains)
        cfg["atom_names"] = names
        if is_aff:
            [tokens] = crops
            ids = [
                j
                for token in tokens
                for j in range(int(token["atom_idx"]), int(token["atom_idx"]) + int(token["atom_num"]))
            ]
            assert ids == sorted(set(ids)) and set(idx) <= set(ids)
            assert len(ids) == int(batch["atom_pad_mask"][0].sum())
            valid = batch["token_pad_mask"][0].bool()
            assert np.array_equal(batch["residue_index"][0, valid].cpu().numpy(), tokens["res_idx"])
            assert np.array_equal(batch["asym_id"][0, valid].cpu().numpy(), tokens["asym_id"])
            actual = batch["atom_to_token"][0, batch["atom_pad_mask"][0].bool()].argmax(-1).cpu().numpy()
            assert np.array_equal(actual, np.repeat(np.arange(len(tokens)), tokens["atom_num"]))
            seq = [int(v["res_idx"]) for v in tokens if v["asym_id"] == 0]
            assert len(set(seq)) == len(seq)
            cfg.update(
                source_atom_indices=ids,
                protein_residue_indices=seq,
                token_count=len(tokens),
                full_atoms=len(st.atoms),
            )
            idx = [ids.index(j) for j in idx]
            z = batch["ref_element"][0, idx].argmax(-1).cpu().tolist()
            assert z == [a.GetAtomicNum() for a in ref.GetAtoms()], (case, z)
        else:
            ids = list(range(len(st.atoms)))
        cfg["ligand_indices"] = idx

        def coords(result):
            assert not result["exception"]
            a = result["coords"][:, result["masks"][0].bool()].detach().float().cpu().numpy()
            assert a.shape[1:] == (len(ids), 3) and np.isfinite(a).all()
            return a

        cfg["cpu_rng_before"] = tensor_sha(torch.get_rng_state())
        coupled = None
        if is_aff:
            cfg["feature_sha256"] = {
                k: tensor_sha(batch[k])
                for k in ("coords", "ref_pos", "ref_element", "ref_charge")
                if k in batch and torch.is_tensor(batch[k])
            }
            if policy == "default":
                torch.save((torch.get_rng_state(), torch.cuda.get_rng_state()), out / "default_stage2_rng.pt")
            elif policy == "potentials":
                parent = base / "runs" / "default" / case
                baseline = read(parent / "trace.json")
                assert baseline["yaml_sha256"] == obs["yaml_sha256"]
                states = torch.load(parent / "default_stage2_rng.pt", weights_only=True, map_location="cpu")
                assert state() == cfg["rng_before"]
                if state() != tensor_sha(states[1]) or cfg["cpu_rng_before"] != tensor_sha(states[0]):
                    coupled = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in batch.items()}
        result = original(self, batch, batch_idx, dataloader_idx)
        xs = coords(result)
        assert len(xs) == SAMPLES
        if not is_aff:
            before = [probe(ref, x[idx])[1] for x in xs]
            cfg["initial_probe"] = before
            cfg["initial_sha256"] = [sha(x.tobytes()) for x in xs]
            ix = [i for i, o in enumerate(before) if o["failed"]] if policy == "selective" else []
            cfg["retried_draws"] = ix
            if ix:
                pred, steer = self.predict_args, self.steering_args
                rand_py, rand_np = random.getstate(), np.random.get_state()
                try:
                    self.predict_args = {**pred, "diffusion_samples": len(ix)}
                    self.steering_args = {**steer, "fk_steering": True, "physical_guidance_update": True}
                    cfg["retry_steering"] = self.steering_args.copy()
                    cfg["retry_seed"] = SEED + 1000
                    # Keep the next stage on the unmodified fast-path RNG stream.
                    with torch.random.fork_rng():
                        torch.manual_seed(cfg["retry_seed"])
                        random.seed(cfg["retry_seed"])
                        np.random.seed(cfg["retry_seed"])
                        retry = original(self, batch, batch_idx, dataloader_idx)
                        assert len(coords(retry)) == len(ix)
                        cfg["retry_sha256"] = [sha(x.tobytes()) for x in coords(retry)]
                finally:
                    self.predict_args, self.steering_args = pred, steer
                    random.setstate(rand_py)
                    np.random.set_state(rand_np)
                for k in result:
                    if k not in ("exception", "masks", "token_masks", "s", "z"):
                        result[k] = replace_draws(result[k], retry[k], ix)
                xs = coords(result)
            order = torch.argsort(result["confidence_score"], descending=True).tolist()
            cfg.update(
                draw_by_rank=order,
                chosen_draw=order[0],
                confidence=result["confidence_score"].float().tolist(),
            )
            assert all(
                (sha(xs[i].tobytes()) == cfg["initial_sha256"][i]) for i in range(SAMPLES) if i not in ix
            )
            np.save(out / "selected.npy", xs[order[0]])
        else:
            assert not self.affinity_mw_correction
            assert (
                names == obs["stage1"]["atom_names"]
                and [ids[j] for j in idx] == obs["stage1"]["ligand_indices"]
            )
            assert np.array_equal(np.load(out / "selected.npy"), st.atoms["coords"])
            best = int(torch.argsort(result["iptm"], descending=True)[0])
            mask = result["masks"][0].bool().cpu().numpy()
            assert len(head_xyz) == 2 and all(np.array_equal(h[mask], xs[best]) for h in head_xyz)
            cfg.update(
                chosen_draw=best,
                iptm=result["iptm"].float().tolist(),
                both_heads_exact_match=True,
                pre_affinity_sha256=sha(st.atoms["coords"].tobytes()),
            )
            # Reuse only atom identifiers. Remove every atom outside the observed crop.
            # Never fill missing positions with the first-stage receptor.
            for i, x in enumerate(xs):
                doc = gemmi.cif.read_file(str(d / f"{case}_model_0.cif"))
                block = doc.sole_block()
                table = block.find(
                    "_atom_site.", ["label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv"]
                )
                assert list(st.atoms["name"]) == [gemmi.cif.as_string(row[0]) for row in table]
                keep = set(ids)
                for j in range(len(table) - 1, -1, -1):
                    if j not in keep:
                        table.remove_row(j)
                for row, xyz in zip(table, x, strict=True):
                    for k in range(3):
                        row[k + 1] = f"{float(xyz[k]):.8f}"
                    row[4] = "0.0"
                doc.write_file(str(captured / f"draw_{i}.cif"))
        cfg.update(
            draw_sha256=[sha(x.tobytes()) for x in xs],
            rng_after=state(),
            probes=[probe(ref, x[idx])[1] for x in xs],
        )
        np.save(out / (stage + ".npy"), xs)
        if is_aff and policy == "potentials":
            # Explanatory control after the native pass. Change only PyTorch RNG
            # state at entry to the second model. Keep original output untouched.
            if coupled is not None:
                with torch.random.fork_rng():
                    torch.set_rng_state(states[0])
                    torch.cuda.set_rng_state(states[1])
                    replay = original(self, coupled, batch_idx, dataloader_idx)
                x2 = coords(replay)
                candidates = obs["heads"][2:]
                del obs["heads"][2:]
                ix2 = int(torch.argsort(replay["iptm"], descending=True)[0])
                assert len(candidates) == 2 and all(np.array_equal(h[mask], x2[ix2]) for h in head_xyz[2:])
            else:
                replay, x2, candidates, ix2 = result, xs, obs["heads"], best
            obs["coupled_stage2"] = dict(
                extra_pass=coupled is not None,
                cuda_rng=tensor_sha(states[1]),
                cpu_rng=tensor_sha(states[0]),
                heads=candidates,
                selected=ix2,
                draw_sha256=[sha(x.tobytes()) for x in x2],
                selected_ligand_xyz_A=x2[ix2, idx].tolist(),
                stereo=probe(ref, x2[ix2, idx])[1],
                pIC50=6 - replay["affinity_pred_value"].item(),
                probability=replay["affinity_probability_binary"].item(),
            )
        return result

    AffinityCropper.crop = watched_crop
    AffinityModule.forward = watched_head
    Boltz2.predict_step = watched_step
    cmd = [
        "predict",
        str(inp),
        "--cache",
        str(cache),
        "--out_dir",
        str(out),
        "--seed",
        str(SEED),
        "--diffusion_samples",
        str(SAMPLES),
        "--diffusion_samples_affinity",
        str(SAMPLES),
        "--num_workers",
        "0",
        "--preprocessing-threads",
        "1",
        "--devices",
        "1",
    ]
    if policy == "potentials":
        cmd.append("--use_potentials")
    start = time.monotonic()
    try:
        cli.main(args=cmd, standalone_mode=False)
    finally:
        AffinityCropper.crop = original_crop
        AffinityModule.forward = head
        Boltz2.predict_step = original
    obs["elapsed_s"] = time.monotonic() - start
    reported = read(d / f"affinity_{case}.json")
    for q in ("native", "locked"):
        value = stats.mean(h[q]["value"] for h in obs["heads"])
        prob = stats.mean(h[q]["probability"] for h in obs["heads"])
        if q == "native":
            assert abs(value - reported["affinity_pred_value"]) < 1e-6
            assert abs(prob - reported["affinity_probability_binary"]) < 1e-6
            value, prob = reported["affinity_pred_value"], reported["affinity_probability_binary"]
        obs[q] = dict(affinity_pred_value=value, pIC50=6 - value, probability=prob)
    obs["reported"] = reported
    assert obs["stage1"]["steering"]["fk_steering"] == (policy == "potentials")
    assert not any(
        obs["stage2"]["steering"][u]
        for u in ["fk_steering", "physical_guidance_update", "contact_guidance_update"]
    )
    dump(out / "trace.json", obs)
    print(case, policy, obs["native"], obs["locked"], flush=True)


def fixed_crop_batch(base, cache, case, origin):
    """Pair the real exported pose with precisely the original default crop."""
    from dataclasses import replace
    import numpy as np
    import torch
    from boltz.data.module.inferencev2 import Boltz2InferenceDataModule
    from boltz.data.types import Manifest, StructureV2

    # A fresh, paired featurization stream for this intervention only.
    # The CLI already consumed CPU randomness before the affinity loader.
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    random.seed(SEED)
    default = base / "runs" / "default" / case
    alternate = base / "runs" / origin / case
    processed = default / ("boltz_results_" + case) / "processed"
    target = alternate / ("boltz_results_" + case) / "predictions"
    ref = read(default / "trace.json")["stage2"]
    trace = read(alternate / "trace.json")
    source = StructureV2.load(target / case / f"pre_affinity_{case}.npz")
    assert sha(source.atoms["coords"].tobytes()) == trace["stage2"]["pre_affinity_sha256"]
    dm = Boltz2InferenceDataModule(
        manifest=Manifest.load(processed / "manifest.json"),
        target_dir=target,
        msa_dir=processed / "msa",
        mol_dir=cache / "mols",
        num_workers=0,
        constraints_dir=processed / "constraints" if (processed / "constraints").is_dir() else None,
        extra_mols_dir=processed / "mols",
        override_method="other",
        affinity=True,
    )
    loader = dm.predict_dataloader()
    selected = ref["protein_residue_indices"]

    def same_indices(data, **kwargs):
        tokens = data.tokens
        keep = (tokens["asym_id"] == 1) | np.isin(tokens["res_idx"], selected)
        retained = tokens[keep]
        ids = retained["token_idx"]
        bonds = data.bonds
        subset = bonds[np.isin(bonds["token_1"], ids) & np.isin(bonds["token_2"], ids)]
        indices = [
            i for t in retained for i in range(int(t["atom_idx"]), int(t["atom_idx"]) + int(t["atom_num"]))
        ]
        assert indices == ref["source_atom_indices"]
        return replace(data, tokens=retained, bonds=subset)

    loader.dataset.cropper.crop = same_indices
    [batch] = loader
    assert batch["record"][0].id == case
    assert batch["residue_index"][0, batch["asym_id"][0] == 0].tolist() == selected
    assert int(batch["atom_pad_mask"].sum()) == len(ref["source_atom_indices"])
    hashes = {
        k: sha(v.detach().contiguous().reshape(-1).view(torch.uint8).numpy().tobytes())
        for k, v in batch.items()
        if torch.is_tensor(v)
    }
    if origin == "default":
        for k, h in ref["feature_sha256"].items():
            if k != "ref_pos":
                assert hashes[k] == h, (case, k)
    return dm, batch, hashes


def fixed_crop_control(base, cache, only):
    """Secondary control on exported poses. Does not replace a native CLI result."""
    from dataclasses import asdict
    import numpy as np
    import torch
    from boltz.main import Boltz2DiffusionParams, BoltzSteeringParams, MSAModuleArgs, PairformerArgsV2
    from boltz.model.models.boltz2 import Boltz2
    from rdkit import Chem

    assert torch.cuda.device_count() == 1
    for key in ("CUEQ_DEFAULT_CONFIG", "CUEQ_DISABLE_AOT_TUNING"):
        os.environ.setdefault(key, "1")
    torch.set_float32_matmul_precision("highest")
    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
    model = Boltz2.load_from_checkpoint(
        cache / "boltz2_aff.ckpt",
        strict=True,
        map_location="cpu",
        predict_args=dict(
            recycling_steps=5,
            sampling_steps=200,
            diffusion_samples=SAMPLES,
            max_parallel_samples=1,
            write_confidence_summary=False,
            write_full_pae=False,
            write_full_pde=False,
        ),
        diffusion_process_args=asdict(Boltz2DiffusionParams()),
        ema=False,
        pairformer_args=asdict(PairformerArgsV2()),
        msa_args=asdict(MSAModuleArgs()),
        steering_args=asdict(BoltzSteeringParams(contact_guidance_update=False)),
        affinity_mw_correction=False,
    )
    model.eval().cuda()
    out = base / "fixed_crop"
    out.mkdir(exist_ok=True)
    panel = read(base / "panel.json")
    for pair in panel["pairs"]:
        for mol in pair["members"].values():
            case = mol["id"]
            if only and case != only:
                continue
            path = out / (case + ".json")
            if path.exists():
                previous = read(path)
                assert previous["case"] == case and previous["yaml_sha256"] == mol["yaml_sha256"]
                continue
            run = base / "runs" / "default" / case
            prior = read(run / "trace.json")
            cpu, gpu = torch.load(run / "default_stage2_rng.pt", weights_only=True, map_location="cpu")
            entry = dict(
                case=case,
                yaml_sha256=mol["yaml_sha256"],
                kept_residues=prior["stage2"]["protein_residue_indices"],
            )
            for origin in ("default", "potentials"):
                dm, batch, hashes = fixed_crop_batch(base, cache, case, origin)
                dm.transfer_batch_to_device(batch, torch.device("cuda"), 0)
                torch.set_rng_state(cpu)
                torch.cuda.set_rng_state(gpu)
                with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
                    result = model.predict_step(batch, 0)
                assert not result["exception"]
                xs = result["coords"][:, result["masks"][0].bool()].detach().float().cpu().numpy()
                assert np.isfinite(xs).all() and len(xs) == SAMPLES
                chosen = int(torch.argsort(result["iptm"], descending=True)[0])
                if origin == "default":
                    baseline_xyz = xs.copy()
                else:
                    entry["max_abs_coord_shift_A"] = float(np.max(np.abs(xs - baseline_xyz)))
                entry[origin] = dict(
                    source_pose_sha256=read(base / "runs" / origin / case / "trace.json")["stage2"][
                        "pre_affinity_sha256"
                    ],
                    cuda_rng_sha256=sha(gpu.numpy().tobytes()),
                    cpu_rng_sha256=sha(cpu.numpy().tobytes()),
                    feature_sha256=hashes,
                    draw_sha256=[sha(x.tobytes()) for x in xs],
                    selected=chosen,
                    iptm=result["iptm"].float().tolist(),
                    pIC50=6 - result["affinity_pred_value"].item(),
                    probability=result["affinity_probability_binary"].item(),
                )
                del result, batch
            a, b = entry["default"], entry["potentials"]
            assert a["feature_sha256"].keys() == b["feature_sha256"].keys()
            entry["changed_features"] = sorted(
                k for k, h in a["feature_sha256"].items() if b["feature_sha256"][k] != h
            )
            assert "coords" in entry["changed_features"] and "ref_pos" not in entry["changed_features"]
            entry["same_augmented_reference_as_cli"] = (
                a["feature_sha256"]["ref_pos"] == prior["stage2"]["feature_sha256"]["ref_pos"]
            )
            entry["native_reproduced"] = a["draw_sha256"] == prior["stage2"]["draw_sha256"] and all(
                a[z] == prior["native"][z] for z in ("pIC50", "probability")
            )
            entry["same_draws"] = a["draw_sha256"] == b["draw_sha256"]
            entry["same_affinity"] = all(a[z] == b[z] for z in ("pIC50", "probability"))
            dump(path, entry)
            print(
                case,
                entry["native_reproduced"],
                entry["same_draws"],
                entry["same_affinity"],
                entry["changed_features"],
                flush=True,
            )


def fit_and_compare(ca1, lig1, ca2, lig2):
    import numpy as np

    a, b = ca1.astype(float), ca2.astype(float)
    u, s, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    assert s[-1] > 0
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    shift = b.mean(0) - a.mean(0) @ rot

    def rms(m):
        return float(np.sqrt(np.mean(np.sum(m * m, axis=1))))

    return dict(
        n_ca=len(a),
        rotation=rot.tolist(),
        translation=shift.tolist(),
        ca_rmsd_A=rms(a @ rot + shift - b),
        ligand_rmsd_A=rms(lig1 @ rot + shift - lig2),
    )


def crystal_placement(base, template, ca, lig, residues):
    # No conformer alignment. Only a receptor C-alpha fit. The centroid needs no
    # choice among symmetry-equivalent heavy-atom graph mappings.
    import gemmi
    import numpy as np

    b = gemmi.cif.read_file(str(base / (template["pdb"] + ".cif"))).sole_block()
    sites = b.find(
        "_atom_site.",
        [
            "auth_asym_id",
            "label_comp_id",
            "label_atom_id",
            "type_symbol",
            "label_alt_id",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
            "label_seq_id",
            "label_entity_id",
        ],
    )
    target = {}
    crystal = []
    for ch, res, n, el, alt, x, y, z, ix, ent in sites:
        if ch != "A" or alt not in (".", "A") or el in ("H", "D"):
            continue
        if res == template["component"]:
            crystal.append([float(x), float(y), float(z)])
        elif n == "CA" and ent == template["entity"]:
            target[int(ix) - 1] = [float(x), float(y), float(z)]
    assert len(target) == template["ca_coverage"] and len(crystal) == template["heavy_atoms"] == len(lig)
    ix = {r: i for i, r in enumerate(residues)}
    pos = sorted(set(target) & set(ix))
    center = np.mean(crystal, axis=0, keepdims=True)
    fit = fit_and_compare(
        ca[[ix[j] for j in pos]],
        lig.astype(float).mean(0, keepdims=True),
        np.array([target[i] for i in pos]),
        center,
    )
    return dict(
        aligned_CA=len(pos),
        receptor_CA_rmsd_A=fit["ca_rmsd_A"],
        heavy_centroid_distance_A=fit["ligand_rmsd_A"],
    )


def score_case(job):
    import gemmi
    import numpy as np
    import pandas as pd
    from posebusters import PoseBusters
    from rdkit import Chem

    base, pair, member, policy = job
    case = member["id"]
    out = base / "runs" / policy / case
    result = read(out / "trace.json")
    root = out / ("boltz_results_" + case)
    d = root / "predictions" / case
    rec = np.load(d / f"pre_affinity_{case}.npz")
    ref = Chem.MolFromSmiles(member["smiles"])
    assert labels(ref) == member["labels"] and member["inchi_key"] == Chem.MolToInchiKey(ref)
    pb = PoseBusters(config="dock")
    chosen = []
    for stage in ["stage1", "stage2"]:
        entry = result[stage]
        first = stage == "stage1"
        raw = np.load(out / (stage + ".npy"))
        ids = entry["ligand_indices"]
        names = entry["atom_names"]
        src = entry.get("source_atom_indices", list(range(len(rec["atoms"]))))
        assert list(rec["atoms"]["name"][src][ids]) == names and len(names) == len(set(names))
        for a, n in zip(ref.GetAtoms(), names, strict=True):
            a.SetProp("atom_name", n)
        ca_indices = [i for i, n in enumerate(rec["atoms"]["name"][src][: min(ids)]) if n == "CA"]
        length = len(pair["template"]["sequence"])
        positions = list(range(length)) if first else entry["protein_residue_indices"]
        assert len(ca_indices) == len(positions)
        rows = []
        for j, coords in enumerate(raw):
            assert sha(coords.tobytes()) == entry["draw_sha256"][j]
            rank = entry["draw_by_rank"].index(j) if first else None
            path = d / f"{case}_model_{rank}.cif" if first else out / "stage2" / f"draw_{j}.cif"
            block = gemmi.cif.read_file(str(path)).sole_block()
            lig = {}
            ca = []
            for ch, n, el, x, y, z in block.find(
                "_atom_site.",
                ["label_asym_id", "label_atom_id", "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"],
            ):
                if ch == "A" and n == "CA":
                    ca.append([float(x), float(y), float(z)])
                elif ch == "B":
                    assert n not in lig
                    lig[n] = [el.title(), [float(x), float(y), float(z)]]
            assert set(lig) == set(names) and [lig[n][0] for n in names] == [
                a.GetSymbol() for a in ref.GetAtoms()
            ]
            xyz = np.asarray([lig[n][1] for n in names])
            delta = float(max(np.max(abs(xyz - coords[ids])), np.max(abs(np.array(ca) - coords[ca_indices]))))
            assert delta < 0.001, (case, policy, j, delta)
            mol, geo = probe(ref, xyz)
            assert geo["observed"] == entry["probes"][j]["observed"]
            protein = gemmi.read_structure(str(path))
            protein[0].remove_chain("B")
            assert len(protein[0]) == 1
            receptor = Chem.MolFromPDBBlock(
                protein.make_pdb_string(), sanitize=False, removeHs=False, proximityBonding=False
            )
            assert receptor and receptor.GetNumAtoms() == sum(len(r) for r in protein[0][0])
            checks = pb.bust(mol_pred=Chem.Mol(mol), mol_cond=receptor)
            assert len(checks) == 1 and checks.shape[1] > 0
            tests = {str(k): None if pd.isna(v) else bool(v) for k, v in checks.iloc[0].items()}
            rows.append(
                dict(
                    draw=j,
                    rank=rank,
                    selected=j == entry["chosen_draw"],
                    export=geo,
                    xyz_heavy_A=coords[ids].tolist(),
                    max_export_error_A=delta,
                    cif_sha256=sha(path.read_bytes()),
                    dock_tests=tests,
                    dock_pass=all(v is True for v in tests.values()),
                )
            )
            if j == entry["chosen_draw"]:
                chosen.extend([coords[ca_indices], coords[ids]])
        entry["observations"] = rows
    positions = result["stage2"]["protein_residue_indices"]
    result["alignment"] = fit_and_compare(chosen[0][positions], *chosen[1:])
    if case == pair["members"]["e"]["id"]:
        for i, label in enumerate(("stage1", "stage2")):
            result[label]["crystal"] = crystal_placement(
                base,
                pair["template"],
                chosen[2 * i],
                chosen[2 * i + 1],
                (positions if i else list(range(length))),
            )
    dump(out / "checked.json", result)
    return case, policy


def stage_summary(records, stage):
    sets = [r[stage]["observations"] for r in records]

    def count(rows):
        inverted = [r for r in rows if r["export"]["inverted"]]
        return dict(
            n=len(rows),
            stereo_errors=sum(r["export"]["stereo_error"] for r in rows),
            inverted=len(inverted),
            dock_pass_inverted=sum(r["dock_pass"] for r in inverted),
            dock_pass_all=sum(r["dock_pass"] for r in rows),
            probe_failed=sum(r["export"]["failed"] for r in rows),
        )

    return dict(
        all_draws=count([s for q in sets for s in q]),
        selected=count([s for q in sets for s in q if s["selected"]]),
    )


def direction(a, b):
    x = a["pIC50"] - b["pIC50"]
    y = a["probability"] - b["probability"]
    return dict(delta_pIC50=x, delta_probability=y, pIC50_correct=x > 0, probability_correct=y > 0)


def stereo_contrast(eutomer, distomer, members, stage):
    """Both submitted SMILES have the same atom order after deleting @."""
    e, d = members["e"], members["d"]
    assert e["smiles"].replace("@", "") == d["smiles"].replace("@", "")
    keys = sorted(e["labels"])
    assert keys == sorted(d["labels"]) and all(e["labels"][i] != d["labels"][i] for i in keys)

    def outcome(x, y):
        a, b = x["export"]["observed"], y["export"]["observed"]
        if any(k not in a or k not in b for k in keys):
            return "unassigned"
        if all(a[k] == b[k] for k in keys):
            return "same"
        if all(a[k] == e["labels"][k] and b[k] == d["labels"][k] for k in keys):
            return "both_correct"
        if all(a[k] == d["labels"][k] and b[k] == e["labels"][k] for k in keys):
            return "exchanged"
        return "other"

    left, right = eutomer[stage], distomer[stage]
    return dict(
        by_draw=[outcome(x, y) for x, y in zip(left["observations"], right["observations"], strict=True)],
        selected=outcome(
            left["observations"][left["chosen_draw"]], right["observations"][right["chosen_draw"]]
        ),
    )


def summarize(data):
    by_key = {(r["case"], r["policy"]): r for r in data["runs"]}
    pairs = data["panel"]["pairs"]
    output = {}
    for mode in POLICIES:
        records = [r for r in data["runs"] if r["policy"] == mode]
        s1, s2 = [stage_summary(records, t) for t in ["stage1", "stage2"]]

        def wrong(r, t):
            u = r[t]
            return u["observations"][u["chosen_draw"]]["export"]["stereo_error"]

        transitions = {k: [] for k in ("correct_correct", "correct_wrong", "wrong_correct", "wrong_wrong")}
        for r in records:
            k = "_".join("wrong" if wrong(r, t) else "correct" for t in ("stage1", "stage2"))
            transitions[k].append(r["case"])
        rmsds = [r["alignment"]["ligand_rmsd_A"] for r in records]
        row = dict(
            stage1=s1,
            stage2=s2,
            transitions=transitions,
            alignment_A=dict(
                min=min(rmsds), median=stats.median(rmsds), max=max(rmsds), over_2A=sum(d > 2 for d in rmsds)
            ),
            retried_draws=sum(len(r["stage1"]["retried_draws"]) for r in records),
        )
        row["pair_stereo"] = {}
        for stage in ("stage1", "stage2"):
            events = {
                p["template"]["pdb"]: stereo_contrast(
                    by_key[p["members"]["e"]["id"], mode],
                    by_key[p["members"]["d"]["id"], mode],
                    p["members"],
                    stage,
                )
                for p in pairs
            }
            row["pair_stereo"][stage] = dict(
                cases=events,
                same_draws=sum(c["by_draw"].count("same") for c in events.values()),
                same_selected=sum(c["selected"] == "same" for c in events.values()),
                both_correct_selected=sum(c["selected"] == "both_correct" for c in events.values()),
            )
        row["eutomer_centroid_distance_A"] = {}
        for st in ("stage1", "stage2"):
            ds = [r[st]["crystal"]["heavy_centroid_distance_A"] for r in records if "crystal" in r[st]]
            assert len(ds) == len(pairs)
            row["eutomer_centroid_distance_A"][st] = dict(
                n=len(ds),
                median=stats.median(ds),
                min=min(ds),
                max=max(ds),
                within_5A=sum(d <= 5 for d in ds),
            )
        for replay in ("native", "locked"):
            contrasts = []
            for pair in pairs:
                e, d = [by_key[pair["members"][key]["id"], mode] for key in "ed"]
                used = "stage1" if replay == "locked" else "stage2"
                q = direction(e[replay], d[replay])
                contrasts.append(
                    dict(
                        pdb=pair["template"]["pdb"],
                        delta_pIC50_exp=pair["delta_pIC50_exp"],
                        both_correct_stereo=not (wrong(e, used) or wrong(d, used)),
                        delta_residual=q["delta_pIC50"] - pair["delta_pIC50_exp"],
                        **q,
                    )
                )
            clean = [q for q in contrasts if q["both_correct_stereo"]]

            def counts(items):
                return dict(
                    n=len(items),
                    pIC50_correct=sum(q["pIC50_correct"] for q in items),
                    probability_correct=sum(q["probability_correct"] for q in items),
                    pIC50_ties=sum(q["delta_pIC50"] == 0 for q in items),
                    probability_ties=sum(q["delta_probability"] == 0 for q in items),
                )

            row[replay] = dict(
                contrasts=contrasts,
                all_pairs=counts(contrasts),
                stereo_correct_pairs=counts(clean),
                median_abs_delta=stats.median(abs(q["delta_pIC50"]) for q in contrasts),
                median_abs_error=stats.median(abs(q["delta_residual"]) for q in contrasts),
                predicted_tenfold=sum(q["delta_pIC50"] >= 1 for q in contrasts),
            )
        output[mode] = row
    matches = []
    for pair in pairs:
        for m in pair["members"].values():
            k = m["id"]
            a, b, c = (by_key[k, mode] for mode in POLICIES)
            coupled = b["coupled_stage2"]
            assert a["stage2"]["rng_before"] == coupled["cuda_rng"]
            assert a["stage2"]["cpu_rng_before"] == coupled["cpu_rng"]
            matches.append(
                dict(
                    case=k,
                    same_crop=a["stage2"]["source_atom_indices"] == b["stage2"]["source_atom_indices"],
                    same_crop_selective=a["stage2"]["source_atom_indices"]
                    == c["stage2"]["source_atom_indices"],
                    changed_export_selective=a["stage2"]["pre_affinity_sha256"]
                    != c["stage2"]["pre_affinity_sha256"],
                    selective_same_affinity=a["native"] == c["native"],
                    selective_retry_count=len(c["stage1"]["retried_draws"]),
                    potentials_changed_xyz_feature=a["stage2"]["feature_sha256"].get("coords")
                    != b["stage2"]["feature_sha256"].get("coords"),
                    fixed_rng_pIC50_change=coupled["pIC50"] - a["native"]["pIC50"],
                    fixed_rng_probability_change=coupled["probability"] - a["native"]["probability"],
                    default_vs_potentials_locked_pIC50_change=b["locked"]["pIC50"] - a["locked"]["pIC50"],
                    changed_export=a["stage2"]["pre_affinity_sha256"] != b["stage2"]["pre_affinity_sha256"],
                    matched_rng_same_stage2_xyz=a["stage2"]["draw_sha256"] == coupled["draw_sha256"],
                    matched_rng_same_affinity=a["native"]["pIC50"] == coupled["pIC50"]
                    and a["native"]["probability"] == coupled["probability"],
                    matched_rng_same_latent=all(
                        u[z] == v[z]
                        for u, v in zip(a["heads"], coupled["heads"], strict=True)
                        for z in ("z_sha256", "s_inputs_sha256")
                    ),
                    fast_reproduced_in_selective=a["stage1"]["draw_sha256"] == c["stage1"]["initial_sha256"],
                    default_vs_potentials_same_stage2_rng=a["stage2"]["rng_before"]
                    == b["stage2"]["rng_before"],
                    default_vs_selective_same_stage2_rng=a["stage2"]["rng_before"]
                    == c["stage2"]["rng_before"],
                    default_vs_potentials_same_stage2_xyz=a["stage2"]["draw_sha256"]
                    == b["stage2"]["draw_sha256"],
                    default_vs_selective_same_stage2_xyz=a["stage2"]["draw_sha256"]
                    == c["stage2"]["draw_sha256"],
                )
            )
    output["coupling_checks"] = matches
    if "controlled_crop" in data:
        rows = data["controlled_crop"]
        output["controlled_crop"] = dict(
            n=len(rows),
            identical_draw_sets=sum(r["same_draws"] for r in rows),
            identical_draws=sum(
                x == y
                for r in rows
                for x, y in zip(r["default"]["draw_sha256"], r["potentials"]["draw_sha256"], strict=True)
            ),
            same_selected=sum(r["default"]["selected"] == r["potentials"]["selected"] for r in rows),
            same_scores=sum(r["same_affinity"] for r in rows),
            identical_to_native=sum(r["native_reproduced"] for r in rows),
            max_abs_coord_shift_A=max(r["max_abs_coord_shift_A"] for r in rows),
            max_abs_pIC50_shift=max(abs(r["default"]["pIC50"] - r["potentials"]["pIC50"]) for r in rows),
            max_abs_probability_shift=max(
                abs(r["default"]["probability"] - r["potentials"]["probability"]) for r in rows
            ),
        )
    strata = {}
    for key in ("unchanged", "changed"):
        group = [m for m in matches if m["same_crop"] == (key == "unchanged") and m["changed_export"]]
        strata[key] = dict(
            n=len(group),
            cases=[m["case"] for m in group],
            different_xyz_feature=sum(m["potentials_changed_xyz_feature"] for m in group),
            exact_five_samples=sum(m["matched_rng_same_stage2_xyz"] for m in group),
            exact_affinity=sum(m["matched_rng_same_affinity"] for m in group),
            exact_head_latents=sum(m["matched_rng_same_latent"] for m in group),
        )
    output["matched_rng_by_crop"] = strata
    output["paired_control_directions"] = [
        dict(
            pdb=p["template"]["pdb"],
            **direction(*(by_key[p["members"][v]["id"], "potentials"]["coupled_stage2"] for v in ("e", "d"))),
        )
        for p in pairs
    ]
    return output


def tabulate(data):
    panel = data["panel"]
    for i, pair in enumerate(panel["pairs"]):
        p = pair["template"]
        source = panel["sources"]
        entry = dict(
            pdb=p["pdb"],
            ccd=p["component"],
            auth_chain=p["auth_chain"],
            entity=p["entity"],
            target=pair["target"],
            target_name=pair["target_name"],
            uniprot=p["uniprot"],
            assay=pair["assay"],
            confidence=pair["confidence"],
            assay_description=pair["assay_description"],
            document=pair["document"],
            doi=pair["doi"],
            pmid=pair["pmid"],
            crystal_doi=p["crystal_doi"],
            endpoint=pair["endpoint"],
            relation=pair["relation"],
            fold=pair["fold"],
            delta_pIC50_exp=pair["delta_pIC50_exp"],
        )
        for role in ["e", "d"]:
            m = pair["members"][role]
            for key in (
                "molecule",
                "activity_id",
                "smiles",
                "inchi_key",
                "mw",
                "original_value",
                "original_units",
                "ic50_nM",
                "pchembl",
                "pIC50_exp",
                "yaml_sha256",
            ):
                entry[role + "_" + key] = m[key]
        for mode in POLICIES:
            for head in ("native", "locked"):
                q = data["summary"][mode][head]["contrasts"][i]
                for f in ("delta_pIC50", "delta_probability", "pIC50_correct", "probability_correct"):
                    entry["_".join([mode, head, f])] = q[f]
        for key, path in [
            ("activities", "verified_acts.json"),
            ("pdb", p["pdb"] + ".cif"),
            ("ccd", "ccd/" + p["component"] + ".cif"),
        ]:
            entry[key + "_url"] = source[path]["url"]
            entry[key + "_sha256"] = source[path]["sha256"]
        entry.update(sequence_sha256=p["sequence_sha256"], sequence=p["sequence"])
        yield entry


def validate_bonds(base, panel, runs):
    """Check Boltz bond indices against the input graph before attributing distortions."""
    import numpy as np
    from rdkit import Chem

    types = {1: "SINGLE", 2: "DOUBLE", 3: "TRIPLE", 4: "AROMATIC"}
    molecules = {m["id"]: m for p in panel["pairs"] for m in p["members"].values()}
    graphs = {}
    failures = []
    for r in runs:
        case = r["case"]
        mol = Chem.MolFromSmiles(molecules[case]["smiles"])
        graph = {
            tuple(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()])): str(b.GetBondType())
            for b in mol.GetBonds()
        }
        graph_rows = [[i, j, v] for (i, j), v in sorted(graph.items())]
        root = base / "runs" / r["policy"] / case / ("boltz_results_" + case)
        source = root / "processed" / "structures" / (case + ".npz")
        pre = root / "predictions" / case / f"pre_affinity_{case}.npz"
        ids = r["stage1"]["ligand_indices"]
        inv = {n: i for i, n in enumerate(ids)}
        for f in (source, pre):
            with np.load(f) as raw:
                assert raw["atoms"]["name"][ids].tolist() == r["stage1"]["atom_names"]
                bonds = [b for b in raw["bonds"] if b["atom_1"] in inv or b["atom_2"] in inv]
                edges = {
                    tuple(sorted((inv[b["atom_1"]], inv[b["atom_2"]]))): types[int(b["type"])] for b in bonds
                }
                assert len(edges) == len(bonds) and edges == graph, (
                    case,
                    sorted(set(edges.items()) ^ set(graph.items()))[:6],
                )
        graphs[case] = graph_rows
        for stage in ("stage1", "stage2"):
            for x in r[stage]["observations"]:
                bond = x["export"]["worst_bond"]
                if bond is None or bond[0] <= BOND_TOL:
                    continue
                offset, i, j, distance, lo, hi = bond
                raw = math.dist(x["xyz_heavy_A"][i], x["xyz_heavy_A"][j])
                assert abs(raw - distance) < 0.002
                failures.append(
                    dict(
                        case=case,
                        policy=r["policy"],
                        stage=stage,
                        draw=x["draw"],
                        selected=x["selected"],
                        edge=[i, j, graph[i, j]],
                        names=[r[stage]["atom_names"][ix] for ix in (i, j)],
                        observed_A=distance,
                        unrounded_A=raw,
                        lower_A=lo,
                        upper_A=hi,
                        excess_A=offset,
                        dock_pass=x["dock_pass"],
                    )
                )
    return dict(compared_graphs=len(runs) * 2, graphs=graphs, worst_exceedance_per_failed_pose=failures)


def report(base, out, cache):
    from rdkit import rdBase

    panel = read(base / "panel.json")
    runs = [
        read(base / "runs" / policy / m["id"] / "checked.json")
        for pair in panel["pairs"]
        for m in pair["members"].values()
        for policy in POLICIES
    ]
    data = dict(
        panel=panel,
        runs=runs,
        boltz_assets=archive_hashes(cache),
        rdkit_eval=rdBase.rdkitVersion,
        posebusters=version("posebusters"),
        protocol=dict(
            inputs="Chain A canonical entity sequence including deposited construct tags, empty MSA, no template. E and D submitted separately.",
            selection="Exact paired IC50 measurements from one assay per pair. All specified tetrahedral centers inverted. Eutomer matched to CCD by full InChIKey and to chain A ligand coordinates.",
            prediction="Boltz 2.2.1 single-input CLI. Samples 5+5, seed 42. Two uncorrected affinity heads.",
            retry="Fast stage-1 draw indices with CIP, InChIKey, or >0.25 A bond-bound excess trigger one guided draw each, in a group of size k. Seed 1042 and isolated RNG. Re-rank merged draws even on residual failures.",
            coupled="At stage-2 model entry, supplemental guided-input pass using the paired default PyTorch CPU and CUDA RNG states. Reuse native result only if both states already match. Separate from locked-head replay.",
            locked="Substitute the rank-zero unrounded pre-affinity coordinates for x_pred at both final heads. Maintain each native latent state and masks.",
            geometry="Proper fit using only the observed crop C-alpha sites. Stage-2 indices mapped with the actual AffinityCropper output; only retained atoms are written. Same atom names, no ligand fitting. Coordinates in angstrom.",
            placement="For the eutomer only, distance between predicted and deposited ligand heavy centroids after fitting shared chain A C-alpha sites. Exploratory pocket-location diagnostic.",
            pair_stereo="Same means both members have identical assigned CIP labels at every specified site. Match raw draw indices or each member's selected pose. This is a paired descriptive comparison, not independent draws.",
            dock="PoseBusters dock, receptor from same pose, ligand bonds from input graph, stereo reassigned only from 3D. No reference ligand. False-pass denominator comprises actual inversions.",
            log_scale="pIC50_exp=9-log10(IC50_nM). pIC50_pred=6-affinity_pred_value. Deltas are eutomer minus distomer. Ties count separately.",
            indexing="Zero-based. stage1 observations in draw order, rank is confidence order. Stage 2 selected by ipTM.",
        ),
    )
    data["bond_checks"] = validate_bonds(base, panel, runs)
    if (base / "fixed_crop").exists():
        data["controlled_crop"] = [
            read(base / "fixed_crop" / (m["id"] + ".json"))
            for pair in panel["pairs"]
            for m in pair["members"].values()
        ]
        data["protocol"]["controlled_crop"] = (
            "Supplementary paired stage-2 re-featurizations. Fix the default crop, default reference molecules, a fresh common augmentation seed 42, and saved default CPU/CUDA model-entry RNG. Vary only observed stage-1 pre-affinity file. Changes in derived frame and distance features are retained. Compared within control pairs, not substituted for native predictions."
        )
    data["summary"] = summarize(data)
    out.mkdir(parents=True, exist_ok=True)
    dump(out / OUTPUT, data)
    rows = list(tabulate(data))
    with (out / TABLE).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    verify(out)


def verify(out):
    data = read(out / OUTPUT)
    panel = data["panel"]
    assert len(PAIRS) == len(panel["pairs"]) and len(data["runs"]) == len(PAIRS) * 6
    assert data["posebusters"] == "0.7.0"
    for item in panel["sources"].values():
        assert item["url"].startswith("https://") and len(item["sha256"]) == 64 and item["bytes"] > 0
    for pair, (pdb, lig, aid, bid) in zip(panel["pairs"], PAIRS, strict=True):
        x = pair["template"]
        assert x["pdb"] == pdb and x["component"] == lig and sha(x["sequence"]) == x["sequence_sha256"]
        e, d = pair["members"]["e"], pair["members"]["d"]
        assert e["activity_id"] == aid and d["activity_id"] == bid and pair["relation"] == "="
        assert e["inchi_key"] == x["crystal_key"] != d["inchi_key"] and not x["xyz_stereo"]["failed"]
        assert e["inchi_key"][:14] == d["inchi_key"][:14] and pair["fold"] >= 10
        assert math.isclose(math.log10(d["ic50_nM"] / e["ic50_nM"]), pair["delta_pIC50_exp"])
    for r in data["runs"]:
        assert r["boltz"] == "2.2.1" and r["seed"] == SEED and len(r["heads"]) == 2
        a, b = r["stage1"], r["stage2"]
        assert a["draw_sha256"][a["chosen_draw"]] == b["pre_affinity_sha256"]
        assert [b["source_atom_indices"][i] for i in b["ligand_indices"]] == a["ligand_indices"]
        assert len(b["protein_residue_indices"]) == r["alignment"]["n_ca"]
        assert b["source_atom_indices"] == sorted(set(b["source_atom_indices"]))
        assert b["protein_residue_indices"] == sorted(set(b["protein_residue_indices"]))
        assert b["token_count"] == len(b["protein_residue_indices"]) + len(b["ligand_indices"])
        assert (
            a["atom_names"] == b["atom_names"]
            and len(b["source_atom_indices"]) <= 2048
            and b["token_count"] <= 256
        )
        assert a["chosen_draw"] == a["draw_by_rank"][0]
        assert a["confidence"][a["chosen_draw"]] == max(a["confidence"])
        assert r["native"]["pIC50"] == 6 - r["reported"]["affinity_pred_value"]
        assert r["native"]["probability"] == r["reported"]["affinity_probability_binary"]
        assert b["both_heads_exact_match"] and b["iptm"][b["chosen_draw"]] == max(b["iptm"])
        if r["policy"] == "potentials":
            replay = r["coupled_stage2"]
            assert len(replay["draw_sha256"]) == SAMPLES and len(replay["heads"]) == 2
            assert abs(6 - stats.mean(h["native"]["value"] for h in replay["heads"]) - replay["pIC50"]) < 1e-6
        expected = (
            [i for i, q in enumerate(a["initial_probe"]) if q["failed"]] if r["policy"] == "selective" else []
        )
        assert a["retried_draws"] == expected
        for i in range(SAMPLES):
            h = a["retry_sha256"][expected.index(i)] if i in expected else a["initial_sha256"][i]
            assert a["draw_sha256"][i] == h
        for stage in [a, b]:
            assert len(stage["observations"]) == stage["diffusion_samples"] == SAMPLES
            for j, q in enumerate(stage["observations"]):
                assert q["draw"] == j and q["selected"] == (j == stage["chosen_draw"])
                assert q["export"]["observed"] == stage["probes"][j]["observed"]
                assert q["dock_tests"] and q["dock_pass"] == all(v is True for v in q["dock_tests"].values())
        for tag in ("native", "locked"):
            err = abs(6 - stats.mean(h[tag]["value"] for h in r["heads"]) - r[tag]["pIC50"])
            assert (
                err < 1e-6
                and abs(stats.mean(h[tag]["probability"] for h in r["heads"]) - r[tag]["probability"]) < 1e-6
            )
        fit = r["alignment"]
        left, right = [q["observations"][q["chosen_draw"]]["xyz_heavy_A"] for q in (a, b)]

        def aligned(v, fit=fit):
            return [
                sum(v[i] * fit["rotation"][i][j] for i in range(3)) + fit["translation"][j] for j in range(3)
            ]

        assert math.isclose(
            math.sqrt(stats.mean(math.dist(aligned(v), w) ** 2 for v, w in zip(left, right, strict=True))),
            fit["ligand_rmsd_A"],
            abs_tol=1e-7,
        )
    assert data["bond_checks"]["compared_graphs"] == 2 * len(data["runs"])
    for e in data["bond_checks"]["worst_exceedance_per_failed_pose"]:
        assert e["edge"] in data["bond_checks"]["graphs"][e["case"]]
        assert math.isclose(
            e["excess_A"], max(e["lower_A"] - e["observed_A"], e["observed_A"] - e["upper_A"])
        )
    if "controlled_crop" in data:
        controls = data["controlled_crop"]
        by_key = {(r["case"], r["policy"]): r for r in data["runs"]}
        assert len(controls) == len(PAIRS) * 2 and len({r["case"] for r in controls}) == len(controls)
        for c in controls:
            a, b = c["default"], c["potentials"]
            case = c["case"]
            direct = by_key[case, "default"]["stage2"]
            assert c["kept_residues"] == direct["protein_residue_indices"]
            assert a["cuda_rng_sha256"] == b["cuda_rng_sha256"] == direct["rng_before"]
            assert a["cpu_rng_sha256"] == b["cpu_rng_sha256"] == direct["cpu_rng_before"]
            assert a["source_pose_sha256"] == direct["pre_affinity_sha256"]
            assert b["source_pose_sha256"] == by_key[case, "potentials"]["stage2"]["pre_affinity_sha256"]
            assert c["same_draws"] == (a["draw_sha256"] == b["draw_sha256"])
            assert c["same_affinity"] == all(a[z] == b[z] for z in ("pIC50", "probability"))
            assert c["changed_features"] == sorted(
                k for k, v in a["feature_sha256"].items() if b["feature_sha256"][k] != v
            )
            assert "coords" in c["changed_features"] and "ref_pos" not in c["changed_features"]
    assert data["summary"] == summarize(data)
    assert len({(x["case"], x["policy"]) for x in data["runs"]}) == len(data["runs"])
    with (out / TABLE).open() as fh:
        assert list(csv.DictReader(fh)) == [{k: str(v) for k, v in row.items()} for row in tabulate(data)]
    print(
        "Verified source map, paired labels, draws, routing, head arithmetic, alignments, direction and CSV."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["curate", "predict", "fixed-crop", "score", "report", "verify"])
    p.add_argument("work", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--cache", default=os.getenv("BOLTZ_CACHE"))
    p.add_argument("--download", action="store_true")
    p.add_argument("--case")
    p.add_argument("--policy", choices=POLICIES)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    base = args.work.resolve()
    if args.stage == "curate":
        return curate(base, args.download)
    if args.stage == "verify":
        return verify(base)
    if args.stage == "fixed-crop":
        return fixed_crop_control(base, Path(args.cache), args.case)
    if args.stage == "predict":
        return predict(base, args.case, args.policy, Path(args.cache))
    if args.stage == "score":
        from concurrent.futures import ProcessPoolExecutor

        panel = read(base / "panel.json")
        jobs = [
            (base, pair, m, policy)
            for pair in panel["pairs"]
            for m in pair["members"].values()
            for policy in POLICIES
            if (not args.case or m["id"] == args.case) and (not args.policy or policy == args.policy)
        ]
        with ProcessPoolExecutor(args.jobs) as pool:
            for done in pool.map(score_case, jobs):
                print(done, flush=True)
        return
    report(base, args.out or base, Path(args.cache))


if __name__ == "__main__":
    main()
