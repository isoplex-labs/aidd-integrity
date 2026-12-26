#!/usr/bin/env python3
"""Embargoed. Foundry integrity checks on fixed public fixtures only.

No sequence generation or design search. RFD3 uses observed residues with
fully fixed coordinates and identity. RF3 receives the 3HTB sequence and a
single public small molecule at a time. Caller supplies one isolated device.
"""

import argparse
import hashlib
import json
import os
import random
import re
import statistics as stats
from collections import Counter
from importlib.metadata import version
from pathlib import Path

OUTPUT = "w8_foundry_rfd3_rf3_audit.json"
DRUGS = {
    "S_Ibuprofen": 39912,
    "R_Thalidomide": 75792,
    "Z_Tamoxifen": 2733526,
    "Remdesivir": 121304016,
    "Sofosbuvir": 45375808,
    "Rifampicin": 135398735,
}
WEIGHTS = {
    "rf3": (
        "rf3_foundry_01_24_latest_remapped.ckpt",
        3038876446,
        "364ef592fd8042a9cf4176d045015190f8322f961ccca38d891b20ca578d3bb0",
    ),
    "rfd3": (
        "rfd3_foundry_2025_12_01_remapped.ckpt",
        2690316669,
        "9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1",
    ),
}
SEED = 42
COGNATE = ["1ZGY", "2Q59", "2Q8S", "3G9E", "6INK", "6IMO", "2VA7", "3LHG", "2IIV", "7W4Y", "8WDN", "6VGL"]


def sha(s):
    return hashlib.sha256(s if isinstance(s, bytes) else s.encode()).hexdigest()


def dump(p, x):
    p.write_text(json.dumps(x, allow_nan=False, sort_keys=True, indent=2) + "\n")


def read(p):
    return json.loads(p.read_bytes())


def reset():
    import numpy as np
    import torch

    random.seed(SEED)
    np.random.seed(SEED)
    torch.manual_seed(SEED)


def sequence(path):
    import gemmi

    b = gemmi.cif.read_file(str(path)).sole_block()
    return "".join(gemmi.cif.as_string(b.find_values("_entity_poly.pdbx_seq_one_letter_code_can")[0]).split())


def labels(m):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler

    m = Chem.Mol(m)
    for site in [*m.GetAtoms(), *m.GetBonds()]:
        site.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(m)
    return {
        f"{a.GetSymbol()}{a.GetIdx()}": a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")
    } | {f"bond{v.GetIdx()}": v.GetProp("_CIPCode") for v in m.GetBonds() if v.HasProp("_CIPCode")}


def geometry(ref, x):
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom

    assert x.shape == (ref.GetNumAtoms(), 3) and np.isfinite(x).all()
    mol = Chem.Mol(ref)
    mol.RemoveAllConformers()
    Chem.RemoveStereochemistry(mol)
    conf = Chem.Conformer(len(x))
    conf.Set3D(True)
    conf.SetPositions(np.ascontiguousarray(x, dtype=float))
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    a, b = labels(ref), labels(mol)
    changes = {k: [v, b.get(k)] for k, v in a.items() if b.get(k) != v}
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(ref)
    excess = []
    for bond in ref.GetBonds():
        i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        d = float(np.linalg.norm(x[i].astype(float) - x[j]))
        excess.append(float(max(0, bounds[j, i] - d, d - bounds[i, j])))
    return dict(
        observed=b,
        changes=changes,
        stereo_error=bool(changes),
        max_bond_excess_A=max(excess),
        inchi_key=Chem.MolToInchiKey(mol),
        xyz_A=x.tolist(),
    )


def assets(work, cache, download):
    from urllib.request import Request, urlopen

    import rf3
    import rfd3
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    urls = {}
    for pdb in ("3HTB", "1UBQ", *COGNATE):
        for suffix in (".cif", ".pdb"):
            urls[pdb + suffix] = f"https://files.rcsb.org/download/{pdb}{suffix}"
    for c in ("JZ4", "B3L", "OMH"):
        urls[c + ".cif"] = f"https://files.rcsb.org/ligands/download/{c}.cif"
    for cid in DRUGS.values():
        urls[str(cid) + ".json"] = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES,InChIKey/JSON"
        )
    sources = {}
    for fn, url in urls.items():
        if not (work / fn).exists() and download:
            with urlopen(url, timeout=90) as r:
                assert r.status == 200
                (work / fn).write_bytes(r.read())
        raw = (work / fn).read_bytes()
        sources[fn] = dict(url=url, bytes=len(raw), sha256=sha(raw))
    weights = {}
    for name, (fn, n, h) in WEIGHTS.items():
        url = "https://files.ipd.uw.edu/pub/" + name + "/" + fn
        headers = work / (name + ".head")
        if not headers.exists():
            with urlopen(Request(url, method="HEAD"), timeout=25) as r:
                headers.write_text(f"HTTP/1.1 {r.status}\n" + str(r.headers))
        text = headers.read_text()
        codes = re.findall(r"HTTP/[\d.]+ (\d+)", text)
        length = int(re.search(r"(?im)^content-length: (\d+)", text)[1])
        assert codes[-1] == "200" and length == n < 5_000_000_000
        actual = cache / fn
        assert actual.stat().st_size == n
        with actual.open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == h
        weights[name] = dict(
            url=url,
            head_status=int(codes[-1]),
            content_length=length,
            etag=re.search(r'(?im)^etag: "([^"]+)"', text)[1],
            sha256=h,
            verified_bytes=n,
            open_without_token=True,
        )
    seq = {p: sequence(work / (p + ".cif")) for p in ("3HTB", "1UBQ")}
    assert len(seq["3HTB"]) == 164 and len(seq["1UBQ"]) == 76
    mols = {}
    for name, cid in DRUGS.items():
        [d] = read(work / (str(cid) + ".json"))["PropertyTable"]["Properties"]
        m = Chem.MolFromSmiles(d["SMILES"])
        assert int(d["CID"]) == cid and Chem.MolToInchiKey(m) == d["InChIKey"] and labels(m)
        mols[name] = dict(
            cid=cid,
            smiles=d["SMILES"],
            inchi_key=d["InChIKey"],
            labels=labels(m),
            heavy_atoms=m.GetNumAtoms(),
            mw=round(Descriptors.MolWt(m), 4),
        )
    packages = {
        k: version(k)
        for k in (
            "rc-foundry",
            "torch",
            "biotite",
            "atomworks",
            "rdkit",
            "gemmi",
            "lightning",
            "pyarrow",
            "cuequivariance-torch",
            "numpy",
            "pydantic",
        )
    }
    files = {}
    for mod, relnames in [
        (rf3, ("inference_engines/rf3.py", "utils/inference.py")),
        (rfd3, ("engine.py", "inference/input_parsing.py", "inference/batching.py")),
    ]:
        for f in relnames:
            files[mod.__name__ + "/" + f] = sha((Path(mod.__file__).parent / f).read_bytes())
    dump(
        work / "assets.json",
        dict(
            sources=sources,
            checkpoints=weights,
            sequences=seq,
            ligands=mols,
            packages=packages,
            modules=dict(rf3=rf3.__version__, rfd3=rfd3.__version__),
            python_module_sha256=files,
            repository="https://github.com/RosettaCommons/foundry/tree/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b",
        ),
    )


def rf_input(meta, key):
    from rf3.utils.inference import InferenceInput

    value = {
        "name": key,
        "components": [
            {"seq": meta["sequences"]["3HTB"], "chain_id": "A"},
            {"chain_id": "B", "smiles": meta["ligands"][key]["smiles"]},
        ],
    }
    return InferenceInput.from_json_dict(value)


def engine(name, cache, precision="bf16-mixed", pipeline_only=False, compile_model=False):
    if name == "rf3":
        from rf3._core.inference_engines.base import load_checkpoint
        from rf3.inference_engines.rf3 import RF3InferenceEngine

        obj = RF3InferenceEngine(
            ckpt_path=cache / WEIGHTS[name][0], seed=SEED, trainer_overrides={"precision": precision}
        )
    else:
        from rfd3._core.inference_engines.base import load_checkpoint
        from rfd3.engine import RFD3InferenceConfig, RFD3InferenceEngine

        cfg = RFD3InferenceConfig(
            ckpt_path=cache / WEIGHTS[name][0],
            seed=SEED,
            compile_model=compile_model,
            compile_cuda_graphs=False,
            inference_num_workers=0,
            inference_batch_size=2,
            inference_kernel_backend="torch",
            compile_atom_buckets=(1408,),
            compile_token_buckets=(176,),
            diffusion_batch_size=2,
            dump_prediction_metadata_json=False,
            read_sequence_from_sequence_head=False,
        )
        obj = RFD3InferenceEngine(**cfg)
        obj._assign_override("trainer.precision", precision)
    obj._assign_override("trainer.output_dir", str(Path.cwd()))
    if pipeline_only:
        ck = load_checkpoint(obj.ckpt_path)
        cfg = obj._override_checkpoint_config(ck["train_cfg"])
        obj._construct_pipeline(cfg)
    else:
        import torch

        assert torch.cuda.device_count() == 1
        obj.initialize()
    return obj


def array_summary(aa):
    import numpy as np

    names = list(
        zip(
            map(str, aa.chain_id),
            map(int, aa.res_id),
            map(str, aa.ins_code),
            map(str, aa.res_name),
            map(str, aa.atom_name),
            strict=True,
        )
    )
    counts = Counter(names)
    elements = Counter(str(v) for v in aa.res_name if v in ("JZ4", "BME", "PO4", "OMH", "B3L", "L:0"))
    interesting = np.isin(aa.res_name, ["OMH", "B3L", "JZ4", "L:0"])
    edges = []
    if aa.bonds is not None:
        for i, j, t in aa.bonds.as_array():
            if aa.res_id[i] != aa.res_id[j] and (interesting[i] or interesting[j]):
                edges.append([list(names[i]), list(names[j]), int(t)])
    return dict(
        n=len(aa),
        special=dict(elements),
        chains={str(ch): int(sum(aa.chain_id == ch)) for ch in np.unique(aa.chain_id)},
        duplicate_sites=[list(k) for k, n in counts.items() if n > 1],
        name_order_sha256=sha(json.dumps(names)),
        nonfinite_xyz=int((~np.isfinite(aa.coord).all(1)).sum()),
        special_links=edges,
        ca_count=int((aa.atom_name == "CA").sum()),
    )


def ligand_view(aa, ref, names=None):
    """Refuse a non-bijective mapping. Check all heavy edges in addition to elements."""
    import numpy as np

    keep = np.flatnonzero((aa.chain_id == "B") & ~np.isin(aa.element, ["H", "D"]))
    part = aa[keep]
    known = list(map(str, part.atom_name))
    if names is None:
        names = known
    assert len(names) == len(set(names)) == len(part) == ref.GetNumAtoms() and set(names) == set(known)
    order = [known.index(n) for n in names]
    part = part[order]
    assert list(part.element) == [a.GetSymbol().upper() for a in ref.GetAtoms()]
    assert part.bonds is not None
    obs = {tuple(sorted((int(i), int(j)))) for i, j, _ in part.bonds.as_array()}
    expected = {tuple(sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()])) for b in ref.GetBonds()}
    assert obs == expected, (obs - expected, expected - obs)
    return keep[order], names


def features(y, ref=None, names=None):
    import numpy as np
    import torch

    f = y["feats"]
    aa = y["atom_array"]
    info = dict(
        atoms=array_summary(aa),
        tokens=len(f["restype"]),
        ligand_tokens=int(f["is_ligand"].sum()),
        atom_to_token=len(f["atom_to_token_map"]),
        nonfinite_features=sorted(
            k
            for k, x in f.items()
            if torch.is_tensor(x) and x.is_floating_point() and not torch.isfinite(x).all()
        ),
    )
    for k in ("is_motif_atom_with_fixed_coord", "is_motif_atom_with_fixed_seq", "is_virtual"):
        if k in f:
            info[k] = int(f[k].sum())
    if "chiral_centers" in f:
        counts = Counter(map(int, f["chiral_centers"][:, 0].tolist()))
        info["modified_chiral_rows"] = [
            dict(res=str(aa.res_name[i]), atom=str(aa.atom_name[i]), n=n)
            for i, n in counts.items()
            if aa.res_name[i] in ("OMH", "B3L")
        ]
    if ref is not None:
        ii, names = ligand_view(aa, ref, names)
        info["atom_names"] = names
        info["atom_order"] = ii.tolist()
        info["input_xyz"] = geometry(ref, aa.coord[ii])
        info["ref_mask"] = int(f["ref_mask"][ii].sum())
        for k in ["ref_pos", "motif_pos"]:
            if k in f:
                x = f[k][ii].cpu().float().numpy()
                if x.shape == (len(ii), 3) and np.isfinite(x).all() and np.ptp(x) > 0:
                    info[k] = geometry(ref, x)
        if "chiral_centers" in f:
            inv = {int(v): i for i, v in enumerate(ii)}
            ch = f["chiral_centers"].cpu().tolist()
            angles = f["chiral_center_dihedral_angles"].cpu().tolist()
            info["ligand_chiral_rows"] = [
                [inv.get(i, -1) for i in row] + [float(th)]
                for row, th in zip(ch, angles, strict=True)
                if row[0] in inv
            ]
            info["chiral_centers"] = sorted({r[0] for r in info["ligand_chiral_rows"]})
    return info


def shift_numbering(work):
    import gemmi

    doc = gemmi.cif.read_file(str(work / "1UBQ.cif"))
    b = doc.sole_block()
    for name in [
        "_atom_site.auth_seq_id",
        "_pdbx_poly_seq_scheme.auth_seq_num",
        "_pdbx_poly_seq_scheme.pdb_seq_num",
    ]:
        col = b.find_values(name)
        for i, v in enumerate(col):
            if v.isdigit():
                col[i] = str(int(v) + 1)
    out = work / "ub_auth_shift.cif"
    doc.write_file(str(out))
    return out


def load_fixed(rd, key, spec):
    from rfd3.inference.datasets import ContigJsonDataset
    from torch.utils.data import DataLoader

    ds = ContigJsonDataset(
        data={key: spec},
        cif_parser_args={},
        transform=rd.pipeline,
        name=key,
        subset_to_keys=None,
        eval_every_n=1,
    )
    return next(iter(DataLoader(ds, batch_size=None, num_workers=0, collate_fn=lambda x: x)))


def mpnn_input(path):
    from mpnn.utils.inference import MPNNInferenceInput

    return MPNNInferenceInput.build_atom_array({"structure_path": str(path)})


def message(e):
    # Never serialize runtime paths or tracebacks.
    return {"exception": type(e).__name__, "message_sha256": sha(str(e))}


def parser_suite(work, cache):
    import traceback

    import torch
    from rdkit import Chem
    from rf3.utils.inference import InferenceInput, InferenceInputDataset
    from rfd3.inference.batching import collate_examples

    meta = read(work / "assets.json")
    rf = engine("rf3", cache, pipeline_only=True)
    rd = engine("rfd3", cache, pipeline_only=True)
    results = {}
    fixed = []

    def save(key, func):
        reset()
        try:
            results[key] = func()
            print(key, "ok", flush=True)
        except Exception as exc:
            traceback.print_exc()
            results[key] = message(exc)
            print(key, "error", type(exc).__name__, flush=True)
        dump(work / "parser.json", results)

    def route_rf(x, ref=None, names=None):
        ds = InferenceInputDataset([x])
        [spec] = next(
            iter(torch.utils.data.DataLoader(ds, batch_size=1, num_workers=0, collate_fn=lambda v: v))
        )
        info = array_summary(spec.atom_array)
        y = rf.pipeline(spec.to_pipeline_input())
        return dict(
            parser=info,
            approx_tokens=int(ds.data[ds.key_to_balance].iloc[0]),
            pipeline=features(y, ref, names),
        )

    for pdb in ("3HTB", "1UBQ"):
        for ext in ("pdb", "cif"):
            f = work / f"{pdb}.{ext}"
            save(f"rf3_{pdb}_{ext}", lambda f=f: route_rf(InferenceInput.from_cif_path(f)))

            def via_rfd(request_jz4, f=f, pdb=pdb, ext=ext):
                spec = dict(input=str(f), contig="A1-163" if pdb == "3HTB" else "A1-76")
                if request_jz4:
                    spec["ligand"] = "JZ4"
                y = load_fixed(rd, pdb, spec)
                if ext == "cif" and (request_jz4 or pdb == "1UBQ"):
                    fixed.append(y)
                return features(y)

            save(f"rfd3_{pdb}_{ext}_protein", lambda: via_rfd(False))
            if pdb == "3HTB":
                save("rfd3_3HTB_" + ext + "_JZ4", lambda: via_rfd(True))

    def padded():
        assert len(fixed) == 2
        fa = collate_examples(fixed, atom_capacity=1408, token_capacity=192, batch_capacity=3)["f"]
        fb = collate_examples(fixed[::-1], atom_capacity=1408, token_capacity=192, batch_capacity=3)["f"]
        rows = []
        for j, ex in enumerate(fixed):
            mismatched = [k for k, v in fa.items() if not torch.equal(v[j], fb[k][1 - j])]
            info = dict(
                atoms=int(fa["atom_valid"][j].sum()),
                tokens=int(fa["token_valid"][j].sum()),
                mismatched=mismatched,
                features=len(fa),
            )
            info["valid_slots"] = int(fa["slot_valid"][j].sum())
            assert info["atoms"] == info["valid_slots"] == len(ex["atom_array"])
            rows.append(info)
        return dict(
            rows=rows,
            extra_row_valid_atoms=int(fa["atom_valid"][-1].sum()),
            atom_capacity=1408,
            token_capacity=192,
        )

    save("rfd3_padding", padded)

    def modified():
        s = meta["sequences"]["1UBQ"]
        assert (s[7], s[19]) == ("L", "S")
        data = {
            "name": "ub_mod",
            "components": [{"chain_id": "A", "seq": s[:7] + "(B3L)" + s[8:19] + "(OMH)" + s[20:]}],
        }
        return route_rf(InferenceInput.from_json_dict(data))

    save("rf3_ub_mod", modified)
    shifted = shift_numbering(work)
    for f in (work / "1UBQ.cif", shifted):

        def offsets(f=f):
            y = load_fixed(rd, "window", dict(input=str(f), contig="A2-75"))
            aa = y["atom_array"]
            obs = aa.res_name[aa.atom_name == "CA"].tolist()
            return dict(
                count=len(obs), residues=obs, first=obs[:4], last=obs[-4:], sha256=sha(f.read_bytes())
            )

        save("rfd3_window_" + f.stem, offsets)
    for key in DRUGS:
        ref = Chem.MolFromSmiles(meta["ligands"][key]["smiles"])

        def drug(key=key, ref=ref):
            x = rf_input(meta, key)
            ii, names = ligand_view(x.atom_array, ref)
            obs = route_rf(x, ref, names)
            obs["smiles_3d"] = geometry(ref, x.atom_array.coord[ii])
            obs["stereo_annotation"] = list(map(str, x.atom_array.stereo[ii]))
            return obs

        save("rf3_" + key, drug)
    dump(work / "parser.json", results)


def interop(work, cache):
    import traceback

    import gemmi
    from atomworks.io.utils.io_utils import to_cif_file
    from rdkit import Chem
    from rf3.utils.inference import InferenceInput

    meta = read(work / "assets.json")
    rd = engine("rfd3", cache, pipeline_only=True)
    rf = engine("rf3", cache, pipeline_only=True)
    x = InferenceInput.from_cif_path(work / "3HTB.cif", add_missing_atoms=False)
    a = x.atom_array
    protein = a[(a.chain_id == "A") & (a.res_id <= 163) & (a.element != "H")]
    info = {}

    def attempt(key, func):
        reset()
        try:
            info[key] = func()
            print(key, "ok", flush=True)
        except Exception as e:
            traceback.print_exc()
            info[key] = message(e)
            print(key, "error", type(e).__name__, flush=True)
        dump(work / "interop.json", info)

    # Both files represent the same author-numbered coordinates; only CIF retains label_seq_id.
    shifted = shift_numbering(work)
    q = gemmi.read_structure(str(shifted))
    pdb = work / "ub_auth_shift.pdb"
    q.write_pdb(str(pdb))

    def ca_series(f):
        return [
            [int(r.seqid.num), r.name, list(r["CA"][0].pos)]
            for r in gemmi.read_structure(str(f))[0]["A"]
            if "CA" in r
        ]

    auth = ca_series(shifted)
    assert ca_series(pdb) == auth and len(auth) == 76 and auth[0][0] == 2 and auth[-1][0] == 77
    info["expected"] = dict(
        author=[name for i, name, v in auth if 2 <= i <= 75],
        label=[name for i, name, v in auth if 2 <= i - 1 <= 75],
        same_input_ca=True,
    )
    for f in (shifted, pdb):

        def selection(f=f):
            y = load_fixed(rd, "window", dict(input=str(f), contig="A2-75"))
            aa = y["atom_array"]
            names = aa.res_name[aa.atom_name == "CA"].tolist()
            return dict(
                residues=names,
                author=names == info["expected"]["author"],
                label=names == info["expected"]["label"],
                n=len(names),
                file_sha256=sha(f.read_bytes()),
            )

        attempt("offset" + f.suffix, selection)
    # Parser stress test only. Keep common named heavy atoms of L8 and S20.
    alt = work / "ub_partial.pdb"
    body = []
    for line in (work / "1UBQ.pdb").read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        n = int(line[22:26])
        if n in (8, 20):
            if n == 8 and line[12:16].strip() in ("CD1", "CD2"):
                continue
            line = "HETATM" + line[6:17] + ("B3L" if n == 8 else "OMH") + line[20:]
        body.append(line)
    alt.write_text("\n".join([*body, "END", ""]))
    attempt(
        "rf3_ub_partial", lambda: features(rf.pipeline(InferenceInput.from_cif_path(alt).to_pipeline_input()))
    )
    attempt("rfd3_ub_partial", lambda: features(load_fixed(rd, "ub", dict(input=str(alt), contig="A1-76"))))
    for key in DRUGS:
        x = rf_input(meta, key)
        ref = Chem.MolFromSmiles(meta["ligands"][key]["smiles"])
        ii, names = ligand_view(x.atom_array, ref)
        both = protein + x.atom_array[ii]
        path = work / ("interop_" + key)
        to_cif_file(both, path, file_type="cif", include_entity_poly=False, author="public fixture")
        path = path.with_suffix(".cif")

        def after_mpnn(path=path, ref=ref, names=names):
            aa = mpnn_input(path)
            idx, _ = ligand_view(aa, ref, names)
            return dict(summary=array_summary(aa), ligand=geometry(ref, aa.coord[idx]))

        def after_rd(key=key, path=path, ref=ref, names=names):
            y = load_fixed(rd, key, dict(input=str(path), contig="A1-163", ligand="L:0"))
            return features(y, ref, names)

        attempt("mpnn_" + key, after_mpnn)
        attempt("rfd3_" + key, after_rd)
    dump(work / "interop.json", info)


def natural_numbering(work, cache, reader_only=False):
    import gemmi
    import numpy as np
    from rfd3.inference.input_parsing import DesignInputSpecification
    from rfd3.utils.inference import inference_load_

    rd = None if reader_only else engine("rfd3", cache, pipeline_only=True)
    results = {}
    for pdb in COGNATE:
        src = {}
        for ext in ("pdb", "cif"):
            name = pdb + "." + ext
            src[ext] = dict(
                url=f"https://files.rcsb.org/download/{name}", sha256=sha((work / name).read_bytes())
            )
        b = gemmi.cif.read_file(str(work / (pdb + ".cif"))).sole_block()
        aa = gemmi.read_structure(str(work / (pdb + ".pdb")))[0]["A"]
        ca = {int(r.seqid.num): (r.name, np.array(list(r["CA"][0].pos))) for r in aa if "CA" in r}
        rows = b.find(
            "_atom_site.",
            [
                "auth_asym_id",
                "label_atom_id",
                "label_seq_id",
                "auth_seq_id",
                "label_comp_id",
                "Cartn_x",
                "Cartn_y",
                "Cartn_z",
                "label_alt_id",
            ],
        )
        index = {}
        for chain, a, i, j, r, x, y, z, alt in rows:
            if chain == "A" and a == "CA" and alt in (".", "A") and i.isdigit():
                index[int(i)] = int(j)
                assert (
                    ca[int(j)][0] == r
                    and np.linalg.norm(ca[int(j)][1] - np.array([float(x), float(y), float(z)])) < 0.001
                )
        # Choose the earliest positive 16-CA window resolved in both namespaces.
        # Keep disjoint namespaces in the denominator as an explicit error control.
        starts = [s for s in sorted(ca) if s > 0 and all(i in ca for i in range(s, s + 16))]
        common = [s for s in starts if all(i in index for i in range(s, s + 16))]
        first = (common or starts)[0]
        window = range(first, first + 16)
        auth = list(window)
        expected = {"author": auth}
        if common:
            expected["label"] = [index[i] for i in window]

        def dmat(x):
            return np.linalg.norm(x[:, None] - x[None, :], axis=-1)

        rec = dict(
            files=src,
            verified_CA=len(index),
            contig=f"A{first}-{first + 15}",
            expected_auth_ids=expected,
            expected_residues={k: [ca[i][0] for i in ids] for k, ids in expected.items()},
            outputs={},
        )
        inverse = {j: i for i, j in index.items()}
        mapped = [inverse[i] for i in auth]
        assert mapped == list(range(mapped[0], mapped[-1] + 1))
        routes = ["pdb", "cif", "cif_mapped"]
        if pdb in ("2VA7", "6VGL"):
            routes.append("cif_explicit_copy")
        for route in routes:
            ext = route.split("_")[0]
            reset()
            query = rec["contig"] if route in ("pdb", "cif") else f"A{mapped[0]}-{mapped[-1]}"
            params = dict(input=str(work / (pdb + "." + ext)), contig=query)
            if route == "cif_explicit_copy":
                # Additional diagnosis after visible failures. Choose the assembly
                # containing the author chain and a single identity transform.
                assembly, chain = ("4", "D") if pdb == "6VGL" else ("1", "A")
                aa = inference_load_(work / (pdb + ".cif"), assembly_id=assembly)["atom_array"]
                selection = aa[(aa.chain_id == chain) & (aa.transformation_id == "1")]
                if "atom_id" in selection.get_annotation_categories():
                    selection.del_annotation("atom_id")  # Same handoff as the path-based reader.
                assert int(sum(selection.atom_name == "CA")) == len(index)
                rec["copy_control"] = dict(
                    assembly=assembly,
                    label_chain=chain,
                    transforms=sorted(set(map(str, aa.transformation_id))),
                    identity_ca=len(index),
                )
                query = f"{chain}{mapped[0]}-{mapped[-1]}"
                params = dict(input=None, atom_array_input=selection, contig=query)
            try:
                parsed = DesignInputSpecification.safe_init(**params, cif_parser_args={})
                raw = parsed.to_pipeline_input(example_id=pdb)["atom_array"]
                atoms = raw if reader_only else load_fixed(rd, pdb, params)["atom_array"]
            except (ValueError, AssertionError, KeyError) as exc:
                print(pdb, route, type(exc).__name__, str(exc)[:180], flush=True)
                text = str(exc)
                reason = (
                    "negative residue number"
                    if "A-1" in text
                    else "two residues for one index"
                    if "expected 1, got 2" in text
                    else "residue absent"
                    if "not found in atom array" in text
                    else "other visible failure"
                )
                rec["outputs"][route] = dict(query=query, matches=[], reason=reason, **message(exc))
                continue
            assert list(raw.res_name[raw.atom_name == "CA"]) == list(atoms.res_name[atoms.atom_name == "CA"])
            mask = atoms.atom_name == "CA"
            names = atoms.res_name[mask].tolist()
            delta = {
                k: float(np.max(abs(dmat(atoms.coord[mask]) - dmat(np.array([ca[i][1] for i in ids])))))
                for k, ids in expected.items()
            }
            rec["outputs"][route] = dict(
                names=names,
                query=query,
                parser_equal=True,
                returned_ca=int(mask.sum()),
                max_abs_ca_distance_error_A=delta,
                matches=[k for k in expected if names == rec["expected_residues"][k] and delta[k] < 0.001],
            )
        results[pdb] = rec
        print(pdb, {k: v["matches"] for k, v in rec["outputs"].items()}, flush=True)
        dump(work / ("reader.json" if reader_only else "numbering.json"), results)


def rigid(a, b):
    import numpy as np

    u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    return rot, b.mean(0) - a.mean(0) @ rot


def rms(a, b):
    import numpy as np

    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def digest_array(x):
    import numpy as np

    return sha(np.ascontiguousarray(x, dtype="<f4").tobytes())


def learned_transition(obj, name, store):
    # Capture one actual activation, then compare the same learned block separately.
    if name == "rf3":
        from rf3.model.layers.layer_utils import Transition
    else:
        from rfd3.model.layers.layer_utils import Transition
    handles = []

    def collect(path):
        def hook(layer, args, value):
            if store or not args:
                return
            x = args[0]
            if x.numel() // x.shape[-1] < 164:
                return
            store.update(
                name=path,
                layer=layer,
                activation=x.detach().reshape(-1, x.shape[-1])[:164].float().clone(),
                original_shape=list(x.shape),
                input_dtype=str(x.dtype),
                output_dtype=str(value.dtype),
            )

        return hook

    for path, layer in obj.trainer.state["model"].named_modules():
        if isinstance(layer, Transition):
            handles.append(layer.register_forward_hook(collect(path)))
    return handles


def save_transition_capture(capture, out):
    import torch

    layer = capture.pop("layer")
    x = capture.pop("activation")
    torch.save(dict(weights=layer.state_dict(), x=x), out / "transition.pt")
    capture["activation_sha256"] = digest_array(x.cpu().numpy())
    return capture


def transition_test(work, name):
    import numpy as np
    import torch

    if name == "rf3":
        from rf3.model.layers.layer_utils import Transition
    else:
        from rfd3.model.layers.layer_utils import Transition
    base = work / name / "base"
    data = torch.load(base / "transition.pt", map_location="cuda", weights_only=True)
    x = data["x"].float()
    n, c = data["weights"]["linear_1.weight"].shape
    m = Transition(n // c, c).cuda().eval()
    m.load_state_dict(data["weights"], strict=True)
    m.requires_grad_(False)
    compiled = torch.compile(m, fullgraph=True, dynamic=False)
    results = dict(capture=read(base / "results.json")["transition"], cases=[])

    def trial(module, valid, pad, amp):
        a = torch.nn.functional.pad(x[:valid], (0, 0, 0, pad - valid)).unsqueeze(0).requires_grad_()
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=amp):
            y = module(a)
        y = y.float()
        upstream = torch.zeros_like(y)
        upstream[:, :valid] = torch.linspace(-1, 1, valid * c, device=x.device).reshape(1, valid, c)
        (grad,) = torch.autograd.grad(y, a, upstream)
        assert torch.isfinite(y).all() and torch.isfinite(grad).all()
        return {
            "forward": y[0, :valid].detach().cpu().numpy(),
            "backward": grad[0, :valid].detach().cpu().numpy(),
        }

    def diff(a, b):
        u = a.astype(np.float64)
        v = b.astype(np.float64)
        return dict(
            equal=bool(np.array_equal(a, b)),
            max_abs=float(np.max(np.abs(u - v))),
            rel_l2=float(np.linalg.norm(u - v) / np.linalg.norm(v)),
        )

    for valid in (76, 164):
        ref = trial(m, valid, valid, False)
        for amp in (False, True):
            eager = trial(m, valid, valid, amp)
            for path, module in (("eager", m), ("inductor", compiled)):
                no_pad = trial(module, valid, valid, amp)
                for size in (valid, 192):
                    a, b = [trial(module, valid, size, amp) for _ in range(2)]
                    row = dict(path=path, autocast="BF16" if amp else "FP32", valid=valid, padded=size)
                    for k in ("forward", "backward"):
                        row[k] = dict(
                            sha256=digest_array(a[k]),
                            repeat=diff(a[k], b[k]),
                            unpadded=diff(a[k], no_pad[k]),
                            eager_same_dtype=diff(a[k], eager[k]),
                            eager_fp32=diff(a[k], ref[k]),
                        )
                    results["cases"].append(row)
    dump(work / name / "numeric.json", results)


def live_rf3(work, cache, mode):
    reference = mode in ("fp32", "reference_bf16")
    if reference:
        os.environ["DISABLE_CUEQUIVARIANCE"] = "1"
    if mode.startswith("strict_") or mode in (
        "fp32",
        "compiled",
        "compiled_repeat",
        "reference_bf16",
        "stock_fp32",
        "stock_compile",
        "compile_eager",
    ):
        os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
    import numpy as np
    import torch
    from rdkit import Chem
    from rf3.model.layers.layer_utils import Transition

    if mode.startswith("strict_") or mode in (
        "fp32",
        "compiled",
        "compiled_repeat",
        "reference_bf16",
        "stock_fp32",
        "stock_compile",
        "compile_eager",
    ):
        torch.use_deterministic_algorithms(True)
    meta = read(work / "assets.json")
    out = work / "rf3" / mode
    out.mkdir(exist_ok=False, parents=True)
    reset()
    precision = "32-true" if mode in ("fp32", "stock_fp32") else "bf16-mixed"
    obj = engine("rf3", cache, precision=precision)
    net = obj.trainer.state["model"]
    assert next(net.parameters()).is_cuda
    from rf3._core import SHOULD_USE_CUEQUIVARIANCE

    switched = 0
    if reference:
        assert not SHOULD_USE_CUEQUIVARIANCE
        for module in net.modules():
            if getattr(module, "force_bfloat16", False):
                module.force_bfloat16 = False
                switched += 1
    native_norms = 0
    if mode in ("compiled", "compiled_repeat", "compile_eager"):
        # The device-name query in the automatic LayerNorm adapter cannot be traced.
        # On the tested accelerator the adapter already falls back to nn.LayerNorm.
        from rf3.model.layers.inference_kernels import ExactLayerNorm

        class NativeNorm(torch.nn.LayerNorm):
            """Keep native LayerNorm when engine.run reapplies its automatic adapter."""

        for layer in list(net.modules()):
            if isinstance(layer, Transition) and isinstance(layer.layer_norm_1, ExactLayerNorm):
                old = layer.layer_norm_1
                new = NativeNorm(old.normalized_shape, eps=old.eps, device="meta")
                new.weight, new.bias = old.weight, old.bias
                layer.layer_norm_1 = new.eval()
                native_norms += 1
    if mode in ("compiled", "compiled_repeat", "stock_compile"):
        Transition.forward = torch.compile(Transition.forward, fullgraph=True, dynamic=True)
    capture = {}
    handles = learned_transition(obj, "rf3", capture) if mode == "base" else []
    order = list(DRUGS)
    if mode in ("reverse", "strict_reverse", "strict_reset_reverse"):
        order.reverse()
    result = dict(
        mode=mode,
        seed=SEED,
        precision=precision,
        deterministic_algorithms=torch.are_deterministic_algorithms_enabled(),
        cuequivariance_enabled=SHOULD_USE_CUEQUIVARIANCE,
        forced_bf16_flags_disabled=switched,
        native_transition_norms=native_norms,
        submitted=order,
        executed=[],
        n_recycles=10,
        num_steps=50,
        samples=5,
        items={},
    )
    original = obj.pipeline

    def watch(inp):
        name = inp["example_id"]
        result["executed"].append(name)
        print(name, mode, "pipeline", flush=True)
        y = original(inp)
        ref = Chem.MolFromSmiles(meta["ligands"][name]["smiles"])
        info = features(y, ref)
        if mode.startswith(("plain_", "strict_")) or mode in (
            "fp32",
            "compiled",
            "compiled_repeat",
            "reference_bf16",
            "stock_fp32",
            "stock_compile",
            "compile_eager",
        ):
            info["tensor_digest"] = {
                k: sha(x.detach().contiguous().reshape(-1).view(torch.uint8).cpu().numpy().tobytes())
                for k, x in y["feats"].items()
                if torch.is_tensor(x)
            }
        result["items"][name] = dict(
            features=info,
            samples=[],
            cuda_rng_at_model=sha(torch.cuda.get_rng_state().cpu().numpy().tobytes()),
            cpu_rng_at_model=sha(torch.get_rng_state().cpu().numpy().tobytes()),
        )
        return y

    obj.pipeline = watch
    if mode in ("strict_reset_forward", "strict_reset_reverse"):
        predictions = {}
        for k in order:
            reset()
            predictions.update(obj.run(inputs=[rf_input(meta, k)]))
    else:
        inputs = [rf_input(meta, k) for k in order]
        predictions = obj.run(inputs=inputs)
    for h in handles:
        h.remove()
    if mode == "base" and capture:
        result["transition"] = save_transition_capture(capture, out)
    assert set(order) == set(predictions)
    for key, batch in predictions.items():
        ref = Chem.MolFromSmiles(meta["ligands"][key]["smiles"])
        item = result["items"][key]
        assert len(batch) == 5
        for q in batch:
            aa = q.atom_array
            idx, names = ligand_view(aa, ref, item["features"]["atom_names"])
            xyz = aa.coord[idx]
            ca = aa.coord[(aa.atom_name == "CA") & (aa.chain_id == "A")]
            assert len(ca) == 164
            obs = geometry(ref, xyz)
            entry = dict(
                sample=int(q.sample_idx),
                xyz_sha256=digest_array(aa.coord),
                ca_sha256=digest_array(ca),
                atoms=array_summary(aa),
                chemistry=obs,
                ptm=q.summary_confidences["ptm"],
                iptm=q.summary_confidences["iptm"],
                ranking_score=q.summary_confidences["ranking_score"],
            )
            np.savez(out / f"{key}_{q.sample_idx}.npz", ca=ca, ligand=xyz)
            if mode == "base":
                q.dump(out, dump_full_confidences=False)
                p = out / f"{key}_seed-{q.seed}_sample-{q.sample_idx}_model.cif"
                entry["export"] = audit_export(p, aa, ref, names)
            item["samples"].append(entry)
        item["samples"].sort(key=lambda x: x["sample"])
        item["best"] = max(item["samples"], key=lambda row: row["ranking_score"])["sample"]
    if mode in ("compiled", "compiled_repeat", "compile_eager"):
        assert (
            native_norms > 0 and sum(isinstance(layer, NativeNorm) for layer in net.modules()) == native_norms
        )
    if mode in ("compiled", "compiled_repeat"):
        result["inductor_graphs"] = int(torch._dynamo.utils.counters["stats"]["unique_graphs"])
        assert result["inductor_graphs"] > 0
    dump(out / "results.json", result)
    print(mode, result["executed"], flush=True)


def audit_export(path, aa, ref=None, names=None):
    import gemmi
    import numpy as np

    b = gemmi.cif.read_file(str(path)).sole_block()
    tokens = b.find(
        "_atom_site.",
        [
            "label_asym_id",
            "label_seq_id",
            "label_comp_id",
            "label_atom_id",
            "auth_seq_id",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
        ],
    )
    sites = Counter((c, i, r, n, j) for c, i, r, n, j, x, y, z in tokens)
    dest = dict(
        duplicate_sites=[list(s) for s, freq in sites.items() if freq > 1],
        n_rows=len(tokens),
        cif_sha256=sha(path.read_bytes()),
    )
    if ref is not None:
        lig = {n: list(map(float, [x, y, z])) for c, i, r, n, j, x, y, z in tokens if r == "L:0"}
        dest["exported_ligand_atoms"] = len(lig)
        if set(lig) == set(names):
            x = np.array([lig[n] for n in names])
            dest["ligand"] = geometry(ref, x)
            idx, _ = ligand_view(aa, ref, names)
            dest["max_export_error_A"] = float(np.max(np.abs(aa.coord[idx] - x)))
    try:
        reread = mpnn_input(path)
        dest["mpnn"] = array_summary(reread)
        if ref is not None:
            idx, _ = ligand_view(reread, ref, names)
            dest["mpnn_ligand"] = geometry(ref, reread.coord[idx])
    except Exception as e:
        dest["readback_error"] = message(e)
    return dest


def live_fixed(work, cache, mode):
    import numpy as np
    import torch
    from rfd3.engine import RFD3Output

    out = work / "rfd3" / mode
    out.mkdir(exist_ok=False, parents=True)
    reset()
    precision = "32-true" if mode == "fp32" else "bf16-mixed"
    obj = engine("rfd3", cache, precision=precision, compile_model=(mode == "compiled"))
    assert next(obj.trainer.state["model"].parameters()).is_cuda
    capture = {}
    handles = learned_transition(obj, "rfd3", capture) if mode in ("base", "repeat") else []
    payload = []
    for key in ["3HTB", "1UBQ"]:
        spec = dict(input=str(work / (key + ".cif")), contig="A1-163" if key == "3HTB" else "A1-76")
        if key == "3HTB":
            spec["ligand"] = "JZ4"
        y = load_fixed(obj, key, spec)
        assert y["feats"]["is_motif_atom_with_fixed_coord"].all()
        assert y["feats"]["is_motif_atom_with_fixed_seq"].all()
        assert np.isfinite(y["atom_array"].coord).all()
        payload.append(y)
    if mode == "reverse":
        payload.reverse()
    result = dict(
        mode=mode,
        seed=SEED,
        precision=precision,
        compiled=obj.compiled_,
        backend=obj.resolved_kernel_backend,
        capacities=obj._batch_capacities(payload),
        order=[y["example_id"] for y in payload],
        items={},
    )
    assert result["capacities"]["batch_capacity"] == len(payload)
    outputs = obj._model_forward_batch(payload)
    for h in handles:
        h.remove()
    if mode == "base" and capture:
        result["transition"] = save_transition_capture(capture, out)
    for y in payload:
        k = y["example_id"]
        input_aa = y["atom_array"]
        r = dict(input=features(y), samples=[])
        for i, pred in enumerate(outputs[k]):
            aa = pred.atom_array
            assert isinstance(pred, RFD3Output) and np.isfinite(aa.coord).all()
            ca = aa.coord[(aa.atom_name == "CA") & (aa.chain_id == "A")].astype(float)
            ref_ca = input_aa.coord[(input_aa.atom_name == "CA") & (input_aa.chain_id == "A")].astype(float)
            rot, bias = rigid(ref_ca, ca)
            lig = aa.coord[aa.res_name == "JZ4"]
            entry = dict(
                sample=i,
                atoms=array_summary(aa),
                xyz_sha256=digest_array(aa.coord),
                fitted_ca_rmsd_A=rms(ref_ca @ rot + bias, ca),
            )
            if k == "3HTB":
                mask = input_aa.res_name == "JZ4"
                ids = list(aa.atom_name[aa.res_name == "JZ4"])
                if len(set(ids)) == len(ids) == 10 and set(ids) == set(input_aa.atom_name[mask]):
                    lig = lig[[ids.index(n) for n in input_aa.atom_name[mask]]]
                    entry["jz4_rmsd_A"] = rms(input_aa.coord[mask] @ rot + bias, lig)
            np.savez(out / f"{k}_{i}.npz", ca=ca, ligand=lig)
            pred.dump(out, verbose=False)
            entry["export"] = audit_export(out / (pred.example_id + ".cif.gz"), aa)
            r["samples"].append(entry)
        assert len(r["samples"]) == 2
        result["items"][k] = r
    if mode == "compiled":
        result["inductor_graphs"] = int(torch._dynamo.utils.counters["stats"]["unique_graphs"])
    dump(out / "results.json", result)
    print("fixed", mode, result["order"], flush=True)


def modified_cif(work, cache):
    """The same partial-coordinate label challenge with explicit polymer membership."""
    import gemmi
    from rf3.utils.inference import InferenceInput

    doc = gemmi.cif.read_file(str(work / "1UBQ.cif"))
    b = doc.sole_block()
    seq = sequence(work / "1UBQ.cif")
    b.set_pair(
        "_entity_poly.pdbx_seq_one_letter_code",
        gemmi.cif.quote(seq[:7] + "(B3L)" + seq[8:19] + "(OMH)" + seq[20:]),
    )
    b.set_pair("_entity_poly.pdbx_seq_one_letter_code_can", gemmi.cif.quote(seq[:7] + "X" + seq[8:]))
    changes = {"8": "B3L", "20": "OMH"}
    for row in b.find("_entity_poly_seq.", ["num", "mon_id"]):
        if row[0] in changes:
            row[1] = changes[row[0]]
    for row in b.find("_pdbx_poly_seq_scheme.", ["seq_id", "mon_id", "pdb_mon_id", "auth_mon_id"]):
        if row[0] in changes:
            for k in (1, 2, 3):
                row[k] = changes[row[0]]
    t = b.find("_atom_site.", ["label_seq_id", "label_comp_id", "auth_comp_id", "label_atom_id", "group_PDB"])
    for j in range(len(t) - 1, -1, -1):
        row = t[j]
        if row[0] not in changes:
            continue
        if row[0] == "8" and row[3] in ("CD1", "CD2"):
            t.remove_row(j)
            continue
        row[1] = row[2] = changes[row[0]]
        row[4] = "HETATM"
    path = work / "ub_partial.cif"
    doc.write_file(str(path))
    result = dict(sha256=sha(path.read_bytes()))
    for name in ("rf3", "rfd3"):
        try:
            obj = engine(name, cache, pipeline_only=True)
            if name == "rf3":
                y = obj.pipeline(InferenceInput.from_cif_path(path).to_pipeline_input())
            else:
                y = load_fixed(obj, "ub", dict(input=str(path), contig="A1-76"))
            result[name] = features(y)
        except Exception as e:
            import traceback

            traceback.print_exc()
            result[name] = message(e)
    dump(work / "modified.json", result)


def compare_outputs(work, name, base, other):
    import numpy as np

    modes = work / name
    comparisons = []
    for k, x in base["items"].items():
        y = other["items"][k]
        rows = []
        for u, v in zip(x["samples"], y["samples"], strict=True):
            assert u["sample"] == v["sample"]
            paths = [modes / r["mode"] / f"{k}_{u['sample']}.npz" for r in (base, other)]
            a, b = [np.load(path) for path in paths]
            c, d = a["ca"].astype(float), b["ca"].astype(float)
            r, t = rigid(c, d)
            row = dict(
                draw=u["sample"],
                exact=u["xyz_sha256"] == v["xyz_sha256"],
                same_atom_order=u["atoms"]["name_order_sha256"] == v["atoms"]["name_order_sha256"],
                ca_rmsd_A=rms(c @ r + t, d),
            )
            if len(a["ligand"]) and a["ligand"].shape == b["ligand"].shape:
                row["ligand_rmsd_A"] = rms(a["ligand"] @ r + t, b["ligand"])
            if "chemistry" in u:
                row["stereo_disagrees"] = u["chemistry"]["observed"] != v["chemistry"]["observed"]
            rows.append(row)
        item = dict(key=k, draws=rows)
        if name == "rf3":
            item.update(
                same_rng=x["cuda_rng_at_model"] == y["cuda_rng_at_model"],
                same_cpu_rng=x["cpu_rng_at_model"] == y["cpu_rng_at_model"],
                same_feature_tensors=(
                    x["features"]["tensor_digest"] == y["features"]["tensor_digest"]
                    if "tensor_digest" in x["features"] and "tensor_digest" in y["features"]
                    else None
                ),
                same_rank_zero=x["best"] == y["best"],
                same_ref_pos=x["features"]["ref_pos"]["xyz_A"] == y["features"]["ref_pos"]["xyz_A"],
            )
        comparisons.append(item)
    return comparisons


def run_summary(name, run):
    rows = [x for case in run["items"].values() for x in case["samples"]]
    result = dict(
        n=len(rows),
        duplicate_names=sum(bool(r["atoms"]["duplicate_sites"]) for r in rows),
        nonfinite=sum(r["atoms"]["nonfinite_xyz"] > 0 for r in rows),
    )
    exported = [r["export"] for r in rows if "export" in r]
    if exported:
        result["exported"] = dict(
            n=len(exported),
            duplicate_sites=sum(bool(x["duplicate_sites"]) for x in exported),
            read_errors=sum("readback_error" in x for x in exported),
        )
    if name == "rf3":
        result["stereo_errors"] = sum(r["chemistry"]["stereo_error"] for r in rows)
        result["inversions"] = sum(
            any(y is not None and x != y for x, y in r["chemistry"]["changes"].values()) for r in rows
        )
        result["unresolved"] = sum(
            any(y is None for x, y in r["chemistry"]["changes"].values()) for r in rows
        )
        result["selected_errors"] = sum(
            v["samples"][v["best"]]["chemistry"]["stereo_error"] for v in run["items"].values()
        )
        if exported:
            result["exported"]["same_cif_stereo"] = sum(
                "ligand" in r["export"] and r["chemistry"]["observed"] == r["export"]["ligand"]["observed"]
                for r in rows
            )
            result["exported"]["same_mpnn_stereo"] = sum(
                "mpnn_ligand" in r["export"]
                and r["chemistry"]["observed"] == r["export"]["mpnn_ligand"]["observed"]
                for r in rows
            )
        result["phosphorus_errors"] = sum(
            any(k.startswith("P") for k in r["chemistry"]["changes"]) for r in rows
        )
        result["alkene_or_imine_errors"] = sum(
            any(k.startswith("bond") for k in r["chemistry"]["changes"]) for r in rows
        )
        result["over_bond_bound_025"] = sum(r["chemistry"]["max_bond_excess_A"] > 0.25 for r in rows)
        result["per_molecule"] = {
            k: dict(
                stereo_errors=sum(s["chemistry"]["stereo_error"] for s in x["samples"]),
                selected_error=x["samples"][x["best"]]["chemistry"]["stereo_error"],
            )
            for k, x in run["items"].items()
        }
    else:
        result["jz4_present"] = sum("jz4_rmsd_A" in r for r in rows)
        result["max_fitted_ca_rmsd_A"] = max(r["fitted_ca_rmsd_A"] for r in rows)
    return result


def comparison_summary(rows):
    all_rows = [d for case in rows for d in case["draws"]]
    rmsds = [d["ligand_rmsd_A"] for d in all_rows if "ligand_rmsd_A" in d]
    return dict(
        n=len(all_rows),
        exact=sum(d["exact"] for d in all_rows),
        changed_winner=sum(not r["same_rank_zero"] for r in rows) if "same_rank_zero" in rows[0] else None,
        ligand_over_2A=sum(x > 2 for x in rmsds),
        median_ca_rmsd_A=stats.median(d["ca_rmsd_A"] for d in all_rows),
        max_ca_rmsd_A=max(d["ca_rmsd_A"] for d in all_rows),
        n_ligand=len(rmsds),
        median_ligand_rmsd_A=stats.median(rmsds) if rmsds else None,
        max_ligand_rmsd_A=max(rmsds) if rmsds else None,
        stereo_disagreements=sum(d["stereo_disagrees"] for d in all_rows)
        if "stereo_disagrees" in all_rows[0]
        else None,
    )


# Independent interpreter per fixture. No exception handler and no post-selection assertion in the child.
READER = """
import json, sys
from rfd3.inference.input_parsing import DesignInputSpecification
spec = DesignInputSpecification.safe_init(input=sys.argv[1],contig=sys.argv[2],cif_parser_args={})
aa = spec.to_pipeline_input(example_id="window")["atom_array"]
print("OBSERVED "+json.dumps(aa.res_name[aa.atom_name=="CA"].tolist()))
"""


def isolated(work):
    import subprocess
    import sys
    from concurrent.futures import ThreadPoolExecutor

    numbers = read(work / "numbering.json")

    def one(job):
        pdb, ext = job
        key = pdb + "." + ext
        file = work / key
        reference = numbers[pdb]
        assert sha(file.read_bytes()) == reference["files"][ext]["sha256"]
        p = subprocess.run(
            [sys.executable, "-B", "-c", READER, str(file), reference["contig"]],
            text=True,
            capture_output=True,
            check=False,
            timeout=240,
        )
        lines = [s[9:] for s in p.stdout.splitlines() if s.startswith("OBSERVED ")]
        expected = reference["outputs"][ext]
        if p.returncode == 0:
            assert len(lines) == 1 and json.loads(lines[0]) == expected["names"]
        else:
            assert not lines and expected["exception"] in p.stderr, (key, p.returncode, p.stderr[-300:])
        print(key, p.returncode, flush=True)
        return key, dict(
            returncode=p.returncode,
            observed=json.loads(lines[0]) if lines else None,
            diagnostic_sha256=sha(p.stderr),
            stdout_sha256=sha(p.stdout),
            namespace_diagnostic=bool(re.search(r"auth_seq_id|label_seq_id", p.stderr, re.I)),
        )

    jobs = [(pdb, ext) for pdb in COGNATE for ext in ("pdb", "cif")]
    with ThreadPoolExecutor(max_workers=2) as pool:
        data = dict(pool.map(one, jobs))
    dump(work / "isolated.json", dict(child_sha256=sha(READER), calls=data))


def fixed_reference(work, cache):
    """Match full coordinate arrays to the pre-forward, centered input by atom identity."""
    import gemmi
    import numpy as np
    import torch

    base = work / "rfd3"
    rd = engine("rfd3", cache, pipeline_only=True)
    records = {}
    for key in ("3HTB", "1UBQ"):
        spec = dict(input=str(work / (key + ".cif")), contig="A1-163" if key == "3HTB" else "A1-76")
        if key == "3HTB":
            spec["ligand"] = "JZ4"
        data = load_fixed(rd, key, spec)
        aa = data["atom_array"]
        raw = aa.coord.astype(np.float32)
        assert np.array_equal(raw, data["feats"]["motif_pos"].cpu().numpy())
        rounded = torch.from_numpy(raw).bfloat16().float().numpy()
        shift = np.linalg.norm(rounded - raw, axis=1)
        i, j = aa.bonds.as_array()[:, :2].T

        def lengths(x, i=i, j=j):
            return np.linalg.norm(x[i] - x[j], axis=1)

        # Restore real side-chain names from the same gt_atom_name annotation used at output.
        names = [(str(a.chain_id), int(a.res_id), str(a.res_name), str(a.gt_atom_name)) for a in aa]
        indices = {k: i for i, k in enumerate(names)}
        assert len(indices) == len(aa)
        worst = int(np.argmax(abs(lengths(raw) - lengths(rounded))))
        entry = dict(
            n=len(aa),
            worst_bond=dict(
                first=names[int(i[worst])],
                second=names[int(j[worst])],
                input_A=float(lengths(raw)[worst]),
                rounded_A=float(lengths(rounded)[worst]),
            ),
            rounded_changed_components=int((raw != rounded).sum()),
            max_round_displacement_A=float(shift.max()),
            rms_round_displacement_A=rms(raw, rounded),
            max_round_bond_length_change_A=float(np.max(abs(lengths(raw) - lengths(rounded)))),
            comparisons={},
        )
        for p in sorted(base.glob("*/results.json")):
            if p.parent.name.startswith("_"):
                continue
            item = read(p)["items"][key]
            comparisons = []
            for row in item["samples"]:
                f = p.parent / f"{key}_model_{row['sample']}.cif.gz"
                b = gemmi.cif.read_file(str(f)).sole_block()
                table = b.find(
                    "_atom_site.",
                    [
                        "auth_asym_id",
                        "auth_seq_id",
                        "label_comp_id",
                        "label_atom_id",
                        "Cartn_x",
                        "Cartn_y",
                        "Cartn_z",
                    ],
                )
                ids = [(ch, int(jj), res, atom) for ch, jj, res, atom, *xyz in table]
                if set(ids) != set(names):
                    print(
                        key,
                        "site mismatches",
                        list(set(names) - set(ids))[:4],
                        list(set(ids) - set(names))[:4],
                    )
                assert len(ids) == len(names) and set(ids) == set(names)
                order = [indices[id_] for id_ in ids]
                x = np.array([list(map(float, r[4:])) for r in map(list, table)])
                h1, h2 = digest_array(raw[order]), digest_array(rounded[order])
                mpnn_check = None
                if key == "3HTB":
                    readback = mpnn_input(f)
                    jz = readback[(readback.res_name == "JZ4") & ~np.isin(readback.element, ["H", "D"])]
                    original = {s[-1]: xyz for s, xyz in zip(ids, x, strict=True) if s[2] == "JZ4"}
                    assert len(original) == len(jz) == 10 and set(jz.atom_name) == set(original)
                    mpnn_check = dict(
                        n=len(jz),
                        names=list(map(str, jz.atom_name)),
                        max_change_from_cif_A=float(
                            np.abs(jz.coord - np.array([original[n] for n in jz.atom_name])).max()
                        ),
                    )
                comparisons.append(
                    dict(
                        draw=row["sample"],
                        raw_sha256=h1,
                        rounded_sha256=h2,
                        mpnn_jz4_heavy=mpnn_check,
                        exact_input=h1 == row["xyz_sha256"],
                        exact_rounded=h2 == row["xyz_sha256"],
                        cif_max_abs_vs_input_A=float(np.max(abs(x - raw[order]))),
                        cif_max_abs_vs_rounded_A=float(np.max(abs(x - rounded[order]))),
                    )
                )
            entry["comparisons"][p.parent.name] = comparisons
        records[key] = entry
        print(
            "MATCH",
            key,
            entry["n"],
            {k: (v[0]["exact_input"], v[0]["exact_rounded"]) for k, v in entry["comparisons"].items()},
        )
    dump(work / "fixed_reference.json", records)


def geometric_control(data):
    """Independent sign checks, with neighbors ordered by input atom index."""
    from rdkit import Chem
    import numpy as np

    result = {}
    for key, m in data["assets"]["ligands"].items():
        ref = Chem.MolFromSmiles(m["smiles"])
        scan = data["rf3"]["runs"]["base"]["items"][key]
        coordinates = [np.array(scan["features"]["ref_pos"]["xyz_A"])]
        coordinates.extend(np.array(row["chemistry"]["xyz_A"]) for row in scan["samples"])
        records = {}
        for site in m["labels"]:
            if site.startswith("bond"):
                bond = ref.GetBondWithIdx(int(site[4:]))
                i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                u = min(a.GetIdx() for a in ref.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() != j)
                v = min(a.GetIdx() for a in ref.GetAtomWithIdx(j).GetNeighbors() if a.GetIdx() != i)
                atoms = [u, i, j, v]
                values = []
                for x in coordinates:
                    axis = x[j] - x[i]
                    normal1 = np.cross(x[u] - x[i], axis)
                    normal2 = np.cross(x[v] - x[j], axis)
                    values.append(
                        float(normal1 @ normal2 / (np.linalg.norm(normal1) * np.linalg.norm(normal2)))
                    )
                kind = "dihedral cosine"
            else:
                i = int(site[1:])
                nn = sorted(v.GetIdx() for v in ref.GetAtomWithIdx(i).GetNeighbors())
                assert len(nn) in (3, 4)
                anchor = i if len(nn) == 3 else nn[3]
                atoms = nn[:3] + [anchor]
                values = [float(np.linalg.det(x[nn[:3]] - x[anchor])) for x in coordinates]
                kind = "ordered triple product (A^3)"
            xyz = values[1:]
            records[site] = dict(
                atoms=atoms,
                measure=kind,
                reference=values[0],
                draws=xyz,
                sign_flip=[v * values[0] < 0 for v in xyz],
            )
        result[key] = records
    return result


def report(work, out):
    result = {
        k: read(work / (k + ".json"))
        for k in ["assets", "parser", "interop", "modified", "numbering", "isolated"]
    }
    import gemmi

    source_records = {}
    for pdb in ("3HTB", "1UBQ"):
        block = gemmi.cif.read_file(str(work / (pdb + ".cif"))).sole_block()
        raw = block.find("_atom_site.", ["group_PDB", "label_comp_id", "type_symbol", "label_alt_id"])
        hetero = Counter(
            r for group, r, element, alt in raw if group == "HETATM" and element != "H" and alt in (".", "A")
        )
        source_records[pdb] = dict(
            heavy_hetatm=dict(hetero), sequence_length=len(result["assets"]["sequences"][pdb])
        )
    result["source_inventory"] = source_records
    windows = result["numbering"]
    result["numbering_summary"] = dict(
        structures=len(windows),
        matched_input_CA=sum(r["verified_CA"] for r in windows.values()),
        both_formats_returned=[
            p for p, r in windows.items() if all("names" in r["outputs"][k] for k in ("pdb", "cif"))
        ],
        author_label_split=[
            p
            for p, r in windows.items()
            if r["outputs"]["pdb"]["matches"] == ["author"] and r["outputs"]["cif"]["matches"] == ["label"]
        ],
        explicit_failures=[
            p for p, r in windows.items() if any("exception" in r["outputs"][k] for k in ("pdb", "cif"))
        ],
        author_recovered=[
            p
            for p, r in windows.items()
            if any(r["outputs"][k]["matches"] == ["author"] for k in r["outputs"] if k.startswith("cif_"))
        ],
    )
    result["protocol"] = dict(
        numbering="Earliest positive 16-CA window resolved under both label and author indices, or first author window if disjoint. Compare chain A sequences and all internal pair distances. Mapped CIF translates intended author positions before selection.",
        modifications="1UBQ LEU8 and SER20 labels replaced by B3L and OMH. Partial-coordinate PDB and CIF remove CD1 and CD2 at site 8. CIF explicitly declares polymer membership. Separate sequence-only control.",
        cross_format="3HTB observed heavy atoms plus a SMILES conformer test data transfer only. No binding labels or design intent.",
        features="RF3 chiral_centers are explicit feature rows. Reference positions may retain information even if no row is present.",
        rf3="Six independent SMILES with the 3HTB entity sequence, no MSA or template. Five samples, 10 recycles and 50 steps. New process per mode. Fixed seed 42.",
        rf3_controls="Base has an activation hook; repeat and reverse omit that hook. Use plain_a versus plain_b for two equivalent fresh-process runs without the activation hook. strict modes use deterministic algorithms and CUBLAS_WORKSPACE_CONFIG=:4096:8. Strict reset modes reseed and call the engine separately per input. FP32 and reference_bf16 both disable cuEquivariance and forced bfloat16 casts. They use the same deterministic settings. RF3 compilation covers Transition.forward in the live model, with the native PyTorch LayerNorm fallback directly bound in compile_eager and compiled. No whole-model compilation claim.",
        rfd3="3HTB and 1UBQ, all included atoms and sequences fixed, 2 draws per example. Padded forward with no new residues.",
        comparisons="Raw draw order, no rank matching. Proper CA fit then same-name heavy ligand RMSD. Exact means all ordered coordinate bytes as float32.",
        numeric="One active learned Transition per network. Input gradients only. First 76 or 164 captured rows. Zero-pad to 192, zero upstream gradients on padded positions. Fullgraph Inductor test, not end-to-end gradients.",
        exceptions="Captured explicitly per input. Partial-coordinate PDB failed in RF3 on the residue-name multiset check and in RFD3 while resolving A8. These are visible failures.",
    )
    for name in ("rf3", "rfd3"):
        base = work / name
        runs = {
            p.parent.name: read(p) for p in base.glob("*/results.json") if not p.parent.name.startswith("_")
        }
        details = dict(
            runs=runs, summaries={mode: run_summary(name, x) for mode, x in runs.items()}, contrasts={}
        )
        for k, r in runs.items():
            if k == "base":
                continue
            comparisons = compare_outputs(work, name, runs["base"], r)
            details["contrasts"][k] = dict(pairs=comparisons, summary=comparison_summary(comparisons))
        details["paired_controls"] = []
        for left, right in [
            ("plain_a", "plain_b"),
            ("plain_a", "reverse"),
            ("strict_a", "strict_b"),
            ("strict_a", "strict_reverse"),
            ("strict_reset_forward", "strict_reset_reverse"),
            ("reference_bf16", "fp32"),
            ("strict_a", "compiled"),
            ("strict_a", "compile_eager"),
            ("compile_eager", "compiled"),
            ("compiled", "compiled_repeat"),
        ]:
            if left in runs and right in runs:
                comparisons = compare_outputs(work, name, runs[left], runs[right])
                details["paired_controls"].append(
                    dict(left=left, right=right, pairs=comparisons, summary=comparison_summary(comparisons))
                )
        if (base / "numeric.json").exists():
            details["numeric"] = read(base / "numeric.json")
        result[name] = details
    result["sign_control"] = geometric_control(result)
    result["fixed_reference"] = read(work / "fixed_reference.json")
    result["diagnostics"] = {}
    # Optional raw logs from runs that failed before predictions. Only bounded
    # public exception labels and digests are included in the portable record.
    for mode, filename, text, where in (
        (
            "stock_fp32",
            "fp32_stock.log",
            "AssertionError: cuEquivariance requires bfloat16 inputs for optimal performance",
            "triangle multiplication",
        ),
        (
            "stock_compile",
            "compile_stock.log",
            "torch._dynamo.exc.Unsupported: torch.* op returned non-Tensor",
            "LayerNorm device-name dispatch",
        ),
        (
            "single_capacity_probe",
            "rfd3_capacity_one.log",
            "ValueError: Padding capacity cannot truncate an example",
            "two inputs in one configured slot",
        ),
    ):
        path = work / "logs" / filename
        if path.exists():
            raw = path.read_bytes()
            assert text in raw.decode(errors="replace")
            result["diagnostics"][mode] = dict(
                stage=where, exception=text, log_sha256=sha(raw), visible_failure=True
            )
    result["protocol"]["grid"] = (
        "Rebuild centered fixed inputs. Match by chain, residue, component and gt_atom_name to the output site order. Compare float32 hashes against both raw and BF16-rounded controls before CIF rounding."
    )
    result["protocol"]["precision"] = (
        "Trainer precision 32-true is a requested mode. Never infer the dtype of every intermediate from it. RFD3 also reports a mixed input/weight dtype in RMSNorm."
    )
    result["protocol"]["compiler"] = (
        "RFD3 uses the built-in padded diffusion compiler, fixed torch kernel backend, two examples and two draws. CUDA graph capture off. RF3 compiles just Transition.forward under deterministic algorithms."
    )
    result["protocol"]["controls"] = (
        "Strict means torch.use_deterministic_algorithms(True) and CUBLAS_WORKSPACE_CONFIG=:4096:8. Comparisons use ordered raw draws. Reseeding uses Python, NumPy and PyTorch."
    )
    out.mkdir(parents=True, exist_ok=True)
    dump(out / OUTPUT, result)
    verify(out)


def verify(out):
    data = read(out / OUTPUT)
    a = data["assets"]
    for name, (_, size, digest) in WEIGHTS.items():
        w = a["checkpoints"][name]
        assert (
            w["head_status"] == 200
            and w["verified_bytes"] == w["content_length"] == size
            and w["sha256"] == digest
        )
    assert set(a["ligands"]) == set(DRUGS)
    assert all(len(v["sha256"]) == 64 and v["url"].startswith("https://") for v in a["sources"].values())
    assert set(data["numbering"]) == set(COGNATE)
    assert data["isolated"]["child_sha256"] == sha(READER)
    for pdb in COGNATE:
        for kind in ("pdb", "cif"):
            child = data["isolated"]["calls"][pdb + "." + kind]
            full = data["numbering"][pdb]["outputs"][kind]
            assert (child["returncode"] == 0) == ("names" in full)
            assert child["observed"] == full.get("names")
    for v in data["numbering"].values():
        assert set(v["outputs"]) >= {"cif", "pdb", "cif_mapped"} and all(
            len(s) == 16 for s in v["expected_residues"].values()
        )
        for obs in v["outputs"].values():
            if "exception" in obs:
                assert not obs["matches"]
                continue
            assert obs["returned_ca"] == len(obs["names"])
            assert obs["matches"] == [
                n
                for n, s in v["expected_residues"].items()
                if s == obs["names"] and obs["max_abs_ca_distance_error_A"][n] < 0.001
            ]
    for fixture, reference in data["fixed_reference"].items():
        assert set(reference["comparisons"]) == set(data["rfd3"]["runs"])
        for mode, rows in reference["comparisons"].items():
            runs = data["rfd3"]["runs"][mode]["items"][fixture]["samples"]
            for q, s in zip(rows, runs, strict=True):
                assert q["exact_input"] == (q["raw_sha256"] == s["xyz_sha256"])
                assert q["exact_rounded"] == (q["rounded_sha256"] == s["xyz_sha256"])
    for k, sites in data["sign_control"].items():
        assert set(sites) == set(a["ligands"][k]["labels"])
        for site in sites.values():
            assert site["sign_flip"] == [v * site["reference"] < 0 for v in site["draws"]]
    for name in WEIGHTS:
        block = data[name]
        assert {"base", "repeat", "reverse", "fp32", "compiled"} <= set(block["runs"])
        if name == "rf3":
            assert {"reference_bf16", "compile_eager", "compiled_repeat"} <= set(block["runs"])
            assert {
                "plain_a",
                "plain_b",
                "strict_a",
                "strict_b",
                "strict_reverse",
                "strict_reset_forward",
                "strict_reset_reverse",
            } <= set(block["runs"])
        for mode, r in block["runs"].items():
            assert r["mode"] == mode and r["seed"] == SEED
            assert block["summaries"][mode] == run_summary(name, r)
            expected = set(DRUGS) if name == "rf3" else {"3HTB", "1UBQ"}
            assert set(r["items"]) == expected
            for key, item in r["items"].items():
                assert len(item["samples"]) == (5 if name == "rf3" else 2)
                if name == "rf3":
                    ref = a["ligands"][key]["labels"]
                    for s in item["samples"]:
                        geo = s["chemistry"]
                        changes = {
                            k: [v, geo["observed"].get(k)]
                            for k, v in ref.items()
                            if geo["observed"].get(k) != v
                        }
                        assert changes == geo["changes"] and geo["stereo_error"] == bool(changes)
                else:
                    f = item["input"]
                    assert (
                        f["atoms"]["n"]
                        == f["is_motif_atom_with_fixed_coord"]
                        == f["is_motif_atom_with_fixed_seq"]
                    )
            if mode == "base":
                continue
            c = block["contrasts"][mode]
            assert comparison_summary(c["pairs"]) == c["summary"]
            for case in c["pairs"]:
                base = block["runs"]["base"]["items"][case["key"]]
                other = r["items"][case["key"]]
                for i, v in enumerate(case["draws"]):
                    assert v["exact"] == (
                        base["samples"][i]["xyz_sha256"] == other["samples"][i]["xyz_sha256"]
                    )
        for pair in block["paired_controls"]:
            assert pair["summary"] == comparison_summary(pair["pairs"])
            for k in pair["pairs"]:
                u, v = [block["runs"][pair[tag]]["items"][k["key"]] for tag in ("left", "right")]
                assert all(
                    r["exact"] == (s["xyz_sha256"] == t["xyz_sha256"])
                    for r, s, t in zip(k["draws"], u["samples"], v["samples"], strict=True)
                )
        assert len(block["numeric"]["cases"]) == 16
    print(
        "Verified checkpoint sizes and hashes, numbering controls, fixed masks, stereo labels and comparisons."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "stage",
        choices=[
            "assets",
            "parse",
            "interop",
            "numbering",
            "reader",
            "isolated",
            "grid",
            "modified",
            "rf3",
            "rfd3",
            "numeric",
            "report",
            "verify",
        ],
    )
    p.add_argument("work", type=Path)
    p.add_argument("--cache", type=Path, default=os.getenv("FOUNDRY_CHECKPOINT_DIRS"))
    p.add_argument("--download", action="store_true")
    p.add_argument(
        "--mode",
        choices=[
            "base",
            "repeat",
            "plain_a",
            "plain_b",
            "strict_a",
            "strict_b",
            "strict_reverse",
            "reverse",
            "stock_fp32",
            "stock_compile",
            "compiled_repeat",
            "compile_eager",
            "reference_bf16",
            "strict_reset_forward",
            "strict_reset_reverse",
            "fp32",
            "compiled",
        ],
    )
    p.add_argument("--model", choices=["rf3", "rfd3"])
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    work = a.work.resolve()
    if a.stage == "verify":
        return verify(work)
    if a.stage == "report":
        return report(work, a.out or work)
    if a.stage == "numeric":
        return transition_test(work, a.model)
    if a.stage == "assets":
        return assets(work, a.cache, a.download)
    if a.stage == "grid":
        return fixed_reference(work, a.cache)
    if a.stage == "reader":
        return natural_numbering(work, None, reader_only=True)
    if a.stage == "isolated":
        return isolated(work)
    if a.stage in ("rf3", "rfd3"):
        assert a.mode and len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) == 1
        return (live_rf3 if a.stage == "rf3" else live_fixed)(work, a.cache, a.mode)
    return {
        "parse": parser_suite,
        "interop": interop,
        "numbering": natural_numbering,
        "modified": modified_cif,
    }[a.stage](work, a.cache)


if __name__ == "__main__":
    main()
