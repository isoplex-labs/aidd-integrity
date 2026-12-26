#!/usr/bin/env python3
"""Embargoed. GNINA on the frozen LIT-PCBA and FDA fixtures and 12 potency pairs.
The offline verifier is standard-library only. Replay instructions in the W11 README.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics as st
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version

SEED = 12011
TARGETS = ("TP53", "MTORC1", "PKM2")
ROUTES = ("template", "pdbqt", "pdb", "obabel")
FIELDS = ("CNNscore", "CNNaffinity", "Affinity")
GNINA_SHA = "3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172"
DATA = "w11_gnina_litpcba_audit.json"
TABLE = "w11_gnina_seam_table.csv"
FROZEN = "w11_gnina_frozen_poses.json.gz"
LIT = "codex_w8/w8_litpcba_vs_enrichment.json"
W7 = "codex_w7/w7_mdanalysis_prolif_seams.json"
W2 = "codex_w2/w2_3htb_inputs.json"
PANEL = "codex_w2/w2_panel.csv"
CHEM = "codex_w2/w2_chem_seams_50drugs.json"
CHIRAL = "codex_w8/w8_cognate_chiral_pairs.csv"


def dumps(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha(x):
    return hashlib.sha256(x if isinstance(x, bytes) else x.encode()).hexdigest()


def stable(x):
    return sha(dumps(x))


def digest(path):
    with Path(path).open("rb") as f:
        return (
            hashlib.file_digest(f, "sha256").hexdigest()
            if hasattr(hashlib, "file_digest")
            else sha(f.read())
        )


def read(p):
    return json.loads(Path(p).read_bytes())


def write(p, x):
    p = Path(p)
    p.parent.mkdir(exist_ok=True, parents=True)
    q = p.with_suffix(".tmp")
    q.write_text(dumps(x) + "\n")
    q.replace(p)


def lines(p):
    with Path(p).open(newline="") as f:
        return list(csv.DictReader(f))


def first(q):
    # vina_split equivalent for one MODEL. Preserve every atom and torsion record.
    return "".join(
        l
        for l in q.split("ENDMDL", 1)[0].splitlines(keepends=True)
        if not l.startswith("MODEL")
    )


def command(cmd, cwd, threads=1):
    env = {
        **os.environ,
        "OMP_NUM_THREADS": str(threads),
        "MKL_NUM_THREADS": str(threads),
        "OPENBLAS_NUM_THREADS": str(threads),
    }
    t = time.perf_counter_ns()
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True)
    log = r.stdout.decode(errors="replace") + "\n" + r.stderr.decode(errors="replace")
    return dict(
        exit_code=r.returncode,
        wall_ns=time.perf_counter_ns() - t,
        stdout_sha256=sha(r.stdout),
        stderr_sha256=sha(r.stderr),
    ), log


def restore(q):
    from meeko import RDKitMolCreate, PDBQTMolecule

    (m,) = RDKitMolCreate.from_pdbqt_mol(
        PDBQTMolecule(q, skip_typing=True, poses_to_read=1)
    )
    assert m is not None
    return m


def prep_smi(s):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    m = Chem.AddHs(Chem.MolFromSmiles(s))
    p = AllChem.ETKDGv3()
    p.randomSeed = SEED
    p.numThreads = 1
    p.useRandomCoords = True
    assert AllChem.EmbedMolecule(m, p) == 0
    if AllChem.MMFFHasAllMoleculeParams(m):
        rc = AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94s", maxIters=1500)
    else:
        rc = AllChem.UFFOptimizeMolecule(m, maxIters=1500)
    (setup,) = MoleculePreparation().prepare(Chem.Mol(m))
    q, ok, msg = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    assert ok, msg
    return q, int(rc)


def receptor_job(job):
    import gemmi, numpy as np

    w, cifdir, v = job
    p = v["pdb"]
    path = cifdir / (p + ".cif")
    d = w / "dock" / p
    d.mkdir(exist_ok=True, parents=True)
    assert digest(path) == v["pdb_sha256"]
    b = gemmi.cif.read_file(str(path)).sole_block()
    assert b.find_value("_entry.id") == p and v["auth_chain"] == "A"
    lig = []
    atoms = []
    for group, c, seq, an, res, ele, alt, x, y, z, model, ic in b.find(
        "_atom_site.",
        "group_PDB auth_asym_id auth_seq_id auth_atom_id auth_comp_id type_symbol label_alt_id Cartn_x Cartn_y Cartn_z pdbx_PDB_model_num pdbx_PDB_ins_code".split(),
    ):
        if c != "A" or model != "1" or alt not in (".", "A") or ele in ("H", "D"):
            continue
        xyz = [float(x), float(y), float(z)]
        if group == "ATOM":
            name = an if len(an) == 4 else " " + an
            pos = f"{int(seq):4d}" + (" " if ic in "?." else ic)
            line = (
                f"ATOM  {len(atoms) + 1:5d} {name:4s} {res:>3s} A{pos}   "
                + "".join(f"{q:8.3f}" for q in xyz)
                + f"  1.00  0.00          {ele:>2s}"
            )
            atoms.append((line, xyz, pos))
        elif res == v["ccd"]:
            lig.append(xyz)
    assert len(lig) > 10
    dist = np.linalg.norm(
        np.array([a[1] for a in atoms])[:, None, :] - np.array(lig)[None, :, :], axis=-1
    ).min(1)
    center = np.mean(lig, 0).round(6).tolist()
    raw = "\n".join([a[0] for a in atoms] + ["END", ""])
    (d / "A.pdb").write_text(raw)
    mk = Path(sys.executable).with_name("mk_prepare_receptor.py")
    calls = []
    for opts in ([], ["-x"]):
        call, log = command(
            [sys.executable, str(mk), "--read_pdb", "A.pdb", "-o", "rec", "-p", *opts],
            d,
        )
        (d / f"prep{len(calls)}.log").write_text(log)
        calls.append({**call, "args": opts})
        if call["exit_code"] == 0:
            break
    assert not call["exit_code"], p
    rec = (d / "rec.pdbqt").read_text()
    got = {l[22:27] for l in rec.splitlines() if l.startswith("ATOM")}
    removed = sorted({a[2] for a in atoms} - got)
    nearest = min(
        [float(dist[i]) for i, a in enumerate(atoms) if a[2] in removed], default=None
    )
    meta = dict(
        pdb=p,
        ccd=v["ccd"],
        cif_sha256=digest(path),
        chain_sha256=sha(raw),
        receptor_sha256=sha(rec),
        center=center,
        ligand_heavy_atoms=len(lig),
        contact_residues=len({a[2] for i, a in enumerate(atoms) if dist[i] < 5}),
        omitted_auth_residues=[r.strip() for r in removed],
        closest_omitted_A=nearest,
        calls=calls,
    )
    write(d / "receptor.json", meta)
    return meta


def dock_job(job):
    from vina import Vina
    from rdkit import Chem

    w, t, k, s, center, size, threads = job
    d = w / "dock" / t
    dest = d / (k + ".json")
    if dest.exists():
        obj = read(dest)
        assert obj["smiles"] == s and obj["pose_sha256"] == digest(d / (k + ".pdbqt"))
        return obj
    q, opt = prep_smi(s)
    v = Vina(sf_name="vina", cpu=threads, seed=SEED, verbosity=0)
    v.set_receptor(str(d / "rec.pdbqt"))
    v.set_ligand_from_string(q)
    v.compute_vina_maps(center=center, box_size=[size] * 3, spacing=0.375)
    v.dock(exhaustiveness=4, n_poses=5)
    qt = v.poses(n_poses=1)
    assert qt.startswith("MODEL")
    m = restore(qt)
    exp = Chem.MolFromSmiles(s)
    assert Chem.MolToInchiKey(m) == Chem.MolToInchiKey(exp)
    assert Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.MolToSmiles(exp)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    coord = Chem.MolToSmiles(Chem.RemoveHs(m))
    (d / (k + ".pdbqt")).write_text(qt)
    out = dict(
        key=k,
        smiles=s,
        center=center,
        box_A=size,
        cpu=threads,
        opt_status=opt,
        input_sha256=sha(q),
        pose_sha256=sha(qt),
        score=float(v.energies(n_poses=1)[0, 0]),
        coordinate_smiles=coord,
        coordinate_match=coord == Chem.MolToSmiles(exp),
    )
    write(dest, out)
    return out


# The three difficult macrocycle preparations failed a supplemental redocking run.
# Their original W7 parents already encode the complete, specified W2 stereographs.
REUSE_W7 = (5284616, 445643, 135398735)


def reuse_w7(w, e):
    from rdkit import Chem

    d = w / "dock" / "3HTB"
    panel = {int(x["cid"]): x for x in read(e / CHEM)["drugs"]}
    for row in read(e / W7)["complexes"]:
        if row["group"] != "parent" or int(row["cid"]) not in REUSE_W7:
            continue
        k = "matched_" + str(row["cid"])
        pose = row["pose_pdbqt"]
        src = row["source"]
        assert sha(pose) == src["pose_sha256"]
        smi = panel[int(row["cid"])]["challenge"]["reference_smiles"]
        m = restore(pose)
        canon = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
        assert canon == Chem.MolToSmiles(Chem.RemoveHs(m))
        coord = coord_label(m)
        (d / (k + ".pdbqt")).write_text(pose)
        write(
            d / (k + ".json"),
            dict(
                key=k,
                origin="W7_parent",
                smiles=smi,
                input_sha256=src["input_sha256"],
                pose_sha256=sha(pose),
                score=src["score_kcal_mol"],
                coordinate_smiles=coord,
                coordinate_match=coord == canon,
            ),
        )


def dock(args):
    w = args.work
    e = args.evidence
    crystal = lines(e / CHIRAL)
    x = read(e / W2)
    d = w / "dock" / "3HTB"
    d.mkdir(parents=True, exist_ok=True)
    (d / "rec.pdbqt").write_text(x["files"]["receptor.pdbqt"])
    assert digest(d / "rec.pdbqt") == x["manifest"]["receptor_sha256"]
    reuse_w7(w, e)
    jobs = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for v, r in zip(
            crystal, pool.map(receptor_job, [(w, args.cifdir, v) for v in crystal])
        ):
            print(
                r["pdb"],
                r["ligand_heavy_atoms"],
                r["closest_omitted_A"],
                len(r["calls"]),
                flush=True,
            )
            for k in ["e", "d"]:
                jobs.append((w, v["pdb"], k, v[k + "_smiles"], r["center"], 26, 1))
        ids = {
            int(c["cid"])
            for c in read(e / W7)["complexes"]
            if c["group"] == "stereo_control"
        }
        for r in read(e / CHEM)["drugs"]:
            if int(r["cid"]) not in ids:
                continue
            jobs.append(
                (
                    w,
                    "3HTB",
                    "matched_" + str(r["cid"]),
                    r["challenge"]["reference_smiles"],
                    x["manifest"]["box_center_A"],
                    20,
                    2,
                )
            )
        assert len(jobs) == 66
        for j, r in zip(jobs, pool.map(dock_job, jobs)):
            print(j[1], r["key"], r["score"], r["coordinate_match"], flush=True)


LABEL_CHECK = "w11_litpcba_label_check.json"


def label_sources(e, archive=None):
    """Regenerate the six selected line/SID/graph digests from W8 or the publisher's archive."""
    source = read(e / LIT)
    info = source["archive"]
    raw = {}
    if archive is not None:
        import tarfile
        from rdkit import Chem

        assert (
            archive.stat().st_size == info["bytes"]
            and digest(archive) == info["sha256"]
        )
        with tarfile.open(archive) as tf:
            for t in TARGETS:
                for group in ("actives", "inactives"):
                    member = f"{t}/{group}.smi"
                    raw[member] = tf.extractfile(member).read()
    reports = {}
    for t in TARGETS:
        manifest = source["targets"][t]["manifest"]
        assert not manifest["input_counts"]["conflicts"]
        for active, group in [(True, "actives"), (False, "inactives")]:
            member = f"{t}/{group}.smi"
            meta = manifest["input_counts"][group]
            selected = [r for r in manifest["rows"] if r["active"] == active]
            if raw:
                data = raw[member]
                assert sha(data) == meta["sha256"]
                records = data.decode().splitlines()
                assert len(records) == meta["lines"]
            mapped = []
            for r in selected:
                for j, sid in zip(r["lines_1based"], r["sids"], strict=True):
                    assert 1 <= j <= meta["lines"]
                    if raw:
                        text, observed = records[j - 1].split()
                        canonical = Chem.MolToSmiles(
                            Chem.MolFromSmiles(text), isomericSmiles=True
                        )
                        assert (observed, canonical) == (sid, r["smiles"]), (member, j)
                        mapped.append([j, observed, canonical, r["id"]])
                    else:
                        mapped.append([j, sid, r["smiles"], r["id"]])
            assert len({x[0] for x in mapped}) == len(mapped)
            if active:
                assert len(mapped) == meta["lines"]
            reports[member] = dict(
                sha256=meta["sha256"],
                source_lines=meta["lines"],
                selected_lines=len(mapped),
                structures=len(selected),
                ordered_map_sha256=stable(sorted(mapped)),
            )
    return dict(archive=info, manifest_sha256=digest(e / LIT), members=reports)


def labels(args):
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    measured = label_sources(args.evidence, args.work / "public" / "full_data.tgz")
    assert measured == label_sources(args.evidence)
    write(args.out / LABEL_CHECK, measured)
    print(dumps(measured))


def bundle_lit(w, e, source):
    src = read(e / LIT)
    w.mkdir(exist_ok=True, parents=True)
    result = {}
    for target in TARGETS:
        d = src["targets"][target]
        m = d["manifest"]
        run = next(r for r in d["runs"] if r["run"] == "t1_b64_r1")
        rec = (source / target / "receptor.pdbqt").read_text()
        assert sha(rec) == m["receptor_sha256"]
        poses = [
            (source / target / run["run"] / (r["id"] + "_out.pdbqt")).read_bytes()
            for r in m["rows"]
        ]
        assert stable([sha(q) for q in poses]) == run["output_set_sha256"]
        firsts = [q.split(b"ENDMDL")[0].decode() for q in poses]
        assert stable([sha(q) for q in firsts]) == run["first_pose_set_sha256"]
        assert not run["empty_indices"] and all(
            v.startswith("MODEL 1\n") for v in firsts
        )
        result[target] = dict(
            receptor=rec,
            firsts=firsts,
            multi_example=poses[0].decode(),
            source_pose_hashes=[sha(q) for q in poses],
        )
        print(target, "W8 poses and receptor verified", len(poses), flush=True)
    return result


def items_lit(e, lib):
    src = read(e / LIT)
    for t in TARGETS:
        d = src["targets"][t]
        m = d["manifest"]
        run = next(r for r in d["runs"] if r["run"] == "t1_b64_r1")
        v = lib[t]
        assert sha(v["receptor"]) == m["receptor_sha256"]
        assert stable([sha(q) for q in v["firsts"]]) == run["first_pose_set_sha256"]
        assert stable(v["source_pose_hashes"]) == run["output_set_sha256"]
        assert sha(v["multi_example"]) == v["source_pose_hashes"][0]
        cuts = {u["index"] for u in d["cut_ligands"]}
        for i, (r, q) in enumerate(zip(m["rows"], v["firsts"], strict=True)):
            yield (
                dict(
                    target=t,
                    key=r["id"],
                    group="lit",
                    active=r["active"],
                    sids=r["sids"],
                    smiles=r["smiles"],
                    rank_id=i,
                    macrocycle=i in cuts,
                    source_score=run["scores"][i],
                    source_sha256=v["source_pose_hashes"][i],
                    source_first_sha256=sha(q),
                ),
                first(q),
            )


def items_drugs(e, extra):
    panel = {int(r["cid"]): r for r in lines(e / PANEL) if r["cohort"] == "FDA"}
    assert len(panel) == 50
    drugs = {int(r["cid"]): r for r in read(e / CHEM)["drugs"]}
    w7 = read(e / W7)
    for x in w7["complexes"]:
        if x["group"] == "crystal":
            continue
        cid = int(x["cid"])
        g = x["group"]
        s = x["source"]
        q = x["pose_pdbqt"]
        assert sha(q) == s["pose_sha256"]
        assert x["name"] == panel[cid]["name"]
        r = dict(
            target="3HTB",
            key=g + "_" + str(cid),
            group=g,
            name=x["name"],
            cid=cid,
            smiles=x["smiles"],
            source_sha256=sha(q),
            source_score=s.get("score_kcal_mol"),
        )
        if g == "stereo_control":
            a = drugs[cid]["challenge"]
            r.update(
                stereo_kind=a["kind"],
                declared=a["source_stereo_specified"],
                coordinate_match=s["coordinate_stereo_matches_challenge"],
            )
        if g == "charge_control":
            r.update(rule=s["rule"], state_charge=s["formal_charge"])
        yield r, first(q)
    if not extra:
        return
    for row in extra["matched"]:
        q = row["pose"]
        meta = row["meta"]
        key = meta["key"]
        cid = int(key.split("_")[-1])
        assert sha(q) == meta["pose_sha256"]
        yield (
            dict(
                target="3HTB",
                key=key,
                group="matched",
                origin=meta.get("origin", "redock"),
                name=panel[cid]["name"],
                cid=cid,
                smiles=meta["smiles"],
                coordinate_match=meta["coordinate_match"],
                source_sha256=sha(q),
                source_score=meta["score"],
            ),
            first(q),
        )
    for row in extra["boron"]:
        q = row["pose"]
        cid = row["cid"]
        yield (
            dict(
                target="3HTB",
                key="parent_" + str(cid),
                group="parent",
                name=panel[cid]["name"],
                cid=cid,
                smiles=drugs[cid]["canonical"],
                origin="GNINA_dock",
                source_sha256=sha(q),
                source_score=row.get("score"),
            ),
            first(q),
        )
    for row in lines(e / CHIRAL):
        t = row["pdb"]
        for k in ("e", "d"):
            m = extra["chiral"][t][k]
            q = m["pose"]
            meta = m["meta"]
            assert (
                sha(q) == meta["pose_sha256"] and meta["smiles"] == row[k + "_smiles"]
            )
            yield (
                dict(
                    target=t,
                    key=k,
                    group="potency",
                    smiles=meta["smiles"],
                    ic50_nM=float(row[k + "_ic50_nM"]),
                    assay=row["assay"],
                    molecule=row[k + "_molecule"],
                    coordinate_match=meta["coordinate_match"],
                    source_sha256=sha(q),
                    source_score=meta["score"],
                ),
                first(q),
            )


def lattice(coords):
    return sorted(
        (e, *[int(round(float(v) * 10000)) for v in xyz])
        for e, *xyz in coords
        if e != "H"
    )


def pdbqt_xyz(q):
    return lattice(
        [
            (l[12:16].strip(), l[30:38], l[38:46], l[46:54])
            for l in q.splitlines()
            if l.startswith(("ATOM", "HETATM")) and l[12:16].strip() != "G"
        ]
    )


def sdf_xyz(block):
    ls = block.splitlines()
    assert "V2000" in ls[3]
    return lattice(
        [
            (l[31:34].strip(), l[:10], l[10:20], l[20:30])
            for l in ls[4 : 4 + int(ls[3][:3])]
        ]
    )


def sdf_charge(block):
    # MDL V2000 charge fields, overridden by M CHG when present.
    ls = block.splitlines()
    entries = [l.split()[3:] for l in ls if l.startswith("M  CHG")]
    if entries:
        return sum(int(i) for a in entries for i in a[1::2])
    return sum(
        {1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}.get(int(l[36:39]), 0)
        for l in ls[4 : 4 + int(ls[3][:3])]
    )


def sdf_graph(block):
    from rdkit import Chem

    m = Chem.MolFromMolBlock(block.split("$$$$")[0], sanitize=False, removeHs=False)
    if m is None:
        return None
    if Chem.SanitizeMol(m, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    x = Chem.RemoveHs(m)
    Chem.RemoveStereochemistry(x)
    return Chem.MolToSmiles(x)


def coord_label(m):
    from rdkit import Chem

    x = Chem.Mol(m)
    Chem.AssignStereochemistryFrom3D(x, replaceExistingTags=True)
    return Chem.MolToSmiles(Chem.RemoveHs(x))


def pdb_heavy(q, key):
    rows = ["HEADER    " + key, "TITLE     " + key]
    for l in q.splitlines():
        if not l.startswith(("ATOM", "HETATM")):
            continue
        e = l[12:16].strip()
        if e in ("H", "G"):
            continue
        i = len(rows) - 1
        rows.append(
            f"HETATM{i:5d} {l[12:16]} UNL A   1    "
            + l[30:54]
            + "  1.00  0.00          "
            + f"{e.upper():>2s}"
        )
    return "\n".join(rows + ["END", ""])


def sdf_block(m, key):
    from rdkit import Chem

    m = Chem.Mol(m)
    m.SetProp("_Name", key)
    return Chem.MolToMolBlock(m, includeStereo=True) + "$$$$\n"


def render(job):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.warning")
    w, row, q = job
    t = row["target"]
    k = row["key"]
    d = w / "ligands" / t / k
    d.mkdir(exist_ok=True, parents=True)
    coords = pdbqt_xyz(q)
    assert coords
    m = restore(q)
    ref = Chem.MolFromSmiles(row["smiles"])
    assert ref is not None
    canon = Chem.MolToSmiles(Chem.RemoveHs(m))
    src = Chem.MolToSmiles(ref)
    template = sdf_block(m, k)
    pdb = pdb_heavy(q, k)
    assert (
        "CONECT" not in pdb and pdbqt_xyz(pdb) == coords and sdf_xyz(template) == coords
    ), (t, k)
    assert Chem.GetFormalCharge(m) == sdf_charge(
        template
    ) and m.GetNumHeavyAtoms() == len(coords)
    assert not any(a.GetNumImplicitHs() for a in m.GetAtoms()), (t, k)
    row.update(
        heavy_xyz_sha256=stable(coords),
        n_heavy=len(coords),
        net_charge=Chem.GetFormalCharge(m),
        local_charge_atoms=sum(a.GetFormalCharge() != 0 for a in m.GetAtoms()),
        template_smiles=canon,
        source_graph_match=canon == src,
        coordinate_smiles=coord_label(m),
        hydrogens=m.GetNumAtoms() - len(coords),
    )
    if "state_charge" in row:
        assert row["state_charge"] == row["net_charge"]
    strings = {"template.sdf": template, "raw.pdbqt": q, "heavy.pdb": pdb}
    for f, s in strings.items():
        (d / f).write_text(s)
    rc, log = command(["obabel", "raw.pdbqt", "-O", "ob.sdf"], d)
    ob = (d / "ob.sdf").read_text() if (d / "ob.sdf").exists() else ""
    row.update(
        obabel_rc=rc["exit_code"],
        obabel_stderr_sha256=rc["stderr_sha256"],
        obabel_warning="Warning" in log,
        obabel_n=ob.count("$$$$"),
    )
    if ob.count("$$$$") == 1:
        # Only the program/timestamp header and title change. GNINA sees identical connection tables.
        ob = k + "\n OpenBabel          3D\n" + ob.split("\n", 2)[-1]
        (d / "ob.sdf").write_text(ob)
        strings["ob.sdf"] = ob
        obs = sdf_xyz(ob)
        row.update(
            obabel_net_charge=sdf_charge(ob),
            obabel_same_xyz=obs == coords,
            obabel_heavy_xyz_sha256=stable(obs),
            obabel_graph=sdf_graph(ob),
            obabel_dummy_atoms=sum(a[0] in ("*", "X", "G", "Du") for a in obs),
        )
        x = Chem.RemoveHs(m)
        Chem.RemoveStereochemistry(x)
        row.update(obabel_graph_match=row["obabel_graph"] == Chem.MolToSmiles(x))
    row["digests"] = {f: sha(s) for f, s in strings.items()}
    write(d / "meta.json", row)
    return row


def render_group(args, rows):
    entries = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i, d in enumerate(
            pool.map(render, ((args.work, row, q) for row, q in rows), chunksize=8)
        ):
            if i % 500 == 0:
                print(i, d["target"], d["key"], flush=True)
            entries.append(d)
    for t in sorted({r["target"] for r in entries}):
        a = [x for x in entries if x["target"] == t]
        print(
            t,
            len(a),
            collections.Counter(
                (r["source_graph_match"], r.get("obabel_same_xyz"), r["obabel_rc"])
                for r in a
            ),
            flush=True,
        )
    return entries


def put_receptor(w, t, s):
    f = w / "ligands" / t / "rec.pdbqt"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(s)


def prepare(args):
    w = args.work
    e = args.evidence
    if args.litdir:
        lib = bundle_lit(w, e, args.litdir)
        write(w / "lit.json", lib)
        extra = None
    else:
        archive = json.loads(gzip.decompress((args.out / FROZEN).read_bytes()))
        lib = archive["lit"]
        extra = archive["extra"]
        write(w / "lit.json", lib)
        write(w / "extra.json", extra)
    for t, v in lib.items():
        put_receptor(w, t, v["receptor"])
        (w / "ligands" / t / "multi.pdbqt").write_text(v["multi_example"])
    put_receptor(w, "3HTB", read(e / W2)["files"]["receptor.pdbqt"])
    if extra:
        for t, v in extra["chiral"].items():
            put_receptor(w, t, v["rec"])
    rows = itertools_rows(items_lit(e, lib), items_drugs(e, extra))
    write(w / "registry.json", render_group(args, rows))


def itertools_rows(*args):
    for seq in args:
        yield from seq


def gnina():
    path = Path(os.environ.get("GNINA", shutil.which("gnina") or "gnina")).absolute()
    assert path.is_file()
    return str(path)


def gn_env_check():
    if not os.environ.get("CUDA_VISIBLE_DEVICES", "").isdigit():
        raise RuntimeError("Select one accelerator with CUDA_VISIBLE_DEVICES")
    binary = Path(gnina())
    assert digest(binary) == GNINA_SHA
    return binary


def boron(args):
    w = args.work
    e = args.evidence
    gn_env_check()
    d = w / "probes"
    d.mkdir(exist_ok=True)
    x = read(e / W2)
    (d / "rec.pdbqt").write_text(x["files"]["receptor.pdbqt"])
    panel = {int(r["cid"]): r for r in lines(e / PANEL) if r["cohort"] == "FDA"}
    results = []
    for row in read(e / W7)["docking"]["rejected"]:
        cid = str(row["cid"])
        q, _ = prep_smi(panel[int(cid)]["smiles"])
        assert sha(q) == row["input_sha256"]
        (d / (cid + ".pdbqt")).write_text(q)
        cmd = [
            gnina(),
            "--no_gpu",
            "--cpu",
            "1",
            "--seed",
            str(SEED),
            "--cnn_scoring",
            "none",
            "-r",
            "rec.pdbqt",
            "-l",
            cid + ".pdbqt",
            "--center_x",
            "22.7142",
            "--center_y",
            "-25.2627",
            "--center_z",
            "-3.283",
            "--size_x",
            "20",
            "--size_y",
            "20",
            "--size_z",
            "20",
            "--exhaustiveness",
            "4",
            "--num_modes",
            "5",
            "-o",
            cid + ".out.pdbqt",
        ]
        rc, log = command(cmd, d)
        assert rc["exit_code"] == 0, log[-300:]
        results.append((cid, rc["exit_code"]))
    (d / "qtresults").write_text("".join(f"{k} {rc}\n" for k, rc in results))


def assemble(args):
    w = args.work
    e = args.evidence
    assert (w / "dock" / "3HTB" / "rec.pdbqt").read_text() == read(e / W2)["files"][
        "receptor.pdbqt"
    ]

    def archived_pose(d, k):
        meta = read(d / (k + ".json"))
        pose = (d / (k + ".pdbqt")).read_text()
        assert sha(pose) == meta["pose_sha256"]
        return dict(meta=meta, pose=pose)

    d = w / "dock" / "3HTB"
    reuse_w7(w, e)
    extra = dict(
        matched=[archived_pose(d, k.stem) for k in sorted(d.glob("matched_*.json"))],
        chiral={},
        boron=[],
    )
    assert len(extra["matched"]) == 42
    for row in lines(e / CHIRAL):
        t = row["pdb"]
        d = w / "dock" / t
        meta = read(d / "receptor.json")
        rec = (d / "rec.pdbqt").read_text()
        assert sha(rec) == meta["receptor_sha256"] and (
            meta["closest_omitted_A"] is None or meta["closest_omitted_A"] >= 5
        )
        extra["chiral"][t] = dict(
            rec=rec, meta=meta, e=archived_pose(d, "e"), d=archived_pose(d, "d")
        )
        put_receptor(w, t, rec)
    d = w / "probes"
    rcs = {
        k: int(v)
        for k, v in (l.split() for l in (d / "qtresults").read_text().splitlines())
    }
    for r in read(e / W7)["docking"]["rejected"]:
        cid = str(r["cid"])
        q = (d / (cid + ".out.pdbqt")).read_text()
        assert (
            digest(d / (cid + ".pdbqt")) == r["input_sha256"]
            and rcs[cid] == 0
            and q.startswith("MODEL 1")
        )
        score = float(re.search(r"REMARK minimizedAffinity\s+([-\d.]+)", q)[1])
        extra["boron"].append(
            dict(
                cid=int(cid),
                pose=q,
                score=score,
                input_sha256=r["input_sha256"],
                exit_code=rcs[cid],
            )
        )
    write(w / "extra.json", extra)
    new = render_group(args, items_drugs(e, extra))
    assert len(new) == 50 + 33 + 42 + 42 + 24
    prev = [x for x in read(w / "registry.json") if x["group"] == "lit"]
    assert len(prev) == 3707
    write(w / "registry.json", prev + new)
    args.out.mkdir(exist_ok=True, parents=True)
    (args.out / FROZEN).write_bytes(
        gzip.compress(
            dumps(dict(lit=read(w / "lit.json"), extra=extra)).encode(),
            compresslevel=6,
            mtime=0,
        )
    )


FN = dict(template="template.sdf", pdbqt="raw.pdbqt", pdb="heavy.pdb", obabel="ob.sdf")


def parse_scores(log):
    # Verbose prints ten decimal places. A second, five-place copy follows the Affinity line.
    expr = r"^CNNscore: ([^\n ]+)\s*\nCNNaffinity: ([^\n ]+)\s*\nAffinity: ([^\n ]+) \(kcal/mol\)"
    values = []
    for x, y, a in re.findall(expr, log, re.M):
        r = dict(zip(FIELDS, map(float, (x, y, a))))
        if not all(math.isfinite(v) for v in r.values()):
            raise ValueError((x, y, a))
        values.append(r)
    assert len(values) == len(re.findall("^Affinity: ", log, re.M))
    return values


def exported(block):
    xyz = sdf_xyz(block)
    charges = sdf_charge(block)
    # Only the output chemical record is tested here. This is not a probe of hidden CNN activations.
    return dict(
        output_heavy_sha256=stable(xyz),
        output_charge=charges,
        n_output_heavy=len(xyz),
        output_ctab_sha256=sha(block.split("\n", 3)[3].split("M  END")[0]),
    )


def issue(log):
    labels = {
        "CG0": '"CG0" is not a valid AutoDock type',
        "CG1": '"CG1" is not a valid AutoDock type',
        "G0": '"G0" is not a valid AutoDock type',
        "tag": "Unknown or inappropriate tag",
        "multi": "Unexpected multi-MODEL",
        "no_gpu": "No GPU detected",
        "cuda": "CUDA error",
        "parse": "Parse error",
        "empty": "Empty molecule",
    }
    return [k for k, v in labels.items() if v in log]


def run_one(job):
    w, t, group, name, cpu, threads, entries = job
    d = w / "ligands" / t
    out = w / "scores" / group / t
    out.mkdir(exist_ok=True, parents=True)
    destination = out / (name + ".json")
    inputs = [(k, route) for k, route, _ in entries]
    if destination.exists():
        v = read(destination)
        assert v["inputs"] == [list(x) for x in inputs]
        return (name, "cached", len(v["rows"]))
    files = [f"{k}/{FN[route]}" if route in FN else route for k, route, _ in entries]
    for f, (_, _, h) in zip(files, entries):
        assert digest(d / f) == h, (t, f)
    rel = os.path.relpath(out / (name + ".sdf"), d)
    cmd = [
        gnina(),
        "--cpu",
        str(threads),
        "--seed",
        str(SEED),
        "--score_only",
        "--cnn_verbose",
        "-r",
        "rec.pdbqt",
        "-o",
        rel,
    ]
    if cpu:
        cmd.append("--no_gpu")
    for f in files:
        cmd += ["-l", f]
    meta, log = command(cmd, d, threads)
    (out / (name + ".log")).write_text(log)
    scores = parse_scores(log)
    sdf = d / rel
    body = sdf.read_text() if sdf.is_file() else ""
    blocks = body.split("$$$$\n")[:-1]
    meta.update(
        target=t,
        job=name,
        cpu_only=cpu,
        threads=threads,
        inputs=inputs,
        indications=issue(log),
        warnings=len(re.findall(r"warning", log, re.I)),
        n_output=len(blocks),
        n_scores=len(scores),
        output_sha256=sha(body),
        rows=[],
    )
    if "no_gpu" in meta["indications"] or "cuda" in meta["indications"]:
        raise RuntimeError((t, name, "device failed"))
    success = meta["exit_code"] == 0 and len(blocks) == len(scores) == len(entries)
    if not success and len(entries) > 1:
        # Never shift a row after a rejected input. Re-run both halves against their own file lists.
        mid = len(entries) // 2
        for suf, part in (("a", entries[:mid]), ("b", entries[mid:])):
            run_one((w, t, group, name + suf, cpu, threads, part))
        meta["children"] = [name + "a", name + "b"]
    elif success:
        for (k, route, h), s, block in zip(entries, scores, blocks):
            r = exported(block)
            prop = re.search(r">\s+<CNNscore>\s+(\S+)", block)
            if not prop or abs(float(prop[1]) - s["CNNscore"]) > 1e-5:
                raise ValueError((t, k, route, prop, s))
            meta["rows"].append(dict(key=k, route=route, input_sha256=h, **s, **r))
    else:
        k, route, h = entries[0]
        meta["rows"].append(
            dict(
                key=k,
                route=route,
                input_sha256=h,
                error="process" if meta["exit_code"] else "missing_output",
            )
        )
    write(destination, meta)
    return (name, meta["exit_code"], len(meta["rows"]))


def det_panel(reg):
    choose = {}
    for t in (*TARGETS, "3HTB"):
        x = [r for r in reg if r["target"] == t and r.get("obabel_same_xyz")]
        if t == "3HTB":
            sel = [
                r
                for g, n in [
                    ("parent", 4),
                    ("stereo_control", 2),
                    ("charge_control", 2),
                ]
                for r in [r for r in x if r["group"] == g][:n]
            ]
        else:
            sel = [
                r
                for active in (True, False)
                for r in [r for r in x if r["active"] == active][:4]
            ]
        assert len(sel) == 8
        choose[t] = sel
    return choose


def score_jobs(args, reg):
    w = args.work
    suffix = "cpu" if args.cpu else "cuda"
    for t in dict.fromkeys(r["target"] for r in reg):
        if args.group not in ("all", "lit", "other", t):
            continue
        if args.group == "lit" and t not in TARGETS:
            continue
        if args.group == "other" and t in TARGETS:
            continue
        rows = [r for r in reg if r["target"] == t]
        if t in TARGETS:
            yield (
                w,
                t,
                "main_" + suffix,
                "multi",
                args.cpu,
                1,
                [("multi", "multi.pdbqt", digest(w / "ligands" / t / "multi.pdbqt"))],
            )
        for route in ROUTES:
            normal = []
            for r in rows:
                k = r["key"]
                entry = (k, route, r["digests"][FN[route]])
                if route == "pdbqt" and re.search(
                    r" CG\d\s*$",
                    (w / "ligands" / t / k / "raw.pdbqt").read_text(),
                    re.M,
                ):
                    yield w, t, "main_" + suffix, "macro_" + k, args.cpu, 1, [entry]
                else:
                    normal.append(entry)
            for i in range(0, len(normal), args.chunk):
                yield (
                    w,
                    t,
                    "main_" + suffix,
                    f"{route}_{i:04d}",
                    args.cpu,
                    1,
                    normal[i : i + args.chunk],
                )


def replay_jobs(args, reg):
    suffix = "cpu" if args.cpu else "cuda"
    for t, sel in det_panel(reg).items():
        for threads in (1, 8):
            for rep in range(1, 6):
                yield (
                    args.work,
                    t,
                    "replay_" + suffix,
                    f"t{threads}_r{rep}",
                    args.cpu,
                    threads,
                    [
                        (r["key"], route, r["digests"][FN[route]])
                        for r in sel
                        for route in ROUTES
                    ],
                )


def run_jobs(args, jobs):
    gn_env_check()
    if args.cpu and args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for result in pool.map(run_one, jobs):
                print(result, flush=True)
    else:
        for job in jobs:
            print(run_one(job), flush=True)


def score(args):
    reg = read(args.work / "registry.json")
    run_jobs(args, score_jobs(args, reg))


def repeat(args):
    reg = read(args.work / "registry.json")
    run_jobs(args, replay_jobs(args, reg))


def neutral_trial(job):
    """Use the docked FDA atom order as a coordinate donor. Do not re-embed or optimize."""
    from rdkit import Chem
    from openbabel import openbabel as ob

    w, r = job
    key = r["key"]
    d = w / "zero" / key
    d.mkdir(exist_ok=True, parents=True)
    t = w / "ligands" / "3HTB"
    q = (t / key / "template.sdf").read_text()
    assert sha(q) == r["digests"]["template.sdf"]
    rd = Chem.MolFromMolBlock(q, removeHs=False)
    assert rd is not None
    s = Chem.MolToSmiles(rd, allHsExplicit=True)
    order = json.loads(rd.GetProp("_smilesAtomOutputOrder"))
    assert len(order) == rd.GetNumAtoms()

    def score_probe(label, body, fmt):
        fn = label + "." + fmt
        (d / fn).write_text(body)
        output = d / (fn + ".out.sdf")
        logmeta, log = command(
            [
                gnina(),
                "--seed",
                str(SEED),
                "--no_gpu",
                "--cpu",
                "1",
                "--score_only",
                "--cnn_verbose",
                "-r",
                os.path.relpath(t / "rec.pdbqt", d),
                "-l",
                fn,
                "-o",
                output.name,
            ],
            d,
        )
        (d / (fn + ".log")).write_text(log)
        data = output.read_text() if output.exists() else ""
        logmeta.update(
            input_sha256=sha(body),
            output_sha256=sha(data),
            tree185="tree.h(185)" in log,
            indications=issue(log),
        )
        if logmeta["exit_code"] == 0 and data.count("$$$$") == 1:
            logmeta.update(exported(data))
            if fmt == "sdf":
                (v,) = parse_scores(log)
                logmeta.update(v)
        return logmeta

    # The 0D SMILES are parser acceptance controls only. Never interpret their score.
    rec = dict(
        key=key, cid=r["cid"], net_charge=r["net_charge"], name=r["name"], variants={}
    )
    for label, text in [("plain", s)] + [
        (a, s.replace("[" + a + "]", "[" + a + "+0]", 1))
        for a in ("C", "N")
        if "[" + a + "]" in s
    ]:
        parsed = Chem.MolFromSmiles(text)
        assert parsed is not None and Chem.MolToSmiles(parsed) == Chem.MolToSmiles(
            Chem.RemoveHs(rd)
        ), key
        conv = ob.OBConversion()
        assert conv.SetInAndOutFormats("smi", "sdf")
        m = ob.OBMol()
        ok = conv.ReadString(m, text)
        assert ok and m.NumAtoms() == len(order), (key, label)
        charges = []
        for i, atom in enumerate(ob.OBMolAtomIter(m)):
            orig = rd.GetAtomWithIdx(order[i])
            assert orig.GetAtomicNum() == atom.GetAtomicNum()
            co = rd.GetConformer().GetAtomPosition(order[i])
            atom.SetVector(co.x, co.y, co.z)
            if orig.GetFormalCharge() != atom.GetFormalCharge():
                charges.append(
                    [
                        order[i],
                        orig.GetSymbol(),
                        orig.GetFormalCharge(),
                        atom.GetFormalCharge(),
                    ]
                )
        m.SetDimension(3)
        m.SetTitle(key)
        new = conv.WriteString(m)
        block = key + "\n OpenBabel          3D\n" + new.split("\n", 2)[2]
        assert sdf_xyz(block) == sdf_xyz(q)
        direct = score_probe(label, text + " " + key + "\n", "smi")
        transferred = score_probe(label, block, "sdf")
        rec["variants"][label] = dict(
            smiles=text,
            rdkit_charge=Chem.GetFormalCharge(parsed),
            obabel_read=bool(ok),
            obabel_charge=m.GetTotalCharge(),
            obabel_changes=charges,
            sdf_charge=sdf_charge(block),
            transferred=transferred,
            direct=direct,
        )
    # A distinct test of explicit zero fields on real, coordinate-bearing MDL records.
    base = Chem.MolToV3KMolBlock(rd) + "$$$$\n"
    eligible = {
        a.GetIdx() + 1
        for a in rd.GetAtoms()
        if a.GetSymbol() in ("C", "N") and a.GetFormalCharge() == 0
    }
    ls = base.splitlines(keepends=True)
    changed = 0
    for i, line in enumerate(ls):
        f = line.split()
        if (
            len(f) > 6
            and f[1] == "V30"
            and f[3] in ("C", "N")
            and int(f[2]) in eligible
        ):
            ls[i] = line.rstrip() + " CHG=0\n"
            changed += 1
    assert changed == len(eligible) > 0
    rec["v3000"] = {
        label: score_probe(label, block, "sdf")
        for label, block in [("vbase", base), ("vzero", "".join(ls))]
    }
    rec["v3000"]["annotated_atoms"] = changed
    write(d / "meta.json", rec)
    return key, [
        (k, v["obabel_charge"], v["transferred"]["exit_code"])
        for k, v in rec["variants"].items()
    ]


def neutral(args):
    gn_env_check()
    reg = read(args.work / "registry.json")
    rows = [(args.work, r) for r in reg if r["group"] == "parent"]
    assert len(rows) == 50
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for v in pool.map(neutral_trial, rows):
            print(v, flush=True)


EXTRA_ROUTES = {
    "from_template": "scored_template.sdf",
    "from_pdbqt": "scored_raw.sdf",
    "unmodified": "unmodified.sdf",
}


def direct_obabel(job):
    w, r = job
    t, k = r["target"], r["key"]
    d = w / "ligands" / t / k
    raw = d / "unmodified.sdf"
    meta, _ = command(["obabel", "raw.pdbqt", "-O", raw.name], d)
    assert meta["exit_code"] == 0
    block = raw.read_text()
    ref = (d / "ob.sdf").read_text()
    assert ref.split("\n", 2)[-1] == block.split("\n", 2)[-1]
    meta.update(
        key=k,
        target=t,
        input_sha256=digest(d / "raw.pdbqt"),
        unmodified_sha256=sha(block),
        same_ctab=True,
    )
    return meta


def roundtrip(args):
    """Re-score the real GNINA SDF output, with an unmodified Open Babel header control."""
    w = args.work
    gn_env_check()
    FN.update(EXTRA_ROUTES)
    device = "cpu" if args.cpu else "cuda"
    reg = [r for r in read(w / "registry.json") if r["target"] in TARGETS]
    side = w / ("refeed_" + device + ".json")
    if not side.exists():
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            audit = list(pool.map(direct_obabel, ((w, r) for r in reg), chunksize=8))
        write(side, audit)
    records = {
        (r["target"], r["key"], "unmodified"): r["unmodified_sha256"]
        for r in read(side)
    }
    for t in TARGETS:
        for f in sorted((w / "scores" / ("main_" + device) / t).glob("*.json")):
            meta = read(f)
            if meta["exit_code"] or not meta["rows"]:
                continue
            route = meta["rows"][0]["route"]
            if route not in ("pdbqt", "template"):
                continue
            body = f.with_suffix(".sdf").read_text()
            assert sha(body) == meta["output_sha256"]
            for row, block in zip(meta["rows"], body.split("$$$$\n")[:-1], strict=True):
                k = row["key"]
                assert row["route"] == route
                rr = "from_" + route
                data = block + "$$$$\n"
                records[(t, k, rr)] = sha(data)
                (w / "ligands" / t / k / FN[rr]).write_text(data)
    for t in TARGETS:
        for route in EXTRA_ROUTES:
            entries = [
                (r["key"], route, records[(t, r["key"], route)])
                for r in reg
                if r["target"] == t and (t, r["key"], route) in records
            ]
            assert len(entries) == sum(
                1
                for r in reg
                if r["target"] == t and not (route == "from_pdbqt" and r["macrocycle"])
            )
            for i in range(0, len(entries), args.chunk):
                job = (
                    w,
                    t,
                    "refeed_" + device,
                    f"{route}_{i:04d}",
                    args.cpu,
                    1,
                    entries[i : i + args.chunk],
                )
                print(run_one(job), flush=True)


def isolated(args):
    """Re-check a real list from each frozen assay without the structure writer."""
    gn_env_check()
    w = args.work
    cpu = args.cpu
    device = "cpu" if cpu else "cuda"
    out = w / "isolated" / device
    out.mkdir(parents=True, exist_ok=True)
    for t in TARGETS:
        d = w / "ligands" / t
        for route in ("template", "pdbqt"):
            batch = read(w / "scores" / ("main_" + device) / t / (route + "_0000.json"))
            cmd = [
                gnina(),
                "--cpu",
                "1",
                "--seed",
                str(SEED),
                "--score_only",
                "--cnn_verbose",
                "-r",
                "rec.pdbqt",
            ]
            if cpu:
                cmd += ["--no_gpu"]
            for k, s in batch["inputs"]:
                assert s == route
                cmd += ["-l", k + "/" + FN[route]]
            rc, log = command(cmd, d)
            rows = parse_scores(log)
            rc.update(
                target=t,
                route=route,
                inputs=batch["inputs"],
                scores=rows,
                indications=issue(log),
            )
            write(out / (t + "_" + route + ".json"), rc)
            print(t, route, rc["exit_code"], len(rows), flush=True)


TRIALS = "w11_gnina_trials.json.gz"
DEVICES = ("cuda", "cpu")
TOPO = (
    "template",
    "pdbqt",
    "pdb",
    "obabel",
    "from_template",
    "from_pdbqt",
    "unmodified",
)
ALPHA = 80.5


def pack(p, obj):
    p.write_bytes(gzip.compress(dumps(obj).encode(), compresslevel=6, mtime=0))


def unpack(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def counts(seq):
    return dict(sorted(collections.Counter(str(k) for k in seq).items()))


def collect_a(args):
    w = args.work
    binary = gn_env_check()
    e = args.evidence
    obs = Path(shutil.which("obabel")).resolve()
    env = {}
    for name, cmd in (
        ("gnina", [str(binary), "--version"]),
        ("obabel", ["obabel", "-V"]),
    ):
        result, log = command(cmd, w)
        assert result["exit_code"] == 0
        env[name] = dict(
            exit_code=result["exit_code"],
            version=log.strip(),
            entry_sha256=digest(Path(cmd[0])) if name == "gnina" else digest(obs),
        )
    env["obabel"]["binary_sha256"] = digest(
        Path(__import__("openbabel").__file__).parent / "bin/obabel"
    )
    env["obabel"]["wheel_sha256"] = (
        "39340af4da11cafabb95542fd110e7ff120e3af085e4e48aa2b8e69cc49b807b"
    )
    env.update(
        python=sys.version.split()[0],
        packages={
            p: version(p)
            for p in ["numpy", "meeko", "rdkit", "gemmi", "vina", "openbabel-wheel"]
        },
        binary_url="https://github.com/gnina/gnina/releases/download/v1.3.3/gnina.cuda12.8.static",
        cpu_policy=[1, 8],
    )
    probe = read(w / "gn_gpu_probe.json")
    assert max(x["util_pct"] for x in probe) > 0
    env.update(nvml_while_gnina=probe)
    reg = read(w / "registry.json")
    groups = {}
    for tag in ("main_cpu", "main_cuda", "replay_cpu", "replay_cuda", "refeed_cuda"):
        groups[tag] = []
        for f in sorted((w / "scores" / tag).glob("*/*.json")):
            v = read(f)
            sdf = f.with_suffix(".sdf")
            assert v["output_sha256"] == (digest(sdf) if sdf.exists() else sha(b""))
            if v["exit_code"] == 0 and v["rows"] and "error" not in v["rows"][0]:
                blocks = sdf.read_text().split("$$$$\n")[:-1]
                for row, part in zip(v["rows"], blocks, strict=True):
                    row.update(export_sha256=sha(part + "$$$$\n"))
            groups[tag].append(v)
    sources = {k: digest(e / k) for k in (LIT, W7, W2, PANEL, CHEM, CHIRAL)}
    receptors = {
        t: digest(w / "ligands" / t / "rec.pdbqt")
        for t in sorted({r["target"] for r in reg})
    }
    iso = {
        d: [read(p) for p in sorted((w / "isolated" / d).glob("*.json"))]
        for d in DEVICES
    }
    neutral = [read(p) for p in sorted((w / "zero").glob("*/meta.json"))]
    return dict(
        sources=sources,
        environment=env,
        registry=reg,
        coordinate_checks=coordinate_checks(w, reg),
        receptors=receptors,
        jobs=groups,
        neutral=neutral,
        valence=collect_valence(w),
        without_writer=iso,
        individual=read(w / "single_cpu/cases.json"),
        boundary={d: read(w / "boundary" / (d + ".json")) for d in DEVICES},
        atom_types=read(w / "types.json"),
        fixed={
            d: [read(p) for p in sorted((w / "fixed" / ("replay_" + d)).glob("*.json"))]
            for d in DEVICES
        },
        ob_original=read(w / "refeed_cuda.json"),
    )


def validated_trials(archive, tests, e):
    assert all(digest(e / k) == v for k, v in tests["sources"].items())
    lib = archive["lit"]
    extra = archive["extra"]
    expected = {t: sha(r["receptor"]) for t, r in lib.items()}
    expected["3HTB"] = read(e / W2)["manifest"]["receptor_sha256"]
    expected.update({t: sha(r["rec"]) for t, r in extra["chiral"].items()})
    assert expected == tests["receptors"]
    reg = tests["registry"]
    refs = {}
    for (r, q), v in zip(
        itertools_rows(items_lit(e, lib), items_drugs(e, extra)), reg, strict=True
    ):
        assert all(v[k] == val for k, val in r.items()), r["key"]
        t, k = v["target"], v["key"]
        assert v["digests"]["raw.pdbqt"] == sha(q) and v["digests"]["heavy.pdb"] == sha(
            pdb_heavy(q, k)
        )
        assert v["heavy_xyz_sha256"] == stable(pdbqt_xyz(q))
        assert v["source_graph_match"] and v["obabel_rc"] == 0 and v["obabel_n"] == 1
        refs[t, k] = v
    assert len(refs) == len(reg) == 3898
    assert counts(v["group"] for v in reg) == dict(
        lit=3707,
        parent=50,
        charge_control=33,
        stereo_control=42,
        matched=42,
        potency=24,
    )
    direct = {
        (r["target"], r["key"]): r["unmodified_sha256"]
        for r in tests["ob_original"]
        if r["same_ctab"] and r["exit_code"] == 0
    }
    assert len(direct) == 3707
    primary = {}
    reps = {}
    for tag in ("main_cpu", "main_cuda", "replay_cpu", "replay_cuda", "refeed_cuda"):
        dev = tag.split("_")[-1]
        jobs = tests["jobs"][tag]
        job_index = {(v["target"], v["job"]): v for v in jobs}
        assert len(job_index) == len(jobs) > 0
        for m in jobs:
            t = m["target"]
            assert m["cpu_only"] == (dev == "cpu") and m["wall_ns"] > 0
            if "children" in m:
                assert not m["rows"] and len(m["children"]) == 2
                assert m["inputs"] == sum(
                    [job_index[t, c]["inputs"] for c in m["children"]], []
                )
                continue
            if m["job"] == "multi":
                assert (
                    len(m["rows"]) == 1
                    and m["rows"][0]["input_sha256"] == sha(lib[t]["multi_example"])
                    and m["exit_code"] != 0
                )
                continue
            if m["exit_code"] == 0:
                assert (
                    len(m["rows"]) == m["n_scores"] == m["n_output"] == len(m["inputs"])
                )
            else:
                assert len(m["rows"]) == len(m["inputs"]) == 1
            for (k, a), row in zip(m["inputs"], m["rows"], strict=True):
                assert (k, a) == (row["key"], row["route"])
                v = refs[t, k]
                if a == "unmodified":
                    h = direct[t, k]
                elif a.startswith("from_"):
                    h = primary[dev, t, k, a[5:]]["export_sha256"]
                else:
                    h = v["digests"][FN[a]]
                assert h == row["input_sha256"]
                if "error" in row:
                    assert (
                        m["exit_code"] != 0
                        and a == "pdbqt"
                        and not v["obabel_same_xyz"]
                    ), (t, k, a, m["exit_code"])
                else:
                    assert all(math.isfinite(row[f]) for f in FIELDS)
                    assert m["exit_code"] == 0
                rec = {**row, "exit_code": m["exit_code"], "job": m["job"]}
                if tag.startswith("replay"):
                    q = re.match(r"t([18])_r([1-5])", m["job"])
                    assert q and int(q[1]) == m["threads"]
                    ix = (dev, t, k, a, int(q[1]), int(q[2]))
                    assert ix not in reps
                    reps[ix] = rec
                else:
                    ix = dev, t, k, a
                    assert ix not in primary
                    primary[ix] = rec
    for (t, k), r in refs.items():
        assert all((d, t, k, a) in primary for d in DEVICES for a in ROUTES)
        if r["group"] == "lit":
            assert all(
                ("cuda", t, k, a) in primary
                for a in EXTRA_ROUTES
                if a != "from_pdbqt" or not r["macrocycle"]
            )
    assert len(reps) == 2 * 4 * 8 * 4 * 2 * 5
    for t, rows in det_panel(reg).items():
        for r in rows:
            for a in ROUTES:
                assert all(
                    (dev, t, r["key"], a, c, i) in reps
                    for dev in DEVICES
                    for c in [1, 8]
                    for i in range(1, 6)
                )
    assert len(tests["neutral"]) == 50 and {r["key"] for r in tests["neutral"]} == {
        r["key"] for r in reg if r["group"] == "parent"
    }
    for r in tests["neutral"]:
        plain = r["variants"]["plain"]["smiles"]
        for label, z in r["variants"].items():
            assert z["rdkit_charge"] == r["net_charge"]
            assert z["smiles"] == (
                plain
                if label == "plain"
                else plain.replace("[" + label + "]", "[" + label + "+0]", 1)
            )
            assert z["direct"]["input_sha256"] == sha(
                z["smiles"] + " " + r["key"] + "\n"
            )
    return primary, reps


def sub(x, y, f):
    m = 10 ** (5 if f == "Affinity" else 10)
    return (round(x * m) - round(y * m)) / m


def magnitude(vals, threshold=None):
    v = list(map(abs, vals))
    n = len(v)
    if not n:
        return {"n": 0}
    ret = dict(
        n=n,
        nonzero=sum(x != 0 for x in v),
        MAE=st.mean(v),
        median=st.median(v),
        max=max(v),
        mean_signed=st.mean(vals),
    )
    if threshold is not None:
        exceed = sum(x > threshold for x in v)
        ret.update(threshold=threshold, gt=exceed, fraction=exceed / n)
    return ret


def shifts(pairs):
    out = {}
    for f, threshold in zip(FIELDS, (0.1, 0.5, None)):
        deltas = [sub(b[f], a[f], f) for _, a, b in pairs]
        out[f] = magnitude(deltas, threshold)
        if deltas:
            k = max(range(len(deltas)), key=lambda i: abs(deltas[i]))
            out[f]["worst"] = dict(
                key=pairs[k][0], reference=pairs[k][1][f], value=pairs[k][2][f]
            )
    out["either"] = sum(
        abs(sub(b[FIELDS[0]], a[FIELDS[0]], FIELDS[0])) > 0.1
        or abs(sub(b[FIELDS[1]], a[FIELDS[1]], FIELDS[1])) > 0.5
        for _, a, b in pairs
    )
    return out


def ranks(items, score, field):
    def key(r):
        v = score(r)
        missing = "error" in v
        return (
            missing,
            0 if missing else v[field] * (1 if field == "Affinity" else -1),
            r["rank_id"],
        )

    ix = sorted(items, key=key)
    n = len(ix)
    a = sum(r["active"] for r in ix)
    assert 0 < a < n
    weights = [math.exp(-ALPHA * (j + 1) / n) for j in range(n)]
    upper, lower = math.fsum(weights[:a]), math.fsum(weights[-a:])
    actual = math.fsum(weight for weight, r in zip(weights, ix) if r["active"])
    cutoffs = dict(
        top10=10,
        top25=25,
        top100=100,
        one_pct=math.ceil(n / 100),
        five_pct=math.ceil(n / 20),
        floor_one_pct=n // 100,
        floor_five_pct=n // 20,
    )
    metrics = dict(
        n=n,
        actives=a,
        BEDROC80_5=(actual - lower) / (upper - lower),
        failed=sum("error" in score(r) for r in ix),
        failed_actives=sum("error" in score(r) and r["active"] for r in ix),
    )
    for name, k in cutoffs.items():
        hit = [r["key"] for r in ix[:k] if r["active"]]
        metrics[name] = dict(
            k=k,
            hits=hit,
            tp=len(hit),
            boundary_tie=key(ix[k - 1])[:2] == key(ix[k])[:2],
        )
        if name.endswith("_pct"):
            f = "EF1" if "one" in name else "EF5"
            metrics[f + "_floor" if name.startswith("floor_") else f] = (
                len(hit) * n / (k * a)
            )
    return metrics, [r["key"] for r in ix]


def turnover(m, order, baseline, ref_order):
    change = {
        v: m[v] - baseline[v]
        for v in ["BEDROC80_5", "EF1", "EF5", "EF1_floor", "EF5_floor"]
    }
    ref_pos, now_pos = set(baseline["top100"]["hits"]), set(m["top100"]["hits"])
    net = 0
    deltas = []
    for old_id, new_id in zip(ref_order[:100], order[:100], strict=True):
        net += int(new_id in now_pos) - int(old_id in ref_pos)
        deltas.append(net)
    change["budgets_1_to_100"] = dict(
        net_active=deltas,
        fewer=sum(x < 0 for x in deltas),
        more=sum(x > 0 for x in deltas),
        same=deltas.count(0),
    )
    for name in (
        "top10",
        "top25",
        "top100",
        "one_pct",
        "five_pct",
        "floor_one_pct",
        "floor_five_pct",
    ):
        old, new = map(set, (baseline[name]["hits"], m[name]["hits"]))
        k = m[name]["k"]
        b, a = set(ref_order[:k]), set(order[:k])
        change[name] = dict(
            lost=sorted(old - new),
            gained=sorted(new - old),
            net=len(new) - len(old),
            Jaccard=len(a & b) / len(a | b),
            replaced=len(a - b),
        )
    return change


def screen(reg, idx, dev, t, table=None, check=None):
    rows = [r for r in reg if r["target"] == t]
    routes = TOPO if dev == "cuda" else ROUTES

    def get(r, a):
        return idx.get((dev, t, r["key"], a), {"error": "no_predecessor"})

    strict = [
        r
        for r in rows
        if r["obabel_same_xyz"]
        and all(
            "error" not in get(r, a)
            and get(r, a)["output_heavy_sha256"] == r["heavy_xyz_sha256"]
            for a in ROUTES
        )
    ]
    out = dict()
    for scope, subset in (("full_failure_last", rows), ("common", strict)):
        sc = {}
        for f in FIELDS:
            c = {}
            for a in routes:
                met, order = ranks(subset, lambda r: get(r, a), f)
                if a == "template":
                    baseline = met
                    rorder = order
                if check is not None:
                    labels = {r["key"]: r["active"] for r in subset}
                    bed = check([[labels[k]] for k in order], 0, ALPHA)
                    assert abs(bed - met["BEDROC80_5"]) < 1e-12
                c[a] = dict(
                    metrics=met,
                    change=turnover(met, order, baseline, rorder),
                    order_sha256=stable(order),
                )
                if table is not None:
                    for i, k in enumerate(order):
                        table[dev, t, k, a, scope, f] = i + 1
            sc[f] = c
        out[scope] = sc
    return out


def format_summary(rows, idx, dev, route):
    def get(r, a):
        return idx.get((dev, r["target"], r["key"], a), {})

    ok = [r for r in rows if "CNNscore" in get(r, route)]
    strict = [
        r
        for r in ok
        if r["obabel_same_xyz"]
        and all(
            get(r, a).get("output_heavy_sha256") == r["heavy_xyz_sha256"]
            for a in ROUTES
        )
    ]

    def pairs(rs, base):
        return [
            (q["target"] + "/" + q["key"], get(q, base), get(q, route))
            for q in rs
            if "CNNscore" in get(q, base)
        ]

    bad_xyz = [
        r for r in ok if get(r, route)["output_heavy_sha256"] != r["heavy_xyz_sha256"]
    ]
    z = dict(
        attempted=sum(bool(get(r, route)) for r in rows),
        available=len(rows),
        scored=len(ok),
        output_heavy_changed=len(bad_xyz),
        output_count_reduced=sum(
            get(r, route)["n_output_heavy"] < r["n_heavy"] for r in ok
        ),
        output_net_charge_changed=sum(
            get(r, route)["output_charge"] != r["net_charge"] for r in ok
        ),
        actual_nonzero=sum(r["net_charge"] != 0 for r in ok),
        nonzero_lost=sum(
            r["net_charge"] != 0 and get(r, route)["output_charge"] == 0 for r in ok
        ),
        all_scored=shifts(pairs(ok, "template")),
        common=shifts(pairs(strict, "template")),
    )
    if route in ("from_pdbqt", "unmodified"):
        z["paired_previous"] = shifts(
            pairs(ok, "pdbqt" if route == "from_pdbqt" else "obabel")
        )
    if bad_xyz:
        z["changed_examples"] = [
            dict(
                target=r["target"],
                key=r["key"],
                expected=r["n_heavy"],
                actual=get(r, route)["n_output_heavy"],
                active=r.get("active"),
            )
            for r in bad_xyz
        ]
    return z


def chemistry_controls(reg, idx, dev):
    by_cid = {(r["group"], r["cid"]): r for r in reg if "cid" in r}
    st_pairs = [
        (by_cid["matched", c], x)
        for (g, c), x in by_cid.items()
        if g == "stereo_control"
    ]
    ch_pairs = [
        (by_cid["parent", c], x)
        for (g, c), x in by_cid.items()
        if g == "charge_control"
    ]
    by_e = {r["target"]: r for r in reg if r["group"] == "potency" and r["key"] == "e"}
    potency = [
        (by_e[r["target"]], r)
        for r in reg
        if r["group"] == "potency" and r["key"] == "d"
    ]
    assert (len(st_pairs), len(ch_pairs), len(potency)) == (42, 33, 12)
    control = {}
    for name, ls in (("potency", potency), ("stereo", st_pairs), ("pH", ch_pairs)):
        entries = []
        for x, y in ls:
            r = dict(target=x["target"], left=x["key"], right=y["key"], routes={})
            if name == "potency":
                assert x["ic50_nM"] < y["ic50_nM"] and x["assay"] == y["assay"]
                r.update(
                    assay=x["assay"],
                    e_nM=x["ic50_nM"],
                    d_nM=y["ic50_nM"],
                    fold=y["ic50_nM"] / x["ic50_nM"],
                    e_id=x["molecule"],
                    d_id=y["molecule"],
                )
            else:
                r.update(name=x["name"], cid=x["cid"])
            if name != "pH":
                r.update(
                    coordinate_supported=x["coordinate_match"]
                    and y["coordinate_match"]
                    and x["coordinate_smiles"] != y["coordinate_smiles"]
                )
            if name == "stereo":
                r.update(
                    kind=y["stereo_kind"], declared=y["declared"], origin=x["origin"]
                )
            if name == "pH":
                r.update(rule=y["rule"], expected_charge=y["state_charge"])
            r.update(common=x["obabel_same_xyz"] and y["obabel_same_xyz"])
            for a in ROUTES:
                m, n = [idx[dev, v["target"], v["key"], a] for v in (x, y)]
                score = dict(rc=[m["exit_code"], n["exit_code"]])
                if "error" not in m and "error" not in n:
                    score["output_charge"] = [m["output_charge"], n["output_charge"]]
                    score["left_minus_right"] = {f: sub(m[f], n[f], f) for f in FIELDS}
                r["routes"][a] = score
            entries.append(r)
        summary = {}
        for a in ROUTES:
            summ = {}
            for scope in ("all_scored", "coordinate_supported", "common_supported"):
                keep = [
                    r
                    for r in entries
                    if "left_minus_right" in r["routes"][a]
                    and (scope == "all_scored" or r.get("coordinate_supported", True))
                    and (scope != "common_supported" or r["common"])
                ]
                z = {}
                for f in FIELDS:
                    vals = [r["routes"][a]["left_minus_right"][f] for r in keep]
                    z[f] = magnitude(vals)
                    z[f]["equal"] = sum(v == 0 for v in vals)
                    z[f]["left_preferred"] = sum(
                        v < 0 if f == "Affinity" else v > 0 for v in vals
                    )
                    z[f]["direction_flips_vs_template"] = sum(
                        v * r["routes"]["template"]["left_minus_right"][f] < 0
                        for v, r in zip(vals, keep)
                    )
                summ[scope] = z
            summary[a] = summ
        control[name] = dict(details=entries, summary=summary)
    return control


def charge_audit(records):
    report = {}
    for label in ("plain", "C", "N"):
        vals = [(r, r["variants"][label]) for r in records if label in r["variants"]]
        pairs = [
            (r["key"], r["variants"]["plain"]["transferred"], v["transferred"])
            for r, v in vals
            if "CNNscore" in v["transferred"]
            and "CNNscore" in r["variants"]["plain"]["transferred"]
        ]
        report[label] = dict(
            n=len(vals),
            obabel_charge_difference=counts(
                v["obabel_charge"] - r["net_charge"] for r, v in vals
            ),
            sdf_charge_difference=counts(
                v["sdf_charge"] - r["net_charge"] for r, v in vals
            ),
            direct_SMILES_rc=counts(v["direct"]["exit_code"] for r, v in vals),
            direct_parser_exports=[
                dict(key=r["key"], charge=v["direct"]["output_charge"])
                for r, v in vals
                if "output_charge" in v["direct"]
            ],
            transferred_rc=counts(v["transferred"]["exit_code"] for r, v in vals),
            transferred_export_difference=counts(
                v["transferred"]["output_charge"] - r["net_charge"]
                for r, v in vals
                if "output_charge" in v["transferred"]
            ),
            transferred_score=shifts(pairs),
        )
    pairs = [(r["key"], r["v3000"]["vbase"], r["v3000"]["vzero"]) for r in records]
    report["V3000"] = dict(
        annotated=sum(r["v3000"]["annotated_atoms"] for r in records),
        exits=counts(v["exit_code"] for _, x, y in pairs for v in (x, y)),
        output_charge_changes=sum(
            x["output_charge"] != y["output_charge"] for _, x, y in pairs
        ),
        scores=shifts(pairs),
    )
    return report


def repeat_summary(reg, idx, reps):
    out = {}
    selected = det_panel(reg)
    keys = [(t, r["key"], a) for t, s in selected.items() for r in s for a in ROUTES]
    for d in DEVICES:
        summary = {}
        for threads in (1, 8):
            results = [
                ([reps[d, t, k, a, threads, j] for j in range(1, 6)], t, k, a)
                for t, k, a in keys
            ]
            summary[str(threads)] = {}
            for f in FIELDS:
                ranges = [
                    sub(max(z[f] for z in rows), min(z[f] for z in rows), f)
                    for rows, t, k, a in results
                ]
                summary[str(threads)][f] = magnitude(ranges)
            summary[str(threads)]["same_job_context"] = sum(
                len(set(re.sub("r[1-5]", "r", z["job"]) for z in rows)) == 1
                for rows, t, k, a in results
            )
        summary["cpu1_vs_cpu8"] = shifts(
            [
                (t + "/" + k + "/" + a, reps[d, t, k, a, 1, i], reps[d, t, k, a, 8, i])
                for t, k, a in keys
                for i in range(1, 6)
            ]
        )
        summary["main_vs_repeat"] = shifts(
            [
                (t + "/" + k + "/" + a, idx[d, t, k, a], reps[d, t, k, a, 1, i])
                for t, k, a in keys
                for i in range(1, 6)
            ]
        )
        out[d] = summary
    out["CPU_vs_CUDA"] = shifts(
        [
            (
                t + "/" + k + "/" + a,
                reps["cpu", t, k, a, c, i],
                reps["cuda", t, k, a, c, i],
            )
            for t, k, a in keys
            for c in [1, 8]
            for i in range(1, 6)
        ]
    )
    out["selected"] = {k: [r["key"] for r in v] for k, v in selected.items()}
    return out


def job_audit(tests, idx):
    report = {}
    for name, jobs in tests["jobs"].items():
        initial = [
            v for v in jobs if not re.search(r"_[0-9]+[ab]+$|_r[1-5][ab]+$", v["job"])
        ]
        rejected = [m for m in jobs if m["exit_code"] and "children" not in m]
        failures = [
            dict(
                target=v["target"],
                job=v["job"],
                n=len(v["inputs"]),
                exit_code=v["exit_code"],
                n_scores=v["n_scores"],
                n_output=v["n_output"],
            )
            for v in initial
            if "children" in v
        ]
        report[name] = dict(
            invocations=len(jobs),
            return_codes=counts(v["exit_code"] for v in jobs),
            original=len(initial),
            initial_return_codes=counts(v["exit_code"] for v in initial),
            split_for_recovery=failures,
            rejected=counts(",".join(v["indications"]) for v in rejected),
            output_rows=sum(len(v["rows"]) for v in jobs),
            batch_warning_counts=sum(v["warnings"] for v in jobs if v["rows"]),
        )
    for dev, rows in tests["without_writer"].items():
        assert len(rows) == 6
        out = {}
        for r in rows:
            t, a = r["target"], r["route"]
            pairs = []
            if r["exit_code"] == 0:
                assert len(r["scores"]) == len(r["inputs"]) == 256
                for (k, route), v in zip(r["inputs"], r["scores"], strict=True):
                    assert a == route
                    pairs.append((k, idx[dev, t, k, a], v))
            out[t + "_" + a] = dict(
                exit_code=r["exit_code"],
                emitted=len(r["scores"]),
                vs_export=shifts(pairs),
            )
        report["no_writer_" + dev] = out
    return report


def table_a(reg, idx, rank, valence_columns):
    extra = list(next(iter(valence_columns.values())))
    buf = io.StringIO(newline="")
    writer = None
    for r in reg:
        t, k = r["target"], r["key"]
        islit = t in TARGETS
        for a in ROUTES:
            v = {
                y: r.get(y)
                for y in (
                    "target",
                    "key",
                    "group",
                    "cid",
                    "name",
                    "active",
                    "macrocycle",
                    "net_charge",
                    "n_heavy",
                    "source_sha256",
                    "heavy_xyz_sha256",
                )
            }
            v.update(
                sids="|".join(map(str, r.get("sids", []))),
                route=a,
                input_sha256=r["digests"][FN[a]],
                input_atoms_match=r["obabel_same_xyz"] if a == "obabel" else True,
                common_lit=bool((("cuda", t, k, a, "common", "CNNscore") in rank))
                if islit
                else None,
            )
            for d in DEVICES:
                rec = idx[d, t, k, a]
                base = idx[d, t, k, "template"]
                for field in (
                    "job",
                    "exit_code",
                    "output_charge",
                    "output_heavy_sha256",
                    "n_output_heavy",
                    "export_sha256",
                ):
                    v[d + "_" + field] = rec.get(field)
                for f in FIELDS:
                    v[d + "_" + f] = rec.get(f)
                    v[d + "_delta_" + f] = (
                        sub(rec[f], base[f], f) if f in rec and f in base else None
                    )
                    v[d + "_rank_" + f] = rank.get((d, t, k, a, "common", f))
            if a == "obabel":
                v.update(valence_columns.get((t, k), {}))
            if writer is None:
                writer = csv.DictWriter(
                    buf, fieldnames=list(v) + extra, lineterminator="\n"
                )
                writer.writeheader()
            writer.writerow(v)
    return buf.getvalue()


def build_a(tests, archive, e, check=None):
    idx, reps = validated_trials(archive, tests, e)
    reg = tests["registry"]
    rows = [r for r in reg if r["group"] == "lit"]
    rank = {}
    scores = {
        d: {t: screen(reg, idx, d, t, rank, check) for t in TARGETS} for d in DEVICES
    }
    summaries = {}
    groups = {t: [r for r in rows if r["target"] == t] for t in TARGETS}
    groups["lit_all"] = rows
    groups.update(
        {
            g: [r for r in reg if r["group"] == g]
            for g in (
                "potency",
                "parent",
                "matched",
                "stereo_control",
                "charge_control",
            )
        }
    )
    for dev in DEVICES:
        summary = {}
        for name, rs in groups.items():
            routes = TOPO if dev == "cuda" and name in (*TARGETS, "lit_all") else ROUTES
            summary[name] = {a: format_summary(rs, idx, dev, a) for a in routes}
        summaries[dev] = summary
    chemistry = {d: chemistry_controls(reg, idx, d) for d in DEVICES}
    parser = {}
    for name, rs in groups.items():
        parser[name] = dict(
            n=len(rs),
            obabel_exit=counts(r["obabel_rc"] for r in rs),
            obabel_warnings=sum(r["obabel_warning"] for r in rs),
            same_element_xyz=sum(r["obabel_same_xyz"] for r in rs),
            has_dummy=sum(bool(r["obabel_dummy_atoms"]) for r in rs),
            transfer_net_charge_changed=sum(
                r["net_charge"] != r["obabel_net_charge"] for r in rs
            ),
            graph_deserialized=counts(
                (
                    "unsanitizable"
                    if r["obabel_graph"] is None
                    else "same"
                    if r["obabel_graph_match"]
                    else "different"
                )
                for r in rs
            ),
            inactive_or_active_rejected=counts(
                r.get("active", "not_assay")
                for r in rs
                if "error" in idx["cuda", r["target"], r["key"], "pdbqt"]
            ),
        )
    cross = {}
    for a in ROUTES:
        pairs = []
        for r in reg:
            t, k = r["target"], r["key"]
            x, y = [idx[d, t, k, a] for d in ("cpu", "cuda")]
            assert x["exit_code"] == y["exit_code"]
            if "error" in x:
                continue
            assert (
                x["output_heavy_sha256"] == y["output_heavy_sha256"]
                and x["output_charge"] == y["output_charge"]
            )
            pairs.append((t + "/" + k, x, y))
        cross[a] = shifts(pairs)
    valence_control, valence_columns = valence_audit(tests, idx, rank, check)
    summary = dict(
        schema="W11-A.2",
        valence_control=valence_control,
        seed=SEED,
        environment=tests["environment"],
        input_sha256=tests["sources"],
        receptor_sha256=tests["receptors"],
        jobs=job_audit(tests, idx),
        counts=counts(r["group"] for r in reg),
        formats=summaries,
        assay=scores,
        chemistry=chemistry,
        conversions=parser,
        neutral_charge=charge_audit(tests["neutral"]),
        reproducibility=repeat_summary(reg, idx, reps),
        identical_command=fixed_audit(tests, idx),
        one_at_a_time=case_audit(tests, idx),
        atom_type_control=matched_type_audit(tests, archive, idx),
        PKM2_boundary=boundary_audit(tests, idx, rank),
        input_geometry=geometry_audit(tests, archive, e, idx, rank),
        cpu_vs_cuda=cross,
        protocol=dict(
            score="Default score_only with verbose CNN output and no minimization",
            positive="W8 target manifest active",
            common="Intersection across all four routes with matching input and exported heavy-element coordinates",
            full_failure_last="Failed entries placed last in manifest order only for sensitivity",
            directions={
                "CNNscore": "descending",
                "CNNaffinity": "descending",
                "Affinity": "ascending",
            },
            ties="manifest index ascending",
            alpha=ALPHA,
            fractions="ceil for W8 primary. Floor endpoints and all first 100 integer budgets provided for sensitivity.",
            thresholds="strict absolute shifts using printed decimal precision",
            roundtrip="Feed scored SDF directly into a second scoring pass",
            stereo="Only pairs with both coordinate identities verified give interpretable stereo controls. Each isomer was docked separately.",
        ),
    )
    return summary, table_a(reg, idx, rank, valence_columns)


def equal(a, b, where="root"):
    if a == b:
        return
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        for k, v in a.items():
            equal(v, b[k], where + "/" + str(k))
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for j, v in enumerate(a):
            equal(v, b[j], where + "/" + str(j))
    elif (
        isinstance(a, float)
        and isinstance(b, float)
        and math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)
    ):
        return
    else:
        raise ValueError((where, str(a)[:120], str(b)[:120]))


def report(args):
    from rdkit.ML.Scoring.Scoring import CalcBEDROC

    out = args.out
    tests = collect_a(args)
    pack(out / TRIALS, tests)
    results, table = build_a(tests, unpack(out / FROZEN), args.evidence, CalcBEDROC)
    (out / TABLE).write_text(table)
    results["file_sha256"] = {p: digest(out / p) for p in (TRIALS, TABLE, FROZEN)}
    results["BEDROC_RDKIT_abs_tolerance"] = 1e-12
    write(out / DATA, results)
    verify(args)


def verify(args):
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    out = args.out
    results = read(out / DATA)
    if (out / LABEL_CHECK).exists():
        equal(read(out / LABEL_CHECK), label_sources(args.evidence))
    assert results["environment"]["gnina"]["entry_sha256"] == GNINA_SHA
    assert results.pop("BEDROC_RDKIT_abs_tolerance") == 1e-12
    for p, h in results.pop("file_sha256").items():
        assert digest(out / p) == h, p
    new, table = build_a(unpack(out / TRIALS), unpack(out / FROZEN), args.evidence)
    equal(results, new)
    assert (out / TABLE).read_bytes() == table.encode()
    assert table.count("\n") == 1 + 3898 * 4
    print(
        "W11 A verified | 3,898 inputs | 15,592 route rows | both devices | assay, chemistry, charge, replay and round-trip summaries"
    )


def fixed_one(job):
    w, t, group, name, cpu, threads, entries = job
    d = w / "ligands" / t
    cmd = [
        gnina(),
        "--cpu",
        str(threads),
        "--seed",
        str(SEED),
        "--score_only",
        "--cnn_verbose",
        "-r",
        "rec.pdbqt",
    ]
    if cpu:
        cmd += ["--no_gpu"]
    for k, a, h in entries:
        f = k + "/" + FN[a]
        assert digest(d / f) == h
        cmd += ["-l", f]
    rc, log = command(cmd, d, threads)
    scores = parse_scores(log)
    rc.update(
        target=t,
        job=name,
        threads=threads,
        cpu_only=cpu,
        inputs=entries,
        scores=scores,
        indications=issue(log),
    )
    write(w / "fixed" / group / (t + "_" + name + ".json"), rc)
    return t, name, rc["exit_code"], len(scores)


def fixed(args):
    gn_env_check()
    jobs = list(replay_jobs(args, read(args.work / "registry.json")))
    if args.cpu and args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for r in pool.map(fixed_one, jobs):
                print(r, flush=True)
    else:
        for j in jobs:
            print(fixed_one(j), flush=True)


def fixed_audit(tests, idx):
    reg = tests["registry"]
    rep = {}
    row_counts = {}
    for dev, jobs in tests["fixed"].items():
        assert len(jobs) == 40
        row_counts[dev] = counts(q["exit_code"] for q in jobs)
        for task in jobs:
            t = task["target"]
            m = re.fullmatch(r"t([18])_r([1-5])", task["job"])
            assert (
                m
                and task["threads"] == int(m[1])
                and task["cpu_only"] == (dev == "cpu")
            )
            if task["exit_code"] or len(task["scores"]) != len(task["inputs"]):
                continue
            for (k, a, h), s in zip(task["inputs"], task["scores"], strict=True):
                r = idx[dev, t, k, a]
                assert (
                    r["input_sha256"] == h
                    and abs(r["Affinity"] - s["Affinity"]) <= 0.00002
                ), (t, k, a)
                rep[dev, t, k, a, int(m[1]), int(m[2])] = {**s, "job": task["job"]}
    stats = dict(return_codes=row_counts, n_valid=len(rep))
    if len(rep) == 2560:
        stats["matched"] = repeat_summary(reg, idx, rep)
    return stats


PIVOTS = {
    "TP53": [
        "l0684",
        "l0760",
        "l0649",
        "l0507",
        "l0576",
        "l0579",
        "l0773",
        "l0898",
        "l0758",
    ],
    "MTORC1": ["l0362", "l0067", "l0447", "l1070", "l0485"],
    "PKM2": [
        "l0097",
        "l0186",
        "l1178",
        "l0402",
        "l0688",
        "l0762",
        "l0764",
        "l0904",
        "l1061",
        "l1224",
        "l1383",
        "l0432",
    ],
}


def individual_call(job):
    w, row, q, cpu = job
    t = row["target"]
    k = row["key"]
    d = w / "ligands" / t / k
    meta = render((w, row, q))
    out = w / "individual" / t / k
    out.mkdir(parents=True, exist_ok=True)
    r = dict(
        target=t,
        key=k,
        sids=row["sids"],
        active=row["active"],
        input_heavy_sha256=meta["heavy_xyz_sha256"],
        expected_charge=meta["net_charge"],
        routes={},
        cpu_only=cpu,
    )
    for a in (*ROUTES, "from_template", "from_pdbqt"):
        f = d / FN[a] if a in ROUTES else out / (a[5:] + ".sdf")
        fn = out / (a + ".sdf")
        cmd = [
            gnina(),
            "--cpu",
            "1",
            "--seed",
            str(SEED),
            "--score_only",
            "--cnn_verbose",
            "-r",
            "../rec.pdbqt",
            "-l",
            os.path.relpath(f, d),
            "-o",
            os.path.relpath(fn, d),
        ]
        if cpu:
            cmd += ["--no_gpu"]
        rc, log = command(cmd, d)
        body = fn.read_text() if fn.exists() else ""
        rc.update(
            input_sha256=digest(f), output_sha256=sha(body), indications=issue(log)
        )
        if rc["exit_code"] == 0:
            (score,) = parse_scores(log)
            assert body.count("$$$$") == 1
            rc.update(**score, **exported(body))
        r["routes"][a] = rc
    write(out / "case.json", r)
    return r


def case(args):
    """One-case MRE from the frozen W8 inputs. No preprocessed archive or model download needed."""
    w = args.work / ("single_cpu" if args.cpu else "single_cuda")
    gn_env_check()
    lib = unpack(args.out / FROZEN)["lit"]
    wanted = (
        {t + "/" + k for t, ks in PIVOTS.items() for k in ks}
        if args.group == "all"
        else set(args.group.split(","))
    )
    jobs = []
    for t in TARGETS:
        put_receptor(w, t, lib[t]["receptor"])
    for row, q in items_lit(args.evidence, lib):
        if row["target"] + "/" + row["key"] in wanted:
            jobs.append((w, row, q, args.cpu))
    assert len(jobs) == len(wanted)
    with ProcessPoolExecutor(max_workers=args.jobs if args.cpu else 1) as pool:
        results = list(pool.map(individual_call, jobs))
    write(w / "cases.json", results)
    for r in results:
        print(
            r["target"],
            r["key"],
            {k: v.get("CNNscore", v["exit_code"]) for k, v in r["routes"].items()},
        )


def case_audit(tests, idx):
    rows = tests["individual"]
    assert {(r["target"], r["key"]) for r in rows} == {
        (t, k) for t, v in PIVOTS.items() for k in v
    }
    summary = {}
    for route in (*ROUTES, "from_template", "from_pdbqt"):
        pairs = []
        for v in rows:
            t, k = v["target"], v["key"]
            result = v["routes"][route]
            assert v["cpu_only"] and result["exit_code"] == 0
            if route in ROUTES:
                assert result["input_sha256"] == idx["cpu", t, k, route]["input_sha256"]
                pairs.append((t + "/" + k, idx["cpu", t, k, route], result))
            else:
                assert result["input_sha256"] == v["routes"][route[5:]]["output_sha256"]
                pairs.append((t + "/" + k, idx["cuda", t, k, route], result))
        summary[route] = shifts(pairs)
    return dict(independent_CPU=rows, vs_batch_CPU_primary_CUDA_refeed=summary)


def typetest(args):
    """Post hoc file conversion control, applying only atom types re-exported by the template route."""
    from rdkit import Chem

    gn_env_check()
    w = args.work
    pattern = "O=c1c(=O)c(N)c1N"
    probe = Chem.MolFromSmarts(pattern)
    findings = []
    for row in read(w / "registry.json"):
        if row["group"] != "lit" or not Chem.MolFromSmiles(
            row["smiles"]
        ).HasSubstructMatch(probe):
            continue
        t, k = row["target"], row["key"]
        d = w / "ligands" / t / k
        out = w / "types" / t / k
        out.mkdir(exist_ok=True, parents=True)
        q = (d / "raw.pdbqt").read_text()
        assert sha(q) == row["digests"]["raw.pdbqt"]
        m = restore(q)
        hit = m.GetSubstructMatch(probe)
        ring = {
            tuple(round(v, 3) for v in m.GetConformer().GetAtomPosition(hit[i]))
            for i in (1, 2, 4, 6)
        }

        def at(l):
            return tuple(float(l[i : i + 8]) for i in (30, 38, 46))

        def mapping(ligand):
            return {
                at(l): l[76:].strip()
                for l in ligand.splitlines()
                if l.startswith(("ATOM", "HETATM"))
            }

        item = dict(
            target=t,
            key=k,
            smiles=row["smiles"],
            active=row["active"],
            cut=row["macrocycle"],
            input_sha256=sha(q),
        )
        findings.append(item)
        if row["macrocycle"]:
            continue

        def evaluate(f, label):
            dst = out / (label + ".pdbqt")
            rc, log = command(
                [
                    gnina(),
                    "--no_gpu",
                    "--cpu",
                    "1",
                    "--seed",
                    str(SEED),
                    "--score_only",
                    "--cnn_verbose",
                    "-r",
                    "../rec.pdbqt",
                    "-l",
                    os.path.relpath(f, d),
                    "-o",
                    os.path.relpath(dst, d),
                ],
                d,
            )
            assert rc["exit_code"] == 0 and dst.exists()
            (s,) = parse_scores(log)
            item[label] = dict(
                **rc, **s, input_sha256=digest(f), output_sha256=digest(dst)
            )
            return mapping(dst.read_text())

        tm = evaluate(d / "template.sdf", "template")
        raw = evaluate(d / "raw.pdbqt", "pdbqt")
        initial = mapping(q)
        changes = []
        text = []
        for l in q.splitlines(keepends=True):
            if l.startswith(("ATOM", "HETATM")) and at(l) in ring:
                v = at(l)
                assert initial[v] == raw[v] and initial[v] == "A" and tm[v] == "C"
                changes.append([int(l[6:11]), *v, initial[v], tm[v]])
                l = l[:76] + l[76:].replace("A", "C", 1)
            text.append(l)
        assert len(changes) == 4
        alt = "".join(text)
        assert pdbqt_xyz(q) == pdbqt_xyz(alt)
        f = out / "typed_input.pdbqt"
        f.write_text(alt)
        typ = evaluate(f, "diagnostic")
        assert all(typ[x] == tm[x] for x in ring)
        item.update(
            atom_differences=changes,
            other_common_type_differences=sum(
                raw[x] != tm[x] for x in raw.keys() & tm.keys() if x not in ring
            ),
            unchanged_heavy_sha256=stable(pdbqt_xyz(alt)),
        )
        print(
            t,
            k,
            changes,
            [
                (s, item[s]["CNNscore"], item[s]["CNNaffinity"])
                for s in ("template", "pdbqt", "diagnostic")
            ],
            flush=True,
        )
    write(w / "types.json", dict(post_hoc_smarts=pattern, hits=findings))


def matched_type_audit(a, archive, idx):
    at = a["atom_types"]
    changed = set()
    for v in at["hits"]:
        t, k = v["target"], v["key"]
        if v["cut"]:
            continue
        changed.add((t, k))
        q = first(archive["lit"][t]["firsts"][int(k[1:])])
        assert sha(q) == v["input_sha256"]
        wanted = {i for i, *_ in v["atom_differences"]}
        out = []
        for l in q.splitlines(keepends=True):
            if l.startswith(("ATOM", "HETATM")) and int(l[6:11]) in wanted:
                l = l[:76] + l[76:].replace("A", "C", 1)
            out.append(l)
        assert sha("".join(out)) == v["diagnostic"]["input_sha256"]
        assert len(wanted) == 4 and stable(pdbqt_xyz(q)) == v["unchanged_heavy_sha256"]
        for route in ("template", "pdbqt"):
            parent = idx["cpu", t, k, route]
            assert v[route]["input_sha256"] == parent["input_sha256"]
            assert all(abs(v[route][f] - parent[f]) < 1e-5 for f in FIELDS)
    observed = {
        (r["target"], r["key"])
        for r in a["registry"]
        if r["group"] == "lit"
        and r["obabel_same_xyz"]
        and abs(
            idx["cuda", r["target"], r["key"], "template"]["CNNaffinity"]
            - idx["cuda", r["target"], r["key"], "pdbqt"]["CNNaffinity"]
        )
        > 0.5
    }
    assert observed == changed
    return at


def probe(args):
    """Sample the leased device during the concurrent CUDA fixed-command replays."""
    import pynvml as nv

    binary = gn_env_check().resolve()
    nv.nvmlInit()
    h = nv.nvmlDeviceGetHandleByIndex(int(os.environ["CUDA_VISIBLE_DEVICES"]))
    samples = []
    try:
        for _ in range(50):
            matching = []
            for p in nv.nvmlDeviceGetComputeRunningProcesses(h):
                proc = Path("/proc") / str(p.pid)
                try:
                    if (proc / "exe").readlink() == binary and b"--no_gpu" not in (
                        proc / "cmdline"
                    ).read_bytes():
                        matching.append(p.usedGpuMemory)
                except (FileNotFoundError, ProcessLookupError):
                    continue
            if matching:
                samples.append(
                    dict(
                        memory_bytes=sum(matching),
                        util_pct=nv.nvmlDeviceGetUtilizationRates(h).gpu,
                    )
                )
            time.sleep(0.2)
    finally:
        nv.nvmlShutdown()
    if not any(v["util_pct"] for v in samples):
        raise RuntimeError(
            "No active GNINA sample. Run probe concurrently with CUDA fixed."
        )
    write(args.work / "gn_gpu_probe.json", samples)
    print(
        len(samples),
        max(v["memory_bytes"] for v in samples),
        max(v["util_pct"] for v in samples),
    )


BORDER = ("l0432", "l1120", "l1502", "l0707", "l0721")


def boundary(args):
    """Post hoc PKM2 diagnostic. Five independent CLI processes per backend, without any structure writer."""
    from rdkit import Chem

    w = args.work / "boundary"
    w.mkdir(exist_ok=True, parents=True)
    lib = unpack(args.out / FROZEN)["lit"]
    rows = {
        r["key"]: q
        for r, q in items_lit(args.evidence, lib)
        if r["target"] == "PKM2" and r["key"] in BORDER
    }
    (w / "rec.pdbqt").write_text(lib["PKM2"]["receptor"])
    binary = gn_env_check()
    cmd = [
        str(binary),
        "--cpu",
        "1",
        "--seed",
        str(SEED),
        "--score_only",
        "--cnn_verbose",
        "-r",
        "rec.pdbqt",
    ]
    if args.cpu:
        cmd.append("--no_gpu")
    probes = []
    for k in BORDER:
        q = rows[k]
        m = restore(q)
        data = {"template": sdf_block(m, k), "pdbqt": q}
        if k == "l0432":
            mapping = m.GetSubstructMatch(Chem.MolFromSmarts("O=c1c(=O)c(N)c1N"))
            centers = {
                tuple(round(v, 3) for v in m.GetConformer().GetAtomPosition(mapping[i]))
                for i in (1, 2, 4, 6)
            }
            output = []
            for l in q.splitlines(keepends=True):
                if (
                    l.startswith(("ATOM", "HETATM"))
                    and tuple(float(l[i : i + 8]) for i in (30, 38, 46)) in centers
                ):
                    assert l[76:].strip() == "A"
                    l = l[:76] + l[76:].replace("A", "C", 1)
                output.append(l)
            data["diagnostic"] = "".join(output)
        for a, src in data.items():
            name = f"{k}_{a}." + ("sdf" if a == "template" else "pdbqt")
            (w / name).write_text(src)
            xyz = sdf_xyz(src) if a == "template" else pdbqt_xyz(src)
            assert xyz == pdbqt_xyz(q)
            probes.append(
                dict(key=k, route=a, input_sha256=sha(src), heavy_sha256=stable(xyz))
            )
            cmd.extend(["-l", name])
    runs = []
    for i in range(5):
        rc, log = command(cmd, w)
        vals = parse_scores(log)
        assert rc["exit_code"] == 0 and len(vals) == len(probes)
        runs.append(dict(**rc, scores=vals, indications=issue(log)))
        print(
            "cpu" if args.cpu else "cuda",
            i,
            [(p["key"], p["route"], s["CNNaffinity"]) for p, s in zip(probes, vals)][
                :7
            ],
            flush=True,
        )
    write(
        w / ("cpu.json" if args.cpu else "cuda.json"),
        dict(cpu=args.cpu, probes=probes, runs=runs),
    )


def boundary_audit(tests, idx, rank):
    result = {}
    control = next(
        row
        for row in tests["atom_types"]["hits"]
        if row["target"] == "PKM2" and row["key"] == "l0432"
    )
    for d, panel in tests["boundary"].items():
        strict = [
            r
            for r in tests["registry"]
            if r["target"] == "PKM2"
            and (d, "PKM2", r["key"], "pdbqt", "common", "CNNaffinity") in rank
        ]
        assert len(strict) == 1510
        assert panel["cpu"] == (d == "cpu") and len(panel["runs"]) == 5
        trials = []
        for trial in panel["runs"]:
            assert trial["exit_code"] == 0
            values = {}
            for p, v in zip(panel["probes"], trial["scores"], strict=True):
                k, a = p["key"], p["route"]
                assert (
                    p["heavy_sha256"]
                    == idx[d, "PKM2", k, "template"]["output_heavy_sha256"]
                )
                expected = (
                    control["diagnostic"] if a == "diagnostic" else idx[d, "PKM2", k, a]
                )
                assert p["input_sha256"] == expected["input_sha256"]
                values[k, a] = v
            assert set(values) == {
                (k, a) for k in BORDER for a in ("template", "pdbqt")
            } | {("l0432", "diagnostic")}
            # Every score used here was measured. Only the four type fields on one pose change in this ranking.
            changes = {}
            for condition in ("template", "pdbqt", "diagnostic"):

                def get(r):
                    k = r["key"]
                    a = (
                        condition
                        if condition != "diagnostic" or k == "l0432"
                        else "pdbqt"
                    )
                    if k in BORDER:
                        return values[k, a]
                    return idx[d, "PKM2", k, a]

                metrics, order = ranks(strict, get, "CNNaffinity")
                changes[condition] = dict(
                    metrics=metrics,
                    order_sha256=stable(order),
                    ranks={k: order.index(k) + 1 for k in BORDER},
                )
            trials.append(changes)
        result[d] = dict(
            **panel,
            reranked=trials,
            identical_scores=all(
                v["scores"] == panel["runs"][0]["scores"] for v in panel["runs"]
            ),
        )
    return result


def coordinate_checks(w, reg):
    """Chirality-aware graph check. An assigned center at an unspecified input site is allowed."""
    from rdkit import Chem

    records = []
    for row in reg:
        t, k = row["target"], row["key"]
        a = row["template_smiles"]
        b = row["coordinate_smiles"]
        if a == b:
            status = "same"
        else:
            query, actual = map(Chem.MolFromSmiles, (a, b))
            assert (
                actual.GetNumHeavyAtoms() == query.GetNumHeavyAtoms()
                and actual.HasSubstructMatch(query, useChirality=False)
            )
            status = (
                "additional"
                if actual.HasSubstructMatch(query, useChirality=True)
                else "conflict"
            )
        cut = {}
        if row.get("macrocycle"):
            d = w / "ligands" / t / k
            q = (d / "raw.pdbqt").read_text()
            template = (d / "template.sdf").read_text()
            assert sha(template) == row["digests"]["template.sdf"]
            mol = Chem.MolFromMolBlock(template, removeHs=False, sanitize=False)
            points = mol.GetConformer().GetPositions()
            for label, _, p in cut_points(q):
                i, j = [
                    next(ii for ii, z in enumerate(points) if math.dist(z, xyz) < 1e-5)
                    for xyz in p
                ]
                bond = mol.GetBondBetweenAtoms(i, j)
                assert bond is not None and bond.GetBondTypeAsDouble() == 1
                assert all(mol.GetAtomWithIdx(u).GetAtomicNum() == 6 for u in (i, j))
                cut[label] = dict(
                    template_atoms=[i, j], length_A=math.dist(points[i], points[j])
                )
        records.append(dict(target=t, key=k, status=status, cut=cut))
    return records


def cut_points(q):
    markers = collections.defaultdict(list)
    for l in q.splitlines():
        if l.startswith(("ATOM", "HETATM")) and re.fullmatch(r"CG\d+", l[76:].strip()):
            markers[l[76:].strip()].append(
                (int(l[6:11]), [float(l[i : i + 8]) for i in (30, 38, 46)])
            )
    for label, pairs in markers.items():
        assert len(pairs) == 2
        yield label, [i for i, _ in pairs], [p for _, p in pairs]


def geometry_audit(tests, archive, e, idx, rank):
    lit = read(e / LIT)["targets"]
    check = tests["coordinate_checks"]
    summary = {}
    conflicts = []
    cuts = []
    source = {
        t: {r["index"]: r["input_distances_A"] for r in v["cut_ligands"]}
        for t, v in lit.items()
    }
    probes = {
        t: next(r for r in v["runs"] if r["run"] == "t1_b64_r1") for t, v in lit.items()
    }
    for r, checkrow in zip(tests["registry"], check, strict=True):
        t, k = r["target"], r["key"]
        assert r["source_graph_match"] and (t, k) == (
            checkrow["target"],
            checkrow["key"],
        )
        status = checkrow["status"]
        assert (status == "same") == (r["template_smiles"] == r["coordinate_smiles"])
        if status == "conflict":
            conflicts.append(
                dict(
                    target=t,
                    key=k,
                    template=r["template_smiles"],
                    coordinates=r["coordinate_smiles"],
                    input_sha256=r["digests"]["raw.pdbqt"],
                    strict=r["obabel_same_xyz"],
                )
            )
        assert bool(checkrow["cut"]) == bool(r.get("macrocycle"))
        if not checkrow["cut"]:
            continue
        j = r["rank_id"]
        q = first(archive["lit"][t]["firsts"][j])
        stored = next(
            v["distances_A"] for v in probes[t]["closure_probe"] if v["index"] == j
        )
        distances = {}
        for label, serials, xyz in cut_points(q):
            h = checkrow["cut"][label]
            length = math.dist(*xyz)
            assert (
                abs(h["length_A"] - length) < 1e-6
                and abs(stored[label] - length) < 1e-6
            )
            distances[label] = dict(
                **h, input_length_A=source[t][j][label], pdbqt_serials=serials, xyz=xyz
            )
        assert distances.keys() == stored.keys() == checkrow["cut"].keys()
        alert = max(z["length_A"] for z in distances.values()) > 2
        assert alert == (j in probes[t]["closure_alerts"])
        measurements = {}
        for dev in DEVICES:
            sample = idx[dev, t, k, "template"]
            assert (
                "error" not in sample
                and sample["output_heavy_sha256"] == r["heavy_xyz_sha256"]
            )
            measurements[dev] = dict(
                scores={f: sample[f] for f in FIELDS},
                ranks={
                    f: rank[dev, t, k, "template", "full_failure_last", f]
                    for f in FIELDS
                },
                verbatim_export_xyz=True,
            )
        cuts.append(
            dict(
                target=t,
                key=k,
                sids=r["sids"],
                active=r["active"],
                distances=distances,
                over_2A=alert,
                template_sha256=r["digests"]["template.sdf"],
                template=measurements,
            )
        )
    for g in sorted(set(r["group"] for r in tests["registry"])):
        summary[g] = counts(
            v["status"] for r, v in zip(tests["registry"], check) if r["group"] == g
        )
    flagged = [v for v in cuts if v["over_2A"]]
    return dict(
        coordinate_stereo=summary,
        conflicts=conflicts,
        cut_records=cuts,
        over_2A=len(flagged),
        over_2A_active=sum(r["active"] for r in flagged),
        top100={
            d: {
                f: [
                    r["target"] + "/" + r["key"]
                    for r in flagged
                    if r["template"][d]["ranks"][f] <= 100
                ]
                for f in FIELDS
            }
            for d in DEVICES
        },
        definition="W8 closure screen above 2 A on the original marked C-C bond, checked on the recovered SDF. A shorter distance is not a validity certificate.",
    )


def default_valence(block):
    """Diagnostic only. In V2000, vvv=0 delegates valence to the default model."""
    ls = block.splitlines(keepends=True)
    assert "V2000" in ls[3]
    changed = []
    for i in range(4, 4 + int(ls[3][:3])):
        line = ls[i]
        val = int(line[48:51])
        if val:
            changed.append([i - 4, line[31:34].strip(), val])
            ls[i] = line[:48] + "  0" + line[51:]
    return "".join(ls), changed


def valence(args):
    """Run a CPU intervention on unchanged, experimental poses only when the chemical identity is restored."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    gn_env_check()
    assert args.cpu
    w = args.work
    reg = read(w / "registry.json")
    entries = []
    jobs = []
    for t in TARGETS:
        eligible = []
        for r in reg:
            if r["target"] != t or not r["obabel_same_xyz"]:
                continue
            k = r["key"]
            d = w / "ligands" / t / k
            orig = (d / "ob.sdf").read_text()
            assert sha(orig) == r["digests"]["ob.sdf"]
            block, fields = default_valence(orig)
            assert stable(sdf_xyz(block)) == r["heavy_xyz_sha256"]
            assert sdf_charge(block) == sdf_charge(orig)
            mol = Chem.MolFromMolBlock(block, removeHs=False, sanitize=False)
            label = None
            if (
                mol is not None
                and Chem.SanitizeMol(mol, catchErrors=True)
                == Chem.SanitizeFlags.SANITIZE_NONE
            ):
                label = coord_label(mol)
            match = label == r["coordinate_smiles"]
            use = bool(fields) and match
            entries.append(
                dict(
                    target=t,
                    key=k,
                    original=orig,
                    columns=fields,
                    coordinate_smiles=label,
                    same_identity=match,
                    eligible=use,
                    input_sha256=sha(block),
                )
            )
            if use:
                (d / "default_v.sdf").write_text(block)
                eligible.append((k, k + "/default_v.sdf", sha(block)))
        print(t, "identity-matched valence controls", len(eligible), flush=True)
        for i in range(0, len(eligible), args.chunk):
            jobs.append(
                (
                    w,
                    t,
                    "valence_cpu",
                    f"valence_{i:04d}",
                    True,
                    1,
                    eligible[i : i + args.chunk],
                )
            )
    assert len(entries) == 3608
    write(w / "valence_inputs.json", entries)
    run_jobs(args, jobs)


def collect_valence(w):
    trials = []
    for f in sorted((w / "scores" / "valence_cpu").glob("*/*.json")):
        j = read(f)
        sdf = f.with_suffix(".sdf")
        assert j["output_sha256"] == (digest(sdf) if sdf.exists() else sha(b""))
        if j["rows"] and not j["exit_code"]:
            for r, block in zip(
                j["rows"], sdf.read_text().split("$$$$\n")[:-1], strict=True
            ):
                r["export_sha256"] = sha(block + "$$$$\n")
        trials.append(j)
    return dict(
        entries=read(w / "valence_inputs.json"),
        jobs=trials,
        individual=read(w / "valence_case/results.json"),
    )


def valence_audit(tests, idx, rank, bedroc=None):
    """Template-informed positive control, not a repair algorithm."""
    reg = {
        (r["target"], r["key"]): r
        for r in tests["registry"]
        if r["target"] in TARGETS and r["obabel_same_xyz"]
    }
    obs = tests["valence"]
    meta = {}
    selected = {}
    for v in obs["entries"]:
        t, k = v["target"], v["key"]
        r = reg[t, k]
        assert (t, k) not in meta and (
            "cpu",
            t,
            k,
            "obabel",
            "common",
            "CNNscore",
        ) in rank
        assert sha(v["original"]) == r["digests"]["ob.sdf"]
        b, fields = default_valence(v["original"])
        assert fields == v["columns"] and sha(b) == v["input_sha256"]
        assert stable(sdf_xyz(b)) == r["heavy_xyz_sha256"]
        assert sdf_charge(b) == sdf_charge(v["original"]) == r["obabel_net_charge"]
        assert v["same_identity"] == (v["coordinate_smiles"] == r["coordinate_smiles"])
        assert v["eligible"] == (bool(fields) and v["same_identity"])
        meta[t, k] = v
        if v["eligible"]:
            selected[t, k] = r
    assert meta.keys() == reg.keys() and len(meta) == 3608
    scored = {}
    for j in obs["jobs"]:
        t = j["target"]
        assert j["cpu_only"] and j["threads"] == 1
        if "children" in j:
            assert not j["rows"]
            continue
        assert j["exit_code"] == 0 and j["n_scores"] == j["n_output"] == len(
            j["inputs"]
        )
        for (k, file), s in zip(j["inputs"], j["rows"], strict=True):
            assert s["key"] == k and s["route"] == file == k + "/default_v.sdf"
            assert s["input_sha256"] == meta[t, k]["input_sha256"]
            assert s["output_heavy_sha256"] == selected[t, k]["heavy_xyz_sha256"]
            assert (t, k) not in scored and all(math.isfinite(s[f]) for f in FIELDS)
            scored[t, k] = dict(**s, job=j["job"], exit_code=j["exit_code"])
    assert scored.keys() == selected.keys()
    report = dict(
        design="CPU valence diagnostic on the four-route intersection. Revert only the V2000 vvv fields (columns 49-51) to default. Rescore only if the canonical isomeric SMILES from the resulting 3D structure matches the template pose. No generic restoration guarantee.",
        process_exits=counts(j["exit_code"] for j in obs["jobs"]),
        partial_replacement="Use measured CPU diagnostic scores on eligible inputs, otherwise retain original CPU Open Babel scores. Rerank the full common denominator.",
        by_target={},
    )
    for name in (*TARGETS, "lit_all"):
        keys = [v for v in meta if v[0] == name or name == "lit_all"]
        ids = [v for v in keys if v in selected]

        def pairs(a, b):
            def get(v, route):
                return (
                    scored[v]
                    if route == "diagnostic"
                    else idx["cpu", v[0], v[1], route]
                )

            return [("/".join(v), get(v, a), get(v, b)) for v in ids]

        rec = dict(
            n=len(keys),
            with_fields=sum(bool(meta[v]["columns"]) for v in keys),
            unchanged=sum(not meta[v]["columns"] for v in keys),
            identity_failed=sum(not meta[v]["same_identity"] for v in keys),
            eligible=len(ids),
            active=sum(reg[v]["active"] for v in ids),
            changed_atoms=sum(len(meta[v]["columns"]) for v in ids),
            before=shifts(pairs("template", "obabel")),
            after=shifts(pairs("template", "diagnostic")),
            intervention=shifts(pairs("obabel", "diagnostic")),
        )
        report["by_target"][name] = rec
        if name == "lit_all":
            continue
        rows = [reg[v] for v in keys]
        labels = {r["key"]: r["active"] for r in rows}
        rec["screen"] = {}
        for f in FIELDS:
            trial = {}
            for a in ("template", "obabel", "partial"):

                def score(r):
                    k = r["key"]
                    if a == "partial":
                        return scored.get((name, k), idx["cpu", name, k, "obabel"])
                    return idx["cpu", name, k, a]

                m, o = ranks(rows, score, f)
                if bedroc:
                    assert (
                        abs(
                            bedroc([[labels[k]] for k in o], 0, ALPHA) - m["BEDROC80_5"]
                        )
                        < 1e-12
                    )
                trial[a] = (m, o)
            base, order = trial["template"]
            orig, oborder = trial["obabel"]
            m, o = trial["partial"]
            rec["screen"][f] = dict(
                metrics=m,
                order_sha256=stable(o),
                vs_template=turnover(m, o, base, order),
                vs_obabel=turnover(m, o, orig, oborder),
            )
    individuals = obs["individual"]
    assert (
        {x["key"] for x in individuals}
        == set(VALENCE_CASES)
        == set(
            report["by_target"]["TP53"]["screen"]["CNNscore"]["vs_obabel"]["top100"][
                "gained"
            ]
        )
    )
    report["independent_CPU"] = individuals
    report["individual_vs_batch"] = {}
    for a in ("template", "obabel", "diagnostic"):
        pairs = []
        for x in individuals:
            t, k = x["target"], x["key"]
            assert (
                t == "TP53"
                and x["sids"] == selected[t, k]["sids"]
                and x["changed_atoms"] == len(meta[t, k]["columns"])
            )
            b = scored[t, k] if a == "diagnostic" else idx["cpu", t, k, a]
            v = x["trials"][a]
            assert v["exit_code"] == 0 and b["input_sha256"] == v["input_sha256"]
            pairs.append((k, b, v))
        report["individual_vs_batch"][a] = shifts(pairs)
    columns = {}
    for v, m in meta.items():
        s = scored.get(v, {})
        columns[v] = dict(
            obabel_vvv_count=len(m["columns"]),
            valence_identity_match=m["same_identity"],
            valence_control_sha256=s.get("input_sha256"),
            cpu_valence_exit_code=s.get("exit_code"),
            **{"cpu_valence_" + f: s.get(f) for f in FIELDS},
        )
    return report, columns


VALENCE_CASES = ("l0507", "l0576", "l0773", "l0898")


def valence_case(args):
    """Replay the four re-entering TP53 actives, one ligand per CPU process, without an output writer."""
    from rdkit import Chem

    assert args.cpu
    w = args.work / "valence_case"
    binary = gn_env_check()
    lib = unpack(args.out / FROZEN)["lit"]
    t = "TP53"
    put_receptor(w, t, lib[t]["receptor"])
    rows = []
    for src, q in items_lit(args.evidence, lib):
        k = src["key"]
        if src["target"] != t or k not in VALENCE_CASES:
            continue
        r = render((w, src, q))
        d = w / "ligands" / t / k
        mod, fields = default_valence((d / "ob.sdf").read_text())
        mol = Chem.MolFromMolBlock(mod, removeHs=False)
        assert r["active"] and fields and coord_label(mol) == r["coordinate_smiles"]
        assert stable(sdf_xyz(mod)) == r["heavy_xyz_sha256"]
        (d / "default_v.sdf").write_text(mod)
        results = {}
        for a, f in (
            ("template", "template.sdf"),
            ("obabel", "ob.sdf"),
            ("diagnostic", "default_v.sdf"),
        ):
            rc, log = command(
                [
                    str(binary),
                    "--seed",
                    str(SEED),
                    "--no_gpu",
                    "--cpu",
                    "1",
                    "--score_only",
                    "--cnn_verbose",
                    "-r",
                    "../rec.pdbqt",
                    "-l",
                    f,
                ],
                d,
            )
            assert rc["exit_code"] == 0
            (s,) = parse_scores(log)
            results[a] = dict(**rc, **s, input_sha256=digest(d / f))
        print(
            k,
            r["sids"],
            "template, converted, default valence",
            *[v["CNNscore"] for v in results.values()],
            flush=True,
        )
        rows.append(
            dict(
                key=k,
                sids=r["sids"],
                target=t,
                changed_atoms=len(fields),
                trials=results,
            )
        )
    assert len(rows) == 4
    write(w / "results.json", rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "action",
        choices=[
            "verify",
            "labels",
            "prepare",
            "case",
            "typetest",
            "valence",
            "valence_case",
            "boundary",
            "dock",
            "boron",
            "assemble",
            "score",
            "repeat",
            "fixed",
            "probe",
            "isolated",
            "neutral",
            "roundtrip",
            "report",
        ],
    )
    p.add_argument("--work", type=Path, default=Path.cwd())
    p.add_argument("--evidence", type=Path, default=Path("evidence"))
    p.add_argument("--out", type=Path, default=Path("evidence/codex_w11"))
    p.add_argument("--litdir", type=Path)
    p.add_argument("--cifdir", type=Path)
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--group", default="all")
    p.add_argument("--chunk", type=int, default=256)
    p.add_argument("--cpu", action="store_true")
    args = p.parse_args()
    args.work = args.work.absolute()
    args.evidence = args.evidence.absolute()
    args.work.mkdir(exist_ok=True, parents=True)
    globals()[args.action](args)


if __name__ == "__main__":
    main()
