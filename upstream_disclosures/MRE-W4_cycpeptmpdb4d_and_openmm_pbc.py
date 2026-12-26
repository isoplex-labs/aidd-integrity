#!/usr/bin/env python3
"""Stream CycPeptMPDB-4D or replay the 3HTB imaging audit.

Run 'entry DATA_DIR 1533', 'audit DATA_DIR OUT_DIR --jobs 8', or 'pbc FRAMES.json'.
Inputs are read in place. Run with assertions enabled. No archive extraction.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import multiprocessing as mp
import re
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

BASE = "CycPeptMPDB-4D"
SOLVENTS = {"Water": "H2O", "Hexane": "Hexane"}
NAL2, NAL1 = "Cc2ccc3ccccc3c2", "Cc2cccc3ccccc23"
KEY = "CycPeptMPDB_ID"
ATOM_PATTERN = re.compile(rb"^ATOM  [^\r\n]+", re.M)
if not __debug__:
    raise RuntimeError("Run without -O to keep the audit assertions enabled.")


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_csv(path, records):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def filenames(r, solvent):
    stem = f"{r['Source']}_{r[KEY]}_{SOLVENTS[solvent]}"
    return [f"{solvent}/{kind}/{stem}{suffix}" for kind, suffix in
            [("Structures", "_Str.pdb"), ("Trajectories", "_Traj.pdb"), ("Logs", ".log")]]


def pdb_block(data):
    """Validate MODEL boundaries, atom order and element fields in every model."""
    raw = ATOM_PATTERN.findall(data)
    models = np.array([int(x) for x in re.findall(rb"^MODEL\s+(\d+)", data, re.M)])
    assert len(models) == data.count(b"ENDMDL") > 0 and b"HETATM" not in data
    assert b"CONECT" not in data and len(raw) % len(models) == 0
    n = len(raw) // len(models)
    assert all(len(line) == 78 for line in raw)
    dtype = [("id", "S30"), ("xyz", "S8", 3), ("other", "S22"), ("element", "S2")]
    a = np.frombuffer(b"".join(raw), dtype=dtype).reshape(-1, n)
    assert (a["id"] == a["id"][0]).all() and (a["element"] == a["element"][0]).all()
    assert all(part.count(b"\nATOM  ") == n for part in data.split(b"ENDMDL")[:-1])
    xyz = a["xyz"].astype(np.float64)
    assert np.isfinite(xyz).all()
    names = [line[12:16].strip().decode() for line in raw[:n]]
    missing = sum(not line[76:].strip() for line in raw[:n])
    # The atom names here use an organic alphabet. Check against all populated fields.
    elements = ["Cl" if name.upper() == "CL" else name[0] for name in names]
    assert all(not line[76:].strip() or line[76:].strip().decode() == e for line, e in zip(raw, elements))
    assert set(elements) <= {"C", "N", "O", "H", "Cl", "S"}, set(elements)
    return xyz, models, elements, [line[6:27] for line in raw[:n]], missing


def formula(elements):
    c = Counter(elements)
    return "".join(e + (str(c[e]) if c[e] > 1 else "") for e in ("C", "H", "Cl", "N", "O", "S") if c[e])


def graph(elements, edges):
    """Element-labelled adjacency only. No implied H, charges or bond orders."""
    from rdkit import Chem
    m = Chem.RWMol()
    for e in elements:
        a = Chem.Atom(e)
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for i, j in edges:
        m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    return m.GetMol()


def stripped(mol):
    return graph([a.GetSymbol() for a in mol.GetAtoms()],
                 [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()])


def isomorphisms(target, query):
    if (target.GetNumAtoms(), target.GetNumBonds()) != (query.GetNumAtoms(), query.GetNumBonds()):
        return ()
    # Equal vertex and edge counts make a full injective match an isomorphism.
    maps = target.GetSubstructMatches(query, uniquify=False, maxMatches=4097)
    assert len(maps) <= 4096, "graph symmetry exceeds exhaustive mapping bound"
    return maps


def signed_volumes(xyz, mol, mappings):
    """Use RDKit neighbour order. Evaluate all automorphisms before calling stereo errors."""
    from rdkit import Chem
    signs = {Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 1, Chem.ChiralType.CHI_TETRAHEDRAL_CW: -1}
    centers = [a for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert all(a.GetChiralTag() in signs and a.GetDegree() in (3, 4) for a in centers)
    indices = []
    for a in centers:
        nb = [b.GetIdx() for b in a.GetNeighbors()]
        indices.append(nb if len(nb) == 4 else nb + [a.GetIdx()])
    sign = np.array([signs[a.GetChiralTag()] for a in centers])
    choices = {}
    for perm in mappings:
        idx = np.asarray(perm)[indices]
        choices.setdefault(idx.tobytes(), (idx, perm))
    scores = []
    for idx, perm in choices.values():
        v = xyz[:, idx]
        det = np.linalg.det(v[:, :, :3] - v[:, :, 3:]) * sign
        scores.append((int((det <= 0).sum()), perm, det))
    _, perm, det = min(scores, key=lambda item: item[:2])
    clone = Chem.Mol(mol)
    Chem.RemoveStereochemistry(clone)
    conf = Chem.Conformer(len(perm))
    conf.Set3D(True)
    conf.SetPositions(xyz[0, list(perm)])
    clone.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(clone)
    for j, a in enumerate(centers):
        observed = clone.GetAtomWithIdx(a.GetIdx()).GetChiralTag()
        assert (observed == a.GetChiralTag()) == bool(det[0, j] > 0)
    return {
        "tetra_centers": len(centers), "tetra_checks": int(det.size),
        "tetra_mismatched_center_frames": int((det < 0).sum()),
        "tetra_degenerate_center_frames": int((det == 0).sum()),
        "tetra_mismatched_csv_indices": [a.GetIdx() for j, a in enumerate(centers) if (det[:, j] < 0).any()],
        "min_abs_tetra_det_A3": float(np.abs(det).min()),
        "stereo_mapping_sensitive": len({item[0] for item in scores}) > 1,
    }, perm


def geometry(xyz, elements):
    """Infer persistent topology for each solvent. Test every single model separately."""
    from scipy.spatial.distance import pdist
    e = np.asarray(elements)
    heavy, hyd = np.flatnonzero(e != "H"), np.flatnonzero(e == "H")
    i, j = np.triu_indices(len(e), 1)
    d = np.stack([pdist(x) for x in xyz])
    hh = (e[i] != "H") & (e[j] != "H")
    cutoff = np.where(np.isin(e[i], ("Cl", "S")) | np.isin(e[j], ("Cl", "S")), 2.0, 1.9)
    contact = d[:, hh] < cutoff[hh]
    consensus = contact.sum(axis=0) > len(xyz) // 2
    bond = np.zeros(len(i), dtype=bool)
    bond[hh] = consensus
    xh = (e[i] == "H") ^ (e[j] == "H")
    bond[xh] = (d[:, xh] < 1.25).sum(axis=0) > len(xyz) // 2
    counts = np.bincount(np.r_[i[bond], j[bond]], minlength=len(e))
    assert np.all(counts[hyd] == 1)
    toheavy = np.full(len(e), -1)
    toheavy[heavy] = np.arange(len(heavy))
    edges = np.column_stack((toheavy[i[hh & bond]], toheavy[j[hh & bond]]))
    hcounts = Counter(int(toheavy[b if e[a] == "H" else a])
                      for a, b in zip(i[bond & xh], j[bond & xh]))
    long = d[:, bond] > 2.0
    close = d < 0.8
    changed = np.any(contact != consensus, axis=1)
    record = {
        "models": len(xyz), "formula": formula(elements), "heavy": len(heavy),
        "heavy_bonds": len(edges), "clash_pairs_lt_0_8A": int(close.sum()),
        "clash_models": int(close.any(axis=1).sum()), "long_bonds_gt_2A": int(long.sum()),
        "long_bond_models": int(long.any(axis=1).sum()),
        "instantaneous_graph_disagreement_models": int(changed.sum()),
        "representative_graph_agrees": not bool(changed[0]),
        "min_all_pair_A": float(d.min()), "max_covalent_A": float(d[:, bond].max()),
        "max_heavy_bond_A": float(d[:, hh & bond].max()),
        "min_heavy_nonbond_A": float(d[:, hh & ~bond].min()),
        "min_heavy_nonbond_margin_A": float((d[:, hh & ~bond] - cutoff[hh & ~bond]).min()),
        "min_heavy_bond_margin_A": float((cutoff[hh & bond] - d[:, hh & bond]).min()),
        "min_XH_nonbond_A": float(d[:, xh & ~bond].min()),
        "max_XH_bond_A": float(d[:, xh & bond].max()),
    }
    return record, heavy, edges, hcounts


def infer_from_rep(xyz, elements, csvmol, mapped_template, expected_edges, match_formula):
    """Separate RDKit coordinate-only reconstruction on each representative, before template use."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    block = str(len(elements)) + "\n\n" + "\n".join(
        e + " " + " ".join(map(str, p)) for e, p in zip(elements, xyz)) + "\n"
    m = Chem.MolFromXYZBlock(block)
    rdDetermineBonds.DetermineConnectivity(m)
    heavy = [k for k, e in enumerate(elements) if e != "H"]
    ids = {v: i for i, v in enumerate(heavy)}
    edges = {tuple(sorted((ids[i], ids[j]))) for bond in m.GetBonds()
             for i, j in [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())] if i in ids and j in ids}
    assert edges == {tuple(pair) for pair in expected_edges}
    if not match_formula:
        # The net charge cannot be read from the PDB. Do not impose the neutral CSV state.
        return "adjacency_only_charge_unknown"
    rdDetermineBonds.DetermineBondOrders(m, charge=0, maxIterations=10000)
    mol = Chem.RemoveHs(m)
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(mapped_template)
    return "isomeric_CSV_match" if Chem.MolToSmiles(mol) == Chem.MolToSmiles(csvmol) else "isomeric_1_Nal_match"


def solvent_audit(zf, r, solvent, csvmol, expected):
    from rdkit import Chem
    s, t, log = filenames(r, solvent)
    rep, model_id, elements, labels, missing = pdb_block(zf.read(s))
    traj, ids, el2, lab2, missing_t = pdb_block(zf.read(t))
    assert len(rep) == 1 and len(traj) == 100 and (elements, labels, missing) == (el2, lab2, missing_t)
    assert np.array_equal(ids, np.arange(1, 101))
    frame = int(r[solvent + "_RepFrame"])
    assert int(model_id[0]) == frame and 1 <= frame <= 100
    log_data = zf.read(log)
    assert log_data.strip()
    xyz = np.concatenate([rep, traj])
    result, heavy, edges, hcounts = geometry(xyz, elements)
    result.update(repframe=frame, repframe_max_delta_A=float(np.abs(rep[0] - traj[frame - 1]).max()),
                  blank_element_records=missing + missing_t * len(traj), log_bytes=len(log_data))
    g = graph([elements[k] for k in heavy], edges)
    maps = isomorphisms(g, stripped(csvmol))
    result.update(graph_match=bool(maps), formula_match=result["formula"] == expected,
                  heavy_match=len(heavy) == csvmol.GetNumHeavyAtoms(), nal_test=False)
    stereo_template = csvmol
    if not maps:
        # Only after an independent graph mismatch, test one specific alternative.
        assert r["SMILES"].count(NAL2) == 1 and "Nal" in r["Sequence"], r
        stereo_template = Chem.MolFromSmiles(r["SMILES"].replace(NAL2, NAL1))
        maps = isomorphisms(g, stripped(stereo_template))
        assert maps, "unresolved graph, manual review required"
        result["nal_test"] = True
        distances = []
        for mol, pattern in ((csvmol, "[CH2]c1ccc2ccccc2c1"), (stereo_template, "[CH2]c1cccc2ccccc12")):
            match = mol.GetSubstructMatch(Chem.MolFromSmarts(pattern))
            assert match
            junctions = [a for a in match[1:] if mol.GetRingInfo().NumAtomRings(a) == 2]
            distances.append(min(len(Chem.GetShortestPath(mol, match[1], j)) - 1 for j in junctions))
        assert distances == [2, 1]
        result["nal_fusion_distance_csv_pdb_edges"] = distances
    result["rdkit_reconstruction"] = infer_from_rep(rep[0], elements, csvmol, stereo_template, edges,
                                                    result["formula_match"])
    stereo, perm = signed_volumes(xyz[:, heavy], stereo_template, maps)
    result.update(stereo)
    ring_pairs = [(heavy[perm[b.GetBeginAtomIdx()]], heavy[perm[b.GetEndAtomIdx()]])
                  for b in stereo_template.GetBonds() if b.IsInRing()]
    a, b = np.asarray(ring_pairs).T
    ring = np.linalg.norm(xyz[:, a] - xyz[:, b], axis=2)
    result.update(ring_bond_checks=int(ring.size), ring_bonds_gt_2A=int((ring > 2.0).sum()),
                  max_ring_bond_A=float(ring.max()))
    if not result["formula_match"]:
        diff = []
        for k, p in enumerate(perm):
            n = hcounts[p] - stereo_template.GetAtomWithIdx(k).GetTotalNumHs()
            if n:
                diff.append([labels[heavy[p]].decode().strip(), n])
        result["mapped_delta_H"] = diff
    return result


def init_worker(path):
    global ARCHIVE
    ARCHIVE = zipfile.ZipFile(path)


def audit_row(r):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    m = Chem.MolFromSmiles(r["SMILES"])
    assert m is not None and m.GetNumAtoms() == m.GetNumHeavyAtoms() and Chem.GetFormalCharge(m) == 0
    potential = Chem.FindPotentialStereo(m)
    unspecified = Counter(str(x.type) for x in potential if str(x.specified) == "Unspecified")
    # No specified E/Z bonds occur in this release. Reject a different release that adds any.
    assert not any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in m.GetBonds())
    row = {KEY: int(r[KEY]), "Source": r["Source"], "PAMPA": float(r["PAMPA"]),
           "csv_formula": rdMolDescriptors.CalcMolFormula(m), "csv_heavy": m.GetNumHeavyAtoms(),
           "canonical": Chem.MolToSmiles(m, isomericSmiles=True),
           "unspecified_tetra": unspecified["Atom_Tetrahedral"], "unspecified_ez": unspecified["Bond_Double"],
           "specified_ez": 0}
    for solvent in SOLVENTS:
        row[solvent] = solvent_audit(ARCHIVE, r, solvent, m, row["csv_formula"])
    return row


def duplicate_sets(rows, key):
    groups = defaultdict(list)
    for r in rows:
        groups[r[key]].append((int(r[KEY]), float(r["PAMPA"])))
    duplicates = []
    for group in groups.values():
        if len(group) > 1:
            pairs = sorted(group)
            values = [y for _, y in pairs]
            duplicates.append({"ids": [i for i, _ in pairs], "PAMPA": values,
                               "range": round(max(values) - min(values), 8),
                               "discordant": len(set(values)) > 1, "contains_floor": -10.0 in values})
    duplicates.sort(key=lambda row: row["ids"])
    return {"unique": len(groups), "duplicate_groups": len(duplicates),
            "duplicate_rows": sum(len(p["ids"]) for p in duplicates),
            "conflicting_groups": sum(p["discordant"] for p in duplicates),
            "groups_range_at_least_half_log_unit": sum(p["range"] >= 0.5 for p in duplicates),
            "groups_straddling_minus_6": sum(min(p["PAMPA"]) < -6 <= max(p["PAMPA"]) for p in duplicates),
            "conflicting_rows": sum(len(p["ids"]) for p in duplicates if p["discordant"]),
            "groups": duplicates}


def observations(records):
    sums = ("models", "tetra_checks", "tetra_mismatched_center_frames",
            "tetra_degenerate_center_frames", "clash_pairs_lt_0_8A", "clash_models",
            "long_bonds_gt_2A", "long_bond_models", "ring_bond_checks", "ring_bonds_gt_2A",
            "instantaneous_graph_disagreement_models", "blank_element_records", "stereo_mapping_sensitive")
    out = {k: sum(x[k] for x in records) for k in sums}
    for k in records[0]:
        if k.startswith("min_"):
            out[k] = min(r[k] for r in records)
        elif k.startswith("max_") or k == "repframe_max_delta_A":
            out[k] = max(r[k] for r in records)
    out["representative_RDKit_connectivity_equal_to_distance_graph"] = len(records)
    out["representative_RDKit_bond_order_check"] = dict(Counter(x["rdkit_reconstruction"] for x in records))
    out["representative_graph_mismatches_vs_consensus"] = sum(not r["representative_graph_agrees"] for r in records)
    out["files_with_element_fallback"] = 2 * sum(r["blank_element_records"] > 0 for r in records)
    out["trajectory_frames"] = out["models"] - len(records)
    out["representative_models"] = len(records)
    out["heavy_graph_mismatch_models_vs_csv"] = sum(r["models"] for r in records if not r["graph_match"])
    out["formula_mismatch_models_vs_csv"] = sum(r["models"] for r in records if not r["formula_match"])
    return out


def categories(r):
    both = [r[k] for k in SOLVENTS]
    out = []
    if any(not x["heavy_match"] for x in both):
        out.append("heavy_count")
    if any(not x["formula_match"] for x in both):
        out.append("elemental_formula")
    if any(not x["graph_match"] for x in both):
        out.append("heavy_graph")
    if any(not x["graph_match"] and x["formula_match"] for x in both):
        out.append("same_formula_constitution")
    if any(x["nal_test"] for x in both):
        out.append("2_Nal_CSV_vs_1_Nal_PDB")
    for key in ("tetra_mismatched_center_frames", "tetra_degenerate_center_frames", "clash_pairs_lt_0_8A",
                "long_bonds_gt_2A", "ring_bonds_gt_2A", "instantaneous_graph_disagreement_models"):
        if any(x[key] for x in both):
            out.append(key)
    return out


def audit(folder, out, jobs):
    import rdkit
    import scipy
    csv_path, zip_path = (folder / (BASE + ext) for ext in (".csv", ".zip"))
    with csv_path.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    index = {int(r[KEY]): r for r in rows}
    assert len(index) == len(rows) == 5160
    assert all(math.isfinite(float(r["PAMPA"])) for r in rows)
    expected = {n for r in rows for solvent in SOLVENTS for n in filenames(r, solvent)}
    ancillary = {}
    with zipfile.ZipFile(zip_path) as z:
        members = [i for i in z.infolist() if not i.is_dir()]
        names = {i.filename for i in members}
        assert len(names) == len(members)
        assert z.read(csv_path.name) == csv_path.read_bytes()
        for n in sorted(names - expected - {csv_path.name}):
            assert n.startswith("CHCl3/") and n.endswith("_Traj.pdb")
            xyz, ids, elements, _, blanks = pdb_block(z.read(n))
            rec, *_ = geometry(xyz, elements)
            rec.pop("representative_graph_agrees")
            rec.update(blank_elements_per_model=blanks)
            ancillary[n] = rec
        assert len(ancillary) == 6 and expected <= names
    with mp.get_context("spawn").Pool(jobs, initializer=init_worker, initargs=(zip_path,)) as pool:
        results = sorted(pool.imap(audit_row, rows, chunksize=8), key=lambda r: r[KEY])
    assert len(results) == len(index)
    for r in results:
        a, b = r["Water"], r["Hexane"]
        for k in ("formula", "heavy", "graph_match", "nal_test", "tetra_centers"):
            assert a[k] == b[k], (r[KEY], k)
        # These conditions support the exact all-model counts reported below.
        assert all(not r[s]["instantaneous_graph_disagreement_models"] for s in SOLVENTS)
    literal = duplicate_sets(rows, "SMILES")
    canonical = duplicate_sets(results, "canonical")
    conflict_ids = {i for p in canonical["groups"] if p["discordant"] for i in p["ids"]}
    output = []
    for r in results:
        w, h = r["Water"], r["Hexane"]
        src = index[r[KEY]]
        output.append({
            KEY: r[KEY], "Source": r["Source"], "PAMPA": r["PAMPA"],
            "structure_flags": "|".join(categories(r)),
            "PAMPA_floor": r["PAMPA"] == -10, "duplicate_conflict": r[KEY] in conflict_ids,
            "csv_formula": r["csv_formula"], "Water_formula": w["formula"], "Hexane_formula": h["formula"],
            "csv_heavy": r["csv_heavy"], "Water_heavy": w["heavy"], "Hexane_heavy": h["heavy"],
            "Water_graph_match": w["graph_match"], "Hexane_graph_match": h["graph_match"],
            "Water_RDKit_reconstruction": w["rdkit_reconstruction"],
            "Hexane_RDKit_reconstruction": h["rdkit_reconstruction"],
            "Water_repframe": w["repframe"], "Hexane_repframe": h["repframe"],
            "Water_models": w["models"], "Hexane_models": h["models"],
            "tetra_centers": w["tetra_centers"], "tetra_template": "1-Nal alternative" if w["nal_test"] else "CSV",
            "tetra_mismatch_center_models": sum(r[s]["tetra_mismatched_center_frames"] for s in SOLVENTS),
            "specified_ez": r["specified_ez"], "unspecified_possible_ez": r["unspecified_ez"],
            "ring_gt_2A": sum(r[s]["ring_bonds_gt_2A"] for s in SOLVENTS),
            "bonds_gt_2A": sum(r[s]["long_bonds_gt_2A"] for s in SOLVENTS),
            "pairs_lt_0_8A": sum(r[s]["clash_pairs_lt_0_8A"] for s in SOLVENTS),
            "max_bond_A": round(max(w["max_covalent_A"], h["max_covalent_A"]), 7),
            "min_pair_A": round(min(w["min_all_pair_A"], h["min_all_pair_A"]), 7),
            "max_rep_delta_A": max(w["repframe_max_delta_A"], h["repframe_max_delta_A"]),
            "Water_extra_H_sites": json.dumps(w.get("mapped_delta_H", [])),
            "Hexane_extra_H_sites": json.dumps(h.get("mapped_delta_H", [])),
            "SMILES": src["SMILES"],
            "tested_alternate_SMILES": src["SMILES"].replace(NAL2, NAL1) if w["nal_test"] else "",
        })
    mismatches = [r for r in output if r["structure_flags"]]
    keys = ["heavy_count", "elemental_formula", "heavy_graph", "same_formula_constitution",
            "2_Nal_CSV_vs_1_Nal_PDB", "tetra_mismatched_center_frames", "tetra_degenerate_center_frames",
            "clash_pairs_lt_0_8A", "long_bonds_gt_2A", "ring_bonds_gt_2A",
            "instantaneous_graph_disagreement_models"]

    def breakdown(group):
        by_category = {k: [r[KEY] for r in group if k in categories(r)] for k in keys}
        floor = [r[KEY] for r in group if r["PAMPA"] == -10.0]
        return {"entries": len(group), "counts": {k: len(v) for k, v in by_category.items()},
                "ids": by_category, "any_structural_difference": sum(bool(categories(r)) for r in group),
                "duplicate_discordant_rows": sum(r[KEY] in conflict_ids for r in group),
                "PAMPA_floor": len(floor), "PAMPA_floor_percent": 100 * len(floor) / len(group),
                "PAMPA_floor_ids": floor}

    def tetra_group(subset):
        return {"entries": len(subset), "distinct_entry_centers": sum(x["Water"]["tetra_centers"] for x in subset),
                "center_models": sum(x[s]["tetra_checks"] for x in subset for s in SOLVENTS),
                "mismatched_center_models": sum(x[s]["tetra_mismatched_center_frames"] for x in subset for s in SOLVENTS)}

    report = {
        "dataset": BASE, "record": "https://doi.org/10.5281/zenodo.21274695",
        "runtime": {"python": sys.version.split()[0], "rdkit": rdkit.__version__,
                    "numpy": np.__version__, "scipy": scipy.__version__},
        "sha256": {p.name: sha256(p) for p in (csv_path, zip_path)},
        "archive": {"regular_members_crc_checked": len(members), "embedded_csv_byte_identical": True,
                    "PDB_files": sum(n.endswith(".pdb") for n in names),
                    "log_files_read": sum(n.endswith(".log") for n in names),
                    "structure_files_per_solvent": len(rows), "trajectory_files_per_solvent": len(rows),
                    "standalone_CHCl3_not_joined_to_CSV": ancillary},
        "entry_results": breakdown(results),
        "by_source": {s: breakdown([r for r in results if r["Source"] == s])
                      for s in sorted({r["Source"] for r in results})},
        "by_solvent": {s: observations([r[s] for r in results]) for s in SOLVENTS},
        "both_solvents": observations([r[s] for s in SOLVENTS for r in results]),
        "stereo": {"isomorphic_to_csv": tetra_group([r for r in results if r["Water"]["graph_match"]]),
                   "conditional_on_1_Nal_alternative": tetra_group([r for r in results if r["Water"]["nal_test"]]),
                   "unspecified_tetra": sum(r["unspecified_tetra"] for r in results),
                   "specified_EZ_bonds": sum(r["specified_ez"] for r in results),
                   "EZ_mismatches": None, "EZ_reason": "No specified E/Z reference bonds.",
                   "potential_unspecified_double_bonds": {r[KEY]: r["unspecified_ez"] for r in results if r["unspecified_ez"]}},
        "assays": {"columns_nonmissing": {a: (sum(bool(r[a].strip()) for r in rows) if a in rows[0] else None)
                                        for a in ("PAMPA", "Caco-2", "MDCK", "RRCK")},
                   "observed_mixed_assay_rows": 0, "limit": "Only PAMPA is provided. Source protocols may differ.",
                   "literal_minus_10_point_0": sum(r["PAMPA"] == "-10.0" for r in rows),
                   "floor_convention": "https://doi.org/10.1021/acs.jcim.2c01573",
                   "literal_SMILES": literal, "canonical_isomeric_SMILES": canonical},
        "method": {
            "basis": "One row per unique public ID. Both solvents agree on graph and formula flags. Categories overlap.",
            "PDB": "Fixed columns. Blank elements inferred from organic atom names. Each trajectory checked for stable labels, atom order, MODEL index and matching representative coordinates.",
            "graph": "Element-labelled heavy adjacency from majority across 100 frames plus representative, distance <1.90 A (<2.00 with Cl or ancillary S). Rechecked on each model. X-H threshold 1.25 A. PDB supplies no bond orders or charges.",
            "isomorphism": "RDKit all single, no implicit H, equal atom/edge counts and exhaustive substructure matching. Formula counts explicit PDB H vs neutral SMILES with implicit H.",
            "independent_reconstruction": "On all representatives RDKit DetermineConnectivity from XYZ alone must recover the exact same indexed heavy edges. For matching formulas only, DetermineBondOrders at charge 0 followed by canonical isomeric SMILES comparison with CSV and any alternative. Charged states are not assigned to H-count discrepancies.",
            "nal": "Each failed CSV graph was retested after a single 2-to-1 naphthyl attachment change. Nearest fused-ring junction is two edges from the CSV attachment and one from the PDB-matching alternative. This does not identify the assayed isomer.",
            "stereo": "Signed determinant in RDKit neighbour order across all frames. Representative tags rechecked by AssignStereochemistryFrom3D. Enumerated graph automorphisms. For graph conflicts, mapped centers only under the alternate connectivity.",
            "geometry": "Raw Cartesian distances in A within each intact solute. All unordered pairs screened <0.8 and all persistent edges >2.0, including cycle edges. Representatives repeat trajectory coordinates.",
            "labels": "Exact numeric inequality, any magnitude, on repeated literal and canonical isomeric SMILES. The floor is a database sentinel, without an individual censoring limit here.",
        },
        "example_errata": [r for group in ("heavy_graph", "elemental_formula")
                           for r in [x for x in mismatches if group in x["structure_flags"]][:3]],
    }
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "w4_cycpeptmpdb4d_mismatches.csv", mismatches)
    write_csv(out / "w4_cycpeptmpdb4d_entries.csv", output)
    write_json(out / "w4_cycpeptmpdb4d_full_errata.json", report)
    print(json.dumps({"entries": len(output), "flagged": len(mismatches),
                      "counts": report["entry_results"]["counts"], "floor": report["entry_results"]["PAMPA_floor"]}))



def mic(delta, lengths):
    """Minimum image for the orthorhombic simulation box."""
    return delta - lengths * np.rint(delta / lengths)


def fit_rmsd(ca, ligand, reference_ca, reference_ligand):
    """Fit protein C-alpha atoms only. Never fit the ligand to itself."""
    x, y = ca.mean(axis=0), reference_ca.mean(axis=0)
    u, _, vt = np.linalg.svd((ca - x).T @ (reference_ca - y))
    rotation = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
    residual = (ligand - x) @ rotation + y - reference_ligand
    return float(np.sqrt(np.mean(np.sum(residual**2, axis=-1))))


def distances(protein, ligand, lengths):
    diff = protein[:, None, :] - ligand[None, :, :]
    if lengths is not None:
        diff = mic(diff, lengths)
    return np.linalg.norm(diff, axis=-1).min(axis=1)


def occupancy(by_frame):
    keys = list(by_frame[0])
    arr = np.array([[f[k] for k in keys] for f in by_frame])
    hit = arr <= 4.5
    half = hit[len(hit) // 2:]
    per = half.mean(axis=0)
    union = float(half.any(axis=1).mean())
    core = int((per >= 0.5).sum())
    return {"t0_contacts": int(hit[0].sum()), "second_half_n": len(half),
            "union_min_2H": union, "core_2H_ge50": core, "core_gate": core >= 2,
            "false_positive_vs_gate": union >= 0.5 and core < 2, "per_residue_2H": dict(zip(keys, per.tolist()))}


def pbc_metrics(payload):
    """Replay the raw and imaged measurements from the deposited coordinate subset."""
    box = np.array(payload["box_A"])
    ref = np.array(payload["native_heavy_A"])
    ligand = np.array(payload["native_JZ4_heavy_A"])
    keys = np.array(payload["protein_residue"])
    ca_idx = payload["observed_CA_indices"]
    cr = distances(ref, ligand, box)
    residues = list(dict.fromkeys(keys[cr <= 4.5].tolist()))
    core_indices = np.flatnonzero(np.isin(keys, residues))
    assert np.array_equal(core_indices, payload["pocket_indices"])
    core_map = {k: np.flatnonzero(keys[core_indices] == k) for k in residues}

    def per_residue(d):
        return {k: float(d[v].min()) for k, v in core_map.items()}

    native = per_residue(cr[core_indices])
    records = []
    raw, corrected, control = [], [], []
    for frame in payload["frames"]:
        ca, pocket, lig = [np.array(frame[k]) for k in ("CA", "pocket", "ligand")]
        diff = lig.mean(0) - pocket.mean(0)
        reconstructed = lig + (mic(diff, box) - diff)
        independent = lig - np.array(frame["relative_image"]) * box
        assert np.max(np.abs(reconstructed - independent)) < 1e-6
        x = fit_rmsd(ca, lig, ref[ca_idx], ligand)
        y = fit_rmsd(ca, reconstructed, ref[ca_idx], ligand)
        raw.append(x)
        corrected.append(y)
        control.append(fit_rmsd(ca, independent, ref[ca_idx], ligand))
        records.append({"time_ps": frame["time_ps"], "relative_image": frame["relative_image"],
                        "raw_ligRMSD_A": x, "imaged_ligRMSD_A": y,
                        "periodic_min_A": per_residue(distances(pocket, lig, box)),
                        "raw_min_A": per_residue(distances(pocket, lig, None))})
    # One deliberately off-pocket control. The second half consists of the displaced frame only.
    translation = np.asarray(payload["control_translation_A"])
    off_ligand = ligand + translation
    all_dist = distances(ref, off_ligand, box)
    peripheral = per_residue(all_dist[core_indices])
    ordered = sorted((float(all_dist[keys == k].min()), k) for k in set(keys.tolist()))
    negative = occupancy([native, peripheral])
    negative.update(translation_A=translation.tolist(), displacement_A=float(np.linalg.norm(translation)),
                    closest_protein_residues_A=[[k, d] for d, k in ordered[:2]],
                    peripheral_t0_hits=sum(d <= 4.5 for d in peripheral.values()),
                    peripheral_min_A=peripheral, synthetic=True,
                    interpretation="Separate two-frame geometry probe, native then translated crystal ligand. No MD or kinetic inference.")
    assert ordered[0][0] <= 4.5 < ordered[1][0] and negative["false_positive_vs_gate"]
    peak = int(np.argmax(raw))
    return {
        "native_contacts_A": native, "frames": len(records), "crystal_CA_count": len(ca_idx),
        "ligand_heavy_atoms": len(ligand), "cutoff_A": 4.5,
        "peak_raw_frame": records[peak], "max_raw_rmsd_A": max(raw),
        "max_imaged_rmsd_A": max(corrected), "median_imaged_rmsd_A": float(np.median(corrected)),
        "frames_raw_above_40A": int((np.asarray(raw) > 40).sum()),
        "frames_imaged_below_2A": int((np.asarray(corrected) < 2).sum()),
        "max_abs_difference_from_known_image_rmsd_A": float(np.max(np.abs(np.array(corrected) - control))),
        "occupancy_periodic": occupancy([f["periodic_min_A"] for f in records]),
        "occupancy_raw": occupancy([f["raw_min_A"] for f in records]),
        "negative_control": negative, "measurements": records,
        "method": "Reimage whole JZ4 to the nearest pocket centroid before Kabsch fitting observed protein CA atoms to the crystal. Ligand heavy RMSD has no ligand refit. Distances are separate minimum-image atom pairs. The native 4.5 A shell is fixed before MD. Second half starts at floor(n/2).",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    single = sub.add_parser("entry")
    single.add_argument("folder", type=Path)
    single.add_argument("id", type=int)
    full = sub.add_parser("audit")
    full.add_argument("folder", type=Path)
    full.add_argument("out", type=Path)
    full.add_argument("--jobs", type=int, default=4)
    replay = sub.add_parser("pbc")
    replay.add_argument("frames", type=Path)
    opt = p.parse_args()
    if opt.mode == "entry":
        with (opt.folder / (BASE + ".csv")).open(newline="") as f:
            r = next(r for r in csv.DictReader(f) if int(r[KEY]) == opt.id)
        init_worker(opt.folder / (BASE + ".zip"))
        print(json.dumps(audit_row(r), indent=2, allow_nan=False))
    elif opt.mode == "audit":
        audit(opt.folder, opt.out, opt.jobs)
    else:
        print(json.dumps(pbc_metrics(json.loads(opt.frames.read_text())), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()


