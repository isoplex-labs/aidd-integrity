#!/usr/bin/env python3
"""Embargoed. Analyze output files after releasing the accelerator. No docking engine imports."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from statistics import median
import runpy

from meeko import PDBQTMolecule, RDKitMolCreate
from posebusters import PoseBusters
from posebusters.modules.distance_geometry import check_geometry
from rdkit import Chem

REPLAY = runpy.run_path(str(Path(__file__).with_name("MRE-W2_unidock_macrocycle_and_seams.py")))
GEOM = next(r for r in PoseBusters(config="dock").config["modules"] if r["function"] == "distance_geometry")


def digest(text):
    return sha256(text.encode()).hexdigest()


def rows(text):
    return [l for l in text.splitlines() if l.startswith(("ATOM  ", "HETATM"))]


def atoms(text):
    mapping = {}
    for l in rows(text):
        serial = int(l[6:11])
        pos = [float(l[i:i+8]) for i in (30, 38, 46)]
        if serial in mapping or not all(map(math.isfinite, pos)):
            raise ValueError("Duplicate serial or non-finite coordinate")
        mapping[serial] = [l.split()[-1], pos]
    return mapping


def geometry(src, model):
    initial, final = atoms(src), atoms(model)
    carbons = [i for i, v in initial.items() if v[0] == "CG0"]
    ghosts = [i for i, v in initial.items() if v[0] == "G0"]
    assert len(carbons) == len(ghosts) == 2
    pairs = [(g, c) for g in ghosts for c in carbons if math.dist(initial[g][1], initial[c][1]) < .002]
    assert len(pairs) == 2 and len(set(c for g, c in pairs)) == 2
    def distance(mapping, i, j):
        return round(math.dist(mapping[i][1], mapping[j][1]), 6)
    retained = {i: v for i, v in final.items() if v[0] in ("CG0", "G0")}
    valid = all(i in retained and retained[i][0] == initial[i][0] for i in ghosts+carbons)
    return dict(input_serial_pairs=pairs, input_cut_bond_A=distance(initial, *carbons),
                reported_cut_bond_A=distance(final, *carbons) if valid else None,
                closure_errors_A=[distance(final, *p) for p in pairs] if valid else None,
                matching_closure_serials=valid, closure_atoms=retained)


def template_audit(model):
    # A chemically correct template can still reconnect two physically distant endpoints.
    indices = [int(j) for line in model.splitlines() if line.startswith("REMARK SMILES IDX")
               for j in line.split()[3:]]
    if not indices:
        return {"status": "no_template_index"}
    mapping = dict(zip(indices[1::2], indices[::2], strict=True))
    ends = [mapping[int(line[6:11])]-1 for line in rows(model) if line.split()[-1] == "CG0"]
    qt = PDBQTMolecule(model.strip()+"\nENDMDL\n", skip_typing=True)
    mol, = RDKitMolCreate.from_pdbqt_mol(qt)
    mol = Chem.RemoveHs(mol)
    xyz = mol.GetConformer().GetPositions()
    bonds = [(math.dist(xyz[b.GetBeginAtomIdx()], xyz[b.GetEndAtomIdx()]), b) for b in mol.GetBonds()]
    result = check_geometry(Chem.Mol(mol), **GEOM["parameters"])["results"]
    out = dict(status="ok", max_heavy_bond_A=round(max(d for d, _ in bonds), 6),
               restored_smiles=Chem.MolToSmiles(mol),
               geometry={k: bool(result[k]) if math.isfinite(result[k]) else None
                         for k in GEOM["chosen_binary_test_output"]})
    if len(ends) == 2:
        out.update(smiles_zero_based_cut_endpoints=ends,
                   bond_type=str(mol.GetBondBetweenAtoms(*ends).GetBondType()),
                   restored_cut_bond_A=round(math.dist(xyz[ends[0]], xyz[ends[1]]), 6))
    return out


def parse(src, target, name, mode):
    if not target.exists() or not target.stat().st_size:
        return {"name": name, "status": "absent" if not target.exists() else "empty"}
    text = target.read_text()
    models = [m for m in text.split("ENDMDL") if m.strip() and rows(m)]
    if not models:
        return {"name": name, "status": "no_coordinates"}
    values = []
    for m in models:
        match = re.search(r"REMARK\s+VINA RESULT:\s+(\S+)", m)
        if not match or not math.isfinite(float(match[1])):
            return {"name": name, "status": "missing_or_nonfinite_score"}
        values.append(match[1])
    first = atoms(models[0])
    types = Counter(v[0] for v in first.values())
    record = dict(name=name, status="ok", first_kcal_mol=float(values[0]), reported=values,
                  output_sha256=digest(text), xyz_types_sha256=digest(json.dumps(first, sort_keys=True)),
                  n_atoms=len(first), G0=types["G0"], CG0=types["CG0"])
    if src.stem.startswith("cid") and mode == "flex":
        record["closure"] = geometry(src.read_text(), models[0])
        record["other_mode_cut_bonds_A"] = [geometry(src.read_text(), model)["reported_cut_bond_A"]
                                             for model in models[1:]]
    if src.stem.startswith("cid"):
        record["restored"] = template_audit(models[0])
        if "closure" in record and "restored_cut_bond_A" in record["restored"]:
            assert abs(record["restored"]["restored_cut_bond_A"]-record["closure"]["reported_cut_bond_A"]) < .001
    return record


def runset(work, family, mode, size, rep, names):
    inputs = REPLAY["inputs"](work, mode)
    records = {}
    for src in inputs:
        if family == "vina":
            state = mode if src.stem in names else "flex"
            folder = work/"vina"/(state + ("_28" if size == 28 else ""))
        else:
            folder = work/"uni"/f"{mode}_{size}_r{rep}"
        target = folder/(src.stem+"_out.pdbqt")
        record = parse(src, target, names.get(src.stem, src.stem), mode)
        if src.stem in names and mode == "flex" and rep == 0 and record["status"] == "ok":
            record["first_model_pdbqt"] = target.read_text().split("ENDMDL")[0]+"ENDMDL\n"
        records[src.stem] = record
    ranked = [k for k, v in records.items() if v["status"] == "ok"]
    ranked.sort(key=lambda k: (records[k]["first_kcal_mol"], list(records).index(k)))
    for i, key in enumerate(ranked):
        records[key]["rank"] = i+1
    top = ranked[:10]
    macro_hits = [k for k in top if k in names]
    extreme = [k for k in ranked if records[k]["first_kcal_mol"] <= -100]
    suspect = [k for k in macro_hits if k in extreme and records[k]["G0"]]
    long_bonds = [k for k in ranked if k in names and
                  records[k]["restored"].get("restored_cut_bond_A", 0) > 2.0]
    broken_hits = [k for k in long_bonds if k in top]
    screened_top = [k for k in ranked if k not in long_bonds][:10]
    summary = dict(n_valid=len(ranked), missing=[k for k in records if k not in ranked], top10=top,
                   top10_macrocycles=macro_hits,
                   macrocycle_share=len(macro_hits)/10 if len(top) == 10 else None,
                   extreme_le_minus100=extreme, extreme_G0_macrocycles_in_top10=suspect,
                   extreme_G0_top10_share=len(suspect)/10 if len(top) == 10 else None,
                   cut_bond_gt2A=long_bonds, cut_bond_gt2A_in_top10=broken_hits,
                   cut_bond_gt2A_top10_share=len(broken_hits)/10 if len(top) == 10 else None,
                   admitted_if_long_cut_bonds_excluded=[k for k in screened_top if k not in top],
                   retained_G0_macrocycles=sum(bool(records[k]["G0"]) for k in ranked if k in names),
                   positive_macrocycles=sum(records[k]["first_kcal_mol"] > 0 for k in ranked if k in names))
    return {"summary": summary, "results": records}


def comparison(left, right):
    a, b = left["results"], right["results"]
    common = [k for k in a if a[k]["status"] == b[k]["status"] == "ok"]
    delta = {k: round(abs(a[k]["first_kcal_mol"] - b[k]["first_kcal_mol"]), 6) for k in common}
    top_a, top_b = (set(r["summary"]["top10"]) for r in (left, right))
    return dict(n_common=len(common), top10_jaccard=round(len(top_a & top_b)/len(top_a | top_b), 8)
                if len(top_a) == len(top_b) == 10 else None,
                changed_top_scores=[k for k in common if delta[k] != 0],
                changed_top_coordinates_or_types=[k for k in common if a[k]["xyz_types_sha256"] != b[k]["xyz_types_sha256"]],
                changed_output_files=[k for k in common if a[k]["output_sha256"] != b[k]["output_sha256"]],
                max_score_delta_kcal_mol=max(delta.values()) if delta else None,
                median_score_delta_kcal_mol=median(delta.values()) if delta else None)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("work", type=Path)
    arg.add_argument("output", type=Path)
    arg.add_argument("--release-sample", nargs=3, type=int, metavar=("UTIL_PERCENT", "MIB", "ACTIVE_LEASES"),
                     help="Optional measured release values from the external lease helper and board")
    a = arg.parse_args()
    work = a.work
    names = json.loads((work/"data/names.json").read_text())
    runs = json.loads((work/"uni/runs.json").read_text())
    assert len(runs) == 8 and len(names) == 6
    gpu, cpu, grid = {}, {}, {}
    for r in runs:
        mode, size, rep = r["mode"], r["size"], r["rep"]
        key = f"{mode}_{size}_r{rep}"
        log = (work/"uni"/key/"run.log").read_text()
        r["internal_batches"] = [{"group":group, "count":int(n)} for group,n in
                                 re.findall(r"^([A-Za-z ]+) Batch \d+ size: (\d+)\s*$", log, re.M)]
        assert sum(row["count"] for row in r["internal_batches"]) == 56
        assert "CPU: 1" in log and "seed: 12011" in log and "Exhaustiveness: 128" in log
        assert f"Grid size  : X {size} Y {size} Z {size}" in log and "Grid space : 0.375" in log
        gpu[key] = runset(work, "uni", mode, size, rep, names)
    for mode in ("flex", "rigid"):
        cpu[mode] = runset(work, "vina", mode, 30, 0, names)
        cpu[mode+"_28"] = runset(work, "vina", mode, 28, 0, names)
    for size in [28, 30]:
        n = math.ceil(size/REPLAY["SPACING"])+1
        first = gpu[f"flex_{size}_r0"]
        same = [comparison(first, gpu[f"flex_{size}_r{i}"]) for i in [1, 2]]
        grid[str(size)] = dict(points_per_axis=n, points=n**3, comparison_to_r0=same,
                              all_56_scores_and_poses_stable=all(x["n_common"] == 56 and not x["changed_top_scores"]
                                  and not x["changed_top_coordinates_or_types"] for x in same))
    summary = []
    for k, name in names.items():
        scores = {}
        for family, run in (("unidock_30", gpu["flex_30_r0"]), ("unidock_28", gpu["flex_28_r0"]),
                            ("vina_30", cpu["flex"]), ("vina_28", cpu["flex_28"]),
                            ("unidock_rigid_28", gpu["rigid_28_r0"]), ("vina_rigid_28", cpu["rigid_28"]),
                            ("unidock_rigid_30", gpu["rigid_30_r0"]),
                            ("vina_rigid_30", cpu["rigid"])):
            x = run["results"][k]
            scores[family] = {field: x.get(field) for field in ["first_kcal_mol", "rank", "G0", "CG0"]}
        summary.append({"name": name, "cid": int(k[3:]), **scores})
    confirmation = {}
    for size, suffix in [(30, ""), (28, "_28")]:
        confirm_path = work/"vina"/("confirm"+suffix)/"cid135398735_out.pdbqt"
        check = parse(work/"data/flex/cid135398735.pdbqt", confirm_path, "Rifampicin", "flex")
        check["same_file_as_primary"] = (check["output_sha256"] ==
                                          cpu["flex"+suffix]["results"]["cid135398735"]["output_sha256"])
        confirmation[str(size)] = check
    doc = dict(
        scope="Public PDB 3HTB. Frozen first 50 controls plus six FDA-linked macrocycle parents. Docking scores are algorithm outputs, with no activity labels.",
        input_sha256=REPLAY["BUNDLE_SHA256"], seed=REPLAY["SEED"], center_A=REPLAY["CENTER"],
        spacing_A=REPLAY["SPACING"], omp_threads=1, n_modes=REPLAY["N_MODES"], energy_range=3,
        unidock=dict(binary_sha256=(work/"uni/binary.sha256").read_text().strip(), mode="fast",
                     cpu=1, exhaustiveness=128, scoring="vina", invocations=runs),
        vina=dict(version="1.2.7", cpu=4, exhaustiveness=4, scoring="vina",
                  box_A=30, supplemental_box_A=28, protocol="Fresh instance per ligand. Closed-ring control reuses the same 50 single-ligand results for that box. Matched 28 A replay added after inspecting closure distances."),
        analysis=dict(
            definitions="Rank first reported score ascending then manifest order. Count Top-10 occupancy of any macrocycle separately from G0-bearing macrocycles scoring <= -100 kcal/mol. Operational signal only. Scores across engines differ in search budget.",
            closure="G0 is paired with the opposite CG0 at coincident input coordinates. Report their residual separation and the CG0-CG0 separation at the original cut. Distances use first-model coordinates at PDBQT precision.",
            archived_poses="Raw MODEL 1 records for every flexible macrocycle are embedded for the first run at each size and engine. Complete file hashes include every emitted model.",
            secondary_check="Post hoc flag for a reconstructed cut C-C bond >2.0 A. Independently map CG0 via REMARK SMILES IDX and Meeko 0.9.0 RDKitMolCreate, and run the PoseBusters 0.7.0 dock geometry module. A long bond is a geometry failure, not proof of score leakage.",
            vina_cutoff="Vina v1.2.7 src/lib/scoring_function.h:55 and potentials.h:495-512. A linear glue attraction has cutoff 20 A. Output distances alone do not identify the search trajectory.",
            vina_reference="https://github.com/forlilab/AutoDock-Vina/blob/v1.2.7/src/lib/potentials.h#L495-L512",
            vina_glue_context="https://github.com/forlilab/Meeko/issues/67",
            grid="ceil(requested size / 0.375) + 1 points per side. Version 1.2.0 release notes specify a 531441-point capacity. Equal outputs test repeatability, not memory safety. Between-box variation is not evidence of overflow.",
            grid_source="https://github.com/dptech-corp/Uni-Dock/blob/1.2.0/unidock/src/cuda/kernel.h#L44",
            sizing_source="https://github.com/dptech-corp/Uni-Dock/blob/1.2.0/unidock/src/lib/vina.cpp#L529-L546",
            release_notes="https://github.com/dptech-corp/Uni-Dock/releases/tag/1.2.0",
            issue="https://github.com/dptech-corp/Uni-Dock/issues/102",
            meeko="https://github.com/forlilab/Meeko/issues/70"),
        macrocycle_table=summary, grid=grid, post_hoc_rifampicin_repeat=confirmation,
        between_grid_sizes=comparison(gpu["flex_28_r0"], gpu["flex_30_r0"]),
        ring_sensitivity_top10={str(side):{
            "unidock": comparison(gpu[f"flex_{side}_r0"], gpu[f"rigid_{side}_r0"])["top10_jaccard"],
            "vina": comparison(cpu["flex"+s], cpu["rigid"+s])["top10_jaccard"]}
            for side,s in [(28,"_28"),(30,"")]},
        vina_between_grid_sizes=comparison(cpu["flex_28"], cpu["flex"]),
        between_engines_28=comparison(gpu["flex_28_r0"], cpu["flex_28"]),
        between_engines_30=comparison(gpu["flex_30_r0"], cpu["flex"]),
        unidock_runs=gpu, vina_runs=cpu)
    if a.release_sample is not None:
        util, mem, active = a.release_sample
        doc["release_check"] = dict(source="lease helper release output and active lease board",
                                     utilization_percent=util, used_MiB=mem, active_worker_leases=active)
    a.output.write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
