#!/usr/bin/env python3
"""Exercise OpenFE at d0741e0 without running a free-energy simulation.

Use an isolated environment with the checkout on PYTHONPATH, CPU only.
python MRE-W4_openfe.py OPENFE_GIT_CHECKOUT OUT_DIR --benchmarks CHARGE_SET [--dry-setup]
"""
import argparse
import ast
import hashlib
import inspect
import json
import os
import subprocess
import tempfile
import sys
import tomllib
import warnings
from importlib.metadata import version
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np
import openmm
from openmm import unit as ommunit
from openff.units import unit
from openff.toolkit.utils.exceptions import UndefinedStereochemistryError
from packaging.requirements import Requirement
from rdkit import Chem
from rdkit.Chem import rdMolAlign

import openfe
from openfe.protocols.openmm_rfe.hybridtop_protocols import RelativeHybridTopologyProtocol as RFE
from openfe.protocols.openmm_rfe.hybridtop_units import HybridTopologySetupUnit
from openfe.protocols.restraint_utils.geometry.utils import OFFMol, get_central_atom_idx
from openfe.setup.alchemical_network_planner.relative_alchemical_network_planner import RBFEAlchemicalNetworkPlanner

COMMIT = "d0741e03a97fa49d55bf2d52a3b86a09d507850a"
FIXTURES = ("benzene_modifications.sdf", "openmm_rfe/charged_benzenes.sdf",
            "cdk8/cdk8_ligands.sdf", "pfkfb3_ligands.sdf")
SELECT = ("charge_difference or central_atom or broken_bond_mapping or appearing_bond_mapping "
          "or single_to_triple_bond_mapping_validation or adaptive_settings or dry_run_alchemwater_solvent")


def fixtures(path):
    result = {}
    for name in FIXTURES:
        group = [m for m in Chem.SDMolSupplier(str(path / name), removeHs=False)]
        assert group and all(group)
        result[name] = {m.GetProp("_Name"): m for m in group}
    return result


def component(m, name=None):
    return openfe.SmallMoleculeComponent.from_rdkit(m, name=name or m.GetProp("_Name"))


def benign_controls(m):
    parent = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(m)))
    strict = OFFMol(parent, allow_undefined_stereo=False)
    assert strict.n_atoms > 0
    result = {"parent": Chem.MolToSmiles(parent), "defined_index": get_central_atom_idx(parent),
              "strict_defined_accepts": True}
    Chem.RemoveStereochemistry(parent)
    centers = [(i, c) for i, c in Chem.FindMolChiralCenters(parent, includeUnassigned=True) if c == "?"]
    assert centers
    try:
        OFFMol(parent, allow_undefined_stereo=False)
    except UndefinedStereochemistryError as ex:
        result["strict_undefined_error"] = type(ex).__name__
    else:
        raise AssertionError("strict constructor did not reject unspecified stereo")
    result.update(undefined=Chem.MolToSmiles(parent), unspecified_indices=[i for i, _ in centers],
                  accepted_index=get_central_atom_idx(parent))
    return result


def charge_pairs(data):
    neutral, charged, cdk, _ = [data[f] for f in FIXTURES]
    ring = Chem.MolFromSmarts("c1ccccc1")
    for name in ("benzene", "toluene", "phenol", "benzaldehyde"):
        for other in ("benzoic_acid", "aniline"):
            a, b = Chem.Mol(neutral[name]), Chem.Mol(charged[other])
            # Use the fixture coordinates, rotating the second ligand onto the common phenyl ring.
            rdMolAlign.AlignMol(b, a, atomMap=list(zip(b.GetSubstructMatch(ring), a.GetSubstructMatch(ring))))
            yield component(a), component(b), "phenyl panel"
    for name in ("lig_41", "lig_30"):
        yield component(cdk[name]), component(cdk["lig_40"]), "CDK8"


BENCH_COMMIT = "28bc504031c6096d9da99bb2668a5969ed1308d4"
BENCH_ROOT = "industry_benchmarks/input_structures/prepared_structures/charge_annihilation_set"
SERIES = ("cdk2", "dlk", "egfr", "ephx2", "irak4_s2", "irak4_s3",
          "itk", "jak1", "jnk1", "ptp1b", "thrombin", "tyk2")


def industry_pairs(folder, report, fixed_charges=False):
    """Use pre-existing public graph edges and a fixed ranking, independent of simulation results."""
    import xml.etree.ElementTree as ET
    meta = {"source": f"https://github.com/OpenFreeEnergy/IndustryBenchmarks2024/tree/{BENCH_COMMIT}/{BENCH_ROOT}",
            "selection": "For each prepared series, keep edges with one neutral and one singly charged ligand. Maximize the number of heavy-heavy matches. Break ties by signed charged state then neutral and charged names. Orient from neutral to charged. Use the published mapping, inverted when needed.",
            "series": {}}
    report["industry_networks"] = meta
    for key in SERIES:
        graph = folder / key / "ligand_network.graphml"
        sdf = graph.with_name("ligands.sdf")
        tree = ET.parse(graph)
        mols = {m.GetProp("_Name"): m for m in Chem.SDMolSupplier(str(sdf), removeHs=False)}
        names = {}
        for node in tree.findall(".//{*}node"):
            record = json.loads(node.find("{*}data").text)
            name = str(record["molprops"]["ofe-name"])
            names[node.attrib["id"]] = name
            m = mols[name]
            assert [a.GetAtomicNum() for a in m.GetAtoms()] == [x[0] for x in record["atoms"]]
            assert [a.GetFormalCharge() for a in m.GetAtoms()] == [x[2] for x in record["atoms"]]
            if fixed_charges:
                values = [float(x[-1]["PartialCharge"]) for x in record["atoms"]]
                assert abs(sum(values) - Chem.GetFormalCharge(m)) < 1e-6
                for atom, charge in zip(m.GetAtoms(), values):
                    atom.SetDoubleProp("PartialCharge", charge)
                Chem.CreateAtomDoublePropertyList(m, "PartialCharge")
            expected = {tuple(sorted(x[:2])) for x in record["bonds"]}
            assert expected == {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()}
        candidates = []
        for edge in tree.findall(".//{*}edge"):
            a, b = [names[edge.attrib[k]] for k in ("source", "target")]
            qa, qb = [Chem.GetFormalCharge(mols[k]) for k in (a, b)]
            if 0 not in (qa, qb) or abs(qb - qa) != 1:
                continue
            pairs = json.loads(edge.find("{*}data").text)
            if qa:
                a, b = b, a
                pairs = [(j, i) for i, j in pairs]
            assert len(pairs) == len(dict(pairs)) == len({p[1] for p in pairs})
            common = sum(mols[a].GetAtomWithIdx(i).GetAtomicNum() > 1 and
                         mols[b].GetAtomWithIdx(j).GetAtomicNum() > 1 for i, j in pairs)
            candidates.append((-common, qa + qb, a, b, bool(qa), dict(pairs)))
        details = {"sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (graph, sdf)},
                   "eligible_edges": len(candidates), "edges": len(tree.findall(".//{*}edge"))}
        meta["series"][key] = details
        if not candidates:
            continue
        negcommon, q, a, b, reverse, mapping = min(candidates, key=lambda t: t[:4])
        details["selected"] = [a, b]
        details["inverted_direction"] = reverse
        details["mapped_heavy"] = -negcommon
        details["atom_map"] = sorted(mapping.items())
        sub = "[CX3](=O)[O-]" if q == -1 else "[N+]"
        assert mols[b].HasSubstructMatch(Chem.MolFromSmarts(sub))
        yield component(mols[a]), component(mols[b]), key, mapping


def state(comp):
    return openfe.ChemicalSystem({"ligand": comp, "solvent": openfe.SolventComponent()}, name=comp.name)


def setup_charge(dag, out, dq, correction):
    setup = next(u for u in dag.protocol_units if isinstance(u, HybridTopologySetupUnit))
    with tempfile.TemporaryDirectory(dir=out) as t:
        result = setup.run(dry=True, scratch_basepath=Path(t), shared_basepath=Path(t))
        system = result["hybrid_factory"].hybrid_system
        forces = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)]
        assert len(forces) == 1
        nb = forces[0]
        q0 = sum(nb.getParticleParameters(i)[0].value_in_unit(ommunit.elementary_charge)
                 for i in range(nb.getNumParticles()))
        # Coulomb particle offsets are evaluated at all lambda=0 and all lambda=1.
        offsets = [nb.getParticleParameterOffset(i) for i in range(nb.getNumParticleParameterOffsets())]
        q1 = q0 + sum(float(row[2]) for row in offsets)
        n = len(result["alchemical_water_residue_indices"])
        assert n == int(correction) and abs(q0) < 1e-4 and abs(q1 - (0 if correction else dq)) < 1e-4, (q0, q1, n)
        return {"alchemical_waters": n, "net_Q_A_e": round(float(q0), 8), "net_Q_B_e": round(float(q1), 8),
                "charge_offset_parameters": sorted({row[0] for row in offsets if row[2]})}


def audit_pair(a, b, panel, out, dry, network_map=None, manual_setup=False):
    qa, qb = [Chem.GetFormalCharge(c.to_rdkit()) for c in (a, b)]
    assert qa == 0 and abs(qb - qa) == 1
    if network_map is None:
        mapping = next(openfe.LomapAtomMapper(element_change=False).suggest_mappings(a, b))
    else:
        mapping = openfe.LigandAtomMapping(a, b, network_map)
    assert mapping.get_alchemical_charge_difference() == qa - qb
    inputs = dict(stateA=state(a), stateB=state(b), mapping=mapping)
    base = RFE.default_settings()
    base.engine_settings.compute_platform = "CPU"
    direct = RFE(settings=base)
    adaptive = RBFEAlchemicalNetworkPlanner()._build_transformation(
        ligand_mapping_edge=mapping, stateA=inputs["stateA"], stateB=inputs["stateB"],
        transformation_protocol=direct).protocol
    manual = direct.settings.unfrozen_copy()
    manual.alchemical_settings.explicit_charge_correction = True
    record = {"panel": panel, "names": [a.name, b.name], "smiles": [a.smiles, b.smiles],
              "ligand_delta_Q_B_minus_A_e": qb - qa, "openfe_difference_A_minus_B_e": qa - qb,
              "map_heavy_atoms": len(mapping.heavy_atom_componentA_to_componentB)}
    for label, protocol in [("direct", direct), ("manual", RFE(settings=manual)), ("RBFE_planner", adaptive)]:
        settings = protocol.settings
        corr = settings.alchemical_settings.explicit_charge_correction
        assert corr == (label != "direct")
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            dag = protocol.create(**inputs)
        warned = any("No charge correction has been requested" in str(w.message) for w in captured)
        assert warned == (not corr)
        record[label] = {"charge_correction": corr, "warned_no_correction": warned,
                         "DAG_units": len(dag.protocol_units),
                         "lambda_windows": settings.lambda_settings.lambda_windows,
                         "replicas": settings.simulation_settings.n_replicas,
                         "production_ns": float(settings.simulation_settings.production_length.m_as(unit.nanosecond))}
        if dry and (manual_setup or label in ("direct", "RBFE_planner")):
            record[label]["hybrid_setup"] = setup_charge(dag, out, qb - qa, corr)
    return record


def mapping_stats(mapper, a, b, center=None):
    maps = list(mapper.suggest_mappings(a, b))
    if not maps:
        return {"maps": 0}
    edge = maps[0]
    heavy = edge.heavy_atom_componentA_to_componentB
    ra, rb = a.to_rdkit(), b.to_rdkit()
    xa, xb = (m.GetConformer().GetPositions() for m in (ra, rb))
    result = {"maps": len(maps), "mapped_heavy": len(heavy),
              "max_displacement_A": round(max(float(np.linalg.norm(xa[i] - xb[j])) for i, j in heavy.items()), 7),
              "heavy_map": sorted((int(i), int(j)) for i, j in heavy.items())}
    try:
        RFE._check_for_bond_breaks(edge)
        result["bond_check"] = "passed"
    except ValueError as ex:
        result["bond_check"] = str(ex)
    if center is not None:
        neighbors = [x.GetIdx() for x in ra.GetAtomWithIdx(center).GetNeighbors() if x.GetAtomicNum() > 1]
        result.update(center_mapped_to_same_index=heavy.get(center) == center,
                      entire_heavy_stereo_neighborhood_identical=all(heavy.get(i) == i for i in [center, *neighbors]),
                      all_heavy_mapped=len(heavy) == ra.GetNumHeavyAtoms() == rb.GetNumHeavyAtoms())
    return result


def stereo_mapping(parent):
    """Reflect the OH and H at the sole defined CDK8 alcohol center over its C-C-C plane."""
    a = Chem.Mol(parent)
    centers = Chem.FindMolChiralCenters(a, includeUnassigned=False)
    assert len(centers) == 1
    c, tag = centers[0]
    groups = {z: [at.GetIdx() for at in a.GetAtomWithIdx(c).GetNeighbors() if at.GetAtomicNum() == z]
              for z in (1, 6, 8)}
    x = a.GetConformer().GetPositions()
    n = np.cross(*(x[groups[6]] - x[c]))
    n /= np.linalg.norm(n)
    oh = groups[8][0]
    moved = groups[1] + [oh] + [at.GetIdx() for at in a.GetAtomWithIdx(oh).GetNeighbors() if at.GetAtomicNum() == 1]
    assert len(moved) == 3
    x[moved] -= 2 * ((x[moved] - x[c]) @ n)[:, None] * n
    b = Chem.Mol(a)
    b.GetConformer().SetPositions(x)
    Chem.RemoveStereochemistry(b)
    Chem.AssignStereochemistryFrom3D(b)
    flipped = dict(Chem.FindMolChiralCenters(b))[c]
    assert tag != flipped
    ca, cb = component(a, "lig_30"), component(b, "lig_30_inverted_control")
    return {"probe": "CDK8 lig_30 with local OH/H reflection, constructed control",
            "center_index": c, "CIP": [tag, flipped], "moved_indices": moved,
            "heavy_atoms": a.GetNumHeavyAtoms(),
            "mapper_results": {name: mapping_stats(mapper, ca, cb, c) for name, mapper in (
                ("Lomap_default", openfe.LomapAtomMapper()),
                ("Lomap_threed_False", openfe.LomapAtomMapper(threed=False)),
                ("Lomap_3D_1A_no_element_change", openfe.LomapAtomMapper(threed=True, max3d=1.0, element_change=False)),
                ("Kartograf_default", openfe.KartografAtomMapper()))}}


def bond_controls(data, source):
    pf = data[FIXTURES[-1]]
    a, b = component(pf["47"]), component(pf["46"])
    defs = ast.parse((source / "tests/conftest.py").read_text())
    broken = next(x for x in defs.body if isinstance(x, ast.FunctionDef) and x.name == "broken_bond_mapping")
    indices = ast.literal_eval(next(x.value for x in ast.walk(broken)
                                    if isinstance(x, ast.keyword) and x.arg == "componentA_to_componentB"))
    edge = openfe.LigandAtomMapping(a, b, indices)
    try:
        RFE._check_for_bond_breaks(edge)
    except ValueError as ex:
        failure = str(ex)
        assert "broken" in failure
    else:
        raise AssertionError("broken bond fixture was accepted")
    return {"pfkfb3_47_to_46_fixture_rejected": failure,
            "Lomap": mapping_stats(openfe.LomapAtomMapper(), a, b),
            "Kartograf": mapping_stats(openfe.KartografAtomMapper(), a, b),
            "Kartograf_allow_breaks": mapping_stats(openfe.KartografAtomMapper(allow_bond_breaks=True), a, b)}


def constraints(repo):
    sample = {"openmm": ["8.1", "8.1.1", "8.3", "8.3.1", "8.4.0.post2", "8.5"],
              "rdkit": ["2025.9.6", "2026.3", "2026.9.3"], "openmmtools": ["0.26.0", "0.26.1.post1", "0.27.0"],
              "lomap2": [], "kartograf": [], "gufe": [], "openff-toolkit": [], "openmmforcefields": []}
    raw = (repo / "pyproject.toml").read_text()
    result = {}
    for d in tomllib.loads(raw)["project"]["dependencies"]:
        req = Requirement(d)
        if req.name in sample:
            installed = version(req.name)
            result[req.name] = {"requirement": d, "line": next(i for i, l in enumerate(raw.splitlines(), 1)
                                                             if f'"{d}"' in l),
                                "installed": installed, "version_allowed": installed in req.specifier,
                                "PEP_440_probes": {v: v in req.specifier for v in sample[req.name]}}
    return result


def run(path, out, dry, benchmarks):
    assert subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip() == COMMIT
    src = path / "src/openfe"
    assert Path(inspect.getfile(RFE)).resolve().is_relative_to(src.resolve())
    tests = src / "tests/data"
    data = fixtures(tests)
    out.mkdir(exist_ok=True, parents=True)
    report = {"commit": COMMIT, "versions": constraints(path), "openfe_module": "source checkout",
              "input_sha256": {f: hashlib.sha256((tests / f).read_bytes()).hexdigest() for f in FIXTURES},
              "geometry": benign_controls(data[FIXTURES[2]]["lig_30"]),
              "Lomap_threed_default": inspect.signature(openfe.LomapAtomMapper).parameters["threed"].default,
              "Kartograf_allow_bond_breaks_default": inspect.signature(openfe.KartografAtomMapper).parameters["allow_bond_breaks"].default,
              "stereo": stereo_mapping(data[FIXTURES[2]]["lig_30"]),
              "bonds": bond_controls(data, src), "charge_pairs": [], "fixture_charge_controls": []}
    for a, b, panel, atom_map in industry_pairs(benchmarks, report):
        print(panel, a.name, b.name, flush=True)
        report["charge_pairs"].append(audit_pair(a, b, panel, out, dry, atom_map))
    assert len(report["charge_pairs"]) == 10
    for a, b, panel in charge_pairs(data):
        print(a.name, b.name, flush=True)
        record = audit_pair(a, b, panel, out, dry)
        report["fixture_charge_controls"].append(record)
    assert len(report["fixture_charge_controls"]) == 10
    (out / "openfe_probes.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return report


def fixed_charge_runs(path, out, benchmarks):
    """Hold the archived partial charges fixed and exercise the manual route to hybrid setup."""
    assert subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip() == COMMIT
    assert Path(inspect.getfile(RFE)).resolve().is_relative_to((path / "src/openfe").resolve())
    out.mkdir(exist_ok=True, parents=True)
    report = {"commit": COMMIT, "versions": constraints(path), "pairs": []}
    for a, b, panel, atom_map in industry_pairs(benchmarks, report, fixed_charges=True):
        print(panel, a.name, b.name, flush=True)
        charge_hashes = []
        for comp in (a, b):
            q = np.array([atom.GetDoubleProp("PartialCharge") for atom in comp.to_rdkit().GetAtoms()], dtype="<f8")
            assert abs(q.sum() - Chem.GetFormalCharge(comp.to_rdkit())) < 1e-6
            charge_hashes.append(hashlib.sha256(q.tobytes()).hexdigest())
        pair = audit_pair(a, b, panel, out, True, atom_map, manual_setup=True)
        pair["input_partial_charge_sha256_f64le"] = charge_hashes
        report["pairs"].append(pair)
    assert len(report["pairs"]) == 10
    (out / "published_charges.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


def upstream_tests(path, out):
    """Save the two nonoverlapping pytest selections for the evidence compiler."""
    label = "base" if out.name == "baseline" else "new"
    assert out.name in ("baseline", "outside")
    if label == "base":
        packages = ("rdkit gufe openff-toolkit openff-units openmm openmmtools openmmforcefields omsf-ambertools "
                    "lomap2 kartograf numpy scipy networkx MDAnalysis mdtraj packaging pydantic pytest parmed tinydb")
        env = {k: version(k) for k in packages.split()}
        env["python"] = sys.version.split()[0]
        (out.parent / "fe_versions.json").write_text(json.dumps(env))
    test_root = path.resolve() / "src/openfe/tests"
    protocols = test_root / "protocols"
    suites = [
        ("expanded", SELECT, [protocols / "openmm_rfe/test_hybrid_top_validation.py",
                              protocols / "restraints/test_geometry_utils.py",
                              protocols / "openmm_rfe/test_hybrid_top_protocol.py"]),
        ("mapping", "central_idx or aromatic_rings or heavy_atoms or lomap or atommapper",
         [test_root / "setup/atom_mapping", protocols / "restraints/test_geometry_utils.py"]),
    ]
    for title, select, files in suites:
        with tempfile.TemporaryDirectory(dir=out.resolve()) as tmp:
            with (out.parent / f"{title}-{label}.log").open("w") as fh:
                subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-o", "addopts=",
                                "--disable-warnings", "--basetemp", str(Path(tmp) / "pytest"), "-q", *files,
                                "-k", select], check=True, stdout=fh, stderr=subprocess.STDOUT, cwd=tmp)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--benchmarks", type=Path, required=True)
    parser.add_argument("--dry-setup", action="store_true")
    parser.add_argument("--upstream-tests", action="store_true")
    parser.add_argument("--published-charges", action="store_true",
                        help="Only run the additional fixed-charge network control, including manual hybrid setup.")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    if args.published_charges:
        fixed_charge_runs(args.checkout, args.out, args.benchmarks)
    else:
        run(args.checkout, args.out, args.dry_setup, args.benchmarks)
    if args.upstream_tests:
        upstream_tests(args.checkout, args.out)

