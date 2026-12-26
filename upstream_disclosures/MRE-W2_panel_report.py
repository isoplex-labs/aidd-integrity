#!/usr/bin/env python3
"""Embargoed W2. Quantify paired identity, charge and geometry controls."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stderr
from copy import deepcopy
from hashlib import sha256
from importlib.metadata import version
import csv
import io
import json
import re
from pathlib import Path

import numpy as np
from dimorphite_dl import protonate_smiles
from openbabel import openbabel as ob
from posebusters import PoseBusters
from posebusters.modules.distance_geometry import check_geometry
from posebusters.modules.identity import check_identity, standard_layers
from posebusters.tools.inchi import standardize_and_get_inchi
from rdkit import Chem, rdBase
from rdkit.Chem import rdDistGeom


def count(flags):
    flags = list(flags)
    n = sum(bool(v) for v in flags)
    return {"n": n, "denominator": len(flags), "fraction": round(n/len(flags), 6) if flags else None}


def key_from_ob(s):
    cv = ob.OBConversion()
    cv.SetInAndOutFormats("smi", "inchikey")
    m = ob.OBMol()
    assert cv.ReadString(m, s)
    return cv.WriteString(m).strip()


def lone_pairs():
    # Same-neighbor-parity examples in Heidenreich's public RDKit report (2026).
    inputs = [
        ("neutral sulfoxide", "C[S@](Cl)=O", "C[S@]2=O.Cl2"),
        ("neutral cyclic sulfoxide", "O=[S@@]1SCC1", "C1S[S@@](=O)C1"),
        ("carbon", "O[C@@H]1SCC1", "C1S[C@@H](O)C1"),
        ("P-H", "[P@@H]1(C)SCC1", "C1S[P@@H](C)C1"),
        ("charge-separated sulfoxide", "C[S@+](Cl)[O-]", "C[S@+]2[O-].Cl2"),
        ("cyclic sulfoxide with charges", "[O-][S@@+]1SCC1", "C1S[S@@+]([O-])C1"),
        ("sulfonium", "C[S@@+]1SCC1", "C1S[S@@+](C)C1"),
        ("aziridine", "C[N@@]1CC1O", "C1[N@@](C)C1O"),
        ("phosphine", "C[P@@]1SCC1", "C1S[P@@](C)C1"),
    ]

    def examine(text):
        mol = Chem.MolFromSmiles(text)
        written = Chem.MolToSmiles(mol)
        new = Chem.MolFromSmiles(written)
        def labels(m):
            Chem.AssignCIPLabels(m)
            return [a.GetSymbol()+"-"+a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")]
        return dict(input=text, canonical=written, cip=labels(mol), reparse_cip=labels(new),
                    rdkit_key=Chem.MolToInchiKey(mol), reparse_key=Chem.MolToInchiKey(new),
                    babel_input_key=key_from_ob(text), babel_export_key=key_from_ob(written))

    pairs = []
    for i, (kind, a, b) in enumerate(inputs):
        x, y = examine(a), examine(b)
        pairs.append(dict(label=kind, control=i < 4, a=x, b=y, cip_differs=x["cip"] != y["cip"],
                          rdkit_key_differs=x["rdkit_key"] != y["rdkit_key"],
                          babel_key_differs=x["babel_input_key"] != y["babel_input_key"]))
    return dict(source="https://github.com/rdkit/rdkit/issues/10048",
                related_change="https://github.com/rdkit/rdkit/pull/10052",
                legacy_stereo_perception=Chem.GetUseLegacyStereoPerception(),
                controls_split=count(t["cip_differs"] for t in pairs[:4]),
                challenge_split=count(t["cip_differs"] for t in pairs[4:]),
                self_roundtrip_cip_change=count(t[k]["cip"] != t[k]["reparse_cip"] for t in pairs for k in ("a", "b")),
                interpretation="Agreement of an internal rewrite and reparse does not establish agreement across parity-equivalent inputs. Open Babel can omit P stereo, so key equality alone is insufficient.",
                pairs=pairs)


def cx():
    cases = [("valid", "*CC* |Sg:n:1,2::ht|"), ("invalid_atom_ids", "*CC* |Sg:n:8,9::ht|"),
             ("unsupported_type", "*CC* |Sg:foo:1,2::ht|"), ("empty_field", "*CC* |Sg:|")]
    out = []
    rdBase.LogToPythonStderr()
    try:
        for label, s in cases:
            for strict in (True, False):
                params = Chem.SmilesParserParams()
                params.strictCXSMILES = strict
                capture = io.StringIO()
                with redirect_stderr(capture):
                    m = Chem.MolFromSmiles(s, params)
                out.append(dict(case=label, input=s, strict=strict, parsed=m is not None,
                                stderr_chars=len(capture.getvalue()),
                                groups=None if m is None else len(Chem.GetMolSubstanceGroups(m)),
                                cx_writer=None if m is None else Chem.MolToCXSmiles(m),
                                plain_writer=None if m is None else Chem.MolToSmiles(m)))
    finally:
        rdBase.LogToPythonLogger()
    return out


def axes(drugs):
    records = []
    for name, i in [("Sotorasib", 26), ("Adagrasib", 15)]:
        r = next(x for x in drugs if x["name"] == name)
        a = Chem.MolFromSmiles(r["smiles"])
        b = Chem.Mol(a)
        axis = a.GetBondWithIdx(i)
        assert {axis.GetBeginAtom().GetSymbol(), axis.GetEndAtom().GetSymbol()} == {"C", "N"}
        axis.SetStereo(Chem.BondStereo.STEREOATROPCW)
        b.GetBondWithIdx(i).SetStereo(Chem.BondStereo.STEREOATROPCCW)
        strings = [Chem.MolToCXSmiles(x) for x in (a, b)]
        tags = [[str(t.GetStereo()) for t in Chem.MolFromSmiles(s).GetBonds() if "ATROP" in str(t.GetStereo())]
                for s in strings]
        records.append(dict(name=name, bond_index_zero_based=i, input_axis_tags=r["n_axial_tags"],
                            atoms=[axis.GetBeginAtomIdx(), axis.GetEndAtomIdx()], cx= strings,
                            parsed_axis_labels=tags, plain_smiles_identical=Chem.MolToSmiles(a) == Chem.MolToSmiles(b),
                            identity_equivalent=check_identity(a, b)["results"].get("inchi_overall")))
    return dict(scope="Opposite artificial labels on selected C-N axes of the parent graphs. No assignment of marketed axial configuration, stability or kinetic barrier.", cases=records)


def identity():
    cases = [
        ("acid", "CC(=O)O", "CC(=O)[O-]", ""),
        ("base", "CN", "C[NH3+]", ""),
        ("ampholyte", "O=C([O-])[C@@H]([NH3+])C", "O=C(O)[C@@H](N)C", ""),
        ("tautomer", "O=c1cccc[nH]1", "Oc1ccccn1", "/FixedH"),
        ("metal connectivity", "Cl[Cu]Cl.Br[Cu]Br", "Cl[Cu]Br.Cl[Cu]Br", "/RecMet"),
        ("carbon stereo control", "C[C@H](O)Cl", "C[C@@H](O)Cl", ""),
    ]
    rows = []
    for label, s, t, option in cases:
        a, b = Chem.MolFromSmiles(s), Chem.MolFromSmiles(t)
        result = check_identity(a, b)["results"]
        rows.append(dict(case=label, inputs=[s, t], charges=[Chem.GetFormalCharge(x) for x in (a, b)],
                         raw_standard_inchi=[Chem.MolToInchi(x) for x in (a, b)],
                         pb_standardized_inchi=[standardize_and_get_inchi(x) for x in (a, b)],
                         pb_inchi_equivalent=result.get("inchi_overall"),
                         contrast_option=option or None,
                         contrast=[standardize_and_get_inchi(x, options=option) for x in (a, b)] if option else None))
    return dict(module="posebusters/modules/identity.py", standardization="posebusters/tools/inchi.py",
                standard_layers=standard_layers, examples=rows)


def config_and_bounds(drugs, folders):
    modes = {}
    for mode in ["mol", "dock", "redock"]:
        cfg = PoseBusters(config=mode).config
        funcs = [row["function"] for row in cfg["modules"]]
        geom = next(r for r in cfg["modules"] if r["function"] == "distance_geometry")
        modes[mode] = dict(functions=funcs, identity="identity" in funcs,
                           bounds=geom["parameters"]["bound_matrix_params"])
        if mode == "dock":
            params = deepcopy(geom["parameters"])
            keys = geom["chosen_binary_test_output"]
    changes = []
    for r in drugs:
        if r["category"] != "macrocycle":
            continue
        m = Chem.MolFromMolFile(str(folders/str(r["cid"])/"wrong.mol"))
        bounds, tests = [], []
        for flag in [False, True]:
            params["bound_matrix_params"]["useMacrocycle14config"] = flag
            bounds.append(rdDistGeom.GetMoleculeBoundsMatrix(m, **params["bound_matrix_params"]))
            result = check_geometry(Chem.Mol(m), **params)["results"]
            tests.append({k: None if not np.isfinite(result[k]) else bool(result[k]) for k in keys})
        delta = np.abs(bounds[0]-bounds[1])
        changes.append(dict(name=r["name"], changed_matrix_cells=int((delta > 1e-7).sum()),
                            changed_1_4_cells=int(((Chem.GetDistanceMatrix(m)==3) & (delta > 1e-7)).sum()),
                            max_bound_delta_A=round(float(delta.max()), 6),
                            default=tests[0], enabled=tests[1], changed_verdict=tests[0] != tests[1]))
    return dict(installed_config=modes, macrocycle_challenge_geometry=changes)


def charge_of(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError("Unparseable output microstate")
    return dict(smiles=s, net=Chem.GetFormalCharge(m), charged_atoms=sum(a.GetFormalCharge() != 0
                for a in m.GetAtoms()))


def ionization(r):
    s = r["smiles"]
    initial = charge_of(s)
    assert initial["net"] == initial["charged_atoms"] == 0
    cv = ob.OBConversion()
    cv.SetInAndOutFormats("smi", "can")
    m = ob.OBMol()
    assert cv.ReadString(m, s)
    m.CorrectForPH(7.4)
    b = charge_of(cv.WriteString(m).strip())
    states = protonate_smiles(s, ph_min=7.4, ph_max=7.4, precision=0)
    assert len(states) == 1
    d = charge_of(states[0])
    for point in (b, d):
        if point["charged_atoms"]:
            parent, state = Chem.MolFromSmiles(s), Chem.MolFromSmiles(point["smiles"])
            check = check_identity(state, parent, inchi_options="w")["results"]
            point["raw_inchi_equal"] = Chem.MolToInchi(parent) == Chem.MolToInchi(state)
            point["PB_identity_equal"] = check.get("inchi_overall")
            point["PB_standardized_inchi"] = check["inchi_docked"]
    more = [charge_of(t) for t in protonate_smiles(s, ph_min=7.4, ph_max=7.4, precision=1)]
    return {"openbabel": b, "dimorphite": d,
            "both_assign_formal_sites": min(b["charged_atoms"], d["charged_atoms"]) > 0,
            "same_nonzero_net": d["net"] == b["net"] != 0,
            "both_nonzero_net": d["net"] != 0 and b["net"] != 0,
            "both_zwitterionic": b["net"] == d["net"] == 0 and min(b["charged_atoms"], d["charged_atoms"])>0,
            "dimorphite_precision1": dict(n_states=len(more), net_set=sorted(set(x["net"] for x in more)),
                                          all_have_formal_sites=all(x["charged_atoms"]>0 for x in more))}


def charge_summary(drugs):
    rows = [r["pH7_4"] for r in drugs]
    checks = {k: count(r[k] for r in rows) for k in ("both_assign_formal_sites", "same_nonzero_net",
                                                       "both_nonzero_net", "both_zwitterionic")}
    for tool in ("openbabel", "dimorphite"):
        checks[tool+"_nonzero_net"] = count(r[tool]["net"] != 0 for r in rows)
        checks[tool+"_formal_sites"] = count(r[tool]["charged_atoms"] > 0 for r in rows)
        changed = [r[tool] for r in rows if r[tool]["charged_atoms"]]
        checks[tool+"_PB_equivalent_among_charged"] = count(s["PB_identity_equal"] is True for s in changed)
        checks[tool+"_PB_equivalent_despite_raw_difference"] = count(
            s["PB_identity_equal"] is True for s in changed if not s["raw_inchi_equal"])
    checks["either_assigns_sites"] = count(any(x[t]["charged_atoms"] for t in ("openbabel", "dimorphite"))
                                           for x in rows)
    checks["dimorphite_default_all_variants_charged_sites"] = count(
        x["dimorphite_precision1"]["all_have_formal_sites"] for x in rows)
    checks["different_net_predictions"] = [r["name"] for r in drugs
        if r["pH7_4"]["dimorphite"]["net"] != r["pH7_4"]["openbabel"]["net"]]
    return {"method": "All 50 parent inputs have zero charged atoms. Open Babel CorrectForPH(7.4) and Dimorphite-DL at [7.4,7.4] precision=0. Precision=1 enumerated separately. Formal sites include zwitterions. Concordance on presence does not require matching sites or sign.",
            "scope": "Rule-model representation sensitivity, not observed physiological populations. Ionizable sites, pKa, salts and tautomers are model dependent. Compare curated examples separately.",
            "counts": checks,
            "curated_pKa_spot_checks": [
                {"name":"Rifampicin", "cid":135398735, "pKa":[1.7,7.9], "interpretation":"Zwitterion plausible. Point models predict opposite net signs."},
                {"name":"Enalapril", "cid":5388962, "pKa":[3.0,5.4], "interpretation":"Carboxylic acid and secondary amine. Net anion plausible even when both models return a zwitterion."},
                {"name":"Gabapentin", "cid":3446, "pKa":[3.68,10.70], "interpretation":"A zwitterionic state is consistent with these values."},
                {"name":"Warfarin", "cid":54678486, "pKa":[5.0], "interpretation":"Acidic group supports a net anion. The two point models disagree."}],
            "pKa_source_template":"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section=Dissociation-Constants"}


def diagnose_unreadable(file):
    lines = [l for l in file.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    block = "\n".join(l[:66] for l in lines)+"\nEND\n"
    capture = io.StringIO()
    rdBase.LogToPythonStderr()
    try:
        with redirect_stderr(capture):
            assert Chem.MolFromPDBBlock(block) is None
    finally:
        rdBase.LogToPythonLogger()
    msg = capture.getvalue()
    if "Element 'G' not found" in msg:
        return {"reason":"unrecognized pseudo-element", "atom_type":"G0"}
    hit = re.search(r"Cannot determine element for PDB atom #(\d+)", msg)
    if not hit:
        raise ValueError("Unclassified parse failure")
    number = int(hit[1])
    line, = [l for l in lines if int(l[6:11]) == number]
    return {"reason":"element inference failed", "pdb_atom":number, "atom_type":line.split()[-1]}


def roundtrip_summary(rows):
    result = {}
    for field in ("pdb_default", "pdb_flavor2", "pdb_single_conect", "pdb_no_conect", "naive", "template"):
        values = [row[field] for row in rows]
        mapped = [v for v in values if v.get("coordinate_bijection")]
        item = {"read_failures": count(not v["parsed"] for v in values),
                "not_exact_including_unreadable": count(not v["exact"] for v in values),
                "nonisomeric_graph_difference_among_readable": count(not v["same_nonisomeric_smiles"]
                                                                      for v in values if v["parsed"]),
                "mapped": len(mapped),
                "order_changed_on_shared_edges": count(v["order_changes_on_common_edges"] > 0 for v in mapped),
                "connectivity_changed": count(v["edge_additions_or_deletions"] > 0 for v in mapped)}
        for label in ("tetra", "alkene"):
            item[label+"_label_loss_or_change"] = count(v[label+"_missing_or_changed"] > 0 for v in mapped
                                                        if v[label+"_expected"] > 0)
            item[label+"_new_labels"] = count(v[label+"_added"] > 0 for v in mapped)
        result[field] = item
    result["meeko_write_failure"] = count(not r["meeko"]["prepared"] for r in rows)
    result["naive_read_failures_by_input_atom_type"] = dict(Counter(
        r["naive"]["diagnostic"]["atom_type"] for r in rows if not r["naive"]["parsed"]))
    result["meeko_default_reader_failure"] = count(not r["default_reader"]["parsed"] for r in rows)
    result["meeko_boron_key_error"] = count(r["default_reader"].get("error_type") == "KeyError" and
                                            r["default_reader"].get("message") == "'B'" for r in rows
                                            if r["category"] == "organoboron")
    result["macrocycle_CG0_G0"] = count(r["meeko"]["CG0"] > 0 and r["meeko"]["G0"] > 0
                                         for r in rows if r["category"] == "macrocycle")
    return result


def pb_summary(rows):
    paired = [r for r in rows if r["challenge"]]
    accepted = [r for r in paired if r["pb"]["vina"]["accepted"]]
    verified = [r for r in accepted if r["pb"]["vina"]["coordinate_match"]]
    def summary(lst):
        eligible = [r["pb"] for r in lst]
        scored = [x["vina"] for x in eligible if x["vina"]["accepted"]]
        ok = [v for v in scored if v["coordinate_match"]]
        return dict(n_pairs=len(lst), mol_all_pass=count(x["mol"]["all_pass"] for x in eligible),
                    prefitted_identity_reject=count(x["identity"]["inchi_overall"] is False for x in eligible),
                    vina_accepted=len(scored), dock_all_pass=count(v["dock"]["all_pass"] for v in scored),
                    coordinate_verified_dock_pass=count(v["dock"]["all_pass"] for v in ok),
                    redock_stereo_reject=count(bool({"tetrahedral_chirality", "double_bond_stereochemistry"}
                                              & set(v["redock"]["failed"])) for v in scored))

    def pdb_counts(values):
        rows = [r for r in values if r["parsed"]]
        damaged = [r["dock"] for r in rows if not r["same_isomeric_smiles"]]
        return dict(submitted=len(values), parsed=len(rows), altered=len(damaged),
                    altered_21_of_22=count(x["passed"] == 21 for x in damaged),
                    altered_22_of_22=count(x["passed"] == 22 for x in damaged),
                    pass_histogram=dict(Counter(x["passed"] for x in damaged)),
                    failure_counts=dict(Counter(k for x in damaged for k in x["failed"])))
    return dict(all=summary(paired),
                source_specified=summary([x for x in paired if x["challenge"]["source_stereo_specified"]]),
                synthetic_pair=summary([x for x in paired if not x["challenge"]["source_stereo_specified"]]),
                by_kind={t: summary([r for r in paired if r["challenge"]["kind"] == t])
                         for t in ("enantiomer", "diastereomer", "E/Z")},
                no_stereo_challenge=[r["name"] for r in rows if not r["challenge"]],
                excluded_by_vina=[r["name"] for r in paired if r not in accepted],
                coordinate_mismatch=[r["name"] for r in accepted if r not in verified],
                dock_all_pass_names=[r["name"] for r in accepted if r["pb"]["vina"]["dock"]["all_pass"]],
                dock_failed_checks=dict(Counter(key for r in accepted for key in r["pb"]["vina"]["dock"]["failed"])),
                unplaced_bond_order_free=pdb_counts([r["pb"]["unplaced_bond_order_free_pdb"] for r in paired]),
                docked_bond_order_free=pdb_counts([r["pb"]["vina"]["bond_order_free_pdb"] for r in accepted]))


def main():
    p = ArgumentParser(description=__doc__)
    for name in ["panel", "compounds", "output"]:
        p.add_argument(name, type=Path)
    a = p.parse_args()
    drugs, extra = [], []
    for row in csv.DictReader(a.panel.open()):
        d = a.compounds / row["cid"]
        r = json.loads((d/"seams.json").read_text())
        assert r["name"] == row["name"] and row["smiles"] == r["smiles"]
        r["pH7_4"] = ionization(r)
        if not r["naive"]["parsed"]:
            r["naive"]["diagnostic"] = diagnose_unreadable(d/"input.pdbqt")
        if r["challenge"]:
            r["pb"] = json.loads((d/"pb.json").read_text())
            assert r["name"] == r["pb"]["name"]
        (drugs if row["cohort"] == "FDA" else extra).append(r)
    assert len(drugs) == 50 and len(extra) == 1
    results = {
        "n_drugs": len(drugs),
        "scope": "Public parent graphs linked to 50 current or historical Drugs@FDA product records, including salts and active moieties. One additional non-panel alkene and small diagnostic graphs are excluded from all FDA denominators.",
        "sources": {"FDA": "https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files",
            "FDA_zip_sha256": "f96ca64661edb19972a4f521977d36abd20a652e1169dbcc45ee37b4019c1b53",
            "PubChem": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES,InChIKey,MolecularFormula,Title/JSON",
            "panel_sha256": sha256(a.panel.read_bytes()).hexdigest(), "panel_file":"w2_panel.csv"},
        "versions": {k: version(k) for k in ("rdkit", "meeko", "posebusters", "vina", "openbabel-wheel", "dimorphite-dl")},
        "method": {
            "conformer": "ETKDGv3, random coordinates, seed 12011, MMFF94s or UFF, max 1500 iterations. One prepared conformer per graph.",
            "PDB": "Heavy atoms, proximity bonding. Flavor 0 default, flavor 2 can retain repeated CONECT entries, 8 writes single adjacency, 10 verified no CONECT.",
            "PDBQT": "Meeko defaults with index remarks. Naive reader keeps atom lines columns 1-66 only. Template reader uses PDBQTMolecule(skip_typing=True) and RDKitMolCreate. Default atom typing checked separately.",
            "endpoints": "Exact means canonical isomeric SMILES. Nonisomeric difference includes graph, charge or bond order. Match heavy atoms by same coordinates within 0.002 A. Report CIP loss/change among eligible mapped molecules. Altered graph priorities can change CIP without a physical inversion. Alkene fields include stereolabeled C=N.",
            "stereo": "One inversion per eligible graph. Prefer P/S over C. Synthetic pairs for single unspecified sites have no marketed-isomer interpretation. E/Z controls use the labeled alkene subset. Plain parent graphs do not encode an axial assignment.",
            "PB": "PoseBusters stock thresholds, energy module num_threads=2. Missing is not a pass. Unplaced is the generated conformer in its original frame. Vina 1.2.7 uses cpu=2, seed 12011, exhaustiveness 4, 5 requested modes, 3HTB center [22.7142,-25.2627,-3.283], 20 A box, spacing 0.375 A. Score first pose. Redock uses the embedded reference only as a stereo control. No crystallographic RMSD inference.",
            "pH": "Model sensitivity evaluated independently of neutral-parent graph and docking experiments."
        },
        "summary": {"roundtrip": roundtrip_summary(drugs), "posebusters": pb_summary(drugs),
                    "pH7_4": charge_summary(drugs)},
        "lone_pair_controls": lone_pairs(), "cxsmiles": cx(), "axial_controls": axes(drugs),
        "identity_controls": identity(), "posebusters_config": config_and_bounds(drugs, a.compounds),
        "drugs": drugs, "extra_non_panel": extra}
    a.output.write_text(json.dumps(results, indent=2, allow_nan=False, ensure_ascii=False)+"\n")


if __name__ == "__main__":
    main()
