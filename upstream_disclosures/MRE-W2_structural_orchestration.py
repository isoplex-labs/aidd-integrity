#!/usr/bin/env python3
"""Embargoed public fixtures. CPU, no trained weights, no sequence generation."""
import argparse
import ast
from collections import Counter
from contextlib import redirect_stderr, redirect_stdout
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import subprocess
import string
import sys
from types import SimpleNamespace
import warnings

import numpy as np
from scipy.spatial import cKDTree

IP_COMMIT = "6174cf9e71cb1bd660cc805856a18c4871a6dec3"
IP_HASH = "10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def git_rev(repo):
    return subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip()


def ligandmpnn(repo, public, out):
    sys.path.insert(0, str(repo))
    import data_utils as du
    import prody
    import torch

    src = public / "3HTB.pdb"
    lines = src.read_text().splitlines()
    protein = [l for l in lines if l.startswith("ATOM  ")]
    ligand = [l for l in lines if l.startswith("HETATM") and l[17:20] == "JZ4"]
    assert len(ligand) == 10
    moved = [l[:21]+"B"+l[22:] for l in ligand]
    blank = [l[:76]+"  "+l[78:] for l in ligand]
    # Keep all deposited heteroatoms to test whether an overall nonzero count can hide JZ4 loss.
    def replace_jz4(replacements):
        mapping = dict(zip(ligand, replacements, strict=True))
        return [mapping.get(line, line) for line in lines]
    cases = [("unfiltered_deposition", lines, []), ("native_A", protein+ligand, []),
             ("blank_ligand_elements", protein+blank, []),
             ("blank_all_elements", [l[:76]+"  "+l[78:] for l in protein]+blank, []),
             ("ligand_B", protein+moved, []), ("A_only", protein+moved, ["A"]),
             ("A_and_B", protein+moved, ["A", "B"]),
             ("full_blank_JZ4", replace_jz4(blank), []),
             ("full_A_only", replace_jz4(moved), ["A"]),
             ("full_A_and_B", replace_jz4(moved), ["A", "B"])]
    expected = np.array([[float(l[j:j+8]) for j in (30, 38, 46)] for l in ligand])
    results = {}
    for label, rows, chains in cases:
        path = out / (label+".pdb")
        path.write_text("\n".join(rows)+("\n" if rows[-1].strip() == "END" else "\nEND\n"))
        stderr, stdout = io.StringIO(), io.StringIO()
        with warnings.catch_warnings(record=True) as caught, redirect_stderr(stderr), redirect_stdout(stdout):
            warnings.simplefilter("always")
            q, _, other, _, _ = du.parse_PDB(str(path), device="cpu", chains=chains)
        y = q["Y"][q["Y_m"].bool()].numpy()
        matched = sum(bool(np.any(np.linalg.norm(y-xyz, axis=1) < .001)) for xyz in expected)
        info = dict(chains=chains, Y_shape=list(q["Y"].shape), Y_m=q["Y_m"].tolist(),
                    Y_t=q["Y_t"].tolist(), valid_context_atoms=int(q["Y_m"].sum()),
                    JZ4_heavy_retained=matched, JZ4_loss_fraction=(10-matched)/10,
                    n_other_before_element_filter=len(other) if other is not None else 0,
                    warnings=len(caught), stderr_chars=len(stderr.getvalue()), stdout_chars=len(stdout.getvalue()),
                    complete_backbone_positions=int(q["mask"].sum()))
        q["chain_mask"] = torch.ones_like(q["mask"])
        try:
            z = du.featurize(q, model_type="ligand_mpnn", use_atom_context=True)
        except IndexError as exc:
            info["featurize"] = {"completed": False, "exception": type(exc).__name__, "message": str(exc)}
        else:
            info["featurize"] = {"completed": True, "active_context": int(z["Y_m"].sum()),
                                 "positions_within_cutoff": int(z["mask_XY"].sum())}
        results[label] = info
    cli = {}
    for file in ("run.py", "score.py"):
        module = ast.parse((repo/file).read_text())
        arg, = [n for n in ast.walk(module) if isinstance(n, ast.Call) and n.args and
                isinstance(n.args[0], ast.Constant) and n.args[0].value == "--verbose"]
        default, = [ast.literal_eval(k.value) for k in arg.keywords if k.arg == "default"]
        msg = [n.lineno for n in ast.walk(module) if isinstance(n, ast.Constant) and
               n.value == "No ligand atoms parsed"]
        cli[file] = dict(verbose_default=default, flag_line=arg.lineno, no_ligand_print_lines=msg)
    return dict(commit=git_rev(repo), source="data_utils.py:781-789,833-851,899-955",
                pdb="3HTB", pdb_sha256=digest(src), prody=prody.__version__, torch=torch.__version__,
                design="All protein ATOM records and JZ4 only unless labeled unfiltered or full. Match JZ4 positions within 0.001 A. Warning counts cover parse_PDB after import. No model inference.",
                controls=results, cli_static=cli,
                scope="parse_PDB gives no diagnostic. Both verbose CLI entry points print an empty-context notice by default. Blank elements subsequently fail featurization on this isolated fixture.")


def extract(file, name, env):
    module = ast.parse(file.read_text())
    node, = [n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == name]
    exec(compile(ast.Module(body=[node], type_ignores=[]), file.name, "exec"), env)
    return env[name]


def bindcraft(repo, public, out):
    main = repo / "bindcraft.py"
    score_py = repo / "functions/pyrosetta_utils.py"
    mpnn_py = repo / "functions/colabdesign_utils.py"
    bind = [n for n in ast.walk(ast.parse(main.read_text())) if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "binder_chain" for t in n.targets)]
    default = ast.literal_eval(bind[0].value)
    ss_lines = [n.lineno for n in ast.walk(ast.parse(mpnn_py.read_text())) if isinstance(n, ast.Call)
                and isinstance(n.func, ast.Name) and n.func.id == "calc_ss_percentage" and
                any(isinstance(t, ast.Constant) and t.value == "B" for t in n.args)]
    chains = {}
    lines = []
    for chain, source, original, shift in [("A", "1A22", "A", 0), ("B", "1A22", "B", 0),
                                            ("C", "1SVX", "A", 200)]:
        pts = []
        for line in (public / (source+".pdb")).read_text().splitlines():
            if not line.startswith("ATOM  ") or line[21] != original or line[16] not in " A":
                continue
            if line[76:78].strip() in ("H", "D"):
                continue
            x, y, z = [float(line[j:j+8]) for j in (30, 38, 46)]
            pts.append([x+shift, y, z])
            lines.append(f"ATOM  {len(lines)+1:5d}"+line[11:21]+chain+line[22:30]+f"{x+shift:8.3f}"+line[38:])
        chains[chain] = np.array(pts)
    fixture = out / "decoy.pdb"
    fixture.write_text("\n".join(lines)+"\nEND\n")

    # Counterfactual with the normal two-segment export. No neural model is needed for renumbering.
    shared = public/"colab_shared_protein.py"
    assert digest(shared) == "6f82d6707580395980144dbdc0029ce8c853b2f461b2699d846f11d6892374d1"
    prep, utils = public/"colab_af_prep.py", public/"colab_af_utils.py"
    assert "self._lengths = [self._target_len, self._binder_len]" in prep.read_text()
    assert "renum_pdb_str(p_str, self._lengths)" in utils.read_text()
    renum = extract(shared, "renum_pdb_str", {"alphabet_list": list(string.ascii_uppercase+string.ascii_lowercase)})
    lengths = [len({r[22:27] for r in lines if r[21] == chain}) for chain in "ABC"]
    def remapped(parts):
        new = renum("\n".join(lines), parts).splitlines()
        assignment = {ch: sorted({dst[21] for src, dst in zip(lines, new, strict=True)
                                  if src[21] == ch}) for ch in "ABC"}
        coords = [cKDTree(np.array([[float(line[j:j+8]) for j in (30, 38, 46)]
                                   for line in new if line[21] == ch])) for ch in "AB"]
        return dict(lengths=parts, output_chain_by_input=assignment,
                    contacts_A_B_5A=int(coords[0].count_neighbors(coords[1], 5.0)))
    export = dict(commit="8fd167defd1b0f98e29f00584ff4f3987e6935dc",
                  sources=["colabdesign/af/prep.py:217-226", "colabdesign/af/utils.py:64-79",
                           "colabdesign/shared/protein.py:73-102"],
                  sha256={p.name:digest(p) for p in [prep, utils, shared]},
                  two_segments=remapped([sum(lengths[:2]), lengths[2]]),
                  three_segments=remapped(lengths),
                  scope="Source-extracted renum_pdb_str. Binder preparation groups target residues into one length. Default renumbering then makes A_B target versus binder in the two-segment export. This is a conditional hazard for retained chain IDs.")

    def contacts(partners):
        left, right = partners.split("_")
        aa, bb = [cKDTree(np.vstack([chains[c] for c in group])) for group in (left, right)]
        return int(aa.count_neighbors(bb, 5.0))

    class StopAfterInterface(Exception):
        pass

    class Spy:
        def __init__(self):
            self.calls = {}

        def __getattr__(self, key):
            def record(*args, **kwargs):
                if key in ("set_interface", "source_chain", "target_chain"):
                    self.calls[key] = args[0]
                if key == "prep_inputs":
                    self.calls["chain"] = kwargs["chain"]
                    self.calls["fix_pos"] = kwargs["fix_pos"]
                if key == "apply" and "set_interface" in self.calls:
                    raise StopAfterInterface
            return record

    spy = Spy()
    pose_api = SimpleNamespace(get_chain_id_from_chain=lambda chain, pose: chain)
    fake = SimpleNamespace(pose_from_pdb=lambda path: spy, get_fa_scorefxn=lambda: None,
                           rosetta=SimpleNamespace(core=SimpleNamespace(pose=pose_api)))
    env = dict(pr=fake, InterfaceAnalyzerMover=lambda: spy, AlignChainMover=lambda: spy,
               clear_mem=lambda: None, clean_pdb=lambda path: None, mk_mpnn_model=lambda **kw: spy)
    score = extract(score_py, "score_interface", env)
    align = extract(score_py, "align_pdbs", env)
    mpnn = extract(mpnn_py, "mpnn_gen_sequence", env)
    cases = {}
    for binder in (default, "C"):
        spy.calls.clear()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                score(str(fixture), binder)
            except StopAfterInterface:
                pass
            selected = spy.calls["set_interface"]
            count = contacts(selected)
            spy.calls.pop("set_interface")
            align(str(fixture), str(fixture), "A,B", "A,B")
            mpnn(str(fixture), binder, "", dict(backbone_noise=0, model_path="", mpnn_weights="",
                 mpnn_fix_interface=False, omit_AAs="", sampling_temp=0.1, num_seqs=1))
        cases[binder] = dict(interface=selected, contacts_5A=count, warnings=len(caught), **spy.calls)
    return dict(commit=git_rev(repo), sources=["bindcraft.py:131", "functions/pyrosetta_utils.py:20-30,151-170",
                "functions/colabdesign_utils.py:108,345-366"], default_binder=default,
                assignment_line=bind[0].lineno, ss_chain_B_call_lines=ss_lines,
                pdb_hashes={p: digest(public/(p+".pdb")) for p in ("1A22", "1SVX")},
                fixture="1A22 A+B as a heterodimer. Designed off7 from 1SVX A relabeled C, translated 200 A along x as a detached negative control. No binding claim.",
                unit_scope="Execute source-extracted functions with call recorders. Stop score_interface at mover.apply. No PyRosetta energies or learned models. Applies when target chains remain A,B and binder is C.",
                heavy_atom_counts={k: len(v) for k,v in chains.items()}, intended_interface="AB_C",
                intended_contacts_5A=contacts("AB_C"), calls_by_binder_arg=cases, colabdesign_export=export)


def protenix(repo, public, out):
    os.environ["PROTENIX_ROOT_DIR"] = str(out.resolve())
    (out/"common").mkdir(exist_ok=True)
    ccd = out/"common/components.cif"
    ccd.write_text("\n".join((public / (k+".cif")).read_text() for k in ["ASN", "JZ4", "NAG", "BMA", "HOH"]))
    sys.path.insert(0, str(repo))
    from protenix.data.utils import CIFWriter
    from protenix.version import __version__
    import biotite
    import biotite.structure as st
    import gemmi

    def atom(chain, entity, n, res, symbol, coord):
        return st.Atom([coord, 0., 0.], chain_id=chain, res_id=n, res_name=res, atom_name=symbol,
                       element=symbol[0], hetero=chain != "A", label_asym_id=chain, label_entity_id=entity)

    arr = st.array([atom("A", "1", 1, "ASN", "CA", 0.), atom("B", "2", 1, "NAG", "O4", 4.),
                    atom("B", "2", 2, "BMA", "C1", 5.45), atom("C", "3", 167, "JZ4", "C4", 9.),
                    atom("D", "4", 301, "HOH", "O", 15.)])
    arr.bonds = st.BondList(len(arr))
    arr.bonds.add_bond(1, 2, st.BondType.SINGLE)

    def parse(b):
        def col(key):
            return list(b.find_values("_"+key))
        parents = set(zip(col("entity_poly_seq.entity_id"), col("entity_poly_seq.num")))
        obs = []
        for name, entity, seq, auth in zip(*(col("atom_site."+key) for key in
                                ("label_comp_id", "label_entity_id", "label_seq_id", "auth_seq_id")), strict=True):
            obs.append(dict(component=name, entity=entity, label_seq_id=seq, auth_seq_id=auth,
                            numeric_without_poly_parent=seq.isdigit() and (entity, seq) not in parents))
        return dict(entities=dict(zip(col("entity.id"), col("entity.type"))), atoms=obs,
                    branch_categories=[s for s in b.get_mmcif_category_names() if "branch" in s],
                    connection_label_ids=[col(f"struct_conn.ptnr{i}_label_seq_id") for i in [1, 2]])

    saved = {}
    for case, atoms, mapping in [("mixed", arr, {"1":"polypeptide(L)"}), ("ligand_only", arr[3:4], {})]:
        dst = out / f"{case}.cif"
        CIFWriter(atoms, mapping).save_to_cif(str(dst), entry_id=case)
        string = CIFWriter.to_mmcif_string(atoms, mapping, entry_id=case)
        saved[case] = dict(file=parse(gemmi.cif.read_file(str(dst)).sole_block()),
                           string=parse(gemmi.cif.read_string(string).sole_block()))
    native = gemmi.cif.read_file(str(public/"3HTB.cif")).sole_block()
    native_jz4 = [list(row) for row in native.find("_atom_site.", ["label_comp_id", "label_seq_id",
                                                                  "auth_seq_id"]) if row[0] == "JZ4"]
    return dict(commit=git_rev(repo), version=__version__, biotite=biotite.__version__, gemmi=gemmi.__version__,
                sources=["protenix/data/utils.py:635-650,746-818,819-873"],
                scope="Unmodified CIFWriter with five public CCD components. One atom per component, explicit O4-C1 inter-sugar bond. Gemmi parse and parent-link check only, no full dictionary validator.",
                reference="https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_seq_id.html",
                issue="https://github.com/bytedance/Protenix/issues/376", examples=saved,
                native_JZ4_counts=dict(Counter("/".join(r) for r in native_jz4)),
                reference_cif_sha256=digest(public/"3HTB.cif"), ccd_subset_sha256=digest(ccd))


def ipsae(public, out):
    script = public / "ipsae.py"
    assert digest(script) == IP_HASH
    src = public / "examples"
    cif = src/"fold_aurka_0_tpx2_0_model_0.cif"
    data = src/"fold_aurka_0_tpx2_0_full_data_0.json"
    af = json.loads(data.read_bytes())
    text = cif.read_text()
    atoms = [l.split() for l in text.splitlines() if l.startswith(("ATOM ", "HETATM "))]
    tokens = [r for r in atoms if r[3] == "CA" or r[5] == "TPO" or r[8] == "."]
    chains = np.array(af["token_chain_ids"])
    assert [r[6] for r in tokens] == chains.tolist()
    assert [int(r[15]) for r in tokens] == af["token_res_ids"]
    confidences = np.array(af["atom_plddts"])[[int(t[1])-1 for t in tokens]]
    pae = np.array(af["pae"])
    ca = np.array([t[3] == "CA" for t in tokens])
    ligand = np.array([t[8] == "." for t in tokens])
    assert pae.shape == (len(tokens), len(tokens)) == (372, 372)
    expected = pae[np.ix_(ca, ca)]
    groups = Counter(t[6]+t[8] for t in tokens if t[5] == "TPO")

    def run(label, atom_text, keep=None, need_plddt=True):
        d = out / label
        d.mkdir(exist_ok=True)
        (d/"input.cif").write_text(atom_text)
        if keep is None:
            (d/"full_data.json").write_bytes(data.read_bytes())
            file = "full_data.json"
        else:
            file = "pae.npz"
            np.savez(d/file, pae=pae[np.ix_(keep, keep)])
            if need_plddt:
                np.savez(d/"plddt.npz", plddt=confidences[keep])
            else:
                (d/"plddt.npz").unlink(missing_ok=True)
        proc = subprocess.run([sys.executable, str(script.resolve()), file, "input.cif", "10", "10"],
                              cwd=d, text=True, capture_output=True)
        r = dict(rc=proc.returncode, array_tokens=len(tokens) if keep is None else int(keep.sum()),
                 index_warning=any(t in proc.stdout.lower() for t in ("indexerror", "misalign", "mask mismatch")))
        if proc.returncode:
            r["exception"] = proc.stderr.strip().splitlines()[-1]
            assert r["exception"].startswith("IndexError:")
        else:
            scores = {}
            for line in (d/"input_10_10.txt").read_text().splitlines():
                cols = line.split()
                if len(cols) > 6 and cols[4] == "asym":
                    scores[cols[0]+"_to_"+cols[1]] = float(cols[5])
            assert set(scores) == {"A_to_B", "B_to_A"}
            r["ipSAE"] = scores
        return r

    full = np.ones(len(tokens), dtype=bool)
    collapsed = ca | ligand
    # Rename the two labels ONLY in the parser control, keeping all coordinates fixed.
    control = text.replace(" TPO ", " THR ")
    no_ligand = "\n".join(l for l in text.splitlines()
                          if not (l.startswith("HETATM ") and l.split()[8] == "."))+"\n"
    tests = {"native_AF3": run("native", text),
             "expanded_NPZ": run("expanded", text, full),
             "compressed_NPZ": run("compressed", text, collapsed),
             "compressed_residue_mask_control": run("aligned", control, collapsed),
             "compressed_no_ligand": run("nometal", no_ligand, ca),
             "compressed_no_ligand_no_plddt": run("paeonly", no_ligand, ca, False)}
    reference = tests["native_AF3"]["ipSAE"]
    assert reference == tests["expanded_NPZ"]["ipSAE"] == tests["compressed_residue_mask_control"]["ipSAE"]
    predicted = tests["compressed_NPZ"]["ipSAE"]
    correct = np.arange(int(ca.sum()))
    selected = np.where(ca)[0]
    seen = chains[collapsed][selected]
    wanted = chains[ca]
    swapped = Counter(a+"->"+b for a, b in zip(wanted, seen) if a != b)
    picked_pae = pae[np.ix_(collapsed, collapsed)][np.ix_(selected, selected)]
    assert np.array_equal(pae[np.ix_(collapsed, collapsed)][:len(correct), :len(correct)], expected)
    across = wanted[:, None] != wanted
    return {"commit": IP_COMMIT, "source_sha256": IP_HASH,
            "issue": "https://github.com/DunbrackLab/IPSAE/issues/28",
            "layout_sources": {
                "release":"https://pypi.org/project/boltz/2.2.1/",
                "wheel_sha256":"b8c62bbdede1922931d9203118f62c858f11aa699bf91fd4c05a5ed6a6d8b4fc",
                "expanded":"https://github.com/jwohlwend/boltz/blob/v2.2.1/src/boltz/data/tokenize/boltz.py#L135-L146",
                "expanded_sha256":"53c62f3952d95f8d523a258375b0d23431336f0c19db218207ef0c4381f68cd3",
                "compressed_polymer":"https://github.com/jwohlwend/boltz/blob/v2.2.1/src/boltz/data/tokenize/boltz2.py#L259-L345",
                "compressed_sha256":"e35aeb4b1c63df7abc402cf71ac3261447fd2374e557ab1aebd57ce4ff054422",
                "check":"Tokenization source files in wheel and public release tag have equal hashes. Modified polymer residues compress, nonpolymer atoms still expand."},
            "source": "ipsae.py:343-408,465-486,537-551",
            "fixture": "DunbrackLab/IPSAE Example, public AURKA/TPX2 AF3 model 0",
            "inputs": {p.name: digest(p) for p in (cif, data)},
            "scope": "Native AF3 and NPZ layout replays using the same AF3 PAE values. For each TPO keep only its CA token for compression. NPZ pLDDT from corresponding deposited atom. Mask control changes TPO label to THR for the parser only. No Boltz inference. ipTM summaries absent and unused for ipSAE.",
            "cutoffs_A": [10, 10], "expanded_token_count": len(tokens),
            "protein_residues": int(ca.sum()), "ligand_and_ion_tokens": int(ligand.sum()),
            "expanded_TPO_counts": dict(groups), "excess_mask_length": int(len(tokens)-collapsed.sum()),
            "first_misread_residue_1based": int(np.where(selected != correct)[0][0]+1),
            "wrong_residue_rows": int((selected != correct).sum()), "row_chain_mismatches": dict(swapped),
            "interchain_PAE_entries_changed": int(((picked_pae != expected) & across).sum()),
            "interchain_PAE_entries": int(across.sum()),
            "interchain_PAE_mean_absolute_delta_A": round(float(np.abs(picked_pae-expected)[across].mean()), 6),
            "score_delta_compressed_minus_aligned": {k: round(predicted[k]-reference[k], 6) for k in reference},
            "tests": tests}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["repos", "public", "scratch", "output"]:
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.scratch.mkdir(exist_ok=True, parents=True)
    results = {k: fn(a.repos/k, a.public, a.scratch)
               for k, fn in [("LigandMPNN", ligandmpnn), ("BindCraft", bindcraft), ("Protenix", protenix)]}
    results["ipSAE"] = ipsae(a.public, a.scratch)
    a.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
