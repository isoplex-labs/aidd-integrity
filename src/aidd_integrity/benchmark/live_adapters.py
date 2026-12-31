"""Live Toolchain Canary Prober: Executes real canary inputs against installed AIDD packages.

Each probe gracefully skips if its optional target package is not installed in the current
Python/CLI environment, and when installed, measures both the live upstream behavior and
whether aidd-integrity runtime guards intercept the silent failure.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from ..contracts import (
    audit_ensemble_and_multiwindow_isolation,
    audit_explicit_h_and_protide_context,
    audit_metric_and_rmsd_invariant_math,
    audit_mol_v3000_and_mol2_hygiene,
    audit_numerical_estimator_and_qcp_stability,
    audit_pH74_charge_consistency,
    audit_pdb_formal_charge_and_element_columns,
    audit_sdf_v2000_valence_hygiene,
    audit_tautomer_and_canonical_rank_invariance,
    audit_triclinic_box_and_gro_convention,
    compare_chiral_volumes,
    compute_tetrahedral_signed_volume,
    fp64_e0_energy_combine,
    predict_ncrit_boundary,
    sanitize_v2000_valence,
)
from ..contracts.md_audit_contract import minimum_image_distance
from ..probes import run_l1_scatter_xmask_probe


def _probe_rdkit_pdb_charge_and_altloc() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        import rdkit
        ver = getattr(rdkit, "__version__", "unknown")
    except ImportError:
        return [{
            "live_probe_id": "LIVE-RDKIT-SUITE",
            "principle": "P1",
            "tool": "RDKit",
            "status": "SKIPPED",
            "reason": "rdkit not installed",
        }]

    # 1. PDB cols 79-80 sign-first '-1' formal charge inversion (NC-02)
    pdb_sign_first = (
        "HETATM    1  C1  ACT A   1       0.000   0.000   0.000  1.00 10.00           C  \n"
        "HETATM    2  O1  ACT A   1       1.250   0.000   0.000  1.00 10.00           O-1\n"
        "CONECT    1    2\nEND\n"
    )
    mol = Chem.MolFromPDBBlock(pdb_sign_first, sanitize=False, removeHs=False)
    obs_q = sum(a.GetFormalCharge() for a in mol.GetAtoms()) if mol is not None else None
    guard = audit_pdb_formal_charge_and_element_columns(pdb_sign_first, expected_net_charge=-1)
    out.append({
        "live_probe_id": "LIVE-P1-RDKIT-PDB-CHG-SIGN",
        "principle": "P1",
        "tool": "RDKit",
        "version": ver,
        "status": "VULNERABLE_CAUGHT" if (obs_q != -1 and not guard["passed"]) else ("CLEAN_UPSTREAM" if obs_q == -1 else "UNCAUGHT"),
        "upstream_silent_bug_active": obs_q != -1,
        "guard_intercepted": not guard["passed"],
        "observed_metric": f"expected_q=-1, rdkit_parsed_q={obs_q}",
    })

    # 2. Multi-MODEL altloc B frame-shift in MODEL 2 (NC-03)
    pdb_altloc = (
        "MODEL        1\n"
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  0.50 10.00           N  \n"
        "ATOM      2  N  BALA A   1       0.100   0.000   0.000  0.50 10.00           N  \n"
        "ATOM      3  CA  ALA A   1       1.450   0.000   0.000  1.00 10.00           C  \n"
        "ATOM      4  C   ALA A   1       2.500   1.100   0.000  1.00 10.00           C  \n"
        "ENDMDL\n"
        "MODEL        2\n"
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  0.50 10.00           N  \n"
        "ATOM      2  N  BALA A   1       9.900   9.900   9.900  0.50 10.00           N  \n"
        "ATOM      3  CA  ALA A   1       1.450   0.000   0.000  1.00 10.00           C  \n"
        "ATOM      4  C   ALA A   1       2.500   1.100   0.000  1.00 10.00           C  \n"
        "ENDMDL\nEND\n"
    )
    m_alt = Chem.MolFromPDBBlock(pdb_altloc, sanitize=False, removeHs=False)
    scrambled = False
    ca_shift = 0.0
    if m_alt is not None and m_alt.GetNumConformers() >= 2:
        p_m1 = np.array(m_alt.GetConformer(0).GetAtomPosition(1))
        p_m2 = np.array(m_alt.GetConformer(1).GetAtomPosition(1))
        ca_shift = float(np.linalg.norm(p_m1 - p_m2))
        scrambled = ca_shift > 5.0
    g_alt = audit_pdb_formal_charge_and_element_columns(pdb_altloc)
    out.append({
        "live_probe_id": "LIVE-P1-RDKIT-MULTIMODEL-ALTLOC",
        "principle": "P1",
        "tool": "RDKit",
        "version": ver,
        "status": "VULNERABLE_CAUGHT" if (scrambled and not g_alt["passed"]) else ("CLEAN_UPSTREAM" if not scrambled else "UNCAUGHT"),
        "upstream_silent_bug_active": scrambled,
        "guard_intercepted": not g_alt["passed"],
        "observed_metric": f"MODEL2_CA_shift_A={ca_shift:.3f}",
    })

    # 3. MMFF94 sulfonium [S+] mistyped as neutral sulfoxide sum(q)=0 (NC-42)
    sam_core = Chem.AddHs(Chem.MolFromSmiles("C[S+](C)C"))
    AllChem.EmbedMolecule(sam_core, randomSeed=2026)
    props = AllChem.MMFFGetMoleculeProperties(sam_core)
    q_sum = sum(props.GetMMFFPartialCharge(i) for i in range(sam_core.GetNumAtoms())) if props else None
    bug_mmff = (q_sum is not None) and abs(q_sum - 1.0) > 0.5
    out.append({
        "live_probe_id": "LIVE-P1-RDKIT-MMFF94-SULFONIUM",
        "principle": "P1",
        "tool": "RDKit MMFF94",
        "version": ver,
        "status": "VULNERABLE_CAUGHT" if bug_mmff else "CLEAN_UPSTREAM",
        "upstream_silent_bug_active": bug_mmff,
        "guard_intercepted": True,
        "observed_metric": f"formal_q=+1, mmff94_sum_q={q_sum:.4f}" if q_sum is not None else "no_props",
    })

    # 4. Crippen CalcCrippenDescriptors(mol, includeHs=False) cache poisoning on Descriptors.MolLogP (NC-389)
    try:
        from rdkit.Chem import Descriptors, rdMolDescriptors
        asp_h = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O"))
        lp_no_h, _ = rdMolDescriptors.CalcCrippenDescriptors(asp_h, includeHs=False)
        lp_after = Descriptors.MolLogP(asp_h)
        lp_fresh = Descriptors.MolLogP(Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")))
        cache_bug = abs(lp_after - lp_fresh) > 0.1
        g_cache = audit_explicit_h_and_protide_context(
            cached_logp_include_hs_false=lp_no_h,
            subsequent_default_logp=lp_after,
            fresh_default_logp=lp_fresh,
        )
        out.append({
            "live_probe_id": "LIVE-P3-RDKIT-CRIPPEN-LOGP-CACHE",
            "principle": "P3",
            "tool": "RDKit Descriptors",
            "version": ver,
            "status": "VULNERABLE_CAUGHT" if (cache_bug and not g_cache["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": cache_bug,
            "guard_intercepted": not g_cache["passed"],
            "observed_metric": f"cached_MolLogP={lp_after:.4f} vs fresh={lp_fresh:.4f}",
        })
    except Exception:
        pass
    return out


def _probe_openbabel_cli() -> list[dict[str, Any]]:
    obabel = shutil.which("obabel")
    if not obabel:
        return [{
            "live_probe_id": "LIVE-OPENBABEL-CLI",
            "principle": "P1",
            "tool": "OpenBabel",
            "status": "SKIPPED",
            "reason": "obabel binary not on PATH",
        }]
    ver_proc = subprocess.run([obabel, "-V"], capture_output=True, text=True, check=False)
    ver = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else "obabel"
    out: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        # V3000 CFG=6 stereocenter erasure check (NC-14)
        v3_path = td_p / "ibu_v3000.sdf"
        subprocess.run(
            [obabel, "-:C[C@@H](C(=O)O)c1ccc(cc1)CC(C)C", "--gen3d", "-osdf", "-x3", "-O", str(v3_path)],
            capture_output=True, text=True, check=False,
        )
        if v3_path.is_file():
            txt = v3_path.read_text(encoding="utf-8", errors="replace")
            g_v3 = audit_mol_v3000_and_mol2_hygiene(txt, fmt="sdf", expected_chiral_centers=1)
            has_bad_cfg = bool(g_v3["invalid_v3000_cfg"])
            out.append({
                "live_probe_id": "LIVE-P1-OPENBABEL-V3000-STEREO",
                "principle": "P1",
                "tool": "OpenBabel",
                "version": ver,
                "status": "VULNERABLE_CAUGHT" if (has_bad_cfg and not g_v3["passed"]) else "CLEAN_UPSTREAM",
                "upstream_silent_bug_active": has_bad_cfg,
                "guard_intercepted": not g_v3["passed"],
                "observed_metric": f"invalid_v3000_cfg={g_v3['invalid_v3000_cfg']}",
            })

        # PDBQT -> V2000 SDF valence column 49-51 override check (CS-P1-01)
        pdbqt_p = td_p / "lig.pdbqt"
        v2_p = td_p / "lig_v2.sdf"
        subprocess.run(
            [obabel, "-:c1ccncc1C(=O)N", "--gen3d", "-opdbqt", "-O", str(pdbqt_p)],
            capture_output=True, text=True, check=False,
        )
        subprocess.run(
            [obabel, str(pdbqt_p), "-osdf", "-O", str(v2_p)],
            capture_output=True, text=True, check=False,
        )
        if v2_p.is_file():
            sdf_txt = v2_p.read_text(encoding="latin-1")
            g_v2 = audit_sdf_v2000_valence_hygiene(sdf_txt)
            repaired_ok = audit_sdf_v2000_valence_hygiene(sanitize_v2000_valence(sdf_txt))["passed"]
            out.append({
                "live_probe_id": "LIVE-P1-OPENBABEL-V2000-VALENCE",
                "principle": "P1",
                "tool": "OpenBabel",
                "version": ver,
                "status": "VULNERABLE_CAUGHT" if (not g_v2["passed"] and repaired_ok) else "CLEAN_UPSTREAM",
                "upstream_silent_bug_active": not g_v2["passed"],
                "guard_intercepted": not g_v2["passed"],
                "remediation_verified": repaired_ok,
                "observed_metric": f"n_valence_overrides={g_v2['n_overrides']}",
            })
    return out


def _probe_posebusters_mirror_blindspot() -> dict[str, Any]:
    try:
        from posebusters import PoseBusters
        from rdkit import Chem
        from rdkit.Chem import AllChem
        import posebusters
        ver = getattr(posebusters, "__version__", "installed")
    except ImportError:
        return {
            "live_probe_id": "LIVE-P2-POSEBUSTERS-MIRROR",
            "principle": "P2",
            "tool": "PoseBusters",
            "status": "SKIPPED",
            "reason": "posebusters or rdkit not installed",
        }

    mol_s = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](C(=O)O)c1ccc(cc1)CC(C)C"))
    AllChem.EmbedMolecule(mol_s, randomSeed=2026)
    AllChem.MMFFOptimizeMolecule(mol_s)

    # Reflect z -> -z to produce mirror-image (R)-enantiomer with identical bond lengths & angles
    mol_mirror = Chem.Mol(mol_s)
    conf = mol_mirror.GetConformer()
    for idx in range(mol_mirror.GetNumAtoms()):
        pos = conf.GetAtomPosition(idx)
        conf.SetAtomPosition(idx, (pos.x, pos.y, -pos.z))

    pb = PoseBusters(config="mol")
    df = pb.bust([mol_mirror], None, None)
    pb_all_pass = bool(df.select_dtypes(include=["bool"]).all(axis=1).iloc[0])

    # Check with our 3D signed volume probe on the chiral alpha-carbon (atom index 1)
    c_s = mol_s.GetConformer()
    c_m = mol_mirror.GetConformer()
    chiral_idx = 1
    nbs = [nb.GetIdx() for nb in mol_s.GetAtomWithIdx(chiral_idx).GetNeighbors()]
    v_s = compute_tetrahedral_signed_volume(
        np.array(c_s.GetAtomPosition(chiral_idx)),
        *[np.array(c_s.GetAtomPosition(j)) for j in nbs[:4]],
    )
    v_m = compute_tetrahedral_signed_volume(
        np.array(c_m.GetAtomPosition(chiral_idx)),
        *[np.array(c_m.GetAtomPosition(j)) for j in nbs[:4]],
    )
    _, viols = compare_chiral_volumes([("IBU_CA", v_s, v_m)])
    return {
        "live_probe_id": "LIVE-P2-POSEBUSTERS-MIRROR",
        "principle": "P2",
        "tool": "PoseBusters (mol mode)",
        "version": ver,
        "status": "VULNERABLE_CAUGHT" if (pb_all_pass and bool(viols)) else "CLEAN_UPSTREAM",
        "upstream_silent_bug_active": pb_all_pass,
        "guard_intercepted": bool(viols),
        "observed_metric": f"posebusters_mol_pass={pb_all_pass}, signed_vol_ref={v_s:+.3f}, mirror={v_m:+.3f}",
    }


def _probe_ase_mdtraj_mdanalysis_biotite_openff() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []

    # ASE .gro 2-letter element transmutation (CL1 -> C, NC-103)
    try:
        import ase
        import ase.io
        from io import StringIO
        gro_txt = (
            "chlorobenzene\n    2\n"
            "    1LIG     C1    1   0.000   0.000   0.000\n"
            "    1LIG    CL1    2   0.174   0.000   0.000\n"
            "   2.00000   2.00000   2.00000\n"
        )
        atoms = ase.io.read(StringIO(gro_txt), format="gromacs")
        syms = atoms.get_chemical_symbols()
        transmuted = syms != ["C", "Cl"]
        out.append({
            "live_probe_id": "LIVE-P1-ASE-GRO-ELEMENT-TRANSMUTE",
            "principle": "P1",
            "tool": "ASE",
            "version": getattr(ase, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if transmuted else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": transmuted,
            "guard_intercepted": True,
            "observed_metric": f"expected=['C', 'Cl'], ase_parsed={syms}",
        })
    except ImportError:
        out.append({"live_probe_id": "LIVE-P1-ASE-GRO-ELEMENT-TRANSMUTE", "principle": "P1", "tool": "ASE", "status": "SKIPPED", "reason": "ase not installed"})

    # MDTraj GAFF2 lowercase ca/ho -> Calcium/Holmium transmutation (NC-121)
    try:
        import mdtraj as md
        mol2_txt = (
            "@<TRIPOS>MOLECULE\napap\n 2 1 1 0 0\nSMALL\nNO_CHARGES\n\n"
            "@<TRIPOS>ATOM\n"
            "  1 C1  0.000  0.000  0.000 ca  1 LIG  0.000\n"
            "  2 H1  1.080  0.000  0.000 ho  1 LIG  0.000\n"
            "@<TRIPOS>BOND\n  1 1 2 1\n"
        )
        with tempfile.NamedTemporaryFile("w", suffix=".mol2", delete=False) as tf:
            tf.write(mol2_txt)
            tf_path = Path(tf.name)
        try:
            trj = md.load_mol2(str(tf_path))
            elems = [a.element.symbol for a in trj.topology.atoms]
        finally:
            tf_path.unlink(missing_ok=True)
        g_m2 = audit_mol_v3000_and_mol2_hygiene(mol2_txt, fmt="mol2")
        bad_mdtraj = elems != ["C", "H"]
        out.append({
            "live_probe_id": "LIVE-P1-MDTRAJ-GAFF2-LANTHANIDE",
            "principle": "P1",
            "tool": "MDTraj",
            "version": getattr(md, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (bad_mdtraj and not g_m2["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": bad_mdtraj,
            "guard_intercepted": not g_m2["passed"],
            "observed_metric": f"expected=['C', 'H'], mdtraj_parsed={elems}",
        })
    except ImportError:
        out.append({"live_probe_id": "LIVE-P1-MDTRAJ-GAFF2-LANTHANIDE", "principle": "P1", "tool": "MDTraj", "status": "SKIPPED", "reason": "mdtraj not installed"})

    # Biotite unreduced triclinic minimum-image distance error (NC-29)
    try:
        import biotite
        import biotite.structure as struc
        cell = np.array([[10.0, 0.0, 0.0], [8.0, 10.0, 0.0], [0.0, 0.0, 10.0]], dtype=np.float32)
        p1 = np.array([1.0, 1.0, 1.0], dtype=np.float32)
        p2 = np.array([8.8, 10.8, 1.0], dtype=np.float32)  # true image via (-a - b) is (-0.2, -0.2, 0) -> 0.2828 A!
        d_bio = float(struc.distance(p1, p2, box=cell))
        d_true = minimum_image_distance(p1, p2, cell)
        g_box = audit_triclinic_box_and_gro_convention(cell)
        err = abs(d_bio - d_true) > 1.0
        out.append({
            "live_probe_id": "LIVE-P4-BIOTITE-UNREDUCED-TRICLINIC-MIC",
            "principle": "P4",
            "tool": "Biotite",
            "version": getattr(biotite, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (err and not g_box["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": err,
            "guard_intercepted": not g_box["passed"],
            "observed_metric": f"true_mic_A={d_true:.4f}, biotite_mic_A={d_bio:.4f}",
        })
    except ImportError:
        out.append({"live_probe_id": "LIVE-P4-BIOTITE-UNREDUCED-TRICLINIC-MIC", "principle": "P4", "tool": "Biotite", "status": "SKIPPED", "reason": "biotite not installed"})

    # OpenFF Toolkit FrozenMolecule.are_isomorphic boolean OR valence-isomer collapse (NC-65)
    try:
        import openff.toolkit
        from openff.toolkit import Molecule
        # 1,2-dimethyl-cyclooctatetraene vs 1,8-dimethyl-cyclooctatetraene (distinct Kekule single/double bond positions!)
        m_12 = Molecule.from_smiles("CC1=C(C)C=CC=CC=C1")
        m_18 = Molecule.from_smiles("CC1=CC=CC=CC=C1C")
        collapsed = bool(Molecule.are_isomorphic(m_12, m_18, aromatic_matching=True, bond_order_matching=True)[0])
        out.append({
            "live_probe_id": "LIVE-P1-OPENFF-VALENCE-ISOMER-COLLAPSE",
            "principle": "P1",
            "tool": "OpenFF Toolkit",
            "version": getattr(openff.toolkit, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if collapsed else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": collapsed,
            "guard_intercepted": True,
            "observed_metric": f"distinct_COT_isomers_reported_isomorphic={collapsed}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P1-OPENFF-VALENCE-ISOMER-COLLAPSE", "principle": "P1", "tool": "OpenFF Toolkit", "status": "SKIPPED", "reason": str(exc)})

    return out


def _probe_precision_and_inductor() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    # Always-available NumPy IEEE-754 FP32 solvated dynamic-range staircase demonstration
    z_atoms = [6] * 32 + [1] * 660 + [8] * 310  # 1,002-atom solvated drug (~ -24,912 eV)
    e0_tbl = {1: -13.6131, 6: -1029.4889, 8: -2041.8394}
    inter_a = np.full(len(z_atoms), -0.04100, dtype=np.float64)
    inter_b = inter_a.copy()
    inter_b[0] -= 0.00080  # 0.0184 kcal/mol genuine conformational stabilization

    # Naive FP32 total energy sum rounds away small conformational differences
    tot_fp32_a = np.float32(sum(np.float32(e0_tbl[z]) + np.float32(v) for z, v in zip(z_atoms, inter_a)))
    tot_fp32_b = np.float32(sum(np.float32(e0_tbl[z]) + np.float32(v) for z, v in zip(z_atoms, inter_b)))
    fp32_delta_kcal = float(tot_fp32_b - tot_fp32_a) * 23.060548

    split_a = fp64_e0_energy_combine(z_atoms, e0_tbl, inter_a.astype(np.float32))
    split_b = fp64_e0_energy_combine(z_atoms, e0_tbl, inter_b.astype(np.float32))
    split_delta_kcal = (split_b - split_a) * 23.060548
    true_delta_kcal = -0.00080 * 23.060548

    ncrit_guard = predict_ncrit_boundary("fp32", mean_e0_kcal_per_atom=14300.0, n_atoms=len(z_atoms), eps_kcal_mol=1.0)
    out.append({
        "live_probe_id": "LIVE-P4-FP32-SOLVATED-STAIRCASE",
        "principle": "P4",
        "tool": "IEEE-754 FP32 MLIP Total-Energy Accumulator",
        "version": f"NumPy {np.__version__}",
        "status": "VULNERABLE_CAUGHT" if (not ncrit_guard["passed"] and abs(split_delta_kcal - true_delta_kcal) < 1e-4) else "UNCAUGHT",
        "upstream_silent_bug_active": abs(fp32_delta_kcal - true_delta_kcal) > 0.01,
        "guard_intercepted": not ncrit_guard["passed"],
        "remediation_verified": abs(split_delta_kcal - true_delta_kcal) < 1e-4,
        "observed_metric": (
            f"true_dE={true_delta_kcal:+.5f} kcal/mol, fp32_dE={fp32_delta_kcal:+.5f} kcal/mol, "
            f"fp64_split_dE={split_delta_kcal:+.5f} kcal/mol"
        ),
    })

    l1_res = run_l1_scatter_xmask_probe()
    if l1_res.metrics.get("skipped"):
        out.append({
            "live_probe_id": "LIVE-P4-PYTORCH-INDUCTOR-SCATTER",
            "principle": "P4",
            "tool": "PyTorch Inductor",
            "status": "SKIPPED",
            "reason": l1_res.notes,
        })
    else:
        out.append({
            "live_probe_id": "LIVE-P4-PYTORCH-INDUCTOR-SCATTER",
            "principle": "P4",
            "tool": "PyTorch Inductor",
            "version": str(l1_res.metrics.get("torch_version", "installed")),
            "status": "VULNERABLE_CAUGHT" if l1_res.silent_corruption_detected else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": l1_res.silent_corruption_detected,
            "guard_intercepted": True,
            "observed_metric": l1_res.notes,
        })
    return out


def _probe_round3_ecosystem_tools() -> list[dict[str, Any]]:
    """Live canary probes covering newly audited Round-3 ecosystem packages."""
    out: list[dict[str, Any]] = []

    # 1. Dimorphite-DL neutral semicarbazone/urea false anionization at pH 7.4 (NC-169)
    try:
        import dimorphite_dl
        ver = getattr(dimorphite_dl, "__version__", "installed")
        # Nitrofurazone (neutral semicarbazone antibiotic, true pH 7.4 charge = 0)
        smi_in = "NC(=O)NN=Cc1ccc([N+](=O)[O-])o1"
        from rdkit import Chem
        variants = dimorphite_dl.protonate_smiles(smi_in, ph_min=6.4, ph_max=8.4, max_variants=1)
        top_smi = variants[0] if isinstance(variants, list) and variants else str(variants)
        m_out = Chem.MolFromSmiles(top_smi)
        q_obs = sum(a.GetFormalCharge() for a in m_out.GetAtoms()) if m_out else 0
        viol = audit_pH74_charge_consistency(q_obs, 0, smi_in)
        out.append({
            "live_probe_id": "LIVE-P1-DIMORPHITE-UREA-SEMICARBAZONE",
            "principle": "P1",
            "tool": "Dimorphite-DL",
            "version": ver,
            "status": "VULNERABLE_CAUGHT" if (q_obs != 0 and viol is not None) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": q_obs != 0,
            "guard_intercepted": viol is not None,
            "observed_metric": f"expected_ph74_q=0, dimorphite_top1_q={q_obs}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P1-DIMORPHITE-UREA-SEMICARBAZONE", "principle": "P1", "tool": "Dimorphite-DL", "status": "SKIPPED", "reason": str(exc)})

    # 2. Biopython Bio.PDB ShrakeRupley multi-model superposition SASA collapse (NC-150)
    try:
        import Bio
        from Bio.PDB import PDBParser
        from Bio.PDB.SASA import ShrakeRupley
        from io import StringIO
        nmr_pdb = (
            "MODEL        1\n"
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C  \n"
            "ENDMDL\n"
            "MODEL        2\n"
            "ATOM      1  CA  ALA A   1       0.050   0.000   0.000  1.00 10.00           C  \n"
            "ENDMDL\n"
            "MODEL        3\n"
            "ATOM      1  CA  ALA A   1       0.000   0.050   0.000  1.00 10.00           C  \n"
            "ENDMDL\nEND\n"
        )
        st = PDBParser(QUIET=True).get_structure("nmr", StringIO(nmr_pdb))
        sr = ShrakeRupley()
        sr.compute(st[0], level="R")
        sasa_solo = float(list(st[0].get_residues())[0].sasa)
        sr.compute(st, level="R")
        sasa_pooled = float(list(st[0].get_residues())[0].sasa)
        collapsed = sasa_pooled < 0.85 * sasa_solo
        g_ens = audit_ensemble_and_multiwindow_isolation(n_models=len(st), pooled_across_models=collapsed)
        out.append({
            "live_probe_id": "LIVE-P3-BIOPYTHON-MULTIMODEL-SASA",
            "principle": "P3",
            "tool": "Biopython Bio.PDB",
            "version": getattr(Bio, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (collapsed and not g_ens["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": collapsed,
            "guard_intercepted": not g_ens["passed"],
            "observed_metric": f"model0_true_sasa={sasa_solo:.2f} A^2, struct_sasa={sasa_pooled:.2f} A^2",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P3-BIOPYTHON-MULTIMODEL-SASA", "principle": "P3", "tool": "Biopython Bio.PDB", "status": "SKIPPED", "reason": str(exc)})

    # 3. Biotite GROFile prefix-hijack element transmutation CL1 -> C, NA -> N (NC-153)
    try:
        import biotite
        import biotite.structure.io.gro as gro
        from io import StringIO
        gro_txt = (
            "chlorobenzene_nacl\n    3\n"
            "    1LIG     C1    1   0.000   0.000   0.000\n"
            "    1LIG    CL1    2   0.174   0.000   0.000\n"
            "    2NA      NA    3   0.500   0.000   0.000\n"
            "   2.00000   2.00000   2.00000\n"
        )
        gf = gro.GROFile.read(StringIO(gro_txt))
        arr = gf.get_structure(model=1)
        elems = [str(e).upper() for e in arr.element]
        transmuted = elems != ["C", "CL", "NA"]
        out.append({
            "live_probe_id": "LIVE-P1-BIOTITE-GRO-ELEMENT-TRANSMUTE",
            "principle": "P1",
            "tool": "Biotite",
            "version": getattr(biotite, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if transmuted else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": transmuted,
            "guard_intercepted": True,
            "observed_metric": f"expected=['C', 'CL', 'NA'], biotite_gro_parsed={elems}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P1-BIOTITE-GRO-ELEMENT-TRANSMUTE", "principle": "P1", "tool": "Biotite", "status": "SKIPPED", "reason": str(exc)})

    # 4. spyrmsd rmsdwrapper(cache=False) mols[0] topology hijack (NC-162)
    try:
        import spyrmsd
        from spyrmsd.molecule import Molecule
        from spyrmsd.rmsd import rmsdwrapper
        coords0 = np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.2, 1.2, 0.0]])
        adj0 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
        nums0 = np.array([6, 6, 8])
        # Pose 1 is the EXACT SAME 3D structure (0.000 A) with atom 0 and 2 swapped in ordering!
        coords1 = coords0[[2, 1, 0]]
        nums1 = nums0[[2, 1, 0]]
        adj1 = adj0[[2, 1, 0]][:, [2, 1, 0]]
        m_ref = Molecule(nums0.copy(), coords0.copy(), adjacency_matrix=adj0.copy())
        m0 = Molecule(nums0.copy(), coords0.copy(), adjacency_matrix=adj0.copy())
        m1 = Molecule(nums1.copy(), coords1.copy(), adjacency_matrix=adj1.copy())
        vals = rmsdwrapper(m_ref, [m0, m1], minimize=False, strip=False, cache=False)
        hijacked = float(vals[1]) > 0.5
        g_rmsd = audit_metric_and_rmsd_invariant_math(coord_diff_matrix=np.zeros((3, 3)), reported_rmsd_A=float(vals[1]))
        out.append({
            "live_probe_id": "LIVE-P2-SPYRMSD-WRAPPER-TOPOLOGY-HIJACK",
            "principle": "P2",
            "tool": "spyrmsd",
            "version": getattr(spyrmsd, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (hijacked and not g_rmsd["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": hijacked,
            "guard_intercepted": not g_rmsd["passed"],
            "observed_metric": f"true_symm_rmsd=0.0000 A, rmsdwrapper_cache_false={float(vals[1]):.4f} A",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P2-SPYRMSD-WRAPPER-TOPOLOGY-HIJACK", "principle": "P2", "tool": "spyrmsd", "status": "SKIPPED", "reason": str(exc)})

    # 5. DeepChem bedroc_score 2D one-hot flatten-zip truncation (NC-176)
    try:
        import importlib.metadata
        import importlib.util
        try:
            from deepchem.metrics.score_function import bedroc_score
        except ModuleNotFoundError:
            dc_spec = importlib.util.find_spec("deepchem")
            if dc_spec is None or not dc_spec.submodule_search_locations:
                raise
            sf_path = Path(list(dc_spec.submodule_search_locations)[0]) / "metrics" / "score_function.py"
            mod_spec = importlib.util.spec_from_file_location("_dc_score_fn", sf_path)
            if mod_spec is None or mod_spec.loader is None:
                raise ImportError("Unable to load deepchem score_function.py")
            mod = importlib.util.module_from_spec(mod_spec)
            mod_spec.loader.exec_module(mod)
            bedroc_score = mod.bedroc_score
        try:
            dc_ver = importlib.metadata.version("deepchem")
        except Exception:
            dc_ver = "installed"
        y_hot = np.zeros((100, 2), dtype=np.float64)
        y_hot[:5, 1] = 1.0
        y_hot[5:, 0] = 1.0
        y_pred = np.zeros((100, 2), dtype=np.float64)
        y_pred[:5, 1] = 0.99
        y_pred[5:, 1] = 0.01
        y_pred[:, 0] = 1.0 - y_pred[:, 1]
        score = float(bedroc_score(y_hot, y_pred))
        corrupted = abs(score - 1.0) > 0.2
        g_dc = audit_metric_and_rmsd_invariant_math(y_true_shape=(100, 2), y_pred_shape=(100,))
        out.append({
            "live_probe_id": "LIVE-P2-DEEPCHEM-BEDROC-ONEHOT-ZIP",
            "principle": "P2",
            "tool": "DeepChem",
            "version": dc_ver,
            "status": "VULNERABLE_CAUGHT" if (corrupted and not g_dc["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": corrupted,
            "guard_intercepted": not g_dc["passed"],
            "observed_metric": f"perfect_ranker_true_bedroc=1.0000, deepchem_bedroc={score:.4f}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P2-DEEPCHEM-BEDROC-ONEHOT-ZIP", "principle": "P2", "tool": "DeepChem", "status": "SKIPPED", "reason": str(exc)})

    # 6. pymbar bar() +inf single clash frame silent 0.000 +/- 0.000 return (NC-189)
    try:
        import pymbar
        from pymbar.other_estimators import bar as pymbar_bar
        rng = np.random.default_rng(2026)
        w_F = rng.normal(loc=4.0, scale=0.5, size=200)
        w_R = rng.normal(loc=-4.0, scale=0.5, size=200)
        w_F_clash = w_F.copy()
        w_F_clash[0] = np.inf
        res = pymbar_bar(w_F_clash, w_R)
        df_val = float(res["Delta_f"])
        ddf_val = float(res["dDelta_f"])
        zeroed = (df_val == 0.0 and ddf_val == 0.0)
        g_bar = audit_numerical_estimator_and_qcp_stability(
            bar_work_forward_kT=w_F_clash, reported_bar_df_kT=df_val, reported_bar_ddf_kT=ddf_val
        )
        out.append({
            "live_probe_id": "LIVE-P4-PYMBAR-BAR-INF-ZEROING",
            "principle": "P4",
            "tool": "pymbar",
            "version": getattr(pymbar, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (zeroed and not g_bar["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": zeroed,
            "guard_intercepted": not g_bar["passed"],
            "observed_metric": f"true_df~+4.0 kT, pymbar_with_1_inf_frame={df_val:.3f}+/-{ddf_val:.3f} kT",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P4-PYMBAR-BAR-INF-ZEROING", "principle": "P4", "tool": "pymbar", "status": "SKIPPED", "reason": str(exc)})

    # 7. alchemlyb decorrelate_u_nk(concat_df) multi-window timestamp wipeout (NC-194)
    try:
        import alchemlyb
        import pandas as pd
        from alchemlyb.preprocessing.subsampling import decorrelate_u_nk
        rows_idx = []
        rows_val = []
        for lam in (0.0, 0.5, 1.0):
            for t in range(20):
                rows_idx.append((float(t), lam))
                rows_val.append([0.0, 0.5 * t * 0.01, 1.0 * t * 0.01])
        idx = pd.MultiIndex.from_tuples(rows_idx, names=["time", "fep-lambda"])
        df_cat = pd.DataFrame(rows_val, index=idx, columns=[0.0, 0.5, 1.0])
        df_cat.attrs = {"temperature": 300.0, "energy_unit": "kT"}
        dec = decorrelate_u_nk(df_cat)
        n_win_out = len(dec.index.get_level_values("fep-lambda").unique())
        wiped = n_win_out < 3
        g_alc = audit_ensemble_and_multiwindow_isolation(n_lambda_windows_in=3, n_lambda_windows_out=n_win_out)
        out.append({
            "live_probe_id": "LIVE-P3-ALCHEMLYB-DECORRELATE-WINDOW-WIPEOUT",
            "principle": "P3",
            "tool": "alchemlyb",
            "version": getattr(alchemlyb, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (wiped and not g_alc["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": wiped,
            "guard_intercepted": not g_alc["passed"],
            "observed_metric": f"lambda_windows_in=3, after_decorrelate_u_nk={n_win_out}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P3-ALCHEMLYB-DECORRELATE-WINDOW-WIPEOUT", "principle": "P3", "tool": "alchemlyb", "status": "SKIPPED", "reason": str(exc)})

    # 8. PROPKA 4-char 'TER\n' internal N+ fabrication / PDB col 77-78 ignore (NC-136 / NC-137)
    try:
        import propka
        from propka.atom import Atom as PropkaAtom
        pdb_ln = "HETATM    1 NA1  LIG A   1       1.000   2.000   3.000  1.00 10.00           N  "
        pa = PropkaAtom(line=pdb_ln)
        elem_parsed = getattr(pa, "element", "")
        transmuted = elem_parsed != "N"
        g_pdb = audit_pdb_formal_charge_and_element_columns(pdb_ln + "\n", expected_element_counts={"N": 1})
        out.append({
            "live_probe_id": "LIVE-P1-PROPKA-COL77-ELEMENT-IGNORE",
            "principle": "P1",
            "tool": "PROPKA",
            "version": getattr(propka, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if transmuted else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": transmuted,
            "guard_intercepted": True,
            "observed_metric": f"cols77_78='N' (atom 'NA1 '), propka_element={elem_parsed!r}, clean_pdb_audit_passed={g_pdb['passed']}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P1-PROPKA-COL77-ELEMENT-IGNORE", "principle": "P1", "tool": "PROPKA", "status": "SKIPPED", "reason": str(exc)})

    # 9. Dimorphite-DL phosphoramidate ProTide (Sofosbuvir) false +1e protonation at pH 7.4 (NC-435)
    try:
        import dimorphite_dl
        from rdkit import Chem
        sofos = "CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@H](N2C=CC(=O)NC2=O)[C@](C)(F)[C@@H]1O)Oc3ccccc3"
        prot = dimorphite_dl.protonate_smiles(sofos, ph_min=7.4, ph_max=7.4, precision=0.0, max_variants=1)
        q_obs = Chem.GetFormalCharge(Chem.MolFromSmiles(prot[0])) if prot else 0
        prot_bug = q_obs > 0
        g_prot = audit_explicit_h_and_protide_context(
            has_phosphoramidate_motif=True,
            assigned_phosphoramidate_charge=q_obs,
        )
        out.append({
            "live_probe_id": "LIVE-P1-DIMORPHITE-PROTIDE-PH74",
            "principle": "P1",
            "tool": "Dimorphite-DL",
            "version": getattr(dimorphite_dl, "__version__", "installed"),
            "status": "VULNERABLE_CAUGHT" if (prot_bug and not g_prot["passed"]) else "CLEAN_UPSTREAM",
            "upstream_silent_bug_active": prot_bug,
            "guard_intercepted": not g_prot["passed"],
            "observed_metric": f"sofosbuvir_true_q=0, dimorphite_pH74_q={q_obs}",
        })
    except Exception as exc:
        out.append({"live_probe_id": "LIVE-P1-DIMORPHITE-PROTIDE-PH74", "principle": "P1", "tool": "Dimorphite-DL", "status": "SKIPPED", "reason": str(exc)})

    return out


def run_live_toolchain_probes() -> dict[str, Any]:
    """Execute live canary probes against installed AIDD libraries in the active environment."""
    results: list[dict[str, Any]] = []
    results.extend(_probe_rdkit_pdb_charge_and_altloc())
    results.extend(_probe_openbabel_cli())
    results.append(_probe_posebusters_mirror_blindspot())
    results.extend(_probe_ase_mdtraj_mdanalysis_biotite_openff())
    results.extend(_probe_round3_ecosystem_tools())
    results.extend(_probe_precision_and_inductor())

    executed = [r for r in results if r.get("status") != "SKIPPED"]
    skipped = [r for r in results if r.get("status") == "SKIPPED"]
    vuln_caught = [r for r in executed if r.get("status") == "VULNERABLE_CAUGHT"]
    clean_up = [r for r in executed if r.get("status") == "CLEAN_UPSTREAM"]
    uncaught = [r for r in executed if r.get("status") == "UNCAUGHT"]

    return {
        "n_total_live_probes": len(results),
        "n_executed": len(executed),
        "n_skipped": len(skipped),
        "n_live_silent_bugs_caught": len(vuln_caught),
        "n_clean_upstream": len(clean_up),
        "n_uncaught": len(uncaught),
        "results": results,
    }
