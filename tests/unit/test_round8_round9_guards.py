"""Unit tests for Round-8 and Round-9 supply-chain pre-flight guards and CLI subcommands."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from aidd_integrity import (
    audit_fep_benchmark_replicates_and_ties,
    audit_graph_chiral_parity_permutation,
    audit_lammps_softcore_deck,
    audit_metal_oxidation_and_cif_charges,
    audit_psi4_derivative_and_extern_deck,
    audit_retrosynthesis_stereo_and_weights,
    audit_rigid_transform_and_dihedral_singularity,
    audit_scaffold_split_and_cv_polarity,
)
from aidd_integrity.cli import main as cli_main


def test_graph_chiral_parity_and_ez_guard():
    # Odd permutation without CW->CCW flip (PyG NC-490 / REINVENT4 NC-502) + degenerate E/Z (NC-491)
    bad = audit_graph_chiral_parity_permutation(
        chiral_centers=[
            {
                "atom_idx": 1,
                "source_neighbors": [0, 2, 3, 4],
                "target_neighbors": [0, 3, 2, 4],  # 1 swap -> odd
                "source_tag": "CW",
                "target_tag": "CW",
            }
        ],
        double_bonds=[
            {
                "bond_atoms": (2, 3),
                "stereo_atoms": (3, 2),
                "source_stereo": "E",
                "target_stereo": "E",
            }
        ],
    )
    assert not bad["passed"]
    assert bad["inverted_centers"] == [1]
    assert bad["degenerate_double_bonds"] == [(2, 3)]

    good = audit_graph_chiral_parity_permutation(
        chiral_centers=[
            {
                "atom_idx": 1,
                "source_neighbors": [0, 2, 3, 4],
                "target_neighbors": [0, 3, 2, 4],
                "source_tag": "CW",
                "target_tag": "CCW",
            }
        ],
        double_bonds=[
            {
                "bond_atoms": (2, 3),
                "stereo_atoms": (1, 4),
                "source_stereo": "E",
                "target_stereo": "E",
            }
        ],
    )
    assert good["passed"]


def test_scaffold_split_cv_polarity_and_budget_guard():
    bad = audit_scaffold_split_and_cv_polarity(
        train_scaffolds=["c1ccccc1", "c1ccncc1"],
        val_scaffolds=["c1ccccc1", "c1ccc2ccccc2c1"],
        test_scaffolds=["C1CCCCC1"],
        cv_metrics={"RAE": -0.9935},
        requested_test_size=4,
        actual_test_size=8,
    )
    assert not bad["passed"]
    assert bad["train_val_shared_scaffolds"] == 1
    assert bad["val_leaked_pct"] == 50.0
    assert "RAE" in bad["negated_metrics"]

    good = audit_scaffold_split_and_cv_polarity(
        train_scaffolds=["c1ccccc1", "c1ccncc1"],
        val_scaffolds=["c1ccc2ccccc2c1"],
        test_scaffolds=["C1CCCCC1"],
        cv_metrics={"RAE": 0.42},
        requested_test_size=4,
        actual_test_size=4,
    )
    assert good["passed"]


def test_lammps_softcore_deck_guard_and_cli(tmp_path: Path, capsys):
    bad_deck = """
    pair_style lj/cut/coul/long/soft 2 0.5 10.0 12.0
    kspace_style pppm 1.0e-4
    special_bonds amber
    run_style respa 2 2
    """
    res = audit_lammps_softcore_deck(bad_deck)
    assert not res["passed"]
    assert any("NC-461" in v for v in res["violations"])
    assert any("NC-462" in v for v in res["violations"])

    deck_file = tmp_path / "in.lmp"
    deck_file.write_text(bad_deck, encoding="utf-8")
    rc = cli_main(["audit-lammps", str(deck_file), "--json"])
    assert rc == 1
    payload = json.loads(capsys.readouterr().out)
    assert payload["status"] == "BREACH"

    clean_deck = "pair_style lj/cut/coul/cut 10.0\nrun_style verlet\n"
    assert audit_lammps_softcore_deck(clean_deck)["passed"]


def test_metal_oxidation_and_cif_charges_guard():
    bad = audit_metal_oxidation_and_cif_charges(
        expected_metals={"A:FE1": 2, "B:MG1": 2},
        observed_metals={"A:FE1": 3, "B:MG1": 0},
        observed_smiles=["[MgH2]"],
        cif_has_formal_charge_col=False,
        expected_metalc_links=4,
        observed_metalc_links=0,
    )
    assert not bad["passed"]
    assert bad["charge_shifts"]["A:FE1"] == (2, 3)
    assert bad["hydride_artifacts"] == ["[MgH2]"]

    good = audit_metal_oxidation_and_cif_charges(
        expected_metals={"A:FE1": 2, "B:MG1": 2},
        observed_metals={"A:FE1": 2, "B:MG1": 2},
        observed_smiles=["[Mg+2]"],
        cif_has_formal_charge_col=True,
        expected_metalc_links=4,
        observed_metalc_links=4,
    )
    assert good["passed"]


def test_fep_replicates_and_ties_guard():
    bad = audit_fep_benchmark_replicates_and_ties(
        edge_pairs=[("L1", "L2"), ("L2", "L1"), ("L2", "L3")],
        paired_deltas=[0.0, 0.0, 0.0],
        reported_p_value=0.0,
    )
    assert not bad["passed"]
    assert "L1--L2" in bad["duplicate_edges"]

    good = audit_fep_benchmark_replicates_and_ties(
        edge_pairs=[("L1", "L2"), ("L2", "L3"), ("L3", "L1")],
        paired_deltas=[0.0, 0.0, 0.0],
        reported_p_value=1.0,
    )
    assert good["passed"]


def test_psi4_derivative_and_extern_guard_and_cli(tmp_path: Path, capsys):
    bad_py = "psi4.set_options({'ddx': True, 'perturb_h': True})\npsi4.gradient('hf/sto-3g')\npsi4.hessian('hf/sto-3g')\n"
    res = audit_psi4_derivative_and_extern_deck(bad_py)
    assert not res["passed"]
    assert any("NC-516" in v for v in res["violations"])
    assert any("NC-517" in v for v in res["violations"])

    f = tmp_path / "run_psi4.py"
    f.write_text(bad_py, encoding="utf-8")
    rc = cli_main(["audit-psi4", str(f), "--json"])
    assert rc == 1
    assert json.loads(capsys.readouterr().out)["status"] == "BREACH"

    clean_py = "psi4.energy('hf/sto-3g', external_potentials=charges)\npsi4.gradient('hf/sto-3g', external_potentials=charges)\n"
    assert audit_psi4_derivative_and_extern_deck(clean_py)["passed"]


def test_retrosynthesis_stereo_and_weights_guard():
    bad = audit_retrosynthesis_stereo_and_weights(
        input_inchikeys=["WBYWAXJHAXSJNI-VOTSOKGWSA-N"],
        parsed_inchikeys=["WBYWAXJHAXSJNI-UHFFFAOYSA-N"],
        weights=[1.0, 3.0],
        endpoint_scores=[1.0, 0.5],
        reported_geometric_mean=0.707107,
    )
    assert not bad["passed"]

    good = audit_retrosynthesis_stereo_and_weights(
        input_inchikeys=["WBYWAXJHAXSJNI-VOTSOKGWSA-N"],
        parsed_inchikeys=["WBYWAXJHAXSJNI-VOTSOKGWSA-N"],
        weights=[1.0, 3.0],
        endpoint_scores=[1.0, 0.5],
        reported_geometric_mean=0.594604,
    )
    assert good["passed"]


def test_rigid_transform_and_dihedral_singularity_guard():
    X = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0]])
    R = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    t_true = np.array([7.0, -3.0, 2.0])
    Y = X @ R.T + t_true
    t_wrong = Y.mean(0) - X.mean(0)

    bad = audit_rigid_transform_and_dihedral_singularity(
        X, Y, R, t_wrong, planar_trans_reported_rad=0.0
    )
    assert not bad["passed"]
    assert bad["max_reconstruction_error_A"] > 1.0

    good = audit_rigid_transform_and_dihedral_singularity(
        X, Y, R, t_true, planar_trans_reported_rad=math.pi
    )
    assert good["passed"]
