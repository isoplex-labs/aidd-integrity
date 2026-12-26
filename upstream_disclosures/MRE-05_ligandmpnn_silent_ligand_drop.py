#!/usr/bin/env python3
"""EMBARGOED MRE-05 (DO NOT SUBMIT UPSTREAM BEFORE PREPRINT):
LigandMPNN Silent Ligand Erasure in data_utils.py:781-851
=========================================================
Demonstrates two silent failure paths in LigandMPNN (commit 26ec57a)
data_utils.py:parse_PDB():
  1) Docking-style PDBs omitting columns 77-78 (element symbol) produce
     empty strings in other_atoms.getElements(), causing every ligand atom
     to map to Y_t=0 and Y_m=False (0 ligand atoms retained, zero warning).
  2) Passing chains=["A"] filters atoms BEFORE other_atoms is extracted,
     silently discarding ligands on chain B/L and catching the ensuing
     AttributeError in a bare `except:` block (lines 848-851).

Suggested fix:
  - Extract `other_atoms` before protein chain filtering (or filter ligand chains explicitly).
  - Infer missing PDB element columns with explicit warning, and raise ValueError
    when ligand-conditioned inference receives 0 valid ligand atoms instead of
    silently masking via bare `except:`.
"""
import numpy as np


def simulate_ligandmpnn_lines_833_851(elements_from_prody):
    element_list = [e.upper() for e in ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "Zn"]]
    element_dict = dict(zip(element_list, range(1, len(element_list) + 1)))
    try:
        if elements_from_prody is None:
            raise AttributeError("'NoneType' object has no attribute 'getCoords'")
        Y_t = np.array([element_dict[y.upper()] if y.upper() in element_list else 0 for y in elements_from_prody], dtype=np.int32)
        Y_m = (Y_t != 1) * (Y_t != 0)
        return int(Y_m.sum()), False
    except Exception:
        return 0, True


if __name__ == "__main__":
    n_good, exc_good = simulate_ligandmpnn_lines_833_851(["C", "N", "O", "P", "Cl", "Br", "Zn", "F"])
    n_noelem, exc_noelem = simulate_ligandmpnn_lines_833_851(["", "", "", "", "", "", "", ""])
    n_chainA, exc_chainA = simulate_ligandmpnn_lines_833_851(None)
    print(f"Case A (valid cols 77-78)         : parsed={n_good}/8, swallowed_except={exc_good}")
    print(f"Case B (missing PDB cols 77-78)   : parsed={n_noelem}/8, swallowed_except={exc_noelem}  <-- SILENT ERASURE")
    print(f"Case C (chains=['A'], lig on 'B') : parsed={n_chainA}/8, swallowed_except={exc_chainA}  <-- SILENT ERASURE")
    assert n_good == 8 and n_noelem == 0 and n_chainA == 0
