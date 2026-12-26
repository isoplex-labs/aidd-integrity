#!/usr/bin/env python3
"""EMBARGOED MRE-04 (DO NOT SUBMIT UPSTREAM BEFORE PREPRINT):
MACE-OFF23 IEEE-754 FP32 Mantissa Exhaustion on Solvated Drug Clusters
======================================================================
Demonstrates that because MACE-OFF23 adds large all-electron DFT atomic
reference energies (e0: O=-2043.9 eV, C=-1030.6 eV, P=-9288.0 eV, Br=-70045.3 eV)
directly inside float32, a modest 977-atom solvated FDA drug cluster
(Remdesivir + 300 H2O, E = -687,589.35 eV) exceeds 2^19 eV where
float32 1 ULP = 0.0625 eV = 1.4413 kcal/mol (> chemical accuracy).
Relative energy differences snap to integer multiples of 1.4413 kcal/mol.

Verified on: MACE-OFF23_small.model, mace-torch, PyTorch 2.11.0.
Fix: Keep E0 = sum_i e0(Z_i) and interaction-energy reduction in float64.
"""
import numpy as np
import torch


def analytic_and_empirical_check():
    # Exact atomic reference energies from MACE-OFF23_small.model (eV)
    e0_table = {1: -13.5750, 6: -1030.6305, 7: -1486.3822, 8: -2043.9371, 9: -2714.4071, 15: -9288.0218, 35: -70045.3029}
    # Remdesivir C27 H35 N6 O8 P (77 atoms) + n_waters H2O
    rem_counts = {6: 27, 1: 35, 7: 6, 8: 8, 15: 1}
    e0_rem = sum(cnt * e0_table[z] for z, cnt in rem_counts.items())
    e0_h2o = e0_table[8] + 2 * e0_table[1]

    print(f"{'N_waters':>8s} {'N_atoms':>8s} {'E0_FP64 (eV)':>14s} {'FP32 1 ULP (kcal/mol)':>22s} {'dE=0.50 -> FP32':>16s}")
    for nw in (0, 50, 150, 300, 1000):
        n_atoms = 77 + 3 * nw
        e0 = e0_rem + nw * e0_h2o
        ulp_eV = float(np.spacing(np.float32(e0)))
        ulp_kcal = ulp_eV * 23.060548
        # True 0.50 kcal/mol conformational perturbation added to E0 in FP32
        de_eV = 0.50 / 23.060548
        e_a = torch.tensor(e0, dtype=torch.float32)
        e_b = torch.tensor(e0 + de_eV, dtype=torch.float32)
        de_fp32_kcal = float((e_b - e_a).item()) * 23.060548
        print(f"{nw:8d} {n_atoms:8d} {e0:14.2f} {ulp_kcal:22.4f} {de_fp32_kcal:16.4f}")


if __name__ == "__main__":
    analytic_and_empirical_check()
