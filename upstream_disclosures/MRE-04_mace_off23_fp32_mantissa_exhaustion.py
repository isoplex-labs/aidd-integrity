#!/usr/bin/env python3
"""EMBARGOED MRE-04 (DO NOT SUBMIT UPSTREAM BEFORE PREPRINT):
MACE-OFF23 IEEE-754 FP32 Mantissa Exhaustion — Analytical ULP Spacing Demo
==========================================================================
Self-contained analytical IEEE-754 FP32 ULP spacing demonstration (requires
only NumPy + PyTorch; no model download required). For full live
`MACE-OFF23_small.model` execution, 40-cluster solvent sweep, NVE dynamics,
and the zero-overhead un-narrowed `FP64-E0` readout fix, run:
  upstream_disclosures/MRE-W3_mace_off23_fp64e0_fix.py

Using the exact un-narrowed FP64 `atomic_energies` verified from
`MACE-OFF23_small.model` (sha256: 165cce4cfec5a34b9c64d4ebf95de15d71106bb584b7291c8470f0749977c46f;
archived in `evidence/codex_w13/w13_preregistered_ncrit.json` and
`evidence/codex_w3/w3_mace_off23_fp32_exhaustion_and_fix.json`), adding large
all-electron DFT atomic reference energies (e.g., O = -2043.9337 eV,
C = -1030.5672 eV, P = -9287.4071 eV, Br = -70045.2839 eV) directly inside
float32 causes a 977-atom solvated FDA drug cluster
(Remdesivir C27H35N6O8P + 300 H2O, E0 = -684,180.75 eV) to exceed 2^19 eV,
where IEEE-754 float32 1 ULP = 0.0625 eV = 1.4413 kcal/mol (> chemical
accuracy). A 0.50 kcal/mol conformational perturbation snaps to 0.0000 kcal/mol
(or integer multiples of 1.4413 kcal/mol) in FP32.

Fix: Read `E0 = sum_i e0(Z_i)` from the un-narrowed FP64 checkpoint BEFORE
`default_dtype="float32"` casts `atomic_energies_fn` in-place, and perform the
final `E0 + sum_heads(interaction)` readout in float64 (see MRE-W3).
"""
from __future__ import annotations

import math

import numpy as np
import torch

KCAL_PER_EV = 23.060548

# Exact 10-element FP64 atomic_energies_fn.atomic_energies from MACE-OFF23_small.model
# (verified in evidence/codex_w13/w13_preregistered_ncrit.json & w3_mace_off23_fp32_exhaustion_and_fix.json)
MACE_OFF23_SMALL_E0_EV: dict[int, float] = {
    1: -13.571964772646918,
    6: -1030.5671648271828,
    7: -1486.3750255780376,
    8: -2043.933693071156,
    9: -2715.318528602957,
    15: -9287.407133426237,
    16: -10834.4844708122,
    17: -12522.649269035726,
    35: -70045.28385080204,
    53: -8102.524593409054,
}


def analytic_ulp_check() -> None:
    # Remdesivir C27 H35 N6 O8 P (77 atoms) + n_waters H2O
    rem_counts = {6: 27, 1: 35, 7: 6, 8: 8, 15: 1}
    e0_rem = math.fsum(cnt * MACE_OFF23_SMALL_E0_EV[z] for z, cnt in rem_counts.items())
    e0_h2o = math.fsum([MACE_OFF23_SMALL_E0_EV[8], MACE_OFF23_SMALL_E0_EV[1], MACE_OFF23_SMALL_E0_EV[1]])

    print(
        f"{'N_waters':>8s} {'N_atoms':>8s} {'E0_FP64 (eV)':>14s} "
        f"{'FP32 1 ULP (kcal/mol)':>22s} {'dE=0.50 -> FP32':>16s} {'dE=0.50 -> FP64-E0':>19s}"
    )
    for nw in (0, 50, 150, 300, 500, 1000):
        n_atoms = 77 + 3 * nw
        e0 = e0_rem + nw * e0_h2o
        ulp_ev = abs(float(np.spacing(np.float32(e0))))
        ulp_kcal = ulp_ev * KCAL_PER_EV
        # True +0.50 kcal/mol conformational perturbation added to E0 in FP32 vs separated FP64-E0 readout
        de_ev = 0.50 / KCAL_PER_EV
        e_a = torch.tensor(e0, dtype=torch.float32)
        e_b = torch.tensor(e0 + de_ev, dtype=torch.float32)
        de_fp32_kcal = float((e_b - e_a).item()) * KCAL_PER_EV
        # Separated FP64-E0 readout: interaction difference stays near O(10 eV) in FP32, added to FP64 E0
        e_a_fix = e0 + float(torch.tensor(0.0, dtype=torch.float32).item())
        e_b_fix = e0 + float(torch.tensor(de_ev, dtype=torch.float32).item())
        de_fix_kcal = (e_b_fix - e_a_fix) * KCAL_PER_EV
        if nw == 300:
            assert abs(e0 - (-684180.7458337753)) < 1e-6, e0
            assert abs(ulp_ev - 0.0625) < 1e-12, ulp_ev
            assert abs(de_fp32_kcal) < 1e-12, de_fp32_kcal
            assert abs(de_fix_kcal - 0.50) < 1e-6, de_fix_kcal
        print(f"{nw:8d} {n_atoms:8d} {e0:14.2f} {ulp_kcal:22.4f} {de_fp32_kcal:16.4f} {de_fix_kcal:19.6f}")


if __name__ == "__main__":
    analytic_ulp_check()
