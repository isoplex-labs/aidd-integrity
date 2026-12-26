#!/usr/bin/env python3
"""EMBARGOED UNTIL PREPRINT — Minimal Reproducible Example (MRE-03).

Target: facebookresearch/fairchem (fairchem-core HEAD 881a9a2, 2026-12-21)
File: packages/fairchem-core/src/fairchem/core/units/mlip_unit/api/inference.py:59-124

Demonstrates that `validate_uma_atoms_data(atoms, 'omol')`:
  1. Ignores ASE `atoms.get_initial_charges()` and mutates `atoms.info['charge']=0, spin=1`.
  2. Fails to enforce quantum electron-spin parity `(sum(Z) - Q) % 2 == (spin - 1) % 2`,
     silently passing odd-electron singlets on physiological-pH ionized FDA drugs.
  3. Accepts unphysical `spin = 0` (`2S+1 = 0`) without error.
"""

from __future__ import annotations

from ase import Atoms
from fairchem.core.units.mlip_unit.api.inference import validate_uma_atoms_data


def main() -> None:
    # Deprotonated (S)-Ibuprofen carboxylate (C13H17O2-, sum_Z=111, true charge=-1 -> 112 even electrons)
    nums = [6] * 13 + [1] * 17 + [8] * 2
    atoms = Atoms(numbers=nums, positions=[[float(i), 0.0, 0.0] for i in range(len(nums))])
    atoms.set_initial_charges([-1.0] + [0.0] * (len(nums) - 1))

    validate_uma_atoms_data(atoms, "omol")
    q = atoms.info["charge"]
    spin = atoms.info["spin"]
    n_e = sum(nums) - q
    print(f"Ibuprofenate (true Q=-1): UMA assigned Q={q}, spin={spin} => N_e={n_e} (parity_ok={(n_e % 2) == ((spin - 1) % 2)})")

    water = Atoms("H2O", positions=[[0, 0, 0], [0, 0, 0.96], [0, 0.92, -0.24]])
    water.info["charge"] = 0
    water.info["spin"] = 0
    validate_uma_atoms_data(water, "omol")
    print(f"H2O with unphysical spin=0 accepted by validate_uma_atoms_data('omol'): {water.info}")


if __name__ == "__main__":
    main()
