"""P3 chemical identity and pose checks, plus P4 simulation setup checks."""

from __future__ import annotations

import math
import re
from collections import Counter

from ._report import report


def audit_cofactor_and_affinity_mask(
    expected_cofactors: list[str], input_entities: list[str],
    direct_cofactor_ligand_pairs: int | None = None,
) -> dict:
    """Check entity multiplicity (Phi_chem) and an optional direct-pair count (Phi_meta)."""
    pairs = direct_cofactor_ligand_pairs
    if pairs is not None and (type(pairs) is not int or pairs < 0):
        raise ValueError("Supply a nonnegative integer pair count")
    expected = Counter(c.strip().upper() for c in expected_cofactors)
    present = Counter(c.strip().upper() for c in input_entities)
    if "" in expected or "" in present:
        raise ValueError("Entity identifiers cannot be blank")
    missing = sorted((expected - present).elements())
    mask_checked = bool(expected) and pairs is not None
    issues = []
    if missing:
        issues.append("MISSING_COFACTOR")
    if mask_checked and pairs == 0:
        issues.append("ZERO_DIRECT_COFACTOR_PAIRS")
    return report(
        issues, "Retain each required cofactor and inspect the direct ligand-pair mask "
        "in every scoring head before interpreting the score.",
        missing_cofactors=missing, direct_cofactor_ligand_pairs=pairs,
        phi_chem=not missing, phi_meta=(pairs > 0 if mask_checked else None),
    )


def _same_identity(first: str, second: str) -> bool | None:
    # A manifest of per-site descriptors is usable without the optional chemistry extra.
    if not first.strip() or not second.strip():
        raise ValueError("Stage identities cannot be blank")
    labels = {"R", "S", "r", "s", "E", "Z"}
    if first == second or first in labels or second in labels:
        return first == second
    try:
        from rdkit import Chem
    except ImportError:
        return None

    def canonical(value: str) -> str:
        mol = Chem.MolFromSmiles(value)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid stage SMILES {value!r}")
        return Chem.MolToSmiles(mol, isomericSmiles=True)

    return canonical(first) == canonical(second)


def audit_stage1_stage2_consistency(
    stage1_smiles_or_cip: dict[str, str], stage2_smiles_or_cip: dict[str, str],
    ligand_rmsd_A: float, max_rmsd_A: float = 2.0,
) -> dict:
    """Compare site-keyed labels or ligand-keyed SMILES, and receptor-frame RMSD."""
    if not all(math.isfinite(x) and x >= 0 for x in (ligand_rmsd_A, max_rmsd_A)):
        raise ValueError("RMSD and threshold must be finite and nonnegative")
    first, second = stage1_smiles_or_cip, stage2_smiles_or_cip
    if not first:
        raise ValueError("Supply a nonempty stage-1 identity manifest")
    missing = sorted(first.keys() - second.keys())
    added = sorted(second.keys() - first.keys())
    changed = []
    unverified = []
    issues = []
    if missing or added:
        issues.append("STAGE_MANIFEST_MISMATCH")
    for key in sorted(first.keys() & second.keys()):
        matches = _same_identity(first[key], second[key])
        if matches is None:
            unverified.append(key)
        elif not matches:
            changed.append(key)
    if unverified:
        issues.append("RDKIT_UNAVAILABLE")
    if changed:
        issues.append("STAGE_STEREO_OR_IDENTITY_CHANGE")
    if ligand_rmsd_A > max_rmsd_A:
        issues.append("DUAL_STAGE_POSE_DRIFT")
    prescription = (
        "Lock the verified stage-1 pose or repeat the identity and geometry checks "
        "on the actual stage-2 scoring input."
    )
    if unverified:
        prescription = "Install aidd-integrity[chem] to compare SMILES. " + prescription
    return report(
        issues, prescription, changed_keys=changed, unverified_keys=unverified,
        missing_keys=missing, added_keys=added,
        ligand_rmsd_A=ligand_rmsd_A, max_rmsd_A=max_rmsd_A,
        pose_desync=ligand_rmsd_A > max_rmsd_A,
    )


def _yes_no(value: str, key: str) -> bool:
    if value in {"yes", "true", "1", "on"}:
        return True
    if value in {"no", "false", "0", "off"}:
        return False
    raise ValueError(f"Invalid boolean for {key}: {value!r}")


def audit_gromacs_mdp_hmr(mdp_text: str) -> dict:
    """Check HMR plus velocity generation and any supplied mdrun tuning flags.

    PME tuning is an mdrun option. A plain MDP does not establish runtime flags.
    Accept explicit launch annotations or a command line alongside MDP records.
    """
    settings = {}
    tuning = None
    has_input = False
    for number, raw in enumerate(mdp_text.splitlines(), 1):
        line = re.split(r"[;#]", raw, maxsplit=1)[0].strip().lower()
        if not line:
            continue
        has_input = True
        key, sep, value = line.partition("=")
        key = key.strip().replace("_", "-")
        value = value.strip()
        if sep and key in {"gen-vel", "mass-repartition-factor", "coulombtype", "vdwtype"}:
            if key in settings:
                raise ValueError(f"Duplicate {key} on line {number}")
            settings[key] = value
        elif sep and key in {"tunepme", "-tunepme", "notunepme", "-notunepme"}:
            tuning = _yes_no(value, key) != ("notunepme" in key)
        elif not sep or key in {"mdrun", "mdrun-args", "mdrun-flags"}:
            flags = (value if sep else line).split()
            for i, token in enumerate(flags):
                if token in {"-tunepme", "-notunepme"}:
                    enabled = token == "-tunepme"
                    if i + 1 < len(flags) and not flags[i + 1].startswith("-"):
                        enabled = enabled == _yes_no(flags[i + 1], token)
                    tuning = enabled
            if not sep and not {"-tunepme", "-notunepme"}.intersection(flags):
                raise ValueError(f"Expected an MDP assignment on line {number}")

    if not has_input:
        raise ValueError("No MDP settings or mdrun flags found")
    factor = float(settings.get("mass-repartition-factor", "1"))
    if not math.isfinite(factor) or factor < 1:
        raise ValueError("mass-repartition-factor must be finite and at least 1")
    gen_vel = _yes_no(settings.get("gen-vel", "no"), "gen-vel")
    thermal_shock = factor > 1 and gen_vel
    uses_pme = any(settings.get(k, "").startswith("pme") for k in ("coulombtype", "vdwtype"))
    issues = []
    advice = []
    if thermal_shock:
        issues.append("HMR_GEN_VEL_THERMAL_SHOCK")
        advice.append("Repartition masses first, then generate velocities with the final masses "
                      "and a factor of 1. Check the initial temperature.")
    if tuning or (uses_pme and tuning is None):
        issues.append("PME_AUTOTUNING" if tuning else "PME_TUNING_UNVERIFIED")
        advice.append("Use mdrun -notunepme and verify fixed PME grids and cutoffs across workers.")
    return report(
        issues, " ".join(advice) or "Verify the initial temperature and the actual mdrun flags.",
        mass_repartition_factor=factor, gen_vel=gen_vel, thermal_shock_risk=thermal_shock,
        tunepme=tuning, pme_reproducibility_risk=bool(tuning or (uses_pme and tuning is None)),
    )


def audit_parmchk2_cli_flags(argv: list[str]) -> dict:
    """Certify explicit GAFF2 selection. Do not infer the intended force field from a filename."""
    selectors = [i for i, arg in enumerate(argv) if arg == "-s"]
    values = [argv[i + 1] if i + 1 < len(argv) else None for i in selectors]
    issues = []
    if any((value or "").lower() == "gaff2" for value in values):
        issues.append("PARMCHK2_GAFF2_STRING")
    elif values != ["2"]:
        issues.append("GAFF2_SELECTOR_UNVERIFIED")
    return report(
        issues, "For GAFF2 pass exactly one numeric selector, parmchk2 -s 2.",
        selectors=values, recommended_flags=["-s", "2"],
    )
