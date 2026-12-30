"""P3 chemical identity and pose checks, plus P4 simulation setup checks."""

from __future__ import annotations

import math
import numbers
import re
from collections import Counter

from ._report import report

_BOOL_TRUE = {"yes", "true", "1", "on"}
_BOOL_FALSE = {"no", "false", "0", "off"}
_BOOL_LITERALS = _BOOL_TRUE | _BOOL_FALSE


def _is_strict_int(value: object) -> bool:
    return isinstance(value, numbers.Integral) and not isinstance(value, bool)


def audit_cofactor_and_affinity_mask(
    expected_cofactors: list[str],
    input_entities: list[str],
    direct_cofactor_ligand_pairs: int | None = None,
    *,
    require_pair_mask: bool = True,
) -> dict:
    """Check entity multiplicity (Phi_chem) and direct cofactor-ligand pair mask (Phi_meta).

    When ``expected_cofactors`` is non-empty and ``direct_cofactor_ligand_pairs is None``,
    flags ``COFACTOR_PAIR_MASK_UNVERIFIED`` by default (set ``require_pair_mask=False`` only
    for presence-only Phi_chem checks).
    """
    pairs = direct_cofactor_ligand_pairs
    if pairs is not None:
        if not _is_strict_int(pairs) or int(pairs) < 0:
            raise ValueError("Supply a nonnegative integer pair count (non-bool)")
        pairs = int(pairs)
    expected = Counter(c.strip().upper() for c in expected_cofactors)
    present = Counter(c.strip().upper() for c in input_entities)
    if "" in expected or "" in present:
        raise ValueError("Entity identifiers cannot be blank")
    missing = sorted((expected - present).elements())
    mask_checked = bool(expected) and pairs is not None
    issues = []
    if missing:
        issues.append("MISSING_COFACTOR")
    if bool(expected) and pairs is None and require_pair_mask:
        issues.append("COFACTOR_PAIR_MASK_UNVERIFIED")
    elif mask_checked and pairs == 0:
        issues.append("ZERO_DIRECT_COFACTOR_PAIRS")
    return report(
        issues,
        "Retain each required cofactor and inspect the direct ligand-pair mask "
        "in every scoring head before interpreting the score.",
        missing_cofactors=missing,
        direct_cofactor_ligand_pairs=pairs,
        phi_chem=not missing,
        phi_meta=(pairs > 0 if mask_checked else None),
    )


def _same_identity(first: str, second: str) -> bool | None:
    # A manifest of per-site descriptors is usable without the optional chemistry extra.
    a = first.strip()
    b = second.strip()
    if not a or not b:
        raise ValueError("Stage identities cannot be blank")
    if a == "?" or b == "?":
        raise ValueError("Unassigned stereochemical label '?' cannot certify stage identity")
    labels = {"R", "S", "r", "s", "E", "Z"}
    if a in labels or b in labels:
        return a == b
    try:
        from rdkit import Chem
    except ImportError:
        return True if a == b else None

    def canonical(value: str) -> str:
        mol = Chem.MolFromSmiles(value)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid stage SMILES {value!r}")
        return Chem.MolToSmiles(mol, isomericSmiles=True)

    return canonical(a) == canonical(b)


def audit_stage1_stage2_consistency(
    stage1_smiles_or_cip: dict[str, str], stage2_smiles_or_cip: dict[str, str],
    ligand_rmsd_A: float, max_rmsd_A: float = 2.0,
) -> dict:
    """Compare site-keyed labels or ligand-keyed SMILES, and receptor-frame RMSD."""
    if (
        isinstance(ligand_rmsd_A, bool)
        or isinstance(max_rmsd_A, bool)
        or not all(math.isfinite(x) and x >= 0 for x in (ligand_rmsd_A, max_rmsd_A))
    ):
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
    if value in _BOOL_TRUE:
        return True
    if value in _BOOL_FALSE:
        return False
    raise ValueError(f"Invalid boolean for {key}: {value!r}")


def _norm_mdp_key(raw_key: str) -> str:
    """Normalize MDP keys identically to GROMACS readinp.cpp (strip all '-' and '_')."""
    return re.sub(r"[-_]", "", raw_key.strip()).lower()


def audit_gromacs_mdp_hmr(mdp_text: str) -> dict:
    """Check HMR plus velocity generation and any supplied mdrun tuning flags.

    Normalizes MDP keys identically to GROMACS ``readinp.cpp`` (ignoring all ``-`` and ``_``),
    treats both ``PME*`` and ``P3M*`` as PME electrostatics, handles blank defaults and shell
    redirects safely, and flags conflicting ``tunepme``/``-notunepme`` directives.
    """
    settings: dict[str, str] = {}
    tuning_seen: list[bool] = []
    has_input = False
    for number, raw in enumerate(mdp_text.splitlines(), 1):
        line = re.split(r"[;#]", raw, maxsplit=1)[0].strip().lower()
        if not line:
            continue
        has_input = True
        raw_key, sep, value = line.partition("=")
        norm_key = _norm_mdp_key(raw_key)
        value = value.strip()
        if sep and norm_key in {"genvel", "massrepartitionfactor", "coulombtype", "vdwtype"}:
            if norm_key in settings:
                raise ValueError(f"Duplicate {norm_key} on line {number}")
            settings[norm_key] = value
        elif sep and norm_key in {"tunepme", "notunepme"}:
            tuning_seen.append(_yes_no(value, raw_key.strip()) != (norm_key == "notunepme"))
        elif not sep or norm_key in {"mdrun", "mdrunargs", "mdrunflags"}:
            flags = (value if sep else line).split()
            matched_flag = False
            for i, token in enumerate(flags):
                if token in {"-tunepme", "-notunepme"}:
                    matched_flag = True
                    enabled = token == "-tunepme"
                    if i + 1 < len(flags) and flags[i + 1] in _BOOL_LITERALS:
                        enabled = enabled == _yes_no(flags[i + 1], token)
                    tuning_seen.append(enabled)
            if not sep and not matched_flag:
                raise ValueError(f"Expected an MDP assignment on line {number}")

    if not has_input:
        raise ValueError("No MDP settings or mdrun flags found")
    raw_factor = settings.get("massrepartitionfactor", "") or "1"
    factor = float(raw_factor)
    if not math.isfinite(factor) or factor < 1:
        raise ValueError("mass-repartition-factor must be finite and at least 1")
    raw_gen_vel = settings.get("genvel", "") or "no"
    gen_vel = _yes_no(raw_gen_vel, "gen-vel")
    thermal_shock = factor > 1 and gen_vel
    uses_pme = any(
        re.sub(r"[-_]", "", settings.get(k, "")).startswith(("pme", "p3m"))
        for k in ("coulombtype", "vdwtype")
    )

    tuning_conflict = len(set(tuning_seen)) > 1
    tuning: bool | None = None if (not tuning_seen or tuning_conflict) else tuning_seen[-1]

    issues = []
    advice = []
    if thermal_shock:
        issues.append("HMR_GEN_VEL_THERMAL_SHOCK")
        advice.append(
            "Do NOT generate velocities before HMR (that still triples H kinetic energy to ~620 K). "
            "Pre-repartition masses in .top (ParmEd HMassRepartition or gmx pdb2gmx -heavyh) and "
            "generate velocities with final masses and mass-repartition-factor = 1, OR run "
            "mass-repartition-factor = 3 with gen-vel = no from zero velocities with gentle heating."
        )
    if tuning_conflict:
        issues.append("PME_TUNING_CONFLICT")
        advice.append(
            "Resolve conflicting tunepme/-notunepme directives; lock mdrun -notunepme consistently "
            "and verify fixed PME grids and cutoffs across workers."
        )
    elif tuning or (uses_pme and tuning is None):
        issues.append("PME_AUTOTUNING" if tuning else "PME_TUNING_UNVERIFIED")
        advice.append("Use mdrun -notunepme and verify fixed PME grids and cutoffs across workers.")
    return report(
        issues,
        " ".join(advice) or "Verify the initial temperature and the actual mdrun flags.",
        mass_repartition_factor=factor,
        gen_vel=gen_vel,
        thermal_shock_risk=thermal_shock,
        tunepme=tuning,
        pme_reproducibility_risk=bool(tuning_conflict or tuning or (uses_pme and tuning is None)),
    )


def audit_parmchk2_cli_flags(argv: list[str], *, expected_ff: str = "gaff2") -> dict:
    """Certify explicit numeric GAFF/GAFF2 selection (handling both ``-s 2`` and ``-s2``).

    Also flags ``-p`` combined with standard GAFF2: in AmberTools ``parmchk2.c``, setting
    ``-p`` sets ``ipfilename = 1``, which skips ``if (ipfilename == 0)`` and leaves
    ``gaff_set = 0``, causing empirical bond/angle fallback to silently load GAFF1
    ``PARM_BLBA_GAFF.DAT`` instead of ``PARM_BLBA_GAFF2.DAT``.
    """
    ff = expected_ff.strip().lower()
    if ff not in {"gaff2", "gaff", "gaff1"}:
        raise ValueError(f"Unsupported expected_ff={expected_ff!r}; expected 'gaff2', 'gaff1', or 'gaff'")

    values: list[str | None] = []
    param_files: list[str | None] = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--":
            break
        if arg == "-s":
            values.append(argv[i + 1] if i + 1 < len(argv) else None)
            i += 2
            continue
        if arg.startswith("-s") and len(arg) > 2:
            values.append(arg[2:])
            i += 1
            continue
        if arg == "-p":
            param_files.append(argv[i + 1] if i + 1 < len(argv) else None)
            i += 2
            continue
        if arg.startswith("-p") and len(arg) > 2:
            param_files.append(arg[2:])
        i += 1

    issues = []
    if ff == "gaff2":
        if any((value or "").lower() == "gaff2" for value in values):
            issues.append("PARMCHK2_GAFF2_STRING")
        elif values != ["2"]:
            issues.append("GAFF2_SELECTOR_UNVERIFIED")
        if param_files:
            issues.append("PARMCHK2_P_OVERRIDES_GAFF2_EMPIRICAL")
        recommended = ["-s", "2"]
        prescription = (
            "For GAFF2 pass exactly one numeric selector, parmchk2 -s 2, without -p "
            "(passing -p sets ipfilename=1 and leaves gaff_set=0, causing empirical "
            "bond/angle fallback to load GAFF1 PARM_BLBA_GAFF.DAT)."
        )
    else:
        if any((value or "").lower() in {"gaff", "gaff1"} for value in values):
            issues.append("PARMCHK2_GAFF1_STRING")
        elif values != ["1"]:
            issues.append("GAFF1_SELECTOR_UNVERIFIED")
        recommended = ["-s", "1"]
        prescription = "For GAFF1 pass exactly one numeric selector, parmchk2 -s 1."

    return report(
        issues,
        prescription,
        expected_ff=ff,
        selectors=values,
        param_files=param_files,
        recommended_flags=recommended,
    )
