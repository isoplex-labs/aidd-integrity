"""Round-8 and Round-9 active supply-chain offline pre-flight guards (v2).

Zero-external-dependency (pure Python + NumPy) integrity contracts targeting verified
HEAD-unfixed silent failures in PyTorch Geometric, OpenADMET-Models, scikit-fingerprints,
LAMMPS, gufe, cinnabar, PLINDER, REINVENT4, AiZynthFinder, Psi4, JAX/XLA, OpenDDE,
and BioEmu-2.
"""

from __future__ import annotations

from collections import Counter
import math
import re
from typing import Mapping, Sequence

import numpy as np

from ._report import report


def _permutation_parity(source_order: Sequence[int], target_order: Sequence[int]) -> int:
    """Return +1 for even permutation, -1 for odd permutation."""
    if len(source_order) != len(target_order) or set(source_order) != set(target_order):
        raise ValueError("Neighbor index lists must be permutations of the same atom set")
    pos = {val: idx for idx, val in enumerate(source_order)}
    mapped = [pos[v] for v in target_order]
    inversions = 0
    for i in range(len(mapped)):
        for j in range(i + 1, len(mapped)):
            if mapped[i] > mapped[j]:
                inversions += 1
    return -1 if (inversions % 2) else 1


def audit_graph_chiral_parity_permutation(
    chiral_centers: Sequence[Mapping[str, object]],
    double_bonds: Sequence[Mapping[str, object]] = (),
) -> dict:
    """Audit tetrahedral CW/CCW parity under neighbor-order permutation (PyG NC-490,
    REINVENT4 NC-502) and 4-atom E/Z double-bond stereo tuples (PyG NC-491, REINVENT4 NC-503).

    Each chiral center dict expects:
      - atom_idx: int
      - source_neighbors: Sequence[int]
      - target_neighbors: Sequence[int]
      - source_tag: str ('CW' or 'CCW')
      - target_tag: str ('CW' or 'CCW')
    Each double bond dict expects:
      - bond_atoms: tuple[int, int]
      - stereo_atoms: Sequence[int] (must have 2 distinct substituent atoms outside bond_atoms)
      - source_stereo: str (e.g. 'E', 'Z', 'STEREOE', 'STEREOZ')
      - target_stereo: str
    """
    violations: list[str] = []
    inverted_centers: list[int] = []
    degenerate_double_bonds: list[tuple[int, int]] = []
    erased_double_bonds: list[tuple[int, int]] = []

    for c in chiral_centers:
        atom_idx = int(c["atom_idx"])
        src_nb = list(c["source_neighbors"])
        tgt_nb = list(c["target_neighbors"])
        src_tag = str(c["source_tag"]).upper()
        tgt_tag = str(c["target_tag"]).upper()
        parity = _permutation_parity(src_nb, tgt_nb)
        expected_tag = src_tag if parity == 1 else ("CCW" if src_tag == "CW" else "CW")
        if tgt_tag != expected_tag:
            inverted_centers.append(atom_idx)
            violations.append(
                f"atom {atom_idx}: neighbor permutation parity={parity:+d} requires tag {expected_tag} "
                f"(source={src_tag}), observed {tgt_tag} (silent tetrahedral R/S inversion)"
            )

    for b in double_bonds:
        i, j = int(b["bond_atoms"][0]), int(b["bond_atoms"][1])
        st_atoms = [int(x) for x in b.get("stereo_atoms", ())]
        src_st = str(b.get("source_stereo", "NONE")).upper()
        tgt_st = str(b.get("target_stereo", "NONE")).upper()
        if src_st not in {"NONE", "STEREONONE", ""}:
            if len(st_atoms) < 2 or len(set(st_atoms)) < 2 or any(a in (i, j) for a in st_atoms):
                degenerate_double_bonds.append((i, j))
                violations.append(
                    f"bond ({i},{j}): degenerate SetStereoAtoms substituents {st_atoms} overlap double-bond endpoints"
                )
            elif tgt_st in {"NONE", "STEREONONE", "STEREOANY", ""}:
                erased_double_bonds.append((i, j))
                violations.append(
                    f"bond ({i},{j}): E/Z stereochemistry {src_st} erased to {tgt_st}"
                )

    return report(
        violations,
        "Invert RDKit CW/CCW tetrahedral tags on odd neighbor-order permutations and persist "
        "distinct substituent atom indices for E/Z double-bond SetStereoAtoms.",
        inverted_centers=inverted_centers,
        degenerate_double_bonds=degenerate_double_bonds,
        erased_double_bonds=erased_double_bonds,
    )


def audit_scaffold_split_and_cv_polarity(
    train_scaffolds: Sequence[str],
    val_scaffolds: Sequence[str],
    test_scaffolds: Sequence[str] = (),
    *,
    cv_metrics: Mapping[str, float] | None = None,
    requested_test_size: int | None = None,
    actual_test_size: int | None = None,
) -> dict:
    """Audit three-way Murcko scaffold disjointness (OpenADMET NC-500, skfp NC-487),
    non-negative CV error-metric polarity (OpenADMET NC-501), and integer test-budget
    conservation (skfp NC-488).
    """
    violations: list[str] = []
    tr = set(train_scaffolds)
    va = set(val_scaffolds)
    te = set(test_scaffolds)

    tr_va = sorted(tr & va)
    tr_te = sorted(tr & te)
    va_te = sorted(va & te)

    val_leaked_rows = sum(1 for s in val_scaffolds if s in tr)
    val_leaked_pct = (100.0 * val_leaked_rows / len(val_scaffolds)) if val_scaffolds else 0.0

    if tr_va:
        violations.append(
            f"train/val scaffold leakage: {len(tr_va)} shared scaffolds affecting "
            f"{val_leaked_rows}/{len(val_scaffolds)} ({val_leaked_pct:.1f}%) validation rows"
        )
    if tr_te:
        violations.append(f"train/test scaffold leakage: {len(tr_te)} shared scaffolds")
    if va_te:
        violations.append(f"val/test scaffold leakage: {len(va_te)} shared scaffolds")

    non_negative_error_names = {"rae", "mae", "rmse", "mse", "mape", "medae", "relative_absolute_error"}
    negated_metrics: dict[str, float] = {}
    if cv_metrics:
        for k, v in cv_metrics.items():
            norm = k.lower().strip()
            if norm in non_negative_error_names and float(v) < 0.0:
                negated_metrics[k] = float(v)
                violations.append(
                    f"CV error metric {k!r} reported negative value {float(v):.6f} "
                    f"(likely un-negated sklearn greater_is_better=False scorer)"
                )

    if requested_test_size is not None and actual_test_size is not None:
        if actual_test_size != requested_test_size:
            violations.append(
                f"integer test_size budget mismatch: requested {requested_test_size}, "
                f"observed {actual_test_size} (ratio {actual_test_size / max(1, requested_test_size):.2f}x)"
            )

    return report(
        violations,
        "Group both test and train/val splits strictly by Murcko scaffold, restore positive "
        "polarity for loss scorers before CV aggregation, and allocate integer test_size across classes.",
        train_val_shared_scaffolds=len(tr_va),
        val_leaked_rows=val_leaked_rows,
        val_leaked_pct=round(val_leaked_pct, 2),
        negated_metrics=negated_metrics,
    )


def audit_lammps_softcore_deck(deck_text: str) -> dict:
    """Audit a LAMMPS input deck for softcore alchemical silent-failure hazards:
    - NC-461: lj/cut/coul/long/soft + run_style respa with non-unit 1-4 LJ scaling
    - NC-462: lj/cut/coul/long/soft + kspace_style at intermediate lambda
    - NC-463: lj/class2/coul/cut/soft + write_data / read_data PairIJ restart
    """
    violations: list[str] = []
    lines = [re.sub(r"#.*$", "", ln).strip() for ln in deck_text.splitlines()]
    joined = "\n".join(lines)
    low = joined.lower()

    has_coul_long_soft = "lj/cut/coul/long/soft" in low
    has_class2_soft = "lj/class2/coul/cut/soft" in low
    has_respa = bool(re.search(r"\brun_style\s+respa\b", low))
    has_kspace = bool(re.search(r"\bkspace_style\s+(ewald|pppm)\b", low))
    has_write_or_read_data = bool(re.search(r"\b(write_data|read_data)\b", low))

    lj_14_scale = 1.0
    for ln in lines:
        m = re.search(r"\bspecial_bonds\b.*\blj(?:/coul)?\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)", ln, re.I)
        if m:
            lj_14_scale = float(m.group(3))
        elif re.search(r"\bspecial_bonds\s+(amber|charmm)\b", ln, re.I):
            lj_14_scale = 0.5 if "amber" in ln.lower() else 0.0

    if has_coul_long_soft and has_respa and not math.isclose(lj_14_scale, 1.0, abs_tol=1e-9):
        violations.append(
            f"LAMMPS NC-461 hazard: pair_style lj/cut/coul/long/soft with run_style respa and "
            f"1-4 LJ scaling={lj_14_scale} omits factor_lj in outer r-RESPA force accumulation"
        )

    if has_coul_long_soft and has_kspace:
        violations.append(
            "LAMMPS NC-462 hazard: lj/cut/coul/long/soft with kspace_style ewald/pppm exhibits "
            "Ewald splitting non-invariance at intermediate lambda (verify full lambda=0->1 closure)"
        )

    if has_class2_soft and has_write_or_read_data:
        violations.append(
            "LAMMPS NC-463 hazard: lj/class2/coul/cut/soft write_data/read_data PairIJ serialization "
            "drops interactions between LJ and Coulomb cutoffs on restart"
        )

    return report(
        violations,
        "Use run_style verlet (or patched r-RESPA) for softcore 1-4 scaling, verify Ewald "
        "invariance across cutoffs, and re-specify Class II pair_coeff explicitly after read_data.",
        has_coul_long_soft=has_coul_long_soft,
        has_class2_soft=has_class2_soft,
        has_respa=has_respa,
        lj_14_scale=lj_14_scale,
    )


def audit_metal_oxidation_and_cif_charges(
    expected_metals: Mapping[str, int],
    observed_metals: Mapping[str, int],
    *,
    observed_smiles: Sequence[str] = (),
    cif_has_formal_charge_col: bool = True,
    expected_metalc_links: int = 0,
    observed_metalc_links: int = 0,
) -> dict:
    """Audit metalloprotein oxidation-state shifts (gufe NC-468 Fe(II)->Fe(III)),
    valence-filled neutral metal hydrides (PLINDER NC-498 [MgH2]), missing CIF charge
    columns (BioEmu-2 NC-533/535), and dropped metalc links (OpenDDE NC-526).
    """
    violations: list[str] = []
    charge_shifts: dict[str, tuple[int, int]] = {}
    hydride_artifacts: list[str] = []

    for site, q_exp in expected_metals.items():
        if site not in observed_metals:
            violations.append(f"metal site {site}: missing from parsed output (expected charge {q_exp:+d})")
            continue
        q_obs = int(observed_metals[site])
        if q_obs != int(q_exp):
            charge_shifts[site] = (int(q_exp), q_obs)
            violations.append(
                f"metal site {site}: formal charge shifted from {int(q_exp):+d} e to {q_obs:+d} e"
            )

    hydride_re = re.compile(r"\[(Mg|Zn|Ca|Fe|Mn|Cu|Ni|Co)H[1-4]?\]")
    for smi in observed_smiles:
        if hydride_re.search(smi):
            hydride_artifacts.append(smi)
            violations.append(
                f"metal-hydride valence-fill artifact {smi!r}: missing formal charge caused RDKit implicit-H fill"
            )

    if not cif_has_formal_charge_col and expected_metals:
        violations.append(
            "mmCIF lacks _atom_site.pdbx_formal_charge; must restore metal charges from CCD before RDKit sanitization"
        )

    if expected_metalc_links > 0 and observed_metalc_links < expected_metalc_links:
        violations.append(
            f"dropped metal coordination links: observed {observed_metalc_links}/{expected_metalc_links} metalc records"
        )

    return report(
        violations,
        "Populate missing mmCIF formal charges from CCD definitions, forbid silent Fe(II)->Fe(III) "
        "promotion, and preserve explicit metalc records in _struct_conn.",
        charge_shifts=charge_shifts,
        hydride_artifacts=hydride_artifacts,
    )


def audit_fep_benchmark_replicates_and_ties(
    edge_pairs: Sequence[tuple[str, str]],
    *,
    paired_deltas: Sequence[float] | None = None,
    reported_p_value: float | None = None,
) -> dict:
    """Audit FEP benchmark graphs for unpooled duplicate replicate edges (cinnabar NC-465)
    and false-significant paired bootstrap p-values on identical tied models (cinnabar NC-464).
    """
    violations: list[str] = []
    undirected = Counter(tuple(sorted((str(a), str(b)))) for a, b in edge_pairs)
    duplicate_edges = {f"{a}--{b}": cnt for (a, b), cnt in undirected.items() if cnt > 1}
    if duplicate_edges:
        violations.append(
            f"unpooled replicate FEP edges detected on {len(duplicate_edges)} ligand pair(s): "
            f"row order can flip cycle-closure error unless replicates are pooled deterministically"
        )

    if paired_deltas is not None and reported_p_value is not None:
        arr = np.asarray(paired_deltas, dtype=float)
        if arr.size > 0 and np.allclose(arr, 0.0, atol=1e-12) and float(reported_p_value) < 0.99:
            violations.append(
                f"identical-model tie violation: all {arr.size} paired deltas are zero, "
                f"yet reported p={float(reported_p_value):.6g} (exact two-sided tie p=1.0)"
            )

    return report(
        violations,
        "Pool replicate edge measurements (mean/inverse-variance) before cycle-closure checks "
        "and return p=1.0 for zero-difference paired bootstrap ties.",
        duplicate_edges=duplicate_edges,
    )


def audit_psi4_derivative_and_extern_deck(script_text: str) -> dict:
    """Audit Psi4 Python/Psithon scripts for silent derivative and external-potential hazards:
    - NC-516: ddx=True with analytic gradient()/hessian()
    - NC-517: perturb_h=True with analytic hessian()
    - NC-518: legacy QMMMbohr / global EXTERN without external_potentials
    - ISS-63: external_potentials with analytic hessian()
    """
    violations: list[str] = []
    low = script_text.lower()

    has_ddx = bool(re.search(r"['\"]?\bddx\b['\"]?\s*[:=\s]\s*true\b", low))
    has_perturb_h = bool(re.search(r"['\"]?\bperturb_h\b['\"]?\s*[:=\s]\s*true\b", low))
    has_legacy_extern = bool(re.search(r"\bqmmmbohr\b|\bset_global_option\s*\(\s*['\"]extern['\"]", low))
    has_ext_pot = "external_potentials" in low
    calls_grad = bool(re.search(r"\bpsi4\.gradient\s*\(|\bgradient\s*\(", low))
    calls_hess = bool(re.search(r"\bpsi4\.hessian\s*\(|\bhessian\s*\(|\bfrequency\s*\(", low))
    uses_findif = bool(re.search(r"dertype\s*=\s*['\"]?energy['\"]?|dertype\s*=\s*0", low))

    if has_ddx and (calls_grad or calls_hess) and not uses_findif:
        violations.append(
            "Psi4 NC-516 hazard: ddx=True with default analytic gradient()/hessian() returns vacuum derivatives"
        )
    if has_perturb_h and calls_hess and not uses_findif:
        violations.append(
            "Psi4 NC-517 hazard: perturb_h=True with default analytic hessian() omits static-field second-derivative response"
        )
    if has_legacy_extern and not has_ext_pot:
        violations.append(
            "Psi4 NC-518 hazard: legacy QMMMbohr/EXTERN silently drops external point charges and returns vacuum results"
        )
    if has_ext_pot and calls_hess and not uses_findif:
        violations.append(
            "Psi4 ISS-63 hazard: external_potentials with analytic hessian() omits external-potential Hessian terms (psi4#3589)"
        )

    return report(
        violations,
        "Pass external_potentials explicitly instead of QMMMbohr/EXTERN and use finite-difference "
        "derivatives (dertype='energy' or gradient FD) under DDX, perturb_h, or external_potentials Hessians.",
        has_ddx=has_ddx,
        has_perturb_h=has_perturb_h,
        has_legacy_extern=has_legacy_extern,
        has_ext_pot=has_ext_pot,
    )


def audit_retrosynthesis_stereo_and_weights(
    *,
    input_inchikeys: Sequence[str] = (),
    parsed_inchikeys: Sequence[str] = (),
    weights: Sequence[float] = (),
    endpoint_scores: Sequence[float] = (),
    reported_geometric_mean: float | None = None,
) -> dict:
    """Audit E/Z InChIKey stereo-layer collapse (AiZynthFinder NC-510) and weighted
    geometric-mean / zero-weight NaN aggregation errors (AiZynthFinder NC-512, REINVENT4 NC-509).
    """
    violations: list[str] = []
    collapsed_keys: list[tuple[str, str]] = []
    for k_in, k_out in zip(input_inchikeys, parsed_inchikeys):
        in_stereo = k_in.split("-")[1] if "-" in k_in else ""
        out_stereo = k_out.split("-")[1] if "-" in k_out else ""
        if in_stereo and in_stereo != "UHFFFAOYSA" and out_stereo == "UHFFFAOYSA":
            collapsed_keys.append((k_in, k_out))
            violations.append(
                f"stereo-layer collapse: {k_in} silently lost stereo specification to {k_out}"
            )

    if weights and endpoint_scores and reported_geometric_mean is not None:
        w = np.asarray(weights, dtype=float)
        x = np.asarray(endpoint_scores, dtype=float)
        active = (w > 0.0) & (~np.isnan(x))
        if not np.any(active):
            if not math.isnan(float(reported_geometric_mean)):
                violations.append(
                    f"zero active positive-weight endpoints produced finite score {reported_geometric_mean} instead of NaN"
                )
        elif np.all(x[active] > 0.0):
            w_act = w[active]
            expected = float(np.exp(np.sum(w_act * np.log(x[active])) / np.sum(w_act)))
            if abs(float(reported_geometric_mean) - expected) > 1e-4:
                violations.append(
                    f"weighted geometric mean mismatch: reported {float(reported_geometric_mean):.6f} "
                    f"vs exact {expected:.6f} (check whether component weights were ignored)"
                )

    return report(
        violations,
        "Run AssignStereochemistry after sanitize=False SMILES parsing, enforce weighted exponents "
        "w_i/sum(w) in geometric scorers, and return NaN when total active positive weight is zero.",
        collapsed_keys=collapsed_keys,
    )


def audit_rigid_transform_and_dihedral_singularity(
    source_coords: np.ndarray | None = None,
    aligned_coords: np.ndarray | None = None,
    rotation: np.ndarray | None = None,
    translation: np.ndarray | None = None,
    *,
    planar_trans_reported_rad: float | None = None,
    tol_angstrom: float = 1e-4,
) -> dict:
    """Audit returned rigid-alignment (R, t) reconstruction consistency (BioEmu-2 NC-531)
    and planar trans dihedral pi non-collapse (OpenDDE NC-530).
    """
    violations: list[str] = []
    max_recon_err = 0.0
    if source_coords is not None and aligned_coords is not None and rotation is not None and translation is not None:
        X = np.asarray(source_coords, dtype=float)
        Y = np.asarray(aligned_coords, dtype=float)
        R = np.asarray(rotation, dtype=float)
        t = np.asarray(translation, dtype=float)
        recon = X @ R.T + t
        max_recon_err = float(np.max(np.linalg.norm(recon - Y, axis=-1)))
        if max_recon_err > tol_angstrom:
            violations.append(
                f"rigid transform reconstruction mismatch: max ||X @ R^T + t - Y||_2 = {max_recon_err:.6f} A "
                f"(exceeds {tol_angstrom} A; check t = mu_tgt - mu_src @ R^T)"
            )

    if planar_trans_reported_rad is not None:
        err_pi = abs(abs(float(planar_trans_reported_rad)) - math.pi)
        if err_pi > 1e-3:
            violations.append(
                f"planar trans dihedral singularity: reported {float(planar_trans_reported_rad):.6f} rad "
                f"instead of +/-pi ({math.pi:.6f} rad)"
            )

    return report(
        violations,
        "Compute translation t = mu_target - mu_source @ R^T in rigid_align and evaluate signed "
        "dihedrals via atan2(dot(cross(n1, n2), b2_hat), dot(n1, n2)).",
        max_reconstruction_error_A=max_recon_err,
    )
