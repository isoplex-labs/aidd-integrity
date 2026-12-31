"""Extended cross-seam and native-forensic integrity contracts across Principles 1–4 and B0.

Covers verified silent-failure classes across PDB/MOL2/V3000/GRO format boundaries,
triclinic periodic boxes, alchemical free-energy matrices, batch/padding invariance,
and public benchmark dataset hygiene.
"""

from __future__ import annotations

from collections import Counter, defaultdict
import math
import re
from typing import Mapping, Sequence

import numpy as np

from ._report import report

_IUPAC_ELEMENTS = {
    "H", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL", "SI", "P", "S", "CL", "AR",
    "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR",
    "RB", "SR", "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN", "SB", "TE", "I", "XE",
    "CS", "BA", "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU",
    "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "HG", "TL", "PB", "BI", "PO", "AT", "RN", "U",
}

_RARE_TRANSMUTED_METALS = {"CA", "HO", "OS", "NH", "OG", "SG", "CD", "CE", "HG"}


def audit_pdb_formal_charge_and_element_columns(
    pdb_text: str,
    *,
    expected_net_charge: int | None = None,
    expected_element_counts: Mapping[str, int] | None = None,
    allow_rare_metals: bool = False,
) -> dict:
    """Audit fixed-width PDB/PDBQT atom lines for element-column loss, charge-sign inversions,
    >80-col overflows, and multi-MODEL altloc frame-shift hazards.
    """
    issues: list[str] = []
    missing_elem_lines: list[int] = []
    sign_first_charge_lines: list[int] = []
    overflow_lines: list[int] = []
    transmuted_metals: list[tuple[int, str, str]] = []
    observed_elements: Counter[str] = Counter()
    total_formal_charge = 0
    model_count = 0
    models_with_altloc: set[int] = set()
    atoms_per_model: dict[int, int] = defaultdict(int)
    current_model = 1

    for lineno, raw in enumerate(pdb_text.splitlines(), 1):
        line = raw.rstrip("\r\n")
        rec = line[:6].strip()
        if rec == "MODEL":
            model_count += 1
            parts = line.split()
            current_model = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else model_count
            continue
        if rec not in {"ATOM", "HETATM"}:
            continue

        # Fixed-width PDB overflow shift check (cols 31-54 must contain decimal points at 35, 43, 51)
        if len(line) >= 54:
            if line[34:35] != "." or line[42:43] != "." or line[50:51] != ".":
                overflow_lines.append(lineno)

        altloc = line[16:17].strip() if len(line) >= 17 else ""
        if altloc and altloc not in {"A", "1"}:
            models_with_altloc.add(current_model)
        else:
            atoms_per_model[current_model] += 1

        atom_name = line[12:16].strip() if len(line) >= 16 else ""
        elem_col = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not elem_col:
            missing_elem_lines.append(lineno)
            inferred = re.sub(r"[^A-Za-z]", "", atom_name)[:2].upper()
            if inferred in _RARE_TRANSMUTED_METALS and not allow_rare_metals:
                transmuted_metals.append((lineno, atom_name, inferred))
            if inferred in _IUPAC_ELEMENTS:
                observed_elements[inferred] += 1
            elif inferred[:1] in _IUPAC_ELEMENTS:
                observed_elements[inferred[:1]] += 1
        else:
            observed_elements[elem_col] += 1
            if elem_col not in _IUPAC_ELEMENTS:
                issues.append("PDB_INVALID_ELEMENT_SYMBOL")
            elif elem_col in _RARE_TRANSMUTED_METALS and not allow_rare_metals and rec == "ATOM":
                transmuted_metals.append((lineno, atom_name, elem_col))

        chg_col = line[78:80].strip() if len(line) >= 80 else ""
        if chg_col:
            # Standard PDB is digit-then-sign (e.g. '1-', '2+'); sign-first ('-1') triggers RDKit NC-02 bug!
            m_std = re.fullmatch(r"(\d)([+-])", chg_col)
            m_rev = re.fullmatch(r"([+-])(\d)", chg_col)
            if m_std:
                val = int(m_std.group(1)) * (-1 if m_std.group(2) == "-" else 1)
                total_formal_charge += val
            elif m_rev:
                sign_first_charge_lines.append(lineno)
                val = int(m_rev.group(2)) * (-1 if m_rev.group(1) == "-" else 1)
                total_formal_charge += val
            else:
                issues.append("PDB_MALFORMED_CHARGE_COLUMN")

    if overflow_lines:
        issues.append("PDB_FIXED_WIDTH_COLUMN_SHIFT")
    if missing_elem_lines:
        issues.append("PDB_MISSING_ELEMENT_COLUMN")
    if transmuted_metals:
        issues.append("PDB_ATOM_NAME_METAL_TRANSMUTATION")
    if sign_first_charge_lines:
        issues.append("PDB_SIGN_FIRST_CHARGE_HAZARD")
    if model_count >= 2 and models_with_altloc:
        issues.append("PDB_MULTIMODEL_ALTLOC_SHIFT_HAZARD")
    if expected_net_charge is not None and total_formal_charge != int(expected_net_charge):
        issues.append("PDB_NET_CHARGE_MISMATCH")
    if expected_element_counts is not None:
        exp_norm = Counter({k.strip().upper(): int(v) for k, v in expected_element_counts.items() if int(v) > 0})
        if observed_elements != exp_norm:
            issues.append("PDB_ELEMENT_STOICHIOMETRY_MISMATCH")

    dedup_issues = list(dict.fromkeys(issues))
    return report(
        dedup_issues,
        "Populate explicit IUPAC element symbols in PDB columns 77–78, write formal charges in "
        "standard digit-first format (e.g. '1-', '2+') in columns 79–80, strip secondary altlocs "
        "before multi-MODEL export, and prefer SDF V3000/mmCIF for ligands and multi-char chains.",
        total_formal_charge=total_formal_charge,
        observed_elements=dict(observed_elements),
        n_missing_element_lines=len(missing_elem_lines),
        n_sign_first_charge_lines=len(sign_first_charge_lines),
        n_overflow_lines=len(overflow_lines),
        transmuted_metals=transmuted_metals[:10],
        multimodel_altloc_hazard=bool(model_count >= 2 and models_with_altloc),
    )


def audit_mol_v3000_and_mol2_hygiene(
    text: str,
    *,
    fmt: str = "sdf",
    expected_net_charge: int | None = None,
    expected_element_counts: Mapping[str, int] | None = None,
    expected_chiral_centers: int | None = None,
) -> dict:
    """Audit SDF (V2000/V3000) and Tripos MOL2 records for V3000 CFG stereo erasure,
    unterminated V2000 coordinate concatenation, M CHG / partial-charge loss, and
    GAFF2/2-letter element transmutation (e.g. Cl->C, Br->B, ca->Ca, ho->Ho, os->Os).
    """
    kind = fmt.strip().lower()
    if kind not in {"sdf", "mol", "mol2"}:
        raise ValueError(f"Unsupported fmt={fmt!r}; expected 'sdf', 'mol', or 'mol2'")

    issues: list[str] = []
    observed_elements: Counter[str] = Counter()
    net_charge_float = 0.0
    chiral_cfg_valid = 0
    invalid_v3000_cfg: list[tuple[int, int]] = []
    concat_coord_lines: list[int] = []
    gaff_metal_hazards: list[tuple[int, str]] = []

    lines = text.splitlines()
    if kind in {"sdf", "mol"}:
        is_v3000 = any("V3000" in ln for ln in lines[:10])
        in_v3000_atom = False
        has_m_chg = False
        atom_block_end = 0
        if not is_v3000 and len(lines) >= 4 and lines[3].rstrip().endswith("V2000"):
            try:
                n_atoms = int(lines[3][:3])
                atom_block_end = 4 + n_atoms
            except ValueError:
                issues.append("V2000_MALFORMED_COUNTS")

        for lineno, raw in enumerate(lines, 1):
            s = raw.strip()
            if is_v3000:
                if s.upper().startswith("M  V30 BEGIN ATOM"):
                    in_v3000_atom = True
                    continue
                if s.upper().startswith("M  V30 END ATOM"):
                    in_v3000_atom = False
                    continue
                if in_v3000_atom and s.upper().startswith("M  V30 "):
                    tokens = s[7:].split()
                    if len(tokens) >= 5:
                        elem = tokens[1].upper()
                        observed_elements[elem] += 1
                        for tok in tokens[5:]:
                            up = tok.upper()
                            if up.startswith("CFG="):
                                cfg_val = int(up.split("=", 1)[1])
                                # V3000 valid tetrahedral parity CFG values are 1, 2, 3 (OpenBabel bug writes 4 or 6!)
                                if cfg_val in {1, 2, 3}:
                                    if cfg_val in {1, 2}:
                                        chiral_cfg_valid += 1
                                else:
                                    invalid_v3000_cfg.append((lineno, cfg_val))
                            elif up.startswith("CHG="):
                                net_charge_float += int(up.split("=", 1)[1])
            else:
                if 5 <= lineno <= atom_block_end:
                    # Check 10-col fixed-width coordinate separation in V2000
                    x_col, y_col, z_col = raw[0:10], raw[10:20], raw[20:30]
                    for col in (x_col, y_col, z_col):
                        if col.count(".") != 1 or (" " not in col and not col.startswith("-")):
                            if len(col.strip()) == 10 and "." not in col:
                                concat_coord_lines.append(lineno)
                    if x_col.strip() and y_col.strip() and not y_col.startswith(" ") and x_col[-1].isdigit():
                        concat_coord_lines.append(lineno)
                    elem = raw[31:34].strip().upper()
                    if elem:
                        observed_elements[elem] += 1
                    parity = raw[39:42].strip() if len(raw) >= 42 else "0"
                    if parity in {"1", "2"}:
                        chiral_cfg_valid += 1
                elif raw.startswith("M  CHG"):
                    has_m_chg = True
                    parts = raw.split()
                    n_entries = int(parts[2]) if len(parts) >= 3 else 0
                    for k in range(n_entries):
                        chg_idx = 4 + 2 * k
                        if chg_idx < len(parts):
                            net_charge_float += int(parts[chg_idx])

        if invalid_v3000_cfg:
            issues.append("V3000_INVALID_CFG_STEREO_ERASURE")
        if concat_coord_lines:
            issues.append("V2000_COORDINATE_COLUMN_CONCATENATION")
        if not is_v3000 and expected_net_charge not in (None, 0) and not has_m_chg:
            issues.append("V2000_MISSING_M_CHG_PROPERTY")
    else:
        # Tripos MOL2 audit
        section = ""
        for lineno, raw in enumerate(lines, 1):
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("@<TRIPOS>"):
                section = s.upper()
                continue
            if section == "@<TRIPOS>ATOM":
                parts = s.split()
                if len(parts) >= 6:
                    atype = parts[5]
                    base = atype.split(".", 1)[0]
                    # Check lowercase GAFF/GAFF2 atom types colliding with Lanthanide/Metal symbols (ca->Ca, ho->Ho, os->Os)
                    if base.islower() and base.upper() in {"CA", "HO", "OS", "CD", "CE", "HG", "FE", "CU", "PB", "SN"}:
                        gaff_metal_hazards.append((lineno, atype))
                        # True GAFF lowercase 'ca'/'ho'/'os' represent C/H/O
                        true_elem = base[0].upper()
                        observed_elements[true_elem] += 1
                    else:
                        up = base.upper()
                        if up in _IUPAC_ELEMENTS:
                            observed_elements[up] += 1
                        elif up[:1] in _IUPAC_ELEMENTS:
                            observed_elements[up[:1]] += 1
                    if len(parts) >= 9:
                        try:
                            net_charge_float += float(parts[8])
                        except ValueError:
                            issues.append("MOL2_MALFORMED_PARTIAL_CHARGE")
        if gaff_metal_hazards:
            issues.append("MOL2_GAFF_LOWERCASE_METAL_TRANSMUTATION_HAZARD")

    if expected_net_charge is not None and abs(net_charge_float - float(expected_net_charge)) > 0.05:
        issues.append("NET_CHARGE_CONSERVATION_BREACH")
    if expected_element_counts is not None:
        exp_norm = Counter({k.strip().upper(): int(v) for k, v in expected_element_counts.items() if int(v) > 0})
        if observed_elements != exp_norm:
            issues.append("ELEMENT_STOICHIOMETRY_TRUNCATION_OR_TRANSMUTATION")
    if expected_chiral_centers is not None and chiral_cfg_valid < int(expected_chiral_centers):
        issues.append("STEREO_CENTER_COUNT_DROP")

    dedup = list(dict.fromkeys(issues))
    return report(
        dedup,
        "Validate element stoichiometry, net charge (including M CHG / partial-charge sum), and "
        "V3000 CFG in {1, 2} against the canonical input molecular graph at every format seam.",
        fmt=kind,
        observed_elements=dict(observed_elements),
        net_charge=round(net_charge_float, 4),
        valid_chiral_tags=chiral_cfg_valid,
        invalid_v3000_cfg=invalid_v3000_cfg,
        gaff_metal_hazards=gaff_metal_hazards[:10],
    )


def audit_triclinic_box_and_gro_convention(
    box_vectors_or_gro9: Sequence[float] | Sequence[Sequence[float]],
    *,
    is_gro_9float_order: bool = False,
    expected_volume_A3: float | None = None,
    vol_rel_tol: float = 0.02,
) -> dict:
    """Audit periodic unit-cell matrices for GROMACS .gro diagonal-first transposition,
    inverted/negative determinant, and unreduced triclinic skew violating standard MIC preconditions.
    """
    arr = np.asarray(box_vectors_or_gro9, dtype=np.float64)
    if not np.isfinite(arr).all():
        raise ValueError("Box parameters must be finite")

    if arr.shape == (9,):
        if is_gro_9float_order:
            # GROMACS .gro 9-float order: v1(x) v2(y) v3(z) v1(y) v1(z) v2(x) v2(z) v3(x) v3(y)
            v1x, v2y, v3z, v1y, v1z, v2x, v2z, v3x, v3y = arr.tolist()
            mat = np.array([[v1x, v1y, v1z], [v2x, v2y, v2z], [v3x, v3y, v3z]], dtype=np.float64)
        else:
            # Linear row-major copy (simulates cpptraj NC-10 bug when fed .gro 9-floats!)
            mat = arr.reshape((3, 3))
    elif arr.shape == (3, 3):
        mat = arr.copy()
    else:
        raise ValueError(f"Expected (3, 3) matrix or (9,) vector, got shape {arr.shape}")

    det = float(np.linalg.det(mat))
    vol = abs(det)
    issues: list[str] = []

    if det <= 1e-8:
        issues.append("PERIODIC_BOX_NONPOSITIVE_DETERMINANT")
    # Standard GROMACS/OpenMM reduced triclinic lattice requirements:
    # a = (ax, 0, 0), b = (bx, by, 0), c = (cx, cy, cz) with ax,by,cz > 0 and |bx|<=0.5*ax, |cx|<=0.5*ax, |cy|<=0.5*by
    ax, ay, az = mat[0]
    bx, by, bz = mat[1]
    cx, cy, cz = mat[2]
    upper_tri_leak = abs(ay) > 1e-5 or abs(az) > 1e-5 or abs(bz) > 1e-5
    if upper_tri_leak:
        issues.append("PERIODIC_BOX_NOT_LOWER_TRIANGULAR")
    elif ax > 0 and by > 0 and cz > 0:
        if abs(bx) > 0.500001 * ax or abs(cx) > 0.500001 * ax or abs(cy) > 0.500001 * by:
            issues.append("UNREDUCED_TRICLINIC_BOX_MIC_HAZARD")

    if expected_volume_A3 is not None:
        if expected_volume_A3 <= 0:
            raise ValueError("expected_volume_A3 must be positive")
        rel_err = abs(vol - float(expected_volume_A3)) / float(expected_volume_A3)
        if rel_err > vol_rel_tol or det < 0:
            issues.append("PERIODIC_BOX_VOLUME_DISTORTION")

    return report(
        issues,
        "Parse GROMACS 9-float boxes in diagonal-first order (v1x, v2y, v3z, v1y, v1z, v2x, v2z, v3x, v3y), "
        "reduce triclinic lattice vectors before minimum-image calculations, and use 27-image fractional MIC.",
        determinant_A3=round(det, 4),
        volume_A3=round(vol, 4),
        upper_triangular_leak=upper_tri_leak,
    )


def audit_alchemical_fep_hygiene(
    lambda_schedule: Sequence[float],
    u_nk_matrix: Sequence[Sequence[float]],
    *,
    mapped_chiral_volume_pairs: Sequence[tuple[str, float, float]] | None = None,
    expected_core_torsions: int | None = None,
    observed_core_torsions: int | None = None,
) -> dict:
    """Audit RBFE/ABFE alchemical schedules, reduced potential u_nk matrices,
    chiral-preserving atom maps, and hybrid-topology core torsion retention.
    """
    lam = np.asarray(lambda_schedule, dtype=np.float64)
    unk = np.asarray(u_nk_matrix, dtype=np.float64)
    if lam.ndim != 1 or lam.size < 2:
        raise ValueError("lambda_schedule must be a 1D sequence with >= 2 states")
    if unk.ndim != 2 or unk.shape[1] != lam.size:
        raise ValueError("u_nk_matrix must have shape (n_samples, n_lambda_states)")

    issues: list[str] = []
    if not np.isfinite(lam).all() or (lam < -1e-9).any() or (lam > 1.0 + 1e-9).any():
        issues.append("ALCHEMICAL_LAMBDA_OUT_OF_RANGE")
    else:
        diffs = np.diff(lam)
        if (diffs <= 0).any():
            issues.append("ALCHEMICAL_LAMBDA_NON_MONOTONIC_OR_DUPLICATE")
        if abs(float(lam[0])) > 1e-6 or abs(float(lam[-1]) - 1.0) > 1e-6:
            issues.append("ALCHEMICAL_LAMBDA_ENDPOINTS_INCOMPLETE")

    if not np.isfinite(unk).all():
        issues.append("ALCHEMICAL_UNK_NONFINITE_VALUES")
    else:
        # Check neighbor state energy gaps for MBAR/BAR overlap collapse / FP32 exp(-du) underflow (> 85 kT)
        neighbor_gaps = np.min(np.abs(np.diff(unk, axis=1)), axis=0)
        if float(np.max(neighbor_gaps)) > 50.0:
            issues.append("ALCHEMICAL_PHASE_SPACE_OVERLAP_COLLAPSE")

    inverted_centers: list[str] = []
    if mapped_chiral_volume_pairs:
        for label, v_a, v_b in mapped_chiral_volume_pairs:
            if v_a * v_b < 0 or min(abs(v_a), abs(v_b)) < 0.05:
                inverted_centers.append(label)
        if inverted_centers:
            issues.append("ALCHEMICAL_ATOM_MAP_CHIRAL_INVERSION")

    if expected_core_torsions is not None and observed_core_torsions is not None:
        if int(observed_core_torsions) < int(expected_core_torsions):
            issues.append("HYBRID_TOPOLOGY_DUPLICATE_TORSION_DROP")

    return report(
        issues,
        "Enforce strictly monotonic lambda in [0, 1], finite FP64 u_nk matrices with neighbor overlap, "
        "3D signed-volume chiral sign conservation across mapped atoms, and multiset core torsion preservation.",
        n_states=int(lam.size),
        n_samples=int(unk.shape[0]),
        inverted_centers=inverted_centers,
        core_torsion_delta=(
            None
            if expected_core_torsions is None or observed_core_torsions is None
            else int(observed_core_torsions) - int(expected_core_torsions)
        ),
    )


def audit_batch_and_padding_invariance(
    solo_coords_or_energies: Mapping[str, Sequence[Sequence[float]] | float],
    batched_coords_or_energies: Mapping[str, Sequence[Sequence[float]] | float],
    *,
    max_coord_rmsd_A: float = 0.05,
    max_scalar_delta: float = 1e-3,
) -> dict:
    """Verify that evaluating molecules/complexes inside a padded or multi-item batch
    reproduces solo isolated evaluation within tight coordinate or energy tolerances.
    """
    if not solo_coords_or_energies:
        raise ValueError("solo_coords_or_energies must be non-empty")
    issues: list[str] = []
    drifted: dict[str, float] = {}
    missing = sorted(set(solo_coords_or_energies) - set(batched_coords_or_energies))
    if missing:
        issues.append("BATCH_OUTPUT_MISSING_ITEMS")

    for key in sorted(set(solo_coords_or_energies) & set(batched_coords_or_energies)):
        a_raw = solo_coords_or_energies[key]
        b_raw = batched_coords_or_energies[key]
        a = np.asarray(a_raw, dtype=np.float64)
        b = np.asarray(b_raw, dtype=np.float64)
        if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
            issues.append("BATCH_SHAPE_OR_FINITE_MISMATCH")
            continue
        if a.ndim == 0:
            delta = abs(float(a) - float(b))
            if delta > max_scalar_delta:
                drifted[key] = delta
        elif a.ndim == 2 and a.shape[1] == 3:
            rmsd = float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))
            if rmsd > max_coord_rmsd_A:
                drifted[key] = rmsd
        else:
            delta = float(np.max(np.abs(a - b)))
            if delta > max_scalar_delta:
                drifted[key] = delta

    if drifted:
        issues.append("BATCH_ORDER_OR_PADDING_CONTAMINATION")

    return report(
        list(dict.fromkeys(issues)),
        "Isolate per-input RNG seeds, zero out padded token/atom attention and force masks, "
        "or run single-item execution when batch-order invariance fails.",
        n_compared=len(solo_coords_or_energies),
        n_drifted=len(drifted),
        drifted_items=drifted,
    )


def audit_benchmark_dataset_hygiene(
    smiles_label_rows: Sequence[tuple[str, int | str]] | None = None,
    *,
    graph_2d_vs_3d_isomorphic_flags: Sequence[tuple[str, bool]] | None = None,
    receptor_backbone_c_to_next_n_distances_A: Sequence[tuple[str, float]] | None = None,
    disulfide_sg_distances_A: Sequence[tuple[str, float]] | None = None,
) -> dict:
    """Audit public screening/FEP benchmarks for conflicting activity labels on identical canonical
    structures, 2D-label vs 3D-coordinate regioisomer mismatches, and reversed/torn receptor chains.
    """
    issues: list[str] = []
    contradictions: list[str] = []
    duplicates = 0

    if smiles_label_rows:
        by_smi: dict[str, set[str]] = defaultdict(set)
        counts: Counter[str] = Counter()
        for smi, lbl in smiles_label_rows:
            key = smi.strip()
            counts[key] += 1
            by_smi[key].add(str(lbl).strip().lower())
        duplicates = sum(c - 1 for c in counts.values() if c > 1)
        contradictions = sorted(k for k, v in by_smi.items() if len(v) > 1)
        if contradictions:
            issues.append("BENCHMARK_CONTRADICTORY_ACTIVITY_LABELS")

    non_isomorphic: list[str] = []
    if graph_2d_vs_3d_isomorphic_flags:
        non_isomorphic = [rec_id for rec_id, ok in graph_2d_vs_3d_isomorphic_flags if not ok]
        if non_isomorphic:
            issues.append("BENCHMARK_2D_3D_CONSTITUTIONAL_MISMATCH")

    torn_peptide_bonds: list[tuple[str, float]] = []
    if receptor_backbone_c_to_next_n_distances_A:
        for res_pair, dist in receptor_backbone_c_to_next_n_distances_A:
            if not math.isfinite(dist) or dist > 2.0 or dist < 0.9:
                torn_peptide_bonds.append((res_pair, float(dist)))
        if torn_peptide_bonds:
            issues.append("BENCHMARK_RECEPTOR_SEQUENCE_REVERSAL_OR_TEAR")

    torn_disulfides: list[tuple[str, float]] = []
    if disulfide_sg_distances_A:
        for pair_id, dist in disulfide_sg_distances_A:
            if not math.isfinite(dist) or dist > 2.5 or dist < 1.5:
                torn_disulfides.append((pair_id, float(dist)))
        if torn_disulfides:
            issues.append("BENCHMARK_RECEPTOR_DISULFIDE_TEAR")

    return report(
        issues,
        "Deduplicate canonical isomeric SMILES and quarantine conflicting active/inactive rows, "
        "verify strict heavy-atom graph isomorphism between 2D annotations and 3D coordinates, "
        "and check consecutive peptide C–N (1.33 A) and disulfide SG–SG (2.05 A) bond lengths on prepared receptors.",
        n_duplicates=duplicates,
        n_contradictions=len(contradictions),
        contradictory_smiles=contradictions[:10],
        n_2d_3d_mismatches=len(non_isomorphic),
        mismatched_3d_ids=non_isomorphic[:10],
        torn_peptide_bonds=torn_peptide_bonds,
        torn_disulfides=torn_disulfides,
    )


def audit_tautomer_and_canonical_rank_invariance(
    input_connectivity_key: str,
    output_connectivity_key: str,
    *,
    canonical_ranks: Sequence[int] | None = None,
    applied_renumber_order: Sequence[int] | None = None,
    expected_icodes: Sequence[str] | None = None,
    observed_icodes: Sequence[str] | None = None,
) -> dict:
    """Audit constitutional connectivity invariance across tautomerizers (e.g. MolScrub ketol->aldol),
    proper argsort inversion of RDKit CanonicalRankAtoms (DeepChem/ODDT sigma^2 bug),
    and PDB insertion-code retention (PLIP/ODDT iCode->0 bug).
    """
    issues: list[str] = []
    if input_connectivity_key.strip() != output_connectivity_key.strip():
        issues.append("TAUTOMER_CONSTITUTIONAL_CONNECTIVITY_MUTATION")

    expected_order: list[int] | None = None
    if canonical_ranks is not None and applied_renumber_order is not None:
        ranks = [int(x) for x in canonical_ranks]
        applied = [int(x) for x in applied_renumber_order]
        if len(ranks) != len(applied) or set(ranks) != set(range(len(ranks))):
            issues.append("INVALID_CANONICAL_RANK_VECTOR")
        else:
            # RenumberAtoms requires new_idx -> old_idx = argsort(ranks) (inverse permutation sigma^-1)
            expected_order = [int(i) for i in np.argsort(ranks)]
            if applied != expected_order:
                issues.append("UNINVERTED_CANONICAL_RANK_PERMUTATION")

    if expected_icodes is not None and observed_icodes is not None:
        if list(expected_icodes) != list(observed_icodes):
            issues.append("INSERTION_CODE_COLLAPSE_OR_LOSS")

    return report(
        issues,
        "Verify InChI connectivity-layer invariance after tautomer enumeration, invert "
        "CanonicalRankAtoms via np.argsort before RenumberAtoms, and preserve PDB col 27 iCodes.",
        connectivity_preserved=(input_connectivity_key.strip() == output_connectivity_key.strip()),
        expected_renumber_order=expected_order,
    )


def audit_metric_and_rmsd_invariant_math(
    *,
    coord_diff_matrix: Sequence[Sequence[float]] | None = None,
    reported_rmsd_A: float | None = None,
    l2_electrostatic_ref: float | None = None,
    reported_electrostatic: float | None = None,
    rotated_electrostatic: float | None = None,
    y_true_shape: tuple[int, ...] | None = None,
    y_pred_shape: tuple[int, ...] | None = None,
    missing_label_weights_present: bool = False,
    sample_weights_enabled: bool = True,
) -> dict:
    """Audit SBDD & ML evaluation metrics for 3N-vs-N sqrt(3) RMSD underestimation (PoseCheck),
    L1-vs-L2 rotational non-invariance (ODDT BINANA), 2D one-hot flatten-zip truncation (DeepChem BEDROC),
    and discarded zero-masked missing-label weights (DeepChem Evaluator).
    """
    issues: list[str] = []
    true_rmsd: float | None = None
    if coord_diff_matrix is not None and reported_rmsd_A is not None:
        diff = np.asarray(coord_diff_matrix, dtype=np.float64)
        if diff.ndim != 2 or diff.shape[1] != 3:
            raise ValueError("coord_diff_matrix must have shape (N, 3)")
        true_rmsd = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=-1))))
        if not math.isfinite(reported_rmsd_A) or abs(float(reported_rmsd_A) - true_rmsd) > 1e-3:
            issues.append("RMSD_3N_SQRT3_OR_TOPOLOGY_CORRUPTION")

    if l2_electrostatic_ref is not None and reported_electrostatic is not None:
        if abs(float(reported_electrostatic) - float(l2_electrostatic_ref)) > 1e-2 * max(1.0, abs(float(l2_electrostatic_ref))):
            issues.append("ELECTROSTATIC_L1_NORM_CORRUPTION")
    if reported_electrostatic is not None and rotated_electrostatic is not None:
        if abs(float(rotated_electrostatic) - float(reported_electrostatic)) > 1e-2 * max(1.0, abs(float(reported_electrostatic))):
            issues.append("SO3_ROTATIONAL_INVARIANCE_BREACH")

    if y_true_shape is not None and y_pred_shape is not None:
        if len(y_true_shape) == 2 and y_true_shape[1] == 2 and len(y_pred_shape) == 1:
            issues.append("ONE_HOT_FLATTEN_ZIP_TRUNCATION_HAZARD")

    if missing_label_weights_present and not sample_weights_enabled:
        issues.append("ZERO_WEIGHT_MISSING_LABELS_EVALUATED_AS_TRUE_NEGATIVES")

    return report(
        issues,
        "Sum squared coordinate deltas over axis=-1 before averaging over N atoms, parenthesize "
        "L2 Euclidean norms before sqrt, slice positive-class column before zipping one-hot labels, "
        "and mask w==0 missing bioassay entries during evaluation.",
        true_rmsd_A=None if true_rmsd is None else round(true_rmsd, 6),
        reported_rmsd_A=reported_rmsd_A,
    )


def audit_ensemble_and_multiwindow_isolation(
    *,
    n_models: int = 1,
    pooled_across_models: bool = False,
    n_lambda_windows_in: int = 1,
    n_lambda_windows_out: int = 1,
    batch_or_tied_masks_isolated: bool = True,
) -> dict:
    """Audit multi-model SASA isolation (Bio.PDB ShrakeRupley), multi-window alchemical
    timestamp deduplication (alchemlyb decorrelate_u_nk), and batch/tied mask loop isolation (ProteinMPNN).
    """
    issues: list[str] = []
    if int(n_models) > 1 and pooled_across_models:
        issues.append("MULTIMODEL_SUPERPOSITION_OCCLUSION_COLLAPSE")
    if int(n_lambda_windows_out) < int(n_lambda_windows_in):
        issues.append("MULTIWINDOW_TIMESTAMP_DEDUP_WINDOW_WIPEOUT")
    if not batch_or_tied_masks_isolated:
        issues.append("LEAKED_LOOP_VARIABLE_MASK_OVERWRITE")

    return report(
        issues,
        "Evaluate SASA independently per NMR/ensemble Model, group alchemical DataFrames by all "
        "lambda index levels before time deduplication, and scope loop variables per item/chain.",
        n_models=int(n_models),
        n_lambda_windows_in=int(n_lambda_windows_in),
        n_lambda_windows_out=int(n_lambda_windows_out),
    )


def audit_numerical_estimator_and_qcp_stability(
    *,
    bar_work_forward_kT: Sequence[float] | None = None,
    reported_bar_df_kT: float | None = None,
    reported_bar_ddf_kT: float | None = None,
    bisection_break_on_zero_iterate: bool = False,
    qcp_quad_residual_s: float | None = None,
    qcp_norm_bound: float = 100.0,
    reported_qcp_rmsd_A: float | None = None,
) -> dict:
    """Audit BAR log-Fermi overflow/NaN zeroing and bisection zero-iterate exit (pymbar),
    plus QCP quartic float64 machine-epsilon negative residual NaN (spyrmsd).
    """
    issues: list[str] = []
    if bar_work_forward_kT is not None:
        w = np.asarray(bar_work_forward_kT, dtype=np.float64)
        has_extreme_clash = bool(np.isinf(w).any() or (w > 709.0).any())
        if reported_bar_ddf_kT is not None and not math.isfinite(reported_bar_ddf_kT):
            issues.append("BAR_UNCERTAINTY_EXP_UNDERFLOW_NAN")
        if has_extreme_clash and reported_bar_df_kT == 0.0 and reported_bar_ddf_kT == 0.0:
            issues.append("BAR_INF_CLASH_SILENT_ZERO_RETURN")

    if bisection_break_on_zero_iterate:
        issues.append("BISECTION_ZERO_ITERATE_PREMATURE_EXIT")

    if qcp_quad_residual_s is not None and reported_qcp_rmsd_A is not None:
        if qcp_quad_residual_s <= 1e-11 * max(1.0, float(qcp_norm_bound)) and not math.isfinite(reported_qcp_rmsd_A):
            issues.append("QCP_FLOAT64_RESIDUAL_SQRT_NAN")

    return report(
        issues,
        "Evaluate BAR Fermi weights via -np.logaddexp(0.0, arg), test residual FNew == 0.0 "
        "rather than iterate DeltaF == 0.0 in bisection, and clamp QCP residuals s <= eps*(Ga+Gb) to 0.0.",
    )


# ==============================================================================
# 11. Generalized Cross-Tool Atlas Invariant Probes (Round 7 Completeness Guards)
# ==============================================================================
def audit_so3_and_mirror_invariance(
    eval_fn: Any,
    coords: np.ndarray,
    *,
    check_mirror: bool = False,
    mirror_must_differ: bool = False,
    n_rotations: int = 8,
    tol: float = 1e-4,
    translation_scale: float = 25.0,
    seed: int = 20261231,
) -> dict[str, Any]:
    """Generalizable C4/C5 (M11, M15, M16) 3D SO(3) rigid-rotation & O(3) mirror probe.

    Applies Haar-random proper rotations (det(R) = +1) + translations to 3D coordinates
    (N, 3) and verifies scalar invariance of ``eval_fn(coords_rt)`` (catching axis-locked
    SASA/Voronoi druggability swings such as fpocket NC-427, signed-projection flatness
    errors such as PoseBusters, Manhattan-distance Coulomb shifts in ODDT, and QCP self-
    rotation NaNs in spyrmsd). Optionally tests improper mirror reflection (det(R) = -1)
    to catch chirality-blind evaluators (PoseBusters mol mode, Foldseek 3Di/lDDT NC-434,
    mkdssp D-helix annotation NC-432).
    """
    issues: list[str] = []
    pts = np.asarray(coords, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError("coords must have shape (N, 3)")

    rng = np.random.default_rng(seed)
    base_val = float(eval_fn(pts.copy()))
    if not math.isfinite(base_val):
        issues.append("BASELINE_NON_FINITE_SCORE")

    rot_vals: list[float] = []
    nan_rotations = 0
    for _ in range(max(1, int(n_rotations))):
        q = rng.normal(size=4)
        q /= np.linalg.norm(q)
        w, x, y, z = q
        rot = np.array([
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ], dtype=np.float64)
        shift = rng.uniform(-translation_scale, translation_scale, size=(1, 3))
        val = float(eval_fn(pts @ rot.T + shift))
        if not math.isfinite(val):
            nan_rotations += 1
        else:
            rot_vals.append(val)

    if nan_rotations > 0:
        issues.append(f"SO3_RIGID_ROTATION_NAN:{nan_rotations}/{n_rotations}")

    max_spread = (max(rot_vals) - min(rot_vals)) if len(rot_vals) >= 2 else 0.0
    max_dev = max((abs(v - base_val) for v in rot_vals), default=0.0) if math.isfinite(base_val) else 0.0
    if max(max_spread, max_dev) > tol:
        issues.append(f"SO3_ROTATION_NON_INVARIANT:max_dev={max(max_spread, max_dev):.6g}>tol={tol:.6g}")

    mirror_val: float | None = None
    if check_mirror:
        pts_mirror = pts.copy()
        pts_mirror[:, 0] = -pts_mirror[:, 0]
        mirror_val = float(eval_fn(pts_mirror))
        if mirror_must_differ and math.isfinite(base_val) and math.isfinite(mirror_val):
            if abs(mirror_val - base_val) <= tol:
                issues.append("MIRROR_ENANTIOMER_BLINDNESS_DETECTED")

    return report(
        issues,
        "Enforce proper SE(3)/SO(3) invariance (dense spherical quadrature / Euclidean norms / clamped QCP) "
        "and include signed chiral pseudoscalars when scoring chiral biomolecules or ligands.",
        baseline_value=base_val,
        max_so3_deviation=float(max(max_spread, max_dev)),
        nan_rotations=nan_rotations,
        mirror_value=mirror_val,
    )


def audit_sequential_state_isolation(
    make_runner: Any,
    input_a: Any,
    input_b: Any,
    *,
    snapshot_fn: Any | None = None,
    tol: float = 1e-6,
) -> dict[str, Any]:
    """Generalizable C3 (M08) stateful instance-reuse & caller-immutability probe.

    Compares ``runner = make_runner(); runner(input_a); out_reused = runner(input_b)``
    against a freshly instantiated ``make_runner()(input_b_fresh)`` and optionally verifies
    that ``snapshot_fn(input_b)`` is not mutated in-place (catching stateful charge/ghost/
    force-field/template cache carryover across AIMNet2ASE, simple-dftd3 NC-416, OpenBabel
    OBForceField NC-437, openmmforcefields NC-445, PoseCheck @lru_cache NC-443, DFT-D4
    params_tweaks.pop NC-422, Datamol NC-439, and RDKit Crippen cache NC-389).
    """
    import copy

    issues: list[str] = []
    b_for_fresh = copy.deepcopy(input_b)
    b_for_reused = copy.deepcopy(input_b)
    snap_before = snapshot_fn(b_for_reused) if snapshot_fn is not None else None

    fresh_runner = make_runner()
    out_fresh = np.asarray(fresh_runner(b_for_fresh), dtype=np.float64)

    shared_runner = make_runner()
    _ = shared_runner(copy.deepcopy(input_a))
    out_reused = np.asarray(shared_runner(b_for_reused), dtype=np.float64)

    snap_after = snapshot_fn(b_for_reused) if snapshot_fn is not None else None
    if snapshot_fn is not None and snap_before != snap_after:
        issues.append("IN_PLACE_CALLER_INPUT_MUTATION")

    if out_fresh.shape != out_reused.shape:
        issues.append(f"STATE_CARRYOVER_SHAPE_DRIFT:{out_reused.shape}!={out_fresh.shape}")
        max_diff = float("inf")
    else:
        max_diff = float(np.max(np.abs(out_reused - out_fresh))) if out_fresh.size else 0.0
        if not np.all(np.isfinite(out_reused)) or max_diff > tol:
            issues.append(f"STATE_CARRYOVER_OUTPUT_DRIFT:max_diff={max_diff:.6g}")

    return report(
        issues,
        "Instantiate stateless per-molecule evaluators (or include full parameter/charge/mtime digests in cache keys) "
        "and clone caller objects before mutating properties or conformers.",
        max_state_drift=max_diff,
        caller_mutated=(snap_before != snap_after) if snapshot_fn is not None else False,
    )


def audit_explicit_h_and_protide_context(
    *,
    has_phosphoramidate_motif: bool = False,
    assigned_phosphoramidate_charge: int = 0,
    implicit_h_filter_pass: bool | None = None,
    explicit_h_filter_pass: bool | None = None,
    cached_logp_include_hs_false: float | None = None,
    subsequent_default_logp: float | None = None,
    fresh_default_logp: float | None = None,
    tol: float = 1e-4,
) -> dict[str, Any]:
    """Generalizable C1/C2/C3 (M02, M06, M08) protonation, explicit-H & descriptor-cache guard.

    Detects: (1) pH 7.4 false protonation of non-basic phosphoramidate/ProTide ``-NH-P(=O)``
    linkers into ``-[NH2+]-P(=O)`` cations (Dimorphite-DL NC-435 on Sofosbuvir/Remdesivir);
    (2) implicit-H vs explicit-H 3D docked-SDF filter/descriptor inversion (Medchem
    ComplexityFilter NC-442); and (3) ``includeHs=False`` LogP property-cache poisoning on
    explicit-H molecules (RDKit NC-389).
    """
    issues: list[str] = []
    if has_phosphoramidate_motif and assigned_phosphoramidate_charge > 0:
        issues.append(f"PHOSPHORAMIDATE_FALSE_CATION_AT_PH74:+{assigned_phosphoramidate_charge}e")
    if (
        implicit_h_filter_pass is not None
        and explicit_h_filter_pass is not None
        and bool(implicit_h_filter_pass) != bool(explicit_h_filter_pass)
    ):
        issues.append("EXPLICIT_H_VS_IMPLICIT_H_FILTER_DISCREPANCY")
    if (
        subsequent_default_logp is not None
        and fresh_default_logp is not None
        and abs(float(subsequent_default_logp) - float(fresh_default_logp)) > tol
    ):
        issues.append(
            f"DESCRIPTOR_INCLUDE_HS_CACHE_COLLISION:"
            f"delta={abs(float(subsequent_default_logp) - float(fresh_default_logp)):.4f}"
        )
    return report(
        issues,
        "Exclude -NH-[P,S](=O) phosphoramidates from aliphatic amine protonation SMARTS, call Chem.RemoveHs() "
        "before evaluating heavy-atom calibrated filters, and key cached Mol descriptors on includeHs.",
        cached_logp_include_hs_false=cached_logp_include_hs_false,
    )


