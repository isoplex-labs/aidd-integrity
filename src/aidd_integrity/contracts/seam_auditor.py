"""P2 information-conservation checks across chemical and structural formats."""

from __future__ import annotations

import io
import re
from collections import defaultdict
from typing import Sequence

from ._report import report

_CANONICAL_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

_RESIDUE_ALIASES = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS", "CYSH": "CYS",
    "ASH": "ASP", "ASPP": "ASP",
    "GLH": "GLU", "GLUP": "GLU",
    "LYN": "LYS", "LSN": "LYS",
    "ARN": "ARG",
}

_RES_ID_RE = re.compile(r"([+-]?\d+)([A-Za-z]?)")


def _normalize_residue_name(resname: str) -> str:
    upper = resname.strip().upper()
    if upper in _RESIDUE_ALIASES:
        return _RESIDUE_ALIASES[upper]
    if len(upper) == 4 and upper[0] in ("N", "C"):
        core = upper[1:]
        if core in _RESIDUE_ALIASES:
            return _RESIDUE_ALIASES[core]
        if core in _CANONICAL_AA:
            return core
    return upper


def audit_smiles_order_chirality(smiles_list: list[str]) -> dict:
    """Compare equivalent drawings in canonical atom order, retaining input-local tags."""
    if len(smiles_list) < 2:
        raise ValueError("Provide at least two SMILES for an order comparison")
    try:
        from rdkit import Chem
    except ImportError as exc:
        return report(
            ["RDKIT_UNAVAILABLE"],
            "Install aidd-integrity[chem] to compare SMILES.",
            status="ERROR",
            error=f"RDKit unavailable: {exc}",
        )

    observations = []
    for row, smiles in enumerate(smiles_list, 1):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid SMILES at entry {row}")
        ranks = Chem.CanonicalRankAtoms(mol)
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        # Local atom numbers change with traversal. Align by canonical rank before comparing.
        cip = {str(ranks[i]): label for i, label in centers}
        bond_stereo = {}
        for bond in mol.GetBonds():
            st = str(bond.GetStereo())
            if st not in {"STEREONONE", "STEREOANY"}:
                a, b = sorted((ranks[bond.GetBeginAtomIdx()], ranks[bond.GetEndAtomIdx()]))
                bond_stereo[f"{a}-{b}"] = st
        tags = {
            str(ranks[i]): str(mol.GetAtomWithIdx(i).GetChiralTag()).removeprefix("CHI_TETRAHEDRAL_")
            for i, _ in centers
        }
        observations.append(
            {
                "canonical_smiles": Chem.MolToSmiles(mol),
                "cip": cip,
                "bond_stereo": bond_stereo,
                "tags": tags,
            }
        )

    first = observations[0]
    equivalent = all(o["canonical_smiles"] == first["canonical_smiles"] for o in observations)
    same_cip = all(
        o["cip"] == first["cip"] and o["bond_stereo"] == first["bond_stereo"]
        for o in observations
    )
    flips = []
    if equivalent and same_cip:
        flips = sorted(
            int(k)
            for k in first["tags"]
            if {o["tags"][k] for o in observations} == {"CW", "CCW"}
        )
    issues = []
    if not equivalent:
        issues.append("SMILES_IDENTITY_MISMATCH")
    if not same_cip:
        issues.append("CIP_MISMATCH")
    if flips:
        issues.append("ORDER_DEPENDENT_CHIRAL_TAG")
    return report(
        issues,
        "Verify isomeric identity. Canonical isomeric SMILES (without reorder_atoms) removes "
        "within-isomer traversal variance, whereas cross-series stereochemical consistency in "
        "permutation-invariant MPNNs requires explicit IUPAC CIP (R/S) atom featurization.",
        equivalent=equivalent,
        cip_preserved=same_cip,
        chiral_tag_flip=bool(flips),
        flipped_centers=flips,
        observations=observations,
    )


def _v2000_fields(lines: list[str]) -> tuple[int, list[dict], list[dict]]:
    """Locate V2000 explicit valences (1..14) and zero-valence markers (15) per MDL CTfile spec."""
    start = records = 0
    overrides: list[dict] = []
    zero_valences: list[dict] = []
    for end in range(len(lines) + 1):
        if end < len(lines) and lines[end].rstrip() != "$$$$":
            continue
        if end == len(lines) and not any(line.strip() for line in lines[start:end]):
            break
        counts = start + 3
        if counts >= end or not lines[counts].rstrip().endswith("V2000"):
            raise ValueError(f"Expected V2000 counts on line {counts + 1}")
        records += 1
        n_atoms, n_bonds = int(lines[counts][:3]), int(lines[counts][3:6])
        if n_atoms < 0 or n_bonds < 0 or counts + n_atoms + n_bonds >= end:
            raise ValueError(f"Invalid or truncated V2000 blocks in record {records}")
        prop_start = counts + 1 + n_atoms + n_bonds
        if not any(lines[j].rstrip("\r\n").rstrip() == "M  END" for j in range(prop_start, end)):
            raise ValueError(f"Missing 'M  END' terminator in V2000 record {records}")
        for atom in range(1, n_atoms + 1):
            idx = counts + atom
            body = lines[idx].rstrip("\r\n")
            if len(body) < 34 or not body[31:34].strip():
                raise ValueError(f"Malformed V2000 atom on line {idx + 1}")
            field = body[48:51].strip()
            if field:
                if not (field.isascii() and field.isdecimal()):
                    raise ValueError(f"Malformed V2000 atom valence on line {idx + 1}")
                valence = int(field)
            else:
                valence = 0
            if valence > 15:
                raise ValueError(f"Invalid V2000 valence {valence} (> 15) on line {idx + 1}")
            if valence == 15:
                zero_valences.append({"record": records, "atom": atom, "line": idx + 1, "valence": 15})
            elif valence > 0:
                overrides.append({"record": records, "atom": atom, "line": idx + 1, "valence": valence})
        start = end + 1
    if not records:
        raise ValueError("No V2000 records found")
    return records, overrides, zero_valences


def audit_sdf_v2000_valence_hygiene(
    sdf_text: str, *, flag_zero_valence: bool = False
) -> dict:
    """Report nonzero V2000 valence columns 49-51.

    Per the MDL CTfile V2000 specification, ``0`` denotes default valence, ``1..14`` denote
    explicit valence overrides, and ``15`` denotes intentional explicit zero valence (e.g.,
    bare ``[C]`` or isolated metal ions ``[Zn+2]``, ``[Mg+2]``, ``[Fe]``). By default,
    ``vvv == 15`` is preserved and reported separately under ``zero_valence_atoms``.
    """
    records, overrides, zero_valences = _v2000_fields(io.StringIO(sdf_text, newline="").readlines())
    flagged = overrides + (zero_valences if flag_zero_valence else [])
    return report(
        ["V2000_VALENCE_OVERRIDE"] if flagged else [],
        "Prefer template-verified Meeko SDF export; verify chemical identity against the "
        "template before resetting V2000 explicit valences (1..14) to zero, and preserve "
        "valid zero-valence markers (vvv=15).",
        n_records=records,
        n_overrides=len(flagged),
        overrides=flagged,
        n_zero_valence=len(zero_valences),
        zero_valence_atoms=zero_valences,
    )


def sanitize_v2000_valence(
    sdf_text: str, *, clear_zero_valence: bool = False
) -> str:
    """Clear V2000 explicit valence columns (1..14) while preserving line endings and vvv=15 by default."""
    lines = io.StringIO(sdf_text, newline="").readlines()
    _, overrides, zero_valences = _v2000_fields(lines)
    targets = overrides + (zero_valences if clear_zero_valence else [])
    for item in targets:
        idx = item["line"] - 1
        raw = lines[idx]
        body = raw.rstrip("\r\n")
        eol = raw[len(body):]
        lines[idx] = body[:48] + "  0" + body[51:] + eol
    return "".join(lines)


def _parse_res_id(res_id: int | str | None) -> tuple[int, str] | None:
    if res_id is None or isinstance(res_id, bool):
        return None
    if isinstance(res_id, int):
        return res_id, ""
    if isinstance(res_id, str):
        tok = res_id.strip()
        if tok in {"", ".", "?"}:
            return None
        match = _RES_ID_RE.fullmatch(tok)
        if match:
            return int(match[1]), match[2].upper()
        return None
    raise TypeError(f"Unsupported residue identifier type: {type(res_id).__name__}")


def audit_cif_vs_pdb_residue_indexing(
    pdb_residues: Sequence[tuple[str, int | str | None]],
    cif_auth_residues: Sequence[tuple[str, int | str | None]],
    cif_label_residues: Sequence[tuple[str, int | str | None]],
    requested_contig: tuple[str, int, int],
) -> dict:
    """Resolve one inclusive selection back to author IDs using row-aligned CIF columns.

    Supports integer residue numbers, PDB insertion codes (e.g., ``("L", "1A")``), and
    mmCIF non-polymer placeholders (``"."``, ``"?"``, ``None``).
    """
    chain, start, end = requested_contig
    if (
        not isinstance(chain, str)
        or not chain.strip()
        or isinstance(start, bool)
        or isinstance(end, bool)
        or not isinstance(start, int)
        or not isinstance(end, int)
        or end < start
    ):
        raise ValueError("Supply a chain and an inclusive integer contig in increasing order")
    if len(cif_auth_residues) != len(cif_label_residues):
        raise ValueError("CIF author and label columns must be row-aligned")

    def selected(residue: tuple[str, int | str | None]) -> bool:
        if residue[0] != chain:
            return False
        parsed = _parse_res_id(residue[1])
        return parsed is not None and start <= parsed[0] <= end

    pdb = [r for r in pdb_residues if selected(r)]
    pairs = list(zip(cif_auth_residues, cif_label_residues, strict=True))
    auth = [a for a, _ in pairs if selected(a)]
    by_label = [a for a, label in pairs if selected(label)]
    labels = [label for a, label in pairs if selected(a)]

    parsed_pdb = [_parse_res_id(r[1]) for r in pdb]
    has_icodes = any(p is not None and p[1] != "" for p in parsed_pdb)
    if not has_icodes:
        complete = (
            len(parsed_pdb) == end - start + 1
            and all(p is not None and p[0] == start + i for i, p in enumerate(parsed_pdb))
        )
    else:
        nums = [p[0] for p in parsed_pdb if p is not None]
        complete = (
            len(set(parsed_pdb)) == len(parsed_pdb)
            and nums == sorted(nums)
            and set(nums) == set(range(start, end + 1))
        )

    issues = []
    if not complete or auth != pdb:
        issues.append("INCOMPLETE_OR_AMBIGUOUS_AUTHOR_CONTIG")
    if by_label != pdb or labels != auth:
        issues.append("CIF_LABEL_CONTIG_DIVERGENCE")
    return report(
        issues,
        "Map author to label chain and residue IDs explicitly (preserving insertion codes and "
        "assembly/transformation IDs). Check the selected residues before using a contig in another format.",
        pdb_selection=pdb,
        cif_auth_selection=auth,
        cif_label_as_auth=by_label,
        mapped_label_ids=labels,
        divergent=bool(issues),
    )


def _logical_gromacs_lines(top_text: str) -> list[tuple[int, str]]:
    """Strip inline ';' comments and join backslash-continued GROMACS topology lines."""
    logical: list[tuple[int, str]] = []
    buf: list[str] = []
    start_line = 0
    for number, raw in enumerate(top_text.splitlines(), 1):
        code = raw.partition(";")[0].strip()
        if not code:
            if buf:
                logical.append((start_line, " ".join(buf).strip()))
                buf = []
            continue
        if not buf:
            start_line = number
        if code.endswith("\\"):
            part = code[:-1].rstrip()
            if part:
                buf.append(part)
        else:
            buf.append(code)
            logical.append((start_line, " ".join(buf).strip()))
            buf = []
    if buf:
        logical.append((start_line, " ".join(buf).strip()))
    return logical


def audit_gromacs_topology_cmap(
    top_text: str,
    *,
    force_field: str = "ff19sb",
) -> dict:
    """Check the central residue behind each five-atom CMAP key in a flattened topology.

    Handles backslash line continuations, flags unresolved ``#include`` and ``#ifdef``/``#ifndef``
    preprocessor blocks without merging conditional branches, normalizes canonical protonation
    and disulfide aliases (``HID/HIE/HIP->HIS``, ``CYX/CYM->CYS``, ``ASH->ASP``, ``GLH->GLU``,
    ``LYN->LYS``), and enforces force-field-appropriate residue-collision rules:
      - ``"ff19sb"`` (default): distinct canonical amino acids must not share a 5-atom CMAP key.
      - ``"charmm36"``: non-GLY/PRO residues legitimately share ``C NH1 CT1 C NH1``; only GLY/PRO
        collisions with other residue families are flagged.
      - ``"generic"``: checks duplicate keys, unresolved terms, and unresolved preprocessor directives
        without assuming residue-specific CMAP grids.
    """
    ff = force_field.strip().lower()
    if ff not in {"ff19sb", "charmm36", "generic"}:
        raise ValueError(f"Unsupported force_field={force_field!r}; expected 'ff19sb', 'charmm36', or 'generic'")

    grids: dict[tuple[str, ...], int] = defaultdict(int)
    terms = []
    atoms: dict[int, tuple[str, str]] = {}
    includes = 0
    preprocessors = 0
    pp_depth = 0
    section = None
    for number, line in _logical_gromacs_lines(top_text):
        if re.match(r"^#\s*include\b", line):
            includes += 1
            continue
        if re.match(r"^#\s*(?:ifdef|ifndef|if)\b", line):
            preprocessors += 1
            pp_depth += 1
            continue
        if re.match(r"^#\s*endif\b", line):
            pp_depth = max(0, pp_depth - 1)
            continue
        if line.startswith("#"):
            continue
        if pp_depth > 0:
            continue
        header = re.fullmatch(r"\[\s*(\w+)\s*\]", line)
        if header:
            section = header[1].lower()
            if section == "moleculetype":
                atoms = {}
            continue
        fields = line.split()
        if section == "cmaptypes":
            # Continuation rows contain the numeric grid samples.
            if re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", fields[0]):
                continue
            if len(fields) < 6:
                raise ValueError(f"Incomplete cmaptypes declaration on line {number}")
            grids[tuple(fields[:5])] += 1
        elif section == "atoms":
            if len(fields) < 4:
                raise ValueError(f"Incomplete atoms entry on line {number}")
            atoms[int(fields[0])] = (fields[1], fields[3])
        elif section == "cmap":
            if len(fields) < 6:
                raise ValueError(f"Incomplete cmap term on line {number}")
            terms.append((atoms, tuple(map(int, fields[:5]))))
    if section is None and not includes and not preprocessors:
        raise ValueError("No topology sections found. Supply a preprocessed .top or .itp file.")

    residues: dict[tuple[str, ...], set[str]] = defaultdict(set)
    unresolved = 0
    for mapping, ids in terms:
        if not all(i in mapping for i in ids):
            unresolved += 1
            continue
        types = tuple(mapping[i][0] for i in ids)
        residue = _normalize_residue_name(mapping[ids[2]][1])
        if types in grids:
            residues[types].add(residue)
        else:
            unresolved += 1

    collisions = []
    for key, names in residues.items():
        if len(names) <= 1:
            continue
        if ff == "ff19sb":
            collisions.append({"atom_types": list(key), "residue_types": sorted(names)})
        elif ff == "charmm36" and ({"GLY", "PRO"} & names):
            collisions.append({"atom_types": list(key), "residue_types": sorted(names)})

    issues = []
    if collisions:
        issues.append("CMAP_RESIDUE_COLLISION")
    if any(count > 1 for count in grids.values()):
        issues.append("CMAP_DUPLICATE_TYPE_KEY")
    if unresolved:
        issues.append("CMAP_UNRESOLVED_TERMS")
    if includes:
        issues.append("CMAP_UNRESOLVED_INCLUDES")
    if preprocessors:
        issues.append("CMAP_UNRESOLVED_PREPROCESSOR")
    return report(
        issues,
        "Use a preprocessed topology (gmx grompp -pp). Compare the grid per central residue "
        "with the source force field and retain distinct atom-type keys for distinct ff19SB grids.",
        force_field=ff,
        n_cmaptypes=sum(grids.values()),
        n_cmap_terms=len(terms),
        single_grid_risk=(len(grids) == 1 and len(terms) > 1 and bool(collisions or unresolved)),
        collisions=collisions,
        unresolved_terms=unresolved,
        unresolved_includes=includes,
        unresolved_preprocessor=preprocessors,
    )


def _cif_tokens(text: str):
    """Tokenize CIF 1.1 quotes, inline comments and column-one semicolon text."""
    pattern = re.compile(r"""(?:'(.*?)'|"(.*?)")(?=\s|$)|(\S+)""")
    block = None
    for line in text.splitlines():
        if line.startswith(";"):
            if block is None:
                block = [line[1:]]
            else:
                yield "\n".join(block), False
                block = None
        elif block is not None:
            block.append(line)
        else:
            for match in pattern.finditer(line):
                bare = match[3]
                if bare is not None and bare.startswith("#"):
                    break
                if bare is None:
                    yield match[1] if match[1] is not None else match[2], False
                else:
                    low = bare.lower()
                    control = low in {"loop_", "stop_", "global_"} or low.startswith(("_", "data_", "save_"))
                    yield low if control else bare, control
    if block is not None:
        raise ValueError("Unterminated CIF text block")


def _connection_rows(cif_text: str):
    """Extract just the _struct_conn loop or single-row category."""
    tokens = iter(_cif_tokens(cif_text))
    token = next(tokens, None)
    single = {}
    while token:
        word, control = token
        if control and word == "loop_":
            keys = []
            token = next(tokens, None)
            while token and token[1] and token[0].startswith("_"):
                keys.append(token[0])
                token = next(tokens, None)
            if not keys or not keys[0].startswith("_struct_conn."):
                continue
            while token and not token[1]:
                row = {}
                for key in keys:
                    if not token or token[1]:
                        raise ValueError("Incomplete _struct_conn loop row")
                    row[key] = token[0]
                    token = next(tokens, None)
                yield row
            continue
        if control and (word.startswith(("data_", "save_")) or word == "global_") and single:
            yield single
            single = {}
        if control and word.startswith("_struct_conn."):
            value = next(tokens, None)
            if not value or value[1]:
                raise ValueError(f"Missing value for {word}")
            single[word] = value[0]
        token = next(tokens, None)
    if single:
        yield single


def _partner(row: dict, partner: int, namespace: str) -> tuple[str, str, str]:
    """Use label values for omitted auth fields, retaining explicit author identifiers."""
    prefix = f"_struct_conn.ptnr{partner}_"

    def field(suffix: str) -> str:
        value = row.get(f"{prefix}{namespace}_{suffix}", "")
        if namespace == "auth" and value in {"", ".", "?"}:
            return row.get(f"{prefix}label_{suffix}", "")
        return value

    return field("asym_id"), field("seq_id"), field("atom_id")


def audit_covalent_cif_export(
    cif_text: str,
    expected_bonds: Sequence[tuple],
) -> dict:
    """Match expected covalent/disulfide ``_struct_conn`` bonds in either partner order.

    Supports both 5-tuples ``(chain1, seq1, atom1, chain2, atom2)`` (backward-compatible for
    protein-ligand bonds where the ligand has a single residue) and 6-tuples
    ``(chain1, seq1, atom1, chain2, seq2, atom2)`` verifying both partner residue IDs (required
    for intra-chain disulfides, cyclic peptides, and multi-residue covalent conjugates).
    """
    found_5: set[tuple] = set()
    found_6: set[tuple] = set()
    for row in _connection_rows(cif_text):
        kind = row.get("_struct_conn.conn_type_id", "").lower()
        if kind not in {"covale", "covale_base", "covale_phosphate", "covale_sugar", "disulf"}:
            continue
        for namespace in ("auth", "label"):
            first = _partner(row, 1, namespace)
            second = _partner(row, 2, namespace)
            for (chain, seq1, atom1), (other, seq2, atom2) in ((first, second), (second, first)):
                s1_vals: list[int | str] = []
                if re.fullmatch(r"[+-]?\d+", seq1):
                    s1_vals.append(int(seq1))
                if seq1 not in {"", ".", "?"}:
                    s1_vals.append(seq1)
                s2_vals: list[int | str] = []
                if re.fullmatch(r"[+-]?\d+", seq2):
                    s2_vals.append(int(seq2))
                if seq2 not in {"", ".", "?"}:
                    s2_vals.append(seq2)
                for s1 in s1_vals:
                    found_5.add((chain, s1, atom1, other, atom2))
                    for s2 in s2_vals:
                        found_6.add((chain, s1, atom1, other, s2, atom2))

    missing = []
    for bond in expected_bonds:
        b_tup = tuple(bond)
        if len(b_tup) == 5:
            if b_tup not in found_5:
                missing.append(bond)
        elif len(b_tup) == 6:
            if b_tup not in found_6:
                missing.append(bond)
        else:
            raise ValueError(
                f"Expected 5-tuple (chain1, seq1, atom1, chain2, atom2) or "
                f"6-tuple (chain1, seq1, atom1, chain2, seq2, atom2), got length {len(b_tup)}"
            )
    return report(
        ["MISSING_COVALENT_CONNECTION"] if missing else [],
        "Export explicit covalent _struct_conn rows and verify both mapped atom endpoints.",
        n_expected=len(expected_bonds),
        n_matched=len(expected_bonds) - len(missing),
        missing_bonds=missing,
    )
