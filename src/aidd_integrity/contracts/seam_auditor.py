"""P2 information-conservation checks across chemical and structural formats."""

from __future__ import annotations

import io
import re
from collections import defaultdict

from ._report import report


def audit_smiles_order_chirality(smiles_list: list[str]) -> dict:
    """Compare equivalent drawings in canonical atom order, retaining input-local tags."""
    if len(smiles_list) < 2:
        raise ValueError("Provide at least two SMILES for an order comparison")
    try:
        from rdkit import Chem
    except ImportError as exc:
        return report(["RDKIT_UNAVAILABLE"], "Install aidd-integrity[chem] to compare SMILES.",
                      status="ERROR", error=f"RDKit unavailable: {exc}")

    observations = []
    for row, smiles in enumerate(smiles_list, 1):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid SMILES at entry {row}")
        ranks = Chem.CanonicalRankAtoms(mol)
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        # Local atom numbers change with traversal. Align by canonical rank before comparing.
        cip = {str(ranks[i]): label for i, label in centers}
        tags = {str(ranks[i]): str(mol.GetAtomWithIdx(i).GetChiralTag()).removeprefix("CHI_TETRAHEDRAL_")
                for i, _ in centers}
        observations.append({"canonical_smiles": Chem.MolToSmiles(mol), "cip": cip, "tags": tags})

    first = observations[0]
    equivalent = all(o["canonical_smiles"] == first["canonical_smiles"] for o in observations)
    same_cip = all(o["cip"] == first["cip"] for o in observations)
    flips = []
    if equivalent and same_cip:
        flips = sorted(int(k) for k in first["tags"]
                       if {o["tags"][k] for o in observations} == {"CW", "CCW"})
    issues = []
    if not equivalent:
        issues.append("SMILES_IDENTITY_MISMATCH")
    if not same_cip:
        issues.append("CIP_MISMATCH")
    if flips:
        issues.append("ORDER_DEPENDENT_CHIRAL_TAG")
    return report(
        issues, "Verify the isomeric identity and use canonicalized inputs or mapped CIP "
        "descriptors for order-invariant features.",
        equivalent=equivalent, cip_preserved=same_cip, chiral_tag_flip=bool(flips),
        flipped_centers=flips, observations=observations,
    )


def _v2000_fields(lines: list[str]) -> tuple[int, list[dict]]:
    """Locate overrides only within the counted atom block of each molfile."""
    start = records = 0
    overrides = []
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
        for atom in range(1, n_atoms + 1):
            idx = counts + atom
            line = lines[idx].rstrip("\r\n")
            field = line[48:51].strip()
            if not line[31:34].strip() or (field and (len(line) < 51 or not field.isdecimal())):
                raise ValueError(f"Malformed V2000 atom on line {idx + 1}")
            valence = int(field or "0")
            if valence:
                overrides.append({"record": records, "atom": atom, "line": idx + 1, "valence": valence})
        start = end + 1
    if not records:
        raise ValueError("No V2000 records found")
    return records, overrides


def audit_sdf_v2000_valence_hygiene(sdf_text: str) -> dict:
    """Report nonzero columns 49–51. Some explicit valences can be intentional."""
    records, overrides = _v2000_fields(io.StringIO(sdf_text, newline="").readlines())
    return report(
        ["V2000_VALENCE_OVERRIDE"] if overrides else [],
        "Verify identity against the template before resetting explicit valences to zero.",
        n_records=records, n_overrides=len(overrides), overrides=overrides,
    )


def sanitize_v2000_valence(sdf_text: str) -> str:
    """Clear only the three override columns, preserving line endings and all other text."""
    lines = io.StringIO(sdf_text, newline="").readlines()
    _, overrides = _v2000_fields(lines)
    for item in overrides:
        idx = item["line"] - 1
        lines[idx] = lines[idx][:48] + "  0" + lines[idx][51:]
    return "".join(lines)


def audit_cif_vs_pdb_residue_indexing(
    pdb_residues: list[tuple[str, int]], cif_auth_residues: list[tuple[str, int]],
    cif_label_residues: list[tuple[str, int]], requested_contig: tuple[str, int, int],
) -> dict:
    """Resolve one inclusive selection back to author IDs using row-aligned CIF columns."""
    chain, start, end = requested_contig
    if not chain or end < start:
        raise ValueError("Supply a chain and an inclusive contig in increasing order")
    if len(cif_auth_residues) != len(cif_label_residues):
        raise ValueError("CIF author and label columns must be row-aligned")

    def selected(residue: tuple[str, int]) -> bool:
        return residue[0] == chain and start <= residue[1] <= end

    pdb = [r for r in pdb_residues if selected(r)]
    pairs = list(zip(cif_auth_residues, cif_label_residues, strict=True))
    auth = [a for a, _ in pairs if selected(a)]
    by_label = [a for a, label in pairs if selected(label)]
    labels = [label for a, label in pairs if selected(a)]
    complete = len(pdb) == end - start + 1 and all(r[1] == start + i for i, r in enumerate(pdb))
    issues = []
    if not complete or auth != pdb:
        issues.append("INCOMPLETE_OR_AMBIGUOUS_AUTHOR_CONTIG")
    if by_label != pdb or labels != auth:
        issues.append("CIF_LABEL_CONTIG_DIVERGENCE")
    return report(
        issues, "Map author to label chain and residue IDs explicitly. Check the selected "
        "residues before using a contig in another format.",
        pdb_selection=pdb, cif_auth_selection=auth, cif_label_as_auth=by_label,
        mapped_label_ids=labels, divergent=bool(issues),
    )


def audit_gromacs_topology_cmap(top_text: str) -> dict:
    """Check the central residue behind each five-atom CMAP key in a flattened topology.

    A shared generic key is a warning for residue-specific maps such as ff19SB.
    A definitive count of wrong terms requires the source force field.
    """
    grids = defaultdict(int)
    terms = []
    atoms = {}
    includes = 0
    section = None
    for number, raw in enumerate(top_text.splitlines(), 1):
        line = raw.partition(";")[0].strip()
        if line.startswith("#include"):
            includes += 1
        if not line or line.startswith("#"):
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
    if section is None and not includes:
        raise ValueError("No topology sections found. Supply a preprocessed .top or .itp file.")

    residues = defaultdict(set)
    unresolved = 0
    for mapping, ids in terms:
        if not all(i in mapping for i in ids):
            unresolved += 1
            continue
        types = tuple(mapping[i][0] for i in ids)
        residue = mapping[ids[2]][1]
        if types in grids:
            residues[types].add(residue)
        else:
            unresolved += 1
    collisions = [
        {"atom_types": list(key), "residue_types": sorted(names)}
        for key, names in residues.items() if len(names) > 1
    ]
    issues = []
    if collisions:
        issues.append("CMAP_RESIDUE_COLLISION")
    if any(count > 1 for count in grids.values()):
        issues.append("CMAP_DUPLICATE_TYPE_KEY")
    if unresolved:
        issues.append("CMAP_UNRESOLVED_TERMS")
    if includes:
        issues.append("CMAP_UNRESOLVED_INCLUDES")
    return report(
        issues, "Use a preprocessed topology. Compare the grid per central residue with "
        "the source and retain distinct atom-type keys for distinct ff19SB grids.",
        n_cmaptypes=sum(grids.values()), n_cmap_terms=len(terms),
        single_grid_risk=(len(grids) == 1 and len(terms) > 1 and bool(collisions or unresolved)),
        collisions=collisions, unresolved_terms=unresolved, unresolved_includes=includes,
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
                    control = bare.lower().startswith(("_", "data_", "loop_", "stop_", "save_"))
                    yield bare.lower() if control else bare, control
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
        if control and word.startswith("data_") and single:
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
    cif_text: str, expected_bonds: list[tuple[str, int, str, str, str]],
) -> dict:
    """Match (chain, seq_id, atom, ligand_chain, ligand_atom) in either partner order."""
    found = set()
    for row in _connection_rows(cif_text):
        kind = row.get("_struct_conn.conn_type_id", "").lower()
        if kind not in {"covale", "covale_base", "covale_phosphate", "covale_sugar", "disulf"}:
            continue
        for namespace in ("auth", "label"):
            first = _partner(row, 1, namespace)
            second = _partner(row, 2, namespace)
            for (chain, seq, atom), (other, _, ligand) in ((first, second), (second, first)):
                if re.fullmatch(r"[+-]?\d+", seq):
                    found.add((chain, int(seq), atom, other, ligand))
    missing = [bond for bond in expected_bonds if tuple(bond) not in found]
    return report(
        ["MISSING_COVALENT_CONNECTION"] if missing else [],
        "Export explicit covalent _struct_conn rows and verify both mapped atom endpoints.",
        n_expected=len(expected_bonds), n_matched=len(expected_bonds) - len(missing),
        missing_bonds=missing,
    )
