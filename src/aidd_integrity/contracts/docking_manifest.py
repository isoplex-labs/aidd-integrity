"""L4 Deterministic Virtual Screening & Docking Concurrency Contract.

Prevents Uni-Dock OpenMP ligand-parsing queue race (361/7,168 reproducibility under default
OMP=6) and batch-size RNG coupling (up to 16.92 A RMSD / 19.56 kcal/mol score drift).
"""

from __future__ import annotations

import hashlib
import json
from math import isfinite
import numbers
from dataclasses import asdict, dataclass
from typing import Mapping, Sequence

from ..schema import ContractViolation, IntegrityLayer, Severity


def _is_strict_int(value: object) -> bool:
    return isinstance(value, numbers.Integral) and not isinstance(value, bool)


@dataclass(frozen=True)
class DockingManifest:
    engine: str
    engine_version: str
    omp_num_threads: int
    seed: int
    batch_size: int
    ligand_ids: tuple[str, ...]
    manifest_sha256: str

    def to_dict(self) -> dict[str, object]:
        d = asdict(self)
        d["ligand_ids"] = list(self.ligand_ids)
        return d


def build_docking_manifest(
    engine: str,
    engine_version: str,
    ligand_ids: Sequence[str],
    *,
    seed: int,
    batch_size: int,
    omp_num_threads: int = 1,
) -> DockingManifest:
    """Create a canonical SHA-256 locked docking manifest with strict input ordering."""
    if isinstance(ligand_ids, (str, bytes)):
        raise TypeError("ligand_ids must be a sequence of ligand ID strings, not a bare string")
    if not all(_is_strict_int(x) for x in (seed, batch_size, omp_num_threads)):
        raise TypeError("seed, batch_size, and omp_num_threads must be integers (non-bool)")
    seed_int, batch_int, omp_int = int(seed), int(batch_size), int(omp_num_threads)
    ordered = tuple(ligand_ids)
    if not ordered or len(set(ordered)) != len(ordered) or not all(isinstance(x, str) and x for x in ordered):
        raise ValueError("Manifest keys must be nonempty, unique ligand ID strings")
    if min(batch_int, omp_int) < 1:
        raise ValueError("Batch size and thread count must be positive")
    payload = json.dumps(
        {
            "engine": engine,
            "engine_version": engine_version,
            "omp_num_threads": omp_int,
            "seed": seed_int,
            "batch_size": batch_int,
            "ligand_ids": list(ordered),
        },
        sort_keys=True,
    ).encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest()
    return DockingManifest(
        engine=engine,
        engine_version=engine_version,
        omp_num_threads=omp_int,
        seed=seed_int,
        batch_size=batch_int,
        ligand_ids=ordered,
        manifest_sha256=digest,
    )


def audit_docking_reproducibility(
    manifest: DockingManifest,
    run_a_scores: Mapping[str, float | None],
    run_b_scores: Mapping[str, float | None],
    *,
    score_atol: float = 1e-4,
) -> list[ContractViolation]:
    """Audit two identical-manifest docking runs for race-induced drift or empty outputs."""
    if not isfinite(score_atol) or score_atol < 0:
        raise ValueError("Score tolerance must be finite and nonnegative")
    violations: list[ContractViolation] = []
    engine_norm = manifest.engine.lower().replace("-", "").replace("_", "").replace(" ", "")
    if manifest.omp_num_threads != 1 and "unidock" in engine_norm:
        violations.append(
            ContractViolation(
                contract="L4_DOCKING_DETERMINISM",
                layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
                severity=Severity.HIGH,
                code="UNIDOCK_OMP_RACE_UNGUARDED",
                message=f"Uni-Dock manifest allows OMP_NUM_THREADS={manifest.omp_num_threads} (must be 1 to prevent main.cpp queue race).",
                details={"omp_num_threads": manifest.omp_num_threads},
            )
        )

    empty_a = [lid for lid in manifest.ligand_ids if run_a_scores.get(lid) is None or not isfinite(run_a_scores[lid])]
    empty_b = [lid for lid in manifest.ligand_ids if run_b_scores.get(lid) is None or not isfinite(run_b_scores[lid])]
    missing = set(empty_a).union(empty_b)
    if empty_a or empty_b:
        violations.append(
            ContractViolation(
                contract="L4_DOCKING_DETERMINISM",
                layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
                severity=Severity.CRITICAL,
                code="SILENT_EMPTY_DOCKING_OUTPUT",
                message=f"Missing or non-finite docking scores: run_a={len(empty_a)}, run_b={len(empty_b)}",
                details={"empty_run_a": empty_a[:10], "empty_run_b": empty_b[:10]},
            )
        )

    diffs: list[tuple[str, float]] = []
    for lid in manifest.ligand_ids:
        sa, sb = run_a_scores.get(lid), run_b_scores.get(lid)
        if lid in missing:
            continue
        diff = abs(float(sa) - float(sb))
        if diff > score_atol:
            diffs.append((lid, diff))

    if diffs:
        max_diff = max(d for _, d in diffs)
        violations.append(
            ContractViolation(
                contract="L4_DOCKING_DETERMINISM",
                layer=IntegrityLayer.L4_PIPELINE_CONCURRENCY,
                severity=Severity.CRITICAL,
                code="DOCKING_NONDETERMINISTIC_SCORE_DRIFT",
                message=(
                    f"{len(diffs)}/{len(manifest.ligand_ids)} ligands drifted across identical-seed "
                    f"replays (max_abs_score_diff={max_diff:.4f} kcal/mol)"
                ),
                details={
                    "n_drifted": len(diffs),
                    "n_total": len(manifest.ligand_ids),
                    "repro_rate": 1.0 - (len(missing) + len(diffs)) / len(manifest.ligand_ids),
                    "max_abs_score_diff": max_diff,
                },
            )
        )
    return violations


def derive_per_input_seed(base_seed: int, input_payload_str: str) -> int:
    """Derive a uint32 seed from a base seed and the canonical input text.

    Reset the worker RNG for each input. This does not fix shared parsing
    races or engine-internal batch coupling without per-input RNG support.
    """
    if not _is_strict_int(base_seed) or not isinstance(input_payload_str, str):
        raise TypeError("Expected an integer seed (non-bool) and a text payload")
    payload = json.dumps([int(base_seed), input_payload_str], ensure_ascii=False, separators=(",", ":"))
    return int.from_bytes(hashlib.sha256(payload.encode("utf-8")).digest()[:4], "big")
