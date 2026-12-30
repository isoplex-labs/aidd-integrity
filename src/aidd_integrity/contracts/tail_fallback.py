"""Per-sample numerical checks for ranking, anchored poses and interface retention."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Hashable, Iterable, Sequence

import numpy as np

from ..schema import ContractViolation, IntegrityLayer, Severity


@dataclass(frozen=True)
class TopMarginGuard:
    """Check the two leading scores in ranked order (descending or ascending), including ties."""

    min_margin: float = 0.005
    higher_is_better: bool = True

    def __post_init__(self) -> None:
        if isinstance(self.min_margin, bool) or not isfinite(self.min_margin) or self.min_margin < 0:
            raise ValueError("min_margin must be finite and nonnegative")
        if not isinstance(self.higher_is_better, bool):
            raise ValueError("higher_is_better must be a boolean")

    def audit(self, score_top1: float, score_top2: float) -> ContractViolation | None:
        if not isfinite(score_top1) or not isfinite(score_top2):
            raise ValueError("Top scores must be finite")
        if self.higher_is_better:
            if score_top1 < score_top2:
                raise ValueError("Top scores must be finite and descending when higher_is_better=True")
            margin = float(score_top1) - float(score_top2)
        else:
            if score_top1 > score_top2:
                raise ValueError("Top scores must be finite and ascending when higher_is_better=False")
            margin = float(score_top2) - float(score_top1)
        if margin < self.min_margin:
            return ContractViolation(
                "L2_RANKING_MARGIN", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.HIGH,
                "TOP1_FLIP_RISK", "The leading score is within the ranking uncertainty margin.",
                {"margin": margin, "min_margin": self.min_margin, "higher_is_better": self.higher_is_better},
            )
        return None


@dataclass(frozen=True)
class DualStagePoseLock:
    """Compare mapped ligand atoms in the same receptor frame, without ligand refitting.

    Optionally accepts ``automorphisms`` (graph symmetry permutations, e.g., 180-deg phenyl or
    carboxylate flips) in ``audit()`` to evaluate symmetry-aware minimum RMSD.
    """

    max_ligand_rmsd_A: float = 2.0

    def __post_init__(self) -> None:
        if isinstance(self.max_ligand_rmsd_A, bool) or not isfinite(self.max_ligand_rmsd_A) or self.max_ligand_rmsd_A < 0:
            raise ValueError("max_ligand_rmsd_A must be finite and nonnegative")

    def audit(
        self,
        stage1_xyz: np.ndarray,
        stage2_xyz: np.ndarray,
        *,
        automorphisms: Sequence[Sequence[int]] | None = None,
    ) -> ContractViolation | None:
        a = np.asarray(stage1_xyz, dtype=np.float64)
        b = np.asarray(stage2_xyz, dtype=np.float64)
        if (a.ndim != 2 or a.shape[1] != 3 or not a.size or a.shape != b.shape
                or not np.isfinite(a).all() or not np.isfinite(b).all()):
            raise ValueError("Both poses must be finite, matched (n_atoms, 3) arrays")
        n_atoms = a.shape[0]
        if automorphisms is None:
            rmsd = float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))
        else:
            perms = list(automorphisms)
            if not perms:
                raise ValueError("automorphisms must be non-empty when provided")
            expected = set(range(n_atoms))
            rmsds = []
            for perm in perms:
                idx = list(perm)
                if len(idx) != n_atoms or set(idx) != expected:
                    raise ValueError(f"Each automorphism must be a permutation of 0..{n_atoms - 1}")
                rmsds.append(float(np.sqrt(np.mean(np.sum((a - b[idx]) ** 2, axis=1)))))
            rmsd = min(rmsds)
        if rmsd > self.max_ligand_rmsd_A:
            return ContractViolation(
                "L2_DUAL_STAGE_POSE", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.CRITICAL,
                "DUAL_STAGE_POSE_DRIFT", "Ligand pose moved relative to the receptor.",
                {"ligand_rmsd_A": rmsd, "max_ligand_rmsd_A": self.max_ligand_rmsd_A},
            )
        return None


@dataclass(frozen=True)
class ContactRetentionProbe:
    """Measure recall of distinct reference contact IDs. Novel contacts cannot replace them."""

    min_retention: float = 0.70

    def __post_init__(self) -> None:
        if not 0 <= self.min_retention <= 1:
            raise ValueError("min_retention must be in [0, 1]")

    def audit(
        self, reference_contacts: Iterable[Hashable], observed_contacts: Iterable[Hashable],
    ) -> ContractViolation | None:
        reference = set(reference_contacts)
        if not reference:
            raise ValueError("Contact recall requires a nonempty reference interface")
        retained = len(reference.intersection(observed_contacts))
        retention = retained / len(reference)
        if retention < self.min_retention:
            return ContractViolation(
                "L2_INTERFACE_CONTACTS", IntegrityLayer.L2_PRECISION_DYNAMICS, Severity.CRITICAL,
                "INTERFACE_CONTACT_LOSS", "Too few reference interface contacts remain.",
                {"retention": retention, "min_retention": self.min_retention,
                 "n_retained": retained, "n_reference": len(reference)},
            )
        return None
