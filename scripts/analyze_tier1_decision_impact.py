#!/usr/bin/env python3
"""Programmatic quantitative summary of Tier-1 public integrity and efficiency artifacts.

Computes exact reproducible metrics directly from evidence/tier1_public/ CSV/JSON files
(zero hand-copied numbers) for Figures 2, 4, and 5.
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
T1 = ROOT / "evidence" / "tier1_public"
OUT = ROOT / "evidence" / "decision_impact" / "tier1_quantitative_summary.json"


def read_csv(name: str) -> list[dict[str, str]]:
    with (T1 / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def analyze_dock_parity() -> dict[str, object]:
    rows = read_csv("dock_parity.csv")
    by_key: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        is_omp1 = ("omp1" in r["variant"].lower()) or ("serial" in r["variant"].lower()) or ("fixed" in r["variant"].lower()) or (r["series"] == "dock_omp1")
        bucket = f"{r['series']}:{r['comparison']}:{'omp1' if is_omp1 else 'default_omp'}"
        by_key[bucket].append(r)

    summary = {}
    for comp, grp in sorted(by_key.items()):
        total_pairs = sum(int(r["count"]) for r in grp)
        same_pose = sum(int(r["same_pose"]) for r in grp)
        same_score = sum(int(r["same_score"]) for r in grp)
        within_2a = sum(int(r["within_2A"]) for r in grp)
        pose_meds = [float(r["pose_median_A"]) for r in grp]
        pose_maxs = [float(r["pose_max_A"]) for r in grp]
        score_meds = [float(r["score_median"]) for r in grp]
        score_maxs = [float(r["score_max"]) for r in grp]
        p95_rmsd = [float(r["p95_rmsd_A"]) for r in grp]
        p95_score = [float(r["p95_score"]) for r in grp]
        summary[comp] = {
            "n_rows": len(grp),
            "variants": sorted(set(r["variant"] for r in grp)),
            "total_ligand_pairs": total_pairs,
            "exact_pose_match_rate": same_pose / max(total_pairs, 1),
            "exact_score_match_rate": same_score / max(total_pairs, 1),
            "within_2A_rate": within_2a / max(total_pairs, 1),
            "binding_mode_flip_gt_2A_rate": 1.0 - within_2a / max(total_pairs, 1),
            "pose_median_A_range": [float(np.min(pose_meds)), float(np.median(pose_meds)), float(np.max(pose_meds))],
            "pose_max_A_worst": float(np.max(pose_maxs)),
            "p95_rmsd_A_median": float(np.median(p95_rmsd)),
            "score_median_kcal_range": [float(np.min(score_meds)), float(np.median(score_meds)), float(np.max(score_meds))],
            "score_max_kcal_worst": float(np.max(score_maxs)),
            "p95_score_kcal_median": float(np.median(p95_score)),
        }
    return summary


def analyze_md_workers() -> dict[str, object]:
    rows = read_csv("md_workers.csv")
    auto_rows = [r for r in rows if r["variant"].startswith("gromacs_w") and not r["variant"].endswith("fixed") and r.get("fixed_grid", "") != "True"]
    fixed_rows = [r for r in rows if "fixed" in r["variant"] or r.get("fixed_grid", "") == "True"]

    def summarize_group(grp: list[dict[str, str]]) -> dict[str, object]:
        meshes = Counter(int(float(r["mesh_end"])) for r in grp if r.get("mesh_end"))
        cutoffs = Counter(round(float(r["cutoff_end_nm"]), 4) for r in grp if r.get("cutoff_end_nm"))
        ns_day = [float(r["engine_ns_day"]) for r in grp if r.get("engine_ns_day")]
        lincs = sum(int(float(r["lincs_warnings"])) for r in grp if r.get("lincs_warnings"))
        temps = [float(r["mean_K"]) for r in grp if r.get("mean_K")]
        return {
            "n_trajectories": len(grp),
            "unique_mesh_end_counts": dict(sorted(meshes.items())),
            "unique_cutoff_end_nm_counts": dict(sorted(cutoffs.items())),
            "n_unique_meshes": len(meshes),
            "n_unique_cutoffs": len(cutoffs),
            "lincs_warnings_total": lincs,
            "mean_K_range": [float(np.min(temps)), float(np.max(temps))] if temps else [],
            "per_worker_ns_day_median": float(np.median(ns_day)) if ns_day else None,
        }

    return {
        "gromacs_auto_pme": summarize_group(auto_rows),
        "gromacs_fixed_pme": summarize_group(fixed_rows),
        "variants_present": sorted(set(r["variant"] for r in rows)),
    }


def analyze_inductor_scatter() -> dict[str, object]:
    raw = json.loads((T1 / "inductor_scatter.json").read_text(encoding="utf-8"))
    return raw


def analyze_precision_frontier() -> list[dict[str, str]]:
    return read_csv("cuda_phase2_precision_frontier.csv")


def main() -> int:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "dock_parity_decision_impact": analyze_dock_parity(),
        "md_pme_grid_and_cutoff_drift": analyze_md_workers(),
        "inductor_scatter_summary": analyze_inductor_scatter(),
        "boltz_boltzgen_fp8_precision_frontier": analyze_precision_frontier(),
    }
    OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT}")
    print("\n=== DOCK PARITY DECISION CORRUPTION ===")
    for k, v in payload["dock_parity_decision_impact"].items():
        print(
            f"  {k:12s} | pairs={v['total_ligand_pairs']:5d} | exact_pose={v['exact_pose_match_rate']:.1%} "
            f"| flip>2A={v['binding_mode_flip_gt_2A_rate']:.1%} | worst_RMSD={v['pose_max_A_worst']:.2f}A "
            f"| worst_dE={v['score_max_kcal_worst']:.2f} kcal/mol"
        )
    print("\n=== GROMACS AUTO-PME VS FIXED-PME ===")
    for k in ("gromacs_auto_pme", "gromacs_fixed_pme"):
        v = payload["md_pme_grid_and_cutoff_drift"][k]
        print(
            f"  {k:20s} | n={v['n_trajectories']:3d} | meshes={v['unique_mesh_end_counts']} "
            f"| cutoffs_nm={v['unique_cutoff_end_nm_counts']} | lincs={v['lincs_warnings_total']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
