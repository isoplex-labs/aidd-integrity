"""Offline, deterministic projection of four independent public benchmark fixtures."""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any

from .accel import TieredCertifiedRunner, compute_file_sha256
from .contracts import audit_float_ulp_budget
from .schema import ContractViolation, IntegrityLayer, Severity

SUMMARY = "evidence/tier1_public/summary.csv"
WORKERS = "evidence/tier1_public/md_workers.csv"
DECISIONS = "evidence/decision_impact/tier1_quantitative_summary.json"
DOCK = "evidence/tier2_probes/wave2_unidock_vs_decision_impact.json"
COFOLD = "evidence/tier2_probes/gpu_g2_cofold_fda_audit.json"
MANTISSA = "evidence/tier2_probes/wave3_mace_off23_fp32_mantissa_exhaustion.json"
BINDING = "evidence/tier2_probes/gpu_g1b_mace_off23_cuda.json"
REPEAT = "evidence/tier2_probes/gpu_g1b_mace_off23_cueq_compile.json"
CHARGE = "evidence/tier2_probes/wave1_fairchem_charge_parity.json"
OUTPUT = "evidence/codex_w5/public_campaign_comparison.json"

STACKS = {"A": "Official defaults", "B": "Conservative reference", "C": "Certified selective replay"}
MODES = ("boltz2_default", "boltz2_potentials")
Metric = dict[str, Any]


def metric(value: int | float | None, *sources: str, method: str = "observed") -> Metric:
    """Each value carries its own evidence path and field, including derived values."""
    return {"value": value, "sources": list(sources), "method": method}


def _summary(rows: list[dict], series: str, case: str, variant: str) -> tuple[dict, str]:
    (idx, row), = [(i, r) for i, r in enumerate(rows)
                   if (r["series"], r["case"], r["variant"]) == (series, case, variant)]
    return row, f"{SUMMARY}#/{idx}/"


def _screening(inputs: dict, stack: str) -> dict:
    series = "dock" if stack == "A" else "dock_serial"
    omp = "default_omp6" if stack == "A" else "fixed_omp1"
    variant = "b64_w4" if stack == "C" else "b64_w1"
    row, base = _summary(inputs[SUMMARY], series, "3HTB", variant)
    pairs = inputs[DOCK]["comparisons"][omp][variant]
    loc = f"{DOCK}#/comparisons/{omp}/{variant}/"
    if pairs["n_pairs"] != len(pairs["per_rep"]):
        raise ValueError(f"Replay count mismatch at {loc}")
    n, = {p["n_common"] for p in pairs["per_rep"]}
    return {
        "policy": f"Uni-Dock / {omp} / {variant}",
        "n_ligands": metric(n, loc + "per_rep/*/n_common", method="common across replays"),
        "n_replay_pairs": metric(pairs["n_pairs"], loc + "n_pairs"),
        "n_timing_runs": metric(int(row["n"]), base + "n"),
        "seconds": metric(float(row["seconds"]), base + "seconds"),
        "Wh": metric(float(row["wh"]), base + "wh"),
        **{key: metric(pairs[key], loc + key) for key in (
            "mean_top10_jaccard", "mean_top20_jaccard", "mean_top50_jaccard",
            "mean_top10_recall", "mean_pose_flip_gt2A_frac", "mean_exact_pose_frac",
            "max_score_err_kcal",
        )},
    }


def _identity_probe(key: tuple[str, str], row: dict) -> ContractViolation | None:
    """Replay the archived molecular identity check independently of PoseBusters."""
    if not row["conn_match"] or not row["stereo_exact_match"]:
        return ContractViolation(
            "L3_STEREO_REPLAY", IntegrityLayer.L3_STEREO_TOPOLOGY, Severity.CRITICAL,
            "IDENTITY_MISMATCH", "Predicted stereoisomer differs from input.", {"drug": key[0]},
        )
    return None


def _stereo(data: dict) -> dict:
    groups = {}
    for mode in MODES:
        rows = [r for r in data["records"] if r["model_mode"] == mode]
        by_key = {(r["drug"], r["cif_basename"]): r for r in rows}
        summary = data["summary_by_mode"][mode]
        if (not rows or len(rows) != len(by_key) or len(rows) != summary["n_predictions"]
                or any(r["extract_status"] not in {"OK", "OK_DIRECT_ORDER"} for r in rows)):
            raise ValueError(f"Incomplete or duplicate prediction keys in {mode}")
        if sum(r["stereo_exact_match"] for r in rows) != summary["stereo_exact_pass"]:
            raise ValueError(f"Inconsistent stereo counts in {mode}")
        groups[mode] = by_key
    fast, exact = (groups[m] for m in MODES)
    if fast.keys() != exact.keys() or any(fast[k]["ik_tmpl"] != exact[k]["ik_tmpl"] for k in fast):
        raise ValueError("Unpaired predictions or incompatible reference identities")
    # The discrete identity distance is directly observable from the template.
    runner = TieredCertifiedRunner(
        fast.__getitem__, exact.__getitem__, [_identity_probe],
        error_bound=lambda _, r: float(r["ik_tmpl"] != r["ik_pred"]), epsilon=0,
    )
    certified, audit = runner.run(fast)
    refs = [f"{COFOLD}#/records/*/{k}" for k in (
        "model_mode", "drug", "cif_basename", "conn_match", "stereo_exact_match", "ik_tmpl", "ik_pred",
    )]
    n_per_drug, = set(Counter(k[0] for k in fast).values())
    result = {}
    for label, selected in zip(STACKS, [list(fast.values()), list(exact.values()), certified], strict=True):
        policy = {"A": MODES[0], "B": MODES[1], "C": "default, then potentials on failed identity"}[label]
        method = f"{policy}, matched on (drug, cif_basename)"
        n_pass = sum(r["stereo_exact_match"] for r in selected)
        n_blind = sum(r["posebusters_all_pass"] and not r["stereo_exact_match"] for r in selected)
        n_joint = sum(r["posebusters_all_pass"] and r["stereo_exact_match"] for r in selected)
        n_broken = sum(r["broken_bonds_gt2p05A"] > 0 for r in selected)
        pb = f"{COFOLD}#/records/*/posebusters_all_pass"
        result[label] = {
            "policy": policy,
            "n_drugs": metric(len({r["drug"] for r in selected}), *refs[:2], method="distinct drugs by mode"),
            "samples_per_drug": metric(n_per_drug, *refs[:3], method="unique sample slots per drug"),
            "n_predictions": metric(len(selected), *refs[:3], method=method),
            "n_stereo_pass": metric(n_pass, *refs, method=method),
            "stereo_pass_rate": metric(n_pass / len(selected), *refs, method="pass / predictions, " + method),
            "n_green_wrong_stereo": metric(n_blind, *refs, pb, method="geometry pass and stereo fail, " + method),
            "n_joint_pass": metric(n_joint, *refs, pb, method="geometry and stereo pass, " + method),
            "n_broken_bond_alerts": metric(n_broken, *refs, COFOLD + "#/records/*/broken_bonds_gt2p05A",
                                           method="predictions with a bond-length alert, " + method),
            **{k: metric(None, COFOLD + "#/summary_by_mode", method="not metered for these drugs")
               for k in ("seconds", "Wh")},
        }
    # Exclude host-dependent replay latency. It is not engine inference time.
    result["C"]["audit"] = {
        key: metric(audit[key], *refs, method="TieredCertifiedRunner identity replay by drug and CIF slot")
        for key in ("n_total", "n_fast_accepted", "n_fallback_triggered", "fallback_rate",
                    "n_tail_errors", "tail_error_rate")
    }
    result["C"]["audit"]["effective_speedup"] = metric(
        None, COFOLD + "#/summary_by_mode", method="no matched inference durations for this replay",
    )
    return result


def _rescoring(inputs: dict, stack: str) -> dict:
    data = inputs[BINDING]
    (i, row), = [(i, r) for i, r in enumerate(inputs[MANTISSA])
                 if f"{r['n_waters']}_H2O" in data["system"] and f"= {r['n_atoms']} atoms" in data["system"]]
    ptr = f"{MANTISSA}#/{i}/"
    failed = audit_float_ulp_budget(row["e64_eV"], "fp32")
    if failed is None or failed.details["ulp_eV"] != abs(row["fp32_1ulp_eV"]):
        raise ValueError("Archived FP32 spacing or fallback decision changed")
    if audit_float_ulp_budget(row["e64_eV"], "fp64") is not None:
        raise ValueError("FP64 did not satisfy the ULP budget")
    reference = "fp64_deltaE_bind_kcal_mol"
    source = "fp32_deltaE_bind_kcal_mol" if stack == "A" else reference
    error = "fp32_deltaE_bind_err_kcal_mol"
    field = BINDING + "#/"
    return {
        "policy": {"A": "FP32 eager", "B": "FP64 reference",
                   "C": "FP32 ULP gate routes to archived FP64 reference"}[stack],
        "fixture": data["system"],
        **{k: metric(row[k], ptr + k) for k in ("n_waters", "n_atoms")},
        "fp32_spacing_kcal_mol": metric(abs(row["fp32_1ulp_kcal_mol"]), ptr + "fp32_1ulp_kcal_mol",
                                        method="absolute spacing at reference energy"),
        "binding_kcal_mol": (
            metric(data[source], field + source, ptr + "e64_eV", method="ULP-gated replay")
            if stack == "C" else metric(data[source], field + source)
        ),
        "binding_delta_vs_fp64_kcal_mol": (
            metric(data[error], field + error) if stack == "A" else
            metric(data[source] - data[reference], field + reference, ptr + "e64_eV",
                   method="same FP64 reference minus itself by construction")
        ),
        **{k: metric(None, field + source, method="no matching OFF23 resource measurement")
           for k in ("seconds", "Wh")},
    }


def _ensemble(inputs: dict, stack: str) -> dict:
    series = "md" if stack == "A" else "md_fixed"
    variant = "gromacs_w1" if stack == "B" else "gromacs_w4"
    row, base = _summary(inputs[SUMMARY], series, "1UBQ", variant)
    workers = inputs[WORKERS]
    group = [r for r in workers if r["series"] == series and r["variant"] == variant]
    ranks = {r["rank"] for r in workers if r["series"] == "md_fixed" and r["variant"] == "gromacs_w4"}
    repeats = Counter(r["rep"] for r in group)
    n_parallel, = set(repeats.values())
    if len(repeats) != int(row["n"]) or n_parallel != len({r["rank"] for r in group}):
        raise ValueError(f"Worker or repetition mismatch for {series}, {variant}")
    duration, = {float(r["duration_ns"]) for r in group}
    unchanged = sum((r["mesh_start"], r["cutoff_start_nm"]) == (r["mesh_end"], r["cutoff_end_nm"])
                    for r in group)
    refs = [f"{WORKERS}#/*/{k}" for k in ("series", "variant", "rank", "rep")]
    settings = [f"{WORKERS}#/*/{k}" for k in ("mesh_start", "mesh_end", "cutoff_start_nm", "cutoff_end_nm")]
    method = f"filter {series}, {variant}"
    out = {
        "policy": method + (" repeated serially" if stack == "B" else ""),
        "n_replicas": metric(len(ranks), *refs, method="distinct ranks in md_fixed, gromacs_w4"),
        "ns_per_replica": metric(duration, *refs, WORKERS + "#/*/duration_ns", method=method),
        "n_observed_trajectories": metric(len(group), *refs, method=method),
        "n_observed_initial_settings_retained": metric(unchanged, *refs, *settings, method=method),
        "settings_retained_rate": metric(unchanged / len(group), *refs, *settings,
                                         method="end mesh and cutoff equal start / observed, " + method),
        "n_pme_settings": metric(len({(r["mesh_end"], r["cutoff_end_nm"]) for r in group}),
                                 *refs, *settings, method="distinct final mesh-cutoff pairs, " + method),
        "ns_day": metric(float(row["rate"]), base + "rate"),
        "n_timing_runs": metric(int(row["n"]), base + "n"),
    }
    for key in ("seconds", "Wh"):
        column = key.lower()
        out[key] = metric(float(row[column]), base + column)
        if stack == "B":
            out[key] = metric(float(row[column]) * len(ranks), base + column, *refs,
                              method="projected serial single-worker median × distinct md_fixed w4 ranks")
    return out


def _resources(stages: dict) -> dict:
    out = {}
    for key in ("seconds", "Wh"):
        parts = [stage[key] for stage in stages.values()]
        known = [stages[s][key] for s in ("screening", "md")]
        out["screening_plus_md_" + key] = metric(
            sum(m["value"] for m in known), *(s for m in known for s in m["sources"]),
            method="sum of screening and equal-work MD, including serial projection for B",
        )
        out["total_" + key] = metric(
            None, *(s for m in parts if m["value"] is None for s in m["sources"]),
            method="unavailable without matching co-folding and rescoring measurements",
        )
    return out


def build_campaign(root: Path) -> dict:
    """Join archived observations without imputing missing resource use or linking cohorts."""
    inputs, digests = {}, {}
    for name in (SUMMARY, WORKERS, DECISIONS, DOCK, COFOLD, MANTISSA, BINDING, REPEAT, CHARGE):
        with (root / name).open(encoding="utf-8", newline="") as fh:
            inputs[name] = list(csv.DictReader(fh)) if name.endswith(".csv") else json.load(fh)
        digests[name] = compute_file_sha256(root / name)
    stereo = _stereo(inputs[COFOLD])
    stacks = {}
    for label, name in STACKS.items():
        stages = {
            "screening": _screening(inputs, label),
            "stereo": stereo[label],
            "rescoring": _rescoring(inputs, label),
            "md": _ensemble(inputs, label),
        }
        stacks[label] = {"name": name, "stages": stages, "resources": _resources(stages)}
    reference = stacks["B"]["resources"]
    for stack in stacks.values():
        resources = stack["resources"]
        for key in ("seconds", "Wh"):
            base = reference["screening_plus_md_" + key]
            used = resources["screening_plus_md_" + key]
            refs = list(dict.fromkeys(base["sources"] + used["sources"]))
            if key == "seconds":
                resources["screening_plus_md_speedup_vs_B"] = metric(
                    base["value"] / used["value"], *refs, method="B time / stack time, screening and MD only")
            else:
                resources["screening_plus_md_Wh_saved_vs_B_pct"] = metric(
                    100 * (1 - used["value"] / base["value"]), *refs,
                    method="percentage reduction from projected B Wh, screening and MD only")
    ions = inputs[CHARGE]["ionized_drugs"]
    auto = inputs[DECISIONS]["md_pme_grid_and_cutoff_drift"]["gromacs_auto_pme"]
    second = "deltaE_bind_err_vs_fp64_kcal_mol"
    return {
        "schema": "aidd-integrity/public-campaign/v1",
        "scope": "Independent public fixtures, not a linked cohort. No product of stage pass rates.",
        "source_format": "Relative path#/<key>. CSV row indices exclude header and start at zero. * selects all rows.",
        "source_sha256": digests,
        "stacks": stacks,
        "independent_controls": {
            "uma_impossible": metric(sum(r["quantum_parity_impossible"] for r in ions),
                                     CHARGE + "#/ionized_drugs/*/quantum_parity_impossible", method="count true"),
            "uma_n": metric(len(ions), CHARGE + "#/ionized_drugs/*/drug", method="count rows"),
            "second_fp32_binding_delta_kcal_mol": metric(inputs[REPEAT]["fp32_eager"][second],
                                                        REPEAT + "#/fp32_eager/" + second),
            **{k: metric(auto[k], DECISIONS + "#/md_pme_grid_and_cutoff_drift/gromacs_auto_pme/" + k)
               for k in ("n_trajectories", "n_unique_meshes", "n_unique_cutoffs")},
        },
    }


def run_campaign(root: Path, *, check: bool = False) -> int:
    payload = json.dumps(build_campaign(root), allow_nan=False, indent=2, ensure_ascii=False) + "\n"
    out = root / OUTPUT
    if check:
        if not out.is_file() or out.read_text(encoding="utf-8") != payload:
            raise ValueError(f"Missing or stale comparison: {OUTPUT}")
        print(f"Campaign replay verified: {OUTPUT}")
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(payload, encoding="utf-8")
        print(f"Wrote {OUTPUT}")
    return 0
