"""Command-line interface for aidd-integrity diagnostics and audits."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .catalog import CATALOG_PATH, load_atlas_catalog, summarize_atlas
from .contracts import (
    audit_gromacs_mdp_hmr,
    audit_gromacs_topology_cmap,
    audit_sdf_v2000_valence_hygiene,
    sanitize_v2000_valence,
)
from .contracts.mlip_boundary import _energy_boundary
from .probes import (
    run_l1_scatter_xmask_probe,
    run_l2_precision_policy_probe,
    run_l3_stereo_synthetic_probe,
    run_l4_metadata_and_docking_probe,
    run_l5_md_pbc_and_pme_probe,
)


def cmd_doctor(out_json: Path | None = None) -> int:
    results = [
        run_l1_scatter_xmask_probe(),
        run_l2_precision_policy_probe(),
        run_l3_stereo_synthetic_probe(),
        run_l4_metadata_and_docking_probe(),
        run_l5_md_pbc_and_pme_probe(),
    ]
    payload = {
        "n_probes": len(results),
        "all_passed": all(r.passed for r in results),
        "results": [r.to_dict() for r in results],
    }
    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    for r in results:
        status = "PASS" if r.passed else "FAIL"
        print(f"[{status}] {r.probe_id} ({r.layer.value}) :: silent_detected={r.silent_corruption_detected} :: {r.notes}")
    return 0 if payload["all_passed"] else 1


def _atlas_summary(root: Path | None, as_json: bool) -> int:
    if root is None:
        root = next((p for p in (Path.cwd(), Path(__file__).resolve().parents[2])
                     if (p / CATALOG_PATH).is_file()), None)
    if root is None:
        # Wheels contain the summary only. Explicit repository roots always use the JSON.
        from ._atlas_summary import SUMMARY

        data = SUMMARY
    else:
        data = summarize_atlas(load_atlas_catalog(root))
    if as_json:
        print(json.dumps(data, ensure_ascii=False))
        return 0
    print(f"Atlas v{data['schema_version']}    4 pathologies × 3 regimes    "
          f"{data['positive_controls']} positive controls")
    for key, row in data["pathologies"].items():
        print(f"{key:<12} {row['name']} ({row['exemplars']} exemplars)")
    for key, row in data["acceleration_regimes"].items():
        print(f"{key:<12} {row['name']} ({row['entries']} entries)")
    lo, hi = data["regime_I_speedup_range"]
    print(f"Regime I    {lo:.2f}x–{hi:.2f}x against the stated upstream baselines")
    return 0


def _audit(args: argparse.Namespace) -> dict:
    if args.command == "predict-boundary":
        factor = 1.602176634e-19 * 6.02214076e23 / 4184 if args.unit == "ev" else 1.0
        result = _energy_boundary(args.precision, args.e0_per_atom, args.n_atoms,
                                  args.eps_kcal, args.safety_factor, kcal_per_unit=factor)
        result["storage_unit"] = "eV" if args.unit == "ev" else "kcal/mol"
        return result
    if args.command == "audit-mdp":
        text = args.path.read_text(encoding="utf-8")
        if args.mdrun_flag:
            text += f"\nmdrun = {args.mdrun_flag}"
        return audit_gromacs_mdp_hmr(text)
    if args.command == "audit-top":
        return audit_gromacs_topology_cmap(args.path.read_text(encoding="utf-8"))

    # A one-to-one byte mapping preserves SDF properties in any source encoding.
    sdf = args.path.read_bytes().decode("latin-1")
    result = audit_sdf_v2000_valence_hygiene(sdf)
    if args.fix_out:
        sanitized = sanitize_v2000_valence(sdf).encode("latin-1")
        with args.fix_out.open("xb") as out:
            out.write(sanitized)
        result["fix_out"] = str(args.fix_out)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="aidd-integrity", description="Full-stack AIDD integrity diagnostic CLI")
    sub = parser.add_subparsers(dest="command", required=True)
    p_doc = sub.add_parser("doctor", help="Run five-layer synthetic & environment integrity probes")
    p_doc.add_argument("--out", type=Path, default=None, help="Optional JSON report path")
    campaign = sub.add_parser("campaign", help="Replay the four archived public benchmark stages")
    campaign.add_argument("--root", type=Path, default=Path.cwd(), help="Repository root")
    campaign.add_argument("--check", action="store_true", help="Check stored JSON without writing")
    boundary = sub.add_parser("predict-boundary", help="Predict the scalar energy resolution limit")
    boundary.add_argument("--precision", required=True, type=str.lower,
                          choices=("fp64", "fp32", "bf16", "fp16"))
    boundary.add_argument("--e0-per-atom", type=float, required=True)
    boundary.add_argument("--unit", "--e0-unit", type=str.lower, choices=("ev", "kcal/mol"),
                          default="kcal/mol", help="Native energy unit (default kcal/mol)")
    boundary.add_argument("--n-atoms", type=int, required=True)
    boundary.add_argument("--eps-kcal", type=float, default=1.0)
    boundary.add_argument("--safety-factor", type=float, default=0.5)
    mdp = sub.add_parser("audit-mdp", help="Check mass repartitioning, velocities and PME policy")
    tuning = mdp.add_mutually_exclusive_group()
    for flag in ("tunepme", "notunepme"):
        tuning.add_argument(f"--{flag}", action="store_const", dest="mdrun_flag", const=f"-{flag}",
                            help=f"Include the mdrun -{flag} launch option in the audit")
    top = sub.add_parser("audit-top", help="Check CMAP keys in a flattened GROMACS topology")
    sdf = sub.add_parser("audit-sdf", help="Check explicit V2000 atom valences")
    for command in (mdp, top, sdf):
        command.add_argument("path", type=Path)
    sdf.add_argument("--fix-out", type=Path, help="Write a new copy with overrides cleared")
    summary = sub.add_parser("atlas-summary", help="Summarize the W1–W11 Atlas catalog")
    summary.add_argument("--root", type=Path, help="Repository containing evidence/atlas_catalog.json")
    for command in (boundary, mdp, top, sdf, summary):
        command.add_argument("--json", action="store_true", help="Emit machine-readable JSON")
    args = parser.parse_args(argv)
    if args.command == "doctor":
        return cmd_doctor(args.out)
    if args.command == "campaign":
        from .campaign import run_campaign

        return run_campaign(args.root, check=args.check)
    try:
        if args.command == "atlas-summary":
            return _atlas_summary(args.root, args.json)
        result = _audit(args)
    except (OSError, ValueError, OverflowError) as exc:
        parser.error(str(exc))
    if args.json:
        print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    else:
        for key, value in result.items():
            print(f"{key:<26} {value}")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
