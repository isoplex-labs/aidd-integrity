"""Command-line interface for aidd-integrity diagnostics and audits."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .catalog import CATALOG_PATH, load_atlas_catalog, summarize_atlas
from .contracts import (
    audit_gromacs_mdp_hmr,
    audit_gromacs_topology_cmap,
    audit_lammps_softcore_deck,
    audit_psi4_derivative_and_extern_deck,
    audit_sdf_v2000_valence_hygiene,
    predict_ncrit_boundary,
    sanitize_v2000_valence,
)
from .probes import (
    run_l1_scatter_xmask_probe,
    run_l2_precision_policy_probe,
    run_l3_stereo_synthetic_probe,
    run_l4_metadata_and_docking_probe,
    run_l5_md_pbc_and_pme_probe,
)


def _read_text_with_latin1_fallback(path: Path) -> str:
    raw = path.read_bytes()
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("latin-1")


def _verify_sanitized_sdf_matches_template(sanitized_sdf: str, template_smiles: str) -> None:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError(
            "RDKit is required for --template-smiles verification; install aidd-integrity[chem]"
        ) from exc

    template_mol = Chem.MolFromSmiles(template_smiles)
    if template_mol is None or not template_mol.GetNumAtoms():
        raise ValueError(f"Invalid --template-smiles: {template_smiles!r}")
    expected_canonical = Chem.MolToSmiles(template_mol, isomericSmiles=True)

    supplier = Chem.SDMolSupplier()
    supplier.SetData(sanitized_sdf, sanitize=True, removeHs=False)
    if len(supplier) == 0:
        raise ValueError("Sanitized SDF produced zero readable records for template verification")
    for idx, mol in enumerate(supplier, 1):
        if mol is None:
            raise ValueError(f"Sanitized SDF record {idx} failed RDKit sanitization")
        mol_no_h = Chem.RemoveHs(mol)
        observed = Chem.MolToSmiles(mol_no_h, isomericSmiles=True)
        if observed != expected_canonical:
            raise ValueError(
                f"Sanitized SDF record {idx} chemistry ({observed}) does not match "
                f"--template-smiles ({expected_canonical}); refusing to write --fix-out"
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
        status = "SKIP" if r.metrics.get("skipped") else ("PASS" if r.passed else "FAIL")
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
        return predict_ncrit_boundary(
            args.precision,
            args.e0_per_atom,
            args.n_atoms,
            args.eps_kcal,
            args.safety_factor,
            inner_precision=args.inner_precision,
            unit=args.unit,
        )
    if args.command == "audit-mdp":
        text = _read_text_with_latin1_fallback(args.path)
        if args.mdrun_flag:
            text += f"\nmdrun = {args.mdrun_flag}"
        return audit_gromacs_mdp_hmr(text)
    if args.command == "audit-top":
        return audit_gromacs_topology_cmap(
            _read_text_with_latin1_fallback(args.path),
            force_field=args.force_field,
        )
    if args.command == "audit-lammps":
        return audit_lammps_softcore_deck(_read_text_with_latin1_fallback(args.path))
    if args.command == "audit-psi4":
        return audit_psi4_derivative_and_extern_deck(_read_text_with_latin1_fallback(args.path))

    # A one-to-one byte mapping preserves SDF properties in any source encoding.
    sdf = args.path.read_bytes().decode("latin-1")
    result = audit_sdf_v2000_valence_hygiene(sdf, flag_zero_valence=args.clear_zero_valence)
    if args.fix_out:
        if not args.allow_unchecked_strip and not args.template_smiles:
            raise ValueError(
                "Refusing blind V2000 valence stripping for --fix-out; supply --template-smiles "
                "for chemical identity verification or pass --allow-unchecked-strip explicitly."
            )
        sanitized_text = sanitize_v2000_valence(sdf, clear_zero_valence=args.clear_zero_valence)
        if args.template_smiles:
            _verify_sanitized_sdf_matches_template(sanitized_text, args.template_smiles)
        sanitized = sanitized_text.encode("latin-1")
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
                          choices=("fp64", "fp32", "tf32", "bf16", "fp16"))
    boundary.add_argument("--inner-precision", type=str.lower,
                          choices=("fp64", "fp32", "tf32", "bf16", "fp16"), default=None,
                          help="Inner message-passing/force precision (defaults to --precision)")
    boundary.add_argument("--e0-per-atom", type=float, required=True)
    boundary.add_argument("--unit", "--e0-unit", type=str.lower,
                          choices=("ev", "kcal/mol", "kj/mol", "eh"),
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
    top.add_argument("--force-field", type=str.lower, choices=("ff19sb", "charmm36", "generic"),
                     default="ff19sb", help="Force-field CMAP sharing policy (default ff19sb)")
    sdf = sub.add_parser("audit-sdf", help="Check explicit V2000 atom valences")
    lammps_p = sub.add_parser("audit-lammps", help="Check LAMMPS softcore r-RESPA, Ewald, and Class II PairIJ hazards")
    psi4_p = sub.add_parser("audit-psi4", help="Check Psi4 DDX, static-field, and QMMMbohr/EXTERN derivative hazards")
    for command in (mdp, top, sdf, lammps_p, psi4_p):
        command.add_argument("path", type=Path)
    sdf.add_argument("--fix-out", type=Path, help="Write a new copy with overrides cleared")
    sdf.add_argument("--template-smiles", type=str, default=None,
                     help="Verify sanitized chemistry against this template SMILES before writing --fix-out")
    sdf.add_argument("--allow-unchecked-strip", action="store_true",
                     help="Explicitly allow --fix-out without --template-smiles identity verification")
    sdf.add_argument("--clear-zero-valence", action="store_true",
                     help="Also clear MDL V2000 explicit zero-valence markers (vvv=15); preserved by default")
    summary = sub.add_parser("atlas-summary", help="Summarize the W1–W11 Atlas catalog")
    summary.add_argument("--root", type=Path, help="Repository containing evidence/atlas_catalog.json")
    bench = sub.add_parser(
        "benchmark",
        help="Run the 24-family silent-failure diagnostic probe suite across Principles 1–4 & B0",
    )
    bench.add_argument(
        "--principle",
        default="all",
        choices=("all", "P1", "P2", "P3", "P4", "B0"),
        help="Filter benchmark to a specific principle (default: all)",
    )
    bench.add_argument(
        "--live",
        action="store_true",
        help="Also run live canary probes against AIDD tools installed in the current environment",
    )
    bench.add_argument("--out", type=Path, default=None, help="Optional JSON output report path")
    for command in (boundary, mdp, top, sdf, lammps_p, psi4_p, summary, bench):
        command.add_argument("--json", action="store_true", help="Emit machine-readable JSON")
    args = parser.parse_args(argv)
    if args.command == "doctor":
        return cmd_doctor(args.out)
    if args.command == "benchmark":
        from .benchmark import run_live_toolchain_probes, run_probe_benchmark

        payload = run_probe_benchmark(principle_filter=args.principle)
        if args.live:
            payload["live_environment_probes"] = run_live_toolchain_probes()
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if args.json:
            print(json.dumps(payload, ensure_ascii=False))
        else:
            comp = payload["overall_comparison"]
            ab = comp["atlas_probe_bench"]
            ex = comp["exit_and_finite"]
            rf = comp["ref_free_geometry"]
            sc = comp["self_confidence"]
            lat = payload["latency_summary_ms"]
            print(
                f"aidd-integrity diagnostic probes v{payload['schema_version']} :: {payload['n_families']} probe families :: "
                f"{payload['n_cases_total']} cases ({payload['n_fault_positives']} faults, {payload['n_clean_negatives']} clean controls)"
            )
            print(f"  Exit & Finite Check        : Recall={ex['recall']:.1%}  Specificity={ex['specificity']:.1%}  MCC={ex['mcc']:.3f}")
            print(f"  Ref-Free Local Geometry    : Recall={rf['recall']:.1%}  Specificity={rf['specificity']:.1%}  MCC={rf['mcc']:.3f}")
            print(f"  Self-Confidence Filter     : Recall={sc['recall']:.1%}  Specificity={sc['specificity']:.1%}  MCC={sc['mcc']:.3f}")
            print(f"  Diagnostic Probes (Ours)   : Recall={ab['recall']:.1%}  Specificity={ab['specificity']:.1%}  MCC={ab['mcc']:.3f}")
            print(f"  Latency                    : median={lat['median_per_case_ms']:.4f} ms/case  total={lat['total_suite_ms']:.2f} ms")
            if args.live and "live_environment_probes" in payload:
                lv = payload["live_environment_probes"]
                print(
                    f"  Live Environment Canaries  : {lv['n_executed']}/{lv['n_total_live_probes']} executed, "
                    f"{lv['n_live_silent_bugs_caught']} live bugs caught, {lv['n_uncaught']} uncaught"
                )
        ab_cm = payload["overall_comparison"]["atlas_probe_bench"]
        return 0 if (ab_cm["recall"] == 1.0 and ab_cm["specificity"] == 1.0) else 1
    try:
        if args.command == "campaign":
            from .campaign import run_campaign

            return run_campaign(args.root, check=args.check)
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
