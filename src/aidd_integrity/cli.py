"""Command-line interface for aidd-integrity diagnostics and audits."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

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


def main() -> int:
    parser = argparse.ArgumentParser(prog="aidd-integrity", description="Full-stack AIDD integrity diagnostic CLI")
    sub = parser.add_subparsers(dest="command", required=True)
    p_doc = sub.add_parser("doctor", help="Run five-layer synthetic & environment integrity probes")
    p_doc.add_argument("--out", type=Path, default=None, help="Optional JSON report path")
    campaign = sub.add_parser("campaign", help="Replay the four archived public benchmark stages")
    campaign.add_argument("--root", type=Path, default=Path.cwd(), help="Repository root")
    campaign.add_argument("--check", action="store_true", help="Check stored JSON without writing")
    args = parser.parse_args()
    if args.command == "doctor":
        return cmd_doctor(args.out)
    if args.command == "campaign":
        from .campaign import run_campaign

        return run_campaign(args.root, check=args.check)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
