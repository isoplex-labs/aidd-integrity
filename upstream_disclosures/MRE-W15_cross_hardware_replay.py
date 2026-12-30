#!/usr/bin/env python3
"""Embargoed W15 offline integrity check & multi-architecture replay wrapper.

Default offline mode verifies SHA-256 digests and prints cross-architecture parity
summaries from evidence/codex_w15/. Architecture-agnostic CUDA runners reside under
evidence/codex_w15/replay/ for Phase 2 (L4 / A100 / H100) expansion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W15_DIR = ROOT / "evidence" / "codex_w15"


def verify_manifest(w15_dir: Path) -> int:
    manifest = w15_dir / "SHA256SUMS"
    if not manifest.is_file():
        print(f"MISSING MANIFEST: {manifest}", file=sys.stderr)
        return 1
    checked = 0
    errors = 0
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        path = w15_dir / rel.strip()
        if not path.is_file():
            print(f"MISSING: {rel}", file=sys.stderr)
            errors += 1
            continue
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            print(f"MISMATCH: {rel} ({actual[:12]} != {expected[:12]})", file=sys.stderr)
            errors += 1
        checked += 1
    if errors:
        print(f"W15 VERIFY FAILED: {errors} error(s) in {checked} entries", file=sys.stderr)
        return 1
    print(f"W15 SHA256 OK: {checked} files verified under {w15_dir}")
    return 0


def summarize(w15_dir: Path) -> None:
    s = json.loads((w15_dir / "w15_summary_cross_hardware.json").read_text(encoding="utf-8"))
    ind = s["w15a_inductor"]["rows"]
    print(f"Inductor rows: {len(ind)}")
    for r in ind:
        if r["slots"] == 1:
            print(f"  {r['arch']:42s} {r['op']:15s} B={r['block']} nc={r['noncancel_count']}/{r['n_pairs']} mask={r['mask']}")
    sm = s["w15b_boltz"]["same_mode_summary"]
    print(f"Boltz-2 same-mode cross-GPU rows: {len(sm)}")
    for r in sm:
        print(
            f"  {r['arch']:10s} {r['mode']:6s} s={r['seed']} flips={r['top1_flips']}/{r['n_targets']} "
            f"vsBW_DQ_med={r['median_vs_bw_DockQ']:.4f} vsBW_LRMSD_med={r['median_vs_bw_LRMSD_A']:.4f}A"
        )
    wa = s["w15b_boltz"]["within_arch_summary"]
    print(f"Boltz-2 within-arch vs own FP32 rows: {len(wa)}")
    for r in wa:
        print(
            f"  {r['arch']:10s} {r['mode']:6s} s={r['seed']} col={r['collapses_vs_own_fp32']}/{r['n_samples']} "
            f"bw={r['bw_collapses_vs_bw_fp32']} shared={r['shared_collapses']}"
        )
    print(
        f"OpenMM rows: {len(s['w15c_openmm']['rows'])}, "
        f"GPU4PySCF stream rows: {len(s['w15c_qm']['stream_rows'])}, "
        f"cuEq L=100->101 rows: {len(s['w15c_cueq_boundary']['rows'])}"
    )
    print("MLIP OMOL fp32_default / fp32_raw (all finite geometries scored, zero OOM skips):")
    for r in s["w15a_mlip"]["summary_rows"]:
        if r["model"] == "omol" and r["regime"] in ("fp32_default", "fp32_raw"):
            print(
                f"  {r['arch']:10s} {r['regime']:13s} scored={r['n_scored']}/{r['n_total']} ({r['fp64_ref_source']}) "
                f"raw_br={r['breaches_raw_gt1']}/{r['n_scored']} max={r['max_abs_err_vs_fp64_kcal']:.4g} "
                f"({r['worst_raw_id']}, {r['worst_raw_n_atoms']}) | r64_br={r['breaches_r64_gt1']} r64_max={r['max_abs_err_r64_kcal']:.4g}"
            )
    print("GPU4PySCF non-blocking gradient modes (gradient NB replay & gradient_first):")
    for r in s["w15c_qm"]["stream_rows"]:
        if r["stream"] in ("gradient", "gradient_first"):
            mg = f"{r['max_grad_err_Eh_bohr']:.3e}" if r.get("max_grad_err_Eh_bohr") is not None else "—"
            print(
                f"  {r['arch']:15s} {r['stream']:15s} n={r['n_inputs']:2d} "
                f"silent_bad={r['silent_bad_grad']:2d} exc={r['exceptions']:2d} max_dGrad={mg}"
            )
    print("MACE-OFF23 cuEq warmed summary (Rivaroxaban-0 47-atom cold JIT quarantined):")
    for w in s["w15a_mace_cueq"].get("warmed_summary", []):
        print(
            f"  {w['arch']:10s} {w['dtype']:7s} warmed={w['atoms_list']} "
            f"speedup={w['speedup_min']:.2f}-{w['speedup_max']:.2f}x max|dE|={w['max_abs_dE_kcal_mol']:.4g}"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", nargs="?", default="verify", choices=["verify", "summary"])
    args = ap.parse_args()
    rc = verify_manifest(W15_DIR)
    if rc == 0 and args.action == "summary":
        summarize(W15_DIR)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
