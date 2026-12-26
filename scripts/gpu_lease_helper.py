#!/usr/bin/env python3
"""Safe atomic GPU acquisition & release helper for CPU-first Codex workers.

Usage:
  python3 scripts/gpu_lease_helper.py acquire --agent codex-ncs-w2-dock-chem --ttl 2400 --note "Uni-Dock replay" [--candidates 7,5,0,6] [--wait-sec 1800]
  python3 scripts/gpu_lease_helper.py release --agent codex-ncs-w2-dock-chem --gpu 7
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

AI4BIO_ROOT = Path(__file__).resolve().parents[2]
BOARD_CLI = [sys.executable, str(AI4BIO_ROOT / "factmap" / "tools" / "board.py")]


def remote_gpu_stats() -> dict[int, tuple[int, int]]:
    out = subprocess.check_output(
        [
            "ssh", "-o", "ControlMaster=no", "-o", "ControlPath=none",
            "-o", "ConnectTimeout=15", "isoplex-torsira-dev",
            "nvidia-smi --query-gpu=index,utilization.gpu,memory.used --format=csv,noheader,nounits",
        ],
        text=True,
        timeout=25,
    )
    stats: dict[int, tuple[int, int]] = {}
    for ln in out.strip().splitlines():
        idx, util, mem = [int(x.strip()) for x in ln.split(",")]
        stats[idx] = (util, mem)
    return stats


def active_leases() -> dict[str, dict]:
    now = time.time()
    data = json.loads(subprocess.check_output(BOARD_CLI + ["read", "--limit", "1"], text=True))
    res = {}
    for l in data.get("leases", []):
        if l.get("expires_at", 0) > now:
            res[l["resource"]] = l
    return res


def cmd_acquire(args: argparse.Namespace) -> int:
    cands = [int(x.strip()) for x in args.candidates.split(",") if x.strip()]
    deadline = time.time() + args.wait_sec
    while True:
        leases = active_leases()
        try:
            stats = remote_gpu_stats()
        except Exception as ex:
            print(f"[gpu_helper] ssh check error: {ex}", file=sys.stderr)
            if time.time() >= deadline:
                return 1
            time.sleep(20)
            continue

        for g in cands:
            # Respect day/night policy: do not touch gpu:2 or gpu:3 before 20:00 local time
            hour = int(time.strftime("%H"))
            if g in (2, 3) and 10 <= hour < 20:
                continue
            if f"gpu:{g}" in leases:
                continue
            util, mem = stats.get(g, (100, 99999))
            if util <= 5 and mem <= 100:
                r = subprocess.run(
                    BOARD_CLI + [
                        "claim", "--agent", args.agent, "--resource", f"gpu:{g}",
                        "--ttl", str(args.ttl), "--note", args.note,
                    ],
                    capture_output=True, text=True,
                )
                if r.returncode == 0:
                    print(json.dumps({"acquired_gpu": g, "util": util, "mem_mib": mem, "ttl": args.ttl}))
                    return 0
        if time.time() >= deadline:
            print(json.dumps({"acquired_gpu": None, "error": "timeout_waiting_for_idle_gpu"}))
            return 1
        time.sleep(30)


def cmd_release(args: argparse.Namespace) -> int:
    subprocess.run(BOARD_CLI + ["release", "--agent", args.agent, "--resource", f"gpu:{args.gpu}"], check=False)
    stats = remote_gpu_stats()
    util, mem = stats.get(int(args.gpu), (-1, -1))
    print(json.dumps({"released_gpu": int(args.gpu), "util": util, "mem_mib": mem}))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_acq = sub.add_parser("acquire")
    p_acq.add_argument("--agent", required=True)
    p_acq.add_argument("--ttl", type=int, default=3600)
    p_acq.add_argument("--note", default="aidd-integrity GPU stage")
    p_acq.add_argument("--candidates", default="7,5,0,6,2,3")
    p_acq.add_argument("--wait-sec", type=int, default=3600)
    p_rel = sub.add_parser("release")
    p_rel.add_argument("--agent", required=True)
    p_rel.add_argument("--gpu", required=True)
    args = ap.parse_args()
    return cmd_acquire(args) if args.cmd == "acquire" else cmd_release(args)


if __name__ == "__main__":
    raise SystemExit(main())
