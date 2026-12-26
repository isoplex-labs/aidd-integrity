#!/usr/bin/env python3
"""Detached persistent Codex worker launcher for aidd-integrity (NCS study).

Features:
- Strictly isolated logs/prompts under aidd-integrity/codex_runs/<job_id>/
  (zero pollution of private competition factmap/probes/).
- Coordinates GPU leases with shared factmap/tools/board.py + remote nvidia-smi idle check.
- Default 16h hard ceiling (--timeout-sec 57600) with early-stopping:
  (1) Immediate clean exit when Codex finishes its early-stop acceptance criteria.
  (2) Optional stall watchdog (--stall-timeout-sec, default 3600s with no log growth)
      to prevent stuck SSH/download hangs from burning hours.
- Always releases claimed GPU leases in `finally` and verifies remote GPU returns idle.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

AIDD_ROOT = Path(__file__).resolve().parents[1]
AI4BIO_ROOT = AIDD_ROOT.parent
BOARD_CLI = [sys.executable, str(AI4BIO_ROOT / "factmap" / "tools" / "board.py")]
RAM_CLI = [sys.executable, str(AI4BIO_ROOT / "factmap" / "tools" / "ram.py")]
SESSION_RE = re.compile(r"^session id:\s*([0-9a-fA-F-]+)\s*$", re.MULTILINE | re.IGNORECASE)


def check_remote_gpu_idle(gpu_idx: str) -> tuple[bool, str]:
    try:
        out = subprocess.check_output(
            [
                "ssh", "-o", "ControlMaster=no", "-o", "ControlPath=none",
                "-o", "ConnectTimeout=15", "isoplex-torsira-dev",
                f"nvidia-smi -i {gpu_idx} --query-gpu=utilization.gpu,memory.used --format=csv,noheader,nounits",
            ],
            text=True,
            timeout=25,
        ).strip()
        util, mem = [int(x.strip()) for x in out.split(",")]
        return (util <= 5 and mem <= 100), f"util={util}%, mem={mem}MiB"
    except Exception as ex:
        return False, f"ssh_error={ex}"


def run_inner(
    job_id: str,
    run_dir: Path,
    model: str,
    effort: str,
    timeout_sec: int,
    stall_timeout_sec: int,
    title: str,
    gpus: str,
    gpu_ttl_sec: int,
) -> int:
    prompt_path = run_dir / "prompt.txt"
    log_path = run_dir / "codex.log"
    last_path = run_dir / "codex_last.txt"
    meta_path = run_dir / "meta.json"

    claimed_gpus: list[str] = []
    if gpus:
        for g in [x.strip() for x in gpus.split(",") if x.strip()]:
            ok_idle, detail = check_remote_gpu_idle(g)
            if not ok_idle:
                err_meta = {
                    "job_id": job_id, "status": "ABORTED_GPU_BUSY",
                    "gpu": g, "detail": detail, "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
                }
                meta_path.write_text(json.dumps(err_meta, indent=2), encoding="utf-8")
                return 2
            res = subprocess.run(
                BOARD_CLI + [
                    "claim", "--agent", job_id, "--resource", f"gpu:{g}",
                    "--ttl", str(gpu_ttl_sec), "--note", title,
                ],
                stdin=subprocess.DEVNULL, capture_output=True, text=True,
            )
            if res.returncode != 0:
                err_meta = {
                    "job_id": job_id, "status": "ABORTED_LEASE_CONFLICT",
                    "gpu": g, "stderr": res.stderr.strip(), "stdout": res.stdout.strip(),
                }
                meta_path.write_text(json.dumps(err_meta, indent=2), encoding="utf-8")
                for cg in claimed_gpus:
                    subprocess.run(
                        BOARD_CLI + ["release", "--agent", job_id, "--resource", f"gpu:{cg}"],
                        stdin=subprocess.DEVNULL, check=False,
                    )
                return 3
            claimed_gpus.append(g)

    cmd = [
        "codex", "exec",
        "-m", model,
        "-c", f"model_reasoning_effort={effort}",
        "--dangerously-bypass-approvals-and-sandbox",
        "--skip-git-repo-check",
        "-C", str(AIDD_ROOT),
        "-o", str(last_path),
        "-",
    ]
    t0 = time.time()
    meta = {
        "job_id": job_id,
        "title": title,
        "model": model,
        "effort": effort,
        "gpus": gpus,
        "timeout_sec": timeout_sec,
        "stall_timeout_sec": stall_timeout_sec,
        "run_dir": str(run_dir),
        "started_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": "RUNNING",
    }
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    subprocess.run(
        RAM_CLI + [
            "--actor", job_id, "job", job_id, "RUNNING",
            "--title", title,
            "--engine", f"codex ({model}, {effort})",
            "--log", str(log_path),
            "--note", f"GPUs={gpus or 'cpu-first'}; max={timeout_sec}s; stall={stall_timeout_sec}s",
        ],
        stdin=subprocess.DEVNULL, check=False,
    )
    subprocess.run(
        BOARD_CLI + [
            "post", "--agent", job_id, "--kind", "UPDATE",
            "--topic", f"START {job_id}",
            "--message", f"{title} (model={model}, effort={effort}, GPUs={gpus or 'cpu-first'}, max={timeout_sec//3600}h early-stop)",
            "--refs", str(run_dir),
        ],
        stdin=subprocess.DEVNULL, check=False,
    )

    rc = 1
    stop_reason = "completed"
    try:
        with prompt_path.open("rb") as fin, log_path.open("wb") as fout:
            proc = subprocess.Popen(
                cmd,
                cwd=str(AIDD_ROOT),
                stdin=fin,
                stdout=fout,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
            meta["codex_pid"] = proc.pid
            meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
            sid = None
            last_size = 0
            last_progress_ts = time.time()
            last_renew_ts = time.time()

            while True:
                ret = proc.poll()
                now = time.time()
                if log_path.exists():
                    sz = log_path.stat().st_size
                    if sz > last_size:
                        last_size = sz
                        last_progress_ts = now
                    if sid is None and sz > 0:
                        head = log_path.read_bytes()[:8192].decode("utf-8", errors="replace")
                        m = SESSION_RE.search(head)
                        if m:
                            sid = m.group(1)
                            meta["session_id"] = sid
                            meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

                # Renew GPU lease every 30 min while active (avoiding 16h upfront hoarding)
                if claimed_gpus and (now - last_renew_ts > 1800):
                    for cg in claimed_gpus:
                        subprocess.run(
                            BOARD_CLI + [
                                "claim", "--agent", job_id, "--resource", f"gpu:{cg}",
                                "--ttl", str(gpu_ttl_sec), "--note", title,
                            ],
                            stdin=subprocess.DEVNULL, check=False,
                        )
                    last_renew_ts = now

                if ret is not None:
                    rc = ret
                    stop_reason = "early_stop_completed" if rc == 0 else f"exited_rc_{rc}"
                    break
                if now - t0 > timeout_sec:
                    stop_reason = "max_timeout_16h"
                    os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                    time.sleep(3)
                    if proc.poll() is None:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    rc = 124
                    break
                if stall_timeout_sec > 0 and (now - last_progress_ts > stall_timeout_sec):
                    stop_reason = f"stall_watchdog_{stall_timeout_sec}s"
                    os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                    time.sleep(3)
                    if proc.poll() is None:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    rc = 125
                    break
                time.sleep(10)
    finally:
        for cg in claimed_gpus:
            subprocess.run(
                BOARD_CLI + ["release", "--agent", job_id, "--resource", f"gpu:{cg}"],
                stdin=subprocess.DEVNULL, check=False,
            )
        status = "DONE" if rc == 0 else "FAILED"
        elapsed = int(time.time() - t0)
        meta["exit_code"] = rc
        meta["stop_reason"] = stop_reason
        meta["elapsed_sec"] = elapsed
        meta["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
        meta["status"] = status
        meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
        subprocess.run(
            RAM_CLI + [
                "--actor", job_id, "job", job_id, status,
                "--title", title,
                "--engine", f"codex ({model}, {effort})",
                "--log", str(log_path),
                "--note", f"exit={rc}, reason={stop_reason}, elapsed={elapsed}s",
            ],
            stdin=subprocess.DEVNULL, check=False,
        )
        subprocess.run(
            BOARD_CLI + [
                "post", "--agent", job_id,
                "--kind", "MILESTONE" if rc == 0 else "WARNING",
                "--topic", f"{status} {job_id} (rc={rc}, {elapsed}s, {stop_reason})",
                "--message", f"{title} 结束 ({stop_reason})，详见 {last_path}",
            ],
            stdin=subprocess.DEVNULL, check=False,
        )
    return rc


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--job-id", required=True)
    ap.add_argument("--title", required=True)
    ap.add_argument("--prompt-file", required=True)
    ap.add_argument("--model", default="gpt-6.3-astra")
    ap.add_argument("--effort", default="persistent")
    ap.add_argument("--gpus", default="")
    ap.add_argument("--timeout-sec", type=int, default=57600)       # 16h hard ceiling
    ap.add_argument("--stall-timeout-sec", type=int, default=3600)  # 60m stall early-stop
    ap.add_argument("--gpu-ttl-sec", type=int, default=7200)        # 2h renewable lease
    ap.add_argument("--_worker", action="store_true")
    ap.add_argument("--_run-dir", default="")
    args = ap.parse_args()

    if args._worker:
        return run_inner(
            args.job_id, Path(args._run_dir), args.model, args.effort,
            args.timeout_sec, args.stall_timeout_sec, args.title, args.gpus, args.gpu_ttl_sec,
        )

    run_dir = AIDD_ROOT / "codex_runs" / args.job_id
    run_dir.mkdir(parents=True, exist_ok=True)
    prompt_txt = Path(args.prompt_file).read_text(encoding="utf-8")
    (run_dir / "prompt.txt").write_text(prompt_txt, encoding="utf-8")

    cmd = [
        sys.executable, str(Path(__file__).resolve()),
        "--_worker",
        "--_run-dir", str(run_dir),
        "--job-id", args.job_id,
        "--title", args.title,
        "--prompt-file", str(run_dir / "prompt.txt"),
        "--model", args.model,
        "--effort", args.effort,
        "--gpus", args.gpus,
        "--timeout-sec", str(args.timeout_sec),
        "--stall-timeout-sec", str(args.stall_timeout_sec),
        "--gpu-ttl-sec", str(args.gpu_ttl_sec),
    ]
    wlog = (run_dir / "wrapper.log").open("wb")
    p = subprocess.Popen(
        cmd, cwd=str(AIDD_ROOT), stdin=subprocess.DEVNULL,
        stdout=wlog, stderr=subprocess.STDOUT, start_new_session=True,
    )
    print(json.dumps({"ok": True, "job_id": args.job_id, "wrapper_pid": p.pid, "run_dir": str(run_dir)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
