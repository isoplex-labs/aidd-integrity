#!/usr/bin/env python3
"""Parameterized W15 Phase 2 orchestrator for L4 (sm_89) / H100 (sm_90) / A100 (sm_80)."""
import os
import subprocess
import time
from pathlib import Path

OUT = Path("/content/w15/out")
DATA = Path("/content/w15/data")
CACHE = Path("/content/w15/cache")
SCR = Path("/content/w15/scripts")
OUT.mkdir(parents=True, exist_ok=True)

ARCH = os.environ["W15_ARCH"]        # e.g., l4_sm89 or h100_sm90
TAG = os.environ["W15_TAG"]          # e.g., l4 or h100
BOLTZ_MODES = os.environ.get("W15_BOLTZ_MODES", "fp32,bf16,medium,fp8")
OMM_DOUBLE_STEPS = os.environ.get("W15_OMM_DOUBLE_STEPS", "10000")
TARGETS = "9HO4,2P49,7D4B,2PTC,6XGU,1WEJ,8K4Q,1VFB,8RP8,7EOW,1A22,1AHW,1IRA,9GOX,8CR8"

def run_step(label, cmd, env=None):
    print(f"\n========== [{label}] ==========", flush=True)
    t0 = time.time()
    e = dict(os.environ)
    if env:
        e.update(env)
    p = subprocess.run(cmd, env=e, text=True, capture_output=True)
    dt = time.time() - t0
    if p.stdout:
        print(p.stdout[-4000:], flush=True)
    if p.returncode != 0:
        print(f"!!! FAILED rc={p.returncode} ({dt:.1f}s) !!!\n" + (p.stderr or "")[-2500:], flush=True)
    else:
        print(f"[DONE {label} in {dt:.1f}s]", flush=True)
    return p.returncode

# 0. Fingerprints
run_step("fp_sys", ["python3", str(SCR/"w15_fingerprint.py"), "--arch", ARCH, "--label", f"{TAG}_sys_torch214", "--out", str(OUT/f"fp_{TAG}_sys.json")])
for v, lbl in [("mlip", f"{TAG}_mlip_torch211"), ("omol", f"{TAG}_omol_0318"), ("qm", f"{TAG}_qm_gpu4pyscf"), ("md", f"{TAG}_md_openmm"), ("boltz", f"{TAG}_boltz221"), ("cueq", f"{TAG}_cueq0141")]:
    py = f"/content/venvs/{v}/bin/python"
    if os.path.exists(py):
        run_step(f"fp_{v}", [py, str(SCR/"w15_fingerprint.py"), "--arch", ARCH, "--label", lbl, "--out", str(OUT/f"fp_{TAG}_{v}.json")])

# 1. W15-B2 Boltz-2 seed=12011 (HIGHEST PRIORITY: full 15/15 W11 targets incl. native FP8 on sm_89+!)
run_step("boltz_12011", [
    "/content/venvs/boltz/bin/python", str(SCR/"w15_b_boltz2_crosshw.py"),
    "--arch", ARCH, "--label", f"{TAG}_boltz221_s12011_{BOLTZ_MODES}",
    "--panel", str(DATA/"w15b_w11_panel.json"), "--targets", TARGETS,
    "--modes", BOLTZ_MODES, "--seed", "12011", "--steps", "200", "--cycles", "3", "--samples", "3",
    "--cache", str(CACHE/"boltz"), "--work", "/content/w15/boltz_work", "--out-dir", str(OUT/"w15b_boltz"),
])

# 2. W15-A Inductor (torch 2.14.1+cu130 AND version-matched torch 2.11.0+cu128)
run_step("inductor_torch214", ["python3", str(SCR/"w15_a_mlip_and_inductor.py"), "--mode", "inductor", "--arch", ARCH, "--label", f"{TAG}_torch2.14.1+cu130_triton3.8", "--out", str(OUT/f"w15a_inductor_{TAG}_torch214.json")])
run_step("inductor_torch211", ["/content/venvs/mlip/bin/python", str(SCR/"w15_a_mlip_and_inductor.py"), "--mode", "inductor", "--arch", ARCH, "--label", f"{TAG}_torch2.11.0+cu128", "--out", str(OUT/f"w15a_inductor_{TAG}_torch211.json")])

# 3. W15-A MLIP 48-point ladder
run_step("mace_off", ["/content/venvs/mlip/bin/python", str(SCR/"w15_a_mlip_and_inductor.py"), "--mode", "mace_off", "--arch", ARCH, "--geom", str(DATA/"w15a_w13_ladder.json"), "--model-path", str(CACHE/"MACE-OFF23_small.model"), "--precisions", "fp64,fp32_raw,bf16_raw,fp16_raw", "--out", str(OUT/f"w15a_mace_off_{TAG}.json")])
run_step("aimnet2", ["/content/venvs/mlip/bin/python", str(SCR/"w15_a_mlip_and_inductor.py"), "--mode", "aimnet2", "--arch", ARCH, "--geom", str(DATA/"w15a_w13_ladder.json"), "--model-path", str(CACHE/"aimnet2_wb97m_d3_0.pt"), "--precisions", "fp64,fp32_native,bf16_autocast,fp16_autocast", "--out", str(OUT/f"w15a_aimnet2_{TAG}.json")])
run_step("mace_omol", ["/content/venvs/omol/bin/python", str(SCR/"w15_a_mlip_and_inductor.py"), "--mode", "mace_omol", "--arch", ARCH, "--geom", str(DATA/"w15a_w13_ladder.json"), "--model-path", str(CACHE/"MACE-omol-0-extra-large-1024.model"), "--precisions", "fp64,fp32_raw,fp32_default,bf16_raw,fp16_raw", "--out", str(OUT/f"w15a_mace_omol_{TAG}.json")])

# 4. W15-A2 cuEquivariance MACE acceleration
run_step("mace_cueq_accel", ["/content/venvs/mlip/bin/python", str(SCR/"w15_a_cueq_accel.py"), "--arch", ARCH, "--geom", str(DATA/"w15a_w13_ladder.json"), "--model-path", str(CACHE/"MACE-OFF23_small.model"), "--out", str(OUT/f"w15a_mace_cueq_{TAG}.json")])

# 5. W15-C3 cuEquivariance L=100->101 determinism boundary
run_step("cueq_l100_101", ["/content/venvs/cueq/bin/python", str(SCR/"w15_c_cueq_l100_101.py"), "--arch", ARCH, "--label", f"{TAG}_cueq0141", "--repeats", "30", "--out", str(OUT/f"w15c_cueq_l100_101_{TAG}.json")])

# 6. W15-C1 OpenMM 1UBQ matched-start NVE
run_step("openmm_1ubq", ["/content/venvs/md/bin/python", str(SCR/"w15_c_openmm_1ubq.py"), "--arch", ARCH, "--pdb", str(CACHE/"1UBQ.pdb"), "--meta-json", str(DATA/"w15c_1ubq_meta.json"), "--starts-gz", str(DATA/"w15c_1ubq_starts.csv.gz"), "--steps-single", "50000", "--steps-mixed", "50000", "--steps-double", OMM_DOUBLE_STEPS, "--out", str(OUT/f"w15c_openmm_1ubq_{TAG}.json"), "--trace-csv", str(OUT/f"w15c_openmm_1ubq_{TAG}_trace.csv")])

# 7. W15-C2 GPU4PySCF 10-pair DF4 + 24 isolated nonblocking CuPy stream trials
QM_CPU_PAIRS = os.environ.get("W15_QM_CPU_PAIRS", "Fluorouracil,Aspirin,Cyclophosphamide")
qm_cmd = ["/content/venvs/qm/bin/python", str(SCR/"w15_c_gpu4pyscf.py"), "--arch", ARCH, "--fixtures", str(DATA/"w15c_w6_fixtures.json"), "--stream-pairs", "Fluorouracil,Aspirin", "--out", str(OUT/f"w15c_gpu4pyscf_{TAG}.json")]
if QM_CPU_PAIRS != "ALL":
    qm_cmd += ["--cpu-pairs", QM_CPU_PAIRS]
run_step("gpu4pyscf", qm_cmd)

# 8. W15-B2 Boltz-2 seed=12012 (full 15/15 W11 targets for exact multi-seed precision variance!)
run_step("boltz_12012_full15", [
    "/content/venvs/boltz/bin/python", str(SCR/"w15_b_boltz2_crosshw.py"),
    "--arch", ARCH, "--label", f"{TAG}_boltz221_s12012_{BOLTZ_MODES}",
    "--panel", str(DATA/"w15b_w11_panel.json"), "--targets", TARGETS,
    "--modes", BOLTZ_MODES, "--seed", "12012", "--steps", "200", "--cycles", "3", "--samples", "3",
    "--cache", str(CACHE/"boltz"), "--work", "/content/w15/boltz_work", "--out-dir", str(OUT/"w15b_boltz"),
])

print(f"\n=== ALL_PHASE2_{TAG.upper()}_DONE ===", flush=True)
