#!/usr/bin/env python3
"""Offline W15 cross-architecture comparator against frozen Blackwell (sm_120) base.

Reuses W11's exact contact / Kabsch / DockQ math (imported read-only from MRE-W11).
Compares Turing (t4_sm75), Ampere (a100_sm80), and Ada (l4_sm89) against frozen
Blackwell (sm_120) with strict seed-matched and mode-matched pairing.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import importlib.util
import json
import math
import statistics
from pathlib import Path

import numpy as np

KCAL = 23.06054783061903
H2KCAL = 627.5094740631


def load_w11_helpers(repo: Path):
    spec = importlib.util.spec_from_file_location(
        "mre_w11", repo / "upstream_disclosures" / "MRE-W11_abag_decoy_and_precision_pareto.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def summarize_w15a_inductor(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w3 = json.loads((repo / "evidence/codex_w3/w3_inductor_modular_noncancel.json").read_text())
    rows = []
    for r in w3["runs"]:
        rows.append(
            dict(
                arch="blackwell_sm120",
                gpu=w3["device"],
                torch=w3["torch"],
                triton=w3["triton"],
                cuda=w3["cuda"],
                op=r["op"],
                variant=r["variant"],
                slots=r["slots"],
                block=r["block_from_calibration"],
                noncancel_count=r["noncancel_count"],
                n_pairs=r["n_pairs"],
                mask=",".join(k["mask"] for k in r["triton"]),
                grad_max_abs_err=r["grad_max_abs_err"],
                all_length_match=r["all_length_predictions_match"],
                all_pair_match=r["all_pair_predictions_match"],
            )
        )
    for arch, adir in arch_dirs.items():
        for jf in sorted(adir.glob("w15a_inductor_*.json")):
            d = json.loads(jf.read_text())
            for r in d["runs"]:
                rows.append(
                    dict(
                        arch=f"{arch} ({d['label']})",
                        gpu=d["device"],
                        torch=d["torch"],
                        triton=d["triton"],
                        cuda=d["cuda"],
                        op=r["op"],
                        variant=r["variant"],
                        slots=r["slots"],
                        block=r["block_from_calibration"],
                        noncancel_count=r["noncancel_count"],
                        n_pairs=r["n_pairs"],
                        mask=",".join(k["mask"] for k in r["triton"]),
                        grad_max_abs_err=r["grad_max_abs_err"],
                        all_length_match=r["all_length_predictions_match"],
                        all_pair_match=r["all_pair_predictions_match"],
                    )
                )
    return {"rows": rows}


def summarize_w15a_mlip(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w13 = json.loads((repo / "evidence/codex_w13/w13_forward_observations.json").read_text())
    w13_nc = json.loads((repo / "evidence/codex_w13/w13_preregistered_ncrit.json").read_text())
    w13_geom = json.loads((repo / "evidence/codex_w13/w13_geometries.json").read_text())
    structs = w13_geom["structures"]

    bw: dict[tuple[str, str, str], dict] = {}
    bw_fp64: dict[tuple[str, str], dict] = {}
    for r in w13["records"]:
        obs = r["observations"][0]
        bw[(r["model"], r["regime"], r["id"])] = obs
        if r["regime"] == "fp64":
            bw_fp64[(r["model"], r["id"])] = obs

    def exact_ckpt_e0(model_key: str, rec: dict) -> float:
        table = w13_nc["checkpoints"][model_key]["atomic_eV"]
        g = structs[rec["name"]]
        zs = list(g["Z"]) + [8, 1, 1] * int(rec["waters"])
        return math.fsum(float(table[str(z)]) for z in zs)

    summary_rows = []
    for arch, adir in arch_dirs.items():
        for model_key, pat in [
            ("off", "w15a_mace_off_*.json"),
            ("omol", "w15a_mace_omol_*.json"),
            ("aim", "w15a_aimnet2_*.json"),
        ]:
            candidates = sorted(adir.glob(pat))
            if not candidates:
                continue
            d = json.loads(candidates[0].read_text())
            recs = d["records"]
            fp64_map = {
                r["id"]: r
                for r in recs
                if r["regime"] == "fp64" and r["status"] == "ok" and r.get("energy_finite")
            }
            ov_fp64_diffs = [
                abs(float(lr["energy_eV"]) - float(bw_fp64[(model_key, sid)]["energy_eV"])) * KCAL
                for sid, lr in fp64_map.items()
                if (model_key, sid) in bw_fp64
            ]
            local_vs_bw_fp64_max = max(ov_fp64_diffs) if ov_fp64_diffs else None
            for reg in sorted({r["regime"] for r in recs}):
                sub = [r for r in recs if r["regime"] == reg]
                errs_raw, errs_r64, errs_vs_bw_fp64, bw_diffs = [], [], [], []
                n_ok = n_nonfin = n_err = 0
                n_scored_local = n_scored_bw_fb = 0
                worst_raw: tuple[float, str, int] | None = None
                worst_r64: tuple[float, str, int] | None = None
                breach_details: list[dict] = []
                for r in sub:
                    if r["status"] != "ok":
                        n_err += 1
                        continue
                    if not r.get("energy_finite", False):
                        n_nonfin += 1
                        continue
                    n_ok += 1
                    lref = fp64_map.get(r["id"])
                    bref = bw_fp64.get((model_key, r["id"]))
                    if lref is not None:
                        e_ref = float(lref["energy_eV"])
                        n_scored_local += 1
                    elif bref is not None:
                        e_ref = float(bref["energy_eV"])
                        n_scored_bw_fb += 1
                    else:
                        raise KeyError(f"Missing both local and Blackwell W13 fp64 reference for {(arch, model_key, r['id'])}")
                    err_raw = abs(float(r["energy_eV"]) - e_ref) * KCAL
                    errs_raw.append(err_raw)
                    if worst_raw is None or err_raw > worst_raw[0]:
                        worst_raw = (err_raw, r["id"], int(r["n_atoms"]))
                    if err_raw > 1.0:
                        breach_details.append(
                            dict(id=r["id"], n_atoms=int(r["n_atoms"]), abs_err_kcal_mol=round(err_raw, 6))
                        )
                    if bref is not None:
                        errs_vs_bw_fp64.append(abs(float(r["energy_eV"]) - float(bref["energy_eV"])) * KCAL)
                    if r.get("full_finite", False) and model_key in ("off", "omol"):
                        t_vals = r.get("terms_eV", {})
                        if all(isinstance(v, (int, float)) and math.isfinite(v) for v in t_vals.values()):
                            # Always use un-narrowed FP64 checkpoint E0 (guards against post-cast E0 leak & local FP64 OOMs)
                            e0_true = float(lref["E0_eV"]) if lref is not None else exact_ckpt_e0(model_key, r)
                            true_r64 = math.fsum([e0_true, *t_vals.values()])
                            er64 = abs(true_r64 - e_ref) * KCAL
                        else:
                            er64 = abs(float(r["full_readout_eV"]) - e_ref) * KCAL
                        errs_r64.append(er64)
                        if worst_r64 is None or er64 > worst_r64[0]:
                            worst_r64 = (er64, r["id"], int(r["n_atoms"]))
                    elif r.get("full_finite", False):
                        er64 = abs(float(r["full_readout_eV"]) - e_ref) * KCAL
                        errs_r64.append(er64)
                        if worst_r64 is None or er64 > worst_r64[0]:
                            worst_r64 = (er64, r["id"], int(r["n_atoms"]))
                    bw_obs = bw.get((model_key, reg, r["id"]))
                    if bw_obs is not None:
                        bw_diffs.append(abs(float(r["energy_eV"]) - float(bw_obs["energy_eV"])) * KCAL)
                # Guardrail: every finite evaluated geometry MUST be scored (zero silent OOM drops)
                assert len(errs_raw) == n_ok, (arch, model_key, reg, len(errs_raw), n_ok)
                if n_ok == 0:
                    ref_src = "none"
                elif n_scored_bw_fb == 0:
                    ref_src = "local_fp64"
                else:
                    ref_src = "local+bw_fp64"
                breach_details.sort(key=lambda x: x["abs_err_kcal_mol"], reverse=True)
                summary_rows.append(
                    dict(
                        arch=arch,
                        gpu=d["gpu_name"],
                        torch=d["torch"],
                        model=model_key,
                        regime=reg,
                        n_total=len(sub),
                        n_ok_finite=n_ok,
                        n_scored=len(errs_raw),
                        n_scored_local_fp64=n_scored_local,
                        n_scored_bw_fp64_fallback=n_scored_bw_fb,
                        fp64_ref_source=ref_src,
                        local_vs_bw_fp64_max_dE_kcal=local_vs_bw_fp64_max,
                        n_nonfinite=n_nonfin,
                        n_error=n_err,
                        median_abs_err_vs_fp64_kcal=statistics.median(errs_raw) if errs_raw else None,
                        max_abs_err_vs_fp64_kcal=max(errs_raw) if errs_raw else None,
                        worst_raw_id=worst_raw[1] if worst_raw else None,
                        worst_raw_n_atoms=worst_raw[2] if worst_raw else None,
                        breaches_raw_gt1=sum(x > 1.0 for x in errs_raw),
                        top_breaches=breach_details[:5],
                        median_abs_err_r64_kcal=statistics.median(errs_r64) if errs_r64 else None,
                        max_abs_err_r64_kcal=max(errs_r64) if errs_r64 else None,
                        worst_r64_id=worst_r64[1] if worst_r64 else None,
                        worst_r64_n_atoms=worst_r64[2] if worst_r64 else None,
                        breaches_r64_gt1=sum(x > 1.0 for x in errs_r64) if errs_r64 else None,
                        max_abs_err_vs_bw_fp64_kcal=max(errs_vs_bw_fp64) if errs_vs_bw_fp64 else None,
                        breaches_vs_bw_fp64_gt1=sum(x > 1.0 for x in errs_vs_bw_fp64) if errs_vs_bw_fp64 else 0,
                        n_vs_blackwell=len(bw_diffs),
                        median_cross_gpu_dE_kcal=statistics.median(bw_diffs) if bw_diffs else None,
                        max_cross_gpu_dE_kcal=max(bw_diffs) if bw_diffs else None,
                    )
                )
    return {"summary_rows": summary_rows}


def summarize_w15a_mace_cueq(arch_dirs: dict[str, Path]) -> dict:
    rows = []
    for arch, adir in arch_dirs.items():
        for jf in sorted(adir.glob("w15a_mace_cueq_*.json")):
            d = json.loads(jf.read_text())
            for r in d["runs"]:
                # w15_a_cueq_accel.py ran only 1 warmup call on the first geometry (Rivaroxaban-0, 47 atoms),
                # causing cold e3nn TorchScript JIT compilation over calls 2-3 to pollute its e3nn timing.
                cold = (r.get("id") == "Rivaroxaban-0" and int(r.get("n_atoms", 0)) == 47)
                rows.append(
                    dict(
                        arch=arch,
                        gpu=d["gpu_name"],
                        cueq=d["cuequivariance"],
                        cold_jit_warmup=cold,
                        warmup_calls=1,
                        timing_status="cold_jit_warmup_quarantined" if cold else "warmed",
                        **r,
                    )
                )
    warmed_summary = []
    for arch in sorted({r["arch"] for r in rows}):
        for dt in ("float32", "float64"):
            w = [r for r in rows if r["arch"] == arch and r["dtype"] == dt and not r["cold_jit_warmup"]]
            if not w:
                continue
            w.sort(key=lambda x: x["n_atoms"])
            spds = [r["speedup"] for r in w if r.get("speedup") is not None]
            warmed_summary.append(
                dict(
                    arch=arch,
                    dtype=dt,
                    n_warmed=len(w),
                    excluded_cold_ids=[r["id"] for r in rows if r["arch"] == arch and r["dtype"] == dt and r["cold_jit_warmup"]],
                    atoms_list=[r["n_atoms"] for r in w],
                    speedups_by_atoms={str(r["n_atoms"]): r["speedup"] for r in w},
                    speedup_min=min(spds) if spds else None,
                    speedup_max=max(spds) if spds else None,
                    max_abs_dE_kcal_mol=max(r["abs_dE_kcal_mol"] for r in w),
                    max_dF_kcal_mol_A=max(r["max_dF_kcal_mol_A"] for r in w),
                )
            )
    return {"rows": rows, "warmed_summary": warmed_summary}


def summarize_w15c_cueq_boundary(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w1 = json.loads((repo / "evidence/codex_w1/w1_cofold_silent_traps.json").read_text())
    rows = []
    for r in w1["kernels"]["padding_control"]:
        rows.append(
            dict(
                arch="blackwell_sm120",
                gpu=w1["kernels"]["raw"]["device"],
                cueq=w1["kernels"]["raw"]["cueq"],
                api_path="openfold3_wrapper",
                length=r["length"],
                route=r["route"],
                repeats=30,
                fwd_diff_vs_L100_torch=r["max_abs_relative_to_unpadded"]["forward"],
                dQ_diff_vs_L100_torch=r["max_abs_relative_to_unpadded"]["dQ"],
                dBias_diff_vs_L100_torch=r["max_abs_relative_to_unpadded"]["dBias"],
                fwd_changed_runs=r["differing_repeats"]["forward"],
                dQ_changed_runs=r["differing_repeats"]["dQ"],
                dBias_changed_runs=r["differing_repeats"]["dBias"],
                dBias_repeat_max_abs=None,
            )
        )
    for arch, adir in arch_dirs.items():
        for jf in sorted(adir.glob("w15c_cueq_l100_101_*.json")):
            d = json.loads(jf.read_text())
            for r in d["results"]:
                if r.get("status") != "ok":
                    rows.append(dict(arch=arch, gpu=d["gpu_name"], length=r["length"], route=r["route"], status=r.get("status"), error=r.get("error")))
                    continue
                cs = r["changed_summary"]
                rel = r["max_abs_relative_to_L100_torch"]
                rows.append(
                    dict(
                        arch=arch,
                        gpu=d["gpu_name"],
                        cueq=d["cuequivariance"],
                        api_path="cuequivariance_torch_direct",
                        length=r["length"],
                        route=r["route"],
                        repeats=d["repeats"],
                        fwd_diff_vs_L100_torch=rel["forward"],
                        dQ_diff_vs_L100_torch=rel["dQ"],
                        dBias_diff_vs_L100_torch=rel["dBias"],
                        fwd_changed_runs=cs["forward"]["changed_runs"],
                        dQ_changed_runs=cs["dQ"]["changed_runs"],
                        dBias_changed_runs=cs["dBias"]["changed_runs"],
                        dBias_repeat_max_abs=cs["dBias"]["max_abs"],
                    )
                )
    return {"rows": rows}


def summarize_w15c_openmm(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w4 = json.loads((repo / "evidence/codex_w4/w4_md_precision_pbc_pme.json").read_text())
    rows = []
    for mode, st in w4["openmm_nve"]["summary"].items():
        rows.append(
            dict(
                arch="blackwell_sm120",
                gpu="NVIDIA RTX PRO 5000 72GB Blackwell",
                openmm=w4["openmm_nve"]["runtime"],
                precision=mode,
                steps=w4["openmm_nve"]["steps"],
                n_reps=3,
                median_abs_slope_kJ_mol_ns=st["median_abs_drift_kJ_mol_ns"],
                signed_slopes=",".join(f"{x:+.2f}" for x in st["signed_drift_by_rep_kJ_mol_ns"]),
                median_rms_detrended=st["rms_detrended_kJ_mol"]["median"],
                median_ns_day=st["throughput_ns_day"]["median"],
            )
        )
    for arch, adir in arch_dirs.items():
        jfs = sorted(adir.glob("w15c_openmm_1ubq_*.json"))
        if not jfs:
            continue
        d = json.loads(jfs[0].read_text())
        for mode in ("single", "mixed", "double"):
            sub = [r for r in d["runs"] if r["precision"] == mode]
            if not sub:
                continue
            rows.append(
                dict(
                    arch=arch,
                    gpu=sub[0]["device"],
                    openmm=d["openmm"],
                    precision=mode,
                    steps=sub[0]["steps"],
                    n_reps=len(sub),
                    median_abs_slope_kJ_mol_ns=statistics.median(abs(r["slope_kJ_mol_ns"]) for r in sub),
                    signed_slopes=",".join(f"{r['slope_kJ_mol_ns']:+.2f}" for r in sub),
                    median_rms_detrended=statistics.median(r["rms_detrended_kJ_mol"] for r in sub),
                    median_ns_day=statistics.median(r["throughput_ns_day"] for r in sub),
                )
            )
    return {"rows": rows}


def summarize_w15c_qm(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w6 = json.loads((repo / "evidence/codex_w6/w6_gpu4pyscf_integrity.json").read_text())
    stream_rows = []
    for mode in ("default", "nonblocking", "sync", "blocking_launch", "gradient", "gradient_first"):
        v = w6["stream_summary"]["combined"][mode]
        cases = [rec[mode] for rec in w6["streams"]]
        n_outer_exc = sum(bool(x.get("exception")) for x in cases)
        n_outer_rc0 = sum((not x.get("exception")) and x.get("process_exit") == 0 for x in cases)
        n_conv = sum(bool(x.get("converged")) for x in cases)
        n_scf_nonconv = sum((not x.get("exception")) and x.get("process_exit") == 0 and (not x.get("converged")) for x in cases)
        if mode == "gradient":
            nb = v.get("nonblocking", {})
            nb_exc = int(nb.get("exceptions", 0))
            nb_att = int(nb.get("attempted", 0))
            nb_bad = int(nb.get("above_1e_3_Eh_bohr", 0))
            nb_max = nb.get("max_delta_Eh_bohr")
            # Evaluate the non-blocking gradient replay outcome directly (preserving default-stream 1st-grad err separately)
            n_exc = n_outer_exc + nb_exc
            n_rc0_no_exc = len(cases) - n_exc
            n_bad_grad = nb_bad
            max_gerr = nb_max
            first_default_gerr = v.get("max_abs_gradient_vs_cpu_Eh_bohr")
        else:
            nb_exc = nb_att = nb_bad = None
            nb_max = None
            n_exc = n_outer_exc
            n_rc0_no_exc = n_outer_rc0
            n_bad_grad = sum(
                (not x.get("exception"))
                and x.get("max_gradient_delta_vs_cpu_Eh_bohr") is not None
                and x["max_gradient_delta_vs_cpu_Eh_bohr"] > 1e-2
                for x in cases
            )
            max_gerr = v.get("max_abs_gradient_vs_cpu_Eh_bohr")
            first_default_gerr = None
        assert n_rc0_no_exc + n_exc == len(cases), (mode, n_rc0_no_exc, n_exc, len(cases))
        stream_rows.append(
            dict(
                arch="blackwell_sm120",
                gpu="NVIDIA RTX PRO 5000 72GB Blackwell",
                stream=mode,
                n_inputs=len(cases),
                exit_zero_no_exc=n_rc0_no_exc,
                converged=n_conv,
                scf_conv_unrecorded_grad_exc=0,
                scf_nonconv_no_exc=n_scf_nonconv,
                silent_bad_grad=n_bad_grad,
                exceptions=n_exc,
                outer_exceptions=n_outer_exc,
                max_grad_err_Eh_bohr=max_gerr,
                first_default_grad_max_err_Eh_bohr=first_default_gerr,
                nb_replay_attempted=nb_att,
                nb_replay_silent_bad_grad=nb_bad,
                nb_replay_exceptions=nb_exc,
                nb_replay_max_delta=nb_max,
            )
        )
    bench_rows = []
    bw_df4 = {}
    with (repo / "evidence/codex_w6/w6_gpu4pyscf_conformer_table.csv").open() as f:
        for r in csv.DictReader(f):
            if r["xc"] == "B3LYP" and r["gpu_grid"] == "4" and r["gpu_integrals"] == "DF":
                bw_df4[r["name"]] = r
    for name, r in bw_df4.items():
        spd = float(r["speedup_vs_cpu_DF4"])
        bench_rows.append(
            dict(
                arch="blackwell_sm120",
                gpu="NVIDIA RTX PRO 5000 72GB Blackwell",
                name=name,
                xc="B3LYP",
                cpu_threads=12,
                gpu_pair_s=float(r["gpu_pair_s"]),
                cpu_pair_s=float(r["cpu_DF4_pair_s"]),
                speedup_vs_cpu12t=spd,
                speedup_vs_w6_cpu12t=spd,
                speedup_vs_local_cpu=spd,
                gpu_vs_blackwell_ratio=1.0,
                abs_gap_err_kcal_mol=float(r["abs_delta_vs_DF4_kcal_mol"]),
            )
        )
    for arch, adir in arch_dirs.items():
        jfs = sorted(adir.glob("w15c_gpu4pyscf_*.json"))
        if not jfs:
            continue
        d = json.loads(jfs[0].read_text())
        for sm in ("default", "nonblocking", "sync", "blocking_launch", "gradient", "gradient_first"):
            sub = [x for x in d["stream_tests"] if x["stream"] == sm]
            if not sub:
                continue
            gerrs = [x["max_grad_err_vs_cpu_Eh_bohr"] for x in sub if x.get("max_grad_err_vs_cpu_Eh_bohr") is not None]
            nb_replay_errs, nb_replay_exc, nb_replay_bad, nb_replay_att = [], 0, 0, 0
            for x in sub:
                for rep in x.get("gradient_replay", []):
                    if rep["stream"] == "nonblocking":
                        nb_replay_att += 1
                        if rep.get("exception"):
                            nb_replay_exc += 1
                        elif rep.get("max_delta_vs_default_Eh_bohr") is not None:
                            delta = float(rep["max_delta_vs_default_Eh_bohr"])
                            nb_replay_errs.append(delta)
                            if delta > 1e-2:
                                nb_replay_bad += 1
            n_outer_exc = sum(bool(x.get("exception")) or x.get("exit_code") != 0 for x in sub)
            n_outer_rc0 = sum((not x.get("exception")) and x.get("exit_code") == 0 for x in sub)
            n_conv = sum(bool(x.get("converged")) for x in sub)
            # In immutable Phase 1/2 raw T4/L4 JSONs, w15_c_gpu4pyscf.py's legacy exception handler overwrote
            # converged=False (omitting SCF_s) when gradient_first raised RuntimeError: PBCint1e_ipkin inside
            # nuc_grad_method().kernel() (which is only entered when mf.converged is True).
            n_unrec_grad_exc = sum(
                bool(x.get("exception"))
                and ("SCF_s" not in x)
                and (sm in ("gradient", "gradient_first"))
                for x in sub
            )
            n_scf_nonconv = sum((not x.get("exception")) and x.get("exit_code") == 0 and (not x.get("converged")) for x in sub)
            if sm == "gradient":
                # Report the non-blocking replay gradient outcome directly (instead of hiding it behind default 1st grad)
                n_exc = n_outer_exc + nb_replay_exc
                n_rc0_no_exc = len(sub) - n_exc
                n_bad_grad = nb_replay_bad
                max_gerr = max(nb_replay_errs) if nb_replay_errs else None
                first_default_gerr = max(gerrs) if gerrs else None
            else:
                n_exc = n_outer_exc
                n_rc0_no_exc = n_outer_rc0
                n_bad_grad = sum(
                    (not x.get("exception"))
                    and x.get("max_grad_err_vs_cpu_Eh_bohr") is not None
                    and x["max_grad_err_vs_cpu_Eh_bohr"] > 1e-2
                    for x in sub
                )
                max_gerr = max(gerrs) if gerrs else None
                first_default_gerr = None
            assert n_rc0_no_exc + n_exc == len(sub), (sm, n_rc0_no_exc, n_exc, len(sub))
            row_qm = dict(
                arch=arch,
                gpu=d["gpu_name"],
                stream=sm,
                n_inputs=len(sub),
                exit_zero_no_exc=n_rc0_no_exc,
                converged=n_conv,
                scf_conv_unrecorded_grad_exc=n_unrec_grad_exc,
                scf_nonconv_no_exc=n_scf_nonconv,
                silent_bad_grad=n_bad_grad,
                exceptions=n_exc,
                outer_exceptions=n_outer_exc,
                max_grad_err_Eh_bohr=max_gerr,
                first_default_grad_max_err_Eh_bohr=first_default_gerr,
                nb_replay_attempted=nb_replay_att if sm == "gradient" else None,
                nb_replay_silent_bad_grad=nb_replay_bad if sm == "gradient" else None,
                nb_replay_exceptions=nb_replay_exc if sm == "gradient" else None,
                nb_replay_max_delta=max(nb_replay_errs) if nb_replay_errs else None,
            )
            if n_unrec_grad_exc > 0:
                row_qm["scf_conv_note"] = (
                    f"{n_unrec_grad_exc}/{len(sub)} immutable raw JSON rows threw gradient-stage RuntimeError "
                    f"(PBCint1e_ipkin) where legacy exception handler overwrote converged=False (SCF_s omitted); "
                    f"SCF necessarily converged prior to entering if grad and mf.converged."
                )
            stream_rows.append(row_qm)
        for b in d["benchmark_pairs"]:
            bw_ref = bw_df4.get(b["name"])
            bench_rows.append(
                dict(
                    arch=arch,
                    gpu=d["gpu_name"],
                    name=b["name"],
                    xc=b["xc"],
                    cpu_threads=d.get("cpu_threads"),
                    gpu_pair_s=b["gpu_pair_s"],
                    cpu_pair_s=b["cpu_pair_s"],
                    speedup_vs_w6_cpu12t=(float(bw_ref["cpu_DF4_pair_s"]) / b["gpu_pair_s"]) if (bw_ref and b["gpu_pair_s"] > 0) else None,
                    speedup_vs_local_cpu=b["speedup_vs_local_cpu"],
                    gpu_vs_blackwell_ratio=(b["gpu_pair_s"] / float(bw_ref["gpu_pair_s"])) if bw_ref else None,
                    abs_gap_err_kcal_mol=b.get("abs_gap_err_kcal_mol"),
                )
            )
    bench_summary = []
    for arch in ("a100_sm80", "blackwell_sm120", "l4_sm89", "t4_sm75"):
        br = [x for x in bench_rows if x["arch"] == arch]
        if not br:
            continue
        w6s = [x["speedup_vs_w6_cpu12t"] for x in br if x.get("speedup_vs_w6_cpu12t") is not None]
        locs = [x["speedup_vs_local_cpu"] for x in br if x.get("speedup_vs_local_cpu") is not None]
        bwr = [x["gpu_vs_blackwell_ratio"] for x in br if x.get("gpu_vs_blackwell_ratio") is not None]
        gaps = [x["abs_gap_err_kcal_mol"] for x in br if x.get("abs_gap_err_kcal_mol") is not None]
        bench_summary.append(
            dict(
                arch=arch,
                gpu=br[0]["gpu"],
                n_pairs=len(br),
                speedup_vs_w6_cpu12t_min=min(w6s) if w6s else None,
                speedup_vs_w6_cpu12t_median=statistics.median(w6s) if w6s else None,
                speedup_vs_w6_cpu12t_max=max(w6s) if w6s else None,
                gpu_vs_blackwell_ratio_min=min(bwr) if bwr else None,
                gpu_vs_blackwell_ratio_max=max(bwr) if bwr else None,
                local_cpu_threads=br[0].get("cpu_threads"),
                local_cpu_pairs=len(locs),
                speedup_vs_local_cpu_min=min(locs) if locs else None,
                speedup_vs_local_cpu_max=max(locs) if locs else None,
                max_abs_gap_err_kcal_mol=max(gaps) if gaps else None,
            )
        )
    return {"stream_rows": stream_rows, "bench_rows": bench_rows, "bench_summary": bench_summary}


def _geom_from_raw(w11, raw_f32: np.ndarray, ak: list, ng: int):
    atoms = [
        (int(ak[j][0]), int(ak[j][1]), ak[j][2], float(raw_f32[j, 0]), float(raw_f32[j, 1]), float(raw_f32[j, 2]))
        for j in range(len(ak))
    ]
    return w11.geom(atoms, ng)


def _is_collapse(bw_kept: int, q_kept: int, d_dockq: float) -> bool:
    return (bw_kept > 0 and q_kept == 0) or (d_dockq < -0.25)


def summarize_w15b_boltz(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w11 = load_w11_helpers(repo)
    rep = json.load(gzip.open(repo / "evidence/codex_w11/w11_structure_replay.json.gz"))

    # Index W11 Blackwell samples strictly by (mode, seed, name, sample/top)
    bw_samples: dict[tuple[str, int, str, int], dict] = {}
    bw_top: dict[tuple[str, int, str], dict] = {}
    with (repo / "evidence/codex_w11/w11_multichain_precision_samples.csv").open() as f:
        for r in csv.DictReader(f):
            if r["engine"] != "boltz" or r["reference"] != "fp32":
                continue
            mode, seed, name = r["mode"], int(r["seed"]), r["name"]
            if r["choice"] in ("0", "1", "2"):
                sidx = int(r["sample"])
                bw_samples[(mode, seed, name, sidx)] = dict(
                    xyz_sha=r["xyz_sha256"],
                    atom_keys_sha=r["atom_keys_sha256"],
                    feature_sha=r["input_feature_sha256"],
                    DockQ=float(r["DockQ"]),
                    kept=int(r["kept"]),
                    LRMSD_A=float(r["LRMSD_A"]),
                    iptm=float(r["iptm"]),
                    plddt=float(r["plddt"]),
                    rank_score=float(r["rank_score"]),
                    collapse=(r["collapse"].lower() == "true"),
                    delta_DockQ_vs_fp32=float(r["delta_DockQ"]),
                )
                # Populate fp32 reference from bf16 row's ref_* columns
                if mode == "bf16" and (seed, name, sidx) not in bw_samples:
                    bw_samples[("fp32", seed, name, sidx)] = dict(
                        xyz_sha=r["ref_xyz_sha256"],
                        atom_keys_sha=r["atom_keys_sha256"],
                        feature_sha=r["input_feature_sha256"],
                        DockQ=float(r["ref_DockQ"]),
                        kept=int(r["ref_kept"]),
                        LRMSD_A=float(r["ref_LRMSD_A"]),
                        iptm=float(r["ref_iptm"]),
                        plddt=float(r["ref_plddt"]),
                        rank_score=float(r["ref_rank_score"]),
                        collapse=False,
                        delta_DockQ_vs_fp32=0.0,
                    )
            elif r["choice"] == "top":
                bw_top[(mode, seed, name)] = dict(
                    sample=int(r["sample"]),
                    ref_sample=int(r["ref_sample"]),
                    atom_keys_sha=r["atom_keys_sha256"],
                    feature_sha=r["input_feature_sha256"],
                    DockQ=float(r["DockQ"]),
                    ref_DockQ=float(r["ref_DockQ"]),
                    collapse=(r["collapse"].lower() == "true"),
                )
                if mode == "bf16":
                    bw_top[("fp32", seed, name)] = dict(
                        sample=int(r["ref_sample"]),
                        ref_sample=int(r["ref_sample"]),
                        atom_keys_sha=r["atom_keys_sha256"],
                        feature_sha=r["input_feature_sha256"],
                        DockQ=float(r["ref_DockQ"]),
                        ref_DockQ=float(r["ref_DockQ"]),
                        collapse=False,
                    )

    # Precompute crystal geometries
    xtal_geoms = {}
    for name, xrec in rep["xtal"].items():
        if isinstance(xrec, dict) and "atoms" in xrec:
            atoms, ng = xrec["atoms"], xrec["ng"]
        else:
            atoms = xrec
            ng = max(a[0] for a in atoms)
        xtal_geoms[name] = w11.geom(atoms, ng)

    # Cache Blackwell geometry objects lazily
    bw_geom_cache: dict[tuple[str, str], object] = {}
    def get_bw_geom(bsha: str, bak_sha: str, ng: int):
        key = (bsha, bak_sha)
        if key not in bw_geom_cache:
            ak = rep["keys"][bak_sha]
            raw = np.frombuffer(base64.b64decode(rep["little_endian_f32"][bsha]), dtype="<f4").reshape(len(ak), 3)
            bw_geom_cache[key] = _geom_from_raw(w11, raw, ak, ng)
        return bw_geom_cache[key]

    # Store loaded predictions for within-arch comparisons (arch, mode, seed, name)
    loaded: dict[tuple[str, str, int, str], dict] = {}
    for arch, adir in arch_dirs.items():
        broot = adir / "w15b_boltz"
        if not broot.exists():
            continue
        for mdir in sorted(broot.glob("boltz_*")):
            env = json.loads((mdir / "env.json").read_text())
            mode, seed = env["mode"], int(env["seed"])
            for tf in sorted(mdir.glob("*.json")):
                if tf.name == "env.json":
                    continue
                rec = json.loads(tf.read_text())
                if rec["status"] != "ok":
                    loaded[(arch, mode, seed, rec["name"])] = {"status": rec["status"], "error": rec.get("error", "")[:180], "total_res": rec["total_res"]}
                    continue
                ak = rec["atom_keys"]
                coords = np.frombuffer(base64.b64decode(rec["xyz_f32_b64"]), dtype="<f4").reshape(rec["xyz_shape"])
                ng = len(rec["lengths"]) - 1
                xt = xtal_geoms[rec["name"]]
                scores = [s["rank_score"] for s in rec["scores"]]
                top_idx = max(range(len(scores)), key=lambda i: (scores[i], -i))
                s_geoms = []
                s_xt = []
                for i in range(coords.shape[0]):
                    gi = _geom_from_raw(w11, coords[i], ak, ng)
                    s_geoms.append(gi)
                    s_xt.append(w11.quality(gi, xt))
                loaded[(arch, mode, seed, rec["name"])] = dict(
                    status="ok",
                    rec=rec,
                    ng=ng,
                    top_idx=top_idx,
                    geoms=s_geoms,
                    xt_qual=s_xt,
                )

    # 1. Cross-GPU SAME-MODE, SAME-SEED comparison vs Blackwell W11
    same_mode_target_rows = []
    same_mode_sample_rows = []
    same_mode_summary = []

    combos = sorted({(k[0], k[1], k[2]) for k in loaded})
    for arch, mode, seed in combos:
        t_names = sorted(k[3] for k in loaded if (k[0], k[1], k[2]) == (arch, mode, seed))
        flips = n_t = n_s = n_bit_id = n_ak_ok = n_feat_ok = 0
        vs_dq, vs_lrmsd, d_dq = [], [], []
        n_arch_col_vs_bwmode = 0
        n_wall_s, n_wh, n_peak = [], [], []
        for name in t_names:
            item = loaded[(arch, mode, seed, name)]
            if item["status"] != "ok":
                same_mode_target_rows.append(dict(arch=arch, mode=mode, seed=seed, name=name, status=item["status"], error=item["error"]))
                continue
            rec = item["rec"]
            bwt = bw_top.get((mode, seed, name))
            if bwt is None:
                continue
            n_t += 1
            flip = item["top_idx"] != bwt["sample"]
            if flip:
                flips += 1
            ak_ok = rec["atom_keys_sha256"] == bwt["atom_keys_sha"]
            feat_ok = rec["feature_sha256"] == bwt["feature_sha"]
            n_ak_ok += int(ak_ok)
            n_feat_ok += int(feat_ok)
            n_wall_s.append(rec["wall_ns"] / 1e9)
            if rec.get("energy_mJ") is not None:
                n_wh.append(rec["energy_mJ"] / 3600000.0)
            n_peak.append(rec["peak_mem_bytes"] / 1e9)
            same_mode_target_rows.append(
                dict(
                    arch=arch, mode=mode, seed=seed, name=name, total_res=rec["total_res"],
                    wall_s=rec["wall_ns"] / 1e9, peak_GB=rec["peak_mem_bytes"] / 1e9,
                    arch_top=item["top_idx"], bw_top=bwt["sample"], top1_flip=flip,
                    atom_keys_match=ak_ok, feature_match=feat_ok,
                )
            )
            for i in range(len(item["geoms"])):
                bws = bw_samples.get((mode, seed, name, i))
                if bws is None:
                    continue
                n_s += 1
                gbw = get_bw_geom(bws["xyz_sha"], bws["atom_keys_sha"], item["ng"])
                qb = w11.quality(item["geoms"][i], gbw)
                qx = item["xt_qual"][i]
                bit_id = rec["xyz_sha256"][i] == bws["xyz_sha"]
                n_bit_id += int(bit_id)
                dd = qx["DockQ"] - bws["DockQ"]
                col = _is_collapse(bws["kept"], qx["kept"], dd)
                n_arch_col_vs_bwmode += int(col)
                vs_dq.append(qb["DockQ"])
                vs_lrmsd.append(qb["LRMSD_A"])
                d_dq.append(dd)
                same_mode_sample_rows.append(
                    dict(
                        arch=arch, mode=mode, seed=seed, name=name, sample=i,
                        DockQ=qx["DockQ"], bw_DockQ=bws["DockQ"], delta_DockQ=dd,
                        kept=qx["kept"], bw_kept=bws["kept"], native=qx["native"],
                        vs_bw_DockQ=qb["DockQ"], vs_bw_iRMSD_A=qb["iRMSD_A"], vs_bw_LRMSD_A=qb["LRMSD_A"],
                        iptm=rec["scores"][i]["iptm"], bw_iptm=bws["iptm"],
                        xyz_bit_identical=bit_id, collapse_vs_bw_same_mode=col,
                        bw_collapse_vs_bw_fp32=bws["collapse"],
                    )
                )
        if n_t:
            same_mode_summary.append(
                dict(
                    comparison=f"{arch} {mode} vs blackwell {mode}",
                    arch=arch, mode=mode, seed=seed,
                    n_targets=n_t, n_samples=n_s,
                    top1_flips=flips, atom_keys_match=n_ak_ok, feature_match=n_feat_ok,
                    xyz_bit_identical=n_bit_id,
                    collapse_vs_bw_same_mode=n_arch_col_vs_bwmode,
                    median_vs_bw_DockQ=statistics.median(vs_dq),
                    min_vs_bw_DockQ=min(vs_dq),
                    median_vs_bw_LRMSD_A=statistics.median(vs_lrmsd),
                    max_vs_bw_LRMSD_A=max(vs_lrmsd),
                    median_delta_DockQ=statistics.median(d_dq),
                    min_delta_DockQ=min(d_dq),
                    max_delta_DockQ=max(d_dq),
                    median_wall_s=statistics.median(n_wall_s),
                    median_peak_GB=statistics.median(n_peak),
                )
            )

    # 2. WITHIN-ARCHITECTURE precision reduction vs OWN fp32 (same seed) + Blackwell W11 side-by-side
    within_summary = []
    collapse_agreement_rows = []
    for arch, mode, seed in combos:
        if mode == "fp32":
            continue
        t_names = sorted(k[3] for k in loaded if (k[0], k[1], k[2]) == (arch, mode, seed))
        flips = n_t = n_s = n_col = n_bw_col = n_both_col = n_arch_only = n_bw_only = 0
        vs_dq, d_dq, lr = [], [], []
        for name in t_names:
            it = loaded[(arch, mode, seed, name)]
            ref = loaded.get((arch, "fp32", seed, name))
            if it["status"] != "ok" or not ref or ref["status"] != "ok":
                continue
            n_t += 1
            if it["top_idx"] != ref["top_idx"]:
                flips += 1
            for i in range(len(it["geoms"])):
                n_s += 1
                q_own = w11.quality(it["geoms"][i], ref["geoms"][i])
                qx = it["xt_qual"][i]
                qr = ref["xt_qual"][i]
                dd = qx["DockQ"] - qr["DockQ"]
                col = _is_collapse(qr["kept"], qx["kept"], dd)
                n_col += int(col)
                vs_dq.append(q_own["DockQ"])
                d_dq.append(dd)
                lr.append(q_own["LRMSD_A"])
                bws = bw_samples.get((mode, seed, name, i))
                bw_col = bws["collapse"] if bws is not None else False
                bw_dd = bws["delta_DockQ_vs_fp32"] if bws is not None else None
                if bws is not None:
                    n_bw_col += int(bw_col)
                    if col and bw_col:
                        n_both_col += 1
                    elif col and not bw_col:
                        n_arch_only += 1
                    elif bw_col and not col:
                        n_bw_only += 1
                if col or bw_col:
                    collapse_agreement_rows.append(
                        dict(
                            arch=arch, mode=mode, seed=seed, name=name, sample=i,
                            arch_fp32_DockQ=round(qr["DockQ"], 4),
                            arch_mode_DockQ=round(qx["DockQ"], 4),
                            arch_delta_DockQ=round(dd, 4),
                            arch_kept=f"{qx['kept']}/{qx['native']}",
                            arch_fp32_kept=f"{qr['kept']}/{qr['native']}",
                            arch_collapse=col,
                            bw_delta_DockQ=round(bw_dd, 4) if bw_dd is not None else None,
                            bw_collapse=bw_col,
                            arch_iptm=round(it["rec"]["scores"][i]["iptm"], 3),
                            bw_iptm=round(bws["iptm"], 3) if bws is not None else None,
                        )
                    )
        if n_t:
            within_summary.append(
                dict(
                    arch=arch, mode=mode, seed=seed,
                    n_targets=n_t, n_samples=n_s,
                    top1_flips_vs_own_fp32=flips,
                    collapses_vs_own_fp32=n_col,
                    bw_collapses_vs_bw_fp32=n_bw_col,
                    shared_collapses=n_both_col,
                    arch_only_collapses=n_arch_only,
                    bw_only_collapses=n_bw_only,
                    median_vs_own_fp32_DockQ=statistics.median(vs_dq),
                    min_vs_own_fp32_DockQ=min(vs_dq),
                    median_vs_own_fp32_LRMSD_A=statistics.median(lr),
                    max_vs_own_fp32_LRMSD_A=max(lr),
                    median_delta_DockQ=statistics.median(d_dq),
                    min_delta_DockQ=min(d_dq),
                )
            )

    # Also compute Blackwell W11 within-arch top1 flips for exact side-by-side reference
    bw_within_ref = []
    for mode in ("medium", "bf16", "fp8"):
        for seed in (12011, 12012):
            ts = [v for (m, s, _), v in bw_top.items() if m == mode and s == seed]
            ss = [v for (m, s, _, _), v in bw_samples.items() if m == mode and s == seed]
            if not ts:
                continue
            bw_within_ref.append(
                dict(
                    arch="blackwell_sm120", mode=mode, seed=seed,
                    n_targets=len(ts), n_samples=len(ss),
                    top1_flips_vs_own_fp32=sum(x["sample"] != x["ref_sample"] for x in ts),
                    collapses_vs_own_fp32=sum(x["collapse"] for x in ss),
                    median_delta_DockQ=statistics.median(x["delta_DockQ_vs_fp32"] for x in ss),
                    min_delta_DockQ=min(x["delta_DockQ_vs_fp32"] for x in ss),
                )
            )

    # 3. Cross-arch feature_sha256 parity check among W15 remote runs
    a100_l4_feat = {"checked": 0, "matched": 0}
    if "a100_sm80" in arch_dirs and "l4_sm89" in arch_dirs:
        for (arch, mode, seed, name), it in loaded.items():
            if arch == "a100_sm80" and it["status"] == "ok":
                other = loaded.get(("l4_sm89", mode, seed, name))
                if other and other["status"] == "ok":
                    a100_l4_feat["checked"] += 1
                    if it["rec"]["feature_sha256"] == other["rec"]["feature_sha256"]:
                        a100_l4_feat["matched"] += 1

    return dict(
        same_mode_summary=same_mode_summary,
        within_arch_summary=within_summary,
        blackwell_within_ref=bw_within_ref,
        collapse_agreement_rows=collapse_agreement_rows,
        a100_vs_l4_feature_sha_match=a100_l4_feat,
        same_mode_target_rows=same_mode_target_rows,
        same_mode_sample_rows=same_mode_sample_rows,
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--arch-dir", action="append", required=True, help="arch=path")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    arch_dirs = {}
    for spec in args.arch_dir:
        k, v = spec.split("=", 1)
        arch_dirs[k] = Path(v)

    summary = dict(
        w15a_inductor=summarize_w15a_inductor(args.repo, arch_dirs),
        w15a_mlip=summarize_w15a_mlip(args.repo, arch_dirs),
        w15a_mace_cueq=summarize_w15a_mace_cueq(arch_dirs),
        w15b_boltz=summarize_w15b_boltz(args.repo, arch_dirs),
        w15c_openmm=summarize_w15c_openmm(args.repo, arch_dirs),
        w15c_qm=summarize_w15c_qm(args.repo, arch_dirs),
        w15c_cueq_boundary=summarize_w15c_cueq_boundary(args.repo, arch_dirs),
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
