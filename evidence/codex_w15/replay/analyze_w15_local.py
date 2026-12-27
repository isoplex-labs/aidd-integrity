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
    bw: dict[tuple[str, str, str], dict] = {}
    for r in w13["records"]:
        obs = r["observations"][0]
        bw[(r["model"], r["regime"], r["id"])] = obs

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
            for reg in sorted({r["regime"] for r in recs}):
                sub = [r for r in recs if r["regime"] == reg]
                errs_raw, errs_r64, bw_diffs = [], [], []
                n_ok = n_nonfin = n_err = 0
                for r in sub:
                    if r["status"] != "ok":
                        n_err += 1
                        continue
                    if not r.get("energy_finite", False):
                        n_nonfin += 1
                        continue
                    n_ok += 1
                    ref = fp64_map.get(r["id"])
                    if ref is not None:
                        e_ref = float(ref["energy_eV"])
                        errs_raw.append(abs(float(r["energy_eV"]) - e_ref) * KCAL)
                        if r.get("full_finite", False) and model_key in ("off", "omol"):
                            t_vals = r.get("terms_eV", {})
                            if all(isinstance(v, (int, float)) and math.isfinite(v) for v in t_vals.values()):
                                true_r64 = math.fsum([float(ref["E0_eV"]), *t_vals.values()])
                                errs_r64.append(abs(true_r64 - e_ref) * KCAL)
                            else:
                                errs_r64.append(abs(float(r["full_readout_eV"]) - e_ref) * KCAL)
                        elif r.get("full_finite", False):
                            errs_r64.append(abs(float(r["full_readout_eV"]) - e_ref) * KCAL)
                    bw_obs = bw.get((model_key, reg, r["id"]))
                    if bw_obs is not None:
                        bw_diffs.append(abs(float(r["energy_eV"]) - float(bw_obs["energy_eV"])) * KCAL)
                summary_rows.append(
                    dict(
                        arch=arch,
                        gpu=d["gpu_name"],
                        torch=d["torch"],
                        model=model_key,
                        regime=reg,
                        n_total=len(sub),
                        n_ok_finite=n_ok,
                        n_nonfinite=n_nonfin,
                        n_error=n_err,
                        median_abs_err_vs_fp64_kcal=statistics.median(errs_raw) if errs_raw else None,
                        max_abs_err_vs_fp64_kcal=max(errs_raw) if errs_raw else None,
                        breaches_raw_gt1=sum(x > 1.0 for x in errs_raw),
                        median_abs_err_r64_kcal=statistics.median(errs_r64) if errs_r64 else None,
                        max_abs_err_r64_kcal=max(errs_r64) if errs_r64 else None,
                        breaches_r64_gt1=sum(x > 1.0 for x in errs_r64) if errs_r64 else None,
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
                rows.append(dict(arch=arch, gpu=d["gpu_name"], cueq=d["cuequivariance"], **r))
    return {"rows": rows}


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
        n_exc = sum(bool(x.get("exception")) for x in cases)
        n_rc0_no_exc = sum((not x.get("exception")) and x.get("process_exit") == 0 for x in cases)
        n_conv = sum(bool(x.get("converged")) for x in cases)
        n_scf_nonconv = sum((not x.get("exception")) and x.get("process_exit") == 0 and (not x.get("converged")) for x in cases)
        n_bad_grad = sum(
            (not x.get("exception"))
            and x.get("max_gradient_delta_vs_cpu_Eh_bohr") is not None
            and x["max_gradient_delta_vs_cpu_Eh_bohr"] > 1e-2
            for x in cases
        )
        assert n_rc0_no_exc + n_exc == len(cases), (mode, n_rc0_no_exc, n_exc, len(cases))
        stream_rows.append(
            dict(
                arch="blackwell_sm120",
                gpu="NVIDIA RTX PRO 5000 72GB Blackwell",
                stream=mode,
                n_inputs=len(cases),
                exit_zero_no_exc=n_rc0_no_exc,
                converged=n_conv,
                scf_nonconv_no_exc=n_scf_nonconv,
                silent_bad_grad=n_bad_grad,
                exceptions=n_exc,
                max_grad_err_Eh_bohr=v.get("max_abs_gradient_vs_cpu_Eh_bohr"),
            )
        )
    bench_rows = []
    bw_df4 = {}
    with (repo / "evidence/codex_w6/w6_gpu4pyscf_conformer_table.csv").open() as f:
        for r in csv.DictReader(f):
            if r["xc"] == "B3LYP" and r["gpu_grid"] == "4" and r["gpu_integrals"] == "DF":
                bw_df4[r["name"]] = r
    for name, r in bw_df4.items():
        bench_rows.append(
            dict(
                arch="blackwell_sm120",
                gpu="NVIDIA RTX PRO 5000 72GB Blackwell",
                name=name,
                xc="B3LYP",
                gpu_pair_s=float(r["gpu_pair_s"]),
                cpu_pair_s=float(r["cpu_DF4_pair_s"]),
                speedup_vs_cpu12t=float(r["speedup_vs_cpu_DF4"]),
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
            nb_replay_errs, nb_replay_exc = [], 0
            for x in sub:
                for rep in x.get("gradient_replay", []):
                    if rep["stream"] == "nonblocking":
                        if rep.get("exception"):
                            nb_replay_exc += 1
                        elif rep.get("max_delta_vs_default_Eh_bohr") is not None:
                            nb_replay_errs.append(rep["max_delta_vs_default_Eh_bohr"])
            n_exc = sum(bool(x.get("exception")) or x.get("exit_code") != 0 for x in sub)
            n_rc0_no_exc = sum((not x.get("exception")) and x.get("exit_code") == 0 for x in sub)
            n_conv = sum(bool(x.get("converged")) for x in sub)
            n_scf_nonconv = sum((not x.get("exception")) and x.get("exit_code") == 0 and (not x.get("converged")) for x in sub)
            n_bad_grad = sum(
                (not x.get("exception"))
                and x.get("max_grad_err_vs_cpu_Eh_bohr") is not None
                and x["max_grad_err_vs_cpu_Eh_bohr"] > 1e-2
                for x in sub
            )
            assert n_rc0_no_exc + n_exc == len(sub), (sm, n_rc0_no_exc, n_exc, len(sub))
            stream_rows.append(
                dict(
                    arch=arch,
                    gpu=d["gpu_name"],
                    stream=sm,
                    n_inputs=len(sub),
                    exit_zero_no_exc=n_rc0_no_exc,
                    converged=n_conv,
                    scf_nonconv_no_exc=n_scf_nonconv,
                    silent_bad_grad=n_bad_grad,
                    exceptions=n_exc,
                    max_grad_err_Eh_bohr=max(gerrs) if gerrs else None,
                    nb_replay_exceptions=nb_replay_exc if sm == "gradient" else None,
                    nb_replay_max_delta=max(nb_replay_errs) if nb_replay_errs else None,
                )
            )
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
                    speedup_vs_local_cpu=b["speedup_vs_local_cpu"],
                    speedup_vs_w6_cpu12t=(float(bw_ref["cpu_DF4_pair_s"]) / b["gpu_pair_s"]) if (bw_ref and b["gpu_pair_s"] > 0) else None,
                    gpu_vs_blackwell_ratio=(b["gpu_pair_s"] / float(bw_ref["gpu_pair_s"])) if bw_ref else None,
                    abs_gap_err_kcal_mol=b.get("abs_gap_err_kcal_mol"),
                )
            )
    return {"stream_rows": stream_rows, "bench_rows": bench_rows}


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
