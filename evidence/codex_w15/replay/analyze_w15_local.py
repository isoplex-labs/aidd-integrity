#!/usr/bin/env python3
"""Offline W15 cross-architecture comparator against frozen Blackwell (sm_120) base.

Reuses W11's exact contact / Kabsch / DockQ math (imported read-only from MRE-W11).
Designed so Phase 2 (L4 sm_89, A100 sm_80, H100 sm_90, G4 sm_120) drops in identically.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import statistics
from pathlib import Path

import numpy as np

KCAL = 23.06054783061903
H2KCAL = 627.5094740631
BACKBONE = ("N", "CA", "C", "O")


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
    # Frozen Blackwell base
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
    # Index Blackwell reference observations (first observation per id, model, regime)
    bw: dict[tuple[str, str, str], dict] = {}
    for r in w13["records"]:
        obs = r["observations"][0]
        bw[(r["model"], r["regime"], r["id"])] = obs

    summary_rows = []
    cross_gpu_rows = []
    for arch, adir in arch_dirs.items():
        for model_key, fname in [
            ("off", f"w15a_mace_off_{arch.split('_')[0]}.json"),
            ("omol", f"w15a_mace_omol_{arch.split('_')[0]}.json"),
            ("aim", f"w15a_aimnet2_{arch.split('_')[0]}.json"),
        ]:
            candidates = list(adir.glob(f"w15a_*{model_key}*.json")) + ([adir / fname] if (adir / fname).exists() else [])
            if not candidates:
                continue
            d = json.loads(candidates[0].read_text())
            recs = d["records"]
            fp64_map = {r["id"]: r for r in recs if r["regime"] == "fp64" and r["status"] == "ok" and r.get("energy_finite")}
            regimes = sorted({r["regime"] for r in recs})
            for reg in regimes:
                sub = [r for r in recs if r["regime"] == reg]
                # Compare against own-arch FP64
                errs_raw, errs_r64 = [], []
                bw_diffs = []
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
                            # Use true un-narrowed FP64 checkpoint E0 (ref["E0_eV"]) + float64-summed forward terms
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
                breaches_raw = sum(x > 1.0 for x in errs_raw)
                breaches_r64 = sum(x > 1.0 for x in errs_r64)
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
                        breaches_raw_gt1=breaches_raw,
                        median_abs_err_r64_kcal=statistics.median(errs_r64) if errs_r64 else None,
                        max_abs_err_r64_kcal=max(errs_r64) if errs_r64 else None,
                        breaches_r64_gt1=breaches_r64 if errs_r64 else None,
                        n_vs_blackwell=len(bw_diffs),
                        median_cross_gpu_dE_kcal=statistics.median(bw_diffs) if bw_diffs else None,
                        max_cross_gpu_dE_kcal=max(bw_diffs) if bw_diffs else None,
                    )
                )
    return {"summary_rows": summary_rows, "cross_gpu_rows": cross_gpu_rows}


def summarize_w15c_openmm(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w4 = json.loads((repo / "evidence/codex_w4/w4_md_precision_pbc_pme.json").read_text())
    rows = []
    # Frozen Blackwell base from W4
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
        jfs = list(adir.glob("w15c_openmm_1ubq_*.json"))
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
    # Frozen Blackwell W6 stream summary (exact non-negative breakdown from per-case records)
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
    # Blackwell B3LYP/6-31G* DF4 timing from W6 table_07/ranking_runs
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
        jfs = list(adir.glob("w15c_gpu4pyscf_*.json"))
        if not jfs:
            continue
        d = json.loads(jfs[0].read_text())
        modes = ("default", "nonblocking", "sync", "blocking_launch", "gradient", "gradient_first")
        for sm in modes:
            sub = [x for x in d["stream_tests"] if x["stream"] == sm]
            if not sub:
                continue
            gerrs = [x["max_grad_err_vs_cpu_Eh_bohr"] for x in sub if x.get("max_grad_err_vs_cpu_Eh_bohr") is not None]
            nb_replay_errs = []
            nb_replay_exc = 0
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
                    gpu_pair_s=b["gpu_pair_s"],
                    cpu_pair_s=b["cpu_pair_s"],
                    speedup_vs_local_cpu=b["speedup_vs_local_cpu"],
                    speedup_vs_w6_cpu12t=(float(bw_ref["cpu_DF4_pair_s"]) / b["gpu_pair_s"]) if (bw_ref and b["gpu_pair_s"] > 0) else None,
                    gpu_vs_blackwell_ratio=(b["gpu_pair_s"] / float(bw_ref["gpu_pair_s"])) if bw_ref else None,
                    abs_gap_err_kcal_mol=b.get("abs_gap_err_kcal_mol"),
                )
            )
    return {"stream_rows": stream_rows, "bench_rows": bench_rows}


def summarize_w15b_boltz(repo: Path, arch_dirs: dict[str, Path]) -> dict:
    w11 = load_w11_helpers(repo)
    rep = json.load(gzip.open(repo / "evidence/codex_w11/w11_structure_replay.json.gz"))
    trials = json.load(gzip.open(repo / "evidence/codex_w11/w11_structure_trials.json.gz"))
    w11_csv = {}
    with (repo / "evidence/codex_w11/w11_multichain_precision_samples.csv").open() as f:
        for r in csv.DictReader(f):
            if r["engine"] == "boltz" and r["mode"] == "bf16" and r["reference"] == "fp32" and r["seed"] == "12011":
                if r["choice"] in ("0", "1", "2"):
                    w11_csv[(r["name"], int(r["sample"]))] = r
                elif r["choice"] == "top":
                    w11_csv[(r["name"], "top")] = r

    # Precompute crystal geom dicts
    xtal_geoms = {}
    for name, xrec in rep["xtal"].items():
        # xrec format check
        if isinstance(xrec, dict) and "atoms" in xrec:
            atoms = xrec["atoms"]
            ng = xrec["ng"]
        else:
            atoms = xrec
            ng = max(a[0] for a in atoms)
        xtal_geoms[name] = w11.geom(atoms, ng)

    sample_rows = []
    target_rows = []
    for arch, adir in arch_dirs.items():
        broot = adir / "w15b_boltz"
        if not broot.exists():
            continue
        for mdir in sorted(broot.glob("boltz_*")):
            env = json.loads((mdir / "env.json").read_text())
            mode = env["mode"]
            seed = env["seed"]
            for tf in sorted(mdir.glob("*.json")):
                if tf.name == "env.json":
                    continue
                rec = json.loads(tf.read_text())
                name = rec["name"]
                if rec["status"] != "ok":
                    target_rows.append(
                        dict(
                            arch=arch,
                            mode=mode,
                            seed=seed,
                            name=name,
                            total_res=rec["total_res"],
                            status=rec["status"],
                            error=rec.get("error", "")[:180],
                        )
                    )
                    continue
                ak = rec["atom_keys"]
                n_atoms = len(ak)
                coords = np.frombuffer(base64.b64decode(rec["xyz_f32_b64"]), dtype="<f4").reshape(rec["xyz_shape"])
                ng = len(rec["lengths"]) - 1
                xt = xtal_geoms[name]
                # Compare each sample vs crystal and vs Blackwell FP32 (from W11 replay)
                arch_scores = [s["rank_score"] for s in rec["scores"]]
                arch_top = max(range(len(arch_scores)), key=lambda i: (arch_scores[i], -i))
                bw_top_row = w11_csv.get((name, "top"))
                bw_top_idx = int(bw_top_row["ref_sample"]) if bw_top_row else None
                for i in range(coords.shape[0]):
                    atoms_i = [(int(ak[j][0]), int(ak[j][1]), ak[j][2], float(coords[i, j, 0]), float(coords[i, j, 1]), float(coords[i, j, 2])) for j in range(n_atoms)]
                    gi = w11.geom(atoms_i, ng)
                    qx = w11.quality(gi, xt)
                    bw_r = w11_csv.get((name, i))
                    v_bw = {}
                    if bw_r is not None:
                        bsha = bw_r["ref_xyz_sha256"]
                        braw = np.frombuffer(base64.b64decode(rep["little_endian_f32"][bsha]), dtype="<f4").reshape(n_atoms, 3)
                        bak = rep["keys"][bw_r["atom_keys_sha256"]]
                        atoms_bw = [(int(bak[j][0]), int(bak[j][1]), bak[j][2], float(braw[j, 0]), float(braw[j, 1]), float(braw[j, 2])) for j in range(n_atoms)]
                        gbw = w11.geom(atoms_bw, ng)
                        qb = w11.quality(gi, gbw)
                        bw_dq = float(bw_r["ref_DockQ"])
                        bw_kept = int(bw_r["ref_kept"])
                        v_bw = dict(
                            bw_DockQ=bw_dq,
                            delta_DockQ=qx["DockQ"] - bw_dq,
                            vs_bw_DockQ=qb["DockQ"],
                            vs_bw_iRMSD_A=qb["iRMSD_A"],
                            vs_bw_LRMSD_A=qb["LRMSD_A"],
                            bw_kept=bw_kept,
                            collapse=(bw_kept > 0 and qx["kept"] == 0) or ((qx["DockQ"] - bw_dq) < -0.25),
                            feature_match=rec["feature_sha256"] == bw_r["input_feature_sha256"],
                            atom_keys_match=rec["atom_keys_sha256"] == bw_r["atom_keys_sha256"],
                            xyz_bit_identical=rec["xyz_sha256"][i] == bsha,
                        )
                    sample_rows.append(
                        dict(
                            arch=arch,
                            mode=mode,
                            seed=seed,
                            name=name,
                            sample=i,
                            total_res=rec["total_res"],
                            DockQ=qx["DockQ"],
                            fnat=qx["fnat"],
                            iRMSD_A=qx["iRMSD_A"],
                            LRMSD_A=qx["LRMSD_A"],
                            kept=qx["kept"],
                            native=qx["native"],
                            iptm=rec["scores"][i]["iptm"],
                            plddt=rec["scores"][i]["plddt"],
                            rank_score=rec["scores"][i]["rank_score"],
                            wall_s=rec["wall_ns"] / 1e9,
                            peak_GB=rec["peak_mem_bytes"] / 1e9,
                            **v_bw,
                        )
                    )
                target_rows.append(
                    dict(
                        arch=arch,
                        mode=mode,
                        seed=seed,
                        name=name,
                        total_res=rec["total_res"],
                        status="ok",
                        wall_s=rec["wall_ns"] / 1e9,
                        energy_Wh=(rec["energy_mJ"] / 3600000.0) if rec.get("energy_mJ") is not None else None,
                        peak_GB=rec["peak_mem_bytes"] / 1e9,
                        arch_top=arch_top,
                        bw_top=bw_top_idx,
                        top1_flip=(arch_top != bw_top_idx) if bw_top_idx is not None else None,
                        feature_match=(rec["feature_sha256"] == bw_top_row["input_feature_sha256"]) if bw_top_row else None,
                        atom_keys_match=(rec["atom_keys_sha256"] == bw_top_row["atom_keys_sha256"]) if bw_top_row else None,
                    )
                )
    return {"target_rows": target_rows, "sample_rows": sample_rows}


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
        w15b_boltz=summarize_w15b_boltz(args.repo, arch_dirs),
        w15c_openmm=summarize_w15c_openmm(args.repo, arch_dirs),
        w15c_qm=summarize_w15c_qm(args.repo, arch_dirs),
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
