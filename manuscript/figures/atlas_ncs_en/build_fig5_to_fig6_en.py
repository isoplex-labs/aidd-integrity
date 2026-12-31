#!/usr/bin/env python3
"""Build redesigned pure-English NCS Main Figures 5 and 6 (183 mm, 600 DPI PNG + Vector PDF):
  - Fig 5: Predictable precision ceilings & safe-acceleration boundaries across five NVIDIA GPUs
           (NO duplicate 1AHW drawing from Fig 1a; puts FP8 detachment ROC right alongside N_crit,
            300-water NVE + Inductor zero-force scatter, and 4-GPU OpenMM Pareto frontier!)
  - Fig 6: Clean 2x2 culmination: >900-repo GitHub exposure census, 10-task G1-G6 uplift,
           120-compound wet-lab PKM2 5-stage funnel, and single-core CPU latency + multi-drug ablation.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

from style_en import (
    C,
    REPO_ROOT,
    apply_ncs_style_en,
    add_panel_label,
    load_json,
    save_dual_en,
    style_axes,
)

OUT_DIR = Path(__file__).resolve().parent / "out"


# =====================================================================
# FIGURE 5: Predictable precision ceilings & safe-acceleration boundaries
# =====================================================================
def build_fig5(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.09, right=0.97, top=0.94, bottom=0.08,
        wspace=0.30, hspace=0.38,
    )

    # ── Panel a: 480-point pre-registered solvated dynamic-range phase diagram ──
    ax_a = fig.add_subplot(gs[0, 0])
    nc_rows = list(csv.DictReader((REPO_ROOT / "evidence/codex_w13/w13_ncrit_phase_diagram.csv").read_text(encoding="utf-8").splitlines()))
    n_bf, e_bf = [], []
    n_fp32, e_fp32 = [], []
    n_sp, e_sp = [], []
    ulp_line = []
    for r in nc_rows:
        if r["cohort"] not in ("ladder", "bracket"):
            continue
        mod, reg = r["model"], r["regime"]
        n_at = float(r["n_atoms"])
        err = max(5e-5, min(1e6, float(r["abs_error_kcal_mol"])))
        if mod in ("off", "omol") and reg == "fp32_raw":
            n_fp32.append(n_at); e_fp32.append(err)
            ulp_line.append((n_at, 0.5 * float(r["ULP_pred_kcal_mol"])))
        elif (mod in ("off", "omol") and reg == "fp32_readout64") or (mod == "aim" and reg == "fp32_native"):
            n_sp.append(n_at); e_sp.append(err)
        elif (mod == "off" and reg == "bf16_raw") or (mod == "aim" and reg == "bf16_autocast"):
            n_bf.append(n_at); e_bf.append(err)

    ax_a.axhspan(1.0, 2e6, color="#FEE2E2", alpha=0.30, zorder=0)
    ax_a.axhline(1.0, color=C["orange"], ls="--", lw=0.95)
    ax_a.text(2350, 1.45, "1.0 kcal/mol ceiling", ha="right", va="bottom",
              fontsize=5.0, color=C["orange"], fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82))
    ax_a.scatter(n_bf, e_bf, s=13, color=C["amber"], alpha=0.80, marker="^",
                 label="Inner BF16 (36.5% breach < N_crit)", zorder=3)
    ax_a.scatter(n_fp32, e_fp32, s=14, facecolors="none", edgecolors=C["orange"], lw=0.85,
                 label="Raw FP32 readout (mantissa limit)", zorder=4)
    ulp_arr = np.array(sorted(ulp_line, key=lambda t: t[0]))
    n_line = np.geomspace(45, 2300, 100)
    c_scale = float(np.median(ulp_arr[:, 1] / ulp_arr[:, 0]))
    ax_a.plot(n_line, c_scale * n_line, color=C["ink"], ls="-.", lw=1.0, label="Analytic 0.5 ULP(E_tot) (0 false pass)")
    ax_a.scatter(n_sp, e_sp, s=13, color=C["blue"], alpha=0.85,
                 label="Inner >=FP32 + FP64-E0 split (0 breach)", zorder=5)
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(40, 2600)
    ax_a.set_ylim(4e-5, 2e6)
    ax_a.set_xticks([50, 100, 300, 1000, 2000])
    ax_a.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_a.set_xlabel("Total atoms in solvated drug cluster N", fontsize=6.4)
    ax_a.set_ylabel("|E − E_FP64| absolute error (kcal/mol)", fontsize=6.4)
    ax_a.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.0, loc="upper left")
    style_axes(ax_a)
    add_panel_label(ax_a, "a", "480-point blind solvated dynamic-range phase diagram", x=-0.16, y=1.08)

    # ── Panel b: 300-water NVE staircase + PyTorch Inductor zero-force scatter ──
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[2.3, 1.0], hspace=0.45)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0])

    EV_TO_KCAL = 23.060548
    nve_rows = [
        r for r in csv.DictReader((REPO_ROOT / "evidence/codex_w6/w6_mace_omol_nve_trace.csv").read_text(encoding="utf-8").splitlines())
        if r["mace_version"] == "0.3.18" and 18.0 <= float(r["time_fs"]) <= 34.0
    ]
    by_var: dict[str, list[tuple[float, float]]] = {}
    for r in nve_rows:
        by_var.setdefault(r["variant"], []).append((float(r["time_fs"]), float(r["E_pot_eV"]) * EV_TO_KCAL))
    ref_pts = sorted(by_var["fp64_eager"], key=lambda x: x[0])
    ref_e0 = float(np.mean([p[1] for p in ref_pts]))
    for var, col, ls, lw, lbl, use_step in [
        ("fp32_cueq", C["orange"], "-", 1.35, "Raw FP32 (1.44 kcal/mol steps)", True),
        ("fp64_eager", C["ink"], "--", 1.0, "FP64 ref (1.0×)", False),
        ("fp32_cueq_fp64_e0", C["blue"], "-", 1.1, "FP32 + FP64-E0 (23.62×)", False),
    ]:
        pts = sorted(by_var[var], key=lambda x: x[0])
        ts = np.array([p[0] for p in pts])
        es = np.array([p[1] - ref_e0 for p in pts])
        if use_step:
            ax_b1.step(ts, es, where="post", color=col, lw=lw, label=lbl, zorder=5)
        else:
            ax_b1.plot(ts, es, color=col, ls=ls, lw=lw, label=lbl, zorder=4)
    ax_b1.set_xlim(18, 34)
    ax_b1.set_xlabel("NVE window (fs, 300-water MACE-OMOL-0)", fontsize=6.0)
    ax_b1.set_ylabel("ΔE_pot (kcal/mol)", fontsize=6.0)
    ax_b1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.9, loc="upper right")
    style_axes(ax_b1)

    # Bottom sub-panel: PyTorch Inductor 2.11 unmasked scatter sum across 4 GPUs (|ΔF| = 0.0!)
    gpus_ind = ["T4", "A100", "L4", "Blackwell", "PT 2.14.1\n(fixed)"]
    corrupt_pairs = [11, 13, 8, 12, 0]  # out of 20 host-guest binding pairs
    cols_ind = [C["orange"], C["red"], C["orange"], C["orange"], C["green"]]
    xi = np.arange(len(gpus_ind))
    ax_b2.bar(xi, corrupt_pairs, width=0.55, color=cols_ind, alpha=0.88)
    for x0, v in zip(xi, corrupt_pairs):
        ax_b2.text(x0, v + 0.6, f"{v}/20", ha="center", va="bottom", fontsize=5.2,
                   color=C["green"] if v == 0 else C["ink"], fontweight="bold")
    ax_b2.set_xticks(xi)
    ax_b2.set_xticklabels(gpus_ind, fontsize=5.3)
    ax_b2.set_ylabel("Corrupt pairs", fontsize=5.8)
    ax_b2.set_ylim(0, 22.5)
    ax_b2.text(0.98, 0.96, "Inductor 2.11 scatter_reduce: ΔE ≠ 0 with autograd |ΔF| = 0.0",
               transform=ax_b2.transAxes, ha="right", va="top", fontsize=4.85,
               color=C["red"], fontweight="bold")
    style_axes(ax_b2)
    add_panel_label(ax_b1, "b", "Solvated FP32 plateaus & Inductor zero-force scatter bug", x=-0.16, y=1.12)

    # ── Panel c: 4-GPU OpenMM 8.4 drift–throughput Pareto frontier ──
    ax_c = fig.add_subplot(gs[1, 0])
    gpu_data = {
        "Blackwell (1:64 FP64)": ([(606.8, 2248.4), (538.3, 17.75), (30.8, 30.8)], C["blue"], "o"),
        "Tesla T4 (1:32 FP64)": ([(184.4, 2117.1), (168.7, 26.8), (6.7, 56.7)], C["slate"], "s"),
        "A100 (1:2 FP64)": ([(396.3, 2190.2), (392.4, 2.7), (180.7, 9.7)], C["green"], "D"),
        "Ada L4 (1:64 FP64)": ([(369.5, 2201.3), (344.2, 2.8), (16.4, 33.4)], C["amber"], "^"),
    }
    for name, (pts, col, mk) in gpu_data.items():
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        ax_c.plot(xs, ys, color=col, lw=1.1, alpha=0.78)
        ax_c.scatter(xs, ys, s=36, color=col, marker=mk, zorder=5, label=name)
    ax_c.set_yscale("log")
    ax_c.set_xlim(-20, 660)
    ax_c.set_ylim(1.2, 9500)
    ax_c.text(385, 3600, "Pure single FP32\n(~2,150 kJ/(mol·ns))", ha="center", va="bottom",
              fontsize=5.5, color=C["orange"], fontweight="bold")
    ax_c.text(465, 5.2, "Mixed precision (default)\n(126× lower drift · 90%+ speed)", ha="center", va="center",
              fontsize=5.4, color=C["blue"], fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.22", fc="#EFF6FF", ec=C["blue"], lw=0.6))
    ax_c.text(5, 290, "Pure double FP64\n(18–25× slower\non 1:64 GPUs)", ha="left", va="bottom",
              fontsize=5.0, color=C["slate"])
    ax_c.set_xlabel("Explicit-water ubiquitin throughput (ns/day)", fontsize=6.4)
    ax_c.set_ylabel("NVE energy drift |slope| (kJ/(mol·ns))", fontsize=6.4)
    ax_c.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.1, loc="lower left")
    style_axes(ax_c)
    add_panel_label(ax_c, "c", "4 NVIDIA GPU generations: OpenMM drift–throughput frontier", x=-0.16, y=1.08)

    # ── Panel d: Multi-chain FP8 tail-detachment boundary (270 replays) ──
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axvspan(0, 15, color="#ECFDF5", alpha=0.55, zorder=0)
    ax_d.text(7.5, 92, "Practical low-FPR\nscreening zone\n(no internal\nmetric enters)",
              ha="center", va="top", fontsize=5.4, color=C["green"], fontweight="bold")
    fprs = np.array([0.0, 7.7, 27.8, 43.6, 47.9])
    tprs = np.array([0.0, 27.3, 27.3, 100.0, 100.0])
    ax_d.plot(fprs, tprs, color=C["slate"], ls="--", lw=1.0, zorder=2)
    ax_d.scatter([0.0, 7.7, 27.8, 44.4], [0.0, 27.3, 27.3, 90.9], s=32, color=C["amber"], zorder=4)
    ax_d.scatter([43.6, 47.9], [100.0, 100.0], s=42, color=C["orange"], marker="D", zorder=5)
    ax_d.text(2.5, 5.5, "Predicted contacts / BSA (0/11)", fontsize=5.2, color=C["slate"])
    ax_d.text(10.0, 32.0, "Steric clashes > 0 (3/11)", fontsize=5.2, color=C["amber"], fontweight="bold")
    ax_d.text(26.5, 19.0, "Inter-chain PAE (3/11)", fontsize=5.2, color=C["amber"], fontweight="bold")
    ax_d.text(41.5, 92.5, "Two-seed agreement (10/11)", ha="right", va="center", fontsize=5.3, color=C["ink"])
    ax_d.text(49.5, 62.0,
              "11/11 severe recall requires\n≥43.6% FPR (113/259 reruns)\n• 1AHW: 64.3 Å at pLDDT 85.6\n• L4 vs Blackwell: 9–10/15 flips",
              ha="right", va="center", fontsize=5.2, color=C["red"], fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7ED", ec=C["orange"], lw=0.7))
    ax_d.set_xlabel("False-alarm rate on intact complexes (%, n = 259)", fontsize=6.2)
    ax_d.set_ylabel("Severe detachment recall (%, n = 11)", fontsize=6.2)
    ax_d.set_xlim(-3, 53)
    ax_d.set_ylim(-5, 112)
    style_axes(ax_d)
    add_panel_label(ax_d, "d", "Multi-chain FP8 boundary: internal metrics cannot screen", x=-0.16, y=1.08)

    save_dual_en(fig, OUT_DIR / "fig5_principle4_precision", extra_dir=extra)


# =====================================================================
# FIGURE 6: Ecosystem exposure, G1-G6 uplift, PKM2 funnel & guard latency
# =====================================================================
def build_fig6(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.165, right=0.97, top=0.94, bottom=0.075,
        wspace=0.38, hspace=0.40,
    )

    # ── Panel a: Unified >900-repo GitHub default exposure census ──
    ax_a = fig.add_subplot(gs[0, 0])
    census = [
        ("MatterSim / Orb / e3nn (W20)", 100.0, 91.2, 100.0, "40/40", C["purple"]),
        ("openmm-ml mixed (W20)", 100.0, 91.0, 100.0, "39/39", C["purple"]),
        ("PyG to_rdmol (W20)", 100.0, 86.2, 100.0, "24/24", C["purple"]),
        ("Uni-Dock default OMP>1", 100.0, 91.2, 100.0, "40/40", C["orange"]),
        ("NequIPCalculator (W20)", 97.5, 87.1, 99.6, "39/40", C["purple"]),
        ("GNINA raw PDBQT / OB", 92.9, 81.0, 97.5, "39/42", C["orange"]),
        ("Boltz-2 no potentials", 89.7, 73.6, 96.4, "26/29", C["orange"]),
        ("cinnabar FEMap (W20)", 80.0, 60.9, 91.1, "20/25", C["purple"]),
        ("PyG from_smiles (W20)", 65.0, 49.5, 77.9, "26/40", C["amber"]),
        ("FairChem UMA omit Q", 64.4, 49.8, 76.8, "29/45", C["amber"]),
        ("PoseBusters --mol", 43.9, 29.9, 59.0, "18/41", C["amber"]),
        ("LAMMPS softcore (W20)", 42.3, 25.5, 61.1, "11/26", C["amber"]),
        ("MACE FP64 default (ctrl)", 2.5, 0.4, 12.9, "1/40", C["green"]),
    ]
    yc = np.arange(len(census))[::-1]
    for yi, (lbl, pct, lo, hi, frac, col) in zip(yc, census):
        ax_a.barh(yi, pct, height=0.66, color=col, alpha=0.88)
        ax_a.plot([lo, hi], [yi, yi], color=C["ink"], lw=0.95)
        ax_a.text(hi + 1.8, yi, f"{pct:.0f}% ({frac})", va="center", ha="left", fontsize=5.0, color=C["ink"])
    ax_a.set_yticks(yc)
    ax_a.set_yticklabels([x[0] for x in census], fontsize=5.3)
    ax_a.set_xlabel("Unguarded default exposure (%, 95% Wilson CI)", fontsize=6.1)
    ax_a.set_xlim(0, 140)
    style_axes(ax_a)
    add_panel_label(ax_a, "a", "Public GitHub default exposure (>900 repo evaluations)", x=-0.34, y=1.08)

    # ── Panel b: Paired accuracy recovery across 10 core tasks under G1-G6 ──
    ax_b = fig.add_subplot(gs[0, 1])
    tasks_b = [
        ("Uni-Dock rerun (n=7,168)", 5.0, 100.0, "+95 pp (2.66×)"),
        ("PKM2 actives (n=24)", 33.3, 54.2, "+21 pp"),
        ("ProLIF HBDonor (n=11)", 0.0, 100.0, "+100 pp"),
        ("Boltz-2 Stg-2 stereo (n=120)", 36.7, 100.0, "+63 pp"),
        ("Eutomer rank (n=12)", 41.7, 75.0, "+33 pp"),
        ("Chemprop SMILES (n=25)", 16.0, 100.0, "+84 pp"),
        ("Ab–Ag decoys (n=20)", 40.0, 95.0, "+55 pp"),
        ("300-water rank (n=66)", 71.0, 100.0, "+29 pp (23.6×)"),
        ("UMA ionized Q (n=50)", 34.0, 100.0, "+66 pp"),
        ("ff19SB→GMX CMAP", 8.0, 100.0, "+92 pp"),
    ]
    yb = np.arange(len(tasks_b))[::-1]
    for yi, (lbl, u, g, note) in zip(yb, tasks_b):
        ax_b.plot([u, g], [yi, yi], color=C["slate"], lw=1.25, alpha=0.6)
        ax_b.scatter([u], [yi], s=26, facecolors="white", edgecolors=C["orange"], lw=1.25, zorder=4)
        ax_b.scatter([g], [yi], s=28, color=C["blue"], zorder=5)
        ax_b.text(g + 3.0, yi, note, va="center", ha="left", fontsize=5.1, color=C["blue"], fontweight="bold")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in tasks_b], fontsize=5.4)
    ax_b.set_xlabel("Fidelity / experimental ranking accuracy (%)", fontsize=6.1)
    ax_b.set_xlim(-5, 152)
    ax_b.set_ylim(-0.6, 10.6)
    ax_b.scatter([], [], s=24, facecolors="white", edgecolors=C["orange"], lw=1.2, label="Unguarded")
    ax_b.scatter([], [], s=26, color=C["blue"], label="G1–G6 guarded")
    ax_b.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.0,
                loc="upper right", ncol=2, handletextpad=0.3, columnspacing=0.8)
    style_axes(ax_b)
    add_panel_label(ax_b, "b", "Paired uplift across 10 core discovery tasks under G1–G6", x=-0.26, y=1.08)

    # ── Panel c: 120-compound wet-lab PKM2 5-stage funnel & compute savings ──
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.38, 1.0], wspace=0.38)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    stgs = ["Library\n(120)", "Rescore\n(24)", "Co-fold\n(12)", "MLIP\n(6)", "MD\n(surv)"]
    xs = np.arange(len(stgs))
    ax_c1.plot(xs, [40, 13, 8, 4, 4], "s-", color=C["slate"], lw=1.35, ms=4.5, label="Reference (148m, 0 err)")
    ax_c1.plot(xs, [40, 13, 7, 3, 3], "o--", color=C["blue"], lw=1.6, ms=5.0, label="Guarded (48m, 0 err)")
    ax_c1.plot(xs, [40, 8, 4, 1, 1], "^-", color=C["orange"], lw=1.35, ms=4.5, label="Default (39m, 231 err)")
    ax_c1.set_xticks(xs)
    ax_c1.set_xticklabels(stgs, fontsize=5.2)
    ax_c1.set_ylabel("Retained true actives", fontsize=6.2)
    ax_c1.set_ylim(0, 44)
    ax_c1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.8, loc="upper right")
    ax_c1.text(0.97, 0.34, "S1 EF20: 1.38→1.88\nS4 ρ: 0.287→1.000",
               transform=ax_c1.transAxes, ha="right", va="bottom", fontsize=4.9,
               bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C["grid"], lw=0.6))
    style_axes(ax_c1)

    xb2 = np.arange(3)
    times_m = [38.7, 148.3, 47.9]
    whs = [150, 560, 191]
    cols_m = [C["orange"], C["slate"], C["blue"]]
    ax_c2.bar(xb2, times_m, width=0.58, color=cols_m, alpha=0.88)
    for x0, tm, wh in zip(xb2, times_m, whs):
        ax_c2.text(x0, tm + 4, f"{tm:.1f}m\n{wh}Wh", ha="center", va="bottom", fontsize=5.0, color=C["ink"])
    ax_c2.set_xticks(xb2)
    ax_c2.set_xticklabels(["Default\n(231 err)", "Ref.\n(0 err)", "Guarded\n(0 err)"], fontsize=5.1)
    ax_c2.set_ylabel("Wall time (min)", fontsize=6.2)
    ax_c2.set_ylim(0, 198)
    ax_c2.text(1.5, 178, "3.10× faster\n65.9% less E", ha="center", va="center", fontsize=5.2,
               color=C["blue"], fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.2", fc="#EFF6FF", ec=C["blue"], lw=0.6))
    style_axes(ax_c2)
    add_panel_label(ax_c1, "c", "120-compound wet-lab PKM2 5-stage funnel & compute savings", x=-0.32, y=1.08)

    # ── Panel d: Single-core CPU guard latency scaling + multi-drug ablation inset ──
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.12, 1.0], wspace=0.38)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    Ns = np.array([1, 10, 100, 1000], dtype=float)
    ax_d1.plot(Ns, [1.54, 0.90, 0.78, 0.756], "s-", color=C["ink"], lw=1.45, ms=4, label="G1–G5 total (0.76 ms)")
    ax_d1.plot(Ns, [0.42, 0.25, 0.21, 0.20], "o-", color=C["blue"], lw=1.1, ms=3.2, label="G1/G5 graph+stereo")
    ax_d1.plot(Ns, [0.06, 0.036, 0.031, 0.029], "^-", color=C["orange"], lw=1.1, ms=3.2, label="G2 charge/mask")
    ax_d1.plot(Ns, [0.015, 0.008, 0.006, 0.005], "v-", color=C["green"], lw=1.0, ms=3.0, label="G3/G4 seed+N_crit")
    ax_d1.axhline(1.0, color=C["red"], ls=":", lw=0.8)
    ax_d1.text(20.0, 1.25, "<1 ms/mol ceiling", fontsize=4.9, color=C["red"], fontweight="bold")
    ax_d1.set_xscale("log")
    ax_d1.set_yscale("log")
    ax_d1.set_ylim(2e-3, 6.0)
    ax_d1.set_xticks([1, 10, 100, 1000])
    ax_d1.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_d1.set_xlabel("Batch size N (molecules)", fontsize=6.0)
    ax_d1.set_ylabel("CPU latency (ms/mol)", fontsize=6.0)
    ax_d1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.5, loc="lower left")
    style_axes(ax_d1)

    abl_lbls = ["Ident.\n(25)", "ProLIF\n(25)", "Mirror\n(21)", "xTB Q\n(24)"]
    abl_u = [0.0, 42.6, 0.0, 62.5]
    abl_g = [92.0, 95.3, 100.0, 100.0]
    xa = np.arange(len(abl_lbls))
    wa = 0.34
    ax_d2.bar(xa - wa / 2, abl_u, wa, color=C["orange"], alpha=0.88, label="Default")
    ax_d2.bar(xa + wa / 2, abl_g, wa, color=C["blue"], alpha=0.90, label="G1–G6")
    for x0, g in zip(xa, abl_g):
        ax_d2.text(x0 + wa / 2, g + 2.5, f"{g:.0f}%", ha="center", va="bottom", fontsize=4.9, color=C["blue"], fontweight="bold")
    ax_d2.set_xticks(xa)
    ax_d2.set_xticklabels(abl_lbls, fontsize=5.2)
    ax_d2.set_ylabel("Recovery (%)", fontsize=6.0)
    ax_d2.set_ylim(0, 118)
    ax_d2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.8, loc="upper left")
    style_axes(ax_d2)
    add_panel_label(ax_d1, "d", "Sub-ms CPU guard overhead & multi-drug ablations", x=-0.28, y=1.08)

    save_dual_en(fig, OUT_DIR / "fig6_ecosystem_and_remediation", extra_dir=extra)


if __name__ == "__main__":
    build_fig5()
    build_fig6()
    print("Redesigned Main Figures 5-6 built successfully.")
