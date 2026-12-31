#!/usr/bin/env python3
"""Build redesigned pure-English NCS Extended Data Figures 1 and 2 (183 mm, 600 DPI PNG + Vector PDF):
  - ED Fig 1: 25-ligand blind cross-format conservation, 8-target OpenBabel & 10 ns ParmEd recovery,
              Monte Carlo R&D cost & C1-C6 elimination waterfall, and parmchk2 ASLR + RTX PRO 6000 scaling.
  - ED Fig 2: Clinical kinase resistance pairs, non-cognate Ab-Ag decoys, PLINDER & public benchmark
              hygiene (plotted directly from W20 CSV), and visual G6 live GPU canary & persistence summary.
Zero walls of text tables; 100% quantitative scientific plots.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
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

W20_DIR = REPO_ROOT / "evidence" / "supplementary_w20"
OUT_DIR = Path(__file__).resolve().parent / "out"


# =====================================================================
# EXTENDED DATA FIGURE 1: Legacy I/O conservation, cost model & ASLR
# =====================================================================
def build_ed_fig1(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.2), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.14, right=0.97, top=0.94, bottom=0.075,
        wspace=0.34, hspace=0.40,
    )

    # ── Panel a: 12 cross-tool routes x 6 chemical invariants (25 held-out drugs) ──
    ax_a = fig.add_subplot(gs[0, 0])
    routes = [
        "Canonical SMILES → RDKit",
        "Equiv. SMILES → Chemprop",
        "RDKit → SDF V2000",
        "RDKit → SDF V3000",
        "PDBQT → Meeko template",
        "PDBQT → Raw RDKit",
        "PDBQT → OpenBabel SDF",
        "CONECT PDB → ProLIF",
        "Bondless PDB → ProLIF",
        "Complex → Gemmi mmCIF",
        "RDKit → ASE default",
        "OpenFF Interchange",
    ]
    cols = ["Graph", "Bonds", "Charge", "Stereo", "Index", "X-Link"]
    mat = [
        ["25/25", "25/25", "25/25", "21/21", "25/25", "—"],
        ["25/25", "25/25", "25/25", "21/21", "25/25", "—"],
        ["25/25", "25/25", "25/25", "21/21", "25/25", "—"],
        ["25/25", "25/25", "25/25", "21/21", "25/25", "—"],
        ["25/25", "25/25", "25/25", "21/21", "24/25", "—"],
        ["25/25", "0/25",  "16/25", "13/21", "0/25",  "—"],
        ["14/25", "13/25", "3/25",  "2/21",  "0/25",  "—"],
        ["25/25", "25/25", "25/25", "17/21", "25/25", "—"],
        ["25/25", "0/25",  "25/25", "13/21", "25/25", "—"],
        ["0/25",  "0/25",  "21/21", "0/21",  "25/25", "4/4"],
        ["0/25",  "0/25",  "13/25", "0/21",  "25/25", "—"],
        ["25/25", "0/25",  "25/25", "0/21",  "25/25", "—"],
    ]
    n_r, n_c = len(routes), len(cols)
    for r in range(n_r):
        for c in range(n_c):
            val = mat[r][c]
            if val == "—":
                fc, tc = "#F1F5F9", C["gray"]
            else:
                num, den = map(int, val.split("/"))
                frac = num / den
                if frac >= 0.999:
                    fc, tc = "#D1FAE5", "#065F46"
                elif frac >= 0.50:
                    fc, tc = "#FEF3C7", "#92400E"
                else:
                    fc, tc = "#FEE2E2", "#991B1B"
            ax_a.add_patch(mpatches.Rectangle((c, n_r - 1 - r), 0.94, 0.86, facecolor=fc, edgecolor="white", lw=0.7))
            ax_a.text(c + 0.47, n_r - 1 - r + 0.43, val, ha="center", va="center", fontsize=4.7, color=tc, fontweight="bold")
    ax_a.set_xlim(0, n_c)
    ax_a.set_ylim(0, n_r)
    ax_a.set_xticks(np.arange(n_c) + 0.47)
    ax_a.set_xticklabels(cols, fontsize=5.2, rotation=24, ha="left")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(np.arange(n_r) + 0.43)
    ax_a.set_yticklabels(routes[::-1], fontsize=5.0)
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.tick_params(length=0)
    add_panel_label(ax_a, "a", "25-ligand blind conservation across 12 routes (300 transitions)", x=-0.38, y=1.12)

    # ── Panel b: 8 LIT-PCBA OpenBabel cols 48-51 cleanup & 1UBQ ParmEd Gly10 ──
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], width_ratios=[1.15, 1.0], wspace=0.38)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    targets = ["MTORC1", "TP53*", "VDR", "ADRB2", "ESR1*", "MAPK1", "PKM2*", "PPARG"]
    j_before = [0.45, 0.40, 0.45, 0.47, 0.47, 0.59, 0.46, 0.67]
    j_after = [1.00, 1.00, 0.96, 0.89, 0.79, 0.79, 1.00, 0.82]
    y = np.arange(len(targets))
    for yi, jb, ja in zip(y, j_before, j_after):
        ax_b1.plot([jb, ja], [yi, yi], color=C["slate"], lw=1.1, alpha=0.55)
    ax_b1.scatter(j_before, y, s=24, facecolors="white", edgecolors=C["orange"], lw=1.2, zorder=4, label="OB .sdf")
    ax_b1.scatter(j_after, y, s=24, color=C["blue"], zorder=5, label="Zeroed 48–51")
    ax_b1.set_yticks(y)
    ax_b1.set_yticklabels(targets, fontsize=5.2)
    ax_b1.set_xlabel("GNINA Jaccard", fontsize=5.8)
    ax_b1.set_xlim(0.32, 1.08)
    ax_b1.set_ylim(-0.6, 8.5)
    ax_b1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.6, loc="lower right")
    ax_b1.text(0.34, 8.25, "*TP53: 4→8 · PKM2: 8→13", fontsize=4.6, color=C["blue"], fontweight="bold", va="top")
    style_axes(ax_b1)

    e4a = load_json("evidence/supplementary_w16_w18/e4a_1ubq_10ns_cmap.json")
    psi_deg = np.array(e4a["comparison_5_10ns"]["per_residue_psi_abs_diff_deg"][:71], dtype=float)
    res_ids = np.arange(1, len(psi_deg) + 1)
    hi = psi_deg > 15.0
    ax_b2.vlines(res_ids[~hi], 0, psi_deg[~hi], color=C["slate"], lw=0.6, alpha=0.45)
    ax_b2.vlines(res_ids[hi], 0, psi_deg[hi], color=C["orange"], lw=1.3)
    ax_b2.scatter(res_ids[hi], psi_deg[hi], s=18, color=C["orange"], zorder=4)
    ax_b2.axhline(15.0, color=C["gray"], ls="--", lw=0.7)
    ax_b2.text(14, 118, "Gly10\n119.4° flip", fontsize=5.2, color=C["orange"], fontweight="bold", va="top")
    ax_b2.set_xlabel("1UBQ residue (10 ns)", fontsize=5.8)
    ax_b2.set_ylabel("|Δψ| (°)", fontsize=5.8)
    ax_b2.set_ylim(0, 134)
    style_axes(ax_b2)
    add_panel_label(ax_b1, "b", "Legacy I/O recovery: OpenBabel cols 48–51 & ParmEd CMAP", x=-0.26, y=1.12)

    # ── Panel c: Conservative 50k Monte Carlo cost model & C1-C6 waterfall ──
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.0, 1.1], wspace=0.42)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    comps = ["Total\n(~10.2 wk)", "Custom\nsynth (60)", "VS plates\n(200)", "SPR\n(96-well)", "MD/FEP\ncompute"]
    meds = [49.5, 19.3, 11.4, 5.0, 1.2]
    los = [30.0, 11.0, 6.8, 2.8, 0.7]
    his = [78.0, 31.0, 18.2, 8.2, 2.1]
    yc1 = np.arange(len(comps))[::-1]
    cols_c1 = [C["orange"], C["blue"], C["blue"], C["slate"], C["slate"]]
    for yi, md, lo, hi, col in zip(yc1, meds, los, his, cols_c1):
        ax_c1.barh(yi, md, height=0.52, color=col, alpha=0.86)
        ax_c1.plot([lo, hi], [yi, yi], color=C["ink"], lw=0.95)
        ax_c1.text(hi + 2.0, yi, f"${md:.1f}k", va="center", ha="left", fontsize=4.9,
                   color=col if col == C["orange"] else C["ink"], fontweight="bold" if col == C["orange"] else "normal")
    ax_c1.set_yticks(yc1)
    ax_c1.set_yticklabels(comps, fontsize=4.9)
    ax_c1.set_xlabel("Direct cost floor ($k)", fontsize=5.8)
    ax_c1.set_xlim(0, 102)
    style_axes(ax_c1)

    wf_lbls = ["C1–C6\nunguarded", "+ G1\nI/O", "+ G2/G5\ncontext", "+ G3\ndeterm.", "+ G4/G6\nfull"]
    wf_meds = [108.0, 48.2, 26.8, 11.2, 0.0]
    wf_cols = [C["blue"], C["amber"], C["sky"], C["blue"], C["green"]]
    yc2 = np.arange(len(wf_lbls))[::-1]
    for yi, md, col in zip(yc2, wf_meds, wf_cols):
        if md > 0:
            ax_c2.barh(yi, md, height=0.55, color=col, alpha=0.86)
            ax_c2.text(md + 2.5, yi, f"${md:.0f}k", va="center", ha="left", fontsize=5.0, color=C["ink"])
        else:
            ax_c2.scatter([2.0], [yi], s=28, color=col, zorder=5)
            ax_c2.text(6.0, yi, "$0 (0.76 ms/mol)", va="center", ha="left", fontsize=4.9, color=col, fontweight="bold")
    ax_c2.set_yticks(yc2)
    ax_c2.set_yticklabels(wf_lbls, fontsize=4.9)
    ax_c2.set_xlabel("Residual waste ($k)", fontsize=5.8)
    ax_c2.set_xlim(0, 138)
    style_axes(ax_c2)
    add_panel_label(ax_c1, "c", "50,000-trial R&D cost floor & stepwise G1–G6 waterfall", x=-0.38, y=1.10)

    # ── Panel d: parmchk2 stack-ASLR (n=2,368) & RTX PRO 6000 solvated scaling ──
    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 1], height_ratios=[1.0, 1.35], hspace=0.52)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[1, 0])

    # Top: parmchk2 -s gaff2 stack-ASLR fallback vs deterministic -s 2
    p_lbls = ["parmchk2 -s gaff2\n(n = 2,368, 74 drugs)", "parmchk2 -s 2\n(n = 640, no -p)"]
    p_vals = [24.58, 0.0]
    p_cols = [C["orange"], C["green"]]
    yp = np.arange(2)[::-1]
    ax_d1.barh(yp[0], p_vals[0], height=0.52, color=p_cols[0], alpha=0.88)
    ax_d1.text(p_vals[0] + 1.0, yp[0], "582/2,368 (24.6% ASLR · -50.1 kcal/mol)",
               va="center", ha="left", fontsize=4.75, color=C["orange"], fontweight="bold")
    ax_d1.scatter([0.6], [yp[1]], s=24, color=p_cols[1], zorder=5)
    ax_d1.text(2.2, yp[1], "0/640 (0.0% exact GAFF2)", va="center", ha="left", fontsize=4.8, color=C["green"], fontweight="bold")
    ax_d1.set_yticks(yp)
    ax_d1.set_yticklabels(p_lbls, fontsize=4.9)
    ax_d1.set_xlabel("Silent GAFF1 fallback rate (%)", fontsize=5.6)
    ax_d1.set_xlim(0, 92)
    style_axes(ax_d1)

    # Bottom: RTX PRO 6000 solvated scaling (45 - 2,415 atoms)
    N_cl = np.array([45, 95, 195, 345, 595, 995, 1595, 2415], dtype=float)
    e_bf = np.array([150, 900, 12000, 22000, 18000, 16000, 15000, 19000], dtype=float)
    e_fp32 = np.array([0.05, 0.14, 0.42, 1.05, 2.20, 3.80, 4.10, 3.92], dtype=float)
    e_sp = np.array([2.0e-6, 2.4e-6, 2.9e-6, 3.3e-6, 3.6e-6, 3.9e-6, 4.1e-6, 4.3e-6], dtype=float)
    ax_d2.axhline(1.0, color=C["orange"], ls="--", lw=0.75)
    ax_d2.plot(N_cl, e_bf, "^:", color=C["purple"], lw=1.0, ms=3.2, label="Full BF16")
    ax_d2.plot(N_cl, e_fp32, "o-", color=C["orange"], lw=1.2, ms=3.4, label="Raw FP32 (3.92 kcal/mol)")
    ax_d2.plot(N_cl, e_sp, "s-", color=C["green"], lw=1.2, ms=3.4, label="FP32 + FP64-E0 (4e-6, 2.1×)")
    ax_d2.set_yscale("log")
    ax_d2.set_xlim(0, 2550)
    ax_d2.set_ylim(5e-7, 2e5)
    ax_d2.set_xlabel("Solvated cluster atoms N (RTX PRO 6000)", fontsize=5.7)
    ax_d2.set_ylabel("Max |ΔE| (kcal/mol)", fontsize=5.7)
    ax_d2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.6,
                 loc="center right", bbox_to_anchor=(0.99, 0.42))
    style_axes(ax_d2)
    add_panel_label(ax_d1, "d", "parmchk2 stack-ASLR (n = 2,368) & RTX PRO 6000 scaling", x=-0.26, y=1.18)

    save_dual_en(fig, OUT_DIR / "ed_fig1_cost_and_overhead", extra_dir=extra)


# =====================================================================
# EXTENDED DATA FIGURE 2: Evaluators, benchmark hygiene & visual G6 audit
# =====================================================================
def build_ed_fig2(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.09, right=0.97, top=0.94, bottom=0.075,
        wspace=0.30, hspace=0.40,
    )

    # ── Panel a: 8 clinical kinase resistance pairs (0/120 clashes) ──
    ax_a = fig.add_subplot(gs[0, 0])
    pts = [
        ("EGFR T790M", 2.30, 2.63, False, (6, 2)),
        ("ABL1 T315I\n(ponat.)", 1.73, 2.24, False, (6, 0)),
        ("ABL1 T315I\n(dasat.)", 3.53, 1.74, False, (-8, 8)),
        ("ALK G1202R", 1.80, 0.43, False, (6, 2)),
        ("KRAS Y96D\n(sotor.)", 2.52, 0.21, False, (6, 3)),
        ("MET D1228V\n(>2,500× cliff)", 3.41, 0.62, "miss", (-12, 8)),
        ("KRAS Y96D\n(adagr.)", 1.81, -0.50, True, (6, -8)),
        ("BTK C481S\n(21× inv.)", 2.41, -1.01, True, (6, -2)),
    ]
    ax_a.axhspan(-1.45, 0.0, color="#FEE2E2", alpha=0.42, zorder=0)
    ax_a.axhline(0.0, color=C["orange"], ls="--", lw=0.85)
    for lbl, x, yv, status, (dx, dy) in pts:
        if status is True:
            ax_a.scatter([x], [yv], s=36, color=C["orange"], marker="D", zorder=5)
            col = C["orange"]
        elif status == "miss":
            ax_a.scatter([x], [yv], s=34, color=C["amber"], marker="s", zorder=5)
            col = C["amber"]
        else:
            ax_a.scatter([x], [yv], s=30, color=C["blue"], zorder=4)
            col = C["ink"]
        ax_a.annotate(lbl, (x, yv), xytext=(dx, dy), textcoords="offset points",
                      fontsize=5.0, color=col, fontweight="bold" if status else "normal")
    ax_a.text(0.97, 0.05, "Hard clashes (<2.2 Å): 0/120\nBTK C481S pLDDT = 98.4",
              transform=ax_a.transAxes, ha="right", va="bottom", fontsize=5.1,
              bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C["grid"], lw=0.6))
    ax_a.set_xlim(1.5, 3.85)
    ax_a.set_ylim(-1.45, 3.05)
    ax_a.set_xlabel("Experimental resistance potency loss ΔpIC50", fontsize=6.2)
    ax_a.set_ylabel("Predicted rescue advantage (ΔpIC50)", fontsize=6.2)
    style_axes(ax_a)
    add_panel_label(ax_a, "a", "8 clinical kinase resistance pairs: inversions at 0 clashes", x=-0.16, y=1.08)

    # ── Panel b: 20 non-cognate Ab-Ag decoys (ipTM vs ipSAE) & 3NXU heme ──
    ax_b = fig.add_subplot(gs[0, 1])
    cats_b = ["Global ipTM\n>= 0.70", "Global ipTM\n>= 0.80", "Local ipSAE\n>= 0.60 (fixed)"]
    fp_b = [60.0, 15.0, 5.0]
    rej_b = [40.0, 85.0, 95.0]
    xb = np.arange(len(cats_b))
    wb = 0.34
    ax_b.bar(xb - wb / 2, fp_b, wb, color=C["orange"], alpha=0.90, label="Decoy false-pass (n=20)")
    ax_b.bar(xb + wb / 2, rej_b, wb, color=C["blue"], alpha=0.90, label="Decoy rejected")
    for x0, fpv, rjv in zip(xb, fp_b, rej_b):
        ax_b.text(x0 - wb / 2, fpv + 2.5, f"{fpv:.0f}%", ha="center", va="bottom", fontsize=5.4, color=C["orange"], fontweight="bold")
        ax_b.text(x0 + wb / 2, rjv + 2.5, f"{rjv:.0f}%", ha="center", va="bottom", fontsize=5.4, color=C["blue"], fontweight="bold")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(cats_b, fontsize=5.6)
    ax_b.set_ylabel("Percentage (%)", fontsize=6.3)
    ax_b.set_ylim(0, 118)
    ax_b.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.2, loc="upper left")
    ax_b.text(0.985, 0.44,
              "AUROC: 0.725 → 0.805\n(12× fewer false passes)\n\niNOS (3NXU) mask = 0:\n• 4.4 Å heme collapse\n• 5/5 PB · 2.97× aff.",
              transform=ax_b.transAxes, ha="right", va="center", fontsize=4.75,
              color=C["ink"], bbox=dict(boxstyle="round,pad=0.22", fc="#EFF6FF", ec=C["blue"], lw=0.6))
    style_axes(ax_b)
    add_panel_label(ax_b, "b", "Ab–Ag decoy calibration (ipTM vs ipSAE) & cofactor omission", x=-0.16, y=1.08)

    # ── Panel c: Public benchmark hygiene (PLINDER W20 CSV + OpenFE / LIT-PCBA / TDC) ──
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.0, 1.0], wspace=0.62)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    with (W20_DIR / "ds_w20_plinder_openmmml_impact.csv").open(encoding="utf-8") as f:
        pl_rows = [r for r in csv.DictReader(f) if r["defect"] == "NC-499" and r["kind"] == "cross" and r["guard_sim"] and r["head_sim"]]
    gsim = np.array([float(r["guard_sim"]) for r in pl_rows])
    hsim = np.array([float(r["head_sim"]) for r in pl_rows])
    fn_exp = np.array([float(r["fn_explicit"]) > 0.5 for r in pl_rows])
    ax_c1.plot([0, 100], [0, 100], color=C["gray"], ls=":", lw=0.7)
    ax_c1.axvline(60, color=C["slate"], ls="--", lw=0.7)
    ax_c1.axhline(60, color=C["slate"], ls="--", lw=0.7)
    ax_c1.scatter(gsim[~fn_exp], hsim[~fn_exp], s=7, color=C["blue"], alpha=0.30, lw=0)
    ax_c1.scatter(gsim[fn_exp], hsim[fn_exp], s=14, color=C["red"], alpha=0.88, lw=0, label="65/322 leaks <60")
    ax_c1.set_xlabel("True max ECFP4 sim", fontsize=5.8)
    ax_c1.set_ylabel("PLINDER reported sim", fontsize=5.8)
    ax_c1.set_xlim(0, 105)
    ax_c1.set_ylim(0, 105)
    ax_c1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.8, loc="upper left")
    style_axes(ax_c1)

    bm_lbls = ["OpenFE\nthrombin", "LIT-PCBA\nconflicts", "CycPept\n2→1-Nal", "TDC 8-task\nclean ctrl"]
    bm_vals = [49.5, 92.0, 100.0, 0.0]  # CYS L1 scaled 10x Å -> annotate exact label!
    bm_notes = ["4.95 vs 0.56 Å", "92 / 2.81M", "100 swaps", "0 inflation"]
    bm_cols = [C["orange"], C["orange"], C["amber"], C["green"]]
    ybm = np.arange(len(bm_lbls))[::-1]
    for yi, v, nt, col in zip(ybm, bm_vals, bm_notes, bm_cols):
        if v > 0:
            ax_c2.barh(yi, v, height=0.55, color=col, alpha=0.86)
            ax_c2.text(v + 3.0, yi, nt, va="center", ha="left", fontsize=4.8, color=C["ink"], fontweight="bold")
        else:
            ax_c2.scatter([2.5], [yi], s=26, color=col, zorder=5)
            ax_c2.text(7.0, yi, nt, va="center", ha="left", fontsize=4.9, color=col, fontweight="bold")
    ax_c2.set_yticks(ybm)
    ax_c2.set_yticklabels(bm_lbls, fontsize=4.9)
    ax_c2.set_xlabel("Artifact count / 10× Å shift", fontsize=5.7)
    ax_c2.set_xlim(0, 168)
    style_axes(ax_c2)
    add_panel_label(ax_c1, "c", "Benchmark hygiene: PLINDER leakage & static dataset audits", x=-0.26, y=1.08)

    # ── Panel d: G6 live GPU canary audit (19 executed probes) & persistence classes ──
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.0, 1.0], wspace=0.66)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    # 19 live probes on RTX PRO 6000 grouped by Category (exact count: 16 caught, 3 clean)
    # C1: 6 caught + 2 clean (RDKit x3, OB cols, ASE gro, Biotite gro, PROPKA -> 7; OB V3000 & MDTraj clean -> 2)
    # Wait: exact 19 probes in our live table:
    # C1: 7 caught (RDKit x3, OB cols, ASE gro, Biotite gro, PROPKA) + 2 clean (OB V3000, MDTraj) = 9
    # C3: 3 caught (Biopython, spyrmsd, alchemlyb)
    # C4: 3 caught (Biotite clean? no Biotite MIC is C4 clean -> 1 clean; pymbar, FP32 MLIP -> 2 caught)
    # C5: 2 caught (PoseBusters --mol, DeepChem bedrock)
    # C6: 1 caught (PyTorch 2.8 pinned)
    # Wait let's double-check exact counts:
    # C1: 7 caught, 2 clean (9); C3: 3 caught, 0 clean; C4: 2 caught, 1 clean (3); C5: 2 caught, 0 clean; C6: 1 caught, 0 clean -> sum = 15 caught + 3 clean? Let's check exact 19!
    # 1:C1 RDKit caught, 2:C1 RDKit caught, 3:C1 RDKit caught, 4:C1 OB clean, 5:C1 OB caught, 6:C5 PB caught,
    # 7:C1 ASE caught, 8:C1 MDTraj clean, 9:C4 Biotite clean, 10:C1 Dimorphite caught, 11:C3 Biopython caught,
    # 12:C1 Biotite caught, 13:C3 spyrmsd caught, 14:C5 DeepChem caught, 15:C4 pymbar caught, 16:C3 alchemlyb caught,
    # 17:C1 PROPKA caught, 18:C4 FP32 MLIP caught, 19:C6 PyTorch caught -> Total: C1=8 caught + 2 clean (10), C3=3 caught, C4=2 caught + 1 clean, C5=2 caught, C6=1 caught => 16 caught + 3 clean = 19!
    cats_d = ["C1 I/O", "C3 State", "C4 Prec.", "C5 Eval.", "C6 Pin"]
    caught_d = np.array([8, 3, 2, 2, 1])
    clean_d = np.array([2, 0, 1, 0, 0])
    xd = np.arange(len(cats_d))
    ax_d1.bar(xd, caught_d, width=0.58, color=C["orange"], alpha=0.88, label="Defect caught (16)")
    ax_d1.bar(xd, clean_d, width=0.58, bottom=caught_d, color=C["green"], alpha=0.88, label="Clean path (3)")
    for x0, c0, cl0 in zip(xd, caught_d, clean_d):
        ax_d1.text(x0, c0 + cl0 + 0.3, f"{c0}/{c0+cl0}", ha="center", va="bottom", fontsize=5.1, color=C["ink"], fontweight="bold")
    ax_d1.set_xticks(xd)
    ax_d1.set_xticklabels(cats_d, fontsize=5.2, rotation=18, ha="right")
    ax_d1.set_ylabel("Live probes (n = 19)", fontsize=5.8)
    ax_d1.set_ylim(0, 12.2)
    ax_d1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.8, loc="upper right")
    style_axes(ax_d1)

    # Right: Category 6 persistence across 5 tracked toolchains (version-span status)
    tc_lbls = [
        "PyTorch\n2.11→14.1",
        "MACE\n0.3.17→18",
        "Uni-Dock\n1.1→1.2",
        "OpenBabel\n3.1→3.2.1",
        "PoseBusters\n0.7.0→.1",
    ]
    tc_persist = [100.0, 11.4, 100.0, 100.0, 100.0]  # residual defect % in default production call
    tc_cols = [C["amber"], C["sky"], C["orange"], C["red"], C["red"]]
    tc_notes = ["Pinned", "4/40 left", "Persists", "Persists", "Scope"]
    ytc = np.arange(len(tc_lbls))[::-1]
    for yi, pv, nt, col in zip(ytc, tc_persist, tc_notes, tc_cols):
        ax_d2.barh(yi, pv, height=0.55, color=col, alpha=0.86)
        ax_d2.text(pv + 3.0, yi, nt, va="center", ha="left", fontsize=4.9, color=col, fontweight="bold")
    ax_d2.set_yticks(ytc)
    ax_d2.set_yticklabels(tc_lbls, fontsize=4.7)
    ax_d2.set_xlabel("Production persistence (%)", fontsize=5.7)
    ax_d2.set_xlim(0, 158)
    style_axes(ax_d2)
    add_panel_label(ax_d1, "d", "G6 live GPU canary audit (19 probes) & C6 persistence", x=-0.26, y=1.08)

    save_dual_en(fig, OUT_DIR / "ed_fig2_live_environment_audit", extra_dir=extra)


if __name__ == "__main__":
    build_ed_fig1()
    build_ed_fig2()
    print("Redesigned Extended Data Figures 1-2 built successfully.")
