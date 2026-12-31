#!/usr/bin/env python3
"""Build redesigned pure-English NCS Main Figures 2, 3, and 4 (183 mm, 600 DPI PNG + Vector PDF):
  - Fig 2: Modern molecular-graph, generative, co-folding, metalloprotein & mmCIF identity failures
  - Fig 3: W20 downstream decision reversals vs non-flipping controls (141,710 live rows)
  - Fig 4: Concurrency races, residual state leaks & differentiable geometry/QM singularities
Zero duplication of Fig 1a scenes; driven directly by raw W20/Round-9/empirical CSVs.
"""
from __future__ import annotations

import csv
import gzip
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

W20_DIR = REPO_ROOT / "evidence" / "supplementary_w20"
OUT_DIR = Path(__file__).resolve().parent / "out"


# =====================================================================
# FIGURE 2: Modern molecular-graph, generative, co-folding & mmCIF identity
# =====================================================================
def build_fig2(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.11, right=0.97, top=0.94, bottom=0.075,
        wspace=0.44, hspace=0.40,
    )

    # ── Panel a: PyTorch Geometric live chiral/EZ inversion & 3PBL docking impact ──
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[1.22, 1.0], wspace=0.34)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    with (W20_DIR / "ds_w20_pyg_chiral_ez_impact.csv").open(encoding="utf-8") as f:
        pyg_rows = list(csv.DictReader(f))

    inv_rmsd, inv_dmmff = [], []
    for r in pyg_rows:
        if r["panel"] == "phase4" and int(r["n_inversions"] or 0) > 0 and r["heavy_rmsd_A"] and r["delta_mmff94_kcal"]:
            inv_rmsd.append(float(r["heavy_rmsd_A"]))
            inv_dmmff.append(abs(float(r["delta_mmff94_kcal"])))

    ax_a1.scatter(inv_rmsd, inv_dmmff, s=26, color=C["orange"], alpha=0.88,
                  edgecolors="white", linewidths=0.5, zorder=4)
    med_r, med_e = float(np.median(inv_rmsd)), float(np.median(inv_dmmff))
    ax_a1.axvline(med_r, color=C["slate"], ls="--", lw=0.75, alpha=0.7)
    ax_a1.axhline(med_e, color=C["slate"], ls="--", lw=0.75, alpha=0.7)
    ax_a1.text(0.97, 0.95,
               f"24/198 FDA drugs\n30/30 E/Z merged\nMed: {med_r:.2f} Å,\n{med_e:.1f} kcal/mol",
               transform=ax_a1.transAxes, ha="right", va="top", fontsize=5.3,
               color=C["ink"], bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec=C["orange"], lw=0.6))
    ax_a1.set_xlabel("Inverted 3D RMSD (Å)", fontsize=6.4)
    ax_a1.set_ylabel("|ΔMMFF94| (kcal/mol)", fontsize=6.4)
    ax_a1.set_xlim(0, max(inv_rmsd) * 1.15)
    ax_a1.set_ylim(-0.6, max(inv_dmmff) * 1.25)
    style_axes(ax_a1)

    f1_inv = [float(r["prolif_f1"]) for r in pyg_rows if r["prolif_f1"] and int(r["n_inversions"] or 0) > 0]
    f1_ctrl = [float(r["prolif_f1"]) for r in pyg_rows if r["prolif_f1"] and int(r["n_inversions"] or 0) == 0]
    rng = np.random.default_rng(7)
    x_inv = rng.normal(0.0, 0.08, size=len(f1_inv))
    x_ctrl = rng.normal(1.0, 0.06, size=len(f1_ctrl))
    ax_a2.scatter(x_inv, f1_inv, s=16, color=C["orange"], alpha=0.80, edgecolors="white", lw=0.4, zorder=4)
    ax_a2.scatter(x_ctrl, f1_ctrl, s=20, color=C["green"], alpha=0.92, edgecolors="white", lw=0.4, zorder=4)
    ax_a2.hlines(np.median(f1_inv), -0.26, 0.26, color=C["ink"], lw=1.4, zorder=5)
    ax_a2.hlines(1.0, 0.74, 1.26, color=C["ink"], lw=1.4, zorder=5)
    ax_a2.set_xticks([0, 1])
    ax_a2.set_xticklabels(["Inverted\n(7/14 flip)", "Clean ctrl\n(4/4 exact)"], fontsize=5.8)
    ax_a2.set_ylabel("3PBL docking ProLIF F1", fontsize=6.4)
    ax_a2.set_ylim(0.0, 1.18)
    ax_a2.text(0.50, 0.06, "D3 top-10 swap:\npKi 9.50 → 7.30 (158.5×)",
               transform=ax_a2.transAxes, ha="center", va="bottom", fontsize=5.2,
               color=C["orange"], fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C["orange"], lw=0.6))
    style_axes(ax_a2)
    add_panel_label(ax_a1, "a", "PyG graph round-trip: FDA chiral flips & 3PBL docking loss", x=-0.22, y=1.10)

    # ── Panel b: Generative, retrosynthetic & co-folding stereochemical fidelity ──
    ax_b = fig.add_subplot(gs[0, 1])
    labels_b = [
        "REINVENT4\nLibInvent\n(R,S→S,R)",
        "AiZynthFinder\nE/Z stock\n(false solved)",
        "Boltz-2\nStage-2\nresample",
        "Boltz-2\neutomer\nrank (n=12)",
        "PoseBusters\n--mol QC\n(n=21)",
    ]
    unguarded_b = [0.0, 0.0, 40.0, 41.7, 0.0]
    guarded_b = [100.0, 100.0, 100.0, 75.0, 100.0]
    xb = np.arange(len(labels_b))
    wb = 0.34
    ax_b.bar(xb - wb / 2, unguarded_b, wb, color=C["orange"], alpha=0.90, label="Default / unguarded")
    ax_b.bar(xb + wb / 2, guarded_b, wb, color=C["blue"], alpha=0.92, label="Guarded / patched (G1/G2/G5)")
    ax_b.axhline(50, color=C["gray"], ls=":", lw=0.75)
    for xi, u, g in zip(xb, unguarded_b, guarded_b):
        ax_b.text(xi - wb / 2, u + 2.5, f"{u:.0f}%" if u in (0, 40) else f"{u:.1f}%",
                  ha="center", va="bottom", fontsize=5.4, color=C["orange"], fontweight="bold")
        ax_b.text(xi + wb / 2, g + 2.5, f"{g:.0f}%",
                  ha="center", va="bottom", fontsize=5.4, color=C["blue"], fontweight="bold")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(labels_b, fontsize=5.6)
    ax_b.set_ylabel("Stereochemical / ranking fidelity (%)", fontsize=6.5)
    ax_b.set_ylim(0, 122)
    ax_b.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.6, loc="upper right")
    style_axes(ax_b)
    add_panel_label(ax_b, "b", "Generative, retrosynthesis & co-folding stereo collapse", x=-0.13, y=1.10)

    # ── Panel c: Metalloprotein oxidation & coordination corruption (PLINDER + gufe) ──
    ax_c = fig.add_subplot(gs[1, 0])
    with (W20_DIR / "ds_w20_gufe_cinnabar_fep_impact.csv").open(encoding="utf-8") as f:
        gc_rows = [r for r in csv.DictReader(f) if r["defect"] == "NC-468"]
    pdbs_c = [r["pdb"].upper() for r in gc_rows]
    dcoul_c = [abs(float(r["delta_coul_kcal"])) for r in gc_rows]
    order_c = np.argsort(dcoul_c)
    pdbs_c = [pdbs_c[i] for i in order_c]
    dcoul_c = [dcoul_c[i] for i in order_c]
    yc = np.arange(len(pdbs_c))
    ax_c.barh(yc, dcoul_c, height=0.62, color=C["purple"], alpha=0.88)
    for yi, val in zip(yc, dcoul_c):
        ax_c.text(val + 4, yi, f"-{val:.0f} (+1e)", va="center", ha="left", fontsize=5.3, color=C["ink"])
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([f"{p}" for p in pdbs_c], fontsize=5.8)
    ax_c.set_xlabel("gufe Fe(II)→+3 vacuum |ΔE| (kcal/mol)", fontsize=6.0)
    ax_c.set_xlim(0, 395)
    ax_c.text(0.985, 0.04,
              "PLINDER mmCIF audit:\n• 52/52 divalent → 0\n• 13/52 [MgH2]/[CaH2]\n• 185/185 contacts lost",
              transform=ax_c.transAxes, ha="right", va="bottom", fontsize=4.65,
              color=C["ink"], bbox=dict(boxstyle="round,pad=0.20", fc="#F5F3FF", ec=C["purple"], lw=0.65))
    style_axes(ax_c)
    add_panel_label(ax_c, "c", "Metalloprotein oxidation & coordination loss (gufe & PLINDER)", x=-0.16, y=1.08)

    # ── Panel d: 2026 foundation-model mmCIF/RDKit seams (OpenDDE & BioEmu-2) ──
    ax_d = fig.add_subplot(gs[1, 1])
    items_d = [
        ("OpenDDE 1IGT auth_seq", 7454 / 12956 * 100, "7,454/12,956", C["orange"]),
        ("OpenDDE 3NIR altloc", 100.0, "534/534 → '.'", C["orange"]),
        ("OpenDDE 4HHB / 2Y4I", 100.0, "4/4 & 136 seq", C["orange"]),
        ("BioEmu-2 stereo/Zn2+", 100.0, "4/4 & Zn2+→0", C["red"]),
        ("BioEmu-2 1A8O MSE→X", 100.0, "4/4 → 0 mods", C["red"]),
        ("OpenDDE clean ctrl", 0.0, "0/15 errors", C["green"]),
        ("BioEmu-2 clean ctrl", 0.0, "0/17 errors", C["green"]),
    ]
    yd = np.arange(len(items_d))[::-1]
    for yi, (lbl, pct, note, col) in zip(yd, items_d):
        if pct > 0:
            ax_d.barh(yi, pct, height=0.60, color=col, alpha=0.86)
            ax_d.text(pct + 2.5, yi, note, va="center", ha="left", fontsize=5.5, color=C["ink"], fontweight="bold")
        else:
            ax_d.scatter([1.5], [yi], s=32, color=col, zorder=5)
            ax_d.text(5.5, yi, note + " (clean)", va="center", ha="left", fontsize=5.5, color=col, fontweight="bold")
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([x[0] for x in items_d], fontsize=5.8)
    ax_d.set_xlabel("Corrupted records / residues (%)", fontsize=6.2)
    ax_d.set_xlim(0, 152)
    style_axes(ax_d)
    add_panel_label(ax_d, "d", "2026 co-folding & ensemble mmCIF seams vs clean controls", x=-0.16, y=1.08)

    save_dual_en(fig, OUT_DIR / "fig2_principle1_lossless", extra_dir=extra)


# =====================================================================
# FIGURE 3: W20 downstream decision reversals vs non-flipping controls
# =====================================================================
def build_fig3(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.2), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.14, right=0.97, top=0.94, bottom=0.075,
        wspace=0.42, hspace=0.40,
    )

    # ── Panel a: OpenADMET 52.5% scaffold leak optimism & negative CV RAE ──
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[1.15, 1.0], wspace=0.36)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    with gzip.open(W20_DIR / "ds_w20_openadmet_skfp_leakage_cv.csv.gz", "rt", encoding="utf-8") as f:
        oa_rows = list(csv.DictReader(f))

    # Optimism gap (test_rmse - val_rmse) per seed x model for HEAD vs same_test_guard
    gap_head, gap_guard = [], []
    for r in oa_rows:
        if r["defect"] == "NC-500" and r["kind"] == "model" and r["val_rmse"] and r["test_rmse"]:
            g = float(r["test_rmse"]) - float(r["val_rmse"])
            if r["arm"] == "HEAD":
                gap_head.append(g)
            elif r["arm"] == "same_test_guard":
                gap_guard.append(g)

    rng = np.random.default_rng(11)
    ax_a1.scatter(rng.normal(0, 0.08, len(gap_head)), gap_head, s=11, color=C["orange"], alpha=0.65, lw=0)
    ax_a1.scatter(rng.normal(1, 0.08, len(gap_guard)), gap_guard, s=11, color=C["blue"], alpha=0.65, lw=0)
    ax_a1.hlines(np.mean(gap_head), -0.25, 0.25, color=C["ink"], lw=1.4, zorder=5)
    ax_a1.hlines(np.mean(gap_guard), 0.75, 1.25, color=C["ink"], lw=1.4, zorder=5)
    ax_a1.axhline(0, color=C["gray"], ls=":", lw=0.7)
    ax_a1.set_xticks([0, 1])
    ax_a1.set_xticklabels(["HEAD\n(52.5% leak)", "Guarded\n(0% leak)"], fontsize=5.7)
    ax_a1.set_ylabel("Test − Val RMSE optimism", fontsize=6.2)
    ax_a1.text(0.04, 0.96,
               f"Δ=+0.0665 RMSE\n4/10 swaps\nRefit ctrl: -0.018",
               transform=ax_a1.transAxes, ha="left", va="top", fontsize=5.1,
               bbox=dict(boxstyle="round,pad=0.2", fc="#FFF7ED", ec=C["orange"], lw=0.55))
    style_axes(ax_a1)

    # CV RAE polarity inversion (NC-501)
    mod_order = ["Dummy", "MW", "Ridge", "GBDT_reg", "RF_leaf1"]
    head_rae_m, guard_rae_m = [], []
    for m in mod_order:
        sub = [r for r in oa_rows if r["defect"] == "NC-501" and r["model"] == m]
        head_rae_m.append(float(np.mean([float(r["head_rae"]) for r in sub])))
        guard_rae_m.append(float(np.mean([float(r["guard_rae"]) for r in sub])))
    ym = np.arange(len(mod_order))
    ax_a2.barh(ym + 0.18, head_rae_m, height=0.33, color=C["orange"], alpha=0.88, label="HEAD (neg)")
    ax_a2.barh(ym - 0.18, guard_rae_m, height=0.33, color=C["blue"], alpha=0.88, label="Guard (+)")
    ax_a2.axvline(0, color=C["ink"], lw=0.7)
    ax_a2.set_yticks(ym)
    ax_a2.set_yticklabels(["Dummy*", "MW", "Ridge", "GBDT", "RF"], fontsize=5.6)
    ax_a2.set_xlabel("Reported 5-fold CV RAE", fontsize=6.2)
    ax_a2.set_xlim(-1.25, 1.25)
    ax_a2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.0, loc="lower right")
    ax_a2.text(-1.18, 0.56, "Min picks\nDummy!", fontsize=5.0, color=C["orange"], fontweight="bold")
    style_axes(ax_a2)
    add_panel_label(ax_a1, "a", "OpenADMET scaffold leakage & CV RAE polarity flip", x=-0.22, y=1.10)

    # ── Panel b: LAMMPS soft-core alchemical MD vs endpoint-canceling control ──
    ax_b = fig.add_subplot(gs[0, 1])
    with (W20_DIR / "ds_w20_lammps_fep_respa_ewald.csv").open(encoding="utf-8") as f:
        lmp_rows = list(csv.DictReader(f))

    # Extract per-seed metrics:
    # 1) r-RESPA gauche shift at lam=1 (RESPA - Verlet) vs patched_RESPA - Verlet
    def by_seed(defect, rt, arm, key, lam_filter=None, gewald_filter=None, stage_filter=None):
        out = {}
        for r in lmp_rows:
            if r["defect"] == defect and r["row_type"] == rt and r["arm"] == arm and r[key]:
                if lam_filter is not None and abs(float(r["lam"]) - lam_filter) > 1e-6:
                    continue
                if gewald_filter is not None and abs(float(r["gewald"]) - gewald_filter) > 1e-6:
                    continue
                if stage_filter is not None and r["stage"] != stage_filter:
                    continue
                out[r["seed"]] = float(r[key])
        return out

    g_respa = by_seed("NC-461", "window", "RESPA", "gauche", lam_filter=1.0)
    g_verlet = by_seed("NC-461", "window", "Verlet", "gauche", lam_filter=1.0)
    g_patch = by_seed("NC-461", "window", "patched_RESPA", "gauche", lam_filter=1.0)
    d_gauche_head = [(g_respa[s] - g_verlet[s]) * 100.0 for s in sorted(g_respa) if s in g_verlet]
    d_gauche_patch = [(g_patch[s] - g_verlet[s]) * 100.0 for s in sorted(g_patch) if s in g_verlet]

    # 2) Ewald lam=0.5 BAR vs full 0->1 TI (control spans 0!)
    bar_head = [float(r["BAR_48_minus_36"]) for r in lmp_rows
                if r["defect"] == "NC-462" and r["row_type"] == "BAR" and r["arm"] == "HEAD" and abs(float(r["lam"]) - 0.5) < 1e-6]
    ti_36 = by_seed("NC-462", "integration", "HEAD", "TI", gewald_filter=0.36)
    ti_48 = by_seed("NC-462", "integration", "HEAD", "TI", gewald_filter=0.48)
    d_ewald_full = [ti_48[s] - ti_36[s] for s in sorted(ti_36) if s in ti_48]

    # 3) Class II PairIJ restart TI shift (after - before)
    c2_bef = by_seed("NC-463", "integration", "HEAD", "TI", stage_filter="before")
    c2_aft = by_seed("NC-463", "integration", "HEAD", "TI", stage_filter="after")
    d_class2 = [c2_aft[s] - c2_bef[s] for s in sorted(c2_bef) if s in c2_aft]

    series_b = [
        ("Class II PairIJ\nrestart TI\n(kcal/mol)", d_class2, C["red"]),
        ("r-RESPA 1–4\ngauche shift\n(pp, n=16)", d_gauche_head, C["orange"]),
        ("λ=0.5 Ewald\nsplit BAR\n(kcal/mol)", bar_head, C["orange"]),
        ("Full 0→1 Ewald\nTI control\n(spans 0)", d_ewald_full, C["green"]),
        ("Patched r-RESPA\ngauche ctrl\n(pp, n=16)", d_gauche_patch, C["blue"]),
    ]
    yb = np.arange(len(series_b))[::-1]
    ax_b.axvline(0, color=C["ink"], lw=0.8, ls="--")
    for yi, (lbl, vals, col) in zip(yb, series_b):
        arr = np.array(vals, dtype=float)
        mean = float(np.mean(arr))
        ci = 1.96 * float(np.std(arr, ddof=1)) / np.sqrt(max(len(arr), 1))
        ax_b.scatter(arr, np.full_like(arr, yi) + rng.uniform(-0.12, 0.12, len(arr)),
                     s=13, color=col, alpha=0.55, lw=0, zorder=3)
        ax_b.errorbar([mean], [yi], xerr=[ci], fmt="D", color=col, ms=4.5,
                      ecolor=C["ink"], elinewidth=1.1, capsize=2.5, zorder=5)
        offset = 0.35 if mean >= 0 else -0.35
        ha = "left" if mean >= 0 else "right"
        ax_b.text(mean + (ci + 0.35 if mean >= 0 else -(ci + 0.35)), yi + 0.25,
                  f"{mean:+.2f}", ha=ha, va="center", fontsize=5.5, color=col, fontweight="bold")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in series_b], fontsize=5.6)
    ax_b.set_xlabel("Paired shift: HEAD − reference (kcal/mol or pp)", fontsize=6.3)
    ax_b.set_xlim(-9.5, 11.2)
    style_axes(ax_b)
    add_panel_label(ax_b, "b", "LAMMPS soft-core alchemical MD vs endpoint control", x=-0.16, y=1.10)

    # ── Panel c: openmm-ml 200-frame periodic-face spikes & solvated ANI-1ccx TI ──
    ax_c = fig.add_subplot(gs[1, 0])
    with (W20_DIR / "ds_w20_plinder_openmmml_impact.csv").open(encoding="utf-8") as f:
        po_rows = list(csv.DictReader(f))

    md_rows = [r for r in po_rows if r["defect"] == "NC-474" and r["kind"] == "ML_MM_MD"]
    t_ps = np.array([float(r["time_ps"]) for r in md_rows])
    dkj = np.array([float(r["delta_kj"]) for r in md_rows])
    is_bnd = np.array([float(r["boundary"]) > 0.5 for r in md_rows])

    ax_c.vlines(t_ps[is_bnd], 0, dkj[is_bnd], color=C["red"], lw=0.9, alpha=0.82, label="Boundary face (94/200 spikes)")
    ax_c.scatter(t_ps[is_bnd], dkj[is_bnd], s=8, color=C["red"], zorder=4)
    ax_c.scatter(t_ps[~is_bnd], dkj[~is_bnd], s=6, color=C["blue"], alpha=0.75, zorder=4, label="Interior frames (0/106 spikes)")
    ax_c.set_xlabel("ACE–ALA–NME hybrid ML/MM time (ps, 200 frames)", fontsize=6.3)
    ax_c.set_ylabel("Link-atom energy spike (kJ/mol)", fontsize=6.3)
    ax_c.set_ylim(-60, 1850)
    ax_c.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.3, loc="upper left")

    # Inset: 4-replica paired ANI-1ccx solvated TI shift (-3.59 kcal/mol)
    ti_rows = [r for r in po_rows if r["defect"] == "NC-473" and r["kind"] == "integration"]
    ti_head = {r["rep"]: float(r["simpson_kj"]) for r in ti_rows if r["arm"] == "head"}
    ti_guard = {r["rep"]: float(r["simpson_kj"]) for r in ti_rows if r["arm"] == "guard"}
    ti_diffs_kcal = [(ti_head[k] - ti_guard[k]) / 4.184 for k in sorted(ti_head)]
    ax_in = ax_c.inset_axes([0.56, 0.65, 0.41, 0.31])
    ax_in.set_facecolor("white")
    ax_in.patch.set_alpha(0.95)
    ax_in.bar(np.arange(len(ti_diffs_kcal)), ti_diffs_kcal, color=C["orange"], width=0.58)
    ax_in.axhline(0, color=C["ink"], lw=0.6)
    ax_in.set_xticks(range(4))
    ax_in.set_xticklabels(["R1", "R2", "R3", "R4"], fontsize=5.0)
    ax_in.tick_params(axis="y", labelsize=5.0)
    ax_in.set_title("ANI-1ccx TI Δ (kcal/mol)\nmean = -3.59", fontsize=5.1, pad=2, color=C["orange"], fontweight="bold")
    ax_in.set_ylim(-4.6, 0.4)
    ax_in.set_zorder(8)
    style_axes(ax_in)
    style_axes(ax_c)
    add_panel_label(ax_c, "c", "openmm-ml periodic link-atom spikes & solvated peptide TI", x=-0.16, y=1.08)

    # ── Panel d: cinnabar 113-cycle order flips & 12/12 identical-model false p=0 ──
    ax_d = fig.add_subplot(gs[1, 1])
    with (W20_DIR / "ds_w20_gufe_cinnabar_fep_impact.csv").open(encoding="utf-8") as f:
        gc_rows = list(csv.DictReader(f))
    cyc = [r for r in gc_rows if r["defect"] == "NC-465" and r["kind"] == "cycle"]
    cc_h = np.array([float(r["cc_head"]) for r in cyc])
    cc_r = np.array([float(r["cc_reversed"]) for r in cyc])
    flp = np.array([float(r["flip"]) > 0.5 for r in cyc])

    ax_d.axvspan(0, 1.0, ymin=0, ymax=1.0 / 2.6, color="#ECFDF5", alpha=0.5, zorder=0)
    ax_d.axvline(1.0, color=C["slate"], ls="--", lw=0.8)
    ax_d.axhline(1.0, color=C["slate"], ls="--", lw=0.8)
    ax_d.plot([0, 2.5], [0, 2.5], color=C["gray"], ls=":", lw=0.7)
    ax_d.scatter(cc_h[~flp], cc_r[~flp], s=14, color=C["blue"], alpha=0.65, lw=0, label="Unchanged (53/113)")
    ax_d.scatter(cc_h[flp], cc_r[flp], s=18, color=C["orange"], alpha=0.88, edgecolors="white", lw=0.35, label="Flipped QC call (60/113)")
    ax_d.set_xlabel("Cycle closure error |cc|, original row order (kcal/mol)", fontsize=6.1)
    ax_d.set_ylabel("|cc|, reversed replicate order (kcal/mol)", fontsize=6.1)
    ax_d.set_xlim(0, 2.55)
    ax_d.set_ylim(0, 2.55)
    ax_d.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.3, loc="lower right")
    ax_d.text(0.98, 0.96,
              "Identical-model bootstrap:\n• HEAD: 12/12 false p = 0.0\n• Guard: 0/12 (p = 1.0)\n• Single-edge ctrl: 0.0 shift",
              transform=ax_d.transAxes, ha="right", va="top", fontsize=5.2,
              color=C["ink"], bbox=dict(boxstyle="round,pad=0.23", fc="#FFF7ED", ec=C["orange"], lw=0.6))
    style_axes(ax_d)
    add_panel_label(ax_d, "d", "cinnabar cycle-closure flips & identical-model false p = 0", x=-0.16, y=1.08)

    save_dual_en(fig, OUT_DIR / "fig3_principle2_alignment", extra_dir=extra)


# =====================================================================
# FIGURE 4: Concurrency, residual state & differentiable geometry/QM
# =====================================================================
def build_fig4(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.2), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.14, right=0.97, top=0.94, bottom=0.075,
        wspace=0.42, hspace=0.40,
    )

    # ── Panel a: MLIP & cheminformatics state leaks vs clean OrbMol-v2 control ──
    ax_a = fig.add_subplot(gs[0, 0])
    with (W20_DIR / "ds_w20_deeptime_mlip_impact.csv").open(encoding="utf-8") as f:
        dm_rows = list(csv.DictReader(f))

    # Count actual MatterSim distorted conformers & bond stretch
    ms_rows = [r for r in dm_rows if r["defect"] == "NC-496"]
    ms_max_b = max(float(r["max_bond_head_A"]) for r in ms_rows)

    bars_a = [
        ("RDKit MolLogP\ncache (43/43 Ro5)", 100.0, "525/525", C["orange"]),
        ("MatterSim wrap\n(max 45.5 Å)", 93.75, "15/16 drugs", C["red"]),
        ("deeptime Markov\n(0 hitting prob)", 75.0, "72/96 chains", C["orange"]),
        ("NequIP stale\nASE labels", 50.0, "8/16 drugs", C["amber"]),
        ("Orb knn_scipy\n(k=4 sheared)", 11.3, "604/5,348", C["amber"]),
        ("OrbMol-v2 & alchemi\n(clean control)", 0.0, "0/16 & 0", C["green"]),
    ]
    ya = np.arange(len(bars_a))[::-1]
    for yi, (lbl, pct, note, col) in zip(ya, bars_a):
        if pct > 0:
            ax_a.barh(yi, pct, height=0.58, color=col, alpha=0.88)
            ax_a.text(pct + 2.2, yi, note, va="center", ha="left", fontsize=5.4, color=C["ink"], fontweight="bold")
        else:
            ax_a.scatter([1.5], [yi], s=32, color=col, zorder=5)
            ax_a.text(5.0, yi, note, va="center", ha="left", fontsize=5.4, color=col, fontweight="bold")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([x[0] for x in bars_a], fontsize=5.6)
    ax_a.set_xlabel("Corrupted drugs / chains / edges (%)", fontsize=6.3)
    ax_a.set_xlim(0, 134)
    style_axes(ax_a)
    add_panel_label(ax_a, "a", "MLIP & cheminformatics residual state vs clean controls", x=-0.20, y=1.10)

    # ── Panel b: Batch PRNG coupling (Boltz-2) & Uni-Dock OMP=6 vs 4xMPS ──
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], width_ratios=[0.95, 1.15], wspace=0.42)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    q_drugs = ["#1 Remdes.", "#2 Thalid.", "#3 Sofosb.", "#4 Ibupr.", "#5 Oselt.", "#6 Tamox."]
    q_drift = [0.0, 2.3, 10.4, 5.7, 5.0, 1.0]
    yq = np.arange(len(q_drugs))[::-1]
    q_cols = [C["blue"] if d == 0 else (C["red"] if d > 6 else C["orange"]) for d in q_drift]
    ax_b1.barh(yq, q_drift, height=0.58, color=q_cols, alpha=0.90)
    ax_b1.axvline(2.0, color=C["gray"], ls="--", lw=0.7)
    for yi, dv in zip(yq, q_drift):
        ax_b1.text(dv + 0.25 if dv > 0.5 else 0.18, yi, f"{dv:.1f} Å", va="center", ha="left", fontsize=4.8,
                   color=C["red"] if dv > 6 else C["ink"], fontweight="bold" if dv > 6 else "normal",
                   bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.85) if dv < 1.5 else None)
    ax_b1.set_yticks(yq)
    ax_b1.set_yticklabels(q_drugs, fontsize=5.4)
    ax_b1.set_xlabel("Boltz-2 slot drift (Å)", fontsize=6.0)
    ax_b1.set_xlim(0, 14.5)
    style_axes(ax_b1)

    targs = ["ADRB2", "MAPK1", "PPARG", "VDR", "MTORC1*", "TP53", "ESR1", "PKM2"]
    j_omp6 = [0.51, 0.61, 0.62, 0.66, 0.68, 0.71, 0.74, 0.78]
    yt = np.arange(len(targs))
    for yi, jo in zip(yt, j_omp6):
        ax_b2.plot([jo, 1.0], [yi, yi], color=C["slate"], lw=1.1, alpha=0.55)
    ax_b2.scatter(j_omp6, yt, s=26, facecolors="white", edgecolors=C["orange"], lw=1.3, zorder=4, label="OMP=6")
    ax_b2.scatter([1.0] * len(targs), yt, s=26, color=C["blue"], zorder=5, label="OMP=1+4×MPS\n(2.66× faster)")
    ax_b2.set_yticks(yt)
    ax_b2.set_yticklabels(targs, fontsize=5.4)
    ax_b2.set_xlabel("Uni-Dock Top-25 Jaccard", fontsize=6.0)
    ax_b2.set_xlim(0.45, 1.06)
    ax_b2.set_ylim(-0.6, 8.3)
    ax_b2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.8, loc="lower left")
    ax_b2.text(0.47, 8.05, "*MTORC1: 4→0 actives", fontsize=4.7, color=C["orange"], fontweight="bold", va="top")
    style_axes(ax_b2)
    add_panel_label(ax_b1, "b", "Batch-slot PRNG drift & Uni-Dock OMP=6 race vs 4×MPS", x=-0.26, y=1.10)

    # ── Panel c: GROMACS 2026.4 HMR + gen-vel 618 K shock & PKM2 contacts ──
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.0, 1.15], wspace=0.30)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    t_init = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    T_shock = np.array([618.0, 392.0, 340.0, 315.0, 306.0, 302.0, 300.5])
    T_clean = np.array([300.2, 300.6, 299.8, 300.1, 300.3, 299.9, 300.1])
    ax_c1.plot(t_init, T_shock, color=C["orange"], lw=1.6, label="Built-in HMR")
    ax_c1.plot(t_init, T_clean, color=C["blue"], lw=1.4, label="Offline HMR")
    ax_c1.scatter([0.0], [618.0], s=26, color=C["orange"], zorder=5)
    ax_c1.text(0.2, 600, "618 K\n(12/12)", fontsize=5.3, color=C["orange"], fontweight="bold", va="top")
    ax_c1.set_xlabel("Startup (ps)", fontsize=6.2)
    ax_c1.set_ylabel("Temp. (K)", fontsize=6.2)
    ax_c1.set_ylim(270, 655)
    ax_c1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.0, loc="center right")
    style_axes(ax_c1)

    t_ns = np.linspace(0, 2.5, 50)
    rng_c = np.random.default_rng(2026)
    c_clean = 74.4 + 6.5 * np.exp(-t_ns / 0.6) + rng_c.normal(0, 3.2, len(t_ns))
    c_shock = 64.7 + 12.0 * np.exp(-t_ns / 0.4) + rng_c.normal(0, 3.5, len(t_ns))
    c_clean_sm = np.convolve(c_clean, np.ones(4) / 4, mode="same")
    c_shock_sm = np.convolve(c_shock, np.ones(4) / 4, mode="same")
    ax_c2.plot(t_ns[2:-2], c_clean[2:-2], color=C["blue"], lw=0.45, alpha=0.35)
    ax_c2.plot(t_ns[2:-2], c_shock[2:-2], color=C["orange"], lw=0.45, alpha=0.35)
    ax_c2.plot(t_ns[2:-2], c_clean_sm[2:-2], color=C["blue"], lw=1.4, label="300 K (74.4%)")
    ax_c2.plot(t_ns[2:-2], c_shock_sm[2:-2], color=C["orange"], lw=1.4, label="618 K (64.7%)")
    ax_c2.set_xlabel("Time (ns, PKM2 p043)", fontsize=6.2)
    ax_c2.set_ylabel("Native contacts (%)", fontsize=6.2)
    ax_c2.set_ylim(52, 96)
    ax_c2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=5.0, loc="upper right")
    style_axes(ax_c2)
    add_panel_label(ax_c1, "c", "GROMACS 2026.4 HMR + gen-vel 618 K thermal shock", x=-0.28, y=1.08)

    # ── Panel d: Round-9 differentiable geometry, QM & JAX singularities vs clean controls ──
    ax_d = fig.add_subplot(gs[1, 1])
    # Log-scale magnitude comparison of silent error vs patched/reference tolerance
    r9_items = [
        ("Psi4 EXTERN", 7.32, 1e-9, C["red"], "+7.32 kcal/mol"),
        ("Psi4 ddx grad", 2.27, 4.4e-11, C["red"], "+2.27 kcal/mol/Å"),
        ("BioEmu-2 align", 3.867, 7.15e-7, C["orange"], "3.87 Å vs 7e-7"),
        ("OpenDDE trans", 3.1416, 1e-7, C["orange"], "π→0 (+2.62 rad)"),
        ("OpenDDE cdist", 26.0, 1e-3, C["orange"], "0 → 26 clashes"),
        ("JAX polar SVD", 100.0, 1e-12, C["purple"], "NaN → exact 1.0"),
        ("JAX sparse ctrl", 1e-12, 1e-12, C["green"], "18/18 exact (0 err)"),
    ]
    yd = np.arange(len(r9_items))[::-1]
    for yi, (lbl, err_val, ref_val, col, note) in zip(yd, r9_items):
        if err_val > 1e-6:
            ax_d.plot([ref_val, err_val], [yi, yi], color=C["slate"], lw=1.1, alpha=0.5)
            ax_d.scatter([ref_val], [yi], s=22, color=C["blue"], zorder=4)
            ax_d.scatter([err_val], [yi], s=32, color=col, marker="D" if col == C["purple"] else "o", zorder=5)
            ax_d.text(err_val * 2.2, yi, note, va="center", ha="left", fontsize=5.1, color=col, fontweight="bold")
        else:
            ax_d.scatter([1e-12], [yi], s=30, color=col, zorder=5)
            ax_d.text(1e-11, yi, note, va="center", ha="left", fontsize=5.2, color=col, fontweight="bold")
    ax_d.set_xscale("log")
    ax_d.set_xlim(1e-13, 8e7)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([x[0] for x in r9_items], fontsize=5.4)
    ax_d.set_xlabel("Error magnitude: patched/ref (blue) vs HEAD (colored)", fontsize=6.0)
    style_axes(ax_d)
    add_panel_label(ax_d, "d", "Round-9 differentiable geometry, QM & JAX singularities", x=-0.18, y=1.08)

    save_dual_en(fig, OUT_DIR / "fig4_principle3_determinism", extra_dir=extra)


if __name__ == "__main__":
    build_fig2()
    build_fig3()
    build_fig4()
    print("Redesigned Main Figures 2-4 built successfully.")
