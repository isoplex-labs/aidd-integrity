#!/usr/bin/env python3
"""Build Nature Computational Science Pure-English Main Figures 5 & 6 (v2, 183 mm, 600 DPI + PDF)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle
import numpy as np

from style_en import (
    AMBER, BLUE, EVIDENCE, GREEN, GRID_LIGHT, INK, MUTED, PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, embed_3d_viewport, load_anchors, new_plate, panel_tag, save_plate,
)


def _read_csv(rel: str) -> list[dict]:
    path = EVIDENCE / rel
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


# ==============================================================================
# FIGURE 5: Category 4 · Low-Precision Floats, Compiler Lowering & Boundary Math
# ==============================================================================
def build_fig5(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc5 = load_anchors()["fig5a"]

    # --- Panel a: 1AHW Tissue-Factor / Therapeutic Antibody FP32 vs FP8 Detachment ---
    panel_tag(fig, 0.018, 0.985, "a", "Tissue factor–Fab (PDB 1AHW): FP32 docking vs FP8 64.3 Å detachment")
    ax_aL = fig.add_axes([0.022, 0.565, 0.242, 0.375])
    ax_aR = fig.add_axes([0.274, 0.565, 0.242, 0.375])

    wL, hL = embed_3d_viewport(ax_aL, "fig5a_1ahw_fp32.png", top_label="FP32 reference (DockQ = 0.81)", top_color=GREEN)
    wR, hR = embed_3d_viewport(ax_aR, "fig5a_1ahw_fp8.png", top_label="FP8 inference (pLDDT = 85.6)", top_color=VERMILION)

    epL = np.array(anc5["left"]["ep"])
    epL_ctr = epL.mean(0)
    ax_aL.annotate("Native epitope\n(64/73 contacts)", xy=(epL_ctr[0], epL_ctr[1]), xytext=(wL * 0.72, hL * 0.34),
                   fontsize=4.95, fontweight="semibold", color=GREEN, ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=GREEN, lw=0.5, alpha=0.94),
                   arrowprops=dict(arrowstyle="->", color=GREEN, lw=0.75))

    epR = np.array(anc5["right"]["ep"])
    epR_min, epR_max = epR.min(0), epR.max(0)
    epR_ctr = 0.5 * (epR_min + epR_max)
    ep_w = max(120.0, float(epR_max[0] - epR_min[0]) * 1.15)
    ep_h = max(110.0, float(epR_max[1] - epR_min[1]) * 1.25)
    ax_aR.add_patch(Ellipse(epR_ctr, ep_w, ep_h, facecolor=BLUE, alpha=0.10, edgecolor="none", zorder=7))
    ax_aR.add_patch(Ellipse(epR_ctr, ep_w, ep_h, facecolor="none", edgecolor=BLUE, lw=1.05, ls="--", zorder=8))
    ax_aR.text(epR_ctr[0], epR_ctr[1] - ep_h * 0.62, "Native epitope\n(0/73 contacts)", fontsize=4.85, fontweight="semibold", color=BLUE, ha="center")

    abR = anc5["right"]["ab"][0]
    arr5 = FancyArrowPatch(
        (epR_ctr[0] + 35, epR_ctr[1] - 35), (abR[0] - 55, abR[1] - 20),
        connectionstyle="arc3,rad=-0.32",
        arrowstyle="-|>,head_width=3.5,head_length=4.5",
        color=VERMILION, lw=1.35, zorder=10,
    )
    ax_aR.add_patch(arr5)
    ax_aR.text(wR * 0.50, hR * 0.89, "Detached 64.3 Å · cohort median ΔDockQ = 0.012",
               fontsize=4.85, fontweight="semibold", color=VERMILION, ha="center",
               bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=VERMILION, lw=0.55, alpha=0.95), zorder=11)

    # --- Panel b: 480-Point Pre-Registered Dynamic-Range Phase Diagram ---
    panel_tag(fig, 0.538, 0.985, "b", "6 unseen solvated drugs phase diagram (47–2,199 atoms, n = 480)")
    ax_b = fig.add_axes([0.598, 0.595, 0.377, 0.340])

    nc_rows = _read_csv("codex_w13/w13_ncrit_phase_diagram.csv")
    pts_bf16, pts_fp32, pts_split, ulp_line = [], [], [], []
    for r in nc_rows:
        if r["cohort"] not in ("ladder", "bracket"):
            continue
        mod, reg = r["model"], r["regime"]
        n_at = float(r["n_atoms"])
        err = max(1e-5, min(1e6, float(r["abs_error_kcal_mol"])))
        if mod in ("off", "omol") and reg == "fp32_raw":
            pts_fp32.append((n_at, err))
            ulp_line.append((n_at, 0.5 * float(r["ULP_pred_kcal_mol"])))
        elif (mod in ("off", "omol") and reg == "fp32_readout64") or (mod == "aim" and reg == "fp32_native"):
            pts_split.append((n_at, err))
        elif (mod == "off" and reg == "bf16_raw") or (mod == "aim" and reg == "bf16_autocast"):
            pts_bf16.append((n_at, err))

    ulp_arr = np.array(sorted(ulp_line, key=lambda t: t[0]))
    p_16, p_32, p_sp = np.array(pts_bf16), np.array(pts_fp32), np.array(pts_split)

    ax_b.axhspan(1.0, 2e6, facecolor="#FCE8E4", alpha=0.38, zorder=1)
    ax_b.axhline(1.0, color=VERMILION, lw=0.75, ls="--", zorder=2)
    ax_b.text(2420, 0.25, "1.0 kcal/mol chemical accuracy ceiling ↑", fontsize=4.55, color=VERMILION, fontweight="semibold", ha="right",
              bbox=dict(boxstyle="square,pad=0.06", facecolor="white", edgecolor="none", alpha=0.88), zorder=8)

    ax_b.scatter(p_16[:, 0], p_16[:, 1], s=14, marker="^", facecolor=AMBER, edgecolor="none", alpha=0.78, label="Inner BF16 (36.5% breach < N_crit)", zorder=3)
    ax_b.scatter(p_32[:, 0], p_32[:, 1], s=16, marker="o", facecolor="white", edgecolor=VERMILION, lw=0.85, label="Raw FP32 readout (mantissa limit)", zorder=4)
    n_grid = np.geomspace(45, 2300, 100)
    c_scale = float(np.median(ulp_arr[:, 1] / ulp_arr[:, 0]))
    ax_b.plot(n_grid, c_scale * n_grid, color=INK, lw=0.95, ls="-.", label="Analytic 0.5 ULP(E_tot) (0 false pass)", zorder=5)
    ax_b.scatter(p_sp[:, 0], p_sp[:, 1], s=15, marker="o", facecolor=BLUE, edgecolor="none", alpha=0.82, label="Inner ≥FP32 + FP64-E0 split (0 breach)", zorder=6)

    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(42, 2500)
    ax_b.set_ylim(5e-5, 1.5e6)
    ax_b.set_xticks([50, 100, 300, 1000, 2000])
    ax_b.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_b.set_xlabel("Total atoms in solvated cluster N", fontsize=5.6)
    ax_b.set_ylabel("|E − E_FP64| absolute error (kcal/mol)", fontsize=5.6)
    despine(ax_b)
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.72), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.4)

    # --- Panel c: 300-Water MACE-OMOL-0 NVE 1.4413 kcal/mol Steps vs FP64-E0 Split ---
    panel_tag(fig, 0.018, 0.505, "c", "300-water cluster NVE: FP32 1.44 kcal/mol steps vs FP64-E0 split")
    ax_c = fig.add_axes([0.095, 0.080, 0.395, 0.370])

    EV_TO_KCAL = 23.060548
    nve_rows = [r for r in _read_csv("codex_w6/w6_mace_omol_nve_trace.csv")
                if r["mace_version"] == "0.3.18" and 18.0 <= float(r["time_fs"]) <= 34.0]
    by_var: dict[str, list[tuple[float, float]]] = {}
    for r in nve_rows:
        by_var.setdefault(r["variant"], []).append((float(r["time_fs"]), float(r["E_pot_eV"]) * EV_TO_KCAL))

    ref_pts = sorted(by_var["fp64_eager"], key=lambda x: x[0])
    ref_e0 = float(np.mean([p[1] for p in ref_pts]))
    fp32_pts = sorted(by_var["fp32_cueq"], key=lambda x: x[0])
    es_all = [p[1] - ref_e0 for p in fp32_pts]
    ymin_c, ymax_c = min(es_all) - 3.0, max(es_all) + 4.8

    rung_anchor = fp32_pts[0][1] - ref_e0
    for k_rung in range(-15, 15):
        yr = rung_anchor + k_rung * 1.4413
        if ymin_c + 0.5 <= yr <= ymax_c - 0.5:
            ax_c.axhline(yr, color="#E2E8F0", lw=0.45, ls=":", zorder=1)

    for var, col, ls, lw, lbl, use_step in [
        ("fp32_cueq", VERMILION, "-", 1.3, "Raw FP32 (1.4413 kcal/mol steps)", True),
        ("fp64_eager", INK, "--", 1.15, "FP64 continuous ref (1.0× speed)", False),
        ("fp32_cueq_fp64_e0", BLUE, "-", 1.1, "FP32 + FP64-E0 split (23.62× faster)", False),
    ]:
        pts = sorted(by_var[var], key=lambda x: x[0])
        ts = np.array([p[0] for p in pts])
        es = np.array([p[1] - ref_e0 for p in pts])
        if use_step:
            ax_c.step(ts, es, where="post", color=col, lw=lw, label=lbl, zorder=5)
        else:
            ax_c.plot(ts, es, color=col, ls=ls, lw=lw, label=lbl, zorder=4)

    y_b0 = rung_anchor - 2 * 1.4413
    y_b1 = y_b0 + 1.4413
    ax_c.plot([33.25, 33.25], [y_b0, y_b1], color=VERMILION, lw=0.95, zorder=7)
    ax_c.plot([33.05, 33.45], [y_b0, y_b0], color=VERMILION, lw=0.85, zorder=7)
    ax_c.plot([33.05, 33.45], [y_b1, y_b1], color=VERMILION, lw=0.85, zorder=7)
    ax_c.text(32.85, y_b0 + 0.72, "1 ULP = 1.44 kcal/mol", fontsize=4.7, fontweight="semibold", color=VERMILION, ha="right", va="center",
              bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=VERMILION, lw=0.45, alpha=0.95), zorder=7)
    ax_c.text(0.03, 0.05, "Inductor unmasked scatter sum also shifts ΔE ≠ 0 with |ΔF| = 0.0",
              transform=ax_c.transAxes, fontsize=4.55, color=SLATE,
              bbox=dict(boxstyle="round,pad=0.18", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45), zorder=7)

    ax_c.set_xlim(18.0, 34.2)
    ax_c.set_ylim(ymin_c, ymax_c)
    ax_c.set_xlabel("NVE trajectory window (fs, ~960-atom water cluster)", fontsize=5.6)
    ax_c.set_ylabel("Potential fluctuation ΔE_pot (kcal/mol)", fontsize=5.6)
    despine(ax_c)
    ax_c.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.6)

    # --- Panel d: 4-Generation GPU OpenMM Drift-Throughput Frontier ---
    panel_tag(fig, 0.538, 0.505, "d", "4 NVIDIA GPU generations: OpenMM drift–throughput frontier")
    ax_d = fig.add_axes([0.605, 0.080, 0.370, 0.370])

    omm_rows = [r for r in _read_csv("tables/table_15d_w15_openmm_and_qm_crosshw.csv") if r["engine"] == "OpenMM_8.4_1UBQ"]
    arch_meta = {
        "t4_sm75": ("Tesla T4 (1:32 FP64)", "s", "#64748B"),
        "a100_sm80": ("A100 (1:2 FP64)", "D", GREEN),
        "l4_sm89": ("Ada L4 (1:64 FP64)", "^", AMBER),
        "blackwell_sm120": ("Blackwell (1:64 FP64)", "o", BLUE),
    }
    by_arch: dict[str, dict[str, tuple[float, float]]] = {}
    for r in omm_rows:
        spd = float(r["throughput_or_conv"].split()[0])
        drf = float(r["metric_primary"])
        by_arch.setdefault(r["arch"], {})[r["mode"]] = (spd, drf)

    for arch, modes in by_arch.items():
        lbl_a, mk, col = arch_meta[arch]
        pts_a = [modes["double"], modes["mixed"], modes["single"]]
        ax_d.plot([p[0] for p in pts_a], [p[1] for p in pts_a], color=col, lw=0.95, alpha=0.75, zorder=3)
        ax_d.scatter([p[0] for p in pts_a], [p[1] for p in pts_a], marker=mk, s=26, color=col, label=lbl_a, zorder=5)

    ax_d.text(390, 2850, "Pure single FP32\n(~2,150 kJ/(mol·ns))", fontsize=4.8, color=VERMILION, fontweight="semibold", ha="center")
    ax_d.text(475, 4.2, "Mixed precision (default)\n(126× lower drift · 90%+ speed)", fontsize=4.7, color=BLUE, fontweight="semibold", ha="center",
              bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))
    ax_d.text(122, 165, "Pure double FP64\n(18–25× slower on 1:64)", fontsize=4.7, color=SLATE, ha="center",
              bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.82))

    ax_d.set_yscale("log")
    ax_d.set_xlim(-15, 650)
    ax_d.set_ylim(1.2, 6500)
    ax_d.set_xlabel("Explicit-water ubiquitin throughput (ns/day)", fontsize=5.6)
    ax_d.set_ylabel("NVE energy drift |slope| (kJ / (mol·ns))", fontsize=5.6)
    despine(ax_d)
    ax_d.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.7)

    save_plate(fig, "fig5_principle4_precision", extra_dir)


# ==============================================================================
# FIGURE 6: Ecosystem Exposure (W16/W19 + W20), Benchmark Hygiene,
# G1-G6 Remediation, 5-Stage PKM2 Funnel & Multi-Chain FP8 Boundary
# ==============================================================================
def build_fig6(extra_dir: Path | None = None) -> None:
    fig = new_plate(216.0)

    # --- Panel a: Public GitHub Default Exposure (W16 core + W20 Round-8 supply-chain wave) ---
    panel_tag(fig, 0.018, 0.988, "a", "Public GitHub default exposure (W16/W19: 555 + W20: 356 repos)")
    ax_a = fig.add_axes([0.215, 0.720, 0.270, 0.236])

    w16 = json.loads((EVIDENCE / "supplementary_w16_w18/w16_wild_prevalence_audit.json").read_text())
    w20_csv = _read_csv("supplementary_w20/ds_w20_r8_github_exposure_census.csv")
    w20_map = {r["query_id"]: r for r in w20_csv}

    # Combine 7 core W16 patterns + 5 high-impact W20 supply-chain patterns (12 crisp bars!)
    combined_exp = []
    w16_labels = {
        "W16-P1-MACE-FP32": "MACE explicit FP32 (control)",
        "W16-P3-POSEBUSTERS-PROSPECTIVE": "PoseBusters ref-free (--mol)",
        "W16-P2-PARMCHK2-GAFF2": "parmchk2 -s gaff2 string",
        "W16-P2-UMA-CHARGE": "FairChem UMA omitted charge",
        "W16-P3-BOLTZ-POTENTIALS": "boltz predict no potentials",
        "W16-P2-GNINA-SEAM": "GNINA raw PDBQT / OpenBabel",
        "W16-P4-UNIDOCK-OMP": "Uni-Dock default OMP (>1)",
    }
    for p in w16["summary_by_pattern"]:
        if p["audit_id"] in w16_labels:
            combined_exp.append((
                w16_labels[p["audit_id"]],
                p["vulnerable_rate"] * 100.0,
                p["wilson_95_lo"] * 100.0,
                p["wilson_95_hi"] * 100.0,
                f"{p['n_vulnerable']}/{p['n_repos_evaluated']}",
                False,
            ))
    w20_picks = [
        ("461_lammps_softcore_long", "LAMMPS softcore (W20)"),
        ("490_pyg_from_smiles", "PyG from_smiles (W20)"),
        ("464_cinnabar_femap", "cinnabar FEMap (W20)"),
        ("473_openmmml_mixed", "openmm-ml mixed (W20)"),
        ("496_mattersim_calc", "MatterSim / Orb / e3nn (W20)"),
    ]
    for qid, lbl in w20_picks:
        r = w20_map[qid]
        combined_exp.append((
            lbl,
            float(r["pct"]),
            float(r["wilson_low_pct"]),
            float(r["wilson_high_pct"]),
            f"{r['exposed']}/{r['inspected']}",
            True,
        ))

    combined_exp.sort(key=lambda t: t[1])
    ya = np.arange(len(combined_exp))
    for i, (lbl, rate, lo, hi, frac, is_w20) in enumerate(combined_exp):
        col = GREEN if rate < 10 else (AMBER if rate < 70 else (PURPLE if is_w20 else VERMILION))
        ax_a.barh(i, rate, height=0.60, color=col, alpha=0.86, zorder=3)
        ax_a.plot([lo, hi], [i, i], color=INK, lw=0.75, zorder=4)
        ax_a.text(max(rate, hi) + 2.0, i, f"{rate:.0f}% ({frac})", fontsize=4.25, color=INK, va="center", fontweight="semibold" if rate >= 80 else "normal")

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([c[0] for c in combined_exp], fontsize=4.35)
    ax_a.set_xlim(0, 142)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xlabel("Unguarded default exposure (%)", fontsize=5.2)
    despine(ax_a)

    # --- Panel b: Public Benchmark Dataset Hygiene Audit ---
    panel_tag(fig, 0.525, 0.988, "b", "Public benchmark hygiene: OpenFE thrombin reversal & label conflicts")
    ax_b1 = fig.add_axes([0.595, 0.848, 0.375, 0.106])
    ax_b2 = fig.add_axes([0.665, 0.716, 0.305, 0.098])

    th = json.loads((EVIDENCE / "supplementary_w16_w18/w18_e4c_thrombin_openmm_500ps.json").read_text())
    res_th = ["CYS L1 (disulfide)", "ASP L1A", "ALA L1B"]
    keys_th = ["CYS_1", "ASP_1A", "ALA_1B"]
    pub_d = [th["published_reversed_lightchain"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    fix_d = [th["corrected_2zff_order"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    xt = np.arange(len(res_th))
    ax_b1.bar(xt - 0.17, pub_d, width=0.32, color=VERMILION, alpha=0.88, label="Published reversed OpenFE")
    ax_b1.bar(xt + 0.17, fix_d, width=0.32, color=BLUE, alpha=0.88, label="Corrected 2ZFF crystal order")
    for i, (vp, vf) in enumerate(zip(pub_d, fix_d)):
        ax_b1.text(i - 0.17, vp + 0.16, f"{vp:.2f} Å", fontsize=4.5, color=VERMILION, fontweight="semibold", ha="center")
        ax_b1.text(i + 0.17, vf + 0.16, f"{vf:.2f} Å", fontsize=4.5, color=BLUE, fontweight="semibold", ha="center")
    ax_b1.text(0.99, 0.88, "500 ps MD total E overlaps (−572,939 vs −572,929 kJ/mol)",
               transform=ax_b1.transAxes, fontsize=4.2, color=SLATE, ha="right", va="top")
    ax_b1.set_xticks(xt)
    ax_b1.set_xticklabels(res_th, fontsize=4.6)
    ax_b1.set_ylim(0, 6.5)
    ax_b1.set_ylabel("Cα disp. (Å)", fontsize=5.0)
    despine(ax_b1)
    ax_b1.legend(loc="upper left", frameon=False, fontsize=4.35, ncol=2, bbox_to_anchor=(0.0, 1.15))

    bm_names = ["LIT-PCBA ESR1_ago", "LIT-PCBA full library", "CycPeptMPDB-4D", "TDC 8-task control"]
    bm_vals = [46.2, 92.0, 100.0, 0.0]
    bm_txts = ["6/13 actives conflict (46.2%)", "92 conflicting mols (2.81M rows)", "100 2-Nal→1-Nal swaps (0 chiral)", "0 leakage inflation (clean ctrl)"]
    yb2 = np.arange(len(bm_names))[::-1]
    for yi, val, txt in zip(yb2, bm_vals, bm_txts):
        col = GREEN if val == 0 else VERMILION
        ax_b2.barh(yi, max(val, 2.0), height=0.55, color=col, alpha=0.85 if val > 0 else 0.5)
        ax_b2.text(max(val, 2.0) + 2.5, yi, txt, fontsize=4.3, color=INK if val > 0 else GREEN, va="center", fontweight="semibold" if val == 0 else "normal")
    ax_b2.set_yticks(yb2)
    ax_b2.set_yticklabels(bm_names, fontsize=4.45)
    ax_b2.set_xlim(0, 225)
    ax_b2.set_xticks([0, 50, 100])
    ax_b2.set_xlabel("Affected count / rate", fontsize=4.9)
    despine(ax_b2)

    # --- Panel c: 10 Core Drug-Design Tasks Paired Uplift under G1-G6 ---
    panel_tag(fig, 0.018, 0.662, "c", "Paired uplift across 10 core discovery tasks under G1–G6 (0.756 ms/mol)")
    ax_c = fig.add_axes([0.230, 0.388, 0.255, 0.242])

    up_rows = json.loads((EVIDENCE / "supplementary_w16_w18/w17a_paired_task_uplift.json").read_text())
    concise_en = {
        "U01_VS_POSE_REPRO": "Uni-Dock rerun repro (n=7,168)",
        "U02_RESCORE_ACTIVE_RETENTION": "PKM2 active retention (n=24)",
        "U03_IFP_HBDONOR_RECALL": "ProLIF HBDonor recall (n=11)",
        "U04_COFOLD_STEREO_AFFINITY": "Boltz-2 Stage-2 stereo (n=120)",
        "U05_EUTOMER_POTENCY_ORDER": "Eutomer potency rank (n=12)",
        "U06_CHEMPROP_SMILES_INVARIANCE": "Chemprop SMILES inv. (n=25)",
        "U07_ABAG_DECOY_REJECTION": "Ab–Ag decoy rejection (n=20)",
        "U08_MLIP_WATER_RANKING": "300-water energy rank (n=66)",
        "U09_UMA_PAULI_CHARGE_VALIDITY": "UMA ionized-drug Q (n=50)",
        "U10_FF19SB_CMAP_FIDELITY": "ff19SB→GMX CMAP (n=280)",
    }
    yc = np.arange(len(up_rows))[::-1]
    for yi, r in zip(yc, up_rows):
        b0, b1 = r["rate_before_pct"], r["rate_after_pct"]
        cb0, cb1 = r["ci95_before_pct"], r["ci95_after_pct"]
        ax_c.plot([cb0[0], cb0[1]], [yi, yi], color="#F3B5A4", lw=1.7, zorder=2)
        ax_c.plot([cb1[0], cb1[1]], [yi, yi], color="#9CCAE6", lw=1.7, zorder=2)
        ax_c.annotate("", xy=(b1 - 1.5, yi), xytext=(b0 + 1.5, yi),
                      arrowprops=dict(arrowstyle="->,head_width=0.16,head_length=0.22", color="#64748B", lw=0.75), zorder=3)
        ax_c.scatter([b0], [yi], s=18, facecolor="white", edgecolor=VERMILION, lw=1.1, zorder=5, label="Default unguarded" if yi == yc[0] else None)
        ax_c.scatter([b1], [yi], s=18, facecolor=BLUE, edgecolor=BLUE, lw=0.7, zorder=5, label="Guarded (G1–G6)" if yi == yc[0] else None)
        spd = r["speedup_x"]
        spd_txt = f" ({spd:.2f}×)" if spd > 1.05 else ""
        ax_c.text(103.5, yi, f"+{r['abs_uplift_pp']:.0f} pp{spd_txt}", fontsize=4.3, fontweight="semibold", color=GREEN if spd <= 1.05 else BLUE, va="center")

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([concise_en[r["task_id"]] for r in up_rows], fontsize=4.5)
    ax_c.set_xlim(-4, 155)
    ax_c.set_ylim(-1.35, 9.6)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xlabel("Fidelity / experimental ranking accuracy (%)", fontsize=5.15)
    despine(ax_c)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.35, 0.005), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.15, ncol=2)

    # --- Panel d: Multi-Drug Cross-Tool Interaction, Charge & Solvated Scaling Ablation ---
    panel_tag(fig, 0.525, 0.662, "d", "Multi-drug ablations: 25-drug IFP/stereo & 24-drug GFN2-xTB recovery")
    ax_d = fig.add_axes([0.585, 0.388, 0.385, 0.240])

    r18a = _read_csv("tables/table_18a_r3_interaction_and_qc_ablation_25drugs.csv")
    r18b = _read_csv("tables/table_18b_r3_gfn2xtb_charge_parity_24drugs.csv")
    id_pdb = np.mean([r["r1_bondless_pdb_identity_ok"] == "True" for r in r18a]) * 100.0
    id_ob = np.mean([r["r2_obabel_sdf_identity_ok"] == "True" for r in r18a]) * 100.0
    id_gd = np.mean([r["r4_guarded_identity_ok"] == "True" for r in r18a]) * 100.0
    f1_pdb = np.mean([float(r["r1_bondless_pdb_f1"]) for r in r18a]) * 100.0
    f1_ob = np.mean([float(r["r2_obabel_sdf_f1"]) for r in r18a]) * 100.0
    f1_gd = np.mean([float(r["r4_guarded_f1"]) for r in r18a]) * 100.0
    chiral_rows = [r for r in r18a if r["has_chiral_center"] == "True"]
    mir_pb = (1.0 - np.mean([r["r3_posebusters_mol_mirror_false_pass"] == "True" for r in chiral_rows])) * 100.0
    mir_gd = np.mean([r["r4_guarded_mirror_caught"] == "True" for r in chiral_rows]) * 100.0
    xtb_before = (1.0 - np.mean([r["conformer_rank_inverted"] == "True" for r in r18b])) * 100.0

    metrics_lbl = ["Identity &\nbonds (n=25)", "ProLIF IFP\nF1 (n=25)", "PB mirror\ncatch (n=18)", "GFN2-xTB\nrank (n=24)"]
    xd = np.arange(4)
    wd = 0.24
    vals_r1 = [id_pdb, f1_pdb, 0.0, xtb_before]
    vals_r2 = [id_ob, f1_ob, mir_pb, xtb_before]
    vals_r3 = [id_gd, f1_gd, mir_gd, 100.0]

    b1 = ax_d.bar(xd - wd, vals_r1, width=wd, color=AMBER, alpha=0.88, label="Bondless .pdb / Q=0")
    b2 = ax_d.bar(xd, vals_r2, width=wd, color=VERMILION, alpha=0.88, label="OpenBabel / --mol")
    b3 = ax_d.bar(xd + wd, vals_r3, width=wd, color=BLUE, alpha=0.92, label="G1–G6 guarded")

    for bi, (bars, col) in enumerate(((b1, "#8C5800"), (b2, VERMILION), (b3, BLUE))):
        dx = -0.018 if bi == 0 else (0.018 if bi == 1 else 0.0)
        for rect in bars:
            hv = rect.get_height()
            ax_d.text(rect.get_x() + rect.get_width() / 2 + dx, hv + 1.6,
                      f"{hv:.1f}%" if hv < 99.9 else "100%",
                      ha="center", va="bottom", fontsize=3.95, fontweight="semibold" if col == BLUE else "normal", color=col)

    ax_d.text(0.50, 0.985, "Solvated clusters (45–2,415 atoms): FP64-E0 cuts err 3.92 → 4×10^-6 kcal/mol (0% flip, 2.12× faster)",
              transform=ax_d.transAxes, fontsize=3.95, color=SLATE, ha="center", va="top",
              bbox=dict(boxstyle="round,pad=0.15", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45))
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(metrics_lbl, fontsize=4.55)
    ax_d.set_ylim(0, 144)
    ax_d.set_yticks([0, 25, 50, 75, 100])
    ax_d.set_ylabel("Measured score (%)", fontsize=5.2)
    ax_d.grid(axis="y", color=GRID_LIGHT, lw=0.45)
    ax_d.set_axisbelow(True)
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.50, 0.885), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.15, ncol=3)

    # --- Panel e: 120-Compound PKM2 5-Stage Funnel + Runtime/Energy ---
    panel_tag(fig, 0.018, 0.326, "e", "120-compound wet-lab PKM2 5-stage funnel & compute-energy savings")
    ax_e1 = fig.add_axes([0.068, 0.056, 0.232, 0.232])
    ax_e2 = fig.add_axes([0.348, 0.056, 0.145, 0.232])

    st_names = ["Library\n(n=120)", "Rescore\n(Top-24)", "Co-fold\n(Top-12)", "300-H2O\n(Top-6)", "MD\n(survive)"]
    xs_f = np.arange(len(st_names))
    tp_def = [40, 8, 4, 1, 1]
    tp_ref = [40, 13, 8, 4, 4]
    tp_grd = [40, 13, 7, 3, 3]

    ax_e1.plot(xs_f, tp_ref, color=INK, ls="--", marker="s", ms=3.5, lw=1.05, label="Conservative (148.3 m, 0 err)")
    ax_e1.plot(xs_f, tp_grd, color=BLUE, ls="-", marker="o", ms=3.8, lw=1.25, label="Guarded fast (47.9 m, 0 err)")
    ax_e1.plot(xs_f, tp_def, color=VERMILION, ls="-", marker="^", ms=3.8, lw=1.15, label="Default fast (38.7 m, 231 err)")
    ax_e1.text(0.97, 0.45, "Full-curve uplift:\nS1 EF20 1.38→1.88\nS4 66-pair ρ 0.287→1.000",
               transform=ax_e1.transAxes, fontsize=4.1, color=INK, ha="right", va="center",
               bbox=dict(boxstyle="round,pad=0.15", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45))

    ax_e1.set_xticks(xs_f)
    ax_e1.set_xticklabels(st_names, fontsize=4.4)
    ax_e1.set_ylim(0, 44)
    ax_e1.set_ylabel("Retained true actives", fontsize=5.15)
    despine(ax_e1)
    ax_e1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.1)

    arms = ["Default\n(231 err)", "Conserv.\n(0 err)", "Guarded\n(0 err)"]
    xa2 = np.arange(3)
    mins = [38.7, 148.3, 47.9]
    whs = [150.2, 560.3, 191.2]
    ax_e2.bar(xa2, mins, width=0.52, color=[VERMILION, "#94A3B8", BLUE], alpha=0.88)
    for i, (m, w) in enumerate(zip(mins, whs)):
        ax_e2.text(i, m + 3.5, f"{m:.1f}m\n{w:.0f}Wh", fontsize=4.25, ha="center", va="bottom",
                   color=INK if i != 2 else BLUE, fontweight="semibold", linespacing=1.12)
    ax_e2.text(0.50, 0.95, "3.10× faster\n65.9% less E", transform=ax_e2.transAxes,
               fontsize=4.35, fontweight="semibold", color=BLUE, ha="center", va="top",
               bbox=dict(boxstyle="round,pad=0.15", facecolor="#F0F7FF", edgecolor=BLUE, lw=0.45))
    ax_e2.set_xticks(xa2)
    ax_e2.set_xticklabels(arms, fontsize=4.4)
    ax_e2.set_ylim(0, 198)
    ax_e2.set_ylabel("Wall time (min)", fontsize=5.0)
    despine(ax_e2)

    # --- Panel f: Multi-Chain FP8 Reference-Free Screening Boundary ---
    panel_tag(fig, 0.525, 0.326, "f", "Multi-chain FP8 boundary: reference-free internal metrics cannot screen")
    ax_f = fig.add_axes([0.595, 0.056, 0.375, 0.232])

    or_rows = _read_csv("tables/table_14d_w13_regime3_oracle_audit.csv")
    ax_f.axvspan(0, 15.0, facecolor="#E8F6F0", alpha=0.45, zorder=1)
    ax_f.text(1.0, 82, "Practical low-FPR zone\n(no internal metric enters)", fontsize=4.45, color=GREEN, fontweight="semibold")

    pts_f = []
    for r in or_rows:
        rec = (int(r["matched_caught_of_11"]) / 11.0) * 100.0
        fpr = (int(r["matched_false_alarms_of_259"]) / 259.0) * 100.0
        pts_f.append((fpr, rec, r["signal"]))
    pts_f.sort(key=lambda t: (t[0], t[1]))
    ax_f.plot([p[0] for p in pts_f], [p[1] for p in pts_f], color="#94A3B8", lw=0.85, ls="--", zorder=2)

    for fpr, rec, _sig in pts_f:
        col = VERMILION if rec >= 99.0 else (AMBER if rec > 0 else SLATE)
        mk = "D" if rec >= 99.0 else "o"
        ax_f.scatter([fpr], [rec], color=col, marker=mk, s=22, zorder=5)

    ax_f.text(2.2, 3.5, "Predicted contacts / BSA (0/11)", fontsize=4.45, color=SLATE)
    ax_f.text(8.5, 32.0, "Steric clashes > 0 (3/11)", fontsize=4.45, color=AMBER, ha="left")
    ax_f.text(28.5, 19.0, "Inter-chain PAE (3/11)", fontsize=4.45, color=AMBER, ha="center")
    ax_f.text(39.0, 87.5, "Two-seed agreement (10/11)", fontsize=4.45, color=SLATE, ha="right")
    ax_f.annotate("11/11 severe recall requires ≥43.6% FPR\n(113/259 intact complexes rerun in FP32)",
                  xy=(43.63, 100.0), xytext=(15.5, 56.0),
                  fontsize=4.45, fontweight="semibold", color=VERMILION,
                  bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=VERMILION, lw=0.5),
                  arrowprops=dict(arrowstyle="->", color=VERMILION, lw=0.75))

    ax_f.set_xlim(-3, 55)
    ax_f.set_ylim(-6, 113)
    ax_f.set_xlabel("False-alarm rate on intact complexes (%, n = 259)", fontsize=5.15)
    ax_f.set_ylabel("Severe detachment recall (%, n = 11)", fontsize=5.15)
    despine(ax_f)

    save_plate(fig, "fig6_ecosystem_and_remediation", extra_dir)


if __name__ == "__main__":
    import sys
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig5, build_fig6):
        fn(extra)
