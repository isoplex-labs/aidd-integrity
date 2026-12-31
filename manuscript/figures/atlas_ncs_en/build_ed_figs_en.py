#!/usr/bin/env python3
"""Build Nature Computational Science Pure-English Extended Data Figures 1 & 2 (v2, 183 mm, 600 DPI + PDF).

Extended Data Fig. 1 (ed_fig1_cost_and_overhead):
  a, Conservative 50,000-trial Monte Carlo early R&D scenario cost & 2D batch sensitivity matrix
  b, Six-category (C1-C6) attribution & G1-G6 stepwise remediation waterfall
  c, RTX PRO 6000 solvated neural-potential scaling (45-2,415 atoms) & GFN2-xTB / OpenMM summary
  d, Single-core CPU pre-flight verification overhead scaling (N = 1 -> 1,000 molecules)

Extended Data Fig. 2 (ed_fig2_live_environment_audit):
  a, Five-toolchain longitudinal version tracking (Category 6)
  b, Live-installed Linux GPU environment canary audit (19 executed probes on RTX PRO 6000)
  c, W20 Round-8 downstream counterfactual decision-impact & control summary (141,710 live rows, 6 benchmarks)
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from style_en import (
    AMBER, BLUE, CAT_COLORS, EVIDENCE, GREEN, GRID_LIGHT, INK, MUTED, PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, new_plate, panel_tag, save_plate,
)


def _read_csv(rel: str) -> list[dict]:
    path = EVIDENCE / rel
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def build_ed_fig1(extra_dir: Path | None = None) -> None:
    fig = new_plate(186.0)
    mc = json.loads((EVIDENCE / "supplementary_w16_w18/w17b_montecarlo_rd_loss.json").read_text())

    # --- Panel a: Monte Carlo Early R&D Scenario Cost & 2D Sensitivity ---
    panel_tag(fig, 0.018, 0.985, "a", "Early single-target R&D cost model (50,000 trials) & 2D sensitivity")
    ax_a1 = fig.add_axes([0.178, 0.780, 0.302, 0.160])
    ax_a2 = fig.add_axes([0.115, 0.545, 0.365, 0.180])

    mc_items = [
        ("High-throughput MD", mc["archetypes"][3]["direct_loss_usd_conditional"]),
        ("De novo SPR (64/plate)", mc["archetypes"][2]["direct_loss_usd_conditional"]),
        ("VS purchasing (200/rd)", mc["archetypes"][0]["direct_loss_usd_conditional"]),
        ("Custom synth. (30/rd)", mc["archetypes"][1]["direct_loss_usd_conditional"]),
        ("Cumulative target\n(~10.2 wk delay)", mc["full_small_molecule_program_summary"]["conditional_direct_waste_usd"]),
    ]
    yd = np.arange(len(mc_items))
    for i, (_nm, st) in enumerate(mc_items):
        med = st["median"] / 1000.0
        q1, q3 = st["iqr"][0] / 1000.0, st["iqr"][1] / 1000.0
        c0, c1 = st["ci90"][0] / 1000.0, st["ci90"][1] / 1000.0
        col = VERMILION if i == 4 else BLUE
        ax_a1.plot([c0, c1], [i, i], color=col, lw=0.85, zorder=2)
        ax_a1.add_patch(Rectangle((q1, i - 0.22), q3 - q1, 0.44, facecolor=col, alpha=0.30, edgecolor=col, lw=0.75, zorder=3))
        ax_a1.plot([med, med], [i - 0.24, i + 0.24], color=INK, lw=1.2, zorder=4)
        ax_a1.text(c1 + 1.5, i, f"${med:.1f}k", fontsize=4.75, fontweight="semibold" if i == 4 else "normal", color=col, va="center")

    ax_a1.set_yticks(yd)
    ax_a1.set_yticklabels([m[0] for m in mc_items], fontsize=4.6)
    ax_a1.set_xlim(0, 96)
    ax_a1.set_xlabel("Direct consumables & compute floor ($k USD)", fontsize=5.15)
    despine(ax_a1)

    s2d = mc["sensitivity_2d_lead_opt_usd"]
    bs = s2d["batch_sizes"][::-1]
    crs = s2d["corruption_rates"]
    mat = np.array(s2d["expected_wasted_usd_matrix"][::-1]) / 1000.0
    ax_a2.imshow(mat, cmap="OrRd", aspect="auto", vmin=0, vmax=108)
    for r_i in range(len(bs)):
        for c_i in range(len(crs)):
            val = mat[r_i, c_i]
            star = "*" if (bs[r_i] == 30 and abs(crs[c_i] - 0.38) < 0.01) else ""
            tc = "white" if val > 52 else INK
            ax_a2.text(c_i, r_i, f"${val:.1f}k{star}", fontsize=4.45, color=tc, fontweight="semibold" if star else "normal", ha="center", va="center")
            if star:
                ax_a2.add_patch(Rectangle((c_i - 0.48, r_i - 0.48), 0.96, 0.96, facecolor="none", edgecolor=INK, lw=1.0))
    ax_a2.set_xticks(np.arange(len(crs)))
    ax_a2.set_xticklabels([f"{int(c*100)}%" for c in crs], fontsize=4.7)
    ax_a2.set_yticks(np.arange(len(bs)))
    ax_a2.set_yticklabels([f"{b} cpds" for b in bs], fontsize=4.7)
    ax_a2.set_xlabel("Silent corruption rate entering custom synthesis (* reference point)", fontsize=5.0)
    ax_a2.tick_params(length=1.8)

    # --- Panel b: Full 6-Category Attribution & G1-G6 Stepwise Waterfall ---
    panel_tag(fig, 0.525, 0.985, "b", "Six-category (C1–C6) attribution & stepwise G1–G6 elimination")
    r18e = _read_csv("tables/table_18e_r3_principle_loss_and_recovery_waterfall.csv")
    ax_b = fig.add_axes([0.695, 0.545, 0.278, 0.395])

    wf_rows = [
        ("C1 Structure I/O & FFs", float(r18e[0]["wasted_cost_usd_median"]) / 1000.0, float(r18e[0]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[0]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[0]["contaminated_shortlist_pct_median"]), CAT_COLORS["C1"][0]),
        ("C2 Cross-stage context", float(r18e[1]["wasted_cost_usd_median"]) / 1000.0, float(r18e[1]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[1]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[1]["contaminated_shortlist_pct_median"]), CAT_COLORS["C2"][0]),
        ("C3 Concurrency & state", float(r18e[2]["wasted_cost_usd_median"]) / 1000.0, float(r18e[2]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[2]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[2]["contaminated_shortlist_pct_median"]), CAT_COLORS["C3"][0]),
        ("C4 Low precision & JIT", float(r18e[3]["wasted_cost_usd_median"]) / 1000.0, float(r18e[3]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[3]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[3]["contaminated_shortlist_pct_median"]), CAT_COLORS["C4"][0]),
        ("C5/C6 Combined unguarded", float(r18e[4]["wasted_cost_usd_median"]) / 1000.0, float(r18e[4]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[4]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[4]["contaminated_shortlist_pct_median"]), VERMILION),
        ("+ G1 Format & topology", float(r18e[5]["wasted_cost_usd_median"]) / 1000.0, float(r18e[5]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[5]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[5]["contaminated_shortlist_pct_median"]), AMBER),
        ("+ G2/G5 Context & stereo", float(r18e[6]["wasted_cost_usd_median"]) / 1000.0, float(r18e[6]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[6]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[6]["contaminated_shortlist_pct_median"]), SKY),
        ("+ G3 Determinism & init", float(r18e[7]["wasted_cost_usd_median"]) / 1000.0, float(r18e[7]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[7]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[7]["contaminated_shortlist_pct_median"]), BLUE),
        ("+ G4/G6 Precision & live", 0.0, 0.0, 0.0, 0.0, GREEN),
    ]
    yb = np.arange(len(wf_rows))[::-1]
    for yp, (lbl, med, lo, hi, pct, col) in zip(yb, wf_rows):
        ax_b.barh(yp, med, height=0.60, color=col, alpha=0.88)
        if hi > lo:
            ax_b.plot([lo, hi], [yp, yp], color=INK, lw=0.75)
            ax_b.plot([lo, lo], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
            ax_b.plot([hi, hi], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
        if med > 0.2:
            ax_b.text(hi + 2.0, yp, f"${med:.1f}k ({pct:.1f}%)", va="center", ha="left", fontsize=4.35, color=INK)
        else:
            ax_b.text(1.8, yp, "$0 (0.0% seam error · 0.76 ms/mol)", va="center", ha="left", fontsize=4.4, fontweight="semibold", color=GREEN)
    ax_b.axhline(3.5, color="#94A3B8", lw=0.7, ls="--")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in wf_rows], fontsize=4.55)
    ax_b.set_xlim(0, 175)
    ax_b.set_xlabel("Direct cost floor ($k USD, median & 90% CI)", fontsize=5.05)
    ax_b.grid(axis="x", color=GRID_LIGHT, lw=0.45)
    ax_b.set_axisbelow(True)
    despine(ax_b)

    # --- Panel c: RTX PRO 6000 Solvated Neural Potential Dynamic-Range Scaling ---
    panel_tag(fig, 0.018, 0.465, "c", "RTX PRO 6000 solvated neural potential scaling (45–2,415 atoms)")
    r18d = _read_csv("tables/table_18d_r3_rtx6000_mlip_split_readout_scaling.csv")
    r18b = _read_csv("tables/table_18b_r3_gfn2xtb_charge_parity_24drugs.csv")
    ax_c = fig.add_axes([0.082, 0.075, 0.410, 0.340])

    by_nw: dict[int, list[dict]] = {}
    for r in r18d:
        by_nw.setdefault(int(r["n_waters"]), []).append(r)
    n_atoms_mean, err_bf16, err_fp32, err_split, ulp_line = [], [], [], [], []
    for nw in sorted(by_nw):
        grp = by_nw[nw]
        n_atoms_mean.append(np.mean([int(g["n_atoms"]) for g in grp]))
        err_bf16.append(np.max([float(g["bf16_abs_err_kcal_mol"]) for g in grp]))
        err_fp32.append(np.max([float(g["naive_fp32_abs_err_kcal_mol"]) for g in grp]))
        err_split.append(max(1e-7, np.max([float(g["guarded_split_abs_err_kcal_mol"]) for g in grp])))
        ulp_line.append(0.5 * np.mean([float(g["fp32_ulp_kcal_mol"]) for g in grp]))

    ax_c.plot(n_atoms_mean, err_bf16, "s--", color=PURPLE, lw=1.0, ms=3.4, label="Full BF16 readout")
    ax_c.plot(n_atoms_mean, err_fp32, "o-", color=VERMILION, lw=1.15, ms=3.6, label="Raw FP32 (37.5% rank flips)")
    ax_c.plot(n_atoms_mean, ulp_line, ":", color=SLATE, lw=0.9, label="Analytic 0.5 × FP32 ULP")
    ax_c.plot(n_atoms_mean, err_split, "^-", color=GREEN, lw=1.25, ms=3.8, label="FP32 + FP64-E0 split (0% flip · 2.12× faster)")
    ax_c.axhline(1.0, color=VERMILION, lw=0.65, ls="-.", alpha=0.7)
    ax_c.text(2440, 0.62, "1.0 kcal/mol ceiling", fontsize=4.65, color=VERMILION, ha="right", va="top")
    ncrit_val = float(r18d[0]["fp32_ncrit_conservative"])
    ax_c.axvline(ncrit_val, color=SLATE, lw=0.65, ls="--", alpha=0.65)
    ax_c.text(ncrit_val + 35, 2e-5, f"N_crit≈{int(ncrit_val)}", fontsize=4.65, color=SLATE, ha="left", va="bottom")

    med_xtb_de = np.median([float(r["abs_total_energy_err_kcal_mol"]) for r in r18b])
    flips_xtb = sum(r["conformer_rank_inverted"] == "True" for r in r18b)
    ax_c.text(
        0.04, 0.69,
        f"GFN2-xTB (n=24 ionized drugs): Q=0 median err {med_xtb_de:.1f} kcal/mol, {flips_xtb}/24 (37.5%) rank flips\n"
        f"OpenMM 8.4 (RTX PRO 6000): mixed cuts NVE drift 28.8× at 877.6 ns/day (11.0× vs FP64)",
        transform=ax_c.transAxes, ha="left", va="center", fontsize=4.15, color=INK, linespacing=1.28,
        bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.15", facecolor="#F8FAFC", edgecolor=RULE, lw=0.5, alpha=0.96),
    )
    ax_c.set_yscale("log")
    ax_c.set_ylim(3e-7, 1.4e5)
    ax_c.set_xlim(0, 2500)
    ax_c.set_xlabel("Total atoms in solvated drug cluster N", fontsize=5.4)
    ax_c.set_ylabel("Max |E − E_FP64| (kcal/mol)", fontsize=5.4)
    ax_c.grid(True, which="major", color=GRID_LIGHT, lw=0.5)
    ax_c.set_axisbelow(True)
    despine(ax_c)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.35)

    # --- Panel d: Sub-Millisecond CPU Verification Overhead Scaling ---
    panel_tag(fig, 0.545, 0.465, "d", "Single-core CPU pre-flight guard latency scaling (N = 1 → 1,000)")
    ax_d = fig.add_axes([0.610, 0.075, 0.355, 0.340])

    pr_rows = _read_csv("tables/table_14c_w13_probe_overhead.csv")
    probe_meta = [
        ("all_five", "G1–G5 combined (0.756 ms/mol)", INK, "o", 1.35),
        ("Phi_chem", "G1/G5 graph, chirality & ring closure", BLUE, "s", 1.0),
        ("Phi_meta", "G1/G2 valence cols, CMAP & cofactor", GREEN, "^", 1.0),
        ("Phi_phys", "G2 net charge & electron-spin parity", AMBER, "D", 0.95),
        ("Phi_det", "G3 per-molecule hash seed & grid lock", PURPLE, "v", 0.95),
        ("Phi_num", "G4 analytic N_crit precision gate", SKY, "P", 0.95),
    ]
    for key, lbl, col, mk, lw in probe_meta:
        sub = sorted([r for r in pr_rows if r["probe"] == key], key=lambda x: int(x["batch_N"]))
        xs = [int(r["batch_N"]) for r in sub]
        ys = [float(r["median_ms_per_mol"]) for r in sub]
        ax_d.plot(xs, ys, color=col, marker=mk, markersize=3.5, lw=lw, label=lbl)

    ax_d.axhline(1.0, color=MUTED, lw=0.55, ls="--")
    ax_d.text(1.2, 1.18, "1.0 ms/mol reference (0.056% of 100-step MLIP MD)", fontsize=4.45, color=MUTED)
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(0.8, 1300)
    ax_d.set_ylim(8e-5, 5.0)
    ax_d.set_xticks([1, 10, 100, 1000])
    ax_d.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_d.set_xlabel("Batch size N (molecules)", fontsize=5.4)
    ax_d.set_ylabel("Median single-core CPU time (ms / mol)", fontsize=5.4)
    despine(ax_d)
    ax_d.legend(loc="center right", bbox_to_anchor=(0.98, 0.30), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.25)

    save_plate(fig, "ed_fig1_cost_and_overhead", extra_dir)


def build_ed_fig2(extra_dir: Path | None = None) -> None:
    fig = new_plate(224.0)

    # --- Panel a: 5-Toolchain Longitudinal Version Tracking (Category 6) ---
    panel_tag(fig, 0.018, 0.988, "a", "Category 6 version evolution: single-operator fixes vs cross-tool persistence")
    ax_a = fig.add_axes([0.022, 0.752, 0.956, 0.212])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")

    ax_a.text(0.8, 95.0, "Package & version span", fontsize=5.2, fontweight="semibold", color=SLATE)
    ax_a.text(24.5, 95.0, "Observed cross-version behavior & container dependency status", fontsize=5.2, fontweight="semibold", color=SLATE)
    ax_a.text(83.5, 95.0, "Persistence class", fontsize=5.2, fontweight="semibold", color=SLATE)
    ax_a.plot([0.4, 99.6], [90.2, 90.2], color=INK, lw=0.65)

    ver_rows = [
        ("PyTorch Inductor\n2.11.0 → 2.14.1", "2.14.1 fixed unmasked single-slot scatter sums (8–13/20 → 0/20); production containers pin 2.8–2.11", "Fixed upstream · pinned", "#D8EFE8", "#0E5A46"),
        ("Uni-Dock\n1.1.0 → 1.2.0", "1.2.0 fixed −100 macrocycle score anomaly; default OMP=6 queue race & open rings persist", "Default race persists", "#FCECC9", "#8A5300"),
        ("MACE-OMOL-0\n0.3.17 → 0.3.18", "0.3.18 widened local accumulation (35/40 → 4/40 breaches); 2,199-atom clusters still exceed 1 kcal/mol", "Partial mitigation", "#FCECC9", "#8A5300"),
        ("OpenBabel\n3.1.0 → 3.2.1", "3.2.1 still emits SDF V2000 cols 48–51 valence overrides; all 1,098/2,486 GNINA outliers persist", "100% seam persists", "#FADBD2", "#9A2B0E"),
        ("PoseBusters\n0.7.0 → 0.7.1", "Reference redock catches 21/21 flips; prospective --mol still passes 21/21 mirror enantiomers", "100% scope boundary", "#FADBD2", "#9A2B0E"),
    ]
    for idx, (tool, desc, tag, bg, fg) in enumerate(ver_rows):
        yt = 87.2 - idx * 17.5
        ax_a.text(0.8, yt - 5.0, tool, fontsize=4.75, fontweight="semibold", color=INK, va="center", linespacing=1.18)
        ax_a.text(24.5, yt - 5.0, desc, fontsize=4.65, color=INK, va="center")
        ax_a.add_patch(Rectangle((81.5, yt - 9.4), 18.0, 8.8, facecolor=bg, edgecolor=fg, lw=0.45))
        ax_a.text(90.5, yt - 5.0, tag, fontsize=4.45, fontweight="semibold", color=fg, ha="center", va="center")
        if idx < len(ver_rows) - 1:
            ax_a.plot([0.4, 99.6], [yt - 13.4, yt - 13.4], color=RULE, lw=0.38)

    # --- Panel b: Live-Installed Linux GPU Environment Canary Audit (19 Executed Probes) ---
    panel_tag(fig, 0.018, 0.730, "b", "G6 live environment canary audit: 19 executed probes on installed Linux GPU stack (RTX PRO 6000)")
    ax_b = fig.add_axes([0.022, 0.258, 0.956, 0.448])
    ax_b.set_xlim(0, 100)
    ax_b.set_ylim(0, 100)
    ax_b.axis("off")

    live_rows = [r for r in _read_csv("tables/table_18g_r3_live_toolchain_canaries_rtx6000.csv") if r["status"] != "SKIPPED"]
    probe_meta_en = {
        "LIVE-P1-RDKIT-PDB-CHG-SIGN": ("C1 (1.1)", "RDKit 2026.09.3", "PDB cols 79–80 negative charge sign", "Input q = −1 parsed as +1"),
        "LIVE-P1-RDKIT-MULTIMODEL-ALTLOC": ("C1 (1.1)", "RDKit 2026.09.3", "Multi-model PDB altloc alignment", "MODEL 2 backbone shifted 16.35 Å"),
        "LIVE-P1-RDKIT-MMFF94-SULFONIUM": ("C1 (1.3)", "RDKit MMFF94 2026.09.3", "Sulfonium (+1) partial charge assignment", "Total charge zeroed (0.0000 e)"),
        "LIVE-P1-OPENBABEL-V3000-STEREO": ("C1 (1.1)", "OpenBabel 3.1.0", "Small-molecule SDF V3000 stereo CFG", "No invalid CFG emitted (clean)"),
        "LIVE-P1-OPENBABEL-V2000-VALENCE": ("C1 (1.1)", "OpenBabel 3.1.0", "PDBQT → SDF V2000 valence cols 48–51", "Emits 4 non-standard valence overrides"),
        "LIVE-P1-ASE-GRO-ELEMENT-TRANSMUTE": ("C1 (1.1)", "ASE 3.30.0 (release)", "GROMACS .gro chlorine element parsing", "['C', 'Cl'] misread as ['C', 'C']"),
        "LIVE-P1-MDTRAJ-GAFF2-LANTHANIDE": ("C1 (1.1)", "MDTraj 1.11.2", "Standard GAFF2 C/H mol2 parsing", "Standard C/H parsed cleanly (clean)"),
        "LIVE-P1-DIMORPHITE-UREA-SEMICARBAZONE": ("C1 (1.2)", "Dimorphite-DL 2.1.0", "Semicarbazone pH 7.4 ionization", "Neutral (q=0) assigned −1 anion"),
        "LIVE-P1-BIOTITE-GRO-ELEMENT-TRANSMUTE": ("C1 (1.1)", "Biotite 2.0.0", "Hydrated ion .gro Cl/Na inference", "['C','CL','NA'] guessed as ['C','C','N']"),
        "LIVE-P1-PROPKA-COL77-ELEMENT-IGNORE": ("C1 (1.1)", "PROPKA 3.5.1", "PDB NA1 nitrogen with col 77–78 'N'", "Ignores col 77–78; treats N as Na"),
        "LIVE-P3-BIOPYTHON-MULTIMODEL-SASA": ("C3 (3.1)", "Biopython 1.89", "Multi-model NMR Model-1 SASA", "Cross-model occlusion 120.8 → 30.2 Å²"),
        "LIVE-P2-SPYRMSD-WRAPPER-TOPOLOGY-HIJACK": ("C3 (3.1)", "spyrmsd 0.9.0", "rmsdwrapper(cache=False) permuted mol", "Exact 0.00 Å misreported as 2.05 Å"),
        "LIVE-P3-ALCHEMLYB-DECORRELATE-WINDOW-WIPEOUT": ("C3 (3.1)", "alchemlyb 2.5.0", "Concatenated 3-window u_nk decorrelation", "Duplicate timestamps drop 2/3 windows"),
        "LIVE-P4-BIOTITE-UNREDUCED-TRICLINIC-MIC": ("C4 (4.1)", "Biotite 2.0.0", "Reduced triclinic MIC distance check", "Consistent 0.283 Å (clean)"),
        "LIVE-P4-PYMBAR-BAR-INF-ZEROING": ("C4 (4.1)", "pymbar 4.0.3 (release)", "BAR with single +inf steric-clash frame", "Exact +4.0 kT zeroed to 0.000 ± 0.000"),
        "LIVE-P4-FP32-SOLVATED-STAIRCASE": ("C4 (4.2)", "FP32 MLIP accumulator", "−0.018 kcal/mol shift on 10^7 baseline", "Raw FP32 zeroes; FP64-E0 exact"),
        "LIVE-P2-POSEBUSTERS-MIRROR": ("C5 (5.2)", "PoseBusters 0.7.1 (--mol)", "Mirror enantiomer ref-free geometry QC", "Signed volume flipped yet --mol passes"),
        "LIVE-P2-DEEPCHEM-BEDROC-ONEHOT-ZIP": ("C5 (5.2)", "DeepChem 2.5.0", "2-column probability bedroc_score", "Perfect 1.000 truncated to 0.464"),
        "LIVE-P4-PYTORCH-INDUCTOR-SCATTER": ("C6 (6.1)", "PyTorch 2.8.0+cu128", "Pinned container unmasked scatter sum", "Energy shifted with |ΔF|=0; 2-slot fixes"),
    }

    ax_b.text(0.6, 97.6, "Category", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_b.text(10.5, 97.6, "Installed package", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_b.text(31.5, 97.6, "Pre-flight canary probe", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_b.text(59.5, 97.6, "Live observed response", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_b.text(88.5, 97.6, "Status", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_b.plot([0.4, 99.6], [95.0, 95.0], color=INK, lw=0.62)

    step_y = 4.90
    for idx, r in enumerate(live_rows):
        pid = r["live_probe_id"]
        cat_s, pkg_s, desc_s, obs_s = probe_meta_en[pid]
        vuln = r["status"] == "VULNERABLE_CAUGHT"
        yc = 92.0 - idx * step_y
        if idx % 2 == 1:
            ax_b.add_patch(Rectangle((0.4, yc - 2.25), 99.2, step_y - 0.15, facecolor="#F8FAFC", edgecolor="none", zorder=1))
        ax_b.text(0.6, yc, cat_s, fontsize=4.4, fontweight="semibold", color=INK, va="center")
        ax_b.text(10.5, yc, pkg_s, fontsize=4.4, fontweight="semibold", color=INK, va="center")
        ax_b.text(31.5, yc, desc_s, fontsize=4.35, color=SLATE, va="center")
        ax_b.text(59.5, yc, obs_s, fontsize=4.35, color=VERMILION if vuln else GREEN, va="center")
        bg = "#FADBD2" if vuln else "#D8EFE8"
        fg = "#9A2B0E" if vuln else "#0E5A46"
        lbl = "Defect caught" if vuln else "Clean path"
        ax_b.add_patch(Rectangle((87.6, yc - 1.75), 11.8, 3.5, facecolor=bg, edgecolor=fg, lw=0.4, zorder=3))
        ax_b.text(93.5, yc, lbl, fontsize=4.25, fontweight="semibold", color=fg, ha="center", va="center", zorder=4)

    # --- Panel c: W20 Round-8 Downstream Counterfactual Decision-Impact Summary (141,710 live rows) ---
    panel_tag(fig, 0.018, 0.236, "c", "W20 paired counterfactual impact on Round-8 supply-chain tools (24 NC IDs, 141,710 live rows)")
    ax_c = fig.add_axes([0.022, 0.015, 0.956, 0.198])
    ax_c.set_xlim(0, 100)
    ax_c.set_ylim(0, 100)
    ax_c.axis("off")

    ax_c.text(0.6, 94.5, "Benchmark & packages", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_c.text(26.5, 94.5, "Verified decision impact (HEAD vs guarded)", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_c.text(68.5, 94.5, "Explicit control / scope boundary", fontsize=4.8, fontweight="semibold", color=SLATE)
    ax_c.plot([0.4, 99.6], [89.0, 89.0], color=INK, lw=0.62)

    w20_rows = [
        ("B1 · PyG (NC-490/491)", "24/198 FDA drugs & 30/30 E/Z collapse; D3 top-10 swap (ΔpKi 2.20); 7/14 3PBL docking flips", "Top-20% unchanged; SERT & β2 0 flips"),
        ("B2 · OpenADMET / skfp", "52.5% val scaffold leak (+0.0665 RMSE); neg RAE picks Dummy; AD misses 14/14 OOD drugs", "Common train+val refit: 0/4 worse"),
        ("B3 · LAMMPS FEP", "r-RESPA gauche −5.24 pp; λ=0.5 Ewald BAR −6.90 kcal/mol; Class II restart +8.32 kcal/mol", "Full 0→1 Ewald TI CI spans zero"),
        ("B4 · gufe / cinnabar", "Fe(II)→+3 (+1e on 7/7 PDBs); 12/12 identical bootstrap p=0; 60/113 cycle-closure flips", "Single-edge reversal: 0.0 kcal/mol"),
        ("B5 · PLINDER / openmm-ml", "52/52 divalent ions neutral; 65/322 leaks under-reported; peptide TI −3.59 kcal/mol; 94/200 spikes", "Unflagged missing rows counted separately"),
        ("B6 · deeptime / MLIPs", "MatterSim flips 15/16 lowest-E conformers (3.79 kcal/mol); NequIP 8/16; TICA 3/24 lags", "Official OrbMol-v2 refreshes state cleanly"),
    ]
    for idx, (b_lbl, imp_s, bnd_s) in enumerate(w20_rows):
        yc = 81.0 - idx * 14.2
        if idx % 2 == 1:
            ax_c.add_patch(Rectangle((0.4, yc - 6.6), 99.2, 13.4, facecolor="#F8FAFC", edgecolor="none", zorder=1))
        ax_c.text(0.6, yc, b_lbl, fontsize=4.45, fontweight="semibold", color=INK, va="center")
        ax_c.text(26.5, yc, imp_s, fontsize=4.35, color=VERMILION if idx in (0, 1, 2, 3, 4, 5) else INK, va="center")
        ax_c.text(68.5, yc, bnd_s, fontsize=4.35, color=GREEN, va="center")

    save_plate(fig, "ed_fig2_live_environment_audit", extra_dir)


if __name__ == "__main__":
    import sys
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    build_ed_fig1(extra)
    build_ed_fig2(extra)
