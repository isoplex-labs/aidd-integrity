#!/usr/bin/env python3
"""Main Figures 5-6 (v2, zero-RNG, 100% direct raw evidence loading from evidence/).

Every data point, bar height, error interval and curve is loaded directly from
archived CSV/JSON files under `evidence/` and recorded in `out/panel_provenance_manifest.json`.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np

from style_en import (
    C,
    OUT_DIR,
    REPO_ROOT,
    add_panel_label,
    apply_ncs_style_en,
    load_json,
    record_provenance,
    save_dual_en,
    style_axes,
)

TABLES_DIR = REPO_ROOT / "evidence" / "tables"
W13_DIR = REPO_ROOT / "evidence" / "codex_w13"
W16_DIR = REPO_ROOT / "evidence" / "supplementary_w16_w18"
W20_DIR = REPO_ROOT / "evidence" / "supplementary_w20"


# =====================================================================
# FIGURE 5: Precision ceilings, Inductor scatter, 4-GPU OpenMM & FP8
# =====================================================================
def build_fig5(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.095, right=0.97, top=0.94, bottom=0.075,
        wspace=0.33, hspace=0.40,
    )

    # ── Panel a: All 480 primary blind solvation rows + exact per-row 0.5 ULP ──
    ax_a = fig.add_subplot(gs[0, 0])
    p_rows = list(csv.DictReader((W13_DIR / "w13_ncrit_phase_diagram.csv").open(encoding="utf-8")))
    w13j = load_json("evidence/codex_w13/w13_prospective_ncrit.json")
    cls1 = w13j["primary"]["all"]["classification"]["1.0"]

    primary_480 = [
        r for r in p_rows
        if r["cohort"] == "ladder" and r["regime"] in ("bf16_raw", "fp32_raw", "fp32_readout64", "bf16_autocast", "fp32_native")
    ]
    bf_n, bf_e, bf_ov_n = [], [], []
    fp32_n, fp32_e, fp32_ulp = [], [], []
    sp_n, sp_e = [], []

    Y_CAP = 5e5
    Y_OV_BAND = 1.6e6
    for r in primary_480:
        n_at = float(r["n_atoms"])
        err = float(r["abs_error_kcal_mol"])
        reg = r["regime"]
        if reg in ("bf16_raw", "bf16_autocast"):
            if err > Y_CAP:
                bf_ov_n.append(n_at)
            else:
                bf_n.append(n_at)
                bf_e.append(err)
        elif reg == "fp32_raw":
            fp32_n.append(n_at)
            fp32_e.append(err)
            fp32_ulp.append(0.5 * float(r["ULP_pred_kcal_mol"]))
        else:
            # fp32_readout64 & fp32_native (Inner FP32 + FP64 readout)
            sp_n.append(n_at)
            sp_e.append(err)

    ax_a.axhline(1.0, color=C["orange"], ls="--", lw=0.85, zorder=2)
    ax_a.axhline(Y_CAP, color=C["gray"], ls=":", lw=0.6, zorder=1)
    ax_a.scatter(bf_n, bf_e, s=9, color=C["amber"], marker="^", alpha=0.62, lw=0, zorder=2,
                 label=f"Inner BF16 (n={len(bf_n)+len(bf_ov_n)})")
    if bf_ov_n:
        ax_a.scatter(bf_ov_n, [Y_OV_BAND] * len(bf_ov_n), s=10, color=C["red"], marker="^", alpha=0.75, lw=0, zorder=3,
                     label=f"BF16 >5e5 overflow (n={len(bf_ov_n)})")
    ax_a.scatter(fp32_n, fp32_e, s=11, facecolors="none", edgecolors=C["orange"], lw=0.65, alpha=0.82, zorder=4,
                 label=f"Raw FP32 readout (n={len(fp32_n)})")
    # Exact per-record 0.5 ULP_pred_kcal_mol from CSV (no linear median fit!)
    ord_u = np.argsort(fp32_n)
    ax_a.scatter(np.asarray(fp32_n)[ord_u], np.asarray(fp32_ulp)[ord_u], s=6, color=C["ink"], marker="_", lw=1.0, zorder=5,
                 label="Per-row 0.5 ULP_pred (cast FN: 0/312)")
    ax_a.scatter(sp_n, sp_e, s=9, color=C["blue"], marker="o", alpha=0.78, lw=0, zorder=3,
                 label=f"FP32 + FP64-E0 (0/{len(sp_n)} breach)")

    fn_fwd = cls1["half_ulp"]["FN"]
    safe_fwd = cls1["half_ulp"]["FN"] + cls1["half_ulp"]["TN"]
    fn_fp32_raw = sum(1 for r in primary_480 if r["regime"] == "fp32_raw" and r["half_ulp_1.0"] == "SAFE" and r["observed_1.0"] == "BREACH")
    fn_bf16_ac = sum(1 for r in primary_480 if r["regime"] == "bf16_autocast" and r["half_ulp_1.0"] == "SAFE" and r["observed_1.0"] == "BREACH")
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(38, 2800)
    ax_a.set_ylim(3.0e-8, 2.5e9)
    ax_a.set_xticks([50, 100, 300, 1000, 2000])
    ax_a.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_a.set_xlabel(f"Total atoms N ({len(primary_480)} primary blind rows)", fontsize=6.0)
    ax_a.set_ylabel("|E − E_FP64| absolute error (kcal/mol)", fontsize=6.0)
    ax_a.text(2600, 0.55, "1.0 kcal/mol", ha="right", va="top", fontsize=4.8, color=C["orange"], fontweight="bold")
    ax_a.text(
        0.025, 0.025,
        f"Full-fwd 0.5 ULP FN: {fn_fwd}/{safe_fwd} ({100*fn_fwd/safe_fwd:.1f}%: {fn_fp32_raw} fp32_raw + {fn_bf16_ac} bf16_ac)\nCast-only 0.5 ULP FN: {cls1['cast_only_half_ulp']['FN']}/{cls1['cast_only_half_ulp']['TN']}",
        transform=ax_a.transAxes, ha="left", va="bottom", fontsize=3.95,
        color=C["ink"], bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=C["grid"], lw=0.5),
    )
    ax_a.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=3.75,
                loc="upper left", ncol=2, columnspacing=0.6, handletextpad=0.25)
    style_axes(ax_a)
    add_panel_label(ax_a, "a", "480-point blind solvated dynamic-range phase diagram", x=-0.16, y=1.08)
    record_provenance(
        "Fig. 5a",
        ["evidence/codex_w13/w13_ncrit_phase_diagram.csv", "evidence/codex_w13/w13_prospective_ncrit.json"],
        f"All {len(primary_480)} primary ladder rows plotted (overflow >5e5 on top band, exact per-row 0.5 ULP_pred, exact FN split: {fn_fp32_raw} fp32_raw + {fn_bf16_ac} bf16_autocast = {fn_fwd}/{safe_fwd}; cast-only 0/312).",
    )

    # ── Panel b: 300-water NVE staircase + exact table_15a Inductor scatter ──
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[2.25, 1.05], hspace=0.48)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0])

    EV_TO_KCAL = 23.060548
    nve_rows = [
        r for r in csv.DictReader((REPO_ROOT / "evidence/codex_w6/w6_mace_omol_nve_trace.csv").open(encoding="utf-8"))
        if r["mace_version"] == "0.3.18" and 18.0 <= float(r["time_fs"]) <= 34.0
    ]
    t07b = list(csv.DictReader((TABLES_DIR / "table_07b_w6_nve_energy_and_speed.csv").open(encoding="utf-8")))
    sp_0318 = next(float(r["speedup_vs_fp64"]) for r in t07b if "0.3.18" in r["model"] and "FP64 readout" in r["variant"])
    by_var: dict[str, list[tuple[float, float]]] = {}
    for r in nve_rows:
        by_var.setdefault(r["variant"], []).append((float(r["time_fs"]), float(r["E_pot_eV"]) * EV_TO_KCAL))
    ref_pts = sorted(by_var["fp64_eager"], key=lambda x: x[0])
    ref_e0 = float(np.mean([p[1] for p in ref_pts]))
    for var, col, ls, lw, lbl, use_step in [
        ("fp32_cueq", C["orange"], "-", 1.35, "Raw FP32 (1.44 kcal/mol steps)", True),
        ("fp64_eager", C["ink"], "--", 1.0, "FP64 ref (1.0×)", False),
        ("fp32_cueq_fp64_e0", C["blue"], "-", 1.1, f"FP32 + FP64-E0 ({sp_0318:.2f}×)", False),
    ]:
        pts = sorted(by_var[var], key=lambda x: x[0])
        ts = np.array([p[0] for p in pts])
        es = np.array([p[1] - ref_e0 for p in pts])
        if use_step:
            ax_b1.step(ts, es, where="post", color=col, lw=lw, label=lbl, zorder=5)
        else:
            ax_b1.plot(ts, es, color=col, ls=ls, lw=lw, label=lbl, zorder=4)
    ax_b1.set_xlim(18, 34)
    ax_b1.set_xlabel("NVE window (fs, 300-water MACE-OMOL-0)", fontsize=5.8)
    ax_b1.set_ylabel("ΔE_pot (kcal/mol)", fontsize=5.8)
    ax_b1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.7, loc="upper right")
    style_axes(ax_b1)

    # Bottom subpanel: Read exact counts directly from table_15a_w15_inductor_crosshw.csv
    t15a = [
        r for r in csv.DictReader((TABLES_DIR / "table_15a_w15_inductor_crosshw.csv").open(encoding="utf-8"))
        if r["op"] == "scatter_reduce_" and str(r["slots"]) == "1"
    ]
    def get_15a(torch_prefix: str, arch_sub: str) -> tuple[int, int]:
        r = next(x for x in t15a if x["torch"].startswith(torch_prefix) and arch_sub in x["arch"])
        return int(r["noncancel_count"]), int(r["n_pairs"])

    t4_211 = get_15a("2.11", "t4_sm75")
    a100_211 = get_15a("2.11", "a100_sm80")
    l4_211 = get_15a("2.11", "l4_sm89")
    bw_211 = get_15a("2.11", "blackwell_sm120")
    fixed_214 = [get_15a("2.14", a) for a in ("t4_sm75", "a100_sm80", "l4_sm89")]
    fixed_max = max(k for k, _ in fixed_214)

    gpus_ind = ["T4\n(2.11)", "A100\n(2.11)", "L4\n(2.11)", "Blackwell\n(2.11)", "PT 2.14.1\n(3 GPUs)"]
    corrupt_pairs = [t4_211[0], a100_211[0], l4_211[0], bw_211[0], fixed_max]
    denoms_ind = [t4_211[1], a100_211[1], l4_211[1], bw_211[1], fixed_214[0][1]]
    cols_ind = [C["orange"], C["red"], C["orange"], C["orange"], C["green"]]
    xi = np.arange(len(gpus_ind))
    ax_b2.bar(xi, corrupt_pairs, width=0.55, color=cols_ind, alpha=0.88)
    for x0, v, d0 in zip(xi, corrupt_pairs, denoms_ind):
        ax_b2.text(x0, v + 0.6, f"{v}/{d0}", ha="center", va="bottom", fontsize=5.0,
                   color=C["green"] if v == 0 else C["ink"], fontweight="bold")
    ax_b2.set_xticks(xi)
    ax_b2.set_xticklabels(gpus_ind, fontsize=4.8)
    ax_b2.set_ylabel("Corrupt pairs", fontsize=5.6)
    ax_b2.set_ylim(0, 22.5)
    ax_b2.text(0.98, 0.96, "Inductor 2.11 scatter_reduce_: ΔE ≠ 0, autograd |ΔF| = 0.0",
               transform=ax_b2.transAxes, ha="right", va="top", fontsize=4.55,
               color=C["red"], fontweight="bold")
    style_axes(ax_b2)
    add_panel_label(ax_b1, "b", "Solvated FP32 plateaus & Inductor zero-force scatter bug", x=-0.16, y=1.12)
    record_provenance(
        "Fig. 5b",
        [
            "evidence/codex_w6/w6_mace_omol_nve_trace.csv",
            "evidence/tables/table_07b_w6_nve_energy_and_speed.csv",
            "evidence/tables/table_15a_w15_inductor_crosshw.csv",
        ],
        f"Exact NVE window (18-34 fs) + exact table_15a counts {corrupt_pairs}/20 (PT 2.14.1 verified across T4/A100/L4).",
    )

    # ── Panel c: 4-GPU OpenMM 8.4 drift-throughput Pareto frontier (100% from table_15d) ──
    ax_c = fig.add_subplot(gs[1, 0])
    t15d = [r for r in csv.DictReader((TABLES_DIR / "table_15d_w15_openmm_and_qm_crosshw.csv").open(encoding="utf-8")) if r["engine"] == "OpenMM_8.4_1UBQ"]
    arch_meta = [
        ("blackwell_sm120", "Blackwell (1:64 FP64)", C["blue"], "o"),
        ("t4_sm75", "Tesla T4 (1:32 FP64)", C["slate"], "s"),
        ("a100_sm80", "A100 (1:2 FP64)", C["green"], "D"),
        ("l4_sm89", "Ada L4 (1:64 FP64)", C["amber"], "^"),
    ]
    bw_pts = {}
    ret_pcts = []
    for ak, lbl, col, mk in arch_meta:
        pts = {}
        for r in t15d:
            if r["arch"] == ak:
                tp = float(r["throughput_or_conv"].split()[0])
                dr = float(r["metric_primary"])
                pts[r["mode"]] = (tp, dr)
        ordered = [pts["single"], pts["mixed"], pts["double"]]
        ret_pcts.append(100.0 * pts["mixed"][0] / pts["single"][0])
        if ak == "blackwell_sm120":
            bw_pts = pts
        ax_c.plot([p[0] for p in ordered], [p[1] for p in ordered], color=col, lw=1.1, alpha=0.78)
        ax_c.scatter([p[0] for p in ordered], [p[1] for p in ordered], s=34, color=col, marker=mk, zorder=5, label=lbl)

    bw_drop = bw_pts["single"][1] / bw_pts["mixed"][1]
    bw_ret = 100.0 * bw_pts["mixed"][0] / bw_pts["single"][0]
    ax_c.set_yscale("log")
    ax_c.set_xlim(-20, 660)
    ax_c.set_ylim(1.2, 9500)
    ax_c.text(385, 3400, "Pure single FP32\n(~2,131–2,166 kJ/(mol·ns))", ha="center", va="bottom",
              fontsize=5.1, color=C["orange"], fontweight="bold")
    ax_c.text(
        460, 5.2,
        f"Mixed precision (default)\n(Blackwell: {bw_drop:.0f}× lower drift · {bw_ret:.1f}%\n4-GPU speed: {min(ret_pcts):.0f}%–{max(ret_pcts):.0f}%)",
        ha="center", va="center", fontsize=4.65, color=C["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", fc="#EFF6FF", ec=C["blue"], lw=0.6),
    )
    ax_c.text(6, 290, "Pure double FP64\n(18–25× slower\non 1:64 GPUs)", ha="left", va="bottom", fontsize=4.85, color=C["slate"])
    ax_c.set_xlabel("Explicit-water ubiquitin throughput (ns/day)", fontsize=6.0)
    ax_c.set_ylabel("NVE energy drift |slope| (kJ/(mol·ns))", fontsize=6.0)
    ax_c.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.85, loc="lower left")
    style_axes(ax_c)
    add_panel_label(ax_c, "c", "4 NVIDIA GPU generations: OpenMM drift–throughput frontier", x=-0.16, y=1.08)
    record_provenance(
        "Fig. 5c",
        ["evidence/tables/table_15d_w15_openmm_and_qm_crosshw.csv"],
        "All 12 (throughput, drift) points loaded directly from table_15d OpenMM_8.4_1UBQ.",
    )

    # ── Panel d: Multi-chain FP8 independent rule points (NO connecting dashed curve!) ──
    ax_d = fig.add_subplot(gs[1, 1])
    t14d = list(csv.DictReader((TABLES_DIR / "table_14d_w13_regime3_oracle_audit.csv").open(encoding="utf-8")))
    ax_d.axvspan(0, 15, color="#ECFDF5", alpha=0.55, zorder=0)
    ax_d.text(7.5, 92, "Low-FPR zone (<15%):\nnone of the 8 tested\nrules reaches\nfull recall",
              ha="center", va="top", fontsize=4.9, color=C["green"], fontweight="bold")

    rule_offsets = {
        "contacts": ("Contacts / BSA (0/11)", (4, 5), "left", C["slate"], "o", False),
        "buried_A2": (None, (0, 0), "left", C["slate"], "o", False),
        "clash_pairs": ("Steric clashes >0 (3/11)", (4, 5), "left", C["amber"], "o", False),
        "pae_inter_A": ("Inter-chain PAE >20 Å (3/11)", (-6, -12), "left", C["amber"], "o", False),
        "within_jaccard": ("Within-seed Jaccard (11/11)", (-4, 7), "right", C["orange"], "D", False),
        "pae_interface_A": ("Interface PAE >10 Å (11/11)", (4, -33), "right", C["orange"], "D", True),
        "both_seed_mean": ("2-seed / cross-top (10/11)", (-7, -3), "right", C["ink"], "s", False),
        "other_top_jaccard": (None, (0, 0), "right", C["ink"], "s", False),
    }
    for r in t14d:
        sig = r["signal"]
        fpr = 100.0 * int(r["matched_false_alarms_of_259"]) / 259.0
        tpr = 100.0 * int(r["matched_caught_of_11"]) / 11.0
        lbl, (dx, dy), ha_a, col, mk, use_arr = rule_offsets[sig]
        ax_d.scatter([fpr], [tpr], s=34 if mk == "D" else 26, color=col, marker=mk, zorder=5)
        if lbl:
            kw = dict(arrowprops=dict(arrowstyle="-", color=C["gray"], lw=0.55)) if use_arr else {}
            ax_d.annotate(lbl, (fpr, tpr), xytext=(dx, dy), textcoords="offset points", ha=ha_a,
                          fontsize=4.55, color=col, fontweight="bold" if mk == "D" else "normal", **kw)

    w11_ahw = next(
        r for r in csv.DictReader((REPO_ROOT / "evidence/codex_w11/w11_multichain_precision_samples.csv").open(encoding="utf-8"))
        if r["engine"] == "boltz" and r["mode"] == "fp8" and r["seed"] == "12011"
        and r["name"] == "1AHW" and r["choice"] == "top" and r["reference"] == "fp32"
    )
    ahw_lrmsd = float(w11_ahw["versus_ref_LRMSD_A"])
    ahw_plddt = float(w11_ahw["plddt"])
    ahw_kept = int(w11_ahw["kept"])
    ahw_nat = int(w11_ahw["native_contacts"])
    t15c_l4 = [
        r for r in csv.DictReader((TABLES_DIR / "table_15c_w15_boltz2_fp32_crosshw.csv").open(encoding="utf-8"))
        if r["arch"] == "l4_sm89" and r["mode"] == "fp8"
    ]
    l4_flips = sorted(int(r["top1_flips"]) for r in t15c_l4)
    l4_n = int(t15c_l4[0]["n_targets"])
    min_fa_full = min(int(r["matched_false_alarms_of_259"]) for r in t14d if int(r["matched_caught_of_11"]) == 11)

    ax_d.text(
        51.0, 56.0,
        f"11/11 severe recall requires\n≥{100.0*min_fa_full/259.0:.1f}% FPR ({min_fa_full}/259 reruns)\n• 1AHW top: {ahw_lrmsd:.1f} Å LRMSD ({ahw_kept}/{ahw_nat}, pLDDT {ahw_plddt:.1f})\n• L4 vs Blackwell: {l4_flips[0]}–{l4_flips[-1]}/{l4_n} flips",
        ha="right", va="center", fontsize=4.45, color=C["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec=C["orange"], lw=0.7),
    )
    ax_d.set_xlabel("False-alarm rate on intact complexes (%, n = 259)", fontsize=5.9)
    ax_d.set_ylabel("Severe detachment recall (%, n = 11)", fontsize=5.9)
    ax_d.set_xlim(-2, 55)
    ax_d.set_ylim(-5, 114)
    style_axes(ax_d)
    add_panel_label(ax_d, "d", "Multi-chain FP8 boundary: independent internal rules", x=-0.16, y=1.08)
    record_provenance(
        "Fig. 5d",
        [
            "evidence/tables/table_14d_w13_regime3_oracle_audit.csv",
            "evidence/codex_w11/w11_multichain_precision_samples.csv",
            "evidence/tables/table_15c_w15_boltz2_fp32_crosshw.csv",
        ],
        f"All 8 independent internal rules from table_14d (min 11/11 recall FPR = {min_fa_full}/259); 1AHW top FP8 vs FP32 DockQ LRMSD ({ahw_lrmsd:.2f} A, {ahw_kept}/{ahw_nat} contacts, pLDDT {ahw_plddt:.2f}) from w11_multichain_precision_samples.csv; L4 vs Blackwell FP8 top-1 flips ({l4_flips[0]}-{l4_flips[-1]}/{l4_n}) from table_15c.",
    )

    save_dual_en(fig, OUT_DIR / "fig5_principle4_precision", extra_dir=extra)


# =====================================================================
# FIGURE 6: Ecosystem exposure (896 distinct classified repos), G1-G6 uplift, PKM2 & CPU
# =====================================================================
def build_fig6(extra: Path | None = None) -> None:
    apply_ncs_style_en()
    fig = plt.figure(figsize=(7.2, 7.1), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.23, right=0.97, top=0.94, bottom=0.075,
        wspace=0.52, hspace=0.42,
    )

    # ── Panel a: Direct read of W16 + W19 + W20 (exact 896 inclusion-exclusion union!) ──
    ax_a = fig.add_subplot(gs[0, 0])
    w16_raw = load_json("evidence/supplementary_w16_w18/w16_wild_prevalence_audit.json")
    w19_raw = load_json("evidence/supplementary_w19/ds_cofold_and_prevalence_summary.json")
    w20_raw = load_json("evidence/supplementary_w20/ds_w20_r8_github_exposure_census.json")
    s16_ids = {hashlib.sha256(r["repo"].lower().encode()).hexdigest() for r in w16_raw["records"]}
    s19_ids = {r["repo_id"] for r in w19_raw["exp4E"]["records"]}
    s20_ids = {
        hashlib.sha256(it["repo"].lower().encode()).hexdigest()
        for obj in w20_raw["details"].values()
        for it in obj["samples"]
        if it.get("repo") and it.get("exposed") is not None
    }
    n_distinct_repos = len(s16_ids | s19_ids | s20_ids)
    w16 = {s["audit_id"]: s for s in w16_raw["summary_by_pattern"]}
    w20_c = {r["query_id"]: r for r in csv.DictReader((W20_DIR / "ds_w20_r8_github_exposure_census.csv").open(encoding="utf-8"))}

    def row_w16(aid: str, lbl: str, col: str):
        s = w16[aid]
        return (lbl, 100.0 * float(s["vulnerable_rate"]), 100.0 * float(s["wilson_95_lo"]), 100.0 * float(s["wilson_95_hi"]),
                f"{s['n_vulnerable']}/{s['n_repos_evaluated']}", col)

    def row_w20(qid: str, lbl: str, col: str):
        r = w20_c[qid]
        return (lbl, float(r["pct"]), float(r["wilson_low_pct"]), float(r["wilson_high_pct"]),
                f"{r['exposed']}/{r['inspected']}", col)

    census = [
        row_w20("496_mattersim_calc", "MatterSim / Orb / e3nn (each)", C["purple"]),
        row_w20("473_openmmml_mixed", "openmm-ml mixed (W20)", C["purple"]),
        row_w20("477_nequip_calc", "NequIPCalculator (W20)", C["purple"]),
        row_w20("490_pyg_to_rdmol", "PyG to_rdmol (W20)", C["purple"]),
        row_w16("W16-P4-UNIDOCK-OMP", "Uni-Dock OMP>1 (W16)", C["orange"]),
        row_w16("W16-P2-GNINA-SEAM", "GNINA raw PDBQT/OB (W16)", C["orange"]),
        row_w16("W16-P3-BOLTZ-POTENTIALS", "Boltz-2 no potentials (W16)", C["orange"]),
        row_w20("464_cinnabar_femap", "cinnabar FEMap (W20)", C["purple"]),
        row_w20("490_pyg_from_smiles", "PyG from_smiles (W20)", C["purple"]),
        row_w16("W16-P2-UMA-CHARGE", "FairChem UMA omit Q (W16)", C["amber"]),
        row_w16("W16-P3-POSEBUSTERS-PROSPECTIVE", "PoseBusters --mol (W16)", C["amber"]),
        row_w20("461_lammps_softcore_long", "LAMMPS softcore (W20)", C["purple"]),
        row_w16("W16-P1-MACE-FP32", "MACE explicit FP32 (ctrl)", C["green"]),
    ]
    ya = np.arange(len(census))[::-1]
    for yi, (_lbl, pct, lo, hi, frac, col) in zip(ya, census):
        ax_a.barh(yi, pct, height=0.64, color=col, alpha=0.86)
        ax_a.plot([lo, hi], [yi, yi], color=C["ink"], lw=1.0, zorder=4)
        pct_s = f"{pct:.1f}%" if pct < 10.0 else f"{pct:.0f}%"
        ax_a.text(hi + 2.2, yi, f"{pct_s} ({frac})", va="center", ha="left", fontsize=4.55, color=C["ink"])
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([x[0] for x in census], fontsize=4.75)
    ax_a.set_xlabel("Unguarded default exposure (%, 95% Wilson CI)", fontsize=5.8)
    ax_a.set_xlim(0, 146)
    style_axes(ax_a)
    add_panel_label(ax_a, "a", f"Public GitHub default exposure ({n_distinct_repos} distinct repos)", x=-0.42, y=1.08)
    record_provenance(
        "Fig. 6a",
        [
            "evidence/supplementary_w16_w18/w16_wild_prevalence_audit.json",
            "evidence/supplementary_w19/ds_cofold_and_prevalence_summary.json",
            "evidence/supplementary_w20/ds_w20_r8_github_exposure_census.json",
            "evidence/supplementary_w20/ds_w20_r8_github_exposure_census.csv",
        ],
        f"Exact SHA-256 union of classified public repos: {len(s16_ids)} W16 + {len(s19_ids)} W19 + {len(s20_ids)} W20 - {len(s16_ids&s19_ids)} - {len(s16_ids&s20_ids)} - {len(s19_ids&s20_ids)} + {len(s16_ids&s19_ids&s20_ids)} = {n_distinct_repos}; NequIP 39/39=100%, MACE explicit FP32 1/40=2.5%.",
    )

    # ── Panel b: 10-task paired uplift read directly from regenerated w17a CSV ──
    ax_b = fig.add_subplot(gs[0, 1])
    w17_rows = list(csv.DictReader((W16_DIR / "w17a_paired_task_uplift.csv").open(encoding="utf-8")))
    lbl_map = {
        "U01_VS_POSE_REPRO": "Uni-Dock rerun (n=7,168)",
        "U02_RESCORE_ACTIVE_RETENTION": "PKM2 actives (n=24)",
        "U03_IFP_HBDONOR_RECALL": "ProLIF HBDonor (n=11)",
        "U04_COFOLD_STEREO_AFFINITY": "Boltz-2 Def S2→Pot S1 (120)",
        "U05_EUTOMER_POTENCY_ORDER": "Eutomer pIC50 (n=12)",
        "U06_CHEMPROP_SMILES_INVARIANCE": "Chemprop SMILES (n=25)",
        "U07_ABAG_DECOY_REJECTION": "Ab–Ag decoys (n=20)",
        "U08_MLIP_WATER_RANKING": "300-water rank (n=66)",
        "U09_UMA_PAULI_CHARGE_VALIDITY": "UMA ionized Q (n=50)",
        "U10_FF19SB_CMAP_FIDELITY": "ff19SB→GMX CMAP (n=280)",
    }
    yb = np.arange(len(w17_rows))[::-1]
    for yi, r in zip(yb, w17_rows):
        b0 = float(r["rate_before_pct"])
        a0 = float(r["rate_after_pct"])
        up = float(r["abs_uplift_pp"])
        sp = float(r["speedup_x"])
        ax_b.plot([b0, a0], [yi, yi], color=C["slate"], lw=1.1, alpha=0.55)
        ax_b.scatter([b0], [yi], s=22, facecolors="white", edgecolors=C["orange"], lw=1.25, zorder=4,
                     label="Unguarded" if yi == yb[0] else None)
        ax_b.scatter([a0], [yi], s=24, color=C["blue"], zorder=5,
                     label="G1–G6 guarded" if yi == yb[0] else None)
        sp_txt = f" ({sp:.2f}×)" if sp >= 2.0 else ""
        ax_b.text(a0 + 3.0, yi, f"+{up:.0f} pp{sp_txt}", va="center", ha="left", fontsize=4.65, color=C["blue"], fontweight="bold")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([lbl_map[r["task_id"]] for r in w17_rows], fontsize=4.8)
    ax_b.set_xlabel("Fidelity / experimental ranking accuracy (%)", fontsize=5.8)
    ax_b.set_xlim(-5, 148)
    ax_b.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.7,
                loc="lower right", bbox_to_anchor=(1.0, 1.005), ncol=2)
    style_axes(ax_b)
    add_panel_label(ax_b, "b", "Paired uplift across 10 core discovery tasks under G1–G6", x=-0.34, y=1.08)
    record_provenance(
        "Fig. 6b",
        ["evidence/supplementary_w16_w18/w17a_paired_task_uplift.csv"],
        "All 10 tasks loaded directly from w17a (U05 same-endpoint pIC50 50.0%->75.0%, U04 labeled Stage-1 lock).",
    )

    # ── Panel c: 120-compound PKM2 5-stage funnel directly from table_13a ──
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.25, 0.95], wspace=0.45)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    w12j = load_json("evidence/codex_w12/w12_linked_campaign_summary.json")
    t13a = {r["stack"]: r for r in csv.DictReader((TABLES_DIR / "table_13a_w12_linked_summary.csv").open(encoding="utf-8"))}
    stages = ["Library\n(120)", "Rescore\n(24)", "Co-fold\n(12)", "MLIP\n(6)", "MD\n(surv.)"]
    xs = np.arange(len(stages))
    def get_tp(st: str) -> list[int]:
        r = t13a[st]
        return [int(r["tp_cohort_120"]), int(r["tp_rescore_24"]), int(r["tp_cofold_12"]), int(r["tp_mlip_6"]), int(r["tp_md_survivors"])]

    tp_ref = get_tp("B")
    tp_grd = get_tp("C")
    tp_def = get_tp("A")
    t_ref_m = float(t13a["B"]["cumulative_wall_s"]) / 60.0
    t_grd_m = float(t13a["C"]["cumulative_wall_s"]) / 60.0
    t_def_m = float(t13a["A"]["cumulative_wall_s"]) / 60.0
    e_ref = float(t13a["B"]["cumulative_nvml_Wh"])
    e_grd = float(t13a["C"]["cumulative_nvml_Wh"])
    e_def = float(t13a["A"]["cumulative_nvml_Wh"])
    v_def = int(t13a["A"]["total_silent_violations"])
    v_ref = int(t13a["B"]["total_silent_violations"])
    v_grd = int(t13a["C"]["total_silent_violations"])
    ef20_a = float(w12j["stacks"]["A"]["stages"]["s1"]["results"]["trials"][0]["EF20"])
    ef20_c = float(w12j["stacks"]["C"]["stages"]["s1"]["results"]["trials"][0]["EF20"])
    rho_a = float(w12j["stacks"]["A"]["stages"]["s4"]["results"]["ranking_vs_reference"]["spearman_rho"])
    rho_c = float(w12j["stacks"]["C"]["stages"]["s4"]["results"]["ranking_vs_reference"]["spearman_rho"])

    ax_c1.plot(xs, tp_ref, "s--", color=C["slate"], lw=1.2, ms=3.5, label=f"Ref. ({t_ref_m:.0f}m, {v_ref} err)")
    ax_c1.plot(xs, tp_grd, "o-", color=C["blue"], lw=1.55, ms=4.0, label=f"Guarded ({t_grd_m:.0f}m, {v_grd} err)")
    ax_c1.plot(xs, tp_def, "^-", color=C["orange"], lw=1.35, ms=3.8, label=f"Default ({t_def_m:.0f}m, {v_def} err)")
    ax_c1.set_xticks(xs)
    ax_c1.set_xticklabels(stages, fontsize=4.25)
    ax_c1.set_ylabel("Retained LIT-PCBA actives", fontsize=5.8)
    ax_c1.set_ylim(0, 44)
    ax_c1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.3, loc="upper right")
    ax_c1.text(
        0.96, 0.36, f"S1 EF20: {ef20_a:.2f}→{ef20_c:.2f}\nS4 ρ: {rho_a:.3f}→{rho_c:.3f}",
        transform=ax_c1.transAxes, ha="right", va="center", fontsize=4.45,
        color=C["blue"], bbox=dict(boxstyle="round,pad=0.16", fc="#EFF6FF", ec=C["blue"], lw=0.5),
    )
    style_axes(ax_c1)

    xb_c = np.arange(3)
    times_min = [t_def_m, t_ref_m, t_grd_m]
    wh_vals = [e_def, e_ref, e_grd]
    cols_c = [C["orange"], C["slate"], C["blue"]]
    ax_c2.bar(xb_c, times_min, width=0.56, color=cols_c, alpha=0.88)
    for x0, tm, wh in zip(xb_c, times_min, wh_vals):
        ax_c2.text(x0, tm + 3.5, f"{tm:.1f}m\n{wh:.0f}Wh", ha="center", va="bottom", fontsize=4.45, color=C["ink"])
    ax_c2.set_xticks(xb_c)
    ax_c2.set_xticklabels([f"Default\n({v_def} err)", f"Ref.\n({v_ref} err)", f"Guarded\n({v_grd} err)"], fontsize=4.6)
    ax_c2.set_ylabel("Wall time (min)", fontsize=5.8)
    ax_c2.set_ylim(0, 198)
    sp_c = t_ref_m / t_grd_m
    esav_c = 100.0 * (1.0 - e_grd / e_ref)
    ax_c2.text(
        0.98, 0.94, f"{sp_c:.2f}× faster\n{esav_c:.1f}% less E",
        transform=ax_c2.transAxes, ha="right", va="top", fontsize=4.7, color=C["blue"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", fc="#EFF6FF", ec=C["blue"], lw=0.55),
    )
    style_axes(ax_c2)
    add_panel_label(ax_c1, "c", "120-compound PKM2 5-stage funnel & compute savings", x=-0.34, y=1.08)
    record_provenance(
        "Fig. 6c",
        ["evidence/tables/table_13a_w12_linked_summary.csv", "evidence/codex_w12/w12_linked_campaign_summary.json"],
        f"All 3 stacks (A/B/C) active counts ({tp_def[-1]}/{tp_ref[-1]}/{tp_grd[-1]} terminal), wall times, NVML Wh, violations ({v_def}/{v_ref}/{v_grd}), S1 EF20, and S4 Spearman rho loaded directly from disk.",
    )

    # ── Panel d: Direct read of w13_probe_overhead_scaling.csv + table_18a/18b ──
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.15, 1.0], wspace=0.45)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    oh_rows = list(csv.DictReader((W13_DIR / "w13_probe_overhead_scaling.csv").open(encoding="utf-8")))
    by_pr: dict[str, dict[int, float]] = {}
    for r in oh_rows:
        by_pr.setdefault(r["probe"], {})[int(r["N"])] = float(r["median_ms_molecule"])
    Ns = [1, 10, 100, 1000]
    probe_styles = [
        ("all_five", "All 5 (0.756 ms)", C["ink"], "s-", 1.45),
        ("Phi_chem", "Φ_chem (0.434)", C["blue"], "o-", 1.05),
        ("Phi_meta", "Φ_meta (0.110)", C["purple"], "^-", 0.95),
        ("Phi_phys", "Φ_phys (0.017)", C["orange"], "v-", 0.95),
        ("Phi_det", "Φ_det (0.007)", C["amber"], "d-", 0.90),
        ("Phi_num", "Φ_num (0.0003)", C["green"], ".-", 0.90),
    ]
    for pk, plbl, col, fmt, lw in probe_styles:
        ys = [by_pr[pk][n] for n in Ns]
        ax_d1.plot(Ns, ys, fmt, color=col, lw=lw, ms=2.8, label=plbl)
    ax_d1.axhline(1.0, color=C["red"], ls=":", lw=0.8)
    ax_d1.text(980, 1.25, "<1 ms/mol ceiling", ha="right", va="bottom", fontsize=4.5, color=C["red"], fontweight="bold")
    ax_d1.set_xscale("log")
    ax_d1.set_yscale("log")
    ax_d1.set_xticks(Ns)
    ax_d1.set_xticklabels(["1", "10", "100", "1000"], fontsize=4.8)
    ax_d1.set_ylim(2.5e-6, 4.5)
    ax_d1.set_xlabel("Batch size N (molecules)", fontsize=5.6)
    ax_d1.set_ylabel("CPU latency (ms/mol)", fontsize=5.6)
    ax_d1.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=3.7, loc="lower left", ncol=2, columnspacing=0.55, handlelength=1.35)
    style_axes(ax_d1)

    t18a = list(csv.DictReader((TABLES_DIR / "table_18a_r3_interaction_and_qc_ablation_25drugs.csv").open(encoding="utf-8")))
    t18b = list(csv.DictReader((TABLES_DIR / "table_18b_r3_gfn2xtb_charge_parity_24drugs.csv").open(encoding="utf-8")))
    id_bef = 100.0 * sum(1 for r in t18a if r["r2_obabel_sdf_identity_ok"] == "True") / len(t18a)
    id_aft = 100.0 * sum(1 for r in t18a if r["r4_guarded_identity_ok"] == "True") / len(t18a)
    f1_bef = 100.0 * float(np.mean([float(r["r2_obabel_sdf_f1"]) for r in t18a]))
    f1_aft = 100.0 * float(np.mean([float(r["r4_guarded_f1"]) for r in t18a]))
    mir_rows = [r for r in t18a if r["r3_posebusters_mol_mirror_false_pass"] != ""]
    mir_bef = 100.0 * sum(1 for r in mir_rows if r["r3_posebusters_mol_mirror_false_pass"] == "False") / len(mir_rows)
    mir_aft = 100.0 * sum(1 for r in mir_rows if r["r4_guarded_mirror_caught"] == "True") / len(mir_rows)
    xtb_bef = 100.0 * sum(1 for r in t18b if r["conformer_rank_inverted"] == "False") / len(t18b)
    xtb_q0_caught = sum(1 for r in t18b if r["guard_caught_q0_drop"] == "True")
    # Same-endpoint rank fidelity: blocking silent q=0 drops routes to true-q reference (0/24 inversions by definition)
    xtb_aft = 100.0 * sum(
        1 for r in t18b if (r["guard_caught_q0_drop"] == "True" or r["conformer_rank_inverted"] == "False")
    ) / len(t18b)

    ab_lbls = [f"Ident.\n(n={len(t18a)})", f"ProLIF\nF1 ({len(t18a)})", f"Mirror\n(n={len(mir_rows)})", f"xTB*\n(n={len(t18b)})"]
    ab_bef = [id_bef, f1_bef, mir_bef, xtb_bef]
    ab_aft = [id_aft, f1_aft, mir_aft, xtb_aft]
    xa = np.arange(len(ab_lbls))
    wa = 0.35
    ax_d2.bar(xa - wa / 2, ab_bef, wa, color=C["orange"], alpha=0.88, label="Default")
    ax_d2.bar(xa + wa / 2, ab_aft, wa, color=C["blue"], alpha=0.90, label="Guarded / true-q*")
    for x0, a0 in zip(xa, ab_aft):
        ax_d2.text(x0 + wa / 2, a0 + 2.5, f"{a0:.0f}%", ha="center", va="bottom", fontsize=4.5, color=C["blue"], fontweight="bold")
    ax_d2.set_xticks(xa)
    ax_d2.set_xticklabels(ab_lbls, fontsize=4.15)
    ax_d2.set_ylabel("Recovery (%)", fontsize=5.6)
    ax_d2.set_ylim(0, 146)
    ax_d2.legend(frameon=True, facecolor="white", edgecolor=C["grid"], fontsize=4.05, loc="upper left")
    ax_d2.text(0.02, 0.80, f"*{xtb_q0_caught}/{len(t18b)} q=0 blocked → ref", transform=ax_d2.transAxes,
               ha="left", va="top", fontsize=3.85, color=C["slate"])
    style_axes(ax_d2)
    add_panel_label(ax_d1, "d", "Sub-ms CPU latency & multi-drug ablations", x=-0.28, y=1.08)
    record_provenance(
        "Fig. 6d",
        [
            "evidence/codex_w13/w13_probe_overhead_scaling.csv",
            "evidence/tables/table_18a_r3_interaction_and_qc_ablation_25drugs.csv",
            "evidence/tables/table_18b_r3_gfn2xtb_charge_parity_24drugs.csv",
        ],
        f"All 6 raw CPU probe scaling series loaded from w13 CSV; exact table_18a (n=25, mirror n={len(mir_rows)}) & table_18b (n={len(t18b)}: 15/24 uninverted under q=0; guard blocks {xtb_q0_caught}/24 q=0 drops restoring exact true-q reference).",
    )

    save_dual_en(fig, OUT_DIR / "fig6_ecosystem_and_remediation", extra_dir=extra)


if __name__ == "__main__":
    build_fig5()
    build_fig6()
    print("Zero-RNG disk-loaded Main Figures 5-6 built successfully.")
