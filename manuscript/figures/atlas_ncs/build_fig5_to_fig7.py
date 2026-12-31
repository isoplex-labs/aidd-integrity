#!/usr/bin/env python3
"""Build Nature Computational Science Main Figures 5 & 6 (strictly <= 6 Main Display Items)."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np

from style import (
    AMBER, BLUE, EVIDENCE, GREEN, GRID_LIGHT, INK, MUTED, PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, embed_3d_viewport, load_anchors, new_plate, panel_tag, save_plate,
)


def _read_csv(name: str) -> list[dict]:
    path = EVIDENCE / "tables" / name
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


# ==============================================================================
# FIGURE 5: Category 4 · Low-Precision Floats, Compiler Lowering & Boundary Math
# ==============================================================================
def build_fig5(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc5 = load_anchors()["fig5a"]

    # --- Panel a: 1AHW Tissue-Factor / Therapeutic Antibody FP32 vs FP8 Detachment ---
    panel_tag(fig, 0.018, 0.985, "a", "组织因子–抗体 (PDB 1AHW)：FP32 表位扣合 vs FP8 滑脱 64.3 Å")
    ax_aL = fig.add_axes([0.022, 0.565, 0.242, 0.375])
    ax_aR = fig.add_axes([0.274, 0.565, 0.242, 0.375])

    wL, hL = embed_3d_viewport(ax_aL, "fig5a_1ahw_fp32.png", top_label="FP32 标准单精度 (DockQ = 0.81)", top_color=GREEN)
    wR, hR = embed_3d_viewport(ax_aR, "fig5a_1ahw_fp8.png", top_label="FP8 低精度 (自评 pLDDT = 85.6)", top_color=VERMILION)

    epL = np.array(anc5["left"]["ep"])
    epL_ctr = epL.mean(0)
    ax_aL.annotate("天然抗原表位\n(64/73 对接触)", xy=(epL_ctr[0], epL_ctr[1]), xytext=(wL * 0.74, hL * 0.34),
                   fontsize=5.2, fontweight="semibold", color=GREEN, ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=GREEN, lw=0.5, alpha=0.94),
                   arrowprops=dict(arrowstyle="->", color=GREEN, lw=0.75))

    epR = np.array(anc5["right"]["ep"])
    epR_min, epR_max = epR.min(0), epR.max(0)
    epR_ctr = 0.5 * (epR_min + epR_max)
    ep_w = max(120.0, float(epR_max[0] - epR_min[0]) * 1.15)
    ep_h = max(110.0, float(epR_max[1] - epR_min[1]) * 1.25)
    ax_aR.add_patch(Ellipse(epR_ctr, ep_w, ep_h, facecolor=BLUE, alpha=0.10, edgecolor="none", zorder=7))
    ax_aR.add_patch(Ellipse(epR_ctr, ep_w, ep_h, facecolor="none", edgecolor=BLUE, lw=1.05, ls="--", zorder=8))
    ax_aR.text(epR_ctr[0], epR_ctr[1] - ep_h * 0.62, "原结合表位\n(0/73 接触)", fontsize=5.1, fontweight="semibold", color=BLUE, ha="center")

    abR = anc5["right"]["ab"][0]
    arr5 = FancyArrowPatch(
        (epR_ctr[0] + 35, epR_ctr[1] - 35), (abR[0] - 55, abR[1] - 20),
        connectionstyle="arc3,rad=-0.32",
        arrowstyle="-|>,head_width=3.5,head_length=4.5",
        color=VERMILION, lw=1.35, zorder=10,
    )
    ax_aR.add_patch(arr5)
    ax_aR.text(wR * 0.52, hR * 0.89, "整体滑脱 64.3 Å · 全集中位数仅差 0.012",
               fontsize=5.3, fontweight="semibold", color=VERMILION, ha="center",
               bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=VERMILION, lw=0.55, alpha=0.95), zorder=11)

    # --- Panel b: 480-Point Pre-Registered Dynamic-Range Phase Diagram ---
    panel_tag(fig, 0.538, 0.985, "b", "6 个未见药物跨水壳盲测相图（47–2,199 原子，n = 480）")
    ax_b = fig.add_axes([0.598, 0.595, 0.377, 0.340])

    nc_rows = list(csv.DictReader((EVIDENCE / "codex_w13/w13_ncrit_phase_diagram.csv").read_text().splitlines()))
    pts_bf16, pts_fp32, pts_split = [], [], []
    ulp_line = []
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
    p_16 = np.array(pts_bf16)
    p_32 = np.array(pts_fp32)
    p_sp = np.array(pts_split)

    ax_b.axhspan(1.0, 2e6, facecolor="#FCE8E4", alpha=0.38, zorder=1)
    ax_b.axhline(1.0, color=VERMILION, lw=0.75, ls="--", zorder=2)
    ax_b.text(2300, 1.55, "1.0 kcal/mol 化学容忍上限", fontsize=4.95, color=VERMILION, fontweight="semibold", ha="right")

    ax_b.scatter(p_16[:, 0], p_16[:, 1], s=14, marker="^", facecolor=AMBER, edgecolor="none", alpha=0.78, label="内层 BF16 (安全区内仍 36.5% 越界)", zorder=3)
    ax_b.scatter(p_32[:, 0], p_32[:, 1], s=16, marker="o", facecolor="white", edgecolor=VERMILION, lw=0.85, label="纯 FP32 读出 (超出有效位数)", zorder=4)
    n_grid = np.geomspace(45, 2300, 100)
    c_scale = float(np.median(ulp_arr[:, 1] / ulp_arr[:, 0]))
    ax_b.plot(n_grid, c_scale * n_grid, color=INK, lw=0.95, ls="-.", label="理论 0.5 ULP(E_总) 下界 (0 误放行)", zorder=5)
    ax_b.scatter(p_sp[:, 0], p_sp[:, 1], s=15, marker="o", facecolor=BLUE, edgecolor="none", alpha=0.82, label="内层≥FP32 + FP64-E0 拆分 (0 超标)", zorder=6)

    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(42, 2500)
    ax_b.set_ylim(5e-5, 1.5e6)
    ax_b.set_xticks([50, 100, 300, 1000, 2000])
    ax_b.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_b.set_xlabel("水合体系总原子数 N", fontsize=5.9)
    ax_b.set_ylabel("能量绝对误差 |E − E_FP64| (kcal/mol)", fontsize=5.9)
    despine(ax_b)
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.72), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.65)

    # --- Panel c: 300-Water MACE-OMOL-0 NVE 1.4413 kcal/mol Discretization Steps vs FP64-E0 Split ---
    panel_tag(fig, 0.018, 0.505, "c", "300 水分子簇 NVE：FP32 1.44 kcal/mol 浮点离散台阶 vs 拆分读出")
    ax_c = fig.add_axes([0.095, 0.080, 0.395, 0.370])

    EV_TO_KCAL = 23.060548
    nve_rows = [r for r in csv.DictReader((EVIDENCE / "codex_w6/w6_mace_omol_nve_trace.csv").read_text().splitlines())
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
        ("fp32_cueq", VERMILION, "-", 1.3, "纯 FP32 (呈 1.4413 kcal/mol 离散台阶)", True),
        ("fp64_eager", INK, "--", 1.15, "纯 FP64 连续基准 (1.0× 速度)", False),
        ("fp32_cueq_fp64_e0", BLUE, "-", 1.1, "FP32 + FP64-E0 拆分 (快 23.62×)", False),
    ]:
        pts = sorted(by_var[var], key=lambda x: x[0])
        ts = np.array([p[0] for p in pts])
        es = np.array([p[1] - ref_e0 for p in pts])
        if use_step:
            ax_c.step(ts, es, where="post", color=col, lw=lw, label=lbl, zorder=5)
        else:
            ax_c.plot(ts, es, color=col, ls=ls, lw=lw, label=lbl, zorder=4)

    # Clean caliper bracket without crossed arrowheads!
    y_b0 = rung_anchor - 2 * 1.4413
    y_b1 = y_b0 + 1.4413
    ax_c.plot([33.25, 33.25], [y_b0, y_b1], color=VERMILION, lw=0.95, zorder=7)
    ax_c.plot([33.05, 33.45], [y_b0, y_b0], color=VERMILION, lw=0.85, zorder=7)
    ax_c.plot([33.05, 33.45], [y_b1, y_b1], color=VERMILION, lw=0.85, zorder=7)
    ax_c.text(32.85, y_b0 + 0.72, "1 ULP = 1.44 kcal/mol", fontsize=4.9, fontweight="semibold", color=VERMILION, ha="right", va="center",
              bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=VERMILION, lw=0.45, alpha=0.95), zorder=7)
    ax_c.text(0.03, 0.05, "注：编译器分组求和漏边界另致 ΔE ≠ 0 而受力误差 |ΔF| = 0.0",
              transform=ax_c.transAxes, fontsize=4.85, color=SLATE,
              bbox=dict(boxstyle="round,pad=0.18", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45), zorder=7)

    ax_c.set_xlim(18.0, 34.2)
    ax_c.set_ylim(ymin_c, ymax_c)
    ax_c.set_xlabel("NVE 动力学时间窗口 (fs, ~960 原子显式水合簇)", fontsize=5.9)
    ax_c.set_ylabel("势能波动 ΔE_pot (kcal/mol, 虚线为 FP32 刻度)", fontsize=5.8)
    despine(ax_c)
    ax_c.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.85)

    # --- Panel d: 4-Generation GPU OpenMM Drift-Throughput Frontier ---
    panel_tag(fig, 0.538, 0.505, "d", "四代英伟达显卡 OpenMM 速度—能量漂移权衡（对比双精度硬件配比）")
    ax_d = fig.add_axes([0.605, 0.080, 0.370, 0.370])

    omm_rows = [r for r in _read_csv("table_15d_w15_openmm_and_qm_crosshw.csv") if r["engine"] == "OpenMM_8.4_1UBQ"]
    arch_meta = {
        "t4_sm75": ("Tesla T4 (1:32)", "s", "#64748B"),
        "a100_sm80": ("A100 (1:2 高双精度)", "D", GREEN),
        "l4_sm89": ("Ada L4 (1:64)", "^", AMBER),
        "blackwell_sm120": ("Blackwell (1:64)", "o", BLUE),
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
        ax_d.scatter([p[0] for p in pts_a], [p[1] for p in pts_a], marker=mk, s=28, color=col, label=lbl_a, zorder=5)

    ax_d.text(390, 2850, "纯 FP32 单精度\n(漂移 ~2,150 kJ/(mol·ns))", fontsize=5.0, color=VERMILION, fontweight="semibold", ha="center")
    ax_d.text(490, 4.2, "Mixed 混合精度\n(压低 126× · 保 90%+ 速度)", fontsize=4.95, color=BLUE, fontweight="semibold", ha="center",
              bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))
    ax_d.text(115, 75, "纯 FP64 双精度\n(1:64 卡降速 18–25×)", fontsize=4.95, color=SLATE, ha="center")

    ax_d.set_yscale("log")
    ax_d.set_xlim(-15, 650)
    ax_d.set_ylim(1.2, 6500)
    ax_d.set_xlabel("显式水泛素模拟吞吐速度 (ns/day)", fontsize=5.9)
    ax_d.set_ylabel("NVE 能量漂移率 |斜率| (kJ / (mol·ns))", fontsize=5.9)
    despine(ax_d)
    ax_d.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.95)

    save_plate(fig, "fig5_principle4_precision", extra_dir)


# ==============================================================================
# FIGURE 6 (Closing Main Plate): Ecosystem Exposure, Public Benchmarks,
# 6-Category Sub-ms Remediation, Multi-Drug Ablations, 5-Stage Funnel & FP8 Boundary
# ==============================================================================
def build_fig6(extra_dir: Path | None = None) -> None:
    fig = new_plate(214.0)

    # --- Panel a (Top-Left): Independent Public GitHub Repos Default Exposure (268 W16 + 287 W19 = 555 total) ---
    panel_tag(fig, 0.018, 0.988, "a", "公开科研代码库默认暴露率 (核心 268 库 · 扩展普查共 555 库)")
    ax_a = fig.add_axes([0.215, 0.722, 0.268, 0.232])

    w16 = json.loads((EVIDENCE / "supplementary_w16_w18/w16_wild_prevalence_audit.json").read_text())
    pats = sorted(w16["summary_by_pattern"], key=lambda x: x["vulnerable_rate"])
    short_zh = {
        "W16-P1-MACE-FP32": "MACE 显式改 FP32\n(上游默认 FP64 对照)",
        "W16-P3-POSEBUSTERS-PROSPECTIVE": "PoseBusters 前瞻\n未补输入 SMILES 核对",
        "W16-P2-PARMCHK2-GAFF2": "parmchk2 传字符串\n-s gaff2 (1/4 退回)",
        "W16-P2-UMA-CHARGE": "FairChem UMA 未写\natoms.info 电荷键值",
        "W16-P3-BOLTZ-POTENTIALS": "boltz predict 未开\n--use_potentials 引导",
        "W16-P2-GNINA-SEAM": "GNINA 重打分输入\n裸 PDBQT 或 OpenBabel",
        "W16-P4-GROMACS-TUNEPME": "GROMACS GPU 未设\n-notunepme 固定网格",
        "W16-P4-UNIDOCK-OMP": "Uni-Dock 未设置\nOMP_NUM_THREADS=1",
    }
    ya = np.arange(len(pats))
    for i, p in enumerate(pats):
        rate = p["vulnerable_rate"] * 100.0
        lo, hi = p["wilson_95_lo"] * 100.0, p["wilson_95_hi"] * 100.0
        col = GREEN if rate < 10 else (AMBER if rate < 70 else VERMILION)
        ax_a.barh(i, rate, height=0.58, color=col, alpha=0.86, zorder=3)
        ax_a.plot([lo, hi], [i, i], color=INK, lw=0.8, zorder=4)
        ax_a.text(max(rate, hi) + 2.0, i, f"{rate:.1f}% ({p['n_vulnerable']}/{p['n_repos_evaluated']})",
                  fontsize=4.65, color=INK, va="center", fontweight="semibold" if rate > 80 else "normal")

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([short_zh[p["audit_id"]] for p in pats], fontsize=4.75)
    ax_a.set_xlim(0, 138)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xlabel("未附加校验默认写法暴露比例 (%)", fontsize=5.35)
    despine(ax_a)

    # --- Panel b (Top-Right): Public Benchmark Dataset Hygiene Audit ---
    panel_tag(fig, 0.525, 0.988, "b", "四大公开评测基准核查：OpenFE 凝血酶轻链倒序偏移与矛盾标签")
    ax_b1 = fig.add_axes([0.595, 0.848, 0.375, 0.106])
    ax_b2 = fig.add_axes([0.655, 0.716, 0.315, 0.098])

    th = json.loads((EVIDENCE / "supplementary_w16_w18/w18_e4c_thrombin_openmm_500ps.json").read_text())
    res_th = ["CYS L1 (二硫键锚)", "ASP L1A", "ALA L1B"]
    keys_th = ["CYS_1", "ASP_1A", "ALA_1B"]
    pub_d = [th["published_reversed_lightchain"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    fix_d = [th["corrected_2zff_order"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    xt = np.arange(len(res_th))
    ax_b1.bar(xt - 0.17, pub_d, width=0.32, color=VERMILION, alpha=0.88, label="OpenFE 发表版倒序拓扑")
    ax_b1.bar(xt + 0.17, fix_d, width=0.32, color=BLUE, alpha=0.88, label="2ZFF 晶体顺序修正")
    for i, (vp, vf) in enumerate(zip(pub_d, fix_d)):
        ax_b1.text(i - 0.17, vp + 0.16, f"{vp:.2f} Å", fontsize=4.65, color=VERMILION, fontweight="semibold", ha="center")
        ax_b1.text(i + 0.17, vf + 0.16, f"{vf:.2f} Å", fontsize=4.65, color=BLUE, fontweight="semibold", ha="center")
    ax_b1.text(0.99, 0.90, "500 ps 显式水 MD 总势能重叠 (−572,939 vs −572,929 kJ/mol)",
               transform=ax_b1.transAxes, fontsize=4.45, color=SLATE, ha="right", va="top")
    ax_b1.set_xticks(xt)
    ax_b1.set_xticklabels(res_th, fontsize=4.8)
    ax_b1.set_ylim(0, 6.4)
    ax_b1.set_ylabel("残基 Cα 位移 (Å)", fontsize=5.1)
    despine(ax_b1)
    ax_b1.legend(loc="upper left", frameon=False, fontsize=4.55, ncol=2, bbox_to_anchor=(0.0, 1.15))

    bm_names = ["LIT-PCBA ESR1_ago 矛盾", "LIT-PCBA 全库矛盾分子", "CycPeptMPDB-4D 错接", "TDC 8 基准母核对照"]
    bm_vals = [46.2, 92.0, 100.0, 0.0]
    bm_txts = ["6/13 活性药冲突 (46.2%)", "92 个矛盾分子 (281万行)", "100 条 2-Nal→1-Nal (手性0错)", "0 系统性虚高 (阴性对照)"]
    yb2 = np.arange(len(bm_names))[::-1]
    for yi, val, txt in zip(yb2, bm_vals, bm_txts):
        col = GREEN if val == 0 else VERMILION
        ax_b2.barh(yi, max(val, 2.0), height=0.55, color=col, alpha=0.85 if val > 0 else 0.5)
        ax_b2.text(max(val, 2.0) + 2.5, yi, txt, fontsize=4.55, color=INK if val > 0 else GREEN, va="center", fontweight="semibold" if val == 0 else "normal")
    ax_b2.set_yticks(yb2)
    ax_b2.set_yticklabels(bm_names, fontsize=4.65)
    ax_b2.set_xlim(0, 205)
    ax_b2.set_xticks([0, 50, 100])
    ax_b2.set_xlabel("受影响条目数 / 比例指标", fontsize=5.0)
    despine(ax_b2)

    # --- Panel c (Middle-Left): 10 Core Drug-Design Tasks Paired Uplift under G1-G6 ---
    panel_tag(fig, 0.018, 0.662, "c", "六项亚毫秒校验 (G1–G6, 0.756 ms/分子) 在 10 项任务上的准确度回升")
    ax_c = fig.add_axes([0.228, 0.388, 0.255, 0.242])

    up_rows = json.loads((EVIDENCE / "supplementary_w16_w18/w17a_paired_task_uplift.json").read_text())
    concise_names = {
        "U01_VS_POSE_REPRO": "Uni-Dock 跨运行复现 (n=7,168)",
        "U02_RESCORE_ACTIVE_RETENTION": "PKM2 重打分真药晋级 (n=24)",
        "U03_IFP_HBDONOR_RECALL": "ProLIF 氢键供体召回 (n=11)",
        "U04_COFOLD_STEREO_AFFINITY": "Boltz-2 打分构型保真 (n=120)",
        "U05_EUTOMER_POTENCY_ORDER": "对映体湿实验活性序 (n=12)",
        "U06_CHEMPROP_SMILES_INVARIANCE": "Chemprop 等价写法一致 (n=25)",
        "U07_ABAG_DECOY_REJECTION": "错配抗体假诱饵剔除 (n=20)",
        "U08_MLIP_WATER_RANKING": "300 水簇配对能量序 (n=66)",
        "U09_UMA_PAULI_CHARGE_VALIDITY": "UMA 带电药电荷合法 (n=50)",
        "U10_FF19SB_CMAP_FIDELITY": "ff19SB→GROMACS CMAP (n=280)",
    }
    yc = np.arange(len(up_rows))[::-1]
    for yi, r in zip(yc, up_rows):
        b0, b1 = r["rate_before_pct"], r["rate_after_pct"]
        cb0, cb1 = r["ci95_before_pct"], r["ci95_after_pct"]
        ax_c.plot([cb0[0], cb0[1]], [yi, yi], color="#F3B5A4", lw=1.7, zorder=2)
        ax_c.plot([cb1[0], cb1[1]], [yi, yi], color="#9CCAE6", lw=1.7, zorder=2)
        ax_c.annotate("", xy=(b1 - 1.5, yi), xytext=(b0 + 1.5, yi),
                      arrowprops=dict(arrowstyle="->,head_width=0.16,head_length=0.22", color="#64748B", lw=0.75), zorder=3)
        ax_c.scatter([b0], [yi], s=18, facecolor="white", edgecolor=VERMILION, lw=1.1, zorder=5, label="默认未校验" if yi == yc[0] else None)
        ax_c.scatter([b1], [yi], s=18, facecolor=BLUE, edgecolor=BLUE, lw=0.7, zorder=5, label="接入 G1–G6 校验" if yi == yc[0] else None)
        spd = r["speedup_x"]
        spd_txt = f" ({spd:.2f}×)" if spd > 1.05 else ""
        ax_c.text(103.5, yi, f"+{r['abs_uplift_pp']:.0f} pp{spd_txt}", fontsize=4.45, fontweight="semibold", color=GREEN if spd <= 1.05 else BLUE, va="center")

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([concise_names[r["task_id"]] for r in up_rows], fontsize=4.65)
    ax_c.set_xlim(-4, 152)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xlabel("计算保真率 / 湿实验活性排序准确率 (%)", fontsize=5.25)
    despine(ax_c)
    ax_c.legend(loc="lower right", bbox_to_anchor=(0.64, 0.01), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.4)

    # --- Panel d (Middle-Right): Multi-Drug Cross-Tool Interaction, Charge & Solvated Scaling Ablation ---
    panel_tag(fig, 0.525, 0.662, "d", "多药物跨工具消融：25 药相互作用/手性校验与 24 电离药/水合簇精度恢复")
    ax_d = fig.add_axes([0.585, 0.388, 0.385, 0.240])

    r18a = _read_csv("table_18a_r3_interaction_and_qc_ablation_25drugs.csv")
    r18b = _read_csv("table_18b_r3_gfn2xtb_charge_parity_24drugs.csv")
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

    metrics_lbl = ["化学身份与键级\n保留 (n=25)", "ProLIF 相互作用\nF1 (n=25)", "PoseBusters 镜像\n拦截 (n=18)", "GFN2-xTB 构象序\n保真 (n=24)"]
    xd = np.arange(4)
    wd = 0.24
    vals_r1 = [id_pdb, f1_pdb, 0.0, xtb_before]
    vals_r2 = [id_ob, f1_ob, mir_pb, xtb_before]
    vals_r3 = [id_gd, f1_gd, mir_gd, 100.0]

    b1 = ax_d.bar(xd - wd, vals_r1, width=wd, color=AMBER, alpha=0.88, label="无键 .pdb / 丢电荷默认")
    b2 = ax_d.bar(xd, vals_r2, width=wd, color=VERMILION, alpha=0.88, label="OpenBabel .sdf / 无参考 mol")
    b3 = ax_d.bar(xd + wd, vals_r3, width=wd, color=BLUE, alpha=0.92, label="G1–G6 接口校验修复")

    for bi, (bars, col) in enumerate(((b1, "#8C5800"), (b2, VERMILION), (b3, BLUE))):
        dx = -0.018 if bi == 0 else (0.018 if bi == 1 else 0.0)
        for rect in bars:
            hv = rect.get_height()
            ax_d.text(rect.get_x() + rect.get_width() / 2 + dx, hv + 1.6,
                      f"{hv:.1f}%" if hv < 99.9 else "100%",
                      ha="center", va="bottom", fontsize=4.05, fontweight="semibold" if col == BLUE else "normal", color=col)

    ax_d.text(0.50, 0.985, "RTX PRO 6000 水合簇 (45–2,415 原子)：FP64 自能拆分使误差 3.92 → 4×10^-6 kcal/mol (0% 翻榜, 快 2.12×)",
              transform=ax_d.transAxes, fontsize=4.15, color=SLATE, ha="center", va="top",
              bbox=dict(boxstyle="round,pad=0.16", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45))
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(metrics_lbl, fontsize=4.65)
    ax_d.set_ylim(0, 144)
    ax_d.set_yticks([0, 25, 50, 75, 100])
    ax_d.set_ylabel("实测百分比 (%)", fontsize=5.3)
    ax_d.grid(axis="y", color=GRID_LIGHT, lw=0.45)
    ax_d.set_axisbelow(True)
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.50, 0.89), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.25, ncol=3)

    # --- Panel e (Bottom-Left): 120-Compound PKM2 5-Stage Funnel + Full-Curve Stage Fidelity ---
    panel_tag(fig, 0.018, 0.326, "e", "同队列 120 个 PKM2 湿实验化合物五步串联流程与分阶段排序相关性")
    ax_e1 = fig.add_axes([0.068, 0.056, 0.232, 0.232])
    ax_e2 = fig.add_axes([0.348, 0.056, 0.145, 0.232])

    st_names = ["初始库\n(n=120)", "重打分\n(Top-24)", "共折叠\n(Top-12)", "300水球\n(Top-6)", "MD验证\n(存活)"]
    xs_f = np.arange(len(st_names))
    tp_def = [40, 8, 4, 1, 1]
    tp_ref = [40, 13, 8, 4, 4]
    tp_grd = [40, 13, 7, 3, 3]

    ax_e1.plot(xs_f, tp_ref, color=INK, ls="--", marker="s", ms=3.6, lw=1.05, label="全保守慢跑 (148.3 min, 0 错)")
    ax_e1.plot(xs_f, tp_grd, color=BLUE, ls="-", marker="o", ms=4.0, lw=1.25, label="加校验快跑 (47.9 min, 0 错)")
    ax_e1.plot(xs_f, tp_def, color=VERMILION, ls="-", marker="^", ms=4.0, lw=1.15, label="默认快跑 (38.7 min, 231 错)")
    ax_e1.text(0.03, 0.05, "分阶段全曲线改善：S1 EF20 1.38→1.88\nS4 66 对能量序 ρ 0.287→1.000 (0 倒置)",
               transform=ax_e1.transAxes, fontsize=4.35, color=INK,
               bbox=dict(boxstyle="round,pad=0.16", facecolor="#F8FAFC", edgecolor=RULE, lw=0.45))

    ax_e1.set_xticks(xs_f)
    ax_e1.set_xticklabels(st_names, fontsize=4.55)
    ax_e1.set_ylim(0, 44)
    ax_e1.set_ylabel("保留湿实验真活性药 (个)", fontsize=5.25)
    despine(ax_e1)
    ax_e1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.3)

    arms = ["默认\n(231错)", "全保守\n(0错)", "加校验\n(0错)"]
    xa2 = np.arange(3)
    mins = [38.7, 148.3, 47.9]
    whs = [150.2, 560.3, 191.2]
    ax_e2.bar(xa2, mins, width=0.52, color=[VERMILION, "#94A3B8", BLUE], alpha=0.88)
    for i, (m, w) in enumerate(zip(mins, whs)):
        ax_e2.text(i, m + 3.5, f"{m:.1f}m\n{w:.0f}Wh", fontsize=4.4, ha="center", va="bottom",
                   color=INK if i != 2 else BLUE, fontweight="semibold", linespacing=1.12)
    ax_e2.text(0.50, 0.95, "快 3.10×\n节能 65.9%", transform=ax_e2.transAxes,
               fontsize=4.55, fontweight="semibold", color=BLUE, ha="center", va="top",
               bbox=dict(boxstyle="round,pad=0.16", facecolor="#F0F7FF", edgecolor=BLUE, lw=0.45))
    ax_e2.set_xticks(xa2)
    ax_e2.set_xticklabels(arms, fontsize=4.55)
    ax_e2.set_ylim(0, 198)
    ax_e2.set_ylabel("累计耗时 (分钟)", fontsize=5.15)
    despine(ax_e2)

    # --- Panel f (Bottom-Right): Multi-Chain FP8 Reference-Free Screening Boundary ---
    panel_tag(fig, 0.525, 0.326, "f", "多链 FP8 低精度推理：仅靠无参考内部指标难以可靠筛查的高风险边界")
    ax_f = fig.add_axes([0.595, 0.056, 0.375, 0.232])

    or_rows = _read_csv("table_14d_w13_regime3_oracle_audit.csv")
    ax_f.axvspan(0, 15.0, facecolor="#E8F6F0", alpha=0.45, zorder=1)
    ax_f.text(1.0, 82, "实用低误报目标区\n(内部指标均未触达)", fontsize=4.65, color=GREEN, fontweight="semibold")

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
        ax_f.scatter([fpr], [rec], color=col, marker=mk, s=24, zorder=5)

    ax_f.text(2.2, 3.5, "预测接触数 / 埋藏面积 (检出 0/11)", fontsize=4.65, color=SLATE)
    ax_f.text(8.5, 32.0, "原子硬碰撞 > 0 (检出 3/11)", fontsize=4.65, color=AMBER, ha="left")
    ax_f.text(28.5, 19.0, "跨链均值 PAE (3/11)", fontsize=4.65, color=AMBER, ha="center")
    ax_f.text(39.0, 87.5, "双种子一致率 (10/11)", fontsize=4.65, color=SLATE, ha="right")
    ax_f.annotate("检出全部 11/11 严重偏离样本至少误报 43.6%\n(113/259 正常复合物需退回 FP32 重算)",
                  xy=(43.63, 100.0), xytext=(16.5, 58.0),
                  fontsize=4.65, fontweight="semibold", color=VERMILION,
                  bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=VERMILION, lw=0.5),
                  arrowprops=dict(arrowstyle="->", color=VERMILION, lw=0.75))

    ax_f.set_xlim(-3, 55)
    ax_f.set_ylim(-6, 113)
    ax_f.set_xlabel("正常样本误报率 (%, n = 259)", fontsize=5.3)
    ax_f.set_ylabel("严重界面偏离检出率 (%, n = 11)", fontsize=5.3)
    despine(ax_f)

    save_plate(fig, "fig6_ecosystem_and_remediation", extra_dir)


if __name__ == "__main__":
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig5, build_fig6):
        fn(extra)
