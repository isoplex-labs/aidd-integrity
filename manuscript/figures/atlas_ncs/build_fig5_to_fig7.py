#!/usr/bin/env python3
"""Build Nature Computational Science Main Figures 5–7 (183 mm double-column, 600 DPI + Vector PDF)."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle
import numpy as np

from style import (
    AMBER, BLUE, EVIDENCE, GREEN, INK, MUTED, PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, embed_3d_viewport, load_anchors, new_plate, panel_tag, save_plate,
)


# ==============================================================================
# FIGURE 5: Principle 4 · Numerical Precision Sufficient to Resolve Energy Scales
# ==============================================================================
def build_fig5(extra_dir: Path | None = None) -> None:
    fig = new_plate(184.0)
    anc5 = load_anchors()["fig5a"]

    # --- Panel a: 1AHW Tissue Factor + Therapeutic Antibody (FP32 vs FP8 64.3 A Detachment) ---
    panel_tag(fig, 0.018, 0.985, "a", "组织因子–抗体 (PDB 1AHW)：FP32 表位扣合 vs FP8 滑脱 64.3 Å")
    ax_aL = fig.add_axes([0.022, 0.565, 0.242, 0.370])
    ax_aR = fig.add_axes([0.274, 0.565, 0.242, 0.370])

    wL, hL = embed_3d_viewport(ax_aL, "fig5a_1ahw_fp32.png", top_label="FP32 标准单精度 (DockQ = 0.81)", top_color=GREEN)
    wR, hR = embed_3d_viewport(ax_aR, "fig5a_1ahw_fp8.png", top_label="FP8 低精度 (自评 pLDDT = 85.6)", top_color=VERMILION)

    epL = np.array(anc5["left"]["ep"])
    epL_ctr = epL.mean(0)
    ax_aL.annotate("天然抗原表位\n(64/73 对接触)", xy=(epL_ctr[0], epL_ctr[1]), xytext=(wL * 0.74, hL * 0.34),
                   fontsize=5.2, fontweight="semibold", color=GREEN, ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=GREEN, lw=0.5, alpha=0.94),
                   arrowprops=dict(arrowstyle="->", color=GREEN, lw=0.75))

    # Draw vacated native epitope dashed oval + curved 64.3 A detachment arrow on Right!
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

    # --- Panel b: 480-Point Pre-Registered Dynamic-Range Phase Diagram (Log-Log) ---
    panel_tag(fig, 0.538, 0.985, "b", "6 个未见药物跨水壳盲测相图（47–2,199 原子，n = 480）")
    ax_b = fig.add_axes([0.598, 0.595, 0.377, 0.340])

    nc_rows = list(csv.DictReader((EVIDENCE / "codex_w13/w13_ncrit_phase_diagram.csv").read_text().splitlines()))
    # Plot MACE-OFF23 & MACE-OMOL-0 & AIMNet2 across 3 distinct precision regimes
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
    p_bf = np.array(pts_bf16)
    p_32 = np.array(pts_fp32)
    p_sp = np.array(pts_split)

    ax_b.axhspan(1.0, 2e6, facecolor="#FCE8E4", alpha=0.38, zorder=1)
    ax_b.axhline(1.0, color=VERMILION, lw=0.75, ls="--", zorder=2)
    ax_b.text(2300, 1.55, "1.0 kcal/mol 化学容忍上限", fontsize=4.95, color=VERMILION, fontweight="semibold", ha="right")

    ax_b.scatter(p_bf[:, 0], p_bf[:, 1], s=14, marker="^", facecolor=AMBER, edgecolor="none", alpha=0.75, label="内层 BF16 (安全区内仍 36.5% 越界)", zorder=3)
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

    # --- Panel c: 300-Water MACE-OMOL-0 NVE 1.4413 kcal/mol Potential Staircase vs FP64-E0 Split Readout ---
    panel_tag(fig, 0.018, 0.505, "c", "300 水分子簇 NVE：FP32 1.44 kcal/mol 浮点台阶 vs 拆分读出")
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
        ("fp32_cueq", VERMILION, "-", 1.3, "纯 FP32 (死卡 1.4413 kcal/mol 台阶)", True),
        ("fp64_eager", INK, "--", 1.15, "纯 FP64 连续基准 (1.0× 慢速)", False),
        ("fp32_cueq_fp64_e0", BLUE, "-", 1.1, "FP32 + FP64-E0 拆分 (快 23.62×)", False),
    ]:
        pts = sorted(by_var[var], key=lambda x: x[0])
        ts = np.array([p[0] for p in pts])
        es = np.array([p[1] - ref_e0 for p in pts])
        if use_step:
            ax_c.step(ts, es, where="post", color=col, lw=lw, label=lbl, zorder=5)
        else:
            ax_c.plot(ts, es, color=col, ls=ls, lw=lw, label=lbl, zorder=4)

    # Annotate exact 1-ULP rung spacing cleanly in open right margin
    y_b0 = rung_anchor - 2 * 1.4413
    ax_c.annotate("", xy=(33.3, y_b0 + 1.4413), xytext=(33.3, y_b0), arrowprops=dict(arrowstyle="<->", color=VERMILION, lw=0.95), zorder=7)
    ax_c.text(32.9, y_b0 + 0.72, "1 ULP = 1.44 kcal/mol", fontsize=4.95, fontweight="semibold", color=VERMILION, ha="right", va="center",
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

    omm_rows = [r for r in csv.DictReader((EVIDENCE / "tables/table_15d_w15_openmm_and_qm_crosshw.csv").read_text().splitlines())
                if r["engine"] == "OpenMM_8.4_1UBQ"]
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

    # Mode region callouts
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
# FIGURE 6: Ecosystem Wake-Up Call (268 GitHub Repos, Cross-Version, Benchmarks, R&D Loss)
# ==============================================================================
def build_fig6(extra_dir: Path | None = None) -> None:
    fig = new_plate(186.0)

    # --- Panel a: 268 Independent Public GitHub Repos Default Exposure ---
    panel_tag(fig, 0.018, 0.985, "a", "268 个去重公开科研代码库的未设防暴露率（95% Wilson 区间）")
    ax_a = fig.add_axes([0.215, 0.595, 0.275, 0.340])

    w16 = json.loads((EVIDENCE / "supplementary_w16_w18/w16_wild_prevalence_audit.json").read_text())
    pats = sorted(w16["summary_by_pattern"], key=lambda x: x["vulnerable_rate"])
    short_zh = {
        "W16-P1-MACE-FP32": "MACE 显式改 FP32\n(上游默认 FP64 对照)",
        "W16-P3-POSEBUSTERS-PROSPECTIVE": "PoseBusters 前瞻\n未补输入 SMILES 核验",
        "W16-P2-PARMCHK2-GAFF2": "parmchk2 传字符串\n-s gaff2 (1/4 退回)",
        "W16-P2-UMA-CHARGE": "FairChem UMA 未写\natoms.info 电荷键值",
        "W16-P3-BOLTZ-POTENTIALS": "boltz predict 未开\n--use_potentials 引导",
        "W16-P2-GNINA-SEAM": "GNINA 重打分喂裸\nPDBQT 或 OpenBabel",
        "W16-P4-GROMACS-TUNEPME": "GROMACS GPU 未锁\n-notunepme 固定网格",
        "W16-P4-UNIDOCK-OMP": "Uni-Dock 未锁定\nOMP_NUM_THREADS=1",
    }
    ya = np.arange(len(pats))
    for i, p in enumerate(pats):
        rate = p["vulnerable_rate"] * 100.0
        lo, hi = p["wilson_95_lo"] * 100.0, p["wilson_95_hi"] * 100.0
        col = GREEN if rate < 10 else (AMBER if rate < 70 else VERMILION)
        ax_a.barh(i, rate, height=0.56, color=col, alpha=0.85, zorder=3)
        ax_a.plot([lo, hi], [i, i], color=INK, lw=0.85, zorder=4)
        ax_a.plot([lo, lo], [i - 0.14, i + 0.14], color=INK, lw=0.75, zorder=4)
        ax_a.plot([hi, hi], [i - 0.14, i + 0.14], color=INK, lw=0.75, zorder=4)
        ax_a.text(max(rate, hi) + 2.0, i, f"{rate:.1f}% ({p['n_vulnerable']}/{p['n_repos_evaluated']})",
                  fontsize=4.95, color=INK, va="center", fontweight="semibold" if rate > 80 else "normal")

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([short_zh[p["audit_id"]] for p in pats], fontsize=5.1)
    ax_a.set_xlim(0, 134)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xlabel("未设防默认写法暴露比例 (%)", fontsize=5.8)
    despine(ax_a)

    # --- Panel b: 5-Toolchain Cross-Version Persistence Matrix ---
    panel_tag(fig, 0.530, 0.985, "b", "5 条主力工具链跨版本与依赖追踪：单点修复 vs 接口及职责边界留存")
    ax_b = fig.add_axes([0.535, 0.585, 0.445, 0.350])
    ax_b.set_xlim(0, 100)
    ax_b.set_ylim(0, 100)
    ax_b.axis("off")

    ax_b.text(1.0, 95.5, "软件与版本演进", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_b.text(33.0, 95.5, "最新版实测表现", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_b.text(79.0, 95.5, "演进性质", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_b.plot([0.5, 99.5], [91.5, 91.5], color=INK, lw=0.65)

    ver_rows = [
        ("PyTorch Inductor\n2.11.0 → 2.14.1", "分组求和漏边界 8–13/20 → 0/20\n(锁定旧依赖的镜像仍受块宽影响)", "单软件算子已修", "#D8EFE8", "#0E5A46"),
        ("Uni-Dock\n1.1.0 → 1.2.0", "修妥 −100 大环异常分；默认 OMP=6\n致 8 靶标前 25 名洗牌与开环原样留存", "多线程顺序留存", "#FCECC9", "#8A5300"),
        ("MACE-OMOL-0\n0.3.17 → 0.3.18", "局部加宽累加使超标 35/40→4/40；\n但 A100 2,199 原子仍越界 (拆分 0/48)", "缓解未彻底", "#FCECC9", "#8A5300"),
        ("OpenBabel\n3.1.0 → 3.2.1", "SDF V2000 异常价态列原样写出，\n5 靶标 1,098 / 2,486 重打分离群留存", "跨工具 100% 留存", "#FADBD2", "#9A2B0E"),
        ("PoseBusters\n0.7.0 → 0.7.1 (最新)", "有参考 redock 拦截 21/21；无参考\nmol 模式仍 21/21 (100%) 漏放错手性", "职责边界 100% 留存", "#FADBD2", "#9A2B0E"),
    ]
    for idx, (tool, desc, tag, bg, fg) in enumerate(ver_rows):
        yt = 88.5 - idx * 17.8
        ax_b.text(1.0, yt - 5.0, tool, fontsize=5.25, fontweight="semibold", color=INK, va="center", linespacing=1.22)
        ax_b.text(33.0, yt - 5.0, desc, fontsize=5.05, color=INK, va="center", linespacing=1.22)
        ax_b.add_patch(Rectangle((78.0, yt - 9.8), 21.2, 9.6, facecolor=bg, edgecolor=fg, lw=0.45))
        ax_b.text(88.6, yt - 5.0, tag, fontsize=4.95, fontweight="semibold", color=fg, ha="center", va="center")
        if idx < len(ver_rows) - 1:
            ax_b.plot([0.5, 99.5], [yt - 13.8, yt - 13.8], color=RULE, lw=0.4)

    # --- Panel c: Public Gold-Standard Benchmark Dataset Hygiene ---
    panel_tag(fig, 0.018, 0.515, "c", "四大公开评测基准核查：OpenFE 凝血酶倒序撕裂与矛盾标签")
    ax_c1 = fig.add_axes([0.160, 0.295, 0.335, 0.165])
    ax_c2 = fig.add_axes([0.160, 0.070, 0.335, 0.165])

    th = json.loads((EVIDENCE / "supplementary_w16_w18/w18_e4c_thrombin_openmm_500ps.json").read_text())
    res_th = ["CYS L1\n(二硫键锚)", "ASP L1A", "ALA L1B"]
    keys_th = ["CYS_1", "ASP_1A", "ALA_1B"]
    pub_d = [th["published_reversed_lightchain"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    fix_d = [th["corrected_2zff_order"]["post_500ps_per_res_disp_A"][k] for k in keys_th]
    xt = np.arange(len(res_th))
    ax_c1.bar(xt - 0.17, pub_d, width=0.32, color=VERMILION, alpha=0.88, label="OpenFE 发表版倒序拓扑")
    ax_c1.bar(xt + 0.17, fix_d, width=0.32, color=BLUE, alpha=0.88, label="2ZFF 晶体顺序修复")
    for i, (vp, vf) in enumerate(zip(pub_d, fix_d)):
        ax_c1.text(i - 0.17, vp + 0.18, f"{vp:.2f} Å", fontsize=4.9, color=VERMILION, fontweight="semibold", ha="center")
        ax_c1.text(i + 0.17, vf + 0.18, f"{vf:.2f} Å", fontsize=4.9, color=BLUE, fontweight="semibold", ha="center")
    ax_c1.text(0.98, 0.88, "36,554 原子 500 ps MD 总势能完全重叠\n(−572,939 vs −572,929 kJ/mol)",
               transform=ax_c1.transAxes, fontsize=4.85, color=SLATE, ha="right", va="top")
    ax_c1.set_xticks(xt)
    ax_c1.set_xticklabels(res_th, fontsize=5.2)
    ax_c1.set_ylim(0, 6.2)
    ax_c1.set_ylabel("Cα 撕裂位移 (Å)", fontsize=5.6)
    despine(ax_c1)
    ax_c1.legend(loc="upper center", bbox_to_anchor=(0.48, 1.04), ncol=2, frameon=False, fontsize=4.9)

    # Sub-axis c2: Benchmark dataset label/topology defect rates + TDC negative control
    bm_names = ["LIT-PCBA ESR1_ago\n同分子矛盾标签", "LIT-PCBA 全库\n15 靶标矛盾分子", "CycPeptMPDB-4D\n2-Nal→1-Nal 错接", "TDC 8 个成药基准\n母核泄漏阴性对照"]
    bm_vals = [46.2, 92.0, 100.0, 0.0]
    bm_txts = ["6/13 活性药冲突 (46.2%)", "92 个矛盾分子 (281万行)", "100 条错接 (手性 0 错)", "0 系统性虚高 (干净对照)"]
    yb2 = np.arange(len(bm_names))[::-1]
    for yi, val, txt in zip(yb2, bm_vals, bm_txts):
        col = GREEN if val == 0 else VERMILION
        ax_c2.barh(yi, max(val, 1.8), height=0.52, color=col, alpha=0.85 if val > 0 else 0.5)
        ax_c2.text(max(val, 1.8) + 2.5, yi, txt, fontsize=4.85, color=INK if val > 0 else GREEN, va="center", fontweight="semibold" if val == 0 else "normal")
    ax_c2.set_yticks(yb2)
    ax_c2.set_yticklabels(bm_names, fontsize=4.95)
    ax_c2.set_xlim(0, 185)
    ax_c2.set_xticks([0, 50, 100])
    ax_c2.set_xlabel("受影响条目数 / 比例指标", fontsize=5.5)
    despine(ax_c2)

    # --- Panel d: 50,000-Trial Monte Carlo Early R&D Cost & 2D Sensitivity Heatmap ---
    panel_tag(fig, 0.530, 0.515, "d", "早期单靶标经费损耗粗略情景估算（50,000 次抽样）与敏感性速查")
    ax_d1 = fig.add_axes([0.645, 0.305, 0.330, 0.155])
    ax_d2 = fig.add_axes([0.615, 0.068, 0.360, 0.175])

    mc = json.loads((EVIDENCE / "supplementary_w16_w18/w17b_montecarlo_rd_loss.json").read_text())
    mc_items = [
        ("高通量 MD 算力", mc["archetypes"][3]["direct_loss_usd_conditional"]),
        ("从头蛋白 SPR (64/板)", mc["archetypes"][2]["direct_loss_usd_conditional"]),
        ("虚拟筛选采购 (200/轮)", mc["archetypes"][0]["direct_loss_usd_conditional"]),
        ("定制合成 (30 分子/轮)", mc["archetypes"][1]["direct_loss_usd_conditional"]),
        ("单靶标全周期累计\n(平均延误 10.2 周)", mc["full_small_molecule_program_summary"]["conditional_direct_waste_usd"]),
    ]
    yd = np.arange(len(mc_items))
    for i, (nm, st) in enumerate(mc_items):
        med = st["median"] / 1000.0
        q1, q3 = st["iqr"][0] / 1000.0, st["iqr"][1] / 1000.0
        c0, c1 = st["ci90"][0] / 1000.0, st["ci90"][1] / 1000.0
        col = VERMILION if i == 4 else BLUE
        ax_d1.plot([c0, c1], [i, i], color=col, lw=0.85, zorder=2)
        ax_d1.add_patch(Rectangle((q1, i - 0.22), q3 - q1, 0.44, facecolor=col, alpha=0.30, edgecolor=col, lw=0.75, zorder=3))
        ax_d1.plot([med, med], [i - 0.24, i + 0.24], color=INK, lw=1.2, zorder=4)
        ax_d1.text(c1 + 1.5, i, f"${med:.1f}k", fontsize=5.0, fontweight="semibold" if i == 4 else "normal", color=col, va="center")

    ax_d1.set_yticks(yd)
    ax_d1.set_yticklabels([m[0] for m in mc_items], fontsize=5.0)
    ax_d1.set_xlim(0, 93)
    ax_d1.set_xlabel("直接耗材与算力损耗下限 ($k USD)", fontsize=5.5)
    despine(ax_d1)

    # 2D sensitivity heatmap (Batch size x Silent corruption rate)
    s2d = mc["sensitivity_2d_lead_opt_usd"]
    bs = s2d["batch_sizes"][::-1]
    crs = s2d["corruption_rates"]
    mat = np.array(s2d["expected_wasted_usd_matrix"][::-1]) / 1000.0
    ax_d2.imshow(mat, cmap="OrRd", aspect="auto", vmin=0, vmax=108)
    for r_i in range(len(bs)):
        for c_i in range(len(crs)):
            val = mat[r_i, c_i]
            star = "★" if (bs[r_i] == 30 and abs(crs[c_i] - 0.38) < 0.01) else ""
            tc = "white" if val > 52 else INK
            ax_d2.text(c_i, r_i, f"${val:.1f}k{star}", fontsize=4.7, color=tc, fontweight="semibold" if star else "normal", ha="center", va="center")
            if star:
                ax_d2.add_patch(Rectangle((c_i - 0.48, r_i - 0.48), 0.96, 0.96, facecolor="none", edgecolor=INK, lw=1.1))
    ax_d2.set_xticks(np.arange(len(crs)))
    ax_d2.set_xticklabels([f"{int(c*100)}%" for c in crs], fontsize=5.0)
    ax_d2.set_yticks(np.arange(len(bs)))
    ax_d2.set_yticklabels([f"{b} 分子" for b in bs], fontsize=5.0)
    ax_d2.set_xlabel("进入定制合成队列的静默错配率 (★ 本研究实测工作点)", fontsize=5.4)
    ax_d2.tick_params(length=1.8)

    save_plate(fig, "fig6_ecosystem_impact", extra_dir)


# ==============================================================================
# FIGURE 7: Sub-Millisecond Prevention Uplift, 120-Compound Funnel & FP8 Boundary
# ==============================================================================
def build_fig7(extra_dir: Path | None = None) -> None:
    fig = new_plate(186.0)

    # --- Panel a: 10 Core Drug-Design Tasks Paired Uplift (95% Clopper-Pearson CI) ---
    panel_tag(fig, 0.018, 0.985, "a", "10 项核心药物设计任务加接口检查前后的准确度回升与同步速度倍率")
    ax_a = fig.add_axes([0.235, 0.545, 0.395, 0.395])

    up_rows = json.loads((EVIDENCE / "supplementary_w16_w18/w17a_paired_task_uplift.json").read_text())
    concise_names = {
        "U01_VS_POSE_REPRO": "Uni-Dock 跨运行姿态复现 (n=7,168)",
        "U02_RESCORE_ACTIVE_RETENTION": "PKM2 重打分真阳性晋级率 (n=24)",
        "U03_IFP_HBDONOR_RECALL": "ProLIF 氢键供体药效团召回 (n=11)",
        "U04_COFOLD_STEREO_AFFINITY": "Boltz-2 亲和力构型保真率 (n=120)",
        "U05_EUTOMER_POTENCY_ORDER": "湿实验对映体药效方向一致率 (n=12)",
        "U06_CHEMPROP_SMILES_INVARIANCE": "Chemprop 等价写法榜单一致率 (n=25)",
        "U07_ABAG_DECOY_REJECTION": "错配抗体假诱饵剔除率 (n=20)",
        "U08_MLIP_WATER_RANKING": "300 水分子簇配对能量序一致率 (n=66)",
        "U09_UMA_PAULI_CHARGE_VALIDITY": "UMA 生理带电药电荷合法率 (n=50)",
        "U10_FF19SB_CMAP_FIDELITY": "ff19SB→GROMACS CMAP 保真率 (n=280)",
    }
    ya = np.arange(len(up_rows))[::-1]
    for yi, r in zip(ya, up_rows):
        b0, b1 = r["rate_before_pct"], r["rate_after_pct"]
        cb0, cb1 = r["ci95_before_pct"], r["ci95_after_pct"]
        ax_a.plot([cb0[0], cb0[1]], [yi, yi], color="#F3B5A4", lw=2.0, zorder=2)
        ax_a.plot([cb1[0], cb1[1]], [yi, yi], color="#9CCAE6", lw=2.0, zorder=2)
        ax_a.annotate("", xy=(b1 - 1.4, yi), xytext=(b0 + 1.4, yi),
                      arrowprops=dict(arrowstyle="->,head_width=0.18,head_length=0.25", color="#64748B", lw=0.85), zorder=3)
        ax_a.scatter([b0], [yi], s=24, facecolor="white", edgecolor=VERMILION, lw=1.25, zorder=5, label="默认未设防配置" if yi == ya[0] else None)
        ax_a.scatter([b1], [yi], s=24, facecolor=BLUE, edgecolor=BLUE, lw=0.8, zorder=5, label="加跨接口毫秒级检查" if yi == ya[0] else None)
        spd = r["speedup_x"]
        spd_txt = f"  ({spd:.2f}×)" if spd > 1.05 else "  (无损耗时)"
        ax_a.text(104.0, yi, f"+{r['abs_uplift_pp']:.1f} pp{spd_txt}", fontsize=4.95, fontweight="semibold", color=GREEN if spd <= 1.05 else BLUE, va="center")

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([concise_names[r["task_id"]] for r in up_rows], fontsize=5.15)
    ax_a.set_xlim(-4, 138)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xlabel("科学保真率 / 湿实验活性排序准确率 (%)", fontsize=5.8)
    despine(ax_a)
    ax_a.legend(loc="lower right", bbox_to_anchor=(0.74, 0.01), frameon=True, facecolor="white", edgecolor=RULE, fontsize=5.0)

    # --- Panel b: Sub-Millisecond CPU Probe Overhead Scaling (Batch 1 -> 1,000) ---
    panel_tag(fig, 0.675, 0.985, "b", "五项跨接口检查单核 CPU 批量耗时")
    ax_b = fig.add_axes([0.730, 0.595, 0.245, 0.340])

    pr_rows = list(csv.DictReader((EVIDENCE / "tables/table_14c_w13_probe_overhead.csv").read_text().splitlines()))
    probe_meta = [
        ("all_five", "五项检查总计 (0.756 ms)", INK, "o", 1.35),
        ("Phi_chem", "化学图/手性/闭环核验", BLUE, "s", 1.0),
        ("Phi_meta", "SDF价态/CMAP/辅因子", GREEN, "^", 1.0),
        ("Phi_phys", "电荷与电子奇偶核验", AMBER, "D", 0.95),
        ("Phi_det", "分子哈希种子与网格锁", PURPLE, "v", 0.95),
        ("Phi_num", "原子数精度上限公式", SKY, "P", 0.95),
    ]
    for key, lbl, col, mk, lw in probe_meta:
        sub = sorted([r for r in pr_rows if r["probe"] == key], key=lambda x: int(x["batch_N"]))
        xs = [int(r["batch_N"]) for r in sub]
        ys = [float(r["median_ms_per_mol"]) for r in sub]
        ax_b.plot(xs, ys, color=col, marker=mk, markersize=3.6, lw=lw, label=lbl)

    ax_b.axhline(1.0, color=MUTED, lw=0.55, ls="--")
    ax_b.text(1.2, 1.18, "1.0 ms/分子参考线 (占百步 MLIP 仅 0.056%)", fontsize=4.75, color=MUTED)
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(0.8, 1300)
    ax_b.set_ylim(1.5e-4, 4.0)
    ax_b.set_xticks([1, 10, 100, 1000])
    ax_b.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_b.set_xlabel("批处理分子数 N", fontsize=5.8)
    ax_b.set_ylabel("单核 CPU 耗时 (ms / 分子)", fontsize=5.8)
    despine(ax_b)
    ax_b.legend(loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.55)

    # --- Panel c: 120-Compound PKM2 5-Stage Linked Funnel (True Actives, Speed, Energy, Errors) ---
    panel_tag(fig, 0.018, 0.470, "c", "同队列 120 个 PKM2 湿实验分子串跑五步设计流水线实测对比")
    ax_c1 = fig.add_axes([0.070, 0.092, 0.228, 0.323])
    ax_c2 = fig.add_axes([0.358, 0.092, 0.165, 0.323])

    st_names = ["初始库\n(120)", "重打分\n(Top-24)", "共折叠\n(Top-12)", "300水球\n(Top-6)", "MD终选\n(存活)"]
    xs_f = np.arange(len(st_names))
    tp_def = [40, 8, 4, 1, 1]
    tp_ref = [40, 13, 8, 4, 4]
    tp_grd = [40, 13, 7, 3, 3]

    ax_c1.plot(xs_f, tp_ref, color=INK, ls="--", marker="s", ms=4.0, lw=1.1, label="全保守慢跑 (148.3 min, 0 错)")
    ax_c1.plot(xs_f, tp_grd, color=BLUE, ls="-", marker="o", ms=4.4, lw=1.3, label="加检查快跑 (47.9 min, 0 错)")
    ax_c1.plot(xs_f, tp_def, color=VERMILION, ls="-", marker="^", ms=4.4, lw=1.2, label="默认快跑 (38.7 min, 231 错)")

    ax_c1.annotate("错手性阴性药 p087 (R→S)\n混入终选 · 仅剩 1/6 真药", xy=(4, 1), xytext=(1.42, 16.5),
                   fontsize=4.8, fontweight="semibold", color=VERMILION,
                   bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=VERMILION, lw=0.5),
                   arrowprops=dict(arrowstyle="->", color=VERMILION, lw=0.75))

    ax_c1.set_xticks(xs_f)
    ax_c1.set_xticklabels(st_names, fontsize=4.85)
    ax_c1.set_ylim(0, 44)
    ax_c1.set_ylabel("保留的湿实验真活性药数量 (个)", fontsize=5.6)
    despine(ax_c1)
    ax_c1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.65)

    # Sub-axis c2: Clean single-bar runtime (min) with board energy (Wh) & silent error counts annotated cleanly!
    arms = ["默认快跑\n(231 次错)", "全保守慢跑\n(0 次错)", "加检查快跑\n(0 次错)"]
    xa2 = np.arange(3)
    mins = [38.7, 148.3, 47.9]
    whs = [150.2, 560.3, 191.2]

    ax_c2.bar(xa2, mins, width=0.50, color=[VERMILION, "#94A3B8", BLUE], alpha=0.88)
    for i, (m, w) in enumerate(zip(mins, whs)):
        ax_c2.text(i, m + 3.5, f"{m:.1f} min\n({w:.0f} Wh)", fontsize=4.75, ha="center", va="bottom",
                   color=INK if i != 2 else BLUE, fontweight="semibold", linespacing=1.15)

    ax_c2.text(0.50, 0.94, "快 3.10× · 省电 65.9%", transform=ax_c2.transAxes,
               fontsize=4.9, fontweight="semibold", color=BLUE, ha="center", va="top",
               bbox=dict(boxstyle="round,pad=0.18", facecolor="#F0F7FF", edgecolor=BLUE, lw=0.5))
    ax_c2.set_xticks(xa2)
    ax_c2.set_xticklabels(arms, fontsize=4.85)
    ax_c2.set_ylim(0, 195)
    ax_c2.set_ylabel("五步累计耗时 (分钟)", fontsize=5.5)
    despine(ax_c2)

    # --- Panel d: Multi-Chain FP8 Uncertifiable Reference-Free Boundary ---
    panel_tag(fig, 0.560, 0.470, "d", "多链 FP8 低精度推理：仅靠无参考内部指标难以可靠筛查的高风险边界")
    ax_d = fig.add_axes([0.625, 0.080, 0.350, 0.335])

    or_rows = list(csv.DictReader((EVIDENCE / "tables/table_14d_w13_regime3_oracle_audit.csv").read_text().splitlines()))
    zh_sig = {
        "contacts": "预测接触数 < 15 (检出 0/11)",
        "buried_A2": "埋藏面积 < 400 Å² (检出 0/11)",
        "clash_pairs": "原子硬碰撞 > 0 (检出 27%)",
        "pae_inter_A": "跨链均值 PAE > 20 Å",
        "both_seed_mean": "双种子界面一致率 < 0.25",
        "other_top_jaccard": "跨种子榜首一致率 < 0.25",
        "within_jaccard": "单种子内采样一致率 < 0.25",
        "pae_interface_A": "局部界面 PAE > 10 Å",
    }
    ax_d.axvspan(0, 15.0, facecolor="#E8F6F0", alpha=0.45, zorder=1)
    ax_d.text(1.2, 86, "实用低误报目标区\n(内部指标均无法触达)", fontsize=4.85, color=GREEN, fontweight="semibold")

    pts_d = []
    for r in or_rows:
        rec = (int(r["matched_caught_of_11"]) / 11.0) * 100.0
        fpr = (int(r["matched_false_alarms_of_259"]) / 259.0) * 100.0
        pts_d.append((fpr, rec, r["signal"]))
    pts_d.sort(key=lambda t: (t[0], t[1]))
    ax_d.plot([p[0] for p in pts_d], [p[1] for p in pts_d], color="#94A3B8", lw=0.9, ls="--", zorder=2)

    for fpr, rec, sig in pts_d:
        col = VERMILION if rec >= 99.0 else (AMBER if rec > 0 else SLATE)
        mk = "D" if rec >= 99.0 else "o"
        ax_d.scatter([fpr], [rec], color=col, marker=mk, s=30, zorder=5)

    # Clean non-overlapping direct labels
    ax_d.text(2.5, 3.5, "预测接触数 / 埋藏面积 (0% 检出)", fontsize=4.9, color=SLATE)
    ax_d.text(8.5, 33.0, "硬碰撞 > 0 (抓到 3/11)", fontsize=4.9, color=AMBER, ha="left")
    ax_d.text(28.5, 20.0, "跨链均值 PAE (3/11)", fontsize=4.9, color=AMBER, ha="center")
    ax_d.text(39.0, 88.5, "双种子一致率 (10/11)", fontsize=4.9, color=SLATE, ha="right")
    ax_d.annotate("检出全部 11/11 脱位样本至少误报 43.6%\n(113/259 正常复合物被误判重算)",
                  xy=(43.63, 100.0), xytext=(17.5, 62.0),
                  fontsize=4.95, fontweight="semibold", color=VERMILION,
                  bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=VERMILION, lw=0.55),
                  arrowprops=dict(arrowstyle="->", color=VERMILION, lw=0.8))

    ax_d.set_xlim(-3, 55)
    ax_d.set_ylim(-5, 112)
    ax_d.set_xlabel("正常健康样本误报率 False-Alarm Rate (%, n = 259)", fontsize=5.7)
    ax_d.set_ylabel("界面严重偏离样本检出率 Recall (%, n = 11)", fontsize=5.7)
    despine(ax_d)

    save_plate(fig, "fig7_prevention_and_funnel", extra_dir)


if __name__ == "__main__":
    extra = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    for fn in (build_fig5, build_fig6, build_fig7):
        fn(extra)
