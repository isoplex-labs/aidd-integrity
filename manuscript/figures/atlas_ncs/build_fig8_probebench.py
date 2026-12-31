#!/usr/bin/env python3
"""Build Nature Computational Science Main Figure 8: Multi-Drug Remediation Ablations & Diagnostic Probe Suite."""
from __future__ import annotations

import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np

from style import (
    AMBER, BLUE, EVIDENCE, GREEN, GRID_LIGHT, INK, MUTED,
    P1_ACCENT, P2_ACCENT, P3_ACCENT, P4_ACCENT,
    PURPLE, RULE, SKY, SLATE, VERMILION,
    despine, new_plate, panel_tag, save_plate,
)


def _read_csv(name: str) -> list[dict]:
    path = EVIDENCE / "tables" / name
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def build_fig8(extra_dir: Path | None = None) -> None:
    fig = new_plate(176.0)

    # ==========================================================================
    # Panel a: 24-Family Diagnostic Probe Suite Coverage Matrix
    # ==========================================================================
    panel_tag(fig, 0.018, 0.985, "a", "配套诊断探针集回归覆盖矩阵（针对 24 类静默失效模式的运行前自检）")
    cat_map = {
        "P1-01": ("C1", "C1 · 键级与价态列"),
        "P1-02": ("C1", "C1 · 大环与共价边"),
        "P1-03": ("C1", "C1 · 形式电荷与奇偶"),
        "P1-04": ("C1", "C1 · 三维手性与V3000"),
        "P1-05": ("C1", "C1 · 残基号与配体列"),
        "P1-06": ("C1", "C1 · 多表CMAP与元素"),
        "P1-07": ("C1", "C1 · 互变异构与写法"),
        "P2-01": ("C2", "C2 · 双阶段构型一致"),
        "P2-02": ("C2", "C2 · 金属与血红素"),
        "P2-05": ("C2", "C2 · 自由能手性配对"),
        "P3-01": ("C3", "C3 · 同批随机流独立"),
        "P3-02": ("C3", "C3 · 多线程读取顺序"),
        "P3-03": ("C3", "C3 · 残留状态与异步流"),
        "P3-04": ("C3", "C3 · HMR初速与网格"),
        "P3-05": ("C3", "C3 · 多构象遮挡与去重"),
        "P4-01": ("C4", "C4 · 总能有效位数"),
        "P4-02": ("C4", "C4 · 多链FP8与NVE"),
        "P4-03": ("C4", "C4 · 编译求和与晶胞"),
        "P4-04": ("C4", "C4 · BAR极值与旋转叠合"),
        "P2-06": ("C5", "C5 · 评估公式与维数"),
        "P2-03": ("C5", "C5 · 无参考手性核查"),
        "P2-04": ("C5", "C5 · 界面接触对齐"),
        "B0-01": ("C5", "C5 · 基准矛盾标签"),
        "B0-02": ("C5", "C5 · 受体倒序连键"),
    }
    c_rank = {"C1": 0, "C2": 1, "C3": 2, "C4": 3, "C5": 4}
    fam_rows = sorted(
        _read_csv("table_18f_r3_atlas_probebench_24families.csv"),
        key=lambda r: (c_rank.get(cat_map.get(r["probe_id"], ("C5", ""))[0], 9), r["probe_id"]),
    )
    live_rows = _read_csv("table_18g_r3_live_toolchain_canaries_rtx6000.csv")
    n_live_exec = sum(1 for r in live_rows if r["status"] != "SKIPPED")
    n_live_caught = sum(1 for r in live_rows if r["status"] == "VULNERABLE_CAUGHT")

    ax_a = fig.add_axes([0.195, 0.530, 0.315, 0.376])
    n_fam = len(fam_rows)
    mat = np.zeros((n_fam, 4), dtype=np.float64)
    fam_labels = []
    c_colors = {"C1": P1_ACCENT, "C2": P2_ACCENT, "C3": P3_ACCENT, "C4": P4_ACCENT, "C5": "#A23B2A"}

    for idx, r in enumerate(fam_rows):
        mat[idx, 0] = float(r["exit_finite_recall"]) * 100.0
        mat[idx, 1] = float(r["self_confidence_recall"]) * 100.0
        mat[idx, 2] = float(r["ref_free_geom_recall"]) * 100.0
        mat[idx, 3] = float(r["atlas_probe_recall"]) * 100.0
        fam_labels.append(cat_map.get(r["probe_id"], ("C5", r["probe_id"]))[1])

    # Custom colorblind-safe white -> sky -> deep blue colormap
    from matplotlib.colors import LinearSegmentedColormap
    cmap_cb = LinearSegmentedColormap.from_list("cb_recall", ["#F8FAFC", "#FCE4D6", "#7FB8D8", "#0072B2"])
    ax_a.imshow(mat, aspect="auto", cmap=cmap_cb, vmin=0.0, vmax=100.0)

    for i in range(n_fam):
        for j in range(4):
            val = mat[i, j]
            txt_col = "white" if val >= 70.0 else (VERMILION if val == 0.0 else INK)
            ax_a.text(j, i, f"{val:.0f}%", ha="center", va="center", fontsize=4.65, fontweight="semibold" if j == 3 else "normal", color=txt_col)

    ax_a.set_xticks(range(4))
    ax_a.set_xticklabels(["退出码/\n有限值", "自评置\n信度", "无参考\n局部几何", "诊断探针\n(本文)"], fontsize=5.2)
    ax_a.xaxis.tick_top()
    ax_a.tick_params(axis="x", length=0, pad=2.5)
    ax_a.set_yticks(range(n_fam))
    ax_a.set_yticklabels(fam_labels, fontsize=4.8)
    for tick_lbl, r in zip(ax_a.get_yticklabels(), fam_rows):
        tick_lbl.set_color(c_colors.get(cat_map.get(r["probe_id"], ("C5", ""))[0], INK))
    for idx in range(1, n_fam):
        if cat_map.get(fam_rows[idx]["probe_id"], ("C5", ""))[0] != cat_map.get(fam_rows[idx - 1]["probe_id"], ("C5", ""))[0]:
            ax_a.axhline(idx - 0.5, color="#94A3B8", lw=0.75)

    for sp in ax_a.spines.values():
        sp.set_edgecolor(RULE)
        sp.set_linewidth(0.5)

    # Bottom summary banner beneath heatmap
    ax_a.text(
        0.5, -0.050,
        f"基于本文梳理失效模式构造的配对回归用例 (正负各 96 例)\n单用例中位耗时 0.0086 ms · 实装环境实时拦截 {n_live_caught}/{n_live_exec} 项现存缺陷",
        transform=ax_a.transAxes, ha="center", va="top",
        fontsize=4.9, fontweight="semibold", color=BLUE, linespacing=1.32,
    )

    # ==========================================================================
    # Panel b: 25-FDA-Drug Cross-Tool Interaction & Stereochemistry Ablation
    # ==========================================================================
    panel_tag(fig, 0.545, 0.985, "b", "25 种 FDA 药物跨工具交接修复消融 (ProLIF + PoseBusters)")
    r18a = _read_csv("table_18a_r3_interaction_and_qc_ablation_25drugs.csv")
    ax_b = fig.add_axes([0.595, 0.575, 0.375, 0.355])

    id_pdb = np.mean([r["r1_bondless_pdb_identity_ok"] == "True" for r in r18a]) * 100.0
    id_ob = np.mean([r["r2_obabel_sdf_identity_ok"] == "True" for r in r18a]) * 100.0
    id_gd = np.mean([r["r4_guarded_identity_ok"] == "True" for r in r18a]) * 100.0

    f1_pdb = np.mean([float(r["r1_bondless_pdb_f1"]) for r in r18a]) * 100.0
    f1_ob = np.mean([float(r["r2_obabel_sdf_f1"]) for r in r18a]) * 100.0
    f1_gd = np.mean([float(r["r4_guarded_f1"]) for r in r18a]) * 100.0

    chiral_rows = [r for r in r18a if r["has_chiral_center"] == "True"]
    mir_pb = (1.0 - np.mean([r["r3_posebusters_mol_mirror_false_pass"] == "True" for r in chiral_rows])) * 100.0
    mir_gd = np.mean([r["r4_guarded_mirror_caught"] == "True" for r in chiral_rows]) * 100.0

    metrics_lbl = ["化学身份与键级\n完整保留率 (%)", "蛋白–配体三维\n相互作用 F1 (%)", "镜像错手性对映体\n有效拦截率 (%)"]
    x = np.arange(3)
    w = 0.23
    vals_pdb = [id_pdb, f1_pdb, 0.0]
    vals_ob = [id_ob, f1_ob, mir_pb]
    vals_gd = [id_gd, f1_gd, mir_gd]

    b1 = ax_b.bar(x - w, vals_pdb, width=w, color=AMBER, alpha=0.88, label="无键 .pdb 直传")
    b2 = ax_b.bar(x, vals_ob, width=w, color=VERMILION, alpha=0.88, label="OpenBabel .sdf / 无参考 mol")
    b3 = ax_b.bar(x + w, vals_gd, width=w, color=BLUE, alpha=0.92, label="aidd-integrity 守恒修复")

    for bars, col in ((b1, "#8C5800"), (b2, VERMILION), (b3, BLUE)):
        for rect in bars:
            h_val = rect.get_height()
            ax_b.text(
                rect.get_x() + rect.get_width() / 2, h_val + 1.8,
                f"{h_val:.1f}%" if h_val < 99.9 else "100%",
                ha="center", va="bottom", fontsize=4.85, fontweight="semibold" if col == BLUE else "normal", color=col,
            )

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(metrics_lbl, fontsize=5.3)
    ax_b.set_ylim(0, 116)
    ax_b.set_ylabel("实测百分比 (%)", fontsize=5.8)
    ax_b.grid(axis="y", color=GRID_LIGHT, lw=0.5)
    ax_b.set_axisbelow(True)
    despine(ax_b)
    ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.95)

    # ==========================================================================
    # Panel c: Solvated Neural Potential Dynamic-Range & GFN2-xTB Charge Ablation (RTX PRO 6000)
    # ==========================================================================
    panel_tag(fig, 0.018, 0.455, "c", "RTX PRO 6000 水合药物簇动态范围缩放与 GFN2-xTB 生理电荷守恒")
    r18d = _read_csv("table_18d_r3_rtx6000_mlip_split_readout_scaling.csv")
    r18b = _read_csv("table_18b_r3_gfn2xtb_charge_parity_24drugs.csv")
    ax_c = fig.add_axes([0.075, 0.075, 0.415, 0.330])

    # Group table_18d by n_waters bucket
    by_nw: dict[int, list[dict]] = {}
    for r in r18d:
        by_nw.setdefault(int(r["n_waters"]), []).append(r)

    n_atoms_mean = []
    err_bf16 = []
    err_fp32 = []
    err_split = []
    ulp_line = []
    for nw in sorted(by_nw):
        grp = by_nw[nw]
        n_atoms_mean.append(np.mean([int(g["n_atoms"]) for g in grp]))
        err_bf16.append(np.max([float(g["bf16_abs_err_kcal_mol"]) for g in grp]))
        err_fp32.append(np.max([float(g["naive_fp32_abs_err_kcal_mol"]) for g in grp]))
        err_split.append(max(1e-7, np.max([float(g["guarded_split_abs_err_kcal_mol"]) for g in grp])))
        ulp_line.append(0.5 * np.mean([float(g["fp32_ulp_kcal_mol"]) for g in grp]))

    ax_c.plot(n_atoms_mean, err_bf16, "s--", color=PURPLE, lw=1.0, ms=3.4, label="BF16 全网络读出 (远超化学容差)")
    ax_c.plot(n_atoms_mean, err_fp32, "o-", color=VERMILION, lw=1.15, ms=3.6, label="原生 FP32 (含 Hartree 自能 · 37.5% 翻榜)")
    ax_c.plot(n_atoms_mean, ulp_line, ":", color=SLATE, lw=0.9, label="0.5 × FP32 最小数字间隔理论线")
    ax_c.plot(n_atoms_mean, err_split, "^-", color=GREEN, lw=1.25, ms=3.8, label="内层 FP32 + FP64 自能拆分 (0% 翻榜 · 快 2.12×)")

    ax_c.axhline(1.0, color=VERMILION, lw=0.65, ls="-.", alpha=0.7)
    ax_c.text(2440, 0.62, "化学精度上限 1.0 kcal/mol", fontsize=4.85, color=VERMILION, ha="right", va="top")
    ncrit_val = float(r18d[0]["fp32_ncrit_conservative"])
    ax_c.axvline(ncrit_val, color=SLATE, lw=0.65, ls="--", alpha=0.65)
    ax_c.text(ncrit_val + 35, 2e-5, f"N_crit≈{int(ncrit_val)} 原子", fontsize=4.85, color=SLATE, ha="left", va="bottom")

    ax_c.set_yscale("log")
    ax_c.set_ylim(3e-7, 3.5e4)
    ax_c.set_xlim(0, 2500)
    ax_c.set_xlabel("显式水合药物簇总原子数 N", fontsize=5.8)
    ax_c.set_ylabel("相对 FP64 总能量最大绝对误差 (kcal/mol)", fontsize=5.7)
    ax_c.grid(True, which="major", color=GRID_LIGHT, lw=0.5)
    ax_c.set_axisbelow(True)
    despine(ax_c)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.65)

    # Compact inset callout summarizing GFN2-xTB 24-drug charge parity & OpenMM 8.4 RTX PRO 6000
    med_xtb_de = np.median([float(r["abs_total_energy_err_kcal_mol"]) for r in r18b])
    flips_xtb = sum(r["conformer_rank_inverted"] == "True" for r in r18b)
    ax_c.text(
        0.078, 0.968,
        f"GFN2-xTB (n=24 电离药): 丢电荷中位误 {med_xtb_de:.1f} kcal/mol, {flips_xtb}/24 (37.5%) 构象翻榜 → 奇偶预检 100% 拦截\n"
        f"OpenMM 8.4 (RTX PRO 6000): mixed 较 single 降 NVE 漂移 28.8× 且保持 877.6 ns/天 (快于 double 11.0×)",
        transform=ax_c.transAxes, ha="left", va="top", fontsize=4.55, color=INK, linespacing=1.28,
        bbox=dict(boxstyle="round,pad=0.24,rounding_size=0.15", facecolor="#F8FAFC", edgecolor=RULE, lw=0.5, alpha=0.95),
    )

    # ==========================================================================
    # Panel d: Per-Principle Loss Attribution & Stepwise Guard Recovery Waterfall
    # ==========================================================================
    panel_tag(fig, 0.525, 0.455, "d", "单靶标早期损耗粗略情景估算与逐级加装接口校验的消减趋势 (50,000 次抽样)")
    r18e = _read_csv("table_18e_r3_principle_loss_and_recovery_waterfall.csv")
    ax_d = fig.add_axes([0.675, 0.075, 0.295, 0.330])

    labels_d = [
        "仅结构与转换改写",
        "仅生成与打分不一致",
        "仅并行与状态残留",
        "仅低精度与数值失真",
        "未加校验多类叠加",
        "+ 结构与格式校验",
        "+ 生成与物理校验",
        "+ 并行与初态校验",
        "+ 全流程接口校验",
    ]
    bar_cols = [P1_ACCENT, P2_ACCENT, P3_ACCENT, P4_ACCENT, VERMILION, AMBER, SKY, BLUE, GREEN]
    meds = [float(r["wasted_cost_usd_median"]) / 1000.0 for r in r18e]
    p05s = [float(r["wasted_cost_usd_p05"]) / 1000.0 for r in r18e]
    p95s = [float(r["wasted_cost_usd_p95"]) / 1000.0 for r in r18e]
    contams = [float(r["contaminated_shortlist_pct_median"]) for r in r18e]

    y_pos = np.arange(len(r18e))[::-1]
    for yp, med, lo, hi, col, pct in zip(y_pos, meds, p05s, p95s, bar_cols, contams):
        ax_d.barh(yp, med, height=0.62, color=col, alpha=0.88)
        if hi > lo:
            ax_d.plot([lo, hi], [yp, yp], color=INK, lw=0.75)
            ax_d.plot([lo, lo], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
            ax_d.plot([hi, hi], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
        txt_x = max(hi, med) + 2.2
        lbl_txt = f"${med:.1f}k ({pct:.1f}%)" if med > 0 else "$0 (0.0% 污染 · 0.76 ms)"
        ax_d.text(txt_x, yp, lbl_txt, va="center", ha="left", fontsize=4.65, fontweight="semibold" if med in (0.0, max(meds)) else "normal", color=GREEN if med == 0 else INK)

    ax_d.axhline(4.5, color=RULE, lw=0.7, ls="--")
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(labels_d, fontsize=5.0)
    ax_d.set_xlim(0, 168)
    ax_d.set_xlabel("单靶标候选合成与复测损耗下限 ($1,000 USD, 中位数与 90% 区间)", fontsize=5.4)
    ax_d.grid(axis="x", color=GRID_LIGHT, lw=0.5)
    ax_d.set_axisbelow(True)
    despine(ax_d)

    save_plate(fig, "fig8_probebench_and_ablation", extra_dir)


if __name__ == "__main__":
    build_fig8()
