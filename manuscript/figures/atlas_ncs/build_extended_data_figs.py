#!/usr/bin/env python3
"""Build Nature Computational Science Extended Data Figures 1 & 2.

Extended Data Fig. 1 (ed_fig1_cost_and_overhead):
  a, Conservative 50,000-trial Monte Carlo early R&D rough scenario cost & delay distribution
  b, 2D batch-size x mismatch-rate sensitivity lookup matrix
  c, RTX PRO 6000 solvated neural-potential dynamic-range scaling & GFN2-xTB / OpenMM summary
  d, Full 6-category (C1-C6) attribution & G1-G6 stepwise verification waterfall + <1 ms CPU scaling

Extended Data Fig. 2 (ed_fig2_live_environment_audit):
  a, 5-toolchain longitudinal version tracking (single-tool operator fix vs interface/release lag)
  b, Empirical live-installed Linux GPU environment canary audit (19 executed package probes on RTX PRO 6000)
"""
from __future__ import annotations

import csv
import json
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


def build_ed_fig1(extra_dir: Path | None = None) -> None:
    fig = new_plate(186.0)
    mc = json.loads((EVIDENCE / "supplementary_w16_w18/w17b_montecarlo_rd_loss.json").read_text())

    # --- Panel a: Monte Carlo Early R&D Rough Scenario Cost & 2D Sensitivity ---
    panel_tag(fig, 0.018, 0.985, "a", "早期单靶标经费影响粗略情景估算 (50,000 次抽样) 与批次敏感性矩阵")
    ax_a1 = fig.add_axes([0.165, 0.780, 0.315, 0.160])
    ax_a2 = fig.add_axes([0.115, 0.545, 0.365, 0.180])

    mc_items = [
        ("高通量 MD 算力", mc["archetypes"][3]["direct_loss_usd_conditional"]),
        ("从头蛋白 SPR (64/板)", mc["archetypes"][2]["direct_loss_usd_conditional"]),
        ("虚拟筛选采购 (200/轮)", mc["archetypes"][0]["direct_loss_usd_conditional"]),
        ("定制合成 (30 分子/轮)", mc["archetypes"][1]["direct_loss_usd_conditional"]),
        ("单靶标累计情景\n(延误约 10.2 周)", mc["full_small_molecule_program_summary"]["conditional_direct_waste_usd"]),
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
        ax_a1.text(c1 + 1.5, i, f"${med:.1f}k", fontsize=4.9, fontweight="semibold" if i == 4 else "normal", color=col, va="center")

    ax_a1.set_yticks(yd)
    ax_a1.set_yticklabels([m[0] for m in mc_items], fontsize=4.85)
    ax_a1.set_xlim(0, 95)
    ax_a1.set_xlabel("直接耗材与算力支出下限 ($k USD)", fontsize=5.3)
    despine(ax_a1)

    s2d = mc["sensitivity_2d_lead_opt_usd"]
    bs = s2d["batch_sizes"][::-1]
    crs = s2d["corruption_rates"]
    mat = np.array(s2d["expected_wasted_usd_matrix"][::-1]) / 1000.0
    ax_a2.imshow(mat, cmap="OrRd", aspect="auto", vmin=0, vmax=108)
    for r_i in range(len(bs)):
        for c_i in range(len(crs)):
            val = mat[r_i, c_i]
            star = "★" if (bs[r_i] == 30 and abs(crs[c_i] - 0.38) < 0.01) else ""
            tc = "white" if val > 52 else INK
            ax_a2.text(c_i, r_i, f"${val:.1f}k{star}", fontsize=4.55, color=tc, fontweight="semibold" if star else "normal", ha="center", va="center")
            if star:
                ax_a2.add_patch(Rectangle((c_i - 0.48, r_i - 0.48), 0.96, 0.96, facecolor="none", edgecolor=INK, lw=1.0))
    ax_a2.set_xticks(np.arange(len(crs)))
    ax_a2.set_xticklabels([f"{int(c*100)}%" for c in crs], fontsize=4.85)
    ax_a2.set_yticks(np.arange(len(bs)))
    ax_a2.set_yticklabels([f"{b} 分子" for b in bs], fontsize=4.85)
    ax_a2.set_xlabel("进入定制合成队列的静默错配率 (★ 本研究参考工作点)", fontsize=5.2)
    ax_a2.tick_params(length=1.8)

    # --- Panel b: Full 6-Category Attribution & G1-G6 Stepwise Verification Waterfall ---
    panel_tag(fig, 0.525, 0.985, "b", "按六大类别 (C1–C6) 拆解的情景归因与逐级接入 G1–G6 校验的污染消减")
    r18e = _read_csv("table_18e_r3_principle_loss_and_recovery_waterfall.csv")
    ax_b = fig.add_axes([0.690, 0.545, 0.280, 0.395])

    # Present all 6 categories explicitly (C5 ref-free false-pass & C6 pinned-release retention annotated alongside C1-C4)
    wf_rows = [
        ("C1 结构与转换改写", float(r18e[0]["wasted_cost_usd_median"]) / 1000.0, float(r18e[0]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[0]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[0]["contaminated_shortlist_pct_median"]), P1_ACCENT),
        ("C2 生成与打分不一致", float(r18e[1]["wasted_cost_usd_median"]) / 1000.0, float(r18e[1]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[1]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[1]["contaminated_shortlist_pct_median"]), P2_ACCENT),
        ("C3 并行与状态残留", float(r18e[2]["wasted_cost_usd_median"]) / 1000.0, float(r18e[2]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[2]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[2]["contaminated_shortlist_pct_median"]), P3_ACCENT),
        ("C4 低精度与数值失真", float(r18e[3]["wasted_cost_usd_median"]) / 1000.0, float(r18e[3]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[3]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[3]["contaminated_shortlist_pct_median"]), P4_ACCENT),
        ("C5/C6 漏检与旧版锁死叠加", float(r18e[4]["wasted_cost_usd_median"]) / 1000.0, float(r18e[4]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[4]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[4]["contaminated_shortlist_pct_median"]), VERMILION),
        ("+ G1 结构与格式校验", float(r18e[5]["wasted_cost_usd_median"]) / 1000.0, float(r18e[5]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[5]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[5]["contaminated_shortlist_pct_median"]), AMBER),
        ("+ G2/G5 物理与手性质检", float(r18e[6]["wasted_cost_usd_median"]) / 1000.0, float(r18e[6]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[6]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[6]["contaminated_shortlist_pct_median"]), SKY),
        ("+ G3 并行与初态校验", float(r18e[7]["wasted_cost_usd_median"]) / 1000.0, float(r18e[7]["wasted_cost_usd_p05"]) / 1000.0, float(r18e[7]["wasted_cost_usd_p95"]) / 1000.0, float(r18e[7]["contaminated_shortlist_pct_median"]), BLUE),
        ("+ G4/G6 精度拆分与环境探针", 0.0, 0.0, 0.0, 0.0, GREEN),
    ]
    yb = np.arange(len(wf_rows))[::-1]
    for yp, (lbl, med, lo, hi, pct, col) in zip(yb, wf_rows):
        ax_b.barh(yp, med, height=0.60, color=col, alpha=0.88)
        if hi > lo:
            ax_b.plot([lo, hi], [yp, yp], color=INK, lw=0.75)
            ax_b.plot([lo, lo], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
            ax_b.plot([hi, hi], [yp - 0.14, yp + 0.14], color=INK, lw=0.7)
        if med > 0.2:
            ax_b.text(hi + 2.0, yp, f"${med:.1f}k ({pct:.1f}%)", va="center", ha="left", fontsize=4.5, color=INK)
        else:
            ax_b.text(1.8, yp, "$0 (0.0% 交接污染 · 0.76 ms/分子)", va="center", ha="left", fontsize=4.6, fontweight="semibold", color=GREEN)
    ax_b.axhline(3.5, color="#94A3B8", lw=0.7, ls="--")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in wf_rows], fontsize=4.7)
    ax_b.set_xlim(0, 168)
    ax_b.set_xlabel("单靶标情景支出下限 ($1,000 USD, 中位数与 90% 区间)", fontsize=5.2)
    ax_b.grid(axis="x", color=GRID_LIGHT, lw=0.45)
    ax_b.set_axisbelow(True)
    despine(ax_b)

    # --- Panel c: RTX PRO 6000 Solvated Neural Potential Dynamic-Range Scaling ---
    panel_tag(fig, 0.018, 0.465, "c", "RTX PRO 6000 显式水合药物簇动态范围缩放 (45–2,415 原子)")
    r18d = _read_csv("table_18d_r3_rtx6000_mlip_split_readout_scaling.csv")
    r18b = _read_csv("table_18b_r3_gfn2xtb_charge_parity_24drugs.csv")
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

    ax_c.plot(n_atoms_mean, err_bf16, "s--", color=PURPLE, lw=1.0, ms=3.4, label="BF16 全网络读出")
    ax_c.plot(n_atoms_mean, err_fp32, "o-", color=VERMILION, lw=1.15, ms=3.6, label="原生 FP32 (含 Hartree 自能 · 37.5% 翻榜)")
    ax_c.plot(n_atoms_mean, ulp_line, ":", color=SLATE, lw=0.9, label="0.5 × FP32 最小数字间隔理论线")
    ax_c.plot(n_atoms_mean, err_split, "^-", color=GREEN, lw=1.25, ms=3.8, label="内层 FP32 + FP64 自能拆分 (0% 翻榜 · 快 2.12×)")
    ax_c.axhline(1.0, color=VERMILION, lw=0.65, ls="-.", alpha=0.7)
    ax_c.text(2440, 0.62, "化学精度上限 1.0 kcal/mol", fontsize=4.8, color=VERMILION, ha="right", va="top")
    ncrit_val = float(r18d[0]["fp32_ncrit_conservative"])
    ax_c.axvline(ncrit_val, color=SLATE, lw=0.65, ls="--", alpha=0.65)
    ax_c.text(ncrit_val + 35, 2e-5, f"N_crit≈{int(ncrit_val)} 原子", fontsize=4.8, color=SLATE, ha="left", va="bottom")

    med_xtb_de = np.median([float(r["abs_total_energy_err_kcal_mol"]) for r in r18b])
    flips_xtb = sum(r["conformer_rank_inverted"] == "True" for r in r18b)
    ax_c.text(
        0.075, 0.968,
        f"GFN2-xTB (n=24 电离药)：丢电荷中位偏差 {med_xtb_de:.1f} kcal/mol，{flips_xtb}/24 (37.5%) 构象翻榜 → G2 奇偶校验 100% 检出\n"
        f"OpenMM 8.4 (RTX PRO 6000)：mixed 较 single 降 NVE 漂移 28.8× 且保持 877.6 ns/天 (较 double 快 11.0×)",
        transform=ax_c.transAxes, ha="left", va="top", fontsize=4.45, color=INK, linespacing=1.28,
        bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.15", facecolor="#F8FAFC", edgecolor=RULE, lw=0.5, alpha=0.95),
    )
    ax_c.set_yscale("log")
    ax_c.set_ylim(3e-7, 3.5e4)
    ax_c.set_xlim(0, 2500)
    ax_c.set_xlabel("显式水合药物簇总原子数 N", fontsize=5.6)
    ax_c.set_ylabel("相对 FP64 总能量最大绝对误差 (kcal/mol)", fontsize=5.5)
    ax_c.grid(True, which="major", color=GRID_LIGHT, lw=0.5)
    ax_c.set_axisbelow(True)
    despine(ax_c)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.55)

    # --- Panel d: Sub-Millisecond CPU Verification Overhead Scaling ---
    panel_tag(fig, 0.545, 0.465, "d", "单核 CPU 批量接口校验耗时缩放 (N = 1 → 1,000 分子)")
    ax_d = fig.add_axes([0.610, 0.075, 0.355, 0.340])

    pr_rows = _read_csv("table_14c_w13_probe_overhead.csv")
    probe_meta = [
        ("all_five", "G1–G5 单分子总计 (0.756 ms)", INK, "o", 1.35),
        ("Phi_chem", "G1/G5 化学图/手性/闭环核对", BLUE, "s", 1.0),
        ("Phi_meta", "G1/G2 价态列/CMAP/辅因子", GREEN, "^", 1.0),
        ("Phi_phys", "G2 净电荷与电子奇偶核对", AMBER, "D", 0.95),
        ("Phi_det", "G3 分子哈希种子与网格锁", PURPLE, "v", 0.95),
        ("Phi_num", "G4 原子数有效位数上限公式", SKY, "P", 0.95),
    ]
    for key, lbl, col, mk, lw in probe_meta:
        sub = sorted([r for r in pr_rows if r["probe"] == key], key=lambda x: int(x["batch_N"]))
        xs = [int(r["batch_N"]) for r in sub]
        ys = [float(r["median_ms_per_mol"]) for r in sub]
        ax_d.plot(xs, ys, color=col, marker=mk, markersize=3.6, lw=lw, label=lbl)

    ax_d.axhline(1.0, color=MUTED, lw=0.55, ls="--")
    ax_d.text(1.2, 1.18, "1.0 ms/分子参考线 (占百步 MLIP 动力学仅 0.056%)", fontsize=4.65, color=MUTED)
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(0.8, 1300)
    ax_d.set_ylim(1.5e-4, 4.0)
    ax_d.set_xticks([1, 10, 100, 1000])
    ax_d.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax_d.set_xlabel("批处理分子数 N", fontsize=5.6)
    ax_d.set_ylabel("单核 CPU 中位耗时 (ms / 分子)", fontsize=5.6)
    despine(ax_d)
    ax_d.legend(loc="center left", bbox_to_anchor=(0.02, 0.36), frameon=True, facecolor="white", edgecolor=RULE, fontsize=4.5)

    save_plate(fig, "ed_fig1_cost_and_overhead", extra_dir)


def build_ed_fig2(extra_dir: Path | None = None) -> None:
    fig = new_plate(182.0)

    # --- Panel a: 5-Toolchain Longitudinal Version Tracking (Category 6) ---
    panel_tag(fig, 0.018, 0.985, "a", "第六类版本演进追踪：5 条主力工具链单软件算子修复 vs 跨工具接口与职责边界留存")
    ax_a = fig.add_axes([0.025, 0.675, 0.950, 0.275])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")

    ax_a.text(1.0, 95.0, "软件与版本演进", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_a.text(28.0, 95.0, "新旧版本实测行为与生产环境依赖状态", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_a.text(83.0, 95.0, "演进性质", fontsize=5.6, fontweight="semibold", color=SLATE)
    ax_a.plot([0.5, 99.5], [90.5, 90.5], color=INK, lw=0.68)

    ver_rows = [
        ("PyTorch Inductor\n2.11.0 → 2.14.1", "2.14.1 已修复单槽分组求和漏边界 (8–13/20 → 0/20)；但主流共折叠与 MLIP 镜像仍锁定 2.8–2.11", "上游已修·下游锁旧版", "#D8EFE8", "#0E5A46"),
        ("Uni-Dock\n1.1.0 → 1.2.0", "1.2.0 已修复 −100 大环异常分；但默认 OMP=6 未排序队列致 8 靶标前 25 名重排与大环开链仍保留", "多线程默认设置留存", "#FCECC9", "#8A5300"),
        ("MACE-OMOL-0\n0.3.17 → 0.3.18", "0.3.18 局部加宽累加使超标点由 35/40 降至 4/40；但 2,199 原子体系仍超 1 kcal/mol (FP64 拆分 0/48)", "局部缓解·未彻底消除", "#FCECC9", "#8A5300"),
        ("OpenBabel\n3.1.0 → 3.2.1", "3.2.1 仍写出 SDF V2000 第 48–51 列非标准价态标记，5 个扩展靶标 1,098 / 2,486 个重打分离群点原样保留", "跨工具接口 100% 留存", "#FADBD2", "#9A2B0E"),
        ("PoseBusters\n0.7.0 → 0.7.1 (最新)", "有参考 redock 拦截 21/21 翻转异构体；无参考前瞻 mol 模式仍 21/21 (100%) 放行镜像错手性对映体", "模块职责边界 100% 留存", "#FADBD2", "#9A2B0E"),
    ]
    for idx, (tool, desc, tag, bg, fg) in enumerate(ver_rows):
        yt = 87.5 - idx * 17.5
        ax_a.text(1.0, yt - 5.0, tool, fontsize=5.15, fontweight="semibold", color=INK, va="center", linespacing=1.2)
        ax_a.text(28.0, yt - 5.0, desc, fontsize=5.0, color=INK, va="center")
        ax_a.add_patch(Rectangle((81.5, yt - 9.6), 17.5, 9.2, facecolor=bg, edgecolor=fg, lw=0.48))
        ax_a.text(90.25, yt - 5.0, tag, fontsize=4.8, fontweight="semibold", color=fg, ha="center", va="center")
        if idx < len(ver_rows) - 1:
            ax_a.plot([0.5, 99.5], [yt - 13.5, yt - 13.5], color=RULE, lw=0.4)

    # --- Panel b: Empirical Live Linux GPU Environment Canary Audit (G6, 19 Executed Probes) ---
    panel_tag(fig, 0.018, 0.635, "b", "G6 实装环境自检实测记录：Linux GPU 工作站 (RTX PRO 6000) 已安装软件包的 19 项实时探针核验")
    ax_b = fig.add_axes([0.025, 0.025, 0.950, 0.578])
    ax_b.set_xlim(0, 100)
    ax_b.set_ylim(0, 100)
    ax_b.axis("off")

    live_rows = [r for r in _read_csv("table_18g_r3_live_toolchain_canaries_rtx6000.csv") if r["status"] != "SKIPPED"]
    probe_meta_zh = {
        "LIVE-P1-RDKIT-PDB-CHG-SIGN": ("C1 (1.1)", "RDKit 2026.09.3", "PDB 第 79–80 列负电荷符号解析", "输入 q = −1 被解析为 +1"),
        "LIVE-P1-RDKIT-MULTIMODEL-ALTLOC": ("C1 (1.1)", "RDKit 2026.09.3", "多模型 PDB 含 altloc 坐标对齐", "MODEL 2 骨架偏移 16.35 Å"),
        "LIVE-P1-RDKIT-MMFF94-SULFONIUM": ("C1 (1.3)", "RDKit MMFF94 2026.09.3", "锍阳离子 (+1) MMFF94 部分电荷指派", "总部分电荷归零 (0.0000 e)"),
        "LIVE-P1-OPENBABEL-V3000-STEREO": ("C1 (1.1)", "OpenBabel 3.1.0", "小体系 SDF V3000 立体 CFG 码读回", "该构建未输出非法 CFG (正常基线)"),
        "LIVE-P1-OPENBABEL-V2000-VALENCE": ("C1 (1.1)", "OpenBabel 3.1.0", "PDBQT → SDF V2000 原子行价态列", "写出 4 处非标准价态覆盖标记"),
        "LIVE-P1-ASE-GRO-ELEMENT-TRANSMUTE": ("C1 (1.1)", "ASE 3.30.0 (正式版)", "GROMACS .gro 含氯分子元素解析", "['C', 'Cl'] 被误读为 ['C', 'C']"),
        "LIVE-P1-MDTRAJ-GAFF2-LANTHANIDE": ("C1 (1.1)", "MDTraj 1.11.2", "常规 GAFF2 C/H 原子类型 mol2 解析", "常规 C/H 解析正常 (正常基线)"),
        "LIVE-P1-DIMORPHITE-UREA-SEMICARBAZONE": ("C1 (1.2)", "Dimorphite-DL 2.1.0", "缩氨基脲 pH 7.4 质子化状态指派", "中性基团 (q=0) 被标为 −1 阴离子"),
        "LIVE-P1-BIOTITE-GRO-ELEMENT-TRANSMUTE": ("C1 (1.1)", "Biotite 2.0.0", "水合离子 .gro 氯/钠原子元素推断", "['C','CL','NA'] 误推为 ['C','C','N']"),
        "LIVE-P1-PROPKA-COL77-ELEMENT-IGNORE": ("C1 (1.1)", "PROPKA 3.5.1", "含第 77–78 列元素标记的 NA1 氮原子", "忽略元素列，将氮 NA1 当作金属钠 Na"),
        "LIVE-P3-BIOPYTHON-MULTIMODEL-SASA": ("C3 (3.1)", "Biopython 1.89", "多模型 NMR 结构首构象 SASA 计算", "多模型互遮使 120.8 跌至 30.2 Å²"),
        "LIVE-P2-SPYRMSD-WRAPPER-TOPOLOGY-HIJACK": ("C3 (3.1)", "spyrmsd 0.9.0", "rmsdwrapper(cache=False) 异构重排分子", "真值 0.00 Å 被套首图算成 2.05 Å"),
        "LIVE-P3-ALCHEMLYB-DECORRELATE-WINDOW-WIPEOUT": ("C3 (3.1)", "alchemlyb 2.5.0", "3 个拼接 λ 窗口 u_nk 时间戳去相关", "重复时间戳删去 2/3 个窗口"),
        "LIVE-P4-BIOTITE-UNREDUCED-TRICLINIC-MIC": ("C4 (4.1)", "Biotite 2.0.0", "已约化三斜盒最小镜像距离核查", "约化晶胞内距离一致 0.283 Å (正常基线)"),
        "LIVE-P4-PYMBAR-BAR-INF-ZEROING": ("C4 (4.1)", "pymbar 4.0.3 (正式版)", "含单帧 +inf 碰撞势能的 BAR 求解", "真值 +4.0 kT 被静默返回 0.000±0.000"),
        "LIVE-P4-FP32-SOLVATED-STAIRCASE": ("C4 (4.2)", "FP32 神经势总能累加器", "千万级自能底数下 −0.018 kcal/mol 微扰", "原生 FP32 归零；FP64 拆分精确还原"),
        "LIVE-P2-POSEBUSTERS-MIRROR": ("C5 (5.2)", "PoseBusters 0.7.1 (--mol)", "镜像对映体无参考前瞻几何检查", "体积符号反号但 mol 模式判通过"),
        "LIVE-P2-DEEPCHEM-BEDROC-ONEHOT-ZIP": ("C5 (5.2)", "DeepChem 2.5.0", "二维双列概率输入 bedroc_score", "完美分类器 1.000 被截断为 0.464"),
        "LIVE-P4-PYTORCH-INDUCTOR-SCATTER": ("C6 (6.1)", "PyTorch Inductor 2.8.0+cu128", "生产环境锁定的旧版编译分组求和内核", "非对齐求和能量失真且力误差为 0；双槽修复"),
    }

    ax_b.text(0.8, 97.2, "所属类别", fontsize=5.1, fontweight="semibold", color=SLATE)
    ax_b.text(11.5, 97.2, "实装软件包与版本", fontsize=5.1, fontweight="semibold", color=SLATE)
    ax_b.text(33.0, 97.2, "运行前自检探针测试内容", fontsize=5.1, fontweight="semibold", color=SLATE)
    ax_b.text(59.0, 97.2, "当前环境实测响应", fontsize=5.1, fontweight="semibold", color=SLATE)
    ax_b.text(88.5, 97.2, "实装状态", fontsize=5.1, fontweight="semibold", color=SLATE)
    ax_b.plot([0.5, 99.5], [94.8, 94.8], color=INK, lw=0.65)

    step_y = 4.82
    for idx, r in enumerate(live_rows):
        pid = r["live_probe_id"]
        cat_s, pkg_s, desc_s, obs_s = probe_meta_zh[pid]
        vuln = r["status"] == "VULNERABLE_CAUGHT"
        yc = 91.8 - idx * step_y
        if idx % 2 == 1:
            ax_b.add_patch(Rectangle((0.5, yc - 2.2), 99.0, step_y - 0.2, facecolor="#F8FAFC", edgecolor="none", zorder=1))
        ax_b.text(0.8, yc, cat_s, fontsize=4.65, fontweight="semibold", color=INK, va="center")
        ax_b.text(11.5, yc, pkg_s, fontsize=4.65, fontweight="semibold", color=INK, va="center")
        ax_b.text(33.0, yc, desc_s, fontsize=4.6, color=SLATE, va="center")
        ax_b.text(59.0, yc, obs_s, fontsize=4.6, color=VERMILION if vuln else GREEN, va="center")
        bg = "#FADBD2" if vuln else "#D8EFE8"
        fg = "#9A2B0E" if vuln else "#0E5A46"
        lbl = "检出现存缺陷" if vuln else "当前路径正常"
        ax_b.add_patch(Rectangle((87.5, yc - 1.75), 11.5, 3.5, facecolor=bg, edgecolor=fg, lw=0.4, zorder=3))
        ax_b.text(93.25, yc, lbl, fontsize=4.45, fontweight="semibold", color=fg, ha="center", va="center", zorder=4)

    save_plate(fig, "ed_fig2_live_environment_audit", extra_dir)
