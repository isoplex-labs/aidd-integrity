#!/usr/bin/env python3
"""Compile and validate the extensible Supplementary Master Registry (Tables S1 & S2).

Single-source compiler for:
  《现代 AI 药物设计计算工具链的静默失效图谱》
  An atlas of silent failures in modern AI drug design toolchains

Ingests:
  1. Flagship cross-tool seam, runtime concurrency, precision & benchmark findings (W1-W18)
  2. All source-code & native-kernel forensic CSVs matching evidence/native_core_hunt/native_core_candidates*.csv
  3. Any newly appended rows in registry/custom_additions.csv
  4. Cross-stack positive benchmarks (evidence/atlas_catalog.json) + native negative controls (negative_controls.csv)

Outputs:
  - manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md
  - evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv
  - evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv
  - registry/master_silent_failures_registry.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

from software_inventory_83 import (
    AUDITED_SOFTWARE_83,
    LAYER_NAMES_ZH,
    SUPPLEMENTARY_REFERENCES,
    map_record_to_sw_ids,
)

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "evidence"
REGISTRY_DIR = ROOT / "registry"
MANUSCRIPT_DIR = ROOT / "manuscript"
TABLES_DIR = EVIDENCE / "tables"

OUT_MD = MANUSCRIPT_DIR / "SUPPLEMENTARY_MASTER_REGISTRY.md"
OUT_S0_CSV = TABLES_DIR / "SUPPLEMENTARY_DATA_S0_SOFTWARE_INVENTORY.csv"
OUT_S1_CSV = TABLES_DIR / "SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv"
OUT_S2_CSV = TABLES_DIR / "SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv"
OUT_JSON = REGISTRY_DIR / "master_silent_failures_registry.json"
CUSTOM_CSV = REGISTRY_DIR / "custom_additions.csv"

TITLE_ZH = "现代 AI 药物设计计算工具链的静默失效图谱"
TITLE_EN = "An atlas of silent failures in modern AI drug design toolchains"

PRINCIPLES = {
    "P1": {
        "order": 1,
        "name_zh": "文件读写、预处理与力场转换中的信息改写",
        "name_en": "Structure I/O, preprocessing, and force-field conversion",
        "desc_zh": "文件格式解析/写出、分子清洗修补与跨软件力场转换中改写元素、成键、净电荷、手性或二面角参数。",
    },
    "P2": {
        "order": 2,
        "name_zh": "多阶段建模物理条件不一致与评估指标失准",
        "name_en": "Multi-stage physical inconsistency and evaluation metric errors",
        "desc_zh": "结构生成、物理约束、质量评估、自由能原子配对与亲和力打分之间构象或物理环境不一致，或评估公式自身算错。",
    },
    "P3": {
        "order": 3,
        "name_zh": "并行运行、历史状态残留与模拟启动导致不可复现",
        "name_en": "Parallel scheduling, state carryover, and initialization drift",
        "desc_zh": "多线程读取顺序不固定、同批共用随机数、重复使用对象残留前序数据、未清空内存或动力学启动步骤顺序颠倒。",
    },
    "P4": {
        "order": 4,
        "name_zh": "低精度浮点数、底层编译器与数值边界引发精度失真",
        "name_en": "Low-precision arithmetic, compiler lowering, and numerical boundary errors",
        "desc_zh": "大体系总能量超出单精度有效位数、深度学习编译器合并步骤算错总能量、8 位低精度个别样本严重偏离或边界数值返回错误结果。",
    },
    "B0": {
        "order": 5,
        "name_zh": "公开评测基准数据集自身结构与标签错误",
        "name_en": "Public benchmark dataset structure and label defects",
        "desc_zh": "公开活性与自由能基准库自身携带的受体残基顺序写反、同分子正负矛盾标签、三维位置异构错接与跨集数据泄漏。",
    },
}

MACRO_CATEGORIES = {
    "C1": {
        "order": 1,
        "name_zh": "第一类 · 分子结构与力场参数在文件读写、预处理和转换中被改写",
        "name_en": "Category 1 · Structure and force-field corruption during I/O, preprocessing, and conversion",
        "desc_zh": "在数据入口处因旧格式列宽限制、自动清洗修补规则、力场/单位转换或等价写法差异改写分子结构与物理参数。",
    },
    "C2": {
        "order": 2,
        "name_zh": "第二类 · 结构生成与能量打分阶段的分子构象或物理环境不一致",
        "name_en": "Category 2 · Conformation or physical-context mismatch across generation and scoring stages",
        "desc_zh": "前后计算步骤未锁定同一配体构象，或在传递分子时丢失形式电荷、自旋、金属辅因子、周期维数及热力学积分顺序。",
    },
    "C3": {
        "order": 3,
        "name_zh": "第三类 · 并行运行、历史数据残留与模拟启动顺序导致结果不可复现",
        "name_en": "Category 3 · Irreproducibility from parallel execution, state carryover, and initialization order",
        "desc_zh": "连续处理多样本残留前序数据、多线程读取顺序不固定、同批共用随机流、未清空局部变量或动力学启动步骤写反。",
    },
    "C4": {
        "order": 4,
        "name_zh": "第四类 · 低精度浮点数、底层编译器与数值边界引发的精度失真",
        "name_en": "Category 4 · Numerical distortion from low-precision floats, compiler lowering, and boundary math",
        "desc_zh": "极端数值或舍入误差处理不当、大能量基数超出单精度有效位数、图编译器合并步骤算错能量且导数为零，或 FP8 个别样本严重脱位。",
    },
    "C5": {
        "order": 5,
        "name_zh": "第五类 · 质量评估指标自身算错与公开评测基准存在数据错误",
        "name_en": "Category 5 · Formula defects in evaluation metrics and data errors in public benchmarks",
        "desc_zh": "评估脚本写错几何/静电公式（旋转角度即改变合格结论）、无参考检查漏检手性翻转、打分数组截断或公开基准自身含矛盾标签与错误受体。",
    },
    "C6": {
        "order": 6,
        "name_zh": "第六类 · 软件依赖版本锁死、正式发行版滞后与版本升级引入退化",
        "name_en": "Category 6 · Dependency version pinning, formal release lag, and version-upgrade regressions",
        "desc_zh": "上游虽已修复但下游环境锁定旧版依赖、PyPI/Conda 正式版长期落后于开发主分支、大版本升级丢掉精度保护，或公开报告缺陷长期未合入。",
    },
}

FAILURE_PATTERNS = {
    "M01": ("C1", "模式 1.1 · 文件格式列宽限制或非标准字段导致元素、电荷与成键被读错"),
    "M02": ("C1", "模式 1.2 · 结构标准化与蛋白修补工具在自动清理时生成非天然异构体"),
    "M03": ("C1", "模式 1.3 · 力场参数与物理单位在跨软件转换时丢失或换算错误"),
    "M04": ("C1", "模式 1.4 · 同一个手性分子换一种等价的字符串写法就得到不同特征与排名"),
    "M05": ("C2", "模式 2.1 · 结构生成与亲和力打分两个阶段使用了不同的配体构象"),
    "M06": ("C2", "模式 2.2 · 计算接口在传递分子时丢失净电荷、自旋状态、金属辅因子或周期边界设置"),
    "M07": ("C2", "模式 2.3 · 相对结合自由能计算中的手性原子配对错误与多阶段积分顺序打乱"),
    "M08": ("C3", "模式 3.1 · 连续处理多个分子或多帧结构时混入了前一个样本的数据"),
    "M09": ("C3", "模式 3.2 · 多线程读取顺序不固定或同批次分子共用随机数序列"),
    "M10": ("C3", "模式 3.3 · 底层局部变量未清空、显卡后台计算未等待完成或动力学启动步骤顺序写反"),
    "M11": ("C4", "模式 4.1 · 几何叠合、周期边界与自由能统计函数在极端数值或舍入误差下给出错误结果"),
    "M12": ("C4", "模式 4.2 · 体系总能量基数过大，超出了单精度浮点数的有效位数"),
    "M13": ("C4", "模式 4.3 · 深度学习编译器合并计算步骤时算错总能量，且因导数为零绕过受力检查"),
    "M14": ("C4", "模式 4.4 · 8 位低精度（FP8）推理整体中位数看似正常，但个别复合物严重偏离且不同显卡结果不一致"),
    "M15": ("C5", "模式 5.1 · 评估指标写错几何或物理公式，甚至旋转分子角度就会改变合格结论"),
    "M16": ("C5", "模式 5.2 · 无参考结构检查漏检手性翻转，或打分函数因数组截断、保底分给出虚假合格结果"),
    "M17": ("C5", "模式 5.3 · 模型自评高置信度掩盖错误结合，且公开基准数据集自身包含错误结构与矛盾标签"),
    "M18": ("C6", "模式 6.1 · 上游底层框架虽已修复，但下游软件锁定旧版依赖导致问题在生产环境中持续存在"),
    "M19": ("C6", "模式 6.2 · 包管理器正式发行版长期落后于开发主分支，或版本升级丢掉精度保护及公开缺陷长期未合入"),
}


# ------------------------------------------------------------------------------
# 1. Curated Flagship Cross-Stack Toolchain & Acceleration Seam Findings
# ------------------------------------------------------------------------------
CORE_CROSS_STACK = [
    # === P1: 原则一 · 跨软件信息无损 ===
    {
        "origin_id": "CS-P1-01",
        "principle": "P1",
        "severity": "CRITICAL",
        "tool": "OpenBabel → GNINA",
        "tested_version": "3.1.0–3.2.1 / 1.3.3",
        "stage_zh": "虚拟筛选与三维重打分",
        "trigger_zh": "默认社区管线 (公开暴露 92.9%)",
        "location": "PDBQT → OpenBabel SDF V2000 原子行第 48–51 列 → GNINA --score_only",
        "mechanism_summary": "OpenBabel 写出非标准 SDF V2000 原子价态覆盖标记，误导下游 GNINA 篡改氮/氧质子化与氢键状态",
        "quantitative_impact": "8 个 LIT-PCBA 湿实验靶标 (n=6,194)：TP53 Top-100 真活性药从 8 跌至 4，扩展 5 靶标 44.2% 打分离群、Top-50 重合度跌至 0.45；仅清零该 4 列即消除 77.5%–100% 离群并找回 ESR1 全部 12/12 真药",
        "upstream_status_zh": "OpenBabel 3.2.1 仍 100% 留存",
        "guard_or_fix": "改用 Meeko 原始模板还原 (25/25 无损)，或在交接处运行 sanitize_v2000_valence 清洗第 48–51 列",
        "evidence_path": "evidence/supplementary_w16_w18/w18_e1_5new_targets_results.json",
    },
    {
        "origin_id": "CS-P1-02",
        "principle": "P1",
        "severity": "CRITICAL",
        "tool": "AutoDock Vina / Uni-Dock (.pdbqt 大环交接)",
        "tested_version": "1.2.7 / 1.2.0",
        "stage_zh": "柔性大环分子对接",
        "trigger_zh": "有损 .pdbqt 拆环未做模板闭环核验",
        "location": "PDBQT CG0/G0 柔性拆环伪原子导出 → 无模板下游读取",
        "mechanism_summary": ".pdbqt 拆开大环后若未对照原始化学图核验闭环键长，断裂开链构象无报错直接进入榜首推荐",
        "quantitative_impact": "3HTB 抗结核药利福平 (Rifampicin) 25 元大环两端 C30···C58 被拉开至 18.94 Å 彻底断成开链却排第 1 名；Uni-Dock 1.2.0 6/6 大环未闭合 (>2.15 Å)",
        "upstream_status_zh": "Uni-Dock 1.2.0 已修复 −100 异常分，开环仍留存",
        "guard_or_fix": "强制与输入 SMILES 模板做重原子图同构及闭环键长 (≤1.85 Å) 校验",
        "evidence_path": "evidence/tables/table_04b_macrocycle_docking.csv",
    },
    {
        "origin_id": "CS-P1-03",
        "principle": "P1",
        "severity": "CRITICAL",
        "tool": "无 CONECT .pdb → RDKit / ProLIF / MDAnalysis",
        "tested_version": "2026.09.3 / 2.2.3 / 2.11.0",
        "stage_zh": "蛋白–配体相互作用指纹",
        "trigger_zh": "默认重原子 PDB 交接",
        "location": "无显式 CONECT 成键记录的对接导出 .pdb → 下游键级推断",
        "mechanism_summary": "老式 .pdb 缺失单双键与形式电荷列，下游按三维距离猜测杂化态导致氢键供体与立体双键大面积丢失",
        "quantitative_impact": "50 个药物中 18/50 化学身份被改写；25 个盲测配体 0/25 保住键级；ProLIF 在 11/11 个供体复合物上氢键供体 (HBDonor) 召回率跌至 0%",
        "upstream_status_zh": "格式固有缺陷，跨工具 100% 留存",
        "guard_or_fix": "禁用无键 .pdb 传配体；统一经 SDF V3000 或带模板赋键级后再计算相互作用指纹",
        "evidence_path": "evidence/tables/table_08c_w7_prolif_route_loss.csv",
    },
    {
        "origin_id": "CS-P1-04",
        "principle": "P1",
        "severity": "CRITICAL",
        "tool": "ParmEd (AMBER ff19SB → GROMACS .top)",
        "tested_version": "4.3.1",
        "stage_zh": "跨引擎力场拓扑移植",
        "trigger_zh": "默认 save('topol.top') 转换",
        "location": "ParmEd GROMACS 拓扑写出器通用 C-N-XC-C-N CMAP 键合并 (参见 Miletić et al. JCTC 2026)",
        "mechanism_summary": "将 AMBER ff19SB 针对不同氨基酸区分的 13–14 张残基专属二面角 CMAP 表静默压扁为同一张表",
        "quantitative_impact": "258/280 (92.1%) CMAP 项失真，单点偏差达 +16.14 kcal/mol；泛素 (1UBQ) 10.0 ns 显式水 MD 中 12/74 残基平均 |Δψ|>10°，折叠核心发夹弯 Gly10 翻转 119.4°",
        "upstream_status_zh": "ParmEd 4.3.1 默认仍留存",
        "guard_or_fix": "运行 audit_gromacs_topology_cmap 检测并恢复残基专属 CMAP 表，或改用 GROMACS 原生 amber19sb.ff",
        "evidence_path": "evidence/supplementary_w16_w18/e4a_1ubq_10ns_cmap.json",
    },
    {
        "origin_id": "CS-P1-05",
        "principle": "P1",
        "severity": "HIGH",
        "tool": "FairChem UMA / MACE-OMOL-0 / AIMNet2 (ASE 接口)",
        "tested_version": "UMA 1.x / OMOL 0.3.18 / AIMNet2 0.2.6",
        "stage_zh": "生理 pH 量子化学与机器学习势",
        "trigger_zh": "标准 ASE Atoms 接口默认调用 (公开暴露 64.4%)",
        "location": "ASE Atoms.get_initial_charges() → FAIRChemCalculator / MACECalculator info 字典",
        "mechanism_summary": "计算器默认忽略 ASE Atoms 自带形式电荷属性，未手写专用 info['charge']/['spin'] 时静默按 Q=0 单重态求解",
        "quantitative_impact": "50 个生理 pH 7.4 FDA 药物中 33/50 (66.0%) 带电药被强行归零，其中 24/50 (48.0%) 沦为物理不可能的奇数电子闭壳单重态；构象排序翻转",
        "upstream_status_zh": "最新发行版仍默认忽略 initial_charges",
        "guard_or_fix": "在计算器入口强制执行电荷显式传递与电子数–自旋多重度奇偶校验 (audit_charge_spin_parity)",
        "evidence_path": "evidence/tables/table_03e_uma_50drugs_charge_parity.csv",
    },
    {
        "origin_id": "CS-P1-06",
        "principle": "P1",
        "severity": "HIGH",
        "tool": "Chemprop",
        "tested_version": "2.3.1",
        "stage_zh": "图神经网络成药性 (ADMET) 预测",
        "trigger_zh": "默认原子特征化输入非规范化等价 SMILES",
        "location": "Chemprop v2 原子特征编码器直接编码 RDKit ChiralType (CW/CCW) 局部词法序标签",
        "mechanism_summary": "局部顺/逆时针标签依赖 SMILES 原子书写顺序而非三维绝对 R/S 构型，同分子换等价写法即改变输入张量",
        "quantitative_impact": "50 个手性药 × 5 种等价 SMILES (n=250)：132/250 (52.8%) 特征改变；25 药盲测 MolLogP Top-10 榜单仅 16% 一致；11/20 轴手性/阻转异构对坍缩为同一表示",
        "upstream_status_zh": "Chemprop 2.3.1 仍留存",
        "guard_or_fix": "推理与训练前强制执行 RDKit 规范异构 SMILES 标准化并显式注入绝对 CIP R/S 特征",
        "evidence_path": "evidence/tables/table_08a_w7_chemprop_v2_stereopairs.csv",
    },
    {
        "origin_id": "CS-P1-07",
        "principle": "P1",
        "severity": "HIGH",
        "tool": "RFdiffusion3 (AtomWorks PDB vs mmCIF)",
        "tested_version": "0.1.0",
        "stage_zh": "从头结合蛋白热区锚定设计",
        "trigger_zh": "同一 contig 字符串用于 PDB 与 mmCIF 格式",
        "location": "PDB auth_seq_id vs mmCIF label_seq_id 残基索引解析分叉",
        "mechanism_summary": "同一靶标结构传 .pdb 时按作者编号截取片段，传 .cif 时按连续 1-based label_seq_id 截取，无任何偏移提示",
        "quantitative_impact": "10/10 个含插入码或断号晶体靶标选中不同物理残基片段，结合热区空间质心偏移高达 17.57 Å",
        "upstream_status_zh": "0.1.0 仍留存",
        "guard_or_fix": "运行 audit_cif_vs_pdb_residue_indexing 统一显式映射 auth_seq_id 与序列比对校验",
        "evidence_path": "evidence/tables/table_09c_w8_foundry_rf3_contrasts.csv",
    },
    {
        "origin_id": "CS-P1-08",
        "principle": "P1",
        "severity": "CRITICAL",
        "tool": "LigandMPNN / BindCraft",
        "tested_version": "2025–2026 主分支",
        "stage_zh": "配体口袋序列逆折叠与结合剂筛选",
        "trigger_zh": "PDB 缺第 77–78 元素列或多链复合物默认链角色",
        "location": "LigandMPNN PDB 元素列过滤与链筛选；BindCraft 多链 A_B vs AB_C 接触统计",
        "mechanism_summary": "PDB 缺元素列或按蛋白链过滤时静默删光全部配体原子并对空口袋设计序列；多链靶标把靶标内部接触算成结合剂接触",
        "quantitative_impact": "LigandMPNN 10/10 -> 0/10 配体原子被静默擦除（口袋残基邻居从 52 跌至 31）；BindCraft 计入 766 对靶内接触而真实界面接触为 0",
        "upstream_status_zh": "上游默认仍留存",
        "guard_or_fix": "强制解析后断言非零配体原子数 (MetadataGuard) 并显式声明靶标链与设计链集合",
        "evidence_path": "evidence/tables/table_04c_pipeline_seams.csv",
    },
    {
        "origin_id": "CS-P1-09",
        "principle": "P1",
        "severity": "HIGH",
        "tool": "Boltz-2 / Chai-1 / Protenix (mmCIF 共价与长原子名导出)",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0",
        "stage_zh": "共价复合物结构导出与下游交接",
        "trigger_zh": "共价配体推理导出 mmCIF 或转定宽 PDB",
        "location": "_struct_conn 跨实体共价键序列化；Chai-1 4+ 字符原子名定宽 PDB 列移位；Protenix 非聚体数字 label_seq_id",
        "mechanism_summary": "Boltz-2 与 Chai-1 虽启用共价几何引导却不在导出 CIF 中写 _struct_conn 共价边；Chai-1 转 PDB 时超长配体原子名挤歪元素列",
        "quantitative_impact": "Boltz-2 / Chai-1 写出 0/30 显式跨链共价边；Protenix 静默忽略外来 bondedAtomPairs 格式；Chai-1 30/30 定宽 PDB 截断移位（直读 CIF 可恢复）",
        "upstream_status_zh": "各工具格式方言差异持续留存",
        "guard_or_fix": "直读 mmCIF 并运行 audit_covalent_cif_export 补齐标准 _struct_conn 共价记录",
        "evidence_path": "evidence/tables/table_11b_w9_covalent_drugs.csv",
    },
    {
        "origin_id": "CS-P1-10",
        "principle": "P1",
        "severity": "MEDIUM-HIGH",
        "tool": "OpenBabel (+0/-0 SMILES) & OpenFF NAGL / Dimorphite-DL",
        "tested_version": "OB 3.1.0–3.2.1 / NAGL 0.6.1.post3",
        "stage_zh": "质子化与部分电荷指派",
        "trigger_zh": "含显式 +0/-0 记号 SMILES 或跨工具 pH 7.4 质子化交接",
        "location": "OpenBabel SMILES [+0]/[-0] 形式电荷解析；OpenBabel vs Dimorphite-DL pH 7.4 状态及 NAGL 局部电荷离群",
        "mechanism_summary": "OpenBabel 将合法 [+0]/[-0] 顺符号方向误偏 ±1 形式电荷；不同预处理工具对同一药物赋予冲突的净电荷",
        "quantitative_impact": "显式 [+0]/[-0] 触发净电荷错移 ±1 e；50 药面板中两套 pH 7.4 工具净电荷不一致，直接改变下游静电打分",
        "upstream_status_zh": "OpenBabel 3.2.1 仍留存",
        "guard_or_fix": "统一使用规范化质子化清单并在跨阶段交接时锁定总形式电荷不变量",
        "evidence_path": "evidence/tables/table_03c_chem_50drugs_seams.csv",
    },

    # === P2: 原则二 · 生成与打分对齐 ===
    {
        "origin_id": "CS-P2-01",
        "principle": "P2",
        "severity": "CRITICAL",
        "tool": "Boltz-2 (结构生成 vs 亲和力重采样)",
        "tested_version": "2.2.1",
        "stage_zh": "全原子共折叠与结合亲和力预测",
        "trigger_zh": "开启 --use_potentials 联合预测亲和力 (公开未开引导暴露 89.7%)",
        "location": "Stage-1 扩散生成 (potentials 开启) → Stage-2 亲和力模块内部重采样 (硬编码关闭 potentials)",
        "mechanism_summary": "第一步生成并展示给用户的结构已修好全部手性，但第二步算亲和力时内部关掉物理势重采样，偷偷评估翻回镜像的错误构型 (参见 Wang et al. & Rowan 2026)",
        "quantitative_impact": "12 对同体系湿实验对映体 (n=120) 与 6 种共价药 (n=30)：第一步 0/120、0/30 翻转；第二步重新翻错 72/120 (60.0%) 对映体与 13/30 共价药，使默认优/劣映体同端点排序一致率仅为 pIC50 50.0% (6/12)、结合概率 41.7% (5/12)（锁定第一步构型后分别升至 75.0% [9/12] 与 66.7% [8/12]）",
        "upstream_status_zh": "Boltz-2 2.2.1 仍留存",
        "guard_or_fix": "运行 audit_stage1_stage2_consistency 锁死第一步已验证的三维配体构型送入亲和力评估",
        "evidence_path": "evidence/tables/table_09b_w8_cognate_eutomer_distomer.csv",
    },
    {
        "origin_id": "CS-P2-02",
        "principle": "P2",
        "severity": "CRITICAL",
        "tool": "Boltz-2 亲和力模块 & PoseBusters dock (金属/血红素酶)",
        "tested_version": "Boltz-2 2.2.1 / PoseBusters 0.7.0–0.7.1",
        "stage_zh": "金属酶与血红素靶标亲和力打分",
        "trigger_zh": "含催化金属/血红素靶标打分或输入漏放辅因子",
        "location": "Boltz-2 亲和力配对注意力掩码 (屏蔽非蛋白辅因子–配体直接对) + 无参考几何碰撞检查",
        "mechanism_summary": "亲和力头把全部直接辅因子–配体注意力权重置零；若输入漏放血红素，抑制剂塌入原辅因子空腔却因无蛋白碰撞而获高分",
        "quantitative_impact": "11/11 个金属/血红素蛋白平移辅因子 20 Å 后 22/22 个亲和力输出头数值逐位不变；CYP3A4 (PDB 3NXU，利托那韦) 漏放血红素时抑制剂 RMSD 由 2.24 Å 增至 6.56 Å（Δ=+4.33 Å），5/5 通过 PoseBusters dock 且预测亲和力虚高 2.97 倍",
        "upstream_status_zh": "Boltz-2 2.2.1 仍留存",
        "guard_or_fix": "推理前运行 3.8 μs 级靶标辅因子完备性与配对掩码非零校验 (audit_cofactor_and_affinity_mask)",
        "evidence_path": "evidence/tables/table_11c_w9_metalloprotein_audit.csv",
    },
    {
        "origin_id": "CS-P2-03",
        "principle": "P2",
        "severity": "CRITICAL",
        "tool": "PoseBusters & AlphaFold 3 官方立体评估器",
        "tested_version": "PoseBusters 0.7.0 & 0.7.1 (2026-12-28) / AF3 chirality.py",
        "stage_zh": "新药虚拟筛选与共折叠几何质检",
        "trigger_zh": "前瞻无共晶参考模式 (mol / dock，公开暴露 43.9%)",
        "location": "PoseBusters mol/dock 配置未核对输入 SMILES 立体构型；AF3 chirality.py 硬编码仅检 C/S 原子",
        "mechanism_summary": "有共晶标准答案的 redock 模式 100% 拦错手性，但真实筛新药的无参考模式只检键长键角与碰撞，不回查输入分子手性或手性磷中心",
        "quantitative_impact": "PoseBusters 0.7.0 放行 44/44 (mol) 与 16/42 (dock) 翻转异构体；最新 0.7.1 在 21 个未见翻转手性配体上 redock 拦截 21/21，但 mol 仍 21/21 (100%) 静默放行；AF3 漏检 5/5 手性磷抗病毒药 (索磷布韦/瑞德西韦) 与 2/2 E/Z 双键药",
        "upstream_status_zh": "PoseBusters 0.7.1 (2026-12-28 最新版) 范式边界 100% 留存",
        "guard_or_fix": "在前瞻质检后强制串联输入 SMILES ↔ 三维有向四面体体积 (含手性磷) 与双键顺反核验",
        "evidence_path": "evidence/supplementary_w16_w18/e5_posebusters_0_7_1_live.json",
    },
    {
        "origin_id": "CS-P2-04",
        "principle": "P2",
        "severity": "HIGH",
        "tool": "Boltz-2 / Chai-1 / Protenix & ipSAE",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0 / ipSAE v4",
        "stage_zh": "抗体–抗原与蛋白结合剂特异性初筛",
        "trigger_zh": "使用全局 ipTM ≥ 0.70 筛查结合特异性，或含修饰残基调原始 ipSAE",
        "location": "全局界面置信度 ipTM 自洽性偏差；原始 ipSAE 压缩修饰残基 token 导致 PAE 矩阵错位 160 行",
        "mechanism_summary": "高 ipTM 仅反映假想贴合界面的内部几何自洽而非真实生物结合；原始 ipSAE 脚本遇多原子修饰残基时错切 PAE 矩阵",
        "quantitative_impact": "20 对非同源交叉错配抗体–抗原假诱饵中 12/20 (60.0%) 通过 ipTM ≥ 0.70；原始 ipSAE 错改 23,387/23,736 个 PAE 单元；修复对齐并改用局部高置信接触 ipSAE ≥ 0.60 后假诱饵误放行压低 12 倍至 5.0% (1/20)",
        "upstream_status_zh": "ipTM 误用普遍存在；ipSAE 错位待上游合并",
        "guard_or_fix": "蛋白/抗体初筛改用修复 token 对齐后的局部接触指标 ipSAE ≥ 0.60 并附阴性诱饵对照",
        "evidence_path": "evidence/tables/table_12b_w11_abag_decoy_calibration.csv",
    },
    {
        "origin_id": "CS-P2-05",
        "principle": "P2",
        "severity": "HIGH",
        "tool": "Boltz-2 / Chai-1 / Protenix (临床激酶耐药突变)",
        "tested_version": "2.2.1 / 0.6.1 / 2.0.0",
        "stage_zh": "肿瘤耐药突变二代抑制剂选型",
        "trigger_zh": "直接用共折叠置信度或经验亲和力头排定野生型/突变体耐药药序",
        "location": "缺乏共价成键反应自由能与热力学溶剂重组建模的经验亲和力头",
        "mechanism_summary": "模型能顺畅排开突变侧链给出 pLDDT > 98 零碰撞漂亮结构（并非死背野生型坐标），但打分头无法反映共价失活与耐药热力学悬崖",
        "quantitative_impact": "8 对临床激酶耐药突变 (120 个预测主构象 <2.2 Å 硬碰撞为 0/120)：BTK C481S 将已耐药失效的一代药依鲁替尼排在有效二代药匹妥布替尼前约 10 倍 (与湿实验颠倒 21×)；KRAS Y96D 药序颠倒；MET D1228V 漏检 >2,500× 耐药断崖",
        "upstream_status_zh": "现行共折叠打分范式固有能力边界",
        "guard_or_fix": "禁止单靠共折叠分签发耐药突变选型，须移交显式水炼金术自由能 (RBFE) 或量子力学共价反应能验证",
        "evidence_path": "evidence/tables/table_11a_w9_clinical_resistance.csv",
    },
    {
        "origin_id": "CS-P2-06",
        "principle": "P2",
        "severity": "HIGH",
        "tool": "OpenFE / Lomap 2D 原子映射与直接协议调用",
        "tested_version": "OpenFE 1.13.2",
        "stage_zh": "相对结合自由能微扰 (RBFE) 准备",
        "trigger_zh": "直接调用底层协议跳过 RBFE 规划器，或近似平面氮/2D 映射手性翻转",
        "location": "直接协议层净电荷变迁未自动补齐反离子；p38 / TNKS2 配体对映射立体中心标签反转",
        "mechanism_summary": "高层 RBFE 规划器能 10/10 自动中和净电荷变化，但底层协议直接调用保留未补偿带电端点；部分 2D 映射在 λ=0 端翻转手性参考",
        "quantitative_impact": "10/10 对直接协议调用保留 ±1 e 未补偿净电荷变迁；p38 选定映射反转 λ=0 手性中心",
        "upstream_status_zh": "1.13.2 协议层与规划器层契约差异仍留存",
        "guard_or_fix": "强制经高层电中性规划器生成网络并在混合拓扑构建后核验两端三维绝对手性",
        "evidence_path": "evidence/tables/table_04f_openfe_audit.csv",
    },

    # === P3: 原则三 · 并行与初态独立 ===
    {
        "origin_id": "CS-P3-01",
        "principle": "P3",
        "severity": "CRITICAL",
        "tool": "Uni-Dock",
        "tested_version": "1.2.0",
        "stage_zh": "GPU 超大规模虚拟筛选",
        "trigger_zh": "默认多线程解析 (OMP_NUM_THREADS=6，公开暴露 100.0%)",
        "location": "OpenMP 并发解析配体入队注释掉稳定排序，随机抢占 GPU 搜索种子槽位；且不同串行 batch size 改变内部截断",
        "mechanism_summary": "同命令同输入重跑时谁先抢到 CPU 线程谁先领随机种子，导致对接姿态与前排命中名单大幅洗牌",
        "quantitative_impact": "3HTB 7,168 对重复运行仅 5.0% (361/7,168) 姿态一致，49.3% 偏移 >2 Å；全部 8 个 LIT-PCBA 湿实验靶标同命令重跑 Top-25 名单重合度跌至 0.39–0.74（W8 t6_b64 五次重跑两两中位数 0.39–0.67，W18 四次重跑两两均值 0.51–0.74；MAPK1 EF1% 从 1.48 跌至 0，MTORC1 Top-25 真药在 batch-64 下波动 1–4 个、batch-256 下波动 0–3 个）",
        "upstream_status_zh": "Uni-Dock 1.2.0 最新版仍默认并发无序入队",
        "guard_or_fix": "锁定 OMP_NUM_THREADS=1 + SHA-256 排序输入清单 + 固定 batch=64：8/8 个 LIT-PCBA 靶标恢复 100% 逐位复现；独立 PDB 3HTB batch-64 吞吐证书（CERT-UNIDOCK-OMP1-4XMPS）下叠加单卡 4×NVIDIA MPS 多进程可提速 2.66×、省电 57.6%",
        "evidence_path": "evidence/supplementary_w16_w18/w18_e1_5new_targets_results.json",
    },
    {
        "origin_id": "CS-P3-02",
        "principle": "P3",
        "severity": "CRITICAL",
        "tool": "Boltz-2 / RoseTTAFold-3 / Protenix / BoltzGen",
        "tested_version": "Boltz-2 2.2.1 / RF3 2026 / Protenix 2.0.0 / BoltzGen 0.3.2",
        "stage_zh": "批量三维共折叠与生成设计",
        "trigger_zh": "同目录多分子批处理或默认非确定性重跑",
        "location": "同批次样本共享连续推进的全局 PRNG 随机流；BoltzGen CIF/CSV 样本索引与 B-factor 错位",
        "mechanism_summary": "固定同一个 --seed 时，分子预测出的三维结合位置取决于它在输入文件夹里排第几位；BoltzGen 多候选汇总表与 CIF 错配",
        "quantitative_impact": "Boltz-2 6 药同批：排第 1 的瑞德西韦 0.00 Å 不变，排第 3 的丙肝药索磷布韦直接跳偏 10.39 Å (质心移 9.18 Å)，布洛芬/奥司他韦移 >5 Å；RF3 仅将名单倒序即致 29/30 配体移 >2 Å、5/6 靶标榜首换人；Protenix 默认重跑翻转 12/435 对 ipTM；BoltzGen 105/800 索引错配",
        "upstream_status_zh": "各引擎默认批处理仍共享随机流",
        "guard_or_fix": "按单分子规范化哈希派生独立随机种子 (per-input PRNG isolation) 并校验输出 CIF-CSV 哈希绑定",
        "evidence_path": "evidence/tables/table_03b_cofold_batch_rng.csv",
    },
    {
        "origin_id": "CS-P3-03",
        "principle": "P3",
        "severity": "CRITICAL",
        "tool": "AmberTools parmchk2",
        "tested_version": "24.8 & 26.0.0 (最新 HEAD)",
        "stage_zh": "小分子力场补参 (GAFF2)",
        "trigger_zh": "CLI 传官方宣称等价的 -s gaff2 字符串 (公开暴露 60.0%)",
        "location": "src/antechamber/parmchk2.c:5522,5742–5755 未初始化栈数组 lowerstr[2048] 漏写 '\\0' + glibc _dl_runtime_resolve_xsavec xmm4 残渣",
        "mechanism_summary": "Linux x86_64 栈 ASLR 4 个 16 字节对齐类中精确有 1/4 命中 addr%64==0x20 处动态链接器残留的 \"early_init\"，把 \"gaff2\" 拼成 \"gaff2_init\" 匹配失败并静默退回第一代 GAFF1",
        "quantitative_impact": "74 个可区分 FDA 药重复 2,368 次：582/2,368 (24.58%，吻合理论 1/4=25.00%) 静默退回 GAFF1；55/74 能量跳变 >1 kcal/mol（西罗莫司 −50.14 kcal/mol），69/1,200 对构象序翻转；另传 -p 时跳过 gaff_set=2 致经验角外推锁死 GAFF1（见 NC-09）",
        "upstream_status_zh": "AmberTools 24.8 / 26.0.0 / AmberClassic HEAD 均未修复",
        "guard_or_fix": "仅传数字参数 parmchk2 -s 2 且不附带指向标准库的 -p 标志 (640/640 次 100% 稳定，audit_parmchk2_cli_flags)",
        "evidence_path": "dossiers/W10_parmchk2_c_forensics.md",
    },
    {
        "origin_id": "CS-P3-04",
        "principle": "P3",
        "severity": "HIGH",
        "tool": "GROMACS (内置 HMR + gen-vel & 自动 -tunepme)",
        "tested_version": "2026.4",
        "stage_zh": "显式水分子动力学启动与多副本并发",
        "trigger_zh": "mdp 同时开 mass-repartition-factor=3 与 gen-vel=yes；或同卡并发未加 -notunepme (暴露 95.0%)",
        "location": "GROMACS 预处理先按轻氢质量抽样 300 K 麦克斯韦初速度再将氢质量乘 3；并发负载干扰 PME 自动调优网格",
        "mechanism_summary": "速度抽样与氢质量重分配顺序颠倒使起步瞬间动能翻倍飙至 ~618 K（2 ps 内被控温器压回 300 K 掩盖痕迹）；同卡并发将相同体系分裂成 4 套不同静电网格",
        "quantitative_impact": "12/12 条内置 HMR 轨迹以 615–628 K 热冲击起步；154,599 原子 PKM2 显式水 MD (经 pbc nojump 消除二聚体跨盒幻觉核实) 中 p027 峰值 RMSD 升至 5.79 vs 4.63 Å，晶体口袋真药 p043 末端天然接触保留率从 74.4% 降至 64.7%；并发 -tunepme 分裂出 4 套 PME 网格",
        "upstream_status_zh": "GROMACS 2026.4 仍留存",
        "guard_or_fix": "运行 audit_gromacs_mdp_hmr：先离线完成拓扑氢质量重分配再按 300 K 赋初速，生产运行显式加 -notunepme 配 4×MPS (快 1.68×)",
        "evidence_path": "evidence/supplementary_w16_w18/e4b_p043_2_5ns.json",
    },
    {
        "origin_id": "CS-P3-05",
        "principle": "P3",
        "severity": "CRITICAL",
        "tool": "AIMNet2ASE & GPU4PySCF & cuEquivariance",
        "tested_version": "AIMNet2 0.2.6 / GPU4PySCF 1.9.4 / cuEq 0.14.1",
        "stage_zh": "高通量机器学习势、DFT 梯度与等变反向传播",
        "trigger_zh": "循环复用同一计算器对象、SCF 后切非阻塞 CUDA 流算梯度、或序列跨 L=100→101",
        "location": "AIMNet2ASE 实例缓存残留前分子电荷；GPU4PySCF 非阻塞流缓冲区未同步；cuEq L>100 切非确定性原子归约内核",
        "mechanism_summary": "计算器复用把首个带电药净电荷永久留在后续中性药上；DFT 收敛后首次非阻塞流梯度读到未同步显存垃圾却正常返回；序列补 1 个 mask token 即切入非确定性反向内核",
        "quantitative_impact": "AIMNet2 复用污染 38/38 (100%) 后续药物电荷；GPU4PySCF 非阻塞流梯度在 T4/A100/L4/Blackwell 四代显卡上偏离 1.76×10³ 至 1.06×10⁸ Eh/Bohr (A100 4/4 全静默无异常)；cuEq L=100→101 在多卡 29–30/30 次反向 dBias 非确定漂移",
        "upstream_status_zh": "现行发行版均留存",
        "guard_or_fix": "逐分子重置/新建计算器状态 (audit_mlip_calculator_state)；GPU4PySCF 锁定默认同步流 (0/104 构象翻转)；训练跨长度分派做确定性校验",
        "evidence_path": "evidence/tables/table_15d_w15_openmm_and_qm_crosshw.csv",
    },

    # === P4: 原则四 · 数值精度够分辨 ===
    {
        "origin_id": "CS-P4-01",
        "principle": "P4",
        "severity": "CRITICAL",
        "tool": "MACE-OFF23 & MACE-OMOL-0 (显式水合体系 FP32 / BF16)",
        "tested_version": "0.3.17 & 0.3.18",
        "stage_zh": "显式水分子包裹药物机器学习势计算与 NVE 动力学",
        "trigger_zh": "开启 FP32 或 BF16 加速计算百原子以上全电子水合体系",
        "location": "全电子自由原子基准能 E0 (~1.2×10^7 kcal/mol @ ~960 原子) 与微小相互作用能在窄浮点尾数中直接相加",
        "mechanism_summary": "千万级总基准能吃光 FP32 23 位尾数，使相邻可表示浮点数间隔 (1 ULP) 放大至 1.4413 kcal/mol，抹平真实化学能量变化；内层降 BF16 更在安全原子上限内累积放大误差",
        "quantitative_impact": "300 水分子包裹药物 480/480 步 NVE 势能被死锁在 1.4413 kcal/mol 台阶上跳变 (水合簇 MAE 6.23–10.89 kcal/mol，39/40 超标)；6 未见药 480 点盲测证实全前向 0.5 ULP 判据假安全率为 36.5% (114/312，对比纯截断 0/312)；MACE 0.3.18 在 A100 2,199 原子仍越界 17.3 kcal/mol",
        "upstream_status_zh": "MACE 0.3.18 局部缓解但大体系仍越界；AIMNet2 原生 FP64 读出无此问题",
        "guard_or_fix": "守住“内层 ≥ FP32 + 从未窄化原始权重读取 FP64-E0 与节点项在末端 FP64 拆分相加”：四代显卡 47–2,199 原子 0 超标，且比纯 FP64 快 5.90×–23.62×",
        "evidence_path": "evidence/tables/table_14a_w13_prospective_ncrit.csv",
    },
    {
        "origin_id": "CS-P4-02",
        "principle": "P4",
        "severity": "HIGH",
        "tool": "PyTorch Inductor / Triton 单槽图归约",
        "tested_version": "PyTorch 2.11.0 / Triton 3.6.0 (已在 2.14.1 / 3.8.0 修复)",
        "stage_zh": "图神经网络编译加速算子",
        "trigger_zh": "torch.compile 编译变长分子图单输出槽 scatter_add_ / index_add_ / scatter_reduce_",
        "location": "Triton 自动分块 (XBLOCK=128 或 256) 单槽归约核漏生成尾部边界掩码 xmask (关联 AlignGuard & pytorch#178871)",
        "mechanism_summary": "把线程块尾部未掩码悬空槽位残值加进分子总能量导致主客体无穷远能量不抵消；但悬空残值对原子坐标导数为零，反向受力误差精确为 0.0，完全绕过力场梯度单测",
        "quantitative_impact": "20 对主客体长度中 8–13/20 对能量不抵消，而最大力梯度误差精确 = 0.0；T4/Blackwell (128,128,128)、L4 (128,256,128) 与 A100 (128,256,256) 自动挑选块宽不同导致跨显卡污染不同分子子集",
        "upstream_status_zh": "PyTorch 2.14.1 已修复；锁定旧版容器镜像仍受影响",
        "guard_or_fix": "升级至 PyTorch ≥ 2.14.1，或在旧版容器中启用双槽归约隔离守卫 (guarded_single_graph_scatter_sum，60/60 残差归零)",
        "evidence_path": "evidence/tables/table_15a_w15_inductor_crosshw.csv",
    },
    {
        "origin_id": "CS-P4-03",
        "principle": "P4",
        "severity": "CRITICAL",
        "tool": "Boltz-2 / BoltzGen / RF3 (多链 FP8 / BF16 低精度扩散)",
        "tested_version": "Boltz-2 2.2.1 / BoltzGen 0.3.2",
        "stage_zh": "多链蛋白–蛋白与治疗性抗体–抗原低精度加速预测",
        "trigger_zh": "开启 FP8 或 BF16-medium 量化扩散加速",
        "location": "低精度扩散去噪轨迹分叉 + 跨显卡原生 FP8 算子非互换 + 无参考代理指标失灵 (参见 Ma & Cao 2026, Pazienza 2026)",
        "mechanism_summary": "全测试集中位数几乎不变，但个别关键抗体复合物发生界面彻底滑脱且自评 pLDDT 仍超 85；两代原生 FP8 显卡崩塌样本不重合，任何无参考内部指标抓全崩塌均付出近半误报",
        "quantitative_impact": "15 个多链复合物中位 |ΔDockQ| 仅 0.012，但组织因子–抗体 1AHW 在 FP8 下首选构象相对 FP32 偏移 41.83 Å DockQ LRMSD、天然接触从 64/73 归零至 0/73 且仍报 pLDDT=85.6（配对 sample 1 抗原对齐 Fab Cα 质心滑脱 64.33 Å、pLDDT=85.4）；Ada L4 与 Blackwell 原生 FP8 跨卡翻转 9–10/15 个榜首且 1WEJ 仅在 L4 崩塌；270 样本回放中抓全 11/11 崩塌至少误报 43.6% (113/259)；BoltzGen 低精度静默替换 2–5/36 残基",
        "upstream_status_zh": "硬件与低精度量化固有边界 (不可仅靠无参考指标兜底)",
        "guard_or_fix": "涉及关键表位决策的多链预测保持 FP32 主干 (跨四代显卡 0/75 榜首翻转) 或必须以 FP32 锚定抽检，不单独签发无参考 FP8 结果",
        "evidence_path": "evidence/tables/table_15e_w15_boltz2_crossgpu_and_fp8.csv",
    },
    {
        "origin_id": "CS-P4-04",
        "principle": "P4",
        "severity": "HIGH",
        "tool": "OpenMM (纯单精度 single 积分 vs mixed / double)",
        "tested_version": "8.4",
        "stage_zh": "经典分子动力学长时积分",
        "trigger_zh": "在 GPU 上选择纯 single 精度而非 mixed 混合精度",
        "location": "坐标与速度累加器使用 FP32 单精度导致长时积分舍入漂移",
        "mechanism_summary": "纯 FP32 积分速度虽快但能量漂移比混合精度高出两个数量级；且不同显卡双精度硬件配比 (A100 1:2 vs 工作站卡 1:64) 剧烈改变 double 与 mixed 的速度比",
        "quantitative_impact": "泛素 NVE 在四代显卡上纯 FP32 漂移高达 ~2,131–2,166 kJ/(mol·ns)，而 OpenMM 原生 mixed 精度将漂移压低 126× 至 2.66–24.98 kJ/(mol·ns) 并保留 88%–98% 速度；A100 纯 double 达 181.6 ns/day (比 Blackwell 快 5.5×)",
        "upstream_status_zh": "OpenMM 原生已提供 mixed 正面方案，需防脚本误配 single",
        "guard_or_fix": "1:32/1:64 显卡强制选 mixed 精度；A100 (1:2 FP64) 高精度基准可直接选用 double",
        "evidence_path": "evidence/tables/table_15d_w15_openmm_and_qm_crosshw.csv",
    },

    # === B0: 底座附录 · 公开评测基准与数据卫生 ===
    {
        "origin_id": "CS-B0-01",
        "principle": "B0",
        "severity": "CRITICAL",
        "tool": "OpenFE IndustryBenchmarks2024 (凝血酶 Thrombin 受体)",
        "tested_version": "2024–2026 公开基准库",
        "stage_zh": "15 药企联合相对结合自由能评测基准",
        "trigger_zh": "直接使用已发表基准库内置预处理 thrombin 受体 PDB",
        "location": "轻链 N 端残基插入码顺序倒置 (1C-1B-1A-1 颠倒了晶体 2ZFF 真实拓扑顺序)",
        "mechanism_summary": "倒序残基让拓扑构建器硬连出 5 根 4.99–7.06 Å 畸形跨距肽键；36,554 原子显式水 500 ps MD 中水热涨落将总势能完全掩盖，但二硫键锚定残基已被撕离原位",
        "quantitative_impact": "影响 11 个配体 / 14 条自由能微扰边，初始能量尖峰 +746,506 kJ/mol；500 ps 显式水 MD 总势能与正常结构重叠 (−572,939 vs −572,929 kJ/mol)，但二硫键锚定的 CYS L1 Cα 被撕开 4.95 Å（按 2ZFF 修好顺序后仅 0.56 Å）",
        "upstream_status_zh": "已发表静态基准文件仍留存",
        "guard_or_fix": "入库前扫描受体相邻肽键 C–N 几何长度 (>2.0 Å 即报警) 并按原始晶体 2ZFF 恢复残基顺序",
        "evidence_path": "evidence/supplementary_w16_w18/w18_e4c_thrombin_openmm_500ps.json",
    },
    {
        "origin_id": "CS-B0-02",
        "principle": "B0",
        "severity": "HIGH",
        "tool": "LIT-PCBA 全库 15 靶标公开筛选基准",
        "tested_version": "2,808,770 条全量公开版",
        "stage_zh": "虚拟筛选与机器学习重打分评测基准",
        "trigger_zh": "直接使用原始 active/inactive SMILES 文件训练或评测富集率",
        "location": "同一靶标内完全相同的规范异构 SMILES 同时出现在 actives.smi 与 inactives.smi，及 SID 多重重复权重",
        "mechanism_summary": "除前人已报告的跨划分相似分子问题 (SieveStack 2025, MolSCISSOR 2026) 外，同一靶标内存在同分子正负标签直接自相矛盾",
        "quantitative_impact": "全库检出 92 个同靶标同规范异构 SMILES 正负标签直接冲突分子（如 ESR1_ago 仅有的 13 个活性药中就有 6 个自相矛盾，占 46.2%）；是否按规范图去重直接改变 TP53 早期富集分母与得分",
        "upstream_status_zh": "原始静态基准文件仍留存",
        "guard_or_fix": "评测前按规范异构 InChIKey / SMILES 执行同靶标去重与冲突标签隔离",
        "evidence_path": "evidence/tables/table_10c_w10_litpcba_15targets_hygiene.csv",
    },
    {
        "origin_id": "CS-B0-03",
        "principle": "B0",
        "severity": "HIGH",
        "tool": "CycPeptMPDB-4D 三维环肽构象渗透率库",
        "tested_version": "5,160 条 / 103.2 万帧",
        "stage_zh": "大环多肽三维构象与膜渗透率建模基准",
        "trigger_zh": "联合使用 CSV 序列/2D 标签与配套 3D PDB 构象集",
        "location": "HELM/CSV 化学序列定义 (2-萘基丙氨酸 2-Nal) 与生成 3D PDB 坐标 (接成 1-萘基丙氨酸 1-Nal) 位置异构错配",
        "mechanism_summary": "分子式完全一致故逃过常规分子量与原子计数质检，但三维芳环连接位点与二维标签不是同一个异构体（注：703.5 万次手性中心核查为 0 翻转）",
        "quantitative_impact": "100 / 5,160 条记录存在 2-Nal ↔ 1-Nal 区域异构错接，另含 3 条氢数偏差、20 组重复冲突与 215 条 −10.0 截尾值",
        "upstream_status_zh": "与 2026 社区 2D 勘误互补，3D 构象集需按图同构过滤",
        "guard_or_fix": "加载 3D 环肽前执行 CSV 重建分子图与 3D 连接图的重原子严格图同构校验",
        "evidence_path": "evidence/tables/table_04g_cycpeptmpdb4d_errata.csv",
    },
]


# ------------------------------------------------------------------------------
# 2. Deterministic Classifier for Native-Core CSV Rows (NC-01..NC-132+, etc.)
# ------------------------------------------------------------------------------
EXPLICIT_NC_PRINCIPLE = {
    # Round 1 explicit overrides
    "NC-01": "P3",  # grompp -t order before calcPosresCom / deformInitFlow / NVE buffer
    "NC-02": "P1",  # RDKit PDBParser missing minus sign in cols 79-80 formal charge
    "NC-03": "P1",  # RDKit PDBConformerLine missing altloc filter in MODEL 2+
    "NC-04": "P3",  # Vina/Uni-Dock unzeroed minus_forces[G0..G3] + CG3 radius LUT
    "NC-05": "P4",  # MDTraj neighborlist periodicBoxVectors[1][0] vs [1][1] box geometry math
    "NC-06": "P1",  # MDAnalysis TPR XDR cursor desync scrambling 100% coordinates
    "NC-07": "P3",  # OpenMM amber_file_parser [[]]*N list aliasing locking wrong HAngles
    "NC-08": "P4",  # OpenMM MonteCarloMembraneBarostat missing Hastings Jacobian kT ln(A'/A)
    "NC-09": "P1",  # openmmforcefields x parmchk2 -p skipping gaff_set=2 -> GAFF1 fallback
    "NC-10": "P1",  # cpptraj .gro box diagonal-first copied linearly into row-major ucell
    "NC-11": "P1",  # cpptraj OpenMM DCD misread as CHARMM shape matrix
    "NC-12": "P4",  # AmberTools respgen (int) dcharge 0.99->0 float truncation
    "NC-13": "P1",  # ParmEd CHARMM->GROMACS negative epsilon -> Potential=nan
    "NC-14": "P1",  # OpenBabel WriteV3000 writes V2000 CFG=6 wiping stereocenters
    "NC-15": "P3",  # Packmol Fortran OOB xcart(0) collapsing 602 protein atoms
    "NC-16": "P1",  # Reduce Hg->H, CA10->Ca, HETATM occ=0.00
    "NC-17": "P3",  # tleap saveMol2 4-char residue stack overflow leaking 40 stack bytes
    "NC-18": "P1",  # tleap saveMol2 sTypeAt[1]='\0' truncating Cl->C, Br->B
    "NC-19": "P1",  # antechamber -fi ccif resetting usercharge=0 clobbering -nc
    "NC-20": "P1",  # antechamber -fi sdf ignoring M CHG lines
    "NC-21": "P2",  # GNINA AddAtomConstraint(latom_index+1) off-by-one covalent anchor
    "NC-22": "P2",  # GNINA string_to_smina_type Si/CL/BR -> GenericMetal fake H-bond donor
    "NC-23": "P1",  # OpenBabel mmcifformat merging NMR models & stripping altloc/charge
    "NC-24": "P4",  # MDTraj & MDAnalysis xdrfile.c NaN->INT_MIN int32 delta overflow
    "NC-25": "P1",  # Gemmi to_pdb strict_altloc deleting SSBOND
    "NC-26": "P1",  # OpenMM GromacsTopFile comb-rule=1 omitting fudgeLJ on C6
    "NC-27": "P1",  # cpptraj Parm_Gromacs inline ';' comment setting Mass=0
    "NC-28": "P1",  # OpenBabel PDBQT substr(64,6) chopping '-' sign & MOL2 int cast
    "NC-29": "P4",  # MDAnalysis & Biotite unreduced triclinic MIC distance error
    "NC-30": "P2",  # AmberTools sqm xmin printing 'geometry converged !' on maxcyc
    "NC-31": "P3",  # antechamber gcrt.c missing-NUL stack buffer + parmcal 1-char truncation
    "SEC-01": "P3", # GROMACS nnpotforceprovider pairlist before centerAtomPositions
    "SEC-02": "P3", # PySCF MAX_THREADS=256 OOB stack write at OMP=257
    "SEC-03": "P4", # Packmol outside box midpoint formula & f8.3 overflow
    # Round 2 key overrides
    "NC-32": "P2", "NC-33": "P2", "NC-34": "P1", "NC-35": "P2", "NC-36": "P1",
    "NC-37": "P2", "NC-38": "P2", "NC-39": "P3", "NC-40": "P1",
    "NC-41": "P3", "NC-42": "P1", "NC-43": "P2", "NC-44": "P3", "NC-45": "P1",
    "NC-46": "P1", "NC-47": "P1", "NC-48": "P1",
    "NC-49": "P1", "NC-50": "P2", "NC-51": "P1", "NC-52": "P2", "NC-53": "P1",
    "NC-54": "P1", "NC-55": "P2", "NC-56": "P3", "NC-57": "P1", "NC-58": "P4",
    "NC-59": "P1", "NC-60": "P2", "NC-61": "P3", "NC-62": "P3", "NC-63": "P1", "NC-64": "P2",
    "NC-65": "P1", "NC-66": "P1", "NC-67": "P3", "NC-68": "P1", "NC-69": "P2", "NC-70": "P1",
    "NC-71": "P4", "NC-72": "P4", "NC-73": "P2", "NC-74": "P1", "NC-75": "P2",
    "NC-76": "P3", "NC-77": "P4", "NC-78": "P1", "NC-79": "P1", "NC-80": "P3",
    "NC-81": "P2", "NC-82": "P4", "NC-83": "P3", "NC-84": "P1", "NC-85": "P1",
    "NC-86": "P1", "NC-87": "P3", "NC-88": "P1", "NC-89": "P2",
    "NC-90": "P2", "NC-91": "P2", "NC-92": "P2", "NC-93": "P2", "NC-94": "P3",
    "NC-95": "P1", "NC-96": "P3", "NC-97": "P4",
    "NC-98": "P3", "NC-99": "P1", "NC-100": "P1", "NC-101": "P1", "NC-102": "P1",
    "NC-103": "P1", "NC-104": "P3", "NC-105": "P4", "NC-106": "P3", "NC-107": "P4", "NC-108": "P3",
    "NC-109": "P3", "NC-110": "P4",
    "NC-111": "P2", "NC-112": "P2", "NC-113": "P2", "NC-114": "P4", "NC-115": "P3",
    "NC-116": "P3", "NC-117": "P2", "NC-118": "P4", "NC-119": "P2", "NC-120": "P2",
    "NC-121": "P1", "NC-122": "P1", "NC-123": "P3", "NC-124": "P4", "NC-125": "P4", "NC-126": "P1",
    "NC-127": "P2", "NC-128": "P4", "NC-129": "P3", "NC-130": "P1", "NC-131": "P3", "NC-132": "P2",
    "INST-01": "P1", "INST-02": "P3", "INST-03": "P1", "INST-04": "P1", "INST-05": "P3",
    "ISS-01": "P1", "ISS-02": "P4", "ISS-03": "P1",
    # Round 3 explicit overrides (NC-133..NC-228, ISS-04..ISS-13, INST-06..INST-09)
    # Prep & Core Structure Libraries (NC-133..NC-164)
    "NC-133": "P1", "NC-134": "P3", "NC-135": "P1", "NC-136": "P1", "NC-137": "P1", "NC-138": "P1",
    "NC-139": "P4", "NC-140": "P4", "NC-141": "P4", "NC-142": "P4", "NC-143": "P4", "NC-144": "P4",
    "NC-145": "P4", "NC-146": "P1", "NC-147": "P1",
    "NC-148": "P1", "NC-149": "P1", "NC-150": "P4", "NC-151": "P1", "NC-152": "P3", "NC-153": "P1",
    "NC-154": "P1", "NC-155": "P1", "NC-156": "P3", "NC-157": "P1",
    "NC-158": "P1", "NC-159": "P1", "NC-160": "P2", "NC-161": "P4", "NC-162": "P1", "NC-163": "P1",
    "NC-164": "P3",
    # Referees & Free-Energy Estimators (NC-165..NC-179)
    "NC-165": "P2", "NC-166": "P2", "NC-167": "P2", "NC-168": "P3", "NC-169": "P2", "NC-170": "P3",
    "NC-171": "P3", "NC-172": "P4", "NC-173": "P2", "NC-174": "P3", "NC-175": "P4", "NC-176": "P3",
    "NC-177": "P1", "NC-178": "P3", "NC-179": "P3",
    # Enhanced Sampling & Semi-Empirical QM (NC-180..NC-196)
    "NC-180": "P4", "NC-181": "P4", "NC-182": "P4", "NC-183": "P4", "NC-184": "P4", "NC-185": "P4",
    "NC-186": "P4",
    "NC-187": "P3", "NC-188": "P4", "NC-189": "P2", "NC-190": "P3", "NC-191": "P4", "NC-192": "P4",
    "NC-193": "P3", "NC-194": "P3", "NC-195": "P2", "NC-196": "P1",
    # pKa / QM Opt / Neural Charges / 2025-2026 Flagships (NC-197..NC-228)
    "NC-197": "P3", "NC-198": "P1", "NC-199": "P1", "NC-200": "P1", "NC-201": "P1",
    "NC-202": "P1", "NC-203": "P4", "NC-204": "P4", "NC-205": "P1",
    "NC-206": "P1", "NC-207": "P1",
    "NC-208": "P4", "NC-209": "P1", "NC-210": "P1", "NC-211": "P1",
    "NC-212": "P2", "NC-213": "P2",
    "NC-214": "P2", "NC-215": "P2", "NC-216": "P1", "NC-217": "P2", "NC-218": "P2", "NC-219": "P2",
    "NC-220": "P2",
    "NC-221": "P1", "NC-222": "P2", "NC-223": "P1", "NC-224": "P1",
    "NC-225": "P1", "NC-226": "P1", "NC-227": "P1", "NC-228": "P1",
    # Round 3 Open Upstream Issues & Installed-Fixed Controls
    "ISS-04": "P4", "ISS-05": "P1", "ISS-06": "P3", "ISS-07": "P2", "ISS-08": "P2",
    "ISS-09": "P1", "ISS-10": "P4", "ISS-11": "P2", "ISS-12": "P2", "ISS-13": "P1",
    "INST-06": "P2", "INST-07": "P3", "INST-08": "P4", "INST-09": "P1",
    # Round 4 Ecosystem Expansion explicit overrides (NC-229..NC-279, strictly deduplicated)
    "NC-229": "P1", "NC-230": "P1", "NC-231": "P1",
    "NC-232": "P1", "NC-233": "P2",
    "NC-234": "P1", "NC-235": "P1",
    "NC-236": "P2", "NC-237": "P2", "NC-238": "P2",
    "NC-239": "P2", "NC-240": "P1", "NC-241": "P1", "NC-242": "P2", "NC-243": "P1",
    "NC-244": "P1", "NC-245": "P1",
    "NC-246": "P1", "NC-247": "P1", "NC-248": "P1",
    "NC-249": "P2", "NC-250": "P4", "NC-251": "P2", "NC-252": "P1",
    "NC-253": "P4", "NC-254": "P2",
    "NC-255": "P3", "NC-256": "P1", "NC-257": "P2", "NC-258": "P3",
    "NC-259": "P1", "NC-260": "P1", "NC-261": "P1", "NC-262": "P2",
    "NC-263": "P1", "NC-264": "P2", "NC-265": "P2", "NC-266": "B0",
    "NC-267": "P2", "NC-268": "P2", "NC-269": "P1", "NC-270": "P3",
    "NC-271": "P4", "NC-272": "P1", "NC-273": "P4",
    "NC-274": "P1", "NC-275": "P4", "NC-276": "P3",
    "NC-277": "P4",
    "NC-278": "P2", "NC-279": "P3",
    # Round 5 Ecosystem Expansion explicit overrides (NC-280..NC-354, ISS-14..ISS-41, INST-10..INST-12)
    # Cluster 1: QM, Dispersion, MLIP & MolSSI Infrastructure (NC-280..NC-295)
    "NC-280": "P4", "NC-281": "P1", "NC-282": "P1", "NC-283": "P1", "NC-284": "P1", "NC-285": "P4",
    "NC-286": "P1", "NC-287": "P1", "NC-288": "P1", "NC-289": "P1", "NC-290": "P4", "NC-291": "P1",
    "NC-292": "P4", "NC-293": "P3", "NC-294": "P4", "NC-295": "P1",
    # Cluster 2: MM/PBSA, Amber Prep, Structure Alignment, Pocket Detection & PDB-Tools (NC-296..NC-319)
    "NC-296": "P1", "NC-297": "P3", "NC-298": "P3", "NC-299": "P2", "NC-300": "P2", "NC-301": "P4",
    "NC-302": "P3", "NC-303": "P1", "NC-304": "P2", "NC-305": "P1", "NC-306": "P1", "NC-307": "P1",
    "NC-308": "P3", "NC-309": "P1", "NC-310": "P1", "NC-311": "P3", "NC-312": "P2", "NC-313": "P1",
    "NC-314": "P1", "NC-315": "P2", "NC-316": "P1", "NC-317": "P1", "NC-318": "P1", "NC-319": "P1",
    # Cluster 3: Ligand Standardization, Medchem Filters, Featurization, ProDy & ML Benchmarks (NC-320..NC-337)
    "NC-320": "P3", "NC-321": "P1", "NC-322": "P1", "NC-323": "P2", "NC-324": "P2", "NC-325": "P2",
    "NC-326": "P1", "NC-327": "P3", "NC-328": "P4", "NC-329": "P1", "NC-330": "P3", "NC-331": "P1",
    "NC-332": "P2", "NC-333": "B0", "NC-334": "P2", "NC-335": "P2", "NC-336": "P2", "NC-337": "P4",
    # Cluster 4: Antibody Numbering, Ensembles, Co-Folding & Inverse Folding (NC-338..NC-354)
    "NC-338": "P2", "NC-339": "P1", "NC-340": "P1", "NC-341": "P1", "NC-342": "P4", "NC-343": "P4",
    "NC-344": "P1", "NC-345": "P1", "NC-346": "P1", "NC-347": "P1", "NC-348": "P2", "NC-349": "P1",
    "NC-350": "P2", "NC-351": "P2", "NC-352": "P2", "NC-353": "P1", "NC-354": "P2",
    # Round 5 Open Upstream Issues & Installed-Fixed Controls
    "ISS-14": "P1", "ISS-15": "P4", "ISS-16": "P4", "ISS-17": "P1", "ISS-18": "P1", "ISS-19": "P1",
    "ISS-20": "P3", "ISS-21": "P1", "ISS-22": "P1", "ISS-23": "P1", "ISS-24": "P2", "ISS-25": "P2",
    "ISS-26": "P3", "ISS-27": "B0", "ISS-28": "P2", "ISS-29": "B0", "ISS-30": "B0", "ISS-31": "P2",
    "ISS-32": "P4", "ISS-33": "P4", "ISS-34": "P4", "ISS-35": "P2", "ISS-36": "P1", "ISS-37": "P3",
    "ISS-38": "P3", "ISS-39": "P2", "ISS-40": "P1", "ISS-41": "P1",
    "INST-10": "P3", "INST-11": "P4", "INST-12": "P4",
    # Round 6 High-Impact Core Expansion explicit overrides (NC-355..NC-414, ISS-42..ISS-55, INST-13..INST-15)
    # Cluster 1: PyMOL Open-Source, Foldseek, MMseqs2, DSSP (mkdssp)
    "NC-355": "P2", "NC-356": "P1", "NC-357": "P1", "NC-358": "P2", "NC-359": "P1", "NC-360": "P1",
    "NC-361": "P1", "NC-362": "P2", "NC-363": "P2", "NC-364": "P3", "NC-365": "P2", "NC-366": "P3",
    "NC-367": "P3",
    # Cluster 2: GROMACS, OpenMM, AmberTools cpptraj, ParmEd, OpenFE, OpenMMTools
    "NC-368": "P2", "NC-369": "P1", "NC-370": "P2", "NC-371": "P1", "NC-372": "P2", "NC-373": "P3",
    "NC-374": "P3", "NC-375": "P3", "NC-376": "P3", "NC-377": "P2", "NC-378": "P3", "NC-379": "P2",
    "NC-380": "P3", "NC-381": "P1", "NC-382": "P4", "NC-383": "P4",
    # Cluster 3: RDKit, ASE, MDAnalysis, MDTraj, ProLIF, OpenFF Interchange
    "NC-384": "P1", "NC-385": "P1", "NC-386": "P3", "NC-387": "P2", "NC-388": "P1", "NC-389": "P3",
    "NC-390": "P1", "NC-391": "P4", "NC-392": "P1", "NC-393": "P1", "NC-394": "P4", "NC-395": "P3",
    "NC-396": "P3", "NC-397": "P4", "NC-398": "P2", "NC-399": "P3", "NC-400": "P3",
    # Cluster 4: OpenFold3, Protenix, Boltz-2, BoltzGen, Foundry RF3, Chemprop v2
    "NC-401": "P1", "NC-402": "P1", "NC-403": "P1", "NC-404": "P2", "NC-405": "P2", "NC-406": "P3",
    "NC-407": "P2", "NC-408": "P3", "NC-409": "P2", "NC-410": "P3", "NC-411": "P3", "NC-412": "P4",
    "NC-413": "P3", "NC-414": "P3",
    # Round 6 Open Upstream Issues & Installed-Fixed Controls
    "ISS-42": "P2", "ISS-43": "P4", "ISS-44": "P2", "ISS-45": "P3", "ISS-46": "P4", "ISS-47": "P2",
    "ISS-48": "P2", "ISS-49": "P1", "ISS-50": "P3", "ISS-51": "P4", "ISS-52": "P2", "ISS-53": "P2",
    "ISS-54": "P2", "ISS-55": "P2",
    "INST-13": "P3", "INST-14": "P3", "INST-15": "P1",
    # Round 7 Atlas-Guided Internal Completeness Screening (NC-415..NC-454)
    "NC-415": "P2", "NC-416": "P3", "NC-417": "P3", "NC-418": "P1", "NC-419": "P1",
    "NC-420": "P2", "NC-421": "P4", "NC-422": "P3", "NC-423": "P3", "NC-424": "P4",
    "NC-425": "P1", "NC-426": "P1", "NC-427": "P2", "NC-428": "P2", "NC-429": "P3",
    "NC-430": "P2", "NC-431": "P2", "NC-432": "P2", "NC-433": "P4", "NC-434": "P2",
    "NC-435": "P1", "NC-436": "P1", "NC-437": "P3", "NC-438": "P1", "NC-439": "P3",
    "NC-440": "P4", "NC-441": "P2", "NC-442": "P2", "NC-443": "P3", "NC-444": "P4",
    "NC-445": "P3", "NC-446": "P1", "NC-447": "P1", "NC-448": "P3", "NC-449": "P2",
    "NC-450": "P1", "NC-451": "P1", "NC-452": "P2", "NC-453": "P2", "NC-454": "B0",
    # Round 8: 23 Brand-New Active 2025-2026 Supply-Chain Tools (NC-455..NC-503)
    # Cluster 1: RFantibody, PXDesign
    "NC-455": "P3", "NC-456": "P1", "NC-457": "P1", "NC-458": "P1", "NC-459": "P1", "NC-460": "P1",
    # Cluster 2: LAMMPS, cinnabar, gufe, deeptime, openmm-ml
    "NC-461": "P2", "NC-462": "P4", "NC-463": "P1", "NC-464": "P2", "NC-465": "P3",
    "NC-466": "P1", "NC-467": "P1", "NC-468": "P1",
    "NC-469": "P4", "NC-470": "P4", "NC-471": "P4", "NC-472": "P2",
    "NC-473": "P2", "NC-474": "P2", "NC-475": "P2",
    # Cluster 3: e3nn, NequIP, TorchMD-Net, SevenNet, Orb-models, scikit-fingerprints
    "NC-476": "P4", "NC-477": "P1", "NC-478": "P3",
    "NC-479": "P2", "NC-480": "P3", "NC-481": "P2",
    "NC-482": "P1", "NC-483": "P4",
    "NC-484": "P4", "NC-485": "P3", "NC-486": "P3",
    "NC-487": "B0", "NC-488": "B0", "NC-489": "P2",
    # Cluster 4: PyG, DeePMD-kit v3, NVIDIA BioNeMo, MatterSim, PLINDER, OpenADMET-Models
    "NC-490": "P1", "NC-491": "P1",
    "NC-492": "P4", "NC-493": "P3",
    "NC-494": "P1", "NC-495": "P1",
    "NC-496": "P3", "NC-497": "P3",
    "NC-498": "P1", "NC-499": "B0", "NC-500": "B0", "NC-501": "P2",
    # Round 8 Open Upstream Issues/PRs & Pinned-Dependency Control
    "ISS-56": "P4", "ISS-57": "P4", "ISS-58": "P1", "ISS-59": "P4", "ISS-60": "P2",
    "ISS-61": "P4", "ISS-62": "P4",
    "INST-16": "P1",
    # Round 9: Final 6 Active Supply-Chain Gap-Closure Tools (NC-502..NC-537, ISS-63)
    # REINVENT4 (NC-502..NC-509)
    "NC-502": "P1", "NC-503": "P1", "NC-504": "P1", "NC-505": "P2",
    "NC-506": "P2", "NC-507": "P3", "NC-508": "P3", "NC-509": "P2",
    # AiZynthFinder (NC-510..NC-515)
    "NC-510": "P1", "NC-511": "P3", "NC-512": "P2", "NC-513": "P3", "NC-514": "P2", "NC-515": "P3",
    # Psi4 (NC-516..NC-518, ISS-63)
    "NC-516": "P2", "NC-517": "P2", "NC-518": "P2", "ISS-63": "P2",
    # JAX / XLA (NC-519..NC-521)
    "NC-519": "P4", "NC-520": "P4", "NC-521": "P4",
    # OpenDDE (NC-522..NC-530)
    "NC-522": "P1", "NC-523": "P1", "NC-524": "P1", "NC-525": "P1",
    "NC-526": "P1", "NC-527": "P1", "NC-528": "P1", "NC-529": "P4", "NC-530": "P4",
    # BioEmu-2 (NC-531..NC-537)
    "NC-531": "P4", "NC-532": "P1", "NC-533": "P1", "NC-534": "P1",
    "NC-535": "P1", "NC-536": "P1", "NC-537": "P1",
}

STAGE_MAP_BY_TOOL = {
    "Boltz-2": "全原子共折叠与引导",
    "BoltzGen": "从头蛋白生成设计",
    "Chai-1": "全原子共折叠与约束",
    "OpenFold3": "全原子共折叠与模板",
    "Protenix": "全原子共折叠与引导",
    "RFdiffusion3": "从头蛋白设计质检",
    "LigandMPNN": "配体口袋序列逆折叠",
    "IPSAE": "蛋白界面特异性评分",
    "RDKit": "化学信息学与构象嵌入",
    "Meeko": "对接配体/受体预处理",
    "OpenBabel": "跨格式化学文件转换",
    "ProLIF": "蛋白–配体相互作用指纹",
    "OpenFF Toolkit": "小分子拓扑与电荷参数化",
    "Chemprop": "图神经网络成药性预测",
    "AutoDock Vina": "分子对接与能量优化",
    "Uni-Dock": "GPU 分子对接与筛选",
    "AutoDock Vina & Uni-Dock": "大环与柔性分子对接",
    "GNINA": "3D-CNN 与共价分子对接",
    "Reduce": "蛋白/配体质子化加氢",
    "GROMACS": "分子动力学预处理与分析",
    "OpenMM": "分子动力学力场与积分器",
    "openmmforcefields & AmberTools parmchk2": "小分子 GAFF2 跨库补参",
    "AmberTools cpptraj": "动力学轨迹与晶胞分析",
    "AmberTools respgen": "量子力学 RESP 电荷拟合",
    "AmberTools tleap": "力场建模与 MOL2 导出",
    "AmberTools antechamber": "小分子电荷与原子定型",
    "AmberTools sqm": "半经验量子力学几何优化",
    "AmberTools antechamber & parmcal": "经验力常数外推与输入生成",
    "ParmEd": "跨引擎力场拓扑转换",
    "Packmol": "溶剂化体系初始堆积建模",
    "Kartograf": "自由能微扰三维原子映射",
    "Lomap": "自由能微扰网络映射",
    "OpenFE": "相对结合自由能协议",
    "OpenMMTools": "炼金术混合拓扑自由能",
    "ASE": "通用原子模拟接口与控温器",
    "FairChem": "周期性图构建与机器学习势",
    "AIMNet2": "长程静电与机器学习势",
    "PySCF": "量子化学密度泛函积分",
    "Gemmi": "晶体学 mmCIF/PDB 转换",
    "MDTraj": "动力学轨迹几何与周期盒分析",
    "MDAnalysis": "动力学拓扑与轨迹解析",
    "MDTraj & MDAnalysis": "XTC 压缩轨迹底层读写",
    "MDAnalysis & Biotite": "三斜晶胞最小镜像距离计算",
    "PDBFixer": "蛋白结构修复与突变建模",
    "FreeSASA": "溶剂可及表面积计算",
    "BioPython": "生物大分子结构解析与 SASA",
    "Biotite": "蛋白结构解析与成键分析",
    "Biotraj": "压缩轨迹底层读写与定位",
    "alchemlyb": "自由能微扰收敛诊断与估计器",
    "PoseBusters": "构象化学与几何合理性质检",
    "DockQ v2": "蛋白–配体与多聚体复合物评分",
    "pymbar": "多态自由能 MBAR 统计估计器",
    "spyrmsd": "对称感知配体构象 RMSD 评测",
    "PLUMED": "增强采样集合变量与偏置势",
    "xTB": "半经验量子化学与溶剂化计算",
    "mctc-lib (xTB)": "量子化学坐标与结构文件读写",
    "OpenFF NAGL": "图神经网络小分子局部电荷预测",
    "OpenFF Interchange": "跨引擎分子力场拓扑与虚拟位点转换",
    "geomeTRIC": "内坐标几何优化与热力学频率",
    "AlphaFold 3": "全原子共折叠模板对齐与 MSA 配对",
    "AtomWorks": "全原子结构数据管线与特征工程",
    "BindCraft": "从头蛋白结合体设计与自动筛选",
    "PLIP": "蛋白–配体非共价相互作用解析",
    "PROPKA": "蛋白残基表观 pKa 预测",
    "PDB2PQR": "蛋白/配体质子化与 PQR 静电参数化",
    "PDB2PQR & PROPKA": "蛋白/配体质子化与 pKa 串联预处理",
    "ACPYPE": "Amber 至 GROMACS 拓扑转换",
    "PoseCheck": "三维生成构象几何与应变能质检",
    "ODDT": "分子对接相互作用描述符与重打分",
    "ProDy": "蛋白质动力学叠合与接触网络分析",
    "ProteinMPNN": "蛋白骨架序列逆折叠与多聚体设计",
    "MolScrub": "配体互变异构、质子化与三维构象准备",
    "DeepChem": "分子图特征化、拆分与活性筛选评测",
    "Smina": "分子对接打分函数与局部能量最小化",
    "TorchANI": "全电子神经网络势函数与电荷预测",
    "tblite (GFN2-xTB)": "紧束缚半经验量子化学与周期性接口",
    "ANARCI": "抗体序列编号与 CDR 分区",
    "AbNumber": "抗体编号解析与工程化分析",
    "BioEmu": "蛋白质构象系综生成与对齐",
    "ChEMBL Structure Pipeline": "药物分子标准化与去盐母体提取",
    "ColabFold": "多序列比对、自定义模板与结构预测",
    "DFT-D4": "色散校正与周期性量子化学接口",
    "Datamol": "化学信息学分子清洗与构象聚类",
    "ESM": "蛋白质语言模型与三维结构评测",
    "MACE": "等变机器学习原子间势与数据加载",
    "MMPBSA.py": "MM/PB(GB)SA 结合自由能与能量分解",
    "MMPBSA.py & gmx_MMPBSA": "MM/PB(GB)SA 与 3D-RISM 结合自由能",
    "Medchem": "药物化学结构警报与类药性过滤",
    "Molfeat": "分子图特征化与机器学习表征",
    "Polaris": "药物发现公开盲测与对接评测",
    "PyTDC": "药物发现数据集拆分与基准评测",
    "QCElemental": "量子化学分子几何标准化与对齐",
    "QCEngine": "量子化学与力场统一计算调度引擎",
    "TorsionDrive": "波前扭转角扫描与力场参数化",
    "US-align": "多链蛋白质结构叠合与 TM-score 评测",
    "US-align & TM-score": "蛋白质结构比对与残基编号对齐",
    "cclib": "量子化学输出解析与波函数格式互转",
    "fpocket": "蛋白质结合口袋几何识别与成药性打分",
    "gmx_MMPBSA": "GROMACS MM/PB(GB)SA 与 QM/MM 自由能分解",
    "pdb-tools": "PDB/mmCIF 结构清洗与格式转换",
    "pdb4amber": "Amber 分子动力学蛋白结构预处理",
    "simple-dftd3": "DFT-D3 色散校正与周期性晶胞接口",
    "torch-dftd": "PyTorch 可微 DFT-D3/ATM 色散校正",
    "PyMOL Open-Source": "生物大分子可视化、配体准备与格式转换",
    "Foldseek": "蛋白质单体与多聚体三维结构检索",
    "MMseqs2": "序列检索、聚类与多序列比对 (MSA/A3M)",
    "DSSP (mkdssp)": "蛋白质二级结构氢键与几何标注",
    "Boltz-2 & BoltzGen": "全原子共折叠与生成设计结构导出",
    "RF3 (Foundry)": "全原子共折叠置信度与界面评分",
    "NVIDIA cuEquivariance": "等变球谐张量积与旋转算子内核",
    "GPU4PySCF": "GPU 密度泛函、QM/MM 静电拟合与周期接口",
    "mctc-lib": "量子化学坐标与结构文件读写",
    "Dimorphite-DL": "类药小分子生理 pH 电离态枚举",
    "openmmforcefields": "OpenMM 小分子力场模板生成与持久化缓存",
    "LAMMPS": "分子动力学与软核炼金自由能计算",
    "cinnabar": "炼金自由能基准最大似然估计与统计检验",
    "gufe": "自由能网络分子/蛋白组件表征与序列化",
    "deeptime": "马尔可夫状态模型、TICA 与跃迁路径动力学",
    "openmm-ml": "机器学习势与经典分子力场混合模拟桥接",
    "e3nn": "三维欧氏群等变张量积与旋转变换算子",
    "NequIP": "等变原子间势推理与 ASE 数据导入",
    "TorchMD-Net": "等变分子势物理先验项与近邻构图",
    "SevenNet": "通用等变基础机器学习势与晶胞构建",
    "Orb-models": "通用图神经网络原子势与推理计算器",
    "scikit-fingerprints": "分子指纹、骨架/MaxMin 切分与适用域评估",
    "SELFIES": "生成式分子编解码与词元归因",
    "PyTorch Geometric (PyG)": "分子图构建与立体化学双向转换",
    "DeePMD-kit v3": "多后端深度势能近邻表与主动学习偏差评估",
    "NVIDIA BioNeMo": "生物分子序列分片与语言模型批处理打包",
    "MatterSim": "通用原子基础势应力计算与多进程构图",
    "PLINDER": "蛋白–配体防泄漏划分与相似性/配体标注评测",
    "OpenADMET-Models": "多任务 ADMET 骨架切分、交叉验证与校准",
    "RFantibody": "从头抗体设计结构归档与 PDB 导出",
    "ImmuneBuilder": "抗体结构快速预测与 PDB B 因子写出",
    "BioPhi": "抗体人源化与序列处理",
    "PXDesign": "全原子结合体设计 PDB/mmCIF 转换",
    "SimpleFold2": "流匹配多链复合物 mmCIF 写出",
    "IntelliFold": "全原子共折叠结构导出",
    "REINVENT4": "小分子生成、强化学习打分聚合与骨架/连接体设计",
    "AiZynthFinder": "逆合成树搜索、反应模板与库存路线评估",
    "Psi4": "量子化学解析梯度/Hessian 与外势溶剂化计算",
    "JAX / XLA": "科学计算自动微分、线性代数与特殊函数底座",
    "OpenDDE": "全原子共折叠 mmCIF 读写与几何势函数引导",
    "BioEmu-2": "全原子蛋白系综对齐、配体表征与轨迹导出",
}

MECH_TAG_ZH = {
    "M1_state_order": "[状态顺序或参数覆盖]",
    "M2_memory_oob": "[未清空内存或越界访问]",
    "M3_typo_lut": "[公式符号或索引偏差]",
    "M4_precision_compiler": "[数值边界或编译内核失真]",
}


def assign_hierarchy(rec: dict) -> tuple[str, str]:
    """Assign (macro_category C1..C6, pattern_id M01..M19) to a registry record."""
    oid = rec["origin_id"]
    cat = rec["category"]
    p = rec["principle"]
    t = f"{rec['tool']} {rec['stage_zh']} {rec['location']} {rec['mechanism_summary']}".lower()

    # Category 6: Ecosystem dependency pinning, formal release lag, and unmerged public issues
    if oid == "CS-P4-02":
        # PyTorch Inductor single-slot scatter bug is the flagship compiler-fusion specimen (M13),
        # and also cross-referenced in prose under M18 (container PyTorch 2.8-2.11 pinning).
        return "C4", "M13"
    if cat == "historical_or_open_issue":
        if oid.startswith("INST-") or re.search(r"\bpin(?:ned|ning)?\b|\block(?:ed|ing)?\b", t):
            return "C6", "M18"
        return "C6", "M19"

    # Explicit flagship cross-stack mappings
    explicit_cs = {
        "CS-P1-01": "M01", "CS-P1-02": "M01", "CS-P1-03": "M01",
        "CS-P1-04": "M03", "CS-P1-05": "M03", "CS-P1-06": "M06",
        "CS-P1-07": "M04", "CS-P1-08": "M01", "CS-P1-09": "M01", "CS-P1-10": "M01",
        "CS-P2-01": "M05", "CS-P2-02": "M06", "CS-P2-03": "M16",
        "CS-P2-04": "M16", "CS-P2-05": "M17", "CS-P2-06": "M17",
        "CS-P3-01": "M09", "CS-P3-02": "M09", "CS-P3-03": "M10",
        "CS-P3-04": "M10", "CS-P3-05": "M08",
        "CS-P4-01": "M12", "CS-P4-03": "M14", "CS-P4-04": "M12",
        "CS-B0-01": "M17", "CS-B0-02": "M17", "CS-B0-03": "M17",
        # Round 7 Atlas-guided directed completeness mappings (NC-415..NC-454)
        "NC-415": "M06", "NC-416": "M08", "NC-417": "M08", "NC-418": "M01", "NC-419": "M03",
        "NC-420": "M06", "NC-421": "M11", "NC-422": "M08", "NC-423": "M08", "NC-424": "M11",
        "NC-425": "M01", "NC-426": "M01", "NC-427": "M15", "NC-428": "M06", "NC-429": "M08",
        "NC-430": "M16", "NC-431": "M06", "NC-432": "M15", "NC-433": "M11", "NC-434": "M15",
        "NC-435": "M02", "NC-436": "M02", "NC-437": "M08", "NC-438": "M02", "NC-439": "M08",
        "NC-440": "M11", "NC-441": "M06", "NC-442": "M06", "NC-443": "M08", "NC-444": "M11",
        "NC-445": "M08", "NC-446": "M01", "NC-447": "M03", "NC-448": "M10", "NC-449": "M06",
        "NC-450": "M02", "NC-451": "M01", "NC-452": "M07", "NC-453": "M15", "NC-454": "M17",
    }
    if oid in explicit_cs:
        m = explicit_cs[oid]
        return FAILURE_PATTERNS[m][0], m

    # Compiler lowering / torch.compile / cuEquivariance kernel defects -> C4 / M13
    if any(k in t for k in ("torch.compile", "inductor", "triton", "cuequivariance")):
        return "C4", "M13"

    # Benchmark & split hygiene -> C5 / M17
    if p == "B0" or any(k in t for k in ("scaffoldsplitter", "scaffold_split", "maxmin_split", "create_fold_time", "lit-pcba", "cycpept", "polaris", "scores/ligand.py")):
        return "C5", "M17"

    # Category 5: Evaluation metrics & referee formula/blind-spot errors
    referee_tools = ("posebusters", "posecheck", "dockq", "spyrmsd", "ipsae", "us-align", "tm-score", "foldseek", "cinnabar")
    if any(rt in rec["tool"].lower() for rt in referee_tools) or any(
        k in t for k in ("bedroc_score", "_cummean", "lddt_ca", "rmsd()", "check_flatness", "binana", "decomposition/_score.py", "distance_to_centroid.py", "cross_validation.py")
    ):
        if p == "P3" or any(k in t for k in ("lru_cache", "parallel execution resets", "replicate order", "femap.py")):
            return "C3", "M08"
        if "qcp" in t and "nan" in t:
            return "C4", "M11"
        if any(k in t for k in ("flatness", "3n", "sqrt(3)", "l1", "manhattan", "det(r)", "rotation", "sqrt(rmsd0", "d0_search", "dbchainlengths", "compare.py", "vamp-2", "distance_to_centroid", "cross_validation.py")):
            return "C5", "M15"
        return "C5", "M16"

    if p == "P1":
        if any(k in t for k in ("canonic_order", "canonicalrankatoms", "molfeat")) or ("smiles" in t and ("permutation" in t or "cw/ccw" in t)):
            return "C1", "M04"
        if any(k in t for k in ("cmap", "parmed", "acpype", "interchange", "tleap", "parmchk", "qcengine", "unit", "hartree", "bohr", "kj/mol", "kcal/mol", "voigt", "pairij", "length_units_to_a")):
            return "C1", "M03"
        if any(k in t for k in ("molscrub", "pdbfixer", "pdb2pqr", "propka", "tautomer", "chembl", "molvs", "datamol", "reduce", "pdb4amber")) or re.search(r"\bmutat", t):
            return "C1", "M02"
        return "C1", "M01"

    if p == "P2":
        if any(k in t for k in ("kartograf", "lomap", "alchem", "ti.fit", "mmpbsa", "fep", "hybrid", "gmx bar", "gmx_bar")):
            return "C2", "M07"
        if any(k in t for k in ("resample", "re-sample", "two-stage", "stage-2", "guidance", "potentials")):
            return "C2", "M05"
        return "C2", "M06"

    if p == "P3":
        if any(k in t for k in ("stack", "aslr", "lowerstr", "stream", "hmr", "mass-repartition", "gen-vel", "tunepme", "max_threads", "oob")):
            return "C3", "M10"
        if any(k in t for k in ("omp", "thread", "batch", "seed", "parallel", "queue")):
            return "C3", "M09"
        return "C3", "M08"

    # p == "P4"
    if any(k in t for k in ("fp8", "nvfp4")):
        return "C4", "M14"
    if any(k in t for k in ("selfenergy", "sae.py", "ulp", "mantissa", "fp32", "bf16", "single precision")):
        return "C4", "M12"
    return "C4", "M11"


def infer_principle_for_nc(row: dict) -> str:
    if row.get("principle") in PRINCIPLES:
        return row["principle"]
    rid = row["id"].strip()
    if rid in EXPLICIT_NC_PRINCIPLE:
        return EXPLICIT_NC_PRINCIPLE[rid]
    txt = f"{row.get('source_location','')} {row.get('root_cause_summary','')}".lower()
    if any(k in txt for k in ("parser", "format", "cif", "pdb", "mol2", "sdf", "top", "cmap", "charge", "isomorphic")):
        return "P1"
    if any(k in txt for k in ("potential", "restraint", "clash", "scoring", "affinity", "mapping", "rmsd")):
        return "P2"
    if any(k in txt for k in ("radian", "degree", "truncat", "overflow", "nan", "ulp", "precision", "jacobian", "triclinic")):
        return "P4"
    return "P3"


def infer_stage_zh(tool: str, domain_layer: str = "") -> str:
    if tool in STAGE_MAP_BY_TOOL:
        return STAGE_MAP_BY_TOOL[tool]
    for k, v in STAGE_MAP_BY_TOOL.items():
        if k.lower() in tool.lower():
            return v
    dl_map = {
        "L_cofold_design": "全原子共折叠与蛋白设计",
        "L_chem_dock": "化学信息学与分子对接",
        "L_md_fep": "分子动力学与自由能微扰",
        "L_mlip_ase": "机器学习势与原子模拟",
        "L_md_analysis": "动力学轨迹与结构分析",
        "L_prep_struct": "蛋白结构预处理与底层解析",
        "L_referees_stats": "质检裁判与自由能统计估计",
        "L_plumed_xtb": "增强采样与半经验量子化学",
        "L_pka_opt_design": "质子化、几何优化与前沿共折叠管线",
        "L_qm_molssi": "量子化学、色散校正与 MolSSI 基础设施",
        "L_amber_pocket": "自由能分解、结构比对与口袋预处理",
        "L_chem_bench": "配体标准化、分子特征与基准评测",
        "L_design_fold": "抗体编号、系综生成与逆折叠管线",
        "L_struct_search": "结构搜索、可视化与二级结构标注",
        "L_md_fep_core": "分子动力学引擎、拓扑转换与自由能估计",
        "L_chem_traj_core": "化学信息学、原子模拟与轨迹相互作用分析",
        "L_cofold_ml_core": "旗舰全原子共折叠与分子机器学习",
        "L_ab_cofold_r8": "前沿抗体与结合体设计及流匹配共折叠",
        "L_lammps_fep_r8": "分子动力学引擎、自由能统计、动力学与 ML/MM",
        "L_mlip_chem_r8": "等变原子间势底座与现代分子表征",
        "L_supply_chain_r8": "现代 AI 药物研发图框架、深度势能与评测基础设施",
        "L_gen_retro_r9": "生成式小分子设计与逆合成路线规划",
        "L_qm_jax_r9": "量子化学电子结构与科学自动微分底座",
        "L_opendde_bioemu2_r9": "2026 前沿全原子共折叠与平衡态构象系综",
    }
    return dl_map.get(domain_layer, "早期药物设计工具链")


def format_upstream_zh(status_raw: str, category: str) -> str:
    s = status_raw.strip()
    if category == "installed_fixed_head" or s.startswith("fixed_"):
        return f"上游最新 HEAD 已修 ({s.replace('fixed_at_', '')})"
    if s.startswith("open_pr_"):
        return f"上游已有公开 PR (#{s.replace('open_pr_', '')}，HEAD 未合入)"
    if category == "open_upstream_issue" or s.startswith("open_issue"):
        return f"上游已有公开 Issue ({s.replace('open_issue_', '#')})"
    if "partially_patched" in s:
        return "上游局部补丁未修全 (HEAD 仍复现)"
    commit = s.replace("unfixed_HEAD_", "").replace("unfixed_", "")
    return f"最新 HEAD 未修复 ({commit})" if commit and commit != "main" else "最新主分支 HEAD 未修复"


def infer_guard_for_nc(p_code: str, row: dict) -> str:
    loc = row.get("source_location", "").split(";")[0].strip()
    if p_code == "P1":
        return f"跨工具交接处核验分子图同构、净电荷与立体/晶胞元数据；规避有损路径 ({loc})"
    if p_code == "P2":
        return f"对生成构象与约束/打分输入执行独立几何与能量一致性复核 ({loc})"
    if p_code == "P3":
        return f"隔离运行态缓冲/随机源并校验初始化前后状态不变量 ({loc})"
    return f"核验物理单位量纲、晶胞约化与数值截断容差 ({loc})"


def compile_registry() -> dict:
    records: list[dict] = []
    seen_origin_ids: set[str] = set()

    # 1. Load curated flagship cross-stack records
    for item in CORE_CROSS_STACK:
        oid = item["origin_id"]
        if oid in seen_origin_ids:
            raise ValueError(f"Duplicate origin_id: {oid}")
        seen_origin_ids.add(oid)
        p = item["principle"]
        records.append({
            "atlas_id": "",  # assigned after sorting by Principle
            "origin_id": oid,
            "principle": p,
            "principle_label_zh": PRINCIPLES[p]["name_zh"],
            "track": "core_cross_stack",
            "track_zh": "主干跨工具与加速接缝",
            "category": "active_verified",
            "severity": item["severity"],
            "tool": item["tool"],
            "tested_version": item["tested_version"],
            "stage_zh": item["stage_zh"],
            "trigger_zh": item["trigger_zh"],
            "location": item["location"],
            "mechanism_summary": item["mechanism_summary"],
            "quantitative_impact": item["quantitative_impact"],
            "upstream_status_zh": item["upstream_status_zh"],
            "guard_or_fix": item["guard_or_fix"],
            "evidence_path": item["evidence_path"],
        })

    # 2. Auto-discover all native_core_candidates*.csv files (r1, r2, future r3, r4...)
    nc_dir = EVIDENCE / "native_core_hunt"
    nc_files = sorted(nc_dir.glob("native_core_candidates*.csv"))
    for csv_path in nc_files:
        rel_ev = str(csv_path.relative_to(ROOT))
        rows = list(csv.DictReader(csv_path.read_text(encoding="utf-8").splitlines()))
        for r in rows:
            oid = r["id"].strip()
            if oid in seen_origin_ids:
                raise ValueError(f"Duplicate ID {oid} in {rel_ev}")
            seen_origin_ids.add(oid)
            cat_raw = r["category"].strip()
            p = infer_principle_for_nc(r)
            if cat_raw == "live_hit":
                cat = "active_verified"
                trig = "默认/常规调用静默触发 (exit 0)"
            elif cat_raw.startswith("secondary_"):
                cat = "secondary_boundary"
                trig = "静态源码/极端并发边界"
            else:
                cat = "historical_or_open_issue"
                trig = "已装发行版触发 (上游已修或已登记)"

            mtag = MECH_TAG_ZH.get(r.get("mechanism_family", "").strip(), "")
            mech = f"{mtag} {r['root_cause_summary'].strip()}".strip()
            records.append({
                "atlas_id": "",
                "origin_id": oid,
                "principle": p,
                "principle_label_zh": PRINCIPLES[p]["name_zh"],
                "track": "native_source_forensics",
                "track_zh": "源码与原生内核级取证",
                "category": cat,
                "severity": r["severity"].strip(),
                "tool": r["tool"].strip(),
                "tested_version": r["tested_version"].strip(),
                "stage_zh": infer_stage_zh(r["tool"].strip(), r.get("domain_layer", "").strip()),
                "trigger_zh": trig,
                "location": r["source_location"].strip(),
                "mechanism_summary": mech,
                "quantitative_impact": r["live_repro_quant_delta"].strip(),
                "upstream_status_zh": format_upstream_zh(r["upstream_head_status"], cat_raw),
                "guard_or_fix": r.get("guard_or_fix", "").strip() or infer_guard_for_nc(p, r),
                "evidence_path": rel_ev,
            })

    # 3. Auto-ingest any ongoing custom additions from registry/custom_additions.csv
    if CUSTOM_CSV.exists():
        c_rows = list(csv.DictReader(CUSTOM_CSV.read_text(encoding="utf-8").splitlines()))
        for r in c_rows:
            if not any(v.strip() for v in r.values() if v):
                continue
            oid = r["id"].strip()
            if oid in seen_origin_ids:
                raise ValueError(f"Duplicate ID {oid} in {CUSTOM_CSV}")
            seen_origin_ids.add(oid)
            p = r["principle"].strip()
            if p not in PRINCIPLES:
                raise ValueError(f"Invalid principle {p!r} for {oid}; expected one of {list(PRINCIPLES)}")
            records.append({
                "atlas_id": "",
                "origin_id": oid,
                "principle": p,
                "principle_label_zh": PRINCIPLES[p]["name_zh"],
                "track": "ongoing_expansion",
                "track_zh": "持续扩充新增实证",
                "category": "active_verified",
                "severity": r["severity"].strip(),
                "tool": r["tool"].strip(),
                "tested_version": r["tested_version"].strip(),
                "stage_zh": r["stage_zh"].strip(),
                "trigger_zh": r["trigger_zh"].strip(),
                "location": r["location"].strip(),
                "mechanism_summary": r["mechanism_summary"].strip(),
                "quantitative_impact": r["quantitative_impact"].strip(),
                "upstream_status_zh": r["upstream_status_zh"].strip(),
                "guard_or_fix": r["guard_or_fix"].strip(),
                "evidence_path": r["evidence_path"].strip(),
            })

    # Assign 6-Category x 19-Pattern hierarchy and sequential Atlas IDs (ATL-C1-001..ATL-C6-053)
    for rec in records:
        c_code, m_code = assign_hierarchy(rec)
        rec["macro_category"] = c_code
        rec["macro_category_zh"] = MACRO_CATEGORIES[c_code]["name_zh"]
        rec["pattern_id"] = m_code
        rec["pattern_name_zh"] = FAILURE_PATTERNS[m_code][1]

    cat_rank = {"active_verified": 0, "secondary_boundary": 1, "historical_or_open_issue": 2}
    track_rank = {"core_cross_stack": 0, "ongoing_expansion": 1, "native_source_forensics": 2}
    records.sort(key=lambda x: (
        MACRO_CATEGORIES[x["macro_category"]]["order"],
        x["pattern_id"],
        cat_rank[x["category"]],
        track_rank[x["track"]],
        x["origin_id"],
    ))

    counters: dict[str, int] = Counter()
    for rec in records:
        c_code = rec["macro_category"]
        counters[c_code] += 1
        rec["atlas_id"] = f"ATL-{c_code}-{counters[c_code]:03d}"
        # Verify evidence file exists inside repository
        ev_file = ROOT / rec["evidence_path"]
        if not ev_file.exists():
            raise FileNotFoundError(f"Missing evidence_path for {rec['origin_id']}: {rec['evidence_path']}")

    # 4. Compile Supplementary Table S2: Positive Engineering Benchmarks & Calibrated Negative Controls
    controls: list[dict] = []
    cat_json = json.loads((EVIDENCE / "atlas_catalog.json").read_text(encoding="utf-8"))
    for idx, pc in enumerate(cat_json["positive_controls"], 1):
        metrics_str = ", ".join(f"{k}={v}" for k, v in pc["metrics"].items())
        controls.append({
            "control_id": f"CTRL-POS-{idx:02d}",
            "origin_id": pc["id"],
            "control_type_zh": "跨栈正面工程标杆 / 校准基线",
            "tool": pc["tool"],
            "tested_version": pc["wave"],
            "audited_scope": pc["endpoint"],
            "verified_result": metrics_str,
            "evidence_path": pc["source"],
        })

    neg_csv = nc_dir / "negative_controls.csv"
    if neg_csv.exists():
        for r in csv.DictReader(neg_csv.read_text(encoding="utf-8").splitlines()):
            controls.append({
                "control_id": f"CTRL-{r['id'].strip()}",
                "origin_id": r["id"].strip(),
                "control_type_zh": "底层内核实测清白阴性对照",
                "tool": r["tool"].strip(),
                "tested_version": r["tested_version"].strip(),
                "audited_scope": r["audited_path"].strip(),
                "verified_result": r["verified_clean_result"].strip(),
                "evidence_path": "evidence/native_core_hunt/negative_controls.csv",
            })

    # Map every record and control to canonical 83-component inventory (SW-01 .. SW-83)
    for r in records:
        r["software_ids"] = map_record_to_sw_ids(r["tool"], r["location"])
        assert r["software_ids"], f"Unmapped S1 record tool: {r['origin_id']} -> {r['tool']}"
    for c in controls:
        c["software_ids"] = map_record_to_sw_ids(c["tool"], c["audited_scope"])
        assert c["software_ids"], f"Unmapped S2 control tool: {c['origin_id']} -> {c['tool']}"

    software_inventory = []
    for sw_id, name, layer, ver, basis, _pat, srefs in AUDITED_SOFTWARE_83:
        sw_act = [r for r in records if sw_id in r["software_ids"] and r["category"] == "active_verified"]
        sw_c6 = [r for r in records if sw_id in r["software_ids"] and r["category"] == "historical_or_open_issue"]
        sw_ctrl = [c for c in controls if sw_id in c["software_ids"]]
        software_inventory.append({
            "software_id": sw_id,
            "name": name,
            "layer": layer,
            "layer_zh": LAYER_NAMES_ZH[layer],
            "audited_version": ver,
            "selection_basis_zh": basis,
            "active_head_defects": len(sw_act),
            "version_lag_or_open_issues": len(sw_c6),
            "verified_controls": len(sw_ctrl),
            "primary_citations": ", ".join(f"[{sr}]" for sr in srefs),
        })

    # Compute summary statistics (dual-metric: independent root-cause sites AND affected components out of 83)
    active_recs = [r for r in records if r["category"] == "active_verified"]
    sec_recs = [r for r in records if r["category"] == "secondary_boundary"]
    hist_recs = [r for r in records if r["category"] == "historical_or_open_issue"]

    by_principle = {}
    for p_code, p_info in PRINCIPLES.items():
        p_act = [r for r in active_recs if r["principle"] == p_code]
        p_core = [r for r in p_act if r["track"] != "native_source_forensics"]
        p_nat = [r for r in p_act if r["track"] == "native_source_forensics"]
        by_principle[p_code] = {
            "name_zh": p_info["name_zh"],
            "active_total": len(p_act),
            "core_cross_stack": len(p_core),
            "native_source_forensics": len(p_nat),
        }

    n_sw_total = len(AUDITED_SOFTWARE_83)
    by_macro = {}
    for c_code, c_info in MACRO_CATEGORIES.items():
        c_all_rows = [r for r in records if r["macro_category"] == c_code]
        c_act_rows = [r for r in active_recs if r["macro_category"] == c_code]
        c_crit_rows = [r for r in c_all_rows if r["severity"] in ("CRITICAL", "CATASTROPHIC")]
        c_sw_set = sorted({sw for r in c_all_rows for sw in r["software_ids"]})
        pats = {}
        for m_code, (mc, m_name) in FAILURE_PATTERNS.items():
            if mc != c_code:
                continue
            m_rows = [r for r in records if r["pattern_id"] == m_code]
            m_crit = [r for r in m_rows if r["severity"] in ("CRITICAL", "CATASTROPHIC")]
            m_sw_set = sorted({sw for r in m_rows for sw in r["software_ids"]})
            pats[m_code] = {
                "name_zh": m_name,
                "total": len(m_rows),
                "active_head": sum(1 for r in m_rows if r["category"] == "active_verified"),
                "critical": len(m_crit),
                "affected_components": len(m_sw_set),
                "affected_component_ids": m_sw_set,
            }
        by_macro[c_code] = {
            "name_zh": c_info["name_zh"],
            "total_rows": len(c_all_rows),
            "active_total": len(c_act_rows),
            "critical_total": len(c_crit_rows),
            "affected_components": len(c_sw_set),
            "affected_components_pct": round(len(c_sw_set) / n_sw_total * 100.0, 1),
            "affected_component_ids": c_sw_set,
            "patterns": pats,
        }

    unique_tools = sorted({r["tool"] for r in records})
    all_s1_sw = sorted({sw for r in records for sw in r["software_ids"]})
    all_act_sw = sorted({sw for r in active_recs for sw in r["software_ids"]})
    summary = {
        "audited_components_total": n_sw_total,
        "components_with_any_s1_finding": len(all_s1_sw),
        "components_with_active_head_finding": len(all_act_sw),
        "active_verified_total": len(active_recs),
        "core_cross_stack_active": sum(1 for r in active_recs if r["track"] != "native_source_forensics"),
        "native_forensics_active": sum(1 for r in active_recs if r["track"] == "native_source_forensics"),
        "secondary_boundary_total": len(sec_recs),
        "historical_or_open_issue_controls": len(hist_recs),
        "all_s1_rows_total": len(records),
        "positive_and_negative_controls_s2_total": len(controls),
        "distinct_tool_entries_covered": len(unique_tools),
        "by_principle": by_principle,
        "by_macro_category": by_macro,
    }

    return {
        "schema_version": "2.1.0",
        "manuscript_title_zh": TITLE_ZH,
        "manuscript_title_en": TITLE_EN,
        "summary": summary,
        "macro_categories": MACRO_CATEGORIES,
        "failure_patterns": {k: {"macro_category": v[0], "name_zh": v[1]} for k, v in FAILURE_PATTERNS.items()},
        "principles": PRINCIPLES,
        "software_inventory": software_inventory,
        "supplementary_references": [{"id": k, "citation": v} for k, v in SUPPLEMENTARY_REFERENCES],
        "records": records,
        "controls": controls,
    }


def _md_esc(text: str) -> str:
    s = text.replace("|", "\\|").replace("\n", " ")
    s = re.sub(r"(\[[A-Za-z0-9@+\-:;,*]+\])\(", r"\1\\(", s)
    return s


def _md_esc_prose(text: str) -> str:
    parts = re.split(r"(`[^`]*`)", _md_esc(text))
    for i in range(0, len(parts), 2):
        seg = parts[i]
        seg = re.sub(r"'([^'\n]*\$[^'\n]*)'", r"`\1`", seg)
        seg = re.sub(r"(?<!`)(\$[A-Za-z_][A-Za-z0-9_]*)(?!`)", r"`\1`", seg)
        parts[i] = seg
    return "".join(parts)


def render_markdown(db: dict) -> str:
    s = db["summary"]
    n_sw = s["audited_components_total"]
    lines = [
        f"# 补充材料总表：{n_sw} 款被测软件清单、静默失效全量明细与正阴性对照台账",
        f"",
        f"**对应论文**：《{TITLE_ZH}》（*{TITLE_EN}*）  ",
        f"**配套机器可读数据表**：[`SUPPLEMENTARY_DATA_S0_SOFTWARE_INVENTORY.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S0_SOFTWARE_INVENTORY.csv) · [`SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv) · [`SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv) · [`master_silent_failures_registry.json`](../registry/master_silent_failures_registry.json)  ",
        f"**持续扩充说明**：本总表由 `python3 scripts/build_supplementary_registry.py` 从单源数据自动校验编译；新增调查记录只需写入 [`registry/custom_additions.csv`](../registry/custom_additions.csv) 或放入 `evidence/native_core_hunt/native_core_candidates_r*.csv` 并重跑脚本即可（详见 [`registry/README.md`](../registry/README.md)）。",
        f"",
        f"> **被测组件事前纳入准则与独立缺陷根因去重口径**：  ",
        f"> 1. **系统纳入准则（非有偏挑错抽样）**：围绕早期计算药物设计的五个功能层（L1 编译算子、L2 量子化学与机器学习势、L3 全原子共折叠与蛋白设计、L4 对接与化学信息学、L5 分子动力学与自由能基准），依据学术引用量、PyPI/Conda 月下载量与多药企联合基准参与度事前确定 `{n_sw}` 款核心开源软件、评估工具与公开基准（见补充表 S0），同步收录 `{s['positive_and_negative_controls_s2_total']}` 项通过严格定量核验的稳健功能路径与底层阴性对照（见补充表 S2）。  ",
        f"> 2. **独立代码根因去重粒度**：补充表 S1 中的每一条记录严格对应**单一独立源码缺陷位点或单一跨工具接口失配机制**；同一解析函数或编译内核在不同测试分子上的重复表象合并记为 `1` 条，不随测试样本数膨胀。  ",
        f"> 3. **双维度统计（消除计数偏差）**：由于文件解析通常由数十款软件各自独立实现（易产生大量分散位点缺陷），而底层编译器或硬件低精度内核由多款上层模型共享（单一机制即可波及整类模型），下表同时报告**独立缺陷位点数**与**受影响组件比例（款 / `{n_sw}`）**。全表共 `{s['all_s1_rows_total']}` 条记录，严格区分：① 最新上游 `HEAD` 未修复项（`{s['active_verified_total']}` 项）、② 极端并发或输入边界项（`{s['secondary_boundary_total']}` 项）、③ 单独归入第六类的正式版滞后与未合入公开缺陷项（`{s['historical_or_open_issue_controls']}` 项，不重复计入 `HEAD` 未修总数）。",
        f"",
        f"---",
        f"",
        f"## 一、按六大类别与十九种具体错误模式汇总的双维度层级分布统计",
        f"",
        f"| 大类与具体错误模式 | 独立缺陷位点数（项） | 涉及被测组件数（款 / `{n_sw}`） | 其中最新 `HEAD` 未修（项） | 严重级 `CRITICAL`（项） |",
        f"| :--- | :---: | :---: | :---: | :---: |",
    ]
    for c_code in ("C1", "C2", "C3", "C4", "C5", "C6"):
        bm = s["by_macro_category"][c_code]
        lines.append(
            f"| **{bm['name_zh']}** | **`{bm['total_rows']}`** | **`{bm['affected_components']} / {n_sw}` (`{bm['affected_components_pct']}%`)** | **`{bm['active_total']}`** | **`{bm['critical_total']}`** |"
        )
        for m_code, pm in bm["patterns"].items():
            lines.append(
                f"| 　↳ {pm['name_zh']} | `{pm['total']}` | `{pm['affected_components']}` 款 | `{pm['active_head']}` | `{pm['critical']}` |"
            )
    lines.extend([
        f"| **全表合计（去重总计）** | **`{s['all_s1_rows_total']}`** | **`{s['components_with_any_s1_finding']} / {n_sw}`（`HEAD` 未修涉及 `{s['components_with_active_head_finding']}` 款）** | **`{s['active_verified_total']}`** | **`{sum(bm['critical_total'] for bm in s['by_macro_category'].values())}`** |",
        f"",
        f"---",
        f"",
        f"## 二、补充表 S0（Supplementary Data 0）：被测 {n_sw} 款开源软件、结构评估工具与公开基准总表",
        f"",
        f"| 组件编号 | 所属功能层 | 软件 / 评估工具 / 公开基准名称 | 实测版本范围 | 纳入依据与领域角色 | `HEAD` 未修项 | 版本滞后/公开 Issue | 正/阴性通过对照 | 原始文献引用 |",
        f"| :---: | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |",
    ])
    for sw in db["software_inventory"]:
        lines.append(
            f"| `{sw['software_id']}` | {_md_esc_prose(sw['layer_zh'])} | **{_md_esc_prose(sw['name'])}** | "
            f"`{_md_esc(sw['audited_version'])}` | {_md_esc_prose(sw['selection_basis_zh'])} | "
            f"`{sw['active_head_defects']}` | `{sw['version_lag_or_open_issues']}` | `{sw['verified_controls']}` | {sw['primary_citations']} |"
        )
    lines.extend([
        f"",
        f"---",
        f"",
        f"## 三、补充表 S1（Supplementary Data 1）：静默失效全量明细总表（按 6 大类别 × 19 种模式归类）",
        f"",
    ])

    for c_code in ("C1", "C2", "C3", "C4", "C5", "C6"):
        c_info = MACRO_CATEGORIES[c_code]
        bm = s["by_macro_category"][c_code]
        sub = [r for r in db["records"] if r["macro_category"] == c_code]
        if not sub:
            continue
        lines.extend([
            f"### 3.{c_info['order']} {c_info['name_zh']}（*{c_info['name_en']}*，共 `{len(sub)}` 项，涉及 `{bm['affected_components']}/{n_sw}` 款组件）",
            f"",
            f"> {c_info['desc_zh']}",
            f"",
            f"| 统一编号 | 原档案号 | 所属具体模式 | 级别 | 工具与实测版本 | 所处环节 | 位置 / 接口 | 静默错误机制 | 实测定量影响与样本量 | 上游状态 | 校验或修复办法 |",
            f"| :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
        ])
        for r in sub:
            pat_short = r["pattern_name_zh"].split(" · ")[0] + " · " + r["pattern_name_zh"].split(" · ")[1][:16]
            lines.append(
                f"| `{r['atlas_id']}` | `{r['origin_id']}` | {_md_esc_prose(pat_short)} | `{r['severity']}` | "
                f"**{_md_esc_prose(r['tool'])}**<br>`{_md_esc(r['tested_version'])}` | {_md_esc_prose(r['stage_zh'])} | "
                f"`{_md_esc(r['location'])}` | {_md_esc_prose(r['mechanism_summary'])} | "
                f"{_md_esc_prose(r['quantitative_impact'])} | {_md_esc_prose(r['upstream_status_zh'])} | {_md_esc_prose(r['guard_or_fix'])} |"
            )
        lines.append("")

    pos_cnt = sum(1 for c in db["controls"] if c["control_id"].startswith("CTRL-POS-"))
    neg_cnt = len(db["controls"]) - pos_cnt
    lines.extend([
        f"---",
        f"",
        f"## 四、补充表 S2（Supplementary Data 2）：正面参考基线与实测清白阴性对照总表（共 `{len(db['controls'])}` 项）",
        f"",
        f"为明确标定主流开源软件在原生输入前提与参考精度下的可靠区间，下表完整记录已通过严格定量核验的 `{pos_cnt}` 项跨栈正面参考基线与 `{neg_cnt}` 项底层内核阴性对照：",
        f"",
        f"| 对照编号 | 类型 | 工具名称 | 版本 / 轮次 | 核验路径与测试范围 | 实测通过指标与精度界 | 原始证据路径 |",
        f"| :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
    ])
    for c in db["controls"]:
        lines.append(
            f"| `{c['control_id']}` | {_md_esc_prose(c['control_type_zh'])} | **{_md_esc_prose(c['tool'])}** | "
            f"`{_md_esc(c['tested_version'])}` | {_md_esc_prose(c['audited_scope'])} | "
            f"{_md_esc_prose(c['verified_result'])} | `{_md_esc(c['evidence_path'])}` |"
        )
    lines.extend([
        f"",
        f"---",
        f"",
        f"## 五、补充材料参考文献（Supplementary References，覆盖全部 {n_sw} 款被测组件原始文献）",
        f"",
    ])
    for sr in db["supplementary_references"]:
        lines.append(f"- **[{sr['id']}]** {sr['citation']}")
    lines.append("")
    return "\n".join(lines)


def write_csv_outputs(db: dict) -> tuple[str, str, str]:
    from io import StringIO
    s0_fields = [
        "software_id", "layer", "layer_zh", "name", "audited_version", "selection_basis_zh",
        "active_head_defects", "version_lag_or_open_issues", "verified_controls", "primary_citations",
    ]
    buf0 = StringIO()
    w0 = csv.DictWriter(buf0, fieldnames=s0_fields, extrasaction="ignore", lineterminator="\n")
    w0.writeheader()
    w0.writerows(db["software_inventory"])

    s1_fields = [
        "atlas_id", "origin_id", "macro_category", "macro_category_zh", "pattern_id", "pattern_name_zh",
        "principle", "principle_label_zh", "track", "category",
        "severity", "tool", "tested_version", "stage_zh", "trigger_zh", "location",
        "mechanism_summary", "quantitative_impact", "upstream_status_zh", "guard_or_fix", "evidence_path",
    ]
    buf1 = StringIO()
    w1 = csv.DictWriter(buf1, fieldnames=s1_fields, extrasaction="ignore", lineterminator="\n")
    w1.writeheader()
    w1.writerows(db["records"])

    s2_fields = ["control_id", "origin_id", "control_type_zh", "tool", "tested_version", "audited_scope", "verified_result", "evidence_path"]
    buf2 = StringIO()
    w2 = csv.DictWriter(buf2, fieldnames=s2_fields, extrasaction="ignore", lineterminator="\n")
    w2.writeheader()
    w2.writerows(db["controls"])
    return buf0.getvalue(), buf1.getvalue(), buf2.getvalue()


def append_custom_record(args: argparse.Namespace) -> None:
    CUSTOM_CSV.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "id", "principle", "severity", "tool", "tested_version", "stage_zh", "trigger_zh",
        "location", "mechanism_summary", "quantitative_impact", "upstream_status_zh", "guard_or_fix", "evidence_path",
    ]
    write_header = not CUSTOM_CSV.exists() or CUSTOM_CSV.stat().st_size == 0
    with CUSTOM_CSV.open("a", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        if write_header:
            w.writeheader()
        w.writerow({
            "id": args.id,
            "principle": args.principle,
            "severity": args.severity,
            "tool": args.tool,
            "tested_version": args.version,
            "stage_zh": args.stage,
            "trigger_zh": args.trigger,
            "location": args.location,
            "mechanism_summary": args.mechanism,
            "quantitative_impact": args.impact,
            "upstream_status_zh": args.upstream,
            "guard_or_fix": args.guard,
            "evidence_path": args.evidence,
        })
    print(f"Appended {args.id} to {CUSTOM_CSV.relative_to(ROOT)}")


def main() -> int:
    ap = argparse.ArgumentParser(description="Build or validate the extensible Supplementary Master Registry.")
    ap.add_argument("--check", action="store_true", help="Verify generated outputs are in sync without writing.")
    ap.add_argument("--add", action="store_true", help="Append a new finding to registry/custom_additions.csv and rebuild.")
    ap.add_argument("--id", help="Unique ID for --add (e.g. EXT-001)")
    ap.add_argument("--principle", choices=list(PRINCIPLES), help="Principle code (P1..P4 or B0)")
    ap.add_argument("--severity", default="HIGH")
    ap.add_argument("--tool")
    ap.add_argument("--version")
    ap.add_argument("--stage")
    ap.add_argument("--trigger", default="默认触发")
    ap.add_argument("--location")
    ap.add_argument("--mechanism")
    ap.add_argument("--impact")
    ap.add_argument("--upstream", default="最新 HEAD 未修复")
    ap.add_argument("--guard")
    ap.add_argument("--evidence")
    args = ap.parse_args()

    if args.add:
        req = ["id", "principle", "tool", "version", "stage", "location", "mechanism", "impact", "guard", "evidence"]
        missing = [k for k in req if not getattr(args, k)]
        if missing:
            raise SystemExit(f"--add missing required flags: {missing}")
        append_custom_record(args)

    db = compile_registry()
    md_txt = render_markdown(db)
    s0_txt, s1_txt, s2_txt = write_csv_outputs(db)
    json_txt = json.dumps(db, ensure_ascii=False, indent=2) + "\n"

    targets = [
        (OUT_MD, md_txt),
        (OUT_S0_CSV, s0_txt),
        (OUT_S1_CSV, s1_txt),
        (OUT_S2_CSV, s2_txt),
        (OUT_JSON, json_txt),
    ]

    if args.check:
        for path, expected in targets:
            if not path.exists():
                print(f"MISSING generated registry output: {path}", file=sys.stderr)
                return 1
            actual = path.read_text(encoding="utf-8")
            if actual != expected:
                print(f"OUT-OF-SYNC registry output: {path} (run python3 scripts/build_supplementary_registry.py)", file=sys.stderr)
                return 1
        print(f"REGISTRY CHECK PASSED: {db['summary']['active_verified_total']} active silent failures + "
              f"{db['summary']['positive_and_negative_controls_s2_total']} controls verified in sync.")
        return 0

    for path, content in targets:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")

    s = db["summary"]
    print(f"Compiled Supplementary Master Registry:")
    print(f"  Active verified silent failures : {s['active_verified_total']} "
          f"(Core cross-stack: {s['core_cross_stack_active']}, Native source forensics: {s['native_forensics_active']})")
    print(f"  Secondary/boundary findings     : {s['secondary_boundary_total']}")
    print(f"  Historical/open-issue controls  : {s['historical_or_open_issue_controls']}")
    print(f"  Table S2 positive/neg controls  : {s['positive_and_negative_controls_s2_total']}")
    for c_code, bm in s["by_macro_category"].items():
        print(f"    {c_code} ({bm['name_zh']}): total={bm['total_rows']} | affected_sw={bm['affected_components']}/{s['audited_components_total']} ({bm['affected_components_pct']}%) | active_head={bm['active_total']}, critical={bm['critical_total']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
