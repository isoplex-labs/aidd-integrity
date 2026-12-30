# 现代 AI 药物设计计算工具链的静默失效图谱

**An atlas of silent failures in modern AI drug design toolchains**

**目标期刊与体裁**：*Nature Computational Science*（`Analysis`）  
**核心文稿与补充总表**：[中文正文精磨定稿](manuscript/MANUSCRIPT_DRAFT_ZH.md) · [补充材料全量明细总表（表 S1 / S2，可持续扩充）](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md) · [叙事架构与反成果通胀准则](manuscript/EDITORIAL_DESIGN_AND_STORYBOARD.md) · [2025–2026 同期文献防撞车手册](manuscript/SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md) · [Nature 183 mm 双栏主图套件（图 1–图 8）](manuscript/figures/atlas_ncs/out/)

![早期 AI 药物设计五层计算工具链与四条静默失效原则全景图谱](manuscript/figures/atlas_ncs/out/fig1_atlas_overview.png)

---

## 一、研究背景与核心结论

今天的早期计算药物设计普遍由五到八个不同团队开发的开源软件串联接力：从 GPU 虚拟筛选、三维神经网络重打分、全原子共折叠与从头蛋白设计，到全电子机器学习势函数、量子化学以及分子动力学与相对结合自由能微扰。我们对这一链条上最常用的 **83 个主流开源工具、质检裁判与公开活性基准**（累计学术引用逾 `25` 万次，领域专用 Python 包月下载逾 `1,500` 万次）开展了跨软件、跨版本与跨五款英伟达显卡的系统实测。

实测表明，**绝大多数主流开源软件在作者原本设定的原生输入与参考精度内工程质量过硬**（仓库完整记录了 **`89` 项**实测通过的正面设计标杆与清白阴性对照，见 [补充表 S2](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)）。真正频繁吞噬早期研发预算的，是软件之间倒手简化文件或开启多线程、低精度与图编译提速开关时出现的**“静默失效”**——程序全程不报错，输出结构也能通过常规单帧几何检查，但分子的手性、净电荷、结合位置或活性候选排名已在后台被悄悄改写。

顺着一个分子走完计算设计流程必然经历的四个环节，全链条实测抓到的静默失真（当前主表经严格去重共收录 **`382` 项**活体实测条目：含 `28` 项跨工具交接缝/加速开关主干机制与 `354` 项截至最新上游 `HEAD` 仍未修复的 C/C++/Fortran/Rust/Python 源码级缺陷，另单列 `3` 项边界发现与 `53` 项历史已修/已登记对照）可不重不漏地归纳为**四条底层原则**：

| 原则与所处流转环节 | 为什么会静默出错 | 正面设计标杆（已验证可靠区间） | 代表性失真案例与实测后果 | 交接处防范办法（单核 `< 1 ms`/分子） | 对应主图 |
| :--- | :--- | :--- | :--- | :--- | :---: |
| **原则一 · 跨软件信息无损**<br>*Lossless cross-software handoff*<br>（工具间文件与力场移植，共 `162` 项） | `.pdbqt`、无键 `.pdb`、`.sdf`、双编号 `.cif`、跨引擎 `.top` 记不全单双键、电荷、闭环或残基修正表，下游读不到时静默填默认值 | `OpenFF Interchange`（`86/86` 跨引擎零偏差）；`Meeko` / `Gemmi` 无损往返；`ChEMBL` 临床药盐与 V2000/V3000 立体往返 | 抗结核药利福平大环断成 `18.9 Å` 开链反排第 1；`OpenBabel .sdf` 异常价态列砍掉 8 靶标 `GNINA` 真活性药；`QCElemental` 无 `det=+1` 翻转手性；`ProDy` `writeDCD` 将正交盒体积压为 `0 Å³`；`ParmEd` 压扁 13 张 `CMAP` 表致泛素 `Gly10` 翻 `119.4°` | 查 `12×6` 转换守恒表；强制经原始模板或保信息接口交接，清洗异常价态列，核验成键闭环、电荷–电子奇偶与多表 `CMAP` | [图 2](manuscript/figures/atlas_ncs/out/fig2_principle1_lossless.png) |
| **原则二 · 生成与打分对齐**<br>*Generation–QC–scoring alignment*<br>（生成、质检与亲和力打分，共 `88` 项） | 生成、几何质检与亲和力模块各管一摊：前一步修好的手性在打分重采样时关掉约束翻回镜像，新药无参考质检与裁判公式失准 | `Boltz-2` 第一步开物理势引导（`0/120` 对映体、`0/30` 共价药翻转）；`PoseBusters` 有参考 `redock`（`100%` 拦错手性）；`fpocket` PDB/mmCIF `69/69` 一致 | `Boltz-2` 第二步算亲和力翻回 `60%` 对映体且屏蔽 `11/11` 个金属/血红素直接配对；`PoseBusters 0.7.1` 无参考 `mol` `100%` 漏放错手性；`fpocket` NMR 多模型泄漏致 `1B8Q` 口袋暴增 `6.90×` 成药性归零；`MMPBSA.py` 准谐熵突变 `ΔΔG` 翻号；`ESM` `lddt_ca` 错切掩码伪造 `1.000` | 锁死生成与打分两步配体构型；前瞻质检串联输入 `SMILES` 手性（含手性磷）与顺反比对；金属酶核查辅因子掩码，抗体筛查改用 `ipSAE` | [图 3](manuscript/figures/atlas_ncs/out/fig3_principle2_alignment.png) |
| **原则三 · 并行与初态独立**<br>*Concurrency & init independence*<br>（多线程、批处理与启动，共 `64` 项） | 多线程抢无序队列、同批次共用随机数流、实例残留前分子电荷、未封口栈内存碰撞，或动力学先赋速度后把氢质量乘 3 | `AutoDock Vina` / `Smina` 跨核一致；`GNINA` 固定命令重打分（`2,560/2,560` 复现） | 丙肝药索磷布韦同命令同种子仅换批次排队位置即跳偏 `10.4 Å`；`Uni-Dock` 默认 6 线程致 8 靶标前 25 名洗牌；`parmchk2 -s gaff2` 因栈漏 `'\0'` 精确以 `1/4`（`24.6%`）概率退回 `GAFF1`；`gmx_MMPBSA` 仅配体 QM 覆写受体多帧；`US-align` 互换链序丢整条链；`GROMACS` 内置 HMR 起步飙至 `618 K` | 按分子哈希独立设随机种子；`Uni-Dock` 锁 `OMP=1` 配 `4×MPS`（快 `2.66×`）；`GROMACS` 锁 `-notunepme` 并先改氢质量再按 `300 K` 赋速；`parmchk2` 只传 `-s 2` | [图 4](manuscript/figures/atlas_ncs/out/fig4_principle3_determinism.png) |
| **原则四 · 数值精度够分辨**<br>*Numerical resolution sufficiency*<br>（低精度浮点与分块归约，共 `63` 项） | 显式水合千万级原子基准能吃光 `FP32` 有效位数使最小刻度粗于 `1.44 kcal/mol`；旧编译器单槽归约漏尾部掩码；单位量纲与低精度尾部失稳 | `PySCF` CPU 核心（`10/10` 解析梯度误差 `1.2–1.9e-9 Eh/bohr`）；`AIMNet2`（末端 `FP64` 累加，`40/40 < 0.01 kcal/mol`）；`OpenMM mixed` | `MACE` 与 `TorchANI 2` 算水分子包裹药物在 `FP32` 下卡在 `1.44–4.90 kcal/mol` 台阶；`QCEngine` `RDKitHarness` 能量错 `4.184×` 梯度错 `3.571×`；`BioEmu` 末端 `OXT` 反射符反致键长 `3.40 Å`；`1AHW` 抗体在 `FP8` 下滑脱 `64.3 Å` 仍报 `pLDDT=85.6` | 内层保持 `≥ FP32` 且从未窄化权重读 `FP64` 基准能在末端拆分相加（五款显卡零超标，快 `2.12×–23.62×`）；关键表位多链预测不靠无 `FP32` 锚定的 `FP8` 签发 | [图 5](manuscript/figures/atlas_ncs/out/fig5_principle4_precision.png) |

> **公开基准底座核查**（`5` 项发现 + `TDC` 阴性对照，见 [图 6c](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png)）：`OpenFE IndustryBenchmarks2024` 凝血酶受体轻链残基倒序（`500 ps` 显式水 MD 总势能重叠掩盖二硫键锚定 `CYS L1` 被撕开 `4.95 Å`）、`LIT-PCBA` 全库 `92` 个同靶标同分子正负矛盾标签（`ESR1_ago` `6/13` 活性药自相矛盾）、`CycPeptMPDB-4D` `100` 条 `2-Nal ↔ 1-Nal` 三维连接错配（手性 `0` 错）、`DeepChem ScaffoldSplitter` 反离子跨集母核泄漏、`PyTDC` `create_fold_time` 边界样本跨集泄漏，以及 `TDC` 8 个成药性数据集无系统性母核泄漏虚高对照。

---

## 二、真实科研暴露率、早期损耗估算与亚毫秒无损防范

1. **公开科研代码默认暴露率（`268` 个去重独立 GitHub 仓库）**：剔除上游官方与 Fork 仓库后，只要上游默认偏向高吞吐或简化接口，下游脚本未加防护的默认暴露比例达 **`43.9%–100.0%`**（如 `Uni-Dock` 未锁单线程 `100%`、`GROMACS` 未加 `-notunepme` `95.0%`、`GNINA` 有损重打分 `92.9%`、`Boltz` 未开势引导 `89.7%`、`FairChem UMA` 漏传电荷 `64.4%`）；反之在上游默认 `float64` 的 `mace_off` 中仅 `2.5%` 主动改用 `FP32`（[图 6a](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png)）。
2. **早期单靶标直接经费与工期损耗下限**：全部采用公开文献与商业供应商报价下限（不计人力与临床沉没成本），`50,000` 次蒙特卡洛情景模拟显示常规早期小分子单靶标项目因未设防工具链直接白花的实验与算力经费中位数约 **`$49,510`**，平均拖慢周期 **`10.2` 周**（[图 6d](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png)）。
3. **不到 `1` 毫秒的接口检查找回准确度且不拖慢速度**：五项跨接口检查在单核 CPU 上批量 `1,000` 分子平均仅需 **`0.756` 毫秒/分子**（占百步 MLIP 动力学 `0.056%`），在 `10` 项核心任务上找回 **`+20.8` 至 `+100.0` 个百分点**准确度（[图 7a,b](manuscript/figures/atlas_ncs/out/fig7_prevention_and_funnel.png)）；在同队列 `120` 个 `PKM2` 湿实验分子五步串联实测中将静默差错从 `231` 次清零，比全保守慢速方案**快 `3.10` 倍、省电 `65.87%`**，同时明确标出多链 `FP8` 无参考指标 `≥ 43.6%` 误报的不可兜底禁区（[图 7c,d](manuscript/figures/atlas_ncs/out/fig7_prevention_and_funnel.png)）。
4. **`AtlasProbeBench` 跨四原则 24 族通用诊断探针基准与多药物修复消融**：构建覆盖四条原则与基准卫生的 `24` 族（`192` 例配对正负用例）诊断基准，实现 **`100.0%` 检出率**与 **`0%` 误报**（`MCC = 1.000`，单用例中位 `0.0086 ms`，在 Linux GPU 实装环境当场捕获 `16/19` 项活体缺陷；而常规退出码、模型自评置信度与无参考局部几何检查仅检出 `3.1%–11.5%`），并将 `25` 种 FDA 药物跨工具 `ProLIF` 相互作用 `F1` 从 `42.6%` 恢复至 **`95.3%`**（镜像对映体拦截率 `0% → 100%`）、`100%` 拦截 `24` 种生理带电药物在 `GFN2-xTB` 中的 `37.5%` 构象翻榜（[图 8](manuscript/figures/atlas_ncs/out/fig8_probebench_and_ablation.png)）。

---

## 三、补充材料全量明细总表与持续扩充机制

所有已核实的静默失效与校准对照均采用单源结构化管理，随深度调查推进可一键扩充并校验同步：

- **可读总表（含分类统计看板 + 表 S1 + 表 S2）**：[`manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)
- **期刊投稿级标准 CSV**：
  - `Supplementary Data 1`（静默失效全量明细）：[`evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv)
  - `Supplementary Data 2`（`89` 项正面标杆与阴性对照）：[`evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv)
- **如何追加新发现**：向 [`registry/custom_additions.csv`](registry/custom_additions.csv) 追加一行（或放入新一轮 `evidence/native_core_hunt/native_core_candidates_r*.csv`），运行 `python3 scripts/build_supplementary_registry.py` 即可自动校验证据路径并刷新全部总表（详见 [`registry/README.md`](registry/README.md)）。

---

## 四、仓库目录结构

```text
├── manuscript/                                # 论文正文、补充总表、叙事设计与出版级主图
│   ├── MANUSCRIPT_DRAFT_ZH.md                 # 去 AI 味精磨中文手稿（完整嵌入图 1–图 8）
│   ├── SUPPLEMENTARY_MASTER_REGISTRY.md       # 补充材料表 S1（382 静默失效）与表 S2（89 正/阴性对照）
│   ├── EDITORIAL_DESIGN_AND_STORYBOARD.md     # 标题定稿、五项反成果通胀标尺与四原则架构说明
│   ├── SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md # 投稿评估与 2025–2026 同期文献差异化切割表
│   └── figures/atlas_ncs/                     # Nature Computational Science 183mm 双栏主图生成器与 600 DPI / PDF 成品
├── registry/                                  # 补充总表可扩展单源 Schema、增量入口 CSV 与 JSON 总库
├── evidence/                                  # 全部原始实测 JSON/CSV、分专题数据表与 SHA-256 校验清单
│   ├── supplementary_w16_w18/                 # 268 公开仓库普查、多靶标筛选、5–10 ns 动力学与蒙特卡洛损耗数据
│   ├── native_core_hunt/                      # 五轮 354 项严格去重源码/原生内核活体取证与 69 项清白阴性对照 CSV
│   └── tables/                                # 汇总数据表（含 SUPPLEMENTARY_DATA_S1 / S2 CSV 与 TABLE_00–18）
├── dossiers/                                  # 按专题与取证轮次存档的技术复现与源码/反汇编分析报告
├── src/aidd_integrity/                        # 跨接口离线预检 Python SDK、AtlasProbeBench 基准与 CLI 工具包
├── tests/                                     # 145+ 项全离线单元与集成回归测试
├── repro/                                     # 离线证据一致性核验与复现胶囊脚本
└── upstream_disclosures/                      # 最小复现脚本库（预印本上线前遵守负责任披露禁发期）
```

---

## 五、快速复现、总表校验与离线预检 CLI

```bash
# 1. 校验或重新编译补充材料全量明细总表（表 S1 & 表 S2）
python3 scripts/build_supplementary_registry.py --check

# 2. 重新生成全套 8 张 Nature 183 mm 双栏主图（输出 600 DPI PNG 与可编辑矢量 PDF）
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py

# 3. 安装跨接口离线预检 CLI 并运行 AtlasProbeBench 24 族通用探针基准与边界检查
python3 -m pip install -e .
aidd-integrity benchmark --live
aidd-integrity predict-boundary --precision fp32 --e0-per-atom -750 --unit eV --n-atoms 960 --eps-kcal 1
aidd-integrity audit-mdp run.mdp --notunepme
aidd-integrity audit-top processed.top
aidd-integrity audit-sdf input.sdf --fix-out sanitized.sdf

# 4. 运行全套离线回归测试、证据哈希校验与仓库合规防火墙检查（0 违例）
PYTHONPATH=src python3 -m pytest -q
PYTHONPATH=src python3 repro/check_evidence.py
PYTHONPATH=src python3 scripts/verify_all.py
```
