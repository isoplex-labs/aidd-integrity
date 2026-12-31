# 现代 AI 药物设计计算工具链的静默失效图谱

**An atlas of silent failures in modern AI drug design toolchains**

**目标期刊与当前版本**：*Nature Computational Science*（`Analysis`） · 2026 年底抢先预印本 `v1` 单图定稿（正文仅含 `图 1` + `表 1–3` + 补充总表 `S0–S2`）  
**核心文稿与对齐指南**：[中文正文定稿（v1 110 款单图版）](manuscript/MANUSCRIPT_DRAFT_ZH.md) · [English bioRxiv v1 Package (`110` tools / `610` rows locked snapshot)](manuscript/biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md) · [**红队源码纠错与 Figure 1 (`a–d`) 新旧数字对齐指南**](manuscript/REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md) · [补充材料总表（最新滚动：表 S0 `116` 款软件 + 表 S1 `647` 条明细 + 表 S2 `170` 项对照）](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md) · [Round-9 最终缺口封箱档案（`REINVENT4` / `AiZynthFinder` / `Psi4` / `JAX` / `OpenDDE` / `BioEmu-2`）](dossiers/NATIVE_CORE_ROUND9_GAP_CLOSURE.md) · [W20 Round-8 下游决策影响与 `356` 仓库暴露率普查](dossiers/W20_round8_downstream_decision_impact.md) · [叙事架构与编辑设计档案](manuscript/EDITORIAL_DESIGN_AND_STORYBOARD.md) · [2025–2026 同期文献差异化对照表](manuscript/SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)

![早期 AI 药物设计多软件串联流程与 6 大类别 × 19 种具体错误模式双维度静默失效层级图谱](manuscript/figures/atlas_ncs/out/fig1_atlas_overview.png)

---

## 一、研究范围、去重准则与双维度二级层级图谱

现代早期计算药物设计普遍将分子预处理、分子对接、全原子共折叠、从头蛋白设计、机器学习势函数与分子动力学串联为自动化流程。我们按五个功能层事前设定客观纳入准则（学术引用量、月下载量与多药企联合基准参与度），系统评测了 **116 款主流与活跃开源计算软件、结构质量评估工具与公开活性基准**（全部 116 款组件的版本、纳入依据与原始发表文献 `[S1]–[S129]` 见 [补充表 S0](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)；注：[bioRxiv v1 预印本投稿包](manuscript/biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md) 与 [中英文 v1 定稿](manuscript/MANUSCRIPT_DRAFT_ZH.md) 保持锁定在 `110` 款 / `610` 条快照，最新主表在此基础上增补了 [Round-9 最终 6 款缺口封箱](dossiers/NATIVE_CORE_ROUND9_GAP_CLOSURE.md) 与 [W20 Round-8 下游反事实及 `356` 仓库暴露率实验](dossiers/W20_round8_downstream_decision_impact.md)）。

测试在记录 **`170` 项**稳健参考基线与阴性对照（[补充表 S2](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)）的同时，按**单一独立代码缺陷根因或跨工具接口失配机制**严格去重，并结合按 `6 × 19` 图谱模式驱动的跨工具通用不变量定向回扫（[Round-7 完备性筛查档案](dossiers/NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md)）、活跃开源供应链扩展（[Round-8](dossiers/NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md) · [Round-9](dossiers/NATIVE_CORE_ROUND9_GAP_CLOSURE.md)）及红队源码逐条复核（[红队纠错与 Fig 1 对齐说明](manuscript/REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md)），共检出 **`647` 处**不触发程序报错却改写分子结构、物理能量或候选排序的静默失效根因（其中 **`565` 项**截至最新开发主分支 `HEAD` 仍未修复，波及 `111/116` 款组件，含任意 S1 记录者为 `113/116` 款，另有 `3` 款本次实测全部通过的阴性对照包；**`3` 项**为极端边界情形；**`79` 项**属于当前 PyPI/Conda 正式发行版滞后于开发主分支、下游依赖锁定或已有公开 Issue/PR 尚未合入主分支）。为消除文件解析分散实现与底层编译内核共享带来的计数口径差异，图谱同时报告**独立缺陷位点数**与**受影响组件比例（款 / `116`）**，并与 **6 项运行前亚毫秒校验（`G1–G6`）**一一对应：

| 一级类别（独立位点数 · 波及被测组件比例） | 涵盖的二级具体错误模式（`1.1–6.2`） | 一一对应运行前校验（`G1–G6`）与参考基线 |
| :--- | :--- | :--- |
| **第一类（`C1`）· 分子结构与力场参数在文件读写、预处理和转换中被改写**<br>（`217` 项位点，严重 `79`；波及 **`79/116` 款，`68.1%`**） | **1.1** 列宽或非标字段读错元素、电荷与成键（`152` 项 · `61` 款）<br>**1.2** 结构清洗与蛋白修补生成非天然异构体（`28` 项 · `11` 款）<br>**1.3** 力场参数与物理单位跨软件转换受损（`31` 项 · `19` 款）<br>**1.4** 等价字符串写法或有向边排序改变手性与排名（`6` 项 · `8` 款） | **基线**：`OpenFF Interchange`（`86/86`）；`OpenFF NAGL`；`Meeko` 同电离态模板还原（`50/50`）；`SELFIES`（`28/28`）。<br>**`G1`**：核对分子图同构、立体体积符号、闭环键长、模板电离态匹配与磷酰胺电离态；清洗 `.sdf` 异常价态列；保留多表 `CMAP` |
| **第二类（`C2`）· 结构生成与能量打分阶段的分子构象或物理环境不一致**<br>（`104` 项位点，严重 `37`；波及 **`50/116` 款，`43.1%`**） | **2.1** 生成与亲和力打分使用不同配体构象（`3` 项 · `2` 款）<br>**2.2** 接口丢失净电荷、辅因子、跨链接触或显式氢上下文（`87` 项 · `47` 款）<br>**2.3** 自由能与多时间步力场覆盖、软核遗漏或积分顺序打乱（`14` 项 · `5` 款） | **基线**：`Boltz-2` 第一阶段物理势引导（`0/120` 翻转）；`OpenFE` 自动电中和。<br>**`G2`**：固定生成构象送入打分；校验净电荷与电子奇偶、跨链枚举、显式氢一致性、辅因子占位及物理积分序 |
| **第三类（`C3`）· 并行运行、历史数据残留与模拟启动顺序导致结果不可复现**<br>（`111` 项位点，严重 `35`；波及 **`61/116` 款，`52.6%`**） | **3.1** 连续处理多样本/多帧混入前序缓存或改写输入（`78` 项 · `51` 款）<br>**3.2** 多线程乱序、共用随机流、线程原地改坐标或拼批串扰（`24` 项 · `23` 款）<br>**3.3** 局部变量未清空、负下标回绕、异步流或启动写反（`9` 项 · `8` 款） | **基线**：`AutoDock Vina` 跨核一致；`GNINA` 重打分复现。<br>**`G3`**：分子哈希独立种子与输入深拷贝隔离；`Uni-Dock` 单线程配 `4×MPS`（快 `2.66×`）；离线改氢质量后再按 `300 K` 赋速 |
| **第四类（`C4`）· 低精度浮点数、底层编译器与数值边界引发的精度失真**<br>（`90` 项位点，严重 `30`；波及 **`50/116` 款，`43.1%`**） | **4.1** 几何旋转、热化学常量与自由能函数数值边界算错（`84` 项 · `44` 款）<br>**4.2** 体系总能量基数过大超出单精度有效位数（`3` 项 · `3` 款）<br>**4.3** 图编译器合并步骤算错总能且导数为零（`2` 项 · `4` 款）<br>**4.4** `FP8` 中位数正常但个别样本滑脱且跨显卡异（`1` 项 · `3` 款） | **基线**：`PySCF` CPU 解析梯度（`10/10`）；`AIMNet2` 末端 `FP64` 累加；`OpenMM` 默认 `mixed` 混合精度。<br>**`G4`**：按 $N_{\text{crit}}$ 核查，保持内层 `≥ FP32` 并以 `FP64` 拆分累加原子基准能；关键多链界面禁用无锚定 `FP8` |
| **第五类（`C5`）· 质量评估指标自身算错与公开评测基准存在数据错误**<br>（`46` 项位点，严重 `15`；波及 **`26/116` 款，`22.4%`**） | **5.1** 评估公式错量纲、二次开方、旋转翻结论或检索漏镜像（`14` 项 · `11` 款）<br>**5.2** 无参考几何质检职责盲区，或打分截断/默认零值（`17` 项 · `16` 款）<br>**5.3** 自评置信度判据失灵，基准切分与数据集含泄漏或错标（`15` 项 · `9` 款） | **基线**：`US-align`（`SO(3)` 不变且拒镜像）；`PoseBusters redock`；`TDC` 8 个数据集。<br>**`G5`**：无参考检查串联输入 `SMILES` 手性（含手性磷）回查；执行 `SO(3)` 旋转与镜像不变性核验及修正后 `ipSAE` |
| **第六类（`C6`）· 软件依赖版本锁死、正式发行版滞后与版本升级引入退化**<br>（`79` 项版本记录，严重 `15`；波及 **`44/116` 款，`37.9%`**） | **6.1** 上游已修但下游锁定旧依赖或正式版滞后（`16` 项 · `11` 款）<br>**6.2** 版本升级丢失精度保护或公开 Issue/PR 长期未合入（`63` 项 · `35` 款） | **`G6` 实装环境校验**：容器构建与任务启动前运行 `aidd-integrity benchmark --live`，实测当前已安装依赖组合的真实算子与接口行为 |

---

## 二、NCS 正文 6 张主图与扩展数据套件

为严格遵循 *Nature Computational Science*（`Analysis`）正文最多 `6` 个主展示项的发稿体例：
- **正文 6 张双栏主图（`183 mm`，`600 DPI` PNG + 可编辑矢量 PDF）**：[`fig1_atlas_overview`](manuscript/figures/atlas_ncs/out/fig1_atlas_overview.png) · [`fig2_principle1_lossless`](manuscript/figures/atlas_ncs/out/fig2_principle1_lossless.png) · [`fig3_principle2_alignment`](manuscript/figures/atlas_ncs/out/fig3_principle2_alignment.png) · [`fig4_principle3_determinism`](manuscript/figures/atlas_ncs/out/fig4_principle3_determinism.png) · [`fig5_principle4_precision`](manuscript/figures/atlas_ncs/out/fig5_principle4_precision.png) · [`fig6_ecosystem_and_remediation`](manuscript/figures/atlas_ncs/out/fig6_ecosystem_and_remediation.png)
- **扩展数据（Extended Data）**：`扩展数据表 1–2`（收录于 [手稿末尾](manuscript/MANUSCRIPT_DRAFT_ZH.md)）+ [`ed_fig1_cost_and_overhead`](manuscript/figures/atlas_ncs/out/ed_fig1_cost_and_overhead.png)（早期损耗蒙特卡洛粗略情景估算、`C1–C6` 归因瀑布、`RTX PRO 6000` 水合缩放与 `0.756 ms/分子` 单核 CPU 耗时）+ [`ed_fig2_live_environment_audit`](manuscript/figures/atlas_ncs/out/ed_fig2_live_environment_audit.png)（5 条工具链跨版本追踪与 Linux GPU 实装环境 `19` 项实时探针核验）。
- **补充材料全量数据表（Supplementary Information · 最新滚动全库）**：
  - `Supplementary Data 0`（116 款被测软件清单与原始文献 `[S1]–[S129]`）：[`evidence/tables/SUPPLEMENTARY_DATA_S0_SOFTWARE_INVENTORY.csv`](evidence/tables/SUPPLEMENTARY_DATA_S0_SOFTWARE_INVENTORY.csv)
  - `Supplementary Data 1`（`647` 条静默失效全量明细）：[`evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv)
  - `Supplementary Data 2`（`170` 项参考基线与阴性对照）：[`evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv)
  - W20 Round-8 下游反事实实验汇总表与原始包：[`evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md`](evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md) · [`evidence/supplementary_w20/`](evidence/supplementary_w20/README.md)

---

## 三、快速复现、总表校验与离线校验 CLI

```bash
# 1. 校验或重新编译补充材料总表（表 S0 116 款软件 + 表 S1 647 条记录 + 表 S2 170 项对照 + Supplementary References）
python3 scripts/build_supplementary_registry.py --check

# 2. 重新生成 6 张 NCS 双栏主图与 2 张扩展数据图（输出 600 DPI PNG 与矢量 PDF）
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py

# 3. 安装跨接口校验 CLI 并运行 G6 实装环境自检与 G1–G5 边界检查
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
