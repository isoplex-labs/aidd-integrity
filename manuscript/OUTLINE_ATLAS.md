# Manuscript Blueprint — *Nature Computational Science* (Analysis / Atlas)

> **最新定稿索引（2026-12-30）**：多轮打磨后的正式标题、五条反成果通胀与去 AI 味设计标尺、四条完备原则的新排序及七张主图定稿分镜见 [`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)；完整中文精磨正文草稿见 [`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)；2025–2026 同期文献切割清单见 [`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)。

**中文题目**：现代 AI 药物设计计算工具链的静默失效图谱  
**English Title**: An atlas of silent failures in modern AI drug design toolchains  
**文体定位**：*Nature Computational Science* **`Analysis`**（兼容 `Article`；以 **Pathology Atlas + Predictable Safety Boundaries + Constructive Safe Prescriptions** 为核心范式贡献；配套开源轻量级运行时契约库与 Code Ocean 离线复现胶囊）  
**配套审稿攻防与 2026 年底同期文献防撞车手册**：[SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)

---

## 1. 定位校准原则（为什么不是“Debug 清单”）

审稿人往往正是主流 AIDD 开源软件包（Boltz、MACE、FairChem UMA、Chemprop、OpenMM、GROMACS、OpenFE、OpenFF、PoseBusters、RFdiffusion/Foundry、PyTorch 等）的核心维护者与作者。为避免落入“报菜名式现象罗列”或引发作者防御心理，全篇确立四条写作铁律：

1. **病理优先，工具为例（Mechanism-First, Tool-as-Exemplar）**：全文按 **4 类穿透表象的普适病理机制（P1–P4）** 组织章节与主图，而非按工具逐一列举缺陷。同一病理在多个独立生态中重复涌现，直接说明其根源在于现代科学计算栈的架构与表征边界，而非某个团队的局部疏漏。
2. **先立功绩，再画边界（Credit-First, Envelope-Second）**：在讨论任何边界越界之前，首先定量肯定各工具在其原生假设下的科学突破与已核验的稳健区间（如 `OpenFF Interchange` `86/86`、`AIMNet2` 原生 FP64 读出 `40/40`、`Vina` `180/180`、`GNINA` `2,560/2,560`、`PoseBusters redock` `42/42`、`OpenFE` RBFE 规划器 `10/10` 与 `305/305` 测试、`TDC` 阴性对照）。
3. **可预测边界为核心贡献（Predictable Boundaries Over Anecdotes）**：每一类病理必须收束到一条**事前可预测的量化判据、相边界公式或兼容矩阵**（$`N_{\text{crit}}`$ 解析上限、编译块宽模余律、跨格式信息守恒矩阵、Regime I/II/III 三区相图），让读者在运行任何任务前即可判别是否处于安全加速域。
4. **建设性闭环与负责任披露**：每类病理均附带低侵入、即插即用的安全运行处方（普遍保留甚至提升吞吐至 `1.13×–23.62×`），并在预印本公开前向核心上游维护者同步技术复现与修复建议，使上游社区成为本文的直接受益方。

---

## 2. 摘要结构蓝图（~150–180 Words Nature-Style Arc）

1. **生态背景与范式转折**：开源全原子共折叠、等变原子间势（MLIP）、GPU 虚拟筛选与开放自由能引擎已成为现代药物发现的基础设施（我们审计的 34 个主力工具与基准累计超过 `152,000` 次学术引用、近 `950 万`/月领域软件下载与多家跨国药企联合验证）。
2. **核心矛盾**：当这些异构引擎被串联为高通量自动化流水线并启用编译、低精度或并发加速时，一类以 `exit code 0` 正常结束、却悄悄改变化学身份、物理守恒或候选排序的**静默故障**频繁浮现，促使社区在“保守慢速参考”与“激进高速加速”之间陷入虚假二元对立。
3. **病理图谱与可预测边界**：通过对 11 轮公开药物、湿实验活性基准（`LIT-PCBA`、同体系对映体悬崖、临床耐药突变、FDA 共价药与金属蛋白）及跨引擎模拟的系统实证，我们将看似零散的故障归约为**四类普适病理机理**（动态范围与离散越界、跨接缝语义投影损耗、多阶段/多目标解耦、隐式状态与并发耦合），并建立四条事前可预测的安全边界与三区安全加速相图。
4. **定量结果与诚实边界**：在确定性/代数安全区（Regime I）与轻量级领域预言机守卫区（Regime II），主流引擎可在零静默决策损坏的前提下实现 **`1.13×–23.62×`** 认证加速（微秒至毫秒级探针开销）；与此同时，跨种子实验严格界定了当前无参考启发式代理在多链低精度扩散与解耦亲和力打分中的不可认证边界（Regime III），为下一代可信 AIDD 基础设施提供了可操作的工程与评测坐标系。

---

## 3. 全文章节架构与证据映射

### Section 1 · Introduction：从“单点精度竞赛”到“跨栈运行域地图”
- 用 `TABLE_06` & `IMPACT-01`（34 工具实时生态体量：`152,076` 引用、`9.50M`/月领域 PyPI、`50,913` Stars，OpenFold/OpenFE 跨国药企联盟）确立问题属于行业级计算科学命题。
- 指出文献中的结构性割裂：系统加速文献按中位/汇总指标验收，CS 编译器验证器缺乏化学/热力学语义，而分子质检基准（`PoseBusters`、`FoldBench`）聚焦单帧静态几何。
- 明确本文交付物：**四类病理图谱（P1–P4） + 四条可预测安全边界 + 三区安全加速相图 + 开源运行时契约库**。

### Section 2 · Results I：四类穿透表象的普适病理图谱（P1–P4）
- **2.1 P1 · 动态范围与离散算术越界**（映射 `TABLE_02`、`TABLE_07`、`TABLE_12`）：
  - 统一剖析 `MACE-OFF23` / `MACE-OMOL-0` 全电子基底能 FP32 尾数耗尽、与 `AIMNet2` 原生 FP64 读出及 `OpenMM` `mixed` 的对比；
  - 剖析 `PyTorch Inductor` 单槽归约丢掩码（梯度误差精确 `0.0` 绕过自动微分单测）；
  - 剖析 `Boltz-2` 多链 `FP8` 中位平稳（`0.0119`）与尾部归零（`1AHW` `64/73 -> 0/73`）的双峰分叉。
- **2.2 P2 · 跨接缝语义投影损耗**（映射 `TABLE_03`、`TABLE_08`、`TABLE_09`、`TABLE_10`、`TABLE_12`）：
  - 形式化分子完整状态 $`S`$ 经有损线格式投影与无契约重建的通用模型；
  - 汇合展示 `Chemprop 2.3` SMILES 顺序手性、`GNINA/ProLIF/OpenBabel` PDBQT/无键 PDB/V2000 价态链式损耗、`UMA/MACE-OMOL` `Q=0` 缺省、`RFdiffusion3` PDB vs mmCIF 坐标索引分裂、`ParmEd` `ff19SB` CMAP 塌缩与 `Boltz-2/Chai-1/Protenix` 共价边序列化差异；
  - 以 `OpenFF Interchange`（`86/86`）与 `Meeko` 模板还原（`50/50`）作为保信息接缝的正面参照。
- **2.3 P3 · 多阶段与多目标“裂脑”解耦**（映射 `TABLE_03`、`TABLE_09`、`TABLE_11`、`TABLE_12`）：
  - **引导–打分解耦**：Stage-1 引导清零手性错误（`0/120` 对映体、`0/30` 共价）而 Stage-2 亲和力重采样二次翻转（`72/120`、`13/30`）且屏蔽 `11/11` 直接金属/血红素配对；
  - **几何–身份/特异性解耦**：`PoseBusters` `redock`（`42/42`）vs 无参考 `mol`/`dock`（`44/44` 错手性、`3NXU` 缺血红素侵占空腔 `5/5`）；`Ab-Ag` 高 `ipTM` 错配诱饵（`12/20`）与 `BTK C481S` / `MET D1228V` 排序与悬崖失真。
- **2.4 P4 · 隐式状态与并发调度耦合**（映射 `TABLE_02`、`TABLE_04`、`TABLE_07`、`TABLE_09`、`TABLE_10`、`TABLE_12`）：
  - 汇合并发/顺序耦合（`Uni-Dock OMP=6`、`Boltz-2/RF3` 批序 RNG、`Protenix` 非确定性 `ipTM`）、状态与流耦合（`AIMNet2ASE` 复用串扰、`GPU4PySCF` 非阻塞流梯度、`-tunepme` 并发漂移、`GROMACS 2026.4` HMR 初态热冲击、`OpenFold3/cuEq` `L=100->101`、`parmchk2 -s gaff2` 非确定性分支）。

### Section 3 · Results II：四条可预测的安全边界（从现象到预注册前瞻盲测验证）
- **3.1 双条件数值动态范围相边界（`W13` 480 点预注册盲测，mapping `TABLE_14`）**：在 6 个未见新药 × `47–2,199` 原子 × 4 套 MLIP 上，SHA-256 事前冻结的 `0.5 ULP` 规则对末端总能舍入实现 **`0/312`（0.00%）误放行**（$`R^2 = 0.973`$、$`\rho = 0.985`$），同时定量暴露内层 `BF16` 放大（`AIMNet2 BF16` `48/48` 超限）导致完整前向误放行 `36.54%`，严格确立“内层 `>= FP32` + 末端 $`N \le N_{\text{crit}}`$ 或 FP64 读出分离（`0/144` 超限）”双条件边界律。
- **3.2 代数与长度分派边界**：Inductor 模余抵消缺陷（`torch 2.11 / triton 3.6` 版本特异性代码生成问题，已在 `torch 2.14.1 / triton 3.8` 修复；跨卡对照 `W15` 显示自动调优块宽元组随 GPU 在 `(128,128,128)`、`L4 (128,256,128)`、`A100 (128,256,256)` 间切换，双槽均归零）与 `cuEquivariance 0.14.1` `L=100->101` 非确定性反向阶跃（`Blackwell` `30/30`、`A100` `30/30`、`L4` `29/30`）。
- **3.3 跨接缝 12×6 信息守恒兼容矩阵（`W13` 25 全新配体 300 次盲测，mapping `TABLE_14`）**：按 `(HeavyGraph, BondOrder, ChargeSpin, StereoCIP, AtomResidueIndex, CrossEntityEdge)` 6 维度定量刻画 12 条主流格式/引擎流转的保真与有损转移率。
- **3.4 公开数据集底座卫生边界**：并列呈现 `LIT-PCBA`（15 靶标 `92` 矛盾）、`CycPeptMPDB-4D`（`100` 区域异构错配 / `0` 手性翻转）、`OpenFE` `thrombin` 与 `TDC` 8 终点阴性对照。
- **3.5 跨硬件可移植性与 FP64/FP8 硬件比值校准（`W15` Phase 1+2：`T4 sm_75` × `A100 sm_80` × `L4 sm_89` [原生 `FP8`] × CPU × `Blackwell sm_120`，mapping `TABLE_15`）**：在版本对齐的 Python `3.12.16` 环境中验证四代 NVIDIA 架构（`H100 sm_90` 经 3 次单发 Public API 检查均返回 `generic::resource_exhausted`）：真 `FP64-E0` 读出在 `T4`/`A100`/`L4` 上清除全部 MLIP 越界（`MACE-OFF23` `0/48`、`OMOL-0` `0/36`–`0/48`、`AIMNet2` `0/48`；`fp16_raw` `288/288` 非有限）；`MACE-OFF23 cuEq` 在 `L4` FP64 上实现 `4.93×` 提速，并在 `A100` FP32 `2,199` 原子处暴露 `17.30 kcal/mol` 舍入偏移。`Boltz-2` 全 `255` 次运行（`765` 样本）中，`FP32` 保持 `0/75` Top-1 翻转（中位 `LRMSD 0.0001 Å`，`A100 12011` 单样本最大 `7.902 Å`），而 `L4` vs `Blackwell` 原生 `FP8` 出现 `10/15`（`12011`）与 `9/15`（`12012`）Top-1 翻转；尾部坍塌在 `12011` 上 `3/3` 共享，在 `12012` 上仅部分重合（`1WEJ/2` 仅 `L4` `-0.677`）。`A100` 1:2 FP64 使 `OpenMM double` 达 `181.6 ns/day`（`5.5×` `Blackwell`）、`GPU4PySCF` DF4 达 `14.32–34.67×` vs 12t CPU，而 `gradient_first` 静默失真（`A100` `4/4`、`106.0M Eh/bohr`）在四代 GPU 上均复现。

### Section 4 · Results III：三区安全加速相图与同队列五阶段湿实验闭环
- **Regime I（确定性/代数安全区，`1.13×–23.62×`）**：汇总 7 份 SHA-256 认证证书 + `W3/W4/W6` 扩展（`MACE-OMOL 23.62×`、`OpenMM mixed 16.25×`、`GPU4PySCF 10.26×`、`MACE-MP-0 8.73×`、`MACE-OFF23 9.48×`、`Uni-Dock 2.66×`、`Chai-1 1.71×`、`GROMACS 1.68×`、`Boltz-2 1.42×`、`BoltzGen 1.13×`）。
- **Regime II（领域预言机守卫区 & 同队列五阶段闭环，mapping `TABLE_05`, `TABLE_11`, `TABLE_13`, `TABLE_14`）**：`W12` 在同一批 `120` 个湿实验 `PKM2` 分子上完整串联 5 阶段，实证 `Stack C` 相对保守参照 `Stack B` 实现 **`3.10×`** 累计加速与 **`-65.87%`** 累计板卡节电、`0` 静默违规（vs `Stack A` `231` 次违规、`1/6` 阳性与 `p087` 错手性穿通 MD），留存 `3/6` 阳性（诚实记录较 B `4/6` 少 1 例）；五项探针扩展计时仅 `0.756 ms/分子`（占 100 步 NVE 的 `0.056%`）。
- **Regime III（非可认证边界的严格证伪，mapping `TABLE_12`, `TABLE_14`）**：`W11` 种子 `12011 -> 12012`（`8K4Q` 塌缩漏检）与 `W13` 回放（`within_jaccard < 0.25` 捕获 `11/11` 坍塌需 `113/259` 误报 / `48/90` 靶标回退，`1WEJ` FP8 越过全部无参考规则并集）严格界定当前多链低精度扩散的不可认证边界。

### Section 5 · Discussion：面向可信 AIDD 基础设施的建设性治理
- 提出 **Domain-Semantic Invariant Contracts** 作为未来 AIDD 引擎与编译器的标准化接口层（类似 MLIR/OpenAPI 契约，而非事后打补丁）。
- 讨论负责任预印本前披露流程、开源社区协作（将安全默认配置回馈上游），以及本研究的诚实适用范围（覆盖 4 代 NVIDIA 架构 `T4`/`A100`/`L4`/`Blackwell` 与 CPU，诚实标注 `H100` 云端配额不可用与非临床终局外推）。

---

## 4. 主图（Fig 1–6）与扩展数据表（Extended Data）规划

> 全部主图遵循“**图谱 + 相图 + 预测边界曲线**”视觉语言，摒弃“软件缺陷计数柱状图”。

| 图号 | 主题定位 | 视觉核心设计（Atlas / Phase-Diagram 范式） | 对应数据表 |
| :---: | :--- | :--- | :--- |
| **Fig. 1** | **全栈病理图谱与 34 工具生态版图** | 左侧：现代 AIDD 五层全漏斗管线与 34 工具生态体量气泡（引用 × PyPI）；右侧：四类普适病理（P1–P4）穿透五层接缝的机理拓扑映射 | `TABLE_00`, `TABLE_01`, `TABLE_06` |
| **Fig. 2** | **P1 双条件解析相边界：预注册盲测与离散算术** | (a) `W13` 480 未见点预注册相图：末端 `0.5 ULP` 理论曲线（`0/312` 误放行）叠合 `MACE-MP-0/OFF23/OMOL/AIMNet2` 实测点与内层 `BF16` 放大区；(b) 960 原子 NVE 能量晶格量化 vs 全量 FP64 读出（`23.62×`）；(c) Inductor `2.11` 块宽缺陷（`128/256`）与 `2.14.1`/双槽修复对照；(d) `OpenMM` 四代卡 `single/mixed/double` 漂移–吞吐前沿 | `TABLE_02`, `TABLE_04`, `TABLE_07`, `TABLE_14`, `TABLE_15` |
| **Fig. 3** | **P2 跨接缝 12×6 信息守恒兼容矩阵** | (a) `W13` 25 全新配体 12×6 信息守恒实测热图（`SMILES/SDF/Meeko/PDBQT/OpenBabel/PDB/mmCIF/ASE/Interchange`）；(b) `Chemprop` 等效 SMILES 漂移分布；(c) `GNINA` V2000 价态因果消融（`882/882` 离群值消除）；(d) `ParmEd` CMAP 塌缩 vs `OpenFF Interchange` `86/86` 零偏差对照 | `TABLE_03`, `TABLE_08`, `TABLE_09`, `TABLE_10`, `TABLE_12`, `TABLE_14` |
| **Fig. 4** | **P3 多阶段解耦与几何–特异性盲区** | (a) `Boltz-2` Stage-1 引导（`0/120`、`0/30`）vs Stage-2 二次翻转（`72/120`、`13/30`）桑基流向图；(b) `3NXU` 血红素缺失侵占空腔与 `11/11` 零直接配对掩码；(c) 8 对临床耐药突变实测 vs 预测药序散点（高亮 `BTK C481S` / `MET D1228V` 与 `0/120` 侧链无碰撞对照）；(d) `Ab-Ag` `ipTM` vs `ipSAE` 诱饵校准曲线 | `TABLE_03`, `TABLE_09`, `TABLE_11`, `TABLE_12` |
| **Fig. 5** | **P4 状态/并发耦合与真实湿实验活性决策** | (a) `LIT-PCBA` 三靶标 `OMP=6` vs `OMP=1` `EF1%` 与 Top-25 活性命中分布；(b) `GROMACS` auto-PME 4 网格漂移 vs fixed-PME 锁定、HMR `625 K` 初态热冲击曲线；(c) `GPU4PySCF` 非阻塞流 `20/20` 梯度跳变 vs 默认流 `0/104` 排序保真；(d) `AIMNet2` 复用串扰与 `parmchk2 -s gaff2` 非确定性分支 | `TABLE_04`, `TABLE_07`, `TABLE_09`, `TABLE_10` |
| **Fig. 6** | **三区安全加速相图与同队列五阶段湿实验闭环** | (a) 全栈 10 套引擎 Regime I 认证加速相图（`1.13×–23.62×`）；(b) `W12` 同队列 120 分子五阶段漏斗对照（`Stack A` 231 违规 / `1/6` 阳性 vs `Stack B` `4/6` vs `Stack C` **`3.10×`** / `-65.87%` Wh / `0` 违规 / `3/6`）；(c) `W1` 22 策略帕累托与 `W13` 探针扩展（`0.756 ms/分子`）+ Regime III `11/11` 捕获 vs `113/259` 误报红线 | `TABLE_05`, `TABLE_12`, `TABLE_13`, `TABLE_14` |

- **Main Tables（正文 2 张）**：Table 1（四类普适病理 P1–P4 机理、预测边界与安全处方总表）；Table 2（三区安全加速相图与同队列五阶段闭环总表）。
- **Extended Data Tables（15 张，直接零改动映射）**：`TABLE_01`–`TABLE_15` 全部由 `scripts/build_readable_tables.py` 自动从 `162` 份 SHA-256 顶层原始文件生成（含 `W15` Phase 1+2 `299` 文件 4 架构子清单）。

---

## 5. 上游包原作者审稿防御预案（Diplomatic Reviewer-Defense Playbook）

| 潜在审稿人立场 | 典型质疑 | 本文建设性回应与实证锚点 |
| :--- | :--- | :--- |
| **共折叠模型作者**<br>*(Boltz / Chai / Protenix / OpenFold / Foundry)* | “你们测的很多边缘工况（无参考对映体、漏辅因子、低精度 FP8、跨格式 contig）超出了我们推荐的默认工作流。” | 完全同意——本文核心结论恰恰是**把这些隐含前提显式化为可预测的运行域边界**；正文同时肯定 Stage-1 引导达到 `0/120` 与 `0/30` 手性保真、精确图捕获达 `1.42×` 无损加速、`Protenix` 写出 `30/30` 显式 CIF 键，并给出微秒/毫秒级前置探针保护用户不误入越界区。 |
| **MLIP / QM 作者**<br>*(MACE / FairChem / AIMNet2 / GPU4PySCF)* | “FP32 精度受限是浮点硬件常识，为什么单独拎出来讨论？” | 本文从硬件第一性原理推导出统一的 $`N_{\text{crit}}(p, \bar{E}_0)`$ 相边界公式，直接引用并肯定 `AIMNet2` 的原生 FP64 基底读出架构为行业样板，并证明将其推广到 `MACE-OFF23`/`OMOL` 能在 **零步耗时开销** 下解锁 `9.48×–23.62×` 安全加速，直接提升社区对该生态的工程信任度。 |
| **质检与对接工具作者**<br>*(PoseBusters / Vina / Uni-Dock / GNINA / Meeko)* | “PoseBusters 文档本就说明 `mol`/`dock` 不做参考身份校验；Vina/GNINA 本身是确定性的。” | 正文显式验证并表扬 `PoseBusters redock` `42/42`、`Meeko` 模板导出 `50/50`、`Vina 1.2.7` `180/180` 与 `GNINA 1.3.3` `2,560/2,560` 确定性；指出失真发生在**上游工具拼装至下游工具的未声明接缝**，提出标准化接缝契约而非否定单一工具。 |
| **MD / FEP 与基准作者**<br>*(GROMACS / OpenMM / OpenFE / OpenFF / TDC)* | “公开基准或复杂脚本难免有历史遗留，是否夸大了数据泄漏与力场风险？” | 正文与阴性对照同等呈现：`OpenFF Interchange` `86/86` 零误差、`OpenFE` RBFE 规划器 `10/10` 自动中和与 `305/305` RDKit 测试全过、`TDC` 8 终点无一致指标虚高、`CycPeptMPDB-4D` `703 万` 次手性零翻转——体现严格的科学校准，而非单边批评。 |
