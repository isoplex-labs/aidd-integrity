# 现代 AI 药物研发工具链的静默故障图谱与安全加速边界

**An Atlas of Silent Failure Modes and Safe Acceleration Boundaries in Modern AI Drug Discovery Toolchains**

**目标定位**：*Nature Computational Science*（Atlas / Article） · [完整论文蓝图与主图规划](manuscript/OUTLINE_ATLAS.md)  
**生态覆盖基座（实时 API 核验）**：**34 个**主流开源 AIDD 引擎、质检框架与公开基准；累计 OpenAlex 引用 **`152,076`**（保守下界）、领域专用 PyPI 月下载 **`9,496,241`**（另含 PyTorch `56,162,352`/月）、领域 GitHub Stars **`50,913`**（另含 PyTorch `106,366`）  
**实证与资产规模**：**11 轮**跨栈实证研究（`W1`–`W11`）、**12 张**可读主数据表（`TABLE_00`–`TABLE_12`，含 42 份配套 CSV）、**125 份** SHA-256 校验原始证据（`154.8 MB`）、**7 份**机器可核验等价性证书、**42 份**本地最小复现程序（预印本前遵守负责任披露禁发期，见 [EMBARGOED_UNTIL_PREPRINT.md](upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)）

> **核心论点**：过去三年开源全原子共折叠、等变原子间势、GPU 虚拟筛选与开放自由能栈将 AIDD 能力推向了前所未有的高度。实证表明，各主流包在自身原生设计契约内普遍稳健；大量“进程以 `exit code 0` 正常结束、却在底层改变候选排序或物理保真”的静默故障，并非孤立的编码失误，而是异构 AI 与物理引擎跨抽象层拼装、或推向高吞吐/低精度/前瞻新工况时必然涌现的**四类普适结构性病理（P1–P4）**。将病理机理转化为**四条事前可预测的安全边界**与**三区安全加速相图**，可在不牺牲主流工具既有科学优势的前提下，同时获得零静默决策损坏与 **`1.13×–23.62×`** 认证系统加速。

---

## 1. 穿透表象的四类普适病理图谱（Pathology Atlas）

本图谱不按软件包罗列“问题清单”，而是按**底层数学、信息论与系统执行机理**归纳跨工具一致涌现的四类故障模式，并为每一类提供不依赖单工具假设的通用安全运行处方：

| 病理谱系 | 穿透表象的普适机理 | 跨工具一致涌现的代表性工况（实证边界） | 受影响的研发决策阶段与返工风险 | 通用安全运行处方（Drop-in Prescription） | 主表与档案 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **P1 · 动态范围与离散算术越界**<br>*Dynamic-Range & Discretization Collapse* | 数值表示位宽或编译归约块宽无法容纳跨数量级的基底能、非 2 幂变长张量或尾部分布；均值/中位与解析梯度指标保持平稳，但在明确阈值外发生相变式失真 | • **加性基底吞噬尾数**：`MACE-OFF23` / `MACE-OMOL-0` 全电子 `e0` 致百原子水合簇 FP32 `1 ULP = 1.4413 kcal/mol`（OFF23 MAE `10.89`、OMOL `0.3.17` MAE `6.23`），`480/480` 步能量晶格量化<br>• **编译块宽模余失配**：`PyTorch 2.11 Inductor` 单槽归约丢掩码，致 `8/20` 主客体能差非零抵消而梯度误差精确 `0.0`<br>• **中位安全下的尾部塌缩**：`Boltz-2` 多链 `FP8` 中位 `ΔDockQ` 仅 `0.0119`，但尾部界面 `1AHW` 接触从 `64/73` 归零至 `0/73`（仍报 `pLDDT 85.64 / ipTM 0.7252`） | **显式溶剂 ML/MM 打分、高通量 DFT 训练集构建与多链量化筛选**：`6–11 kcal/mol` 噪声淹没先导化合物 `1–2 kcal/mol` 活性差，或将尾部塌缩的多链假阳性推进表位表达（单轮错配 `10–50` 个合成/表达名额，返工 `2–6 周`） | 基底能与相互作用能拆分并在 FP64 读出（`MACE` 全量 FP64 读出零开销恢复 `40/40 <0.01`）；单图编译启用双槽隔离；MD 积分采用 `mixed` 精度；多链低精度扩散不以中位指标外推 | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) · [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) |
| **P2 · 跨接缝语义投影损耗**<br>*Cross-Seam Semantic Projection Loss* | 完整物理化学状态 $`S = (G, \text{BondOrder}, Q, \text{Spin}, \text{Stereo}_{3D}, \text{Idx})`$ 经由有损中间格式（`SMILES` / `PDBQT` / 无键 `PDB` / `mmCIF` / `ASE` / `.top`）跨工具传递时发生不可逆投影丢失，下游以静默缺省值补全 | • **构型、键级与电荷投影**：`Chemprop 2.3` 编码 SMILES 顺序相关 `CW/CCW`（`132/250` 等效输入改特征、`11/20` 镜像对映体坍缩）；无 `CONECT` PDB 使 `ProLIF` 丢失 `11/11` `HBDonor`；`OpenBabel` PDBQT→SDF 使 `GNINA 1.3` `TP53` Top-100 活性体减半（`8 -> 4`，清除 V2000 价态可消除 `882/882` 离群值）；`UMA` / `MACE-OMOL` 忽略 `initial_charges` 使 `33/50` 生理 pH 药物退为 `Q=0`<br>• **索引与拓扑映射丢失**：`RFdiffusion3` 同一 contig 在 `10/10` 晶体上于 PDB（`auth_seq_id`）与 mmCIF（`label_seq_id`）选中不同片段（误差达 `17.565 Å`）；`Boltz-2`/`Chai-1` CIF 写出 `0/30` 显式共价边、`Protenix` 静默忽略外来 `bondedAtomPairs`；`ipSAE` 压缩 token 错位；`ParmEd` 跨引擎合并 `ff19SB` CMAP 网格（`258/280` 项） | **跨引擎虚拟筛选重打分、ADMET 初筛、可电离药构象排序、从头结合体热区锚定与跨引擎 MD/FEP 移植**：上游与下游各自无报错，但跨缝后关键药效团、手性、净电荷或目标表位发生静默偏移（整批虚拟筛选采购清单、一次性基因合成或数百至数千 GPU·h 轨迹返工） | 在工具接缝处部署轻量级 $`\Phi_{\text{chem}} + \Phi_{\text{meta}}`$ 契约：强制模板保真导出（`Meeko` `50/50`、`OpenFF Interchange` `86/86`）、规范 CIP 编码、显式 `charge`/`spin` 奇偶校验、统一 `mmCIF` 索引语义与唯一 CMAP 类型映射 | [TABLE_03](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md) · [TABLE_08](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) · [TABLE_10](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md) |
| **P3 · 多阶段与多目标“裂脑”解耦**<br>*Multi-Stage & Multi-Objective Decoupling* | 现代工作流将“结构生成”、“局部几何质检”与“亲和力/特异性排序”拆分为不共享约束的独立模块，导致前序修复的物理约束在后续打分阶段失效，或局部几何自洽被误用为生物特异性判据 | • **引导–打分解耦**：`Boltz-2` Stage-1 开启物理引导后，12 对同源对映体（`0/120`）与 6 个 FDA 共价药（`0/30`）均零翻转；但 Stage-2 亲和力重采样关闭引导，二次翻转 `72/120` 对映体与 `13/30`（s42）/`10/30`（s2026）共价构型，并对 `11/11` 金属/血红素复合物掩码屏蔽全部直接辅因子–配体对（平移辅因子 `20 Å`，`22/22` 头逐位不变）<br>• **几何–身份/特异性解耦**：`PoseBusters` 在无晶体参考的前瞻模式（`mol`/`dock`）下专注局部几何而不检相对输入 SMILES 手性或缺失辅因子（放行 `44/44` `mol` 错手性及 `3NXU` 缺血红素侵占空腔 `5/5`）；`pLDDT`/`ipTM` 衡量自洽性而非结合特异性（`Ab-Ag` `12/20` 错配诱饵通过 `ipTM >= 0.70`；`BTK C481S` 在高置信下反转 `ibrutinib` vs `pirtobrutinib` 排序、`MET D1228V` 漏检 `>2,500×` 耐药悬崖） | **手性药物 SAR、共价弹头设计、金属酶/CYP 评估、肿瘤耐药二代药选型与抗体–抗原初筛**：用户仅验收 Stage-1 几何与高置信分，误以为亲和力打分对应同一化学构型或已计入金属配位/特异性，错选推进骨架（返工周期 `1–3 个月`） | 严禁以单阶段几何/置信分替代跨阶段身份与特异性检验：引入 `3.8–6.8 μs` 级配位与掩码审计探针、坐标锁定与同构手性一致性复核；抗体/耐药筛选须以同体系正交对照与 `ipSAE` 联合校准 | [TABLE_03](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) · [TABLE_11](evidence/tables/TABLE_11_W9_METAL_COVALENT_RESISTANCE.md) · [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) |
| **P4 · 隐式状态与并发调度耦合**<br>*Hidden-State & Concurrency Coupling* | 高通量批量并发破坏样本独立同分布（i.i.d.）假设：共享 RNG 游标、线程竞争队列、实例缓存、负载自适应离散参数、异步 CUDA 流或初始化先后序，使输出依赖执行环境而非输入分子 | • **线程与批序耦合**：`Uni-Dock 1.2` `OMP=6` 解析队列竞态致 `LIT-PCBA` `60/60` 复现对更换 Top-25 真实活性列表（`EF1%` 波动 `2×–3×`）；`Boltz-2` 目录批处理与 `RF3` 逆序批处理漂移 `1.0–10.4 Å`；`Protenix` 默认复跑翻转 `12/435` 对 `Ab-Ag` `ipTM`<br>• **缓存、流与初始化顺序耦合**：`AIMNet2ASE` 复用实例将前一相反电荷药串扰至 `38/38` 后续药；`GPU4PySCF 1.9.4` 收敛 SCF 后将首次梯度迁至非阻塞流致梯度偏移 `-51,289` 至 `-81,844 Eh/bohr`（`20/20` 复现）；`GROMACS 2026.4` `-tunepme` 随并发漂移至 4 套网格，且内置 HMR（`mass-repartition-factor=3` + `gen-vel=yes`）先采 `300 K` 速度再三倍氢质量致 `12/12` 轨迹 `615–628 K` 启动；`OpenFold3/cuEq` 于 `L=100->101` 切换非确定性反向；`parmchk2 -s gaff2` 在 `582/2,368`（`24.6%`）调用中退回 `GAFF1` | **大规模虚拟筛选买样复现、多卡并发 MD/FEP 集群作业、高通量 QM 参数化与模型微调对比**：同种子同输入在不同核数/批次/负载下产出分叉，导致消融结论不可复现、买样清单漂移或热力学初态受热冲击 | 按输入哈希隔离 PRNG 状态；`Uni-Dock` 固定 `OMP=1` + 有序清单 + MPS 并发；`GROMACS` 显式 `-notunepme` 并分离 HMR 速度生成；`GPU4PySCF` 锁定默认流；`parmchk2` 显式传 `-s 2`；`AIMNet2` 逐分子重建或重置电荷状态 | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) · [TABLE_10](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md) |

> **跨层底座边界（Substrate Provenance Boundary）**：在公开基准与预处理受体层，全库 15 靶标 `LIT-PCBA`（`2,808,770` 条）含 `92` 个同规范异构 SMILES 活性/非活性直接矛盾，`CycPeptMPDB-4D`（`5,160` 条）含 `100` 条保持分子式一致的 `2-Nal`/`1-Nal` 区域异构错配与 `215` 条 `-10.0` 截尾，`OpenFE IndustryBenchmarks2024` JACS `thrombin` 存在轻链残基倒序（`+746,506 kJ/mol` 肽键尖峰）。此类问题反映的是历史公开基准的策展边界，详见 [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) 与 [TABLE_10](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md)。

---

## 2. 四条可预测的安全边界与三区安全加速相图

### 2.1 事前可预测的量化判据（无需盲跑试错）

- **边界 1 · 数值动态范围上限（解析相边界）**：给定浮点尾数位宽 $`b_p`$（FP32 为 `23`，BF16 为 `7`，FP64 为 `52`）、模型单原子参考能标度 $`\bar{E}_0`$ 与化学能量分辨率目标 $`\epsilon_{\text{chem}}`$，不引入基底能拆分时的安全体系规模上限可由下式事前预测：

```math
N_{\text{crit}}(p, \bar{E}_0, \epsilon_{\text{chem}}) \approx \frac{2^{b_p}\,\epsilon_{\text{chem}}}{\bar{E}_0}
```

  当 $`N > N_{\text{crit}}`$ 时，相邻浮点步长 $`\mathrm{ULP}_p(N\bar{E}_0)`$ 超出化学精度容限（如 `960–977` 原子水合药物簇下 FP32 步长达 `1.4413 kcal/mol`）；将总能拆分为 $`E_{\text{tot}} = E_0^{\text{FP64}} + \Delta E_{\text{int}}^{\text{FP32}}`$（`AIMNet2` 原生设计及本文 `MACE-OFF23/OMOL` 全量 FP64 读出）可将 $`N_{\text{crit}}`$ 推高 $`>10^8`$ 倍，同时保持零步耗时开销。
- **边界 2 · 编译块宽与内核分派相边界**：Inductor 单槽归约的精确抵消边界由 Triton 块宽 $`B`$ 的模余条件 $`N_{\text{complex}} \equiv N_{\text{host}} + N_{\text{guest}} \pmod{B}`$ 决定（动态形状 `20/20` 精确验证），双槽编译将其无条件推广至全输入域；`OpenFold3/cuEq` 的确定性反向边界精确落在序列长度分派阈值 $`L = 100 \to 101`$。
- **边界 3 · 跨格式信息守恒边界**：`RDKit → Meeko` 模板导出（`50/50`）、`OpenFF Interchange` 跨引擎导出（`86/86`）、`mmCIF` 原生解析与规范 CIP 编码处于**保语义安全区**；原始 `PDBQT`、无 `CONECT` `PDB`、依赖原子序的局部 SMILES 手性标记及混用 `auth_seq_id`/`label_seq_id` 处于**必然有损投影区**。
- **边界 4 · 安全加速三区相图（Regime I / II / III）**：下表将全部实测加速方案按**可认证性等级**划定清晰边界——既证明高吞吐与零静默损坏在 Regime I/II 中完全兼得，也如实标明 Regime III 的不可认证红线。

### 2.2 三区安全加速相图实证总表

| 安全区等级 | 引擎与安全加速处方 | 显式对照基线 | 实测中位加速比 | 能耗 / 额外开销 | 边界核验结果 | 证书 / 数据表 |
| :---: | :--- | :--- | :---: | :---: | :--- | :--- |
| **Regime I**<br>确定性/代数安全 | **MACE-OMOL-0 `0.3.18`** (`cuEq` + 全量 FP64 读出) | `MACE-Torch 0.3.18` FP64 Eager（960 原子 480 步 NVE） | **`23.62×`** | **`-0.013%`**（vs FP32 cuEq） | `40/40` 水合簇 `<0.01 kcal/mol`（MAE `0.000778`），零 ULP 量化 | [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) |
| **Regime I**<br>确定性/代数安全 | **OpenMM `8.4`** (`mixed` 精度积分) | `OpenMM 8.4` 同起态 `double` 精度（`1UBQ` 3 副本 NVE） | **`16.25×`**（保留 `88.4%` `single` 速度） | — | 能量漂移较 `single` 降 **`126.3×`**（`2,148.67 -> 17.01 kJ/mol/ns`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) |
| **Regime I**<br>确定性/代数安全 | **GPU4PySCF `1.9.4`** (默认流 FP64 密度拟合) | `PySCF 2.15.1` 32 核 CPU (`OMP=32`，B3LYP/ωB97X-D) | **`10.26×`** `[8.55, 10.97]` | 热态 DF `3.62×–10.96×` | `0/104` 构象/互变异构排序翻转；`ΔE <= 4.11e-10 Eh` | [CERT-GPU4PYSCF](evidence/certificates/CERT-GPU4PYSCF-FP64-EXACT.json) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) |
| **Regime I**<br>确定性/代数安全 | **MACE-MP-0** (`cuEq` + 双槽 `--guard` 编译) | `MACE-Torch 0.3.17` `e3nn 0.4.4` FP32 同批量 | **`8.73×`** `[5.75, 8.93]` | 能耗 **`-88.71%`** | `60/60` 主客体抵消校验 `0` 残差 | [CERT-MACE](evidence/certificates/CERT-MACE-GUARDED-COMPILE.json) · [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) |
| **Regime I**<br>确定性/代数安全 | **MACE-OFF23** (`cuEq` + FP64-E0 读出) | `MACE-Torch 0.3.17` FP64 Eager（977 原子 480 步 NVE） | **`5.90×`**（常驻 **`9.48×`**） | **`+0.098%`**（vs FP32 cuEq） | MAE `10.8872 -> 0.000204 kcal/mol`（降噪 `53,396×`，`40/40` 通过） | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [TABLE_05](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md) |
| **Regime I**<br>确定性/代数安全 | **Uni-Dock `1.2.0`** (`OMP=1` 序列表 + 4×MPS) | 官方 `Uni-Dock 1.2.0` 单进程同批 64 | **`2.66×`** `[2.66, 2.66]` | 能耗 **`-57.64%`** | `7,168/7,168`（3HTB）与 `5/5`（LIT-PCBA）SHA-256 逐位一致 | [CERT-UNIDOCK](evidence/certificates/CERT-UNIDOCK-OMP1-4XMPS.json) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) |
| **Regime I**<br>确定性/代数安全 | **Chai-1 `0.6.1`** (常驻缓存 + 2×MPS + `mmCIF` 直读) | 官方 `chai_lab 0.6.1` 默认单进程重载 | **`1.71×`** `[1.57, 1.85]` | 能耗 **`-14.04%`** | 修复 `30/30` 定宽 PDB 截断，精度在参考波动界内 | [CERT-CHAI1](evidence/certificates/CERT-CHAI1-CACHED-LOW-2XMPS.json) |
| **Regime I**<br>确定性/代数安全 | **GROMACS `2026.4`** (固定 `72³` PME + 4×MPS) | 官方 `GROMACS 2026.4` 默认自动 PME 单进程（`1UBQ`） | **`1.68×`** `[1.67, 1.69]` | 能耗 **`-11.76%`** | `80/80` worker 哈密顿量参数 100% 锁定，IQR 收窄 `55×` | [CERT-GROMACS](evidence/certificates/CERT-GROMACS-FIXED-PME-4XMPS.json) · [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) |
| **Regime I**<br>确定性/代数安全 | **Boltz-2 `2.2.1`** (精确图捕获) / **BoltzGen `0.3.2`** (原生修复) | 官方各自默认 Eager / CLI 基线 | **`1.42×`** / **`1.13×`** | 能耗 **`-18.17%`** / **`-4.92%`** | `Boltz-2` 坐标逐位一致；`BoltzGen` `192/192` CIF 逐字节一致 | [CERT-BOLTZ2](evidence/certificates/CERT-BOLTZ2-EXACT-GRAPH.json) · [CERT-BOLTZGEN](evidence/certificates/CERT-BOLTZGEN-EXACT-NATIVE.json) |
| **Regime II**<br>预言机守卫安全 | **单配体手性/辅因子/掩码选择性回退** (`det_select` + $`\Phi_{\text{chem}}/\Phi_{\text{meta}}`$) | `Boltz-2` 确定性全引导基线（60 实例 / 金属蛋白 66 例） | **`1.173×`** | 探针 `1.57 ms/例`（手性）/`3.8–6.8 μs/例`（金属/掩码） | 22 策略中唯一 `60/60` 零手性/化学/尾错且逐位一致；`33/33` 缺辅因子与 `11/11` 掩码 100% 检出 | [TABLE_05](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md) · [TABLE_11](evidence/tables/TABLE_11_W9_METAL_COVALENT_RESISTANCE.md) |
| **Regime III**<br>非可认证红线区 | **无参考代理守卫的多链低精度扩散** (`Boltz-2` FP8/BF16-medium，15 多链复合物 × 2 种子) | 驻留 FP32 参考 | 种子 `12011` `-33.1%` 耗时 / `-32.4%` Wh | — | **边界证伪**：规则冻结至新种子 `12012` 后漏检 `8K4Q` 样本 0 塌缩（`30/51 -> 0/51`、`pLDDT 86.92`），证明无参考代理尚不可宣称跨种子认证 | [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) · [W11](dossiers/W11_gnina_abag_fp8_tail.md) |

---

## 3. 行业正面核验、工程最佳样板与校准边界（Credit-First Controls）

为确保图谱客观平衡并明确标注各主流包已验证的安全能力，以下**正面核验与校准对照**与故障边界同等呈现：

- **已验证的最佳工程样板**：`OpenFF Interchange 0.5.5`（`Sage 2.3.0`）在 `86/86` 配体上实现 OpenMM 与 GROMACS 单点能量一致（匹配 `fudgeQQ` 精度后 `<2.47e-7 kJ/mol`）；`AIMNet2 0.2.6` 原生 FP64 原子基底读出架构天然通过 `40/40` 水合簇（`<0.01 kcal/mol`，`3.94×` NVE）；`Meeko` 模板还原实现 `50/50` 无损化学图恢复；`OpenFE` RBFE 网络规划器自动中和 `10/10` 电荷变化对并通过 `305/305` `RDKit 2026.9.3` 上游测试。
- **已验证的确定性与原生契约范围**：`AutoDock Vina 1.2.7` 在 `180/180` 跨核数测试中 100% 位一致；`GNINA 1.3.3` 固定命令重打分实现 `2,560/2,560` 完全可复现；`PoseBusters 0.7.0` 在带参考配体的 `redock` 模式下精准拦截 `42/42` 错误立体异构体；`Protenix` 原生 `covalent_bonds` 完整写出 `30/30` 可被 Gemmi 读回的 CIF 共价边；`Chai-1` 在 8 例主金属蛋白复合物中达成 `40/40` 供体距离合格。
- **校准阴性对照（不夸大问题外延）**：8 个 `TDC` ADMET 基准（`29,058` 条）仅检出 `6` 组严格单有机母核跨划分重叠，5 种子随机森林未见一致指标虚高；`W9` 三引擎合计 `120` 个临床耐药突变体主姿势中 `0/120` 出现 `<2.2 Å` 严重侧链碰撞（不构成训练集记忆的直接证据）；`CycPeptMPDB-4D` 在 `7,034,650` 次四面体手性核查中为 `0` 翻转；`Uni-Dock 1.2.0` 已修复 `1.1.0` 的 `<-100 kcal/mol` 大环胶水打分爆炸与 `512k` 格点上限。

---

## 4. 论文蓝图、12 张可读主表与 125 份 SHA-256 原始资产索引

### 4.1 论文蓝图与十二张可读汇总主表

- **NCS 论文架构与主图规划**：[manuscript/OUTLINE_ATLAS.md](manuscript/OUTLINE_ATLAS.md)（完整章节流、Fig 1–6 相图与边界曲线设计、Extended Data 映射及审稿人建设性回应预案）
- **总索引与 125 份 SHA-256 原始数据目录**：[TABLE_00 总目与原始文件目录](evidence/tables/TABLE_00_INDEX_AND_RAW_CATALOG.md) · [raw_table_manifest.csv](evidence/tables/raw_table_manifest.csv) · [RAW_TABLES_SHA256SUMS](evidence/tables/RAW_TABLES_SHA256SUMS)（`125/125 OK`）
- **生态体量与 Wave 1–3 主汇总表（Markdown + 42 份 CSV）**：
  - [TABLE_01 · 12 类核心静默故障分类台账](evidence/tables/TABLE_01_MASTER_FAULT_TAXONOMY.md) · [TABLE_02 · L1/L2 编译器、MACE-OFF23、OpenFold3/cuEq 与 QM](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md)
  - [TABLE_03 · L3 共折叠手性、PoseBusters/AF3 边界与 FairChem UMA](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md) · [TABLE_04 · L4/L5 虚拟筛选、大环、管线接缝、MD、OpenFE 与 CycPeptMPDB-4D](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md)
  - [TABLE_05 · 认证加速证书、W1 22 策略实时帕累托与四阶段对照](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md) · [TABLE_06 · 34 工具实时社区体量、产业口碑与安全运行价值](evidence/tables/TABLE_06_COMMUNITY_ADOPTION_AND_IMPACT.md)
  - [TABLE_07 · W6 MACE-OMOL-0、AIMNet2 与 GPU4PySCF 1.9.4](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) · [TABLE_08 · W7 Chemprop 2.3.1、OpenFF/NAGL 0.6.1 与 ProLIF/MDAnalysis](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md)
  - [TABLE_09 · W8 真实 LIT-PCBA、12 对同源对映体与 Foundry RFD3/RF3](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) · [TABLE_10 · W10 力场移植、GROMACS HMR、OpenFE 与 15 靶标 LIT-PCBA/TDC](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md)
  - [TABLE_11 · W9 金属蛋白、FDA 共价药与临床耐药突变](evidence/tables/TABLE_11_W9_METAL_COVALENT_RESISTANCE.md) · [TABLE_12 · W11 GNINA 1.3.3、Ab-Ag 诱饵与多链 FP8 2-Seed 帕累托](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md)

### 4.2 分轮实证档案与运行时契约库

- **生态体量与分轮档案**：[IMPACT-01 34 工具生态体量与工程价值](dossiers/IMPACT-01_community_adoption_and_debug_value.md) · [W1](dossiers/W1_cofold_tail_and_stereo.md) · [W2](dossiers/W2_chem_docking_decision_impact.md) · [W3](dossiers/W3_mlip_qm_compiler_precision.md) · [W4](dossiers/W4_md_fep_dataset_hygiene.md) · [W6](dossiers/W6_omol_aimnet2_gpu4pyscf.md) · [W7](dossiers/W7_chemprop_openff_mdanalysis_prolif.md) · [W8](dossiers/W8_real_activity_and_rfd3_rf3.md) · [W9](dossiers/W9_metal_covalent_resistance.md) · [W10](dossiers/W10_ff_conversion_openfe_datasets.md) · [W11](dossiers/W11_gnina_abag_fp8_tail.md)
- **运行时契约与复现设施**：[`src/aidd_integrity/contracts/`](src/aidd_integrity/contracts/) · [`src/aidd_integrity/accel/tiered_runner.py`](src/aidd_integrity/accel/tiered_runner.py) · [49 项单元/集成测试](tests/) · [本地禁发 MRE 索引（42 份）](upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md) · [离线复现胶囊清单](repro/capsule_manifest.json)

---

## 5. 离线复核与一键验真（无需 GPU 与外网）

```bash
# 1. 重编译 12 张可读主表并校验 125 份原始数据 SHA-256
python3 scripts/build_readable_tables.py
(cd evidence/tables && shasum -a 256 -c RAW_TABLES_SHA256SUMS)

# 2. 运行 49 项契约与框架测试、核心台账复算及四阶段战役核验
PYTHONPATH=src python3 -m pytest -q
PYTHONPATH=src python3 repro/check_evidence.py
PYTHONPATH=src python3 repro/scripts/run_public_campaign_eval.py --check

# 3. 运行 Tier-1 校验、隐私/品牌防火墙扫描（0 违例）与 5 项诊断探针
PYTHONPATH=src python3 scripts/verify_all.py

# 4. 一键离线胶囊验收
make -C repro check PYTHON=python3
```
