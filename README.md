# 在现代 AI 药物研发工具链中统一计算完整性与系统效能

**目标期刊**：*Nature Computational Science*（Article / Resource）  
**覆盖生态体量（实时 API 核验）**：**34 个**主流 AIDD 引擎、质检门禁与公开基准；累计 OpenAlex 引用 **`152,076`**（保守下界）、领域专用 PyPI 月下载 **`9,496,241`**（另含 PyTorch `56,162,352`/月）、领域 GitHub Stars **`50,913`**（另含 PyTorch `106,366`）  
**实证证据规模**：**11 轮**独立实证审计（`W1`–`W11`）、**12 张**可读主汇总表（`TABLE_00`–`TABLE_12`，含 42 份配套 CSV）、**125 份** SHA-256 校验原始数据（`154.8 MB`）、**7 份**机器可核验等价性证书、**42 份**本地最小复现程序（预印本前禁发，详见 [EMBARGOED_UNTIL_PREPRINT.md](upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)）

---

## 1. 高危静默计算完整性缺陷总览（`exit code 0` 且颠覆研发决策）

> 下表仅列已在公开晶体、FDA 批准药物、真实湿实验活性基准（`LIT-PCBA` / 同体系酶学 IC₅₀）或公开力场体系上实证复现的严重缺陷。所有案例均以 `exit code 0` 正常结束且未抛异常。末二列“损失预估”按制药工业通行单价口径估算（外包小分子合成与单点酶学测定约 `$1k–$3k`/化合物、蛋白/结合体表达与 SPR 约 `$200–$800`/序列、主流 GPU 算力约 `$2–$4`/GPU·h，仅计直接研发资源与周期损耗，不外推至临床终局）。

| 层级 | 受影响主力工具与版本 | 触发条件 | 实测研发决策与数值损坏 | 零报错掩蔽机制 | 受影响的研发情景和损失预估 | 主表与档案 |
| :---: | :--- | :--- | :--- | :--- | :--- | :--- |
| **L1** | **PyTorch `2.11.0+cu128` (`torch.compile` / Inductor)** | 单图变长归约（`scatter_add_` / `index_add_` / `scatter_reduce_`） | `8/20` 主客体结合能配对非零抵消（偏离实测红线 `360×`）；单图非 2 幂输入累加幽灵填充项 | 自动微分梯度误差精确为 `0.0`，通过全部力/梯度单测 | **MLIP 结合能重打分与主客体热力学排序**：按偏差能差误删先导同系物或错选构象；单项目返工 `1–2 周`、浪费 `5–15` 个合成名额（约 `$10k–$45k`） | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [W3](dossiers/W3_mlip_qm_compiler_precision.md) |
| **L1** | **GPU4PySCF `1.9.4` (vs PySCF `2.15.1`)** | 默认流 SCF 收敛后，首次解析梯度迁至非阻塞 CuPy 流 | 氟尿嘧啶互变异构体解析梯度静默偏移 **`-51,289` 至 `-81,844 Eh/bohr`**（`20/20` 独立新进程复现） | SCF 能量已收敛（`<3.5e-11 Eh`），梯度返回有限实数且 `exit 0` | **高通量 QM 几何优化、扭转扫描与 MLIP 训练集生成**：污染整批 QM 力标签或使构象优化炸散，需全量重算并重训力场（浪费 `100–1,000+ GPU·h`、延期 `2–4 周`） | [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) · [W6](dossiers/W6_omol_aimnet2_gpu4pyscf.md) |
| **L1** | **OpenFold3 + cuEquivariance `0.14.1`** | 序列长度跨越 `L=100 -> 101`（含确定性模式） | `L<=100` `dBias` `0/30` 漂移，`L>=104` **`30/30`** 非确定性漂移；`100->101` 补齐导致前向偏移 `0.03125` | 后端静默由 PyTorch 切换至 cuEq，无切换告警 | **药企私有靶点微调与跨长序列消融实验**：长短序列桶不可复现且混淆模型对比，导致多轮微调与超参排障无效（单次微调浪费 `200–1,000 GPU·h`、`1–3 周`） | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [W1](dossiers/W1_cofold_tail_and_stereo.md) |
| **L2** | **MACE-OFF23 / MACE-OMOL-0 (`0.3.17` / `0.3.18`)** | 40 个水合 FDA 药物簇与 960–977 原子显式水 NVE 动力学（默认 FP32） | 全电子 `e0` 耗尽尾数（`1 ULP = 1.4413 kcal/mol`）：OFF23 MAE `10.89`（`39/40 >1`）；OMOL `0.3.17` MAE `6.23`（`35/40 >1`）；`480/480` 步能量晶格量化 | 朴素节点捷径在 OMOL `28/28` 带电簇爆炸至 `2,376 kcal/mol`；全量 FP64 读出修复至 `40/40 <0.01` | **显式溶剂 ML/MM 结合能与构象应变打分**：`6–11 kcal/mol` 级噪声完全淹没先导化合物 `1–2 kcal/mol` 真实活性差，导致整轮先导优化排序失效（`10–30` 化合物错配，约 `$20k–$80k`、`3–6 周`） | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) |
| **L2** | **Boltz-2 `2.2.1`（多链低精度 FP8 E4M3）** | 15 个多链复合物（含 `Ab-Ag`）Pairformer 转移层降为 FP8 | 中位 `ΔDockQ` 仅 `0.0119`，但 `1AHW` Top-1 接触从 **`64/73` 归零至 `0/73`**（`DockQ 0.8068 -> 0.0147`，`LRMSD 41.83 Å`） | 塌缩构象仍报 `pLDDT 85.64`、`ipTM 0.7252`；汇总中位指标完全掩盖尾部崩塌 | **高通量抗体/多链蛋白复合物量化筛选**：尾部靶标界面的高置信假阳性直接进入表位设计或亲和力成熟，整条管线方向跑偏（`20–50` 突变体表达与 SPR 约 `$10k–$40k`、`4–6 周`） | [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) · [W11](dossiers/W11_gnina_abag_fp8_tail.md) |
| **L3** | **Boltz-2 `2.2.1` / Chai-1 `0.6.1` / Protenix `2.0.0` + PoseBusters `0.7.0` + AF3 评估器** | 12 对真实同体系对映体活性悬崖（`11.5×–437.5×` IC₅₀）与磷手性/E-Z 药物 | 默认配置在 `W1` 错翻 `63%–70%`，在 `W8` 将 **`12/12`** 对映体对压成同一手性；即使 Stage-1 引导达 `0/120` 错，Boltz-2 Stage-2 亲和力仍二次翻转 **`72/120`**（固定裁剪反事实 `120/120` 逐位不变） | `PoseBusters` 前瞻模式跳过身份校验，放行 `44/44`（`mol`）与 `51/68`（`dock`）错手性；AF3 漏检 `5/5` 磷手性前药与 `2/2` E/Z | **手性药物构效关系（SAR）与不对称合成决策**：误将弱活性对映体（distomer）或错构型前药排入合成，单批 `10–20` 个手性分子合成/拆分成本约 `$30k–$100k`、直接损失 `1–2 个月` 迭代周期 | [TABLE_03](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) |
| **L3** | **Boltz-2 `2.2.1` / Chai-1 `0.6.1` / Protenix（耐药 / 共价 / 金属蛋白）** | 8 对临床耐药突变、6 个 FDA 共价药、11 个 `Zn/Mg/Heme` 金属蛋白 | **耐药**：`BTK C481S` 将弱 `21×` 的 `ibrutinib` 排成强 `~10×`（双种子复现，压过 `pirtobrutinib`）；`MET D1228V` `>2,500×` 悬崖仅测出 `+0.010`。<br>**共价**：Stage-2 关闭引导重翻 `13/30`（s42）/`10/30`（s2026）；Boltz-2/Chai-1 CIF 写出 `0/30` 显式共价键；Protenix 静默忽略 `bondedAtomPairs`（`30/30` 脱开）。<br>**金属**：`11/11` 亲和力头将直接辅因子–配体对掩码置零（平移 `20 Å`，`22/22` 头不变）；`3NXU` 漏血红素侵占卟啉腔（`RMSD 6.56 Å`）反获 `2.97×` 强分 | `BTK C481S` 两药均 `pLDDT > 98`、`ipTM > 0.99`、`5/5 dock` 通过；`3NXU` 缺血红素 `5/5 dock` 通过（补回血红素跌至 `0/5`）；共价翻转姿势仍达 `pLDDT 91.83`、`ipTM 0.949` | **肿瘤耐药二代药选型、共价抑制剂设计与金属酶/CYP 代谢评估**：耐药突变选错推进化合物会错过真正克服耐药的骨架；共价加合物手性洗白与 CIF 断键误导弹头取向及下游 MD；金属酶/CYP 漏辅因子或掩码失效使 `Fe/Zn/Mg` 螯合优化全失真（单项目直接损毁 `$50k–$200k` 合成与细胞耐药株测定预算、`2–3 个月`） | [TABLE_11](evidence/tables/TABLE_11_W9_METAL_COVALENT_RESISTANCE.md) · [W9](dossiers/W9_metal_covalent_resistance.md) |
| **L3** | **Chemprop `2.3.1`** | 50 个 FDA 药物等效 SMILES 置换与 20 对镜像对映体预测 | 编码 SMILES 顺序相关的 `CW/CCW`：`132/250` 等效输入改特征（`401/815` 标签），单药漂移达 `1.311` MolLogP / `89.78 Å²` TPSA，推翻 `21/25` 与 `24/25` 种子 Top-10；**`11/20`** 镜像对映体特征完全坍缩 | 空 SMILES 亦 `exit 0` 输出有限虚构预测值，无告警 | **药企多任务 ADMET 过滤与成药性初筛**：同一分子经不同库导出 SMILES 即改变过滤结论，错杀优质苗头或放行高毒/低溶假阳性（大库每轮筛选错排 `5%–20%` 候选，后续 ADME 体外测定损耗 `$15k–$60k`、`2–4 周`） | [TABLE_08](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md) · [W7](dossiers/W7_chemprop_openff_mdanalysis_prolif.md) |
| **L3** | **FairChem UMA (`881a9a2`) / AIMNet2 `0.2.6` / OpenFF NAGL `0.6.1`** | 生理 pH 7.4 带电药物（38–50 药）势能、构象排序与电荷 | UMA 忽略 `initial_charges`，使 `33/50` 错设电荷 `0`、`24/50` 成非法奇电子单重态；**AIMNet2** 复用实例将前一相反电荷药物电荷静默串扰至 **`38/38`** 后续药（缺省电荷翻转 `7/38` 对）；NAGL `14/2,748` 原子偏离 ELF10 `>0.10 e`（最高 `0.432 e`），非 DGL CUDA `0/80` 失败 | UMA `50/50` 接受 `spin=0`；AIMNet2 计算器复用不清空缓存电荷且 `exit 0` | **生理 pH 下可电离药物的批量构象能排序与自动力场参数化**：近七成可电离临床药（胺类/羧酸/磷酸）在错误电荷下打分，AIMNet2 批处理循环静默污染整批结果，致盐桥结合模式与 FEP 电荷失真（批处理全量作废、需返工 `1–3 周`） | [TABLE_03](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) · [TABLE_08](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md) |
| **L4** | **Uni-Dock `1.2.0` / AutoDock Vina `1.2.7`** | 真实 `LIT-PCBA`（`TP53`/`MTORC1`/`PKM2`）与 3HTB 虚拟筛选 | `main.cpp:993-1005` 注释 `std::sort` 致默认 `OMP=6` 在 `60/60` `LIT-PCBA` 对中改变 Top-25 活性列表（`EF1%` 波动 `2×–3×`，`MTORC1` Top-25 活性 `0` vs `4`，含 8 例空输出）；断环非活性大环 `SID 144206778`（切口 `5.787 Å`）在 `TP53` `5/5` 排 **`#1/1,064`** | 同种子、同命令、同硬件 `exit 0`，多线程解析竞态打乱 RNG 队列 | **千万至亿级虚拟筛选（HTS 替代）买样决策**：Top-25 至 Top-100 购买清单剧烈抖动甚至被断环大环霸榜，买回一批无活性假阳性化合物（单轮采购 `50–200` 分子 + 初筛约 `$15k–$60k`、`4–8 周`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) |
| **L4** | **GNINA `1.3.3` / OpenBabel `3.1`–`3.2` / ProLIF `2.2.3`** | `3,608` 条真实 `LIT-PCBA` 构象重打分与 `861` 路相互作用指纹 | GNINA 直喂 `PDBQT` 凭 4 个芳碳类型将 `PKM2` 非活性体从 `#95` 推至 `#10`；GNINA 自导 SDF 清零 **`833/833`** 电荷；外部 `OpenBabel` 将 `TP53` CNNscore Top-100 活性体**腰斩**（`8 -> 4`，Jaccard `0.3986`）；无 `CONECT` PDB 使 `ProLIF` 静默抹除 **`11/11`（100%）`HBDonor`** | OpenBabel 对 `[C+0]/[C-0]` 静默偏移 `±1e`（`83/83`）；全流程 `exit 0` 且零告警 | **对接后 3D-CNN 重打分与关键氢键/盐桥药效团过滤**：关键氢键与盐桥特征被静默清零、命中富集率直接折半，淘汰真实活性苗头并误买惰性分子（单轮错配采购与复测约 `$10k–$50k`、`3–6 周`） | [TABLE_08](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md) · [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) |
| **L4** | **Foundry `1.0.0` (`RFD3`/`RF3`) / LigandMPNN / BindCraft / ipSAE / Protenix** | 从头结合体设计、蛋白–配体反折叠与接口打分 | `RFD3` 同一 contig 在 **`10/10`** 晶体上从 PDB 与 mmCIF 静默选中**不同蛋白片段**（误差达 **`17.565 Å`**）；`RF3` 逆序批处理令 `29/30` 漂移 `>2 Å`（`5/6` Top-1 翻转）；`LigandMPNN` 抹除 `10/10 -> 0/10` 配体原子；`ipSAE` 篡改 `23,387/23,736` PAE 单元；`Ab-Ag` `Boltz-2` `ipTM >= 0.70` 放行 `12/20` 错配诱饵 | 无越界异常、无索引告警，`Protenix` 非确定性复跑翻转 `12/435` 对 `Ab-Ag` `ipTM` | **一次性生物大分子/蛋白结合体湿实验下单（15–100 条序列）**：靶向错位表位、脱配体反折叠或被高 `ipTM` 诱饵占满名额，整批基因合成、表达纯化与 SPR 测定直接报废（单批 `$15k–$80k`、`4–8 周`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) · [TABLE_12](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md) |
| **L5** | **ParmEd `4.3.1` / AmberTools `24.8` / GROMACS `2026.4` / OpenMM `8.4` / MDAnalysis `2.11.0`** | AMBER→GROMACS 移植、GAFF2 赋参、内置 HMR、显式水 MD 与 PBC | `ParmEd` 塌缩 `ff19SB` CMAP 污染 **`258/280`** 项（`+16.14 kcal/mol`）；**`parmchk2 -s gaff2`** 在 **`582/2,368`（24.6%）** 随机退回 `GAFF1`（`55/74` 药偏离 `>1 kcal/mol`，最高 `-50.14`）；**`GROMACS 2026.4` 内置 HMR** 在 **`614.97–627.67 K`** 启动（`12/12`）；`MDAnalysis` 仍留 `11/51`（`21.57%`）零指纹帧 | `parmchk2` 与 `grompp` 均为 `exit 0`、0 警告；HMR 过热 `2 ps` 内被控温器掩蔽 | **长时显式水 MD 稳定验证与跨引擎力场微扰（RBFE 前置）**：错力场、初始热冲击破坏蛋白构象或把稳定结合的先导分子误判为解离而丢弃，整批集群轨迹作废（单项目浪费 `500–5,000 GPU·h`、返工 `2–6 周`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) · [TABLE_08](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md) · [TABLE_10](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md) |
| **L5** | **OpenFE `1.13.2` / 15 靶标 `LIT-PCBA` / `CycPeptMPDB-4D`** | 工业级 RBFE 准备、虚拟筛选评测与环肽 4D 训练集 | JACS `thrombin` 轻链残基倒序致拉出 5 条 `4.99–7.06 Å` 肽键（**`+746,506 kJ/mol`**，11 配体/14 边）；2D `LoMap` 永久翻转 `p38` 手性（`60/60` 帧）；`LIT-PCBA`（`2,808,770` 条）含 **`92`** 个同异构 SMILES 标签直接矛盾；`CycPeptMPDB-4D` 含 **`100`** 条 `2-Nal`/`1-Nal` 区域异构错配与 `215` 条 `-10.0` 截尾 | 100 条环肽错配保持分子式与重原子数一致，绕过常规校验脚本 | **FEP 精准先导优化排序、算法选型基准与环肽基座模型训练**：错误受体与断手性映射直接扭曲 ΔΔG 合成决策（单系列合成错配 `$30k–$120k`）；污损公共基准导致团队误选过拟合模型或训出带结构错标的环肽预测器（延期 `1–3 个月`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) · [TABLE_10](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md) |

---

## 2. 统一认证系统加速 × 零静默决策损坏（$`(\epsilon, \Phi)`$ 实证前沿）

通过将五类领域语义不变量契约（$`\Phi_{\text{chem}}, \Phi_{\text{phys}}, \Phi_{\text{num}}, \Phi_{\text{meta}}, \Phi_{\text{det}}`$）下沉至运行时门禁，并与三级认证执行引擎协同，以下全部加速配置均在显式基线下达到可核验完整性边界：

| 引擎与认证配置 | 显式对照基线 | 实测中位加速比 | 能耗 / 额外开销 | 完整性核验结果 | 证书 / 数据源 |
| :--- | :--- | :---: | :---: | :--- | :--- |
| **MACE-OMOL-0 `0.3.18` (cuEq + 全量 FP64 读出)** | `MACE-Torch 0.3.18` FP64 Eager（960 原子 480 步 NVE） | **`23.62×`** | **`-0.013%`** 步耗时开销（vs 原始 FP32 cuEq） | `40/40` 水合簇 `<0.01 kcal/mol`（MAE `0.000778`），消除全部 ULP 量化 | [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) |
| **GPU4PySCF `1.9.4` (默认流 FP64 DF)** | `PySCF 2.15.1` 32 核 CPU (`OMP=32`，B3LYP/ωB97X-D) | **`10.26×`** `[8.55, 10.97]` | 热态 DF `3.62×–10.96×` | `0/104` 构象/互变异构排序翻转；`ΔE <= 4.11e-10 Eh` | [CERT-GPU4PYSCF](evidence/certificates/CERT-GPU4PYSCF-FP64-EXACT.json) · [TABLE_07](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md) |
| **MACE-MP-0 (cuEq + 双槽 `--guard` 编译)** | `MACE-Torch 0.3.17` `e3nn 0.4.4` FP32 同批量 | **`8.73×`** `[5.75, 8.93]` | 能耗 **`-88.71%`** | `60/60` 主客体抵消校验 `0` 残差（修复 Inductor 单槽丢掩码） | [CERT-MACE](evidence/certificates/CERT-MACE-GUARDED-COMPILE.json) · [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) |
| **MACE-OFF23 (cuEq + FP64-E0 读出)** | `MACE-Torch 0.3.17` FP64 Eager（977 原子 480 步 NVE） | **`5.90×`**（常驻图 **`9.48×`**） | **`+0.098%`**（vs 原始 FP32 cuEq） | MAE 由 `10.8872` 降至 `0.000204 kcal/mol`（`53,396×` 降噪，`40/40` 通过） | [TABLE_02](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md) · [TABLE_05](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md) |
| **OpenMM `8.4` (`mixed` 精度 NVE)** | `OpenMM 8.4` 同起态 `double` 精度（`1UBQ` 3 副本） | **`16.25×`**（保留 `88.4%` `single` 速度） | — | 能量漂移相对 `single` 压低 **`126.3×`**（`2,148.67 -> 17.01 kJ/mol/ns`） | [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) |
| **Uni-Dock `1.2.0` (`OMP=1` 序列表 + 4×MPS)** | 官方 `Uni-Dock 1.2.0` 单进程同批 64 | **`2.66×`** `[2.66, 2.66]` | 能耗 **`-57.64%`** | `7,168/7,168`（3HTB）与 `5/5`（LIT-PCBA）SHA-256 逐位一致 | [CERT-UNIDOCK](evidence/certificates/CERT-UNIDOCK-OMP1-4XMPS.json) · [TABLE_09](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md) |
| **GROMACS `2026.4` (固定 `72³` PME + 4×MPS)** | 官方 `GROMACS 2026.4` 默认自动 PME 单进程（`1UBQ`） | **`1.68×`** `[1.67, 1.69]` | 能耗 **`-11.76%`** | `80/80` worker 哈密顿量参数 100% 锁定，IQR 收窄 `55×` | [CERT-GROMACS](evidence/certificates/CERT-GROMACS-FIXED-PME-4XMPS.json) · [TABLE_04](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md) |
| **Chai-1 `0.6.1` (常驻缓存 + 2×MPS + mmCIF 修复)** | 官方 `chai_lab 0.6.1` 默认单进程重载 | **`1.71×`** `[1.57, 1.85]` | 能耗 **`-14.04%`** | 修复 `30/30` 定宽 PDB 导出截断，精度维持在参考波动界内 | [CERT-CHAI1](evidence/certificates/CERT-CHAI1-CACHED-LOW-2XMPS.json) |
| **Boltz-2 `2.2.1` (精确图捕获 / W1 `det_select`)** | 官方 `Boltz-2 2.2.1` Eager / 确定性全引导基线 | **`1.42×`**（图）/ **`1.173×`**（`det_select`） | 图能耗 **`-18.17%`**；探针 `1.57 ms/例` | `det_select` 为 22 策略中唯一 `60/60` 零手性/化学/尾错且逐位一致配置 | [CERT-BOLTZ2](evidence/certificates/CERT-BOLTZ2-EXACT-GRAPH.json) · [TABLE_05](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md) |
| **BoltzGen `0.3.2` (原生精确修复)** | 官方 `boltzgen 0.3.2` 默认 CLI（64 设计） | **`1.13×`** `[1.13, 1.13]` | 能耗 **`-4.92%`** | 修复 `105/800` CIF/CSV 错配与 `638/800` B-factor 错写，`192/192` CIF 逐字节一致 | [CERT-BOLTZGEN](evidence/certificates/CERT-BOLTZGEN-EXACT-NATIVE.json) |

---

## 3. 校准阴性对照与诚实能力边界

1. **多链低精度扩散的跨种子认证极限（`W11`）**：在种子 `12011` 上将 15 个多链复合物违例压至 `0/15`（耗时 `-33.1%`、能耗 `-32.4%`）的无参考启发式回退规则，冻结至新种子 `12012` 后漏检了 `8K4Q` 样本 0 塌缩（接触 `30/51 -> 0/51`、`DockQ 0.558 -> 0.005`、`pLDDT 86.92`），表明多链低精度扩散尚不能仅靠无参考代理指标宣称跨种子零违例保证。
2. **临床耐药非记忆对照（`W9`）**：三引擎（Boltz-2 / Chai-1 / Protenix）合计 `120` 个突变体主姿势中，`0/120` 出现 `<2.2 Å` 严重突变侧链碰撞；结果实证揭示的是亲和力头排序失真与悬崖漏检，而非直接证明训练集记忆。
3. **跨引擎与确定性正面核验（`W2`/`W4`/`W6`/`W10`/`W11`）**：`OpenFF Interchange 0.5.5`（`Sage 2.3.0`）`86/86` 配体跨 OpenMM/GROMACS 误差 `<2.47e-7 kJ/mol`；`GNINA 1.3.3` 固定命令重打分 `2,560/2,560` 可复现；`AutoDock Vina 1.2.7` `180/180` 位一致；`AIMNet2 0.2.6` 原生 FP64 读出 `40/40` 水合簇通过；`OpenFE` RBFE 规划器自动中和 `10/10` 电荷变化对且通过 `305/305` `RDKit 2026.9.3` 测试；8 个 `TDC` ADMET 基准（`29,058` 条）仅 6 组严格单母核跨划分重叠且 5 种子随机森林未见一致指标虚高；`CycPeptMPDB-4D` 在 `7,034,650` 次四面体手性核查中为 `0` 翻转。

---

## 4. 可读主表、实证档案与复现资产索引

### 4.1 十二张可读汇总主表与 SHA-256 原始数据总目（`evidence/tables/`）

- **总索引与原始表目录**：[TABLE_00 汇总总目与 125 份原始文件目录](evidence/tables/TABLE_00_INDEX_AND_RAW_CATALOG.md) · [raw_table_manifest.csv](evidence/tables/raw_table_manifest.csv) · [RAW_TABLES_SHA256SUMS](evidence/tables/RAW_TABLES_SHA256SUMS)（`125/125 OK`）
- **Wave 1 基础与生态总表**：
  - [TABLE_01 · L1–L5 主缺陷分类法（12 类）](evidence/tables/TABLE_01_MASTER_FAULT_TAXONOMY.md)
  - [TABLE_02 · L1/L2 编译器、MACE-OFF23、OpenFold3/cuEq 与 GPU4PySCF](evidence/tables/TABLE_02_L1_L2_COMPILER_MLIP_QM.md)
  - [TABLE_03 · L3 共折叠手性、PoseBusters/AF3 盲区与 FairChem UMA](evidence/tables/TABLE_03_L3_COFOLD_STEREO_CHEM_SEAMS.md)
  - [TABLE_04 · L4/L5 虚拟筛选、大环、流水线接缝、MD、OpenFE 与 CycPeptMPDB-4D](evidence/tables/TABLE_04_L4_L5_VS_MD_FEP_DATASET.md)
  - [TABLE_05 · 认证加速证书、W1 22 策略实时帕累托与四阶段对照](evidence/tables/TABLE_05_PARETO_CERTIFICATES_AND_CAMPAIGN.md)
  - [TABLE_06 · 34 工具实时社区体量、产业口碑与 Debug 价值矩阵](evidence/tables/TABLE_06_COMMUNITY_ADOPTION_AND_IMPACT.md)
- **Wave 2 & Wave 3 专项深度实证表**：
  - [TABLE_07 · W6 MACE-OMOL-0、AIMNet2 与 GPU4PySCF 1.9.4](evidence/tables/TABLE_07_W6_OMOL_AIMNET2_GPU4PYSCF.md)
  - [TABLE_08 · W7 Chemprop 2.3.1、OpenFF/NAGL 0.6.1 与 ProLIF/MDAnalysis](evidence/tables/TABLE_08_W7_CHEMPROP_OPENFF_MDA_PROLIF.md)
  - [TABLE_09 · W8 真实 LIT-PCBA 富集、12 对同源对映体与 Foundry RFD3/RF3](evidence/tables/TABLE_09_W8_REAL_ACTIVITY_RFD3_RF3.md)
  - [TABLE_10 · W10 ParmEd/AmberTools/GROMACS HMR、OpenFE 与 15 靶标 LIT-PCBA/TDC](evidence/tables/TABLE_10_W10_FF_CONVERSION_OPENFE_HYGIENE.md)
  - [TABLE_11 · W9 金属蛋白、FDA 共价药与临床耐药突变](evidence/tables/TABLE_11_W9_METAL_COVALENT_RESISTANCE.md)
  - [TABLE_12 · W11 GNINA 1.3.3、Ab-Ag 诱饵与多链 FP8 2-Seed 帕累托](evidence/tables/TABLE_12_W11_GNINA_ABAG_FP8_PARETO.md)

### 4.2 分轮深度档案与核心运行时源码

- **生态体量与总分类**：[IMPACT-01 34 工具社区采纳与 Debug 价值](dossiers/IMPACT-01_community_adoption_and_debug_value.md) · [AUDIT-00 主缺陷分类法](dossiers/AUDIT-00_master_taxonomy.md) · [findings_ledger.json](evidence/findings_ledger.json)
- **W1–W11 实证档案**：[W1 共折叠手性与帕累托](dossiers/W1_cofold_tail_and_stereo.md) · [W2 化学接缝与虚拟筛选](dossiers/W2_chem_docking_decision_impact.md) · [W3 Inductor 与 MACE-OFF23](dossiers/W3_mlip_qm_compiler_precision.md) · [W4 CycPeptMPDB-4D 与 MD/OpenFE](dossiers/W4_md_fep_dataset_hygiene.md) · [W6 OMOL/AIMNet2/GPU4PySCF](dossiers/W6_omol_aimnet2_gpu4pyscf.md) · [W7 Chemprop/NAGL/ProLIF](dossiers/W7_chemprop_openff_mdanalysis_prolif.md) · [W8 LIT-PCBA/对映体/Foundry](dossiers/W8_real_activity_and_rfd3_rf3.md) · [W9 金属蛋白/共价/临床耐药](dossiers/W9_metal_covalent_resistance.md) · [W10 力场移植/HMR/OpenFE/数据卫生](dossiers/W10_ff_conversion_openfe_datasets.md) · [W11 GNINA/Ab-Ag/FP8 尾部](dossiers/W11_gnina_abag_fp8_tail.md)
- **单缺陷专报（`BUG-01..07`）**：[BUG-01](dossiers/BUG-01_inductor_scatter_xmask.md) · [BUG-02](dossiers/BUG-02_unidock_omp_race.md) · [BUG-03](dossiers/BUG-03_posebusters_prospective_stereo.md) · [BUG-04](dossiers/BUG-04_post_af3_chiral_defaults_and_af3_eval.md) · [BUG-05](dossiers/BUG-05_fairchem_uma_charge_spin_parity.md) · [BUG-06](dossiers/BUG-06_mace_off23_fp32_mantissa_and_e3nn.md) · [BUG-07](dossiers/BUG-07_ligandmpnn_bindcraft_openfe_pipeline_gaps.md)
- **运行时契约与认证调度库**：[`src/aidd_integrity/contracts/`](src/aidd_integrity/contracts/) · [`src/aidd_integrity/accel/tiered_runner.py`](src/aidd_integrity/accel/tiered_runner.py) · [单元测试（49 项）](tests/) · [本地禁发 MRE 索引（42 份）](upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md) · [离线复现胶囊清单](repro/capsule_manifest.json)

---

## 5. 离线复核与一键验真（无需 GPU 与外网）

```bash
# 1. 重编译 12 张可读汇总表并校验 125 份原始数据 SHA-256
python3 scripts/build_readable_tables.py
(cd evidence/tables && shasum -a 256 -c RAW_TABLES_SHA256SUMS)

# 2. 运行 49 项单元/契约测试、核心台账复算与四阶段战役核验
PYTHONPATH=src python3 -m pytest -q
PYTHONPATH=src python3 repro/check_evidence.py
PYTHONPATH=src python3 repro/scripts/run_public_campaign_eval.py --check

# 3. 运行 Tier-1 校验、隐私/品牌防火墙扫描（0 违例）与 5 项运行时诊断探针
PYTHONPATH=src python3 scripts/verify_all.py

# 4. 一键离线胶囊验收（含图源重算检查）
make -C repro check PYTHON=python3
```
