# W20 — Round-8 活跃供应链静默失效的端到端下游决策影响与公网暴露率档案

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round-8 活跃供应链候选池 (`NC-455`–`NC-501`)](NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md) · [汇总表 `TABLE_20`](../evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md) · [机器可读汇总 CSV](../evidence/tables/table_20_r8_downstream_summary.csv) · [原始数据包 `supplementary_w20/`](../evidence/supplementary_w20/README.md) · [完整 6 主线技术报告](../evidence/supplementary_w20/reports/w20_r8_downstream_report.md)

---

## 一、研究范围与配对反事实原则

继 W19 对第六轮核心工具（`NC-355`–`NC-414`）完成端到端下游反事实量化之后，W20 针对第八轮新纳入的 **2025–2026 活跃开源供应链旗舰缺陷（`24` 个 `NC` 编号）** 构建了六条纯 CPU 配对反事实基准（合计 **`141,710` 条活体实测数据行**），并同步开展覆盖 **`18` 条单关键词查询、`356` 个独立公开 GitHub 仓库**（排除上游与作者仓库）的只读暴露率普查。

每组实验严格保持输入数据集、随机种子、模型超参、力场与物理参数完全一致，仅切换“未守卫的上游 `HEAD` 默认路径”与“最小不变量修复/守卫参考路径”，并如实报告未翻转决策或与旧版不同的阴性边界结果。

---

## 二、六条配对反事实轨道核心实测结论

1. **轨道 1 · `PyTorch Geometric (PyG)` 分子图往返与手性药物筛选（`NC-490`, `NC-491`）**：
   - 在 **ChEMBL 37 `198` 种 FDA 批准手性小分子药物**（`603` 个手性中心）上，默认 `from_smiles → to_rdmol` 反转 `33/603`（`5.47%`）中心、影响 `24/198`（`12.12%`）药物（3D 构象重生成中位 RMSD `1.344 Å`、MMFF94 绝对能差中位数 `5.373 kcal/mol`、形状 Tanimoto 降至 `0.554`）；在 **ChEMBL 35 `30` 对真实 `E/Z` 烯烃异构体**（含己烯雌酚）上，直接 InChIKey **`30/30`（`100%`）合并**。
   - 在人 D₃ 多巴胺受体、SERT 与 β₂-AR 真实同测定对映体测试集（`290` 对，训练集 `5,046 / 2,385 / 522` 分子）上，D₃ 回归虽维持高整体秩相关（ρ = 0.999792）且前 20% 列表未变，但 **Top-10 优先合成清单换出一个席位**：参考路径入选的 `CHEMBL1079824`（同测定 `CHEMBL1107667` 实测 pKᵢ = 9.50）被 `CHEMBL1081580`（实测 pKᵢ = 7.30，效价低 **`158.49×`**）替代；在真实手性口袋对接子集上，**`7/14`（`50%`）对映体对发生排序翻转**。
2. **轨道 2 · `OpenADMET-Models` & `scikit-fingerprints` 验证泄漏与指标极性反转（`NC-500`, `NC-501`, `NC-488`, `NC-489`）**：
   - `OpenADMET ScaffoldSplitter` 在 10 种子三向切分中令 **`52.50%`** 的验证集分子与训练集共享 Murcko 骨架；5 折交叉验证直接输出取反 RAE，导致按“越小越好”排序直接选中**均值基线**而非随机森林。
   - **诚实阴性边界**：单独修复内层骨架分组改变了 `4/10` 次验证选型，但在共同数据重拟合后上游胜者未在这 4 次中落后；`scikit-fingerprints` 整数 `test_size` 静默扩至 `2.0×` 并在计数 Tanimoto 适用域中将查询距离塌缩为 `0.0`。
3. **轨道 3 · `LAMMPS` 软核炼金 MD 与重启自由能偏差（`NC-461`, `NC-462`, `NC-463`）**：
   - `NC-461`（r-RESPA 外层遗漏 1–4 `factor_lj`）在真实软核显式动力学中令二面角 gauche 构象布居系统性偏低 **`5.238` 个百分点**；`NC-463`（Class II `PairIJ` 重启丢相互作用）引入 **`+8.31948 kcal/mol`** 的热力学积分自由能偏差；`NC-462` 在固定 λ = 0.5 切换 Ewald 劈分参数产生 **`-6.9017 kcal/mol`** BAR 偏移（**诚实边界**：完整 λ ∈ [0, 1] 充电 TI 差值的置信区间包含零）。
4. **轨道 4 · `gufe` 金属价态改写与 `cinnabar` FEP 基准统计失真（`NC-464`–`NC-466`, `NC-468`）**：
   - **`7/7` 个真实 RCSB Fe(II) 金属蛋白体系**经 `gufe.ProteinComponent` 导入后均静默多出 **`+1 e`** 净电荷；`SmallMoleculeComponent` 序列化抹除 `E/Z` 烯烃双键构型。
   - `cinnabar` 在 **`12/12`** 组完全相同的 FEP 预测对照上误判统计显著（`p = 0`）；对含多重复边基准图反转行序令 **`60/113`（`53.1%`）** 个热力学环闭合质检判定发生翻转（单次无重复边图倒序对照保持零变化）。
5. **轨道 5 · `PLINDER` 跨集泄漏漏检与 `openmm-ml` 混合势自由能偏差（`NC-498`, `NC-499`, `NC-473`, `NC-474`）**：
   - `PLINDER` 上三角跨集配体相似度表在 **`65/322`** 次真实近邻上明确报低数值，使高相似配体漏过防泄漏阈值；缺电荷列 `2Y4I` 派生输入静默产出中性 `[MgH2]`（另实测 `28` 个原始 RCSB 条目为未知电荷符号对照）。
   - `openmm-ml` 在固定盐对 MM 端点复现 **`-260.504 kJ/mol`** 偏移，在真实神经势肽显式水 ML/MM 配对热力学积分中测得 **`-3.594 kcal/mol`** 偏差。
6. **轨道 6 · `deeptime` 动力学特征选型与 `MatterSim` / `Orb` / `NequIP` 批处理塌缩（`NC-469`, `NC-470`, `NC-472`, `NC-496`, `NC-484`, `NC-486`, `NC-478`）**：
   - `deeptime` 截断单模 TICA VAMP-2 评分改变 **`3/24`** 次固定时滞键长特征选择（主链扭转角时滞排序稳定）；`MatterSim` `multithreading=1` 原地改写调用者坐标，导致直接导出后 **`15/16`（`93.8%`）** 分子的最低能构象选择发生改变；**诚实阴性对照**：官方 `OrbMol-v2` 权重在电离和质子化对照中正确刷新了状态。

---

## 三、公网 GitHub 代码暴露率普查（`18` 条单关键词查询 · `356` 个独立公网仓库）

完整明细及 Wilson 95% 置信区间见 [`evidence/supplementary_w20/ds_w20_r8_github_exposure_census.csv`](../evidence/supplementary_w20/ds_w20_r8_github_exposure_census.csv)：
- **`PyTorch Geometric`**：`from_smiles` 检出 `1,324` 份公开 Python 文件，抽检 `26/40`（**`65.0%`**）未设手性奇偶保护；`to_rdmol` 检出 `59` 份文件，抽检 **`24/24`（`100.0%`）** 未设防。
- **`LAMMPS`**：`lj/cut/coul/long/soft` 检出 `3,680` 份公开文件，抽检 `11/26`（**`42.3%`**）同时调用长程 kspace 或 r-RESPA。
- **`OpenFE` 生态与 `openmm-ml`**：`openmm-ml createMixedSystem` **`39/39`（`100.0%`**，`114` 文件）；`cinnabar FEMap` **`20/25`（`80.0%`**，`77` 文件）；`gufe SmallMoleculeComponent` **`18/30`（`60.0%`**，`268` 文件）与 `ProteinComponent` **`22/38`（`57.9%`**，`150` 文件）。
- **MLIP / 等变底座 / 动力学 / 基准**：`ORBCalculator` `40/40`（`519` 文件）、`NequIPCalculator` `39/39`（`501` 文件）、`MatterSimCalculator` `40/40`（`453` 文件）、`e3nn matrix_to_angles` `40/40`（`399` 文件）、`deeptime TICA .score()` `12/12`（`270` 文件）与 `reactive_flux` `11/11`（`43` 文件）、`PLINDER` `14/14`（`192` 文件）抽检暴露率均为 **`100.0%`**。
