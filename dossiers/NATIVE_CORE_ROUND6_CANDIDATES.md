# Round-6 High-Impact Core Ecosystem Candidate Pool (`NC-355` – `NC-414`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round 1 (`NC-01`–`NC-31`)](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round 2 (`NC-32`–`NC-132`)](NATIVE_CORE_ROUND2_CANDIDATES.md) · [Round 3 (`NC-133`–`NC-228`)](NATIVE_CORE_ROUND3_CANDIDATES.md) · [Round 4 (`NC-229`–`NC-279`)](W18_round4_ecosystem_expansion_and_probebench.md) · [Round 5 (`NC-280`–`NC-354`)](NATIVE_CORE_ROUND5_CANDIDATES.md) · [W19 端到端下游决策影响与公网暴露率档案](W19_round6_downstream_decision_impact.md) · [TABLE_19 汇总表](../evidence/tables/TABLE_19_R6_DOWNSTREAM_DECISION_IMPACT.md) · [Round-6 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r6.csv) · [85 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv)

本档案汇集第六轮聚焦**“高引用、默认主路径、大影响面”**的深度源码与活体 CPU 复现结果：在剔除全部前序已录代码位置以及 4 项依赖特定输入/评分约定的边界条目后，净新增 **60 项截至 `2026-12-31` 在最新上游主分支 `HEAD` 仍未修复、0 匹配开放 Issue/PR 且进程以 `exit 0` 退出的静默科学计算失效（`NC-355`–`NC-414`）**，首次完整覆盖此前库内零记录的 4 大高引用结构生物学基础软件（**`PyMOL Open-Source`**、**`Foldseek`**、**`MMseqs2`**、**`DSSP / mkdssp 4.6.1`**）并深度覆盖 **`GROMACS 2026.4`**、**`OpenMM 8.4/8.6`**、**`AmberTools cpptraj`**、**`ParmEd`**、**`OpenFE`**、**`OpenMMTools`**、**`RDKit 2026.09` C++ 核心**、**`ASE 3.30`**、**`MDAnalysis 2.11`**、**`MDTraj 1.11`**、**`OpenFF Interchange`**、**`ProLIF`** 以及 **`OpenFold3`**、**`Protenix`**、**`Boltz-2`**、**`BoltzGen`**、**`RF3 (Foundry)`**、**`Chemprop v2`** 的高频核心路径。

本轮同时严格分列 **`14` 项已有上游开放 Issue/PR 对照项（`ISS-42`–`ISS-55`）**、**`3` 项已安装正式版触发但上游主分支已修复的版本对照项（`INST-13`–`INST-15`）**，以及 **`16` 组实测通过的清白阴性对照（`NEG-70`–`NEG-85`）**。

**六轮累计总表规模（6 大类别 × 19 种模式 + 87 款组件清单）**：
- **被测软件与公开基准总数（补充表 S0）**：**`87` 款**（新增 `SW-84` `PyMOL Open-Source`、`SW-85` `Foldseek`、`SW-86` `MMseqs2`、`SW-87` `DSSP / mkdssp` 及原始文献 `[S97]–[S100]`）；
- **补充表 S1 全量明细**：**`515` 条**（其中 **`442` 项**最新 `HEAD` 未修 = `28` 项主干跨工具/加速接缝 + **`414` 项**源码级取证；另含 `3` 项极端边界与 `70` 项第六类版本滞后/已登记公开缺陷）；
  - 按六大类别分布：`C1` `173` 项（`64/87` 款，`73.6%`）· `C2` `82` 项（`38/87` 款，`43.7%`）· `C3` `87` 项（`45/87` 款，`51.7%`）· `C4` `71` 项（`36/87` 款，`41.4%`）· `C5` `32` 项（`19/87` 款，`21.8%`；其中公式错误 `M15` 由 `3` 项翻倍至 `6` 项）· `C6` `70` 项（`35/87` 款，`40.2%`）；
- **补充表 S2 正/阴性参考基线**：**`105` 项**（`20` 项跨栈标杆 + `85` 项底层清白阴性对照）。

---

## 一、Round 6 最具代表性 Top-18 高影响面教科书标本（建议优先评审入正文/扩展数据）

| 编号 | 层级归类 | 权威软件与版本 | 默认/高频触发路径与极简根因（均 `HEAD` 未修、0 Open Issues） | 活体 `exit 0` 定量破坏 |
| :--- | :--- | :--- | :--- | :--- |
| `NC-355` | `C5 / M16` | **`Foldseek`** `HEAD` | `easy-multimersearch --format-output` 仅在三项阈值之和 `> 0` 时调用 `ComplexFilter`，否则对显式请求的 5 个多聚体指标填数值 `0` | 血红蛋白二聚体 `4HHB` 自比（真值全为 `1.000`）默认输出 **`0, 0, "0", "0", 0`**（双向覆盖率、逐链 TM 与界面 lDDT 全归零） |
| `NC-358` | `C5 / M15` | **`Foldseek`** `HEAD` | AVX2 `KabschFast` 已返回 RMSD，`--exact-tmscore 1` 再次除以对齐长度并开方 `sqrt(rmsd0 / n_ali8)` | `1L2Y` 模型 1 vs 10（精确 Kabsch RMSD `0.8144 Å`）报 **`0.2018 Å`**（**低估 `75.22%`**，精确吻合 `sqrt(0.8144/20)`） |
| `NC-362` / `NC-363` | `C5 / M15` | **`Foldseek`** `HEAD` | 默认近似 TM-score 跨放大搜索尺度 `d0` 取最大值不重算；多聚体 `qchaintms` 对短查询链套用目标链长 `d0(146)` | `1L2Y` 报 `0.8773` 超出同对齐数学上界 **`≤ 0.8174`**；`4HHB` 35 残基片段报 **`0.913` vs 真值 `0.566`** 误过 `0.80` 门槛 |
| `NC-356` / `NC-365` | `C1 / M01` · `C2` | **`MMseqs2`** `HEAD` | `msa2profile --msa-type 1` 用首行查询长度充当全表扫描上限，小写插入挤掉 C 端匹配列；`--match-ratio` 判据正反写反 | 3 条同源行各丢 `8` 个末端匹配残基致 **`7/20` 共识位点改变**；收紧 `--match-ratio` `0.2 → 0.8` 反而多留 `8` 个缺口列 |
| `NC-357` / `NC-359` / `NC-360` | `C1 / M01` | **`PyMOL Open-Source`** `3.2 / HEAD` | 二维 SDF 读写丢弃楔线手性字段；mmCIF/PDB 往返丢失非标配体键级；无显式氢 MOL2 提前返回跳过 `N.4 → +1` | 布洛芬 `(R)/(S)` 对映体往返坍缩为同一种未知构型；厄洛替尼炔键变单键且 `h_add` **多加 4 个氢**；乙酰胆碱季铵正电荷 **`+1 → 0 e`** |
| `NC-368` / `NC-373` | `C2 / M07` · `C3 / M08` | **`GROMACS`** `2026.4 / main` | **`gmx bar`** 二分求根区间把正反向功同号合并而非对反向功取负；`-b` 平衡截断保留每个前序重启文件末帧 | `DPDP` 正反向互换竟同报 **`+7.2550 kJ/mol`**（精确解 `∓0.3784`，对称零自由能也双向报 `+2.115`）；`-b 100` 前缀分段致结果翻号（`-0.333 → +0.746 kJ/mol`） |
| `NC-375` / `NC-380` | `C3 / M08` | **`GROMACS`** `2026.4 / main` | `gmx rmsf` 对轨迹做整分子还原却未还原拆箱参考结构；`gmx cluster -dista` 用分析组与输出组并集算距离矩阵 | 同构型跨箱参考使最大偏离暴增 **`50.8×`**（`0.053 → 2.695 nm`）；仅把聚类输出组由 Cα 改全原子，聚类数由 **`2` 变 `5`（`0.07 nm` 下 `2 → 20` 簇）** |
| `NC-369` / `NC-371` | `C1 / M03` | **`ParmEd`** `4.3.1 / HEAD` | 跳过 GROMACS `[ constraints ]` 及连带 9 项非键排除；将 GROMOS 组合规则 1 `(C6, C12)` 当 `(sigma, epsilon)` 读入 | `Ala3` 丢失 `3/3` 约束与 `9` 项排除致单点能暴增 **`+23,640.44 kJ/mol`**；GROMOS 甲烷–水排斥力归零（`2.7e-14` vs `-206.9 kJ/mol/nm`） |
| `NC-370` / `NC-372` | `C2 / M07` | **`OpenFE` & `OpenMMTools`** `HEAD` | `OpenFE` 混合拓扑按类名存字典覆写前序 `HarmonicBondForce`；`OpenMMTools` 1–4 异常搬入非周期 `CustomBondForce` | 加入独立约束力致 `OpenFE` 丢弃 **`32/33` 条肽键**（`1,039 kJ/mol/nm` 受力错）；`OpenMMTools` 跨箱折回使全耦合端点漂移 **`-4.664 kJ/mol`** |
| `NC-374` / `NC-381` / `NC-382` | `C3 / M08` · `C1` · `C4` | **`OpenMM`** `8.4–8.6 / master` | Reference 平台覆盖同键非键偏移量；PDB/PDBx 写出丢弃环肽头尾闭环键；`addSolvent(numAdded)` 跳过终态周期碰撞过滤 | 拆分电荷/ε 偏移量偏 `-2.074 kJ/mol` 与 CPU 平台分叉；`cyclo(Gly)6` 闭环键断成 `23/24`；水合跨箱 O–O 碰撞 `0.143 nm`（`+32,447 kJ/mol`） |
| `NC-376` / `NC-377` / `NC-378` | `C3 / M08` · `C2` | **`AmberTools cpptraj`** `6.24 / HEAD` | `nativecontacts reference` 清空成像类型；`hbond` 重叠供/受体掩码漏扫纯供体→双角色对；水分子前置卡死默认迭代器 | 跨箱 `TZ2` 丢失 **`18/18` (100%)** 原生接触；扩增供体掩码反让 `DPDP` 氢键从 `47` 骤降至 **`2`**；结晶水前置丢光 `5/5` 肽内氢键 |
| `NC-385` / `NC-386` / `NC-389` | `C1 / M01` · `C3 / M08` | **`RDKit`** `2026.09.3 / HEAD` | `AssignBondOrdersFromTemplate` 留存目标 `NoImplicit=True`；`TautomerEnumerator` 复制旧描述符缓存；`Crippen` 缓存漏 `includeHs` 键 | 肾上腺素/氟西汀变成**缺氢中性氮自由基**；对乙酰氨基酚 `MolLogP +0.65 / TPSA +3.49 Å²`；利多卡因默认 `MolLogP` 报 **`-0.213` vs 真值 `+2.584`** |
| `NC-384` / `NC-391` / `NC-392` | `C1 / M01` · `C4 / M11` | **`ASE`** `3.30.0 / HEAD` | LAMMPS `reduce_cell=True` 周期折回速度矢量；`IdealGasThermo.get_entropy()` 默认 `units.bar` 当帕斯卡；POSCAR `sort=True` 漏排速度 | 水分子动能暴增 **`38,116×`**（`0.045 → 1,719.8 eV`）；298 K 理想气体 `T·ΔS` 偏 **`+0.663 eV`（`+15.29 kcal/mol`）**；POSCAR 动能翻 `3×` |
| `NC-387` / `NC-388` | `C2 / M06` · `C1 / M03` | **`MDTraj` & `OpenFF Interchange`** `HEAD` | `MDTraj compute_contacts(contacts='all')` 只生成同链对；`Interchange.to_lammps()` 硬编码 `0.8333` 覆盖自定义 `scale14=0.5` | HIV 蛋白酶二聚体 `1HVR` 漏掉 **`114/114` (100%)** 跨链界面接触；LAMMPS 1–4 静电能偏 **`+161.96 kJ/mol`** |
| `NC-390` / `NC-395` / `NC-398` | `C1` · `C3 / M08` · `C2` | **`MDAnalysis`** `2.11.0 / HEAD` | `WaterBridgeAnalysis` 用 `(resname, resid)` 合并跨段水；`HBA.count_by_time()` 重采样重复计数；`fit_rot_trans(plane='xy')` 裁欧拉角 | 跨段同编号水伪造 100% 虚构水桥；重采样氢键翻倍（`[14,7,14]` vs `[7,7,7]`）；平面叠合偏 `8.7°`、坐标偏 `1.72 Å` |
| `NC-401` / `NC-406` | `C1 / M01` · `C3 / M08` | **`Boltz-2` & `BoltzGen`** `2.2.1 / HEAD` | SMILES 金属离子经蛋白元素表查找将 `Na/Ca` 写成 `N/C`；`ConfidenceHeads` 未把 padding 移出界面接触矩阵 | 钠盐/钙离子写出为氮/碳；固定坐标与 logits 下仅补 **2 个零掩码 padding token**，界面 `complex_iplddt` 从 **`0.8997` 跌至 `0.8193`** |
| `NC-403` / `NC-404` / `NC-405` | `C1` · `C2 / M06` | **`RF3 (Foundry)` & `Protenix`** `HEAD` | `RF3` 置信度残基号用全局 token 计数且合并有向 PAE；`Protenix` 对无局部帧靶标配体双向套 `has_frame` 掩码 | `RF3` `1BNA`/`1UBQ` **100/100 残基号全错位**并抹去 `8.25 Å` 方向 PAE；`Protenix` 将肌红蛋白 `306/306` 有效蛋白–O2 PAE 算成 **`NaN`** |
| `NC-414` / `NC-412` / `NC-413` | `C3 / M08` · `C4 / M11` | **`Chemprop v2`** `HEAD` | 种子采样器原地打乱共享 `self.idxs` 视图；共形校准选错 `k+1` 阶统计量；`PlattCalibrator` 原地修改 float32 真值标签 | 交错迭代丢弃 `5/20` 分子（仅 `15` 唯一分子）；置信区间展宽 `0.18`；`106/106` 分类真值被原地改写污染后续评测 |

---

## 二、Round 6 四大集群分项汇总（完整源码取证报告见 `r6_reports/`，全量明细见 CSV）

1. **结构搜索、可视化与二级结构基础巨头（`NC-355`–`NC-367`，`13` 项活体未修 + `1` 项开放 Issue `ISS-42` + `4` 组阴性对照 `NEG-70`–`73`）** — [完整取证报告](../evidence/native_core_hunt/r6_reports/report_struct_search_viz.md)：
   - `Foldseek`（5 + `ISS-42` `alntmscore = 1.022 > 1.0`）、`PyMOL Open-Source`（4）、`MMseqs2`（2）、`DSSP / mkdssp 4.6.1`（2）。
2. **核心分子动力学、拓扑转换与自由能引擎（`NC-368`–`NC-383`，`16` 项活体未修 + `2` 项开放 Issue `ISS-43`–`44` + `1` 项已修 `INST-13` + `4` 组阴性对照 `NEG-74`–`77`）** — [完整取证报告](../evidence/native_core_hunt/r6_reports/report_md_fep_engines.md)：
   - `GROMACS 2026.4`（4 + `INST-13` CPU FEP shift virial）、`OpenMM 8.4/8.6`（4 + `ISS-43` Reference 三斜近邻表）、`AmberTools cpptraj`（4）、`ParmEd`（2）、`OpenFE`（1 + `ISS-44` Gapsys 软核曲率）、`OpenMMTools`（1）。
3. **化学信息学、原子模拟与轨迹分析基石（`NC-384`–`NC-400`，`17` 项活体未修 + `3` 项开放 Issue `ISS-45`–`47` + `1` 项已修 `INST-14` + `4` 组阴性对照 `NEG-78`–`81`）** — [完整取证报告](../evidence/native_core_hunt/r6_reports/report_rdkit_ase_traj.md)：
   - `ASE 3.30`（6 + `INST-14` `NoseHooverChainNVT` 晚赋动量归零）、`RDKit 2026.09.3`（4 + `ISS-45` UFF 距离矩阵缓存、`ISS-47` 互变异构预筛非幂等）、`MDAnalysis 2.11`（3）、`MDTraj 1.11`（1 + `ISS-46` `soft_min` 溢出归零）、`OpenFF Interchange 0.5.5`（1）、`ProLIF 2.2.3`（1）。
4. **2025–2026 旗舰 AI 共折叠与分子机器学习（`NC-401`–`NC-414`，`14` 项活体未修 + `8` 项开放 Issue `ISS-48`–`55` + `1` 项已修 `INST-15` + `4` 组阴性对照 `NEG-82`–`85`）** — [完整取证报告](../evidence/native_core_hunt/r6_reports/report_ai_cofold_design.md)：
   - `RF3 (Foundry)`（4 + `ISS-53` `chain_ptm` 实存平均 pLDDT）、`OpenFold3`（3）、`Chemprop v2`（3 + `ISS-54` NaN 计正类、`ISS-55` 多任务混合 `R²=0.972`）、`Protenix`（2 + `ISS-48`–`49`）、`Boltz-2` & `BoltzGen`（2 + `ISS-50`–`51` + `INST-15`）、`Chai-1`（`ISS-52`）；另严格剔除 4 项依赖特定输入/评分约定的敏感边界项以防成果通胀。

---

## 三、Round 6 新增 16 组实测清白参考基线与阴性对照（`NEG-70` – `NEG-85`，表 S2 累计 `105` 项）

- **`NEG-70`–`NEG-73`（结构搜索/可视化/DSSP）**：`PyMOL` 刚体 `rms/align/super`（`0.0 Å`）与单球 SASA 解析一致至 `7.3e-5 Å²`；`Foldseek` 1/8 线程一致与 `qtmscore/ttmscore/lddt = 1.000`；`MMseqs2` 1/8 线程字节一致与 A3M 投影；`mkdssp 4.6.1` `1CRN` 46 残基 φ/ψ 精确至 `0.049°` 及 `3/3` 二硫键零误报。
- **`NEG-74`–`NEG-77`（MD 与自由能核心）**：`GROMACS` `distance` 误差 `< 0.5 ULP`；`OpenMM` 氢质量重分配总质量精确守恒至 `10⁻⁶ Da`；`AmberTools LEaP → ParmEd → OpenMM` 与 `SANDER 24` 全分项能量逐位吻合；`OpenFE` 合并单力对象后 33/33 键端点误差 `2.5e-13 kJ/mol`。
- **`NEG-78`–`NEG-81`（化学信息学与轨迹分析）**：`RDKit` `64/64` 原子排列药盐标准化保手性与独立 UFF 梯度误差 `2.4e-8 kcal/mol/Å`；`ASE` `UnitCellFilter`/`FrechetCellFilter` 力残差 `< 1e-9 eV` 与 NVE 动量 `< 1.6e-14`；`MDAnalysis`/`MDTraj` 精确 Kabsch RMSD、无跳解包 MSD 与多线程叠加一致；`OpenFF Interchange → OpenMM` `20/20` 电荷与 `40/40` 1–4 缩放零偏差。
- **`NEG-82`–`NEG-85`（旗舰共折叠与 ADMET）**：`OpenFold3` 注释 SDF 往返 `3/3` 药物电荷手性无损；`Protenix & OpenFold3` 全局 pTM 与 float64 解析核误差 `1.2e-8`；`Boltz-2` 44 原子配体 pLDDT mmCIF 缩放零误差；`Chemprop v2` 常规有限标签 z-score 误差 `8.88e-16` 与 `296/296` 键特征精确匹配 RDKit。
