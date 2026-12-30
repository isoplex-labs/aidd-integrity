# Round-2 Full-Stack Silent-Failure Candidate Pool (`NC-32` – `NC-132`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [首轮 31 项档案](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round-2 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r2.csv) · [35 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv) · [证据包说明](../evidence/native_core_hunt/README.md)

本档案汇集第二轮深度筛选的 **101 项全新、活体 CPU 复现（`exit 0`）、截至 `2026-12-30` 在最新上游 `HEAD` 仍未修复** 的静默科学计算失效候选（与首轮 `NC-01`–`NC-31` 合并共 **`132` 项**），严格排除 `W1`–`W18` 既有条目、已在上游 `HEAD` 修复的 `5` 项安装版旧问题（`INST-01`–`INST-05`）及已有上游开放 Issue 的 `3` 项（`ISS-01`–`ISS-03`），并同步补充 `19` 项新阴性对照（累计 `35` 项）。

---

## 一、跨两轮精选 Top-16 教科书级标本（建议优先评审是否吸纳入文）

为契合 *Nature Computational Science* `Analysis`“立领域地图、不做报菜名”的定位，下面从 `132` 项候选池中按 **工具影响力 × 跨层代表性 × 机理简洁度** 挑出可直接强化正文“四条底层原则”的 `16` 项最高光标本：

| 编号 | 对应原则 | 工具与版本 | 极简根因（均未在 `HEAD` 修复） | 活体 `exit 0` 定量杀伤力 |
|---|---|---|---|---|
| `NC-33` | 原则二（生成与打分对齐） | **`Boltz-2` `2.2.1`** | `ContactPotential` 软最小梯度符号把 `-` 写成 **`+`**（`potentials.py:162–166`） | **主动把最近配体原子推离口袋**（`λ=1.2` 真梯度 `+1.4458` vs Boltz `-0.3300`，`cos=+0.2639`） |
| `NC-32` | 原则二（生成与打分对齐） | **`Boltz-2` `2.2.1`** | 有缺口模板忽略 `template_en`/`query_en`（`featurizerv2.py:1801–1822`） | `15/15` 未对齐 N 端残基被强套 `template_mask=True`，**`CA` 漂移 `11.40 Å`**、`14/15` 氨基酸身份错位 |
| `NC-34` | 原则一（跨软件信息无损） | **`IPSAE`** (`Boltz-2` & `AF3`) | 剔除配体/离子链后直接用 `enumerate(unique_chains)` 索引完整 `pair_chains_iptm`（`ipsae.py:508–567`） | `A=蛋白1, B=ATP, C=蛋白2`（真 `A-C=0.12`）：**Boltz 与 AF3 双模式均把非结合 `A-C` 报成 `0.910` (`+0.790` 假阳性)** |
| `NC-35` | 原则二（生成与打分对齐） | **`Chai-1` `0.6.1`** | 含 DNA/RNA 约束时 `G→GLY` 抛 `AssertionError` 被裸 `except Exception` 吞掉（`restraint_context.py:113–126`） | 仅加 1 条 DNA 约束即**静默清空 100% 全部约束（含所有合法蛋白–蛋白约束）** |
| `NC-37` | 原则二（生成与打分对齐） | **`RFdiffusion3` `0.1.0`** | `get_clash_metrics` 漏判 `chain_id`（`design_metrics.py:61`） | 两条同号 `1..20` 链在 **`0.05 Å`** 处完全重叠，竟报告 **`0` 侧链冲突、`0` 主链冲突** |
| `NC-41` | 原则二/三 | **`RDKit` `2026.09.3`** | `MMFF/Nonbonded.cpp:338` 向量化循环用 **`return;`** 代替 `continue;` | 遇 1 对重合原子即把其余所有原子非键梯度清零，**`+497,503 kcal/mol` 碰撞二聚体返回 `CONVERGED` (`0.0000 Å` 未动)** |
| `NC-43` | 原则一/二 | **`RDKit` `2026.09.3`** | `AlignMolecules.cpp` 加权 RMSD 除以 `N` 而非 `sum(weights)` | 归一化权重（`sum=1`）把 **4.58×** 大偏移低估成 `< 1 Å`（`0.227` vs `1.042 Å`）；质量加权高估 **2.93×** |
| `NC-44` | 原则三 | **`RDKit` `2026.09.3`** | 2026 新参数 `RANDOM_COORDINATE_EMBEDDING` 漏同步 12 处下游 `useRandomCoords` 判断 | 静默无视 `SetCoordMap` 骨架约束，塞来昔布偏移 **`9.98–10.20 Å`**（旧参数 `0.000 Å`） |
| `NC-49` | 原则一（跨软件信息无损） | **`Meeko` `0.9.0`** | `--config_preset vina` 配置合并 `HD` 氢，而 Vina 靠 `HD` 识别受体氢键供体 | 预置激酶 `1iep` 受体 **`470 → 0` 全部极性氢键供体被删光**；阴离子 `[N-]` 药丢 `vina_acceptor` |
| `NC-65` | 原则一（跨软件信息无损） | **`OpenFF Toolkit` `0.19.1`** | `are_isomorphic` 把 `and` 写成 **`or`**（`molecule.py:2104`），跳过所有非 MDL 芳香键的键级比对 | 两个不同价键异构体判成 `== True`（**`ΔE = +35.50 / +39.13 kcal/mol`**），卟啉重排错 **`+16.41 kcal/mol`** |
| `NC-76` | 原则三 | **`GROMACS` `2026.4`** | `trjconv -dump` 落近前一帧时跳过 `-pbc/-center`，且选子集时混拷**下一帧坐标**进前一帧盒/时间 | `-dump 0.45 Backbone` 标称 `t=0.40 ps`，实为 **`t=0.60 ps` 坐标**（RMSD 错 **`24.41 Å`**）配 `t=0.40` 盒 |
| `NC-77` | 原则一/四 | **`GROMACS` `2026.4`** | `gmx wham -if` 用 `kJ/mol/rad` 力除以 `kJ/mol/deg²` 力常数（漏 `180/π` 换算） | 二面角/键角伞形采样位移被放大 **`57.3×`**，用户定界下静默输出 `50/50` 有限假 PMF（错 **`9.38 kcal/mol`**） |
| `NC-78` | 原则一（跨软件信息无损） | **`GROMACS` `2026.4`** | 新内置 `amber19sb.ff` 把晶体离子硬编码为 `*_opc`，无视 `-water tip3p/spce` | 晶体离子与 `genion` 缓冲离子在同盒用相差 **`19×–53×`** 的 LJ 力场（**`ΔLJ = +6.31 kcal/mol`**） |
| `NC-84` | 原则一（跨软件信息无损） | **`OpenMM` `8.4 / 8.6.1`** | `CMAPTorsionGenerator` 在首尾环肽接缝重复添加并颠倒 `(φ, ψ)` | 环六肽 `(ALA)6` 冒出 **8 个 CMAP（应为 6）**，错 **`±4.4 kJ/mol`** |
| `NC-90` / `NC-92` | 原则一/二 | **`Kartograf` & `Lomap 3.3`** | `Kartograf` 断键过滤漏掉环开裂；`Lomap` 手性修剪只算重原子度 `>2` | 开环 FEP 飙至 **`+2.27×10⁹ kcal/mol`**；`(R)→(S)` 布洛芬以 `0.8187` 获映射且 OpenFE `λ=1` 永久锁死在错误手性 |
| `NC-103` / `NC-111` | 原则一/二 | **`ASE 3.30` & `Vina/Uni-Dock 1.2`** | `ASE read_gromacs` 区分大小写把 `CL→C/NA→N/AU→U`；`Vina 1.2` 柔性受体漏算 `CA/CB` 锚点 | 氯苯 `.gro` 在 MACE-OFF23 错 **`+265,032 kcal/mol`**；`Vina/Uni-Dock` 柔性对接漏掉 **`15.3 kcal/mol`** 主链硬碰撞 |

---

## 二、第二轮 101 项全景分类摘要（完整行号与定量结果见 CSV）

### 1. AI 共折叠与从头蛋白设计层（`NC-32`–`NC-40`，9 项未修 + 3 项已修旧版 `INST-01`–`03`）
- **`Boltz-2` `2.2.1`**（2 项）：有缺口模板移位（`NC-32`，`11.40 Å`）；`ContactPotential` 软最小梯度反号推离口袋（`NC-33`）。
- **`IPSAE`**（1 项）：非聚体配体/离子链错位 `Boltz-2` 与 `AF3` 双模式 `ipTM_af`（`NC-34`，`+0.790` 假阳性）。
- **`Chai-1` `0.6.1`**（1 项）：含 DNA/RNA 约束清空 100% 全部约束（`NC-35`）。
- **`OpenFold3` `0.5.2.dev1`**（1 项）：`A3mParser` 去小写插入移位模板 3D 坐标索引 `-4` 残基（`NC-36`）。
- **`RFdiffusion3` `0.1.0`**（2 项）：`get_clash_metrics` 漏 `chain_id` 无视同号跨链 `0.05 Å` 重叠（`NC-37`）；`hbonds_metrics` 遇 Gly 后永久篡改 `central_atom="CA"` 保留虚拟原子（`NC-39`）。
- **`Protenix` `2.0.0`**（1 项）：`token_contact` 硬编码丢弃 `min_distance` + 精确平面反式 `π` 塌缩为 `0.0` 误罚 `2.618`（`NC-38`）。
- **`LigandMPNN`**（1 项）：元素表拼写 `"Mb"` 致钼辅因子 `MO` 归零丢弃 + `--redesigned_residues` 静默忽略 `--fixed_residues`（`NC-40`）。
- *单列诚实披露（已在上游 `HEAD` 修复，不计入 101 项）*：`BoltzGen 0.3.2` 同源寡聚体丢 Chain B 坐标（`INST-01`）与 `compute_ptms` `scatter_` 覆盖（`INST-02`）；`Chai-1 0.6.1` 同源多 `.a3m` 覆盖（`INST-03`）。

### 2. 化学信息学、对接预处理与 C++ 打分层（`NC-41`–`NC-75` & `NC-111`–`NC-120`，45 项）
- **`RDKit 2026.09.3` 非 PDBParser C++**（8 项，`NC-41`–`NC-48`）：MMFF `Nonbonded.cpp` 提前 `return;`；MMFF 锍 `[S+]`（SAM `+62.9 kcal/mol`）与鏻 `[P+]` 误判中性；`rdMolAlign` 加权 RMSD 错除 `N`；2026 `RANDOM_COORDINATE_EMBEDDING` 无视 `SetCoordMap`；`Mol2FileParser` 过渡金属价态 `-1` 造出 `[Pt+5]`/`[Zn-5]`/`[Fe+7]`；V2000 `toDouble` 12.3 亿 Å 与 `-9999.99999` 瞬移 `73.9 Å`；V2000 自由基 `chg=4` 清零与 V3000 `MASS=` `floor()` 移同位素；3D 手性感知漏手性磷与桥头氮。
- **`Meeko 0.9.0`**（10 项，`NC-49`–`NC-58`）：`--config_preset vina` 删光受体 `HD` 与阴离子 `[N-]` 丢 `vina_acceptor`；断链/平头受体把 `HD` 拉向原点 `1.60 Å`；`segname` 分链 PDB 静默删光整条链；三元环共价弹头错降键级；`has_implicit_hydrogens` 双减显式氢；`ASP/GLU` 100% 破羧酸电荷对称；腈水化 `2.00 Å` 碰撞；`add_rotamers` 硬编码 `dihedral=0`；2 字符链名 PDBQT 溢列；`arccos` 未截断 `NaN` 等。
- **`ProLIF 2.2.3`**（6 项，`NC-59`–`NC-64`）：`CIFTemplateEngine` 强改芳香 `TRP/HIS` 氮为 `SP3` 致 90° 假氢键；`ImplicitHBAcceptor` 用 `min()` 代替 `max()` 放行 `53.7°` 背面假氢键；`WaterBridge` 受 `PYTHONHASHSEED` 交换、生成器输入丢 100%、忽略 `implicit_hydrogens=True`；质子化吡啶鎓/喹啉鎓 100% 漏检。
- **`OpenFF Toolkit 0.19.1`**（6 项，`NC-65`–`NC-70`）：`are_isomorphic` `or` 跳过非芳香键级；单遍手性指派致 `E/Z` 与偶联手性（托品 59%、核糖醇 61%）丢失；原地修改不刷新 LRU 缓存致 `strip_atom_stereochemistry()` 自毒化；`LibraryChargeType.from_molecule` 非恒等映射打乱电荷（`+9.83 kcal/mol`）；ELF 构象筛选漏 `abs()` 反而优选 `-175°` 反式羧酸；`get_partial_charges` 静默混入虚原子电荷。
- **`Chemprop 2.3.1`**（5 大组，`NC-71`–`NC-75`）：`MulticlassMCCLoss` 零梯度与 `NaN` 毒化权重；`MolAtomBondDataset` 返回未缩放约束（损失放大 `6,959×`）；`AdaptiveMulticlassConformalCalibrator` 不等号反向致高置信 0% 覆盖；`cli/predict` 保存 CSV 时静默丢弃 Platt/Isotonic 校准概率等；共享多组件消息传递丢弃缩放变换（`~3,400×`）。
- **`AutoDock Vina 1.2.7` / `Uni-Dock 1.2.0` / `GNINA 1.3.3` 非大环 C++**（10 项，`NC-111`–`NC-120`）：Vina/Uni-Dock 柔性受体 `CA/CB` 锚点隐身（漏 `15.3 kcal/mol` 碰撞）；GNINA `chargedata` 带符号乘法翻转负电荷去溶剂化并消融盒壁；GNINA `--user_grid` 用体素索引错查笛卡尔坐标（`+49.54 kcal/mol`）；GNINA `--atom_terms` + 柔性受体堆越界输出 `-1.36e34`；Vina `set_weights()` 缓存陈旧、`optimize()` 弹回初态、`sf_name='ad4'` 错查 `m_grid`；GNINA `ad4_solvation` `4σ²` 错翻去溶剂化、`--scoring vinardo` 错标疏水并覆盖 `--custom_atoms`；Uni-Dock `--bias` 在极性配体上静默归零。

### 3. MD、自由能微扰与拓扑转换层（`NC-76`–`NC-102`，27 项）
- **`GROMACS 2026.4`**（5 项，`NC-76`–`NC-80`）：`trjconv -dump` 混帧跳变换；`wham -if` `57.3×` 弧度/角度错除；`amber19sb`/`amber14sb` 晶体离子硬编码水模型；`_FF_AMBER_LEAP_ATOM_REORDERING` 篡改非正常二面角中心并翻转第二处手性约束（`+60.6 kcal/mol`）；`Linear-acceleration-correction` 无视半冻结维度把 Z 冻结原子轰飞 `19.81 Å`。
- **`OpenMM 8.4 / 8.6.1`**（9 项，`NC-81`–`NC-89`）：`CustomCentroidBondForceImpl` 错传 `(j,k)` 合并错分子（`+5,378 kcal/mol`）；三款 MC 压浴 `computeCurrentPressure` 剪应力归零/三斜盒错 `±2,169 bar`；`NonbondedForce` 色散修正不随 `setParameter()` 更新（`-3.31 kcal/mol`）；`CMAPTorsionGenerator` 环肽重复并颠倒 `(φ,ψ)`；`AmberPrmtopFile` TIP5P 孤对符号反号（`+5.77 kcal/mol`）；`GromacsTopFile` OPLS 二次转换 & CHARMM36m NBFIX+SETTLE 丢水内排除（`+878 kcal/mol`/水）；跨文件 `.prm+.str` NBFIX 随 `PYTHONHASHSEED` 抖动；`PDBxFile` 丢 `_struct_conn` 二硫键（与 `MDTraj` 同源）；`Modeller.addSolvent` 在 `charmm36.xml` 下溶质半径归零致 `52` 水分子插入蛋白。
- **`Kartograf` / `Lomap 3.3.0` / `OpenFE 1.13.2` / `OpenMMTools 0.26.0`**（8 项，`NC-90`–`NC-97`）：`Kartograf` 环开裂过滤失效（`+2.27×10⁹ kcal/mol`）与非连续片段映射 `Na→C`；`Lomap` 重原子度判据放行 `(R)→(S)` 翻转锁定错误手性；`OpenMMTools` 静默跳过 `CustomNonbondedForce`（100% CHARMM36/NBFIX 未解耦）及多区循环提前清零粒子（`+83.1 kcal/mol`）；`OpenFE` 覆盖重复核二面角、颠倒 `well_radius` 优先级、Boresch 角方差门槛 `>= 57.3°` 恒真失效。
- **`ParmEd 4.3.1`**（5 项，`NC-98`–`NC-102`）：`AmberParm` 内层循环覆写外层 `i` 污染无关 `CL-K` 对（`+12.88 kcal/mol`）；`omm_nonbonded_force` 把 `atom4.children` 错写成 `atom2.children` 打开 1-2 虚原子（`+29.55 kcal/mol`）；`_omm_nbfixed_force` 合并擦除 NBFIX；`omm_angle_force` 优先级丢 `H-X-H`；`load_topology` 丢 1-5 排除与 HMR 质量（`+22.08 kcal/mol`）。

### 4. MLIP/ASE 通用底座与轨迹分析层（`NC-103`–`NC-110` & `NC-121`–`NC-132`，20 项）
- **`ASE 3.30.0`**（6 项，`NC-103`–`NC-108`）：`.gro` 与缺元素列 PDB 元素嬗变（氯苯在 MACE 错 `+265,032 kcal/mol`）；`LangevinBAOAB` 在 NVT 绕过全部位置约束；`FixInternals` 未计 6 自由度致水真实内温飙至 `1,114 K`（`3.71×`）；Berendsen 缺 RATTLE 速度回算过冷 `-37%`；`MaskedMTKNPT` 在非正交盒拉变形被屏蔽晶轴；`Andersen(fixcm=True)` 在固定层过冷 `-19.4%`。
- **`FairChem` & `AIMNet2 0.2.6`**（2 项，`NC-109`–`NC-110`）：`FairChem` `wrap_positions` 与 `FixAtoms` 失步致 `122/156` 边超截断（`12.73 Å`）；`AIMNet2` 外部 Ewald/PME 混用 2D 实空间与 3D 倒空间致半周期板层差 `27.1–57.1 kcal/mol`。
- **`MDTraj 1.11.2`**（6 项，`NC-121`–`NC-126`）：`load_mol2` 未列 GAFF2 类型触发大小写不敏感查表把 `ca→Ca/ho→Ho/os→Os`（对乙酰氨基酚分子量 `3.20×`）；`load_cif` 丢 `55.0%`（`127/231`）RCSB 共价/二硫键；`ks_assign_hydrogens` 越界读前一帧内存造出假 `-5.85 kcal/mol` 氢键；`find_closest_contact`/`image_molecules` 错 `4.12 nm` 与 `make_whole` 拉伸键 `29.4×`；`wernet_nilsson` 弧度比 `45` 度；`save_gro` `resSeq>=100000` 溢列。
- **`MDAnalysis 2.11.0`**（6 项，`NC-127`–`NC-132`）：新版 `DSSP` 忽略 PBC 错 `8.3%` 残基 + `local_mask` 差一 + NPT 冻结盒；`InterRDF(exclude_same=...)` 漏减排除对致 `g(r)` 偏 `-49.9%`；`PDBParser` 跨链不重置 `resid_prev` 偏移 `+10,000`；`GROParser` `resid==0` 偏移 `+100,000`；`MOL2Writer` 原地篡改帧头；`Ramachandran` 跨链 `51.3 Å` 捏造 `psi`。
