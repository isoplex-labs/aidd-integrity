# Round-3 Authoritative Referees, Prep, pKa/QM & Enhanced-Sampling Candidate Pool (`NC-133` – `NC-228`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round 1 (`NC-01`–`NC-31`)](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round 2 (`NC-32`–`NC-132`)](NATIVE_CORE_ROUND2_CANDIDATES.md) · [Round-3 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r3.csv) · [45 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv)

本档案汇集第三轮深度筛选的 **96 项全新、活体 CPU 复现（`exit 0`）、截至 `2026-12-30` 在最新上游 `HEAD` 仍未修复且 0 匹配开放 Issue** 的静默科学计算失效（涵盖蛋白前处理/结构基座、裁判指标/自由能统计、pKa/QM 优化/旗舰设计、以及 `PLUMED` / `xTB` 原生 C++/Fortran 引擎），另单列 `10` 项已有开放 Issue 条目（`ISS-04`–`ISS-13`）与 `4` 组安装版旧缺陷（`INST-06`–`INST-09`），并新增 `10` 组清白阴性对照（含 **`Dimorphite-DL 2.1.0` 全库零静默漏洞**与 **`PLUMED 2.10.3` 56/56 核心 CV 力与维里精确通过**）。

**三轮累计候选池**：**`228` 项上游 `HEAD` 未修、0 撞车开放 Issue、`exit 0` 活体复现的静默失效**（Round 1 `31` + Round 2 `101` + Round 3 `96`）+ **`45` 组清白阴性对照**，覆盖 **40+ 个现代 AIDD 权威开源工具**。

---

## 一、Round 3 最具杀伤力 Top-15 教科书标本（建议优先评审入文）

这批发现直接击穿了前两轮尚未触及的三大咽喉环节——**“构象/界面/自由能裁判本身（PoseBusters / DockQ v2 / alchemlyb / pymbar）”**、**“蛋白修复与结构基座（PDBFixer / BioPython / Biotite / Gemmi / FreeSASA）”** 与 **“物理增强采样及半经验 QM（PLUMED / xTB / geomeTRIC / OpenFF NAGL）”**：

| 编号 | 对应原则 | 权威工具与版本 | 极简根因（均 `HEAD` 未修、0 Open Issues） | 活体 `exit 0` 定量杀伤力 |
|---|---|---|---|---|
| `NC-166` | 原则二（裁判自身失准） | **`PoseBusters` `0.7.0 / 0.7.1`** | `flatness.py:77` 对 SVD 法向量投影取带符号 `.max()` 而漏 **`np.abs()`** | **破坏 `SO(3)` 旋转不变性**：把完全相同的畸变他莫昔芬（Tamoxifen）随机旋转 50 次，**`34/50 PASS (0.213 Å)` vs `16/50 FAIL (0.256 Å)`**；环己烷非平面性 `29/50` 误判失败 |
| `NC-165` | 原则四（裁判自身失准） | **`alchemlyb` `2.4.1`** | `convergence.py:231` `_cummean()` 把分块重塑转置成 `.reshape(block, out_length)`，跨整条轨迹跳步取平均 | `0 → 100 kT` **100% 未平衡阶跃轨迹**竟被判成 **`R_c = 0.0000, A_c = 1.0000`**（从 `t=0` 即 100% 收敛） |
| `NC-167` / `NC-168` | 原则二（裁判自身失准） | **`DockQ v2` `2.1.3`** | `--small_molecule` 用无元素标签图把 `O/N/F/S↔C` 互换，且 `dockq_formula(0,0,min_lrms)` 白送 `1/3`；`load_PDB` 抹掉 `n_model` 致 `@lru_cache` 串模型 | 180° 翻转配体（真 `LRMSD 4.92 Å`）评成 **`0.045 Å`**；飞离口袋 **`707 Å`** 获 **`DockQ = 0.3334`（“Acceptable” CAPRI `≥ 0.23`）**；多 MODEL 中偏移 `50 Å` 的模型 2 沿用模型 1 缓存报 **`DockQ = 1.0000`** |
| `NC-169` / `NC-170` | 原则四（裁判自身失准） | **`pymbar` `4.0.3`** | `compute_multiple_expectations` 返回未缩放 `Theta` 代替 `covA_ij`；`FES._generate_fes_kde` 对全部自助法样本误用未重采样权重 `self.w_n` | 观测量放大 `100×` 时协方差纹丝不动（偏 **`29,478×`**）；自助法自由能面系统性低估 **`-50%` (`-8.25 kT`)** |
| `NC-133` / `NC-136` | 原则一（前处理无损） | **`PDBFixer` `1.12.0`** | `applyMutations()` 保留同名重原子无视 `VAL`/`ILE` 的 pro-R/pro-S 手性反转；`_addAtomsToTopology()` 删光标准残基间非线性共价键 | `1A22.cif` 中 **100% (`7/7`) `VAL→ILE` 突变变成非天然 `(2S,3R)`-别异亮氨酸**；`1SFI` 环肽闭环与 `4MLI` SpyTag-SpyCatcher 异肽键 **100% 被切断**并补上碰撞 `OXT` |
| `NC-135` | 原则一（前处理无损） | **`PDBFixer` `1.12.0`** | `_initializeFromPDBx()` 硬编码 `label_asym_id` 而 OpenMM 用 `auth_asym_id` | 原生 RCSB Cryo-EM 复合物 **`10ID` 漏检 `1,503/1,503` (100%)、`10BF` 漏检 `1,005/1,005` (100%)** 缺失残基 |
| `NC-154` / `NC-155` / `NC-156` | 原则一（结构基座） | **`BioPython` `1.89`** | `BinaryCIFParser` 忽略掩码将 `-1` 回绕成末尾字符；`ShrakeRupley.compute(struct)` 将多模型合并进同一 `KDTree`；`MMCIFParser` 错排各向异性 `U_ij` | `2R0L.bcif` **99.7%** 原子变 `altloc='B'`；NMR `1L2Y`（38 模型）SASA 跌 **`-97.8%`**（`40.6` vs `1,874.5 Å²`）；`5EIL.cif` `1,809` 个氢窃取重原子 `U` 张量 |
| `NC-158` | 原则一（结构基座） | **`Biotite` `2.0.0`** | `get_structure(include_bonds=True)` 遇局部 `_chem_comp_bond`（Phenix/AF3/Boltz 常见）直接覆写 `bond_info` | `1VFB.cif` 加 1 行配体键表即把 **100% (`3,114 → 0`) 蛋白标准氨基酸内部共价键清空** |
| `NC-139` / `NC-140` | 原则一（结构基座） | **`Gemmi` `0.7.5`** | `find_nearest_pbc_images` 丢弃对称变换；`ContactSearch` 仅判 `image_idx==0` 漏判纯晶格平移 | `1ACB.cif` 漏检 **100% (`185/185`)** 对称接触（真 `3.76 Å` 报 `57.74 Å`）；`58` 个 RCSB 晶体中 **`60.3%`** 漏检晶格接触（`P 1` 丢 `100%`） |
| `NC-148` / `NC-149` | 原则一（结构基座） | **`FreeSASA` `2.2.1`** | `ATOM` 后置 `HETATM` 归到最后一条链；`<78` 列 PDB 死代码使默认 `hydrogen=False` 保留 100% 氢 | `1ACB` 链 E 丢 `-31.2%` 面积、链 I 虚增 **`+95.8%`**；`1VFB` 留 `677/677` 氢致极性 SASA 偏 **`-33.04%`** |
| `NC-197` / `NC-199` | 原则一（电荷/拓扑） | **`OpenFF NAGL` & `Interchange`** | `NAGL` `split_up_molecule` `set` 顺序错位散射多组分药盐电荷；`Interchange from_openmm` 漏 `particle_map` | 美托洛尔琥珀酸盐 **`max\|Δq\| = 1.775 e`**（羧酸氧变 `+0.90 e`，OpenMM **`ΔE = -82.57 kcal/mol`**）；`Interchange` 把肽段 C 端焊死到水分子（**`+13,981 kcal/mol`**） |
| `NC-206` / `NC-208` / `NC-212` | 原则二（AI 设计旗舰） | **`AlphaFold 3` / `AtomWorks` / `BindCraft`** | `AF3` 贪心单字符模板重对齐移位；`AtomWorks` 4 处模板特征化错乱（`1,431` `NaN`、跨链覆盖、偏 `+8`）；`BindCraft` 把 `Binder_RMSD=None` 当 `0` 平均 | `AF3` `8K4Q` 模板 **`93.5%`** 移位仍过筛；`BindCraft` 失败设计 `(None, None)` 变 **`0.00 Å` 自动过审**，`(None, 6.5 Å)` 折半成 `3.25 Å` 过审 |
| `NC-214` / `NC-217` / `NC-221` / `NC-225` | 原则一（准备与分析） | **`PLIP` / `PROPKA` / `ACPYPE`** | `PLIP` `--intra` 过滤反查 `SIDECHAIN`；`PROPKA` 只认 6 字符 `'TER   '` 拒认裸 `TER\n`；`ACPYPE` 把结构离子后整条蛋白链拆成单原子离子 | `PLIP` 删光 `1ACB` **100% (`18/18`)** 侧链氢键含催化三联体；`PROPKA` 给链 B 内部肽键强赋 `N+` 末端；`ACPYPE` 删掉链 B **`63/67`** 原子（净电荷变 `-3.11 e`） |
| `NC-180` / `NC-181` / `NC-182` / `NC-183` | 原则四（增强采样） | **`PLUMED` `2.10.3`** | `EEFSOLV`/`DRMSD` 硬编码 `nm/kJ`；`PCARMSD` 缩放特征向量不归一；`HistogramBead` 周期截断抹除 `[0, P]` 上半区 | `UNITS LENGTH=A` 下 `EEFSOLV` 错 **`5.58×` (`-249 kcal/mol`)**、`DRMSD` 错 **`34.35×`**；默认 `nm` 下 `PCARMSD` 偏小 **`10×`**；`PUCKERING.phi=5.76` 在 `[5.0,6.1]` 判为 **`0.000`** |
| `NC-187` / `NC-188` / `NC-193` / `NC-202` | 原则四（QM 与优化） | **`xTB` `6.8.0` & `geomeTRIC` `1.1.1`** | `xTB` `GFN0` ALPB 空 `p16` 分支留未初始化 `gborn` 且 `Gsolv` 清零；ONIOM 布尔解析全硬编码 `.true.`；`--vip` 覆写最终中性态 JSON；`geomeTRIC` 错位 `TIP4P` 虚原子 | `xTB` `GFN0` 乙酸根梯度错 `1.37e-2 Eh/Bohr`；`--vip --json` 把中性水能量写成 **`+422.6 kcal/mol`**；`geomeTRIC` 把水拉成 `1.48 / 0.64 Å` 畸形并报收敛（`+61,198 kcal/mol`） |

---

## 二、Round 3 四大板块分项计数（全量明细见 CSV）

1. **蛋白修复与结构基座（`NC-133`–`NC-164`，32 项未修 + 4 项开放 Issue `ISS-04`–`07`）**：`PDBFixer 1.12.0`（6）、`Gemmi 0.7.5` 非 `to_pdb`（9）、`FreeSASA 2.2.1` C 核（6）、`BioPython 1.89`（4）、`Biotite 2.0.0`（6）、`Biotraj 1.2.2`（1）。
2. **裁判指标与自由能统计（`NC-165`–`NC-179`，15 项未修 + 5 项开放 Issue `ISS-08`–`12` + 2 组旧版 `INST-06`–`07`）**：`alchemlyb 2.4.1`（6）、`PoseBusters 0.7.0/0.7.1`（2）、`DockQ v2 2.1.3`（3）、`pymbar 4.0.3`（3）、`spyrmsd 0.9.0`（1）。
3. **增强采样与半经验 QM 原生引擎（`NC-180`–`NC-196`，17 项未修 + 1 组旧版 `INST-08`）**：`PLUMED 2.10.3` C++（7）、`xTB 6.8.0` Fortran（9）、`mctc-lib 0.7.0` Fortran（1）。
4. **pKa/质子化、QM 优化、神经电荷与 2025–2026 旗舰（`NC-197`–`NC-228`，32 项未修 + 1 项开放 Issue `ISS-13` + 1 组旧版 `INST-09`）**：`OpenFF NAGL`（1）、`OpenFF Interchange`（4）、`geomeTRIC 1.1.1`（4）、`AlphaFold 3`（2）、`AtomWorks 3.1.2`（4）、`BindCraft`（2）、`PLIP 3.0.2`（7）、`PROPKA 3.5.1`（2）、`PDB2PQR 3.8.0`（2）、`ACPYPE`（4）；**`Dimorphite-DL 2.1.0` 全库零静默缺陷（正面标杆）**。
