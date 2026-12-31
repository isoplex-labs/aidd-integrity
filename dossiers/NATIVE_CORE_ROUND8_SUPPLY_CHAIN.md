# Round-8 Active 2025–2026 Open-Source Supply-Chain Candidate Pool (`NC-455` – `NC-501`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round 1 (`NC-01`–`NC-31`)](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round 2 (`NC-32`–`NC-132`)](NATIVE_CORE_ROUND2_CANDIDATES.md) · [Round 3 (`NC-133`–`NC-228`)](NATIVE_CORE_ROUND3_CANDIDATES.md) · [Round 4 (`NC-229`–`NC-279`)](W18_round4_ecosystem_expansion_and_probebench.md) · [Round 5 (`NC-280`–`NC-354`)](NATIVE_CORE_ROUND5_CANDIDATES.md) · [Round 6 (`NC-355`–`NC-414`)](NATIVE_CORE_ROUND6_CANDIDATES.md) · [Round 7 (`NC-415`–`NC-454`)](NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md) · [W19 下游决策影响档案](W19_round6_downstream_decision_impact.md) · [Round-8 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r8.csv) · [126 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv)

本档案汇集第八轮聚焦**“2025–2026 仍然高度活跃在开源社区供应链中、且此前在 `Table S0` 零覆盖”**的 23 款主流工具的纯 CPU 物理守恒、几何等变、化学表征与评估基准实测结果。在严格剔除未端到端运行项（`packing.py`）与依赖特定 API/文件边界约定的观察项（`M06`、`E17`、`P03`、`P04`、`P09`、`P14`）并按只读 GitHub 上游 Issue/PR 列表严格分流后，净新增：
- **`47` 项截至 `2026-12-31` 在最新上游主分支 `HEAD` 仍未修复、0 匹配开放 Issue/PR 且进程以 `exit 0` 退出的静默科学计算失效（`NC-455`–`NC-501`）**；
- **`7` 项已有上游开放 Issue/PR 的对照项（`ISS-56`–`ISS-62`：`e3nn#541`、`torchmd-net#397`、`selfies#134`、`deepmd-kit#6275`、`openadmet-models#516`、`mattersim#200`、`mattersim#182`）**；
- **`1` 项依赖版本锁死对照项（`INST-16`：`SimpleFold2` 锁 `atomworks==1.0.3` 致 `4HHB` β 链 `124/146` 规范序列字母错位）**；
- **`21` 组全新清白阴性对照（`NEG-106`–`NEG-126`）**。

**八轮累计总表规模（6 大类别 × 19 种模式 + 110 款活跃开源组件清单）**：
- **被测软件与公开基准总数（补充表 S0）**：**`110` 款**（本轮净增 `SW-88`–`SW-110` 共 **23 款**活跃供应链工具及原始文献 `[S101]–[S123]`，`gufe` 纳入 `SW-81 OpenFE Ecosystem`）；
- **补充表 S1 全量明细**：**`610` 条**（其中 **`529` 项**最新 `HEAD` 未修 = `28` 项主干跨工具/加速接缝 + **`501` 项**源码级取证；另含 `3` 项极端边界与 `78` 项第六类版本滞后/依赖锁死/已登记公开 Issue 或未合入 PR）；
  - 按六大类别分布：`C1` `200` 项（`75/110` 款，`68.2%`）· `C2` `96` 项（`47/110` 款，`42.7%`）· `C3` `106` 项（`59/110` 款，`53.6%`）· `C4` `84` 项（`47/110` 款，`42.7%`）· `C5` `46` 项（`26/110` 款，`23.6%`）· `C6` `78` 项（`43/110` 款，`39.1%`）；
- **补充表 S2 正/阴性参考基线**：**`146` 项**（`20` 项跨栈标杆 + `126` 项底层清白阴性对照）。

---

## 一、Round 8 最具代表性 Top-18 现代供应链教科书标本

| 编号 | 层级归类 | 2025–2026 活跃开源组件 | 触发路径与极简根因（均 `HEAD` 未修、0 Open Issues） | 活体 `exit 0` 定量破坏 |
| :--- | :--- | :--- | :--- | :--- |
| `NC-490` / `NC-491` | `C1 / M04` · `M01` | **`PyTorch Geometric (PyG)`** `2.9.0` (`24k+★`) | `from_smiles` 排序有向边后 `to_rdmol` 未对奇置换翻转 CW/CCW 标签；`SetStereoAtoms` 错传双键两端自身 | **26/44 真实手性药物（59.1%，52/325 手性中心）R/S 静默翻转**；E/Z 烯烃生成退化 `[3,2,3,2]` 并坍缩为同一无手性 InChIKey |
| `NC-500` / `NC-501` | `C5 / M17` · `M15` | **`OpenADMET-Models`** `0.3.1+` | `ScaffoldSplitter` 在切出测试集后对训练/验证子集未按骨架分组；交叉验证直接返回去前缀后的取反打分 | **15/30（50%）验证集分子与 12 个骨架泄漏至训练集**；相对绝对误差报 **`-0.9935`** 而非 `+0.9935` |
| `NC-461` / `NC-462` | `C2 / M07` · `C4 / M11` | **`LAMMPS`** `2026-12` (`45k+ 引用`) | `pair_lj_cut_coul_long_soft` r-RESPA 外层步长遗漏 `factor_lj`；中间 λ 下 Ewald 实/倒空间劈分不抵消 | 1–4 扭转受力精确**翻倍**（`0.010289` vs `0.0051445`）而能量不变；调整纯数值 Ewald 参数致能量偏 **`-1.179 kcal/mol`** |
| `NC-464` / `NC-465` | `C5 / M15` · `C3 / M08` | **`cinnabar`** `HEAD` | 配对 bootstrap 对零差值模型误判为极端拒绝；环闭合误差按行序覆写重复边而不合并统计 | 两个**完全相同**的 FEP 模型报 **`p = 0`（统计显著）**；反转重复行序令环闭合误差在 **`1.2` 与 `5.55e-17 kcal/mol`** 间跳变 |
| `NC-466` / `NC-468` | `C1 / M01` | **`gufe` (OpenFE)** `HEAD` | `SmallMoleculeComponent` 序列化清理丢失 E/Z 双键标记；`ProteinComponent` 金属导入改写 Fe(II) 价态 | `2/2` E/Z 异构体坍缩为同一无立体 SMILES；二价铁 **Fe(II) 被静默改写为 Fe(III)（`+3 e` vs `+2 e`）** |
| `NC-469` / `NC-470` | `C4 / M11` | **`deeptime`** `HEAD` | 稠密命中概率线性系统边界索引错位；非平衡驱动环路套用平衡态对称性算后向 committor | 可达产物态命中概率报 **`0`（真值 `1`）**；驱动环路后向 committor 报 `0.25`（真值 `0.75`），MFPT 偏低 **40%** |
| `NC-473` / `NC-474` | `C2 / M06` | **`openmm-ml`** `1.9` | 混合系统未同步传递非键电荷偏移并泄露 ML 内部 1–4 异常；链接原子封端未做最小镜像周期位移 | λ=0 端点电荷偏移错算 **`-260.50 kJ/mol`** 且漏出 `-6.98 kJ/mol` 1–4 残差；跨周期盒平移令封端能量暴增 **42×** |
| `NC-476` | `C4 / M11` | **`e3nn`** `0.6.0` | `matrix_to_angles` 采用 `arccos(y1)` 在极点处丢精度且在单位阵通过欧拉图谱求导发散 | `1e-4 rad` 小倾角被抹零；单位阵处 1o 向量表示导数返回 **`NaN`**（解析值 `1.0`） |
| `NC-477` / `NC-478` | `C1 / M03` · `C3 / M08` | **`NequIP`** `0.19.3` | 非单位长度换算仅缩放输出导数而不缩放输入坐标；ASE 导入深拷贝单点结果不查 `check_state` | Bohr 长度换算下应力偏 **6.7×**（`0.286` vs `0.0424 eV/Å³`）；移动键长后导入陈旧 `E = 0` 标签（真值 `0.0625 eV`） |
| `NC-480` / `NC-479` | `C3 / M09` · `C2 / M06` | **`TorchMD-Net`** `3.1.1` | Warp 晶胞列表近邻核批内串扰；Grimme D2 色散先验忽略周期最小镜像；ASE 薄膜忽视开放 z 轴 | 两立方盒拼批使单样本有向边由 **`2` 变 `4`**；跨周期面色散能归零（`0` vs `-0.0116 eV`）；开放 z 轴产生假镜像力 |
| `NC-482` / `NC-483` | `C1 / M03` · `C4 / M11` | **`SevenNet`** `0.14.0.dev0` | 原子维里张量未按总应力同等 Voigt 剪切序重排；`Cu(111)` 薄膜 `matscipy` 图体积与原胞不一致 | 剪切维里分量错配（`yz -0.0561` vs `-0.0312 eV`）；`Cu(111)` 晶胞记录体积 **`5,129.9` vs 真值 `317.8 Å³`（16.1×）** |
| `NC-484` / `NC-486` | `C4 / M11` · `C3 / M08` | **`Orb-models`** `0.3.2.dev` | SciPy 周期近邻边界未覆盖等价斜晶胞基矢；`OrbCalculator` 缓存状态检查忽略 `atoms.info['charge']` | 等价幺模晶格变换静默丢弃 **`208/2,496`** 条铜晶体有向边；水分子电离（`+1 e`）后继续返回陈旧中性 `0 e` |
| `NC-496` / `NC-497` | `C3 / M09` · `M08` | **`MatterSim`** `1.3.1.dev3` | `multithreading=1` 未拷贝输入即原地改写调用方 `ASE Atoms` 晶胞与坐标；单/多进程预处理走分叉构图路径 | 调用方孤立水分子直接 `O–H` 距离由 `0.958 Å` 被原地拉至 **`25.974 Å`**；单/多进程产出不同训练能量与三元组数（另有符号 `det(cell)` 应力反号与非周期薄膜折叠见 `ISS-61/62` `PR #200/#182`） |
| `NC-488` / `NC-489` | `C5 / M17` · `M15` | **`scikit-fingerprints`** `HEAD` | 分层 MaxMin 将整数 `test_size` 逐类应用而非按总预算拆分；计数 Tanimoto 质心距离广播错误 | 请求整数 `test_size=4` 静默划出 **8 个测试分子（2×）**；阿司匹林适用域距离塌缩为 **`0`**（真值 `0.3854`） |
| `NC-494` / `NC-495` | `C1 / M01` | **`NVIDIA BioNeMo`** `2.7` | `esm2_sae` FASTA 字节分片丢弃跨界序列；水库采样拼接无末尾换行记录时将下一条标题拼入序列 | `6` 条蛋白序列分片丢弃 **`2/6`**；无末尾换行 FASTA 采样将 `>p2` 标题直接嵌为氨基酸序列字母 |
| `NC-498` / `NC-499` | `C1 / M01` · `C5 / M17` | **`PLINDER`** `1.1.0` | mmCIF 缺电荷列时跳过 CCD 模板补氢；跨集 ECFP4 最大相似度聚合漏检非对称近邻 | `2Y4I` 镁离子被解析为中性 **`[MgH2]`（`q = 0`）**；跨集最高 ECFP4 从 `67` 跌至 **`46`** 漏过 `≥ 60` 防泄漏门槛 |
| `NC-455` / `NC-458` | `C3 / M09` · `C1 / M01` | **`RFantibody` & `PXDesign`** `HEAD` | `qvfrompdbs` 仅用文件名主干不判重；`pdb_to_cif` 将 `3NIR` 微异质性展开成递增序列号 | 同名 `model.pdb` 回读返回首份结构两次；`3NIR` `46 → 48` 位置且 **`353/674` 聚合物原子残基号偏移 `+1/+2`** |
| `INST-16` (`C6/M18`) | `C6 / M18` | **`SimpleFold2`** (锁 `AtomWorks 1.0.3`) | 下游锁定旧版 `atomworks==1.0.3`，`_build_entity_poly` 用子链起点索引全数组 | `4HHB` β 链（Entity 2）`_entity_poly` 规范单字母序列 **`124/146` 字母被写错**（把 A 链写入 B 链头） |

---

## 二、Round 8 四大活跃供应链集群分项与完整技术报告入口

1. **前沿抗体 / 结合体设计与流匹配共折叠（`NC-455`–`NC-460`，`6` 项未修 + `INST-16` + `6` 组对照 `NEG-106`–`111`）** — [完整报告](../evidence/native_core_hunt/r8_reports/report_r8_ab_cofold.md)：
   - 覆盖 `RFantibody`（2）、`PXDesign`（4）、`SimpleFold2`（`INST-16` 锁 `AtomWorks 1.0.3`）、`ImmuneBuilder`、`BioPhi`、`IntelliFold`。
2. **分子动力学、自由能统计、动力学与 ML/MM 桥接（`NC-461`–`NC-475`，`15` 项未修 + `5` 组对照 `NEG-112`–`116`）** — [完整报告](../evidence/native_core_hunt/r8_reports/report_r8_lammps_fep.md)：
   - 覆盖 `LAMMPS`（3）、`cinnabar`（2；保守剔除目标约定项 `M06`）、`gufe`（3）、`deeptime`（4）、`openmm-ml`（3）。
3. **等变原子间势底座与现代分子表征（`NC-476`–`NC-489`，`14` 项未修 + `3` 项开放 Issue `ISS-56`–`58` + `5` 组对照 `NEG-117`–`121`）** — [完整报告](../evidence/native_core_hunt/r8_reports/report_r8_mlip_chem.md)：
   - 覆盖 `e3nn`（1 + `ISS-56` `e3nn#541`）、`NequIP`（2）、`TorchMD-Net`（3 + `ISS-57` `torchmd-net#397`）、`SevenNet`（2）、`Orb-models`（3）、`scikit-fingerprints`（3）、`SELFIES`（`ISS-58` `selfies#134` + `NEG-121` 28/28 药全保真；保守剔除 `E17`）。
4. **现代 AI 药物研发核心基础设施供应链（`NC-490`–`NC-501`，`12` 项未修 + `4` 项开放 Issue/PR `ISS-59`–`62` + `5` 组对照 `NEG-122`–`126`）** — [完整报告](../evidence/native_core_hunt/r8_reports/report_r8_supply_chain.md)：
   - 覆盖 `PyTorch Geometric`（2；保守剔除 `P03/P04`）、`DeePMD-kit v3`（2 + `ISS-59` `deepmd-kit#6275`）、`NVIDIA BioNeMo`（2；剔除未端到端运行的 `packing.py` 与配额约定项 `P09`）、`MatterSim`（2 + `ISS-61/62` `mattersim#200/#182`）、`PLINDER`（2）、`OpenADMET-Models`（2 + `ISS-60` `openadmet-models#516`；保守剔除 `P14`）。

---

## 三、Round 8 新增 21 组实测清白参考基线与阴性对照（`NEG-106` – `NEG-126`，表 S2 累计 `146` 项）

- **`NEG-106`–`NEG-111`**：`RFantibody` 唯一标签 Quiver 字节无损往返、`ImmuneBuilder` 单位占有率下 `12,530` 行定宽 B 因子零偏差、`BioPhi` 折行 FASTA 解析、`PXDesign` `1CRN` 标准转换、`IntelliFold` 原生 B 因子缩放、`SimpleFold2` 单实体 mmCIF 与配体文本保真。
- **`NEG-112`–`NEG-116`**：`LAMMPS compute fep` 单构型软核微扰与玻尔兹曼因子解析精确、`cinnabar` 纯相对网络 MLE 方向与方差解析精确、`gufe` 四面体手性/电荷/同位素/坐标无损往返、`deeptime` 平衡态可逆 MSM MFPT 与细致平衡守恒、`openmm-ml` 三斜盒 λ=0.5 能量与解析梯度吻合至 `1e-14`。
- **`NEG-117`–`NEG-121`**：`e3nn` O(3) 宇称与 float64 归约、`NequIP` 单位长度尺度保守力/应力残差 `< 9e-11`、`Orb-models` 显式自镜像铜晶胞图与保守导数、`scikit-fingerprints` `131,072` 项 ECFP 位/计数与 RDKit 零偏差、`SELFIES` `28/28` 未映射真实药物严格化学身份无损往返。
- **`NEG-122`–`NEG-126`**：`PyG` SchNet 自动微分受力与有限差分吻合 `< 1e-10`、`DeePMD-kit v3` 与 `MatterSim` 右旋周期晶胞受力导数吻合、`NVIDIA BioNeMo` ESM-2 掩码困惑度与准确率、`PLINDER` 对称配体 RMSD 与 lDDT-PLI 精确吻合、`OpenADMET-Models` 多任务 NaN 掩码 RMSE 与 AUROC 吻合至 `1e-12`。
