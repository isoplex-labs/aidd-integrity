# Native C/C++/Fortran/Cython Silent-Failure Candidate Dossier (Pre-Selection Pool)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [结构化总表 CSV](../evidence/native_core_hunt/native_core_candidates.csv) · [阴性对照表 CSV](../evidence/native_core_hunt/negative_controls.csv) · [证据包说明](../evidence/native_core_hunt/README.md) · [W10 `parmchk2` 专项取证](W10_parmchk2_c_forensics.md)

本档案汇集一轮专门面向现代 AIDD 工具链底层 **C / C++ / Fortran / Cython 原生内核与解析器** 的静默故障取证结果，供主文与补充材料选题定稿使用。所有条目均满足四项硬门禁：

1. **严格静默**：生产二进制以 **`exit code 0`** 正常退出，无致命异常（绝大多数零告警）；
2. **源码级归因**：精确至上游源文件、函数与行号；
3. **活体复现**：在真实生产二进制与药物/蛋白体系上定量测出能量、力、距离、手性、电荷或对接打分偏差；
4. **上游状态核实**：截至 `2026-12-30` 在最新上游 `HEAD` 均未修复，且未与既有 `W1–W15` 档案重复（其中 `parmchk2` Bug 2 为 `W10` 增补的 `openmmforcefields 0.15.1` 172 药物实测补全）。

**总产出**：**31 项活体复现的一线候选**（`30` 项全新 + `1` 项 `parmchk2 × openmmforcefields` 量化补全）+ **3 项次级/边界发现** + **16 项实测清白的阴性对照**，覆盖 **13 个主流基础工具**。

---

## 一、机制共性聚类（供 NCS `Analysis` 叙事精选，避免“报菜名”）

这 31 项跨越 13 个独立开源项目的底层静默故障，本质上收敛为 **三类高度可概括的系统性机理**：

1. **机理族 M1 · 状态机初始化顺序与标志位遮蔽（State-Order & Flag-Shadowing）**：在预处理或转换管线中，前置计算提前固化旧状态，或显式标志位静默跳过关键分支。代表：`GROMACS 2026.4` `grompp.cpp`（`-t` 读入晚于位置约束/剪切流/NVE 缓冲）、`AmberTools parmchk2.c`（`-p` 跳过 `gaff_set=2` 命中 `openmmforcefields 0.15.1`）、`antechamber -fi ccif`（抹零显式 `-nc`）、`respgen.c`（`(int)` 截断 `0.99 → 0`）、`RDKit` Multi-MODEL `PDBConformerLine` 漏过滤 `altloc`、`Gemmi` `strict_altloc=true` 删 `SSBOND`、`ParmEd` CHARMM→GROMACS 漏取 `abs()` 导致 `gmx` `exit 0` 算出 `NaN`。
2. **机理族 M2 · 内存/缓冲未清零、越界读与二进制光标失步（Memory / OOB / Binary-Cursor Desync）**：底层 C/C++/Fortran 未清零缓冲区、越界数组读或 XDR 跳读缺失，使垃圾字节直接伪装为有限物理坐标或解析梯度。代表：`AutoDock Vina 1.2.7` & `Uni-Dock 1.2.0`（`non_cache.cpp` 未清零 `minus_forces[G0..G3]` 将原始 XYZ 坐标注入 BFGS 梯度）、`MDAnalysis 2.11.0`（TPR XDR 漏读 `do_ilists` 致 100% 坐标错乱仍全有限）、`Packmol` Fortran（`writecrd` 越界读 `xcart(0)` 将 602 个蛋白原子塌成一点）、`tleap` `saveMol2`（4 字符末端残基栈溢出漏 40 字节）、`GNINA 1.3.3`（`latom_index + 1` 差一锁错共价原子）、`MDTraj`/`MDAnalysis` 共享 `xdrfile.c`（死代码 `errval` 擦除 `NaN` 并破坏邻近正常原子）。
3. **机理族 M3 · 单字符索引/符号笔误与查找表错位（Single-Char / LUT / Spec-Constant Defects）**：极小代码笔误在局部无报错，却系统性破坏几何、手性或统计力学守恒。代表：`MDTraj 1.11.2`（`neighborlist.cpp:141` `[1][0]` vs `[1][1]` 把 `b_y` 写成 `b_x`）、`RDKit 2026.09.3`（`PDBParser.cpp:219` 漏负号 `-1 → +1`）、`Vina`/`Uni-Dock`（`xs_vdw_radii[]` 索引错位致 `CG3 = 0.0 Å`）、`OpenMM 8.4/8.6.1`（`[[]]*N` 列表别名锁错 100% 羟基角 + `MonteCarloMembraneBarostatImpl.cpp` 漏 Hastings Jacobian 破坏细致平衡 + `GromacsTopFile` `comb-rule=1` 漏 `fudgeLJ`）、`OpenBabel`（V3000 写出 V2000 `CFG=6` 擦除手性）、`cpptraj`（`.gro` 盒矩阵错排致负体积；OpenMM DCD 被误读成 CHARMM 形状矩阵）。

---

## 二、优先推荐主文/核心证据 Top-12 候选池

| 编号 | 级别 | 工具与实测版本 | 精确源码根因（均未在 `HEAD` 修复） | 活体 `exit 0` 定量破坏 | 机理族 |
|---|---|---|---|---|---|
| `NC-01` | CRITICAL | `GROMACS 2026.4` | `grompp.cpp:2600–2740` 在 `cont_status()` (`-t`) 前执行 `calcPosresCom()`、`deformInitFlow()` 与 NVE Verlet 缓冲 | 1UBQ `refcoord-scaling=com`: **`+66,283 kJ/mol` (`+15,842 kcal/mol`)**、偏 `4.68 Å`；剪切流 100% 抹除 (`-1,492 kcal/mol`)；NVE `verlet-buffer-tolerance` 静默变 `-1`、30 ps 漂移恶化 **6.36×** | M1 |
| `NC-02` | CRITICAL | `RDKit 2026.09.3` | `PDBParser.cpp:218–220` 漏负号 (`charge = ptr[79] - '0'`) | PDB 第 79–80 列 `-1 → +1`、`-2 → +2`：布洛芬羧酸 `[O-] → [OH2+]`，`Cl- → [ClH2+]`，乙酸 MMFF94 **`ΔE = +25.50 kcal/mol`** | M3 |
| `NC-03` | CRITICAL | `RDKit 2026.09.3` | `PDBParser.cpp:440–475` (`PDBConformerLine`) 多 MODEL 漏过滤 `altloc` | 8 残基肽含单个 `altloc B`，MODEL 2 中 **85.7% (`60/70`)** 原子错位，**RMSD `2.460 Å`**，最大共价键长 `1.556 → 7.762 Å` | M1 |
| `NC-04` | CRITICAL | `AutoDock Vina 1.2.7` & `Uni-Dock 1.2.0` | `non_cache.cpp:119–123` 未清零 `minus_forces[G0..G3]` + 死 `t1` 重映射 + `atom_constants.h:283–331` 错位表致 `CG3 = 0.0 Å` | 大环默认 BFGS 瘫痪（`0.0000 Å`）或二进位移后 4/4 种子炸飞（`+79,799 kcal/mol`、`RMSD 16.63 Å`）；`CG3` `2.1 Å` 碰撞反转成吸引（`+2.585 → -0.043`）；`CG0..CG2` 丢 **34.3%** 疏水能 | M2 / M3 |
| `NC-05` | CRITICAL | `MDTraj 1.11.2` | `neighborlist.cpp:141` `periodicBoxVectors[1][0]` (`b_x`) 误写代替 `[1][1]` (`b_y`) + 未包裹 `insert()` | 1UBQ 截角八面体漏 **26.5% (`1,225/4,615`)** 接触、菱形十二面体漏 **12.9%**、正交盒漏 **45.8% (`22/48`)** 第一水合层、`pi_stacking` 漏 **72% (`36/50`)** | M3 |
| `NC-06` | CRITICAL | `MDAnalysis 2.11.0` | `topology/tpr/utils.py:484–485, 507–521` 丢弃 `bIntermolecularInteractions` 漏读 `do_ilists` + `int64` 错读 | 含 Boresch ABFE 键的 1UBQ TPR（`15,955` 原子）：`exit 0`、0 警告、全有限坐标——**100.00% 错乱**（中位 **`37.222 Å`**，Cα RMSD **`16.53 Å`**，跨分子键丢失） | M2 |
| `NC-07` | CRITICAL | `OpenMM 8.4` & `8.6.1` | `amber_file_parser.py:809` `atomConstraints = [[]]*N` 列表别名 | 1UBQ `ff14SB` (`constraints=HAngles`)：**100% (`11/11`)** SER/THR/TYR 羟基角锁错 **`+9.48°`**（`117.98°` vs `108.50°`），**`ΔE = +18.768 kcal/mol`**，**`max‖ΔF‖ = 1,228.97 kJ/mol/nm`**，建系慢 `3.3×` | M3 |
| `NC-08` | HIGH | `OpenMM 8.4` & `8.6.1` | `MonteCarloMembraneBarostatImpl.cpp:93–120` `ConstantVolume` 漏 Hastings Jacobian `+ kT ln(A'/A)` 与逆支集检查 | 破坏细致平衡（伪分布 `P(A) ∝ 1/A`），理想气体 20 种子中位面积塌缩 **41×**（`10,000 → 244.42 nm²`）*(注：稠密水短时受热噪声遮蔽，小盒/软膜/长时显著)* | M3 |
| `NC-09` | HIGH | `openmmforcefields 0.15.1` × `parmchk2` | `parmchk2.c:5700–5805` `-p` 置 `ipfilename=1` 跳过 `gaff_set=2` → 经验补参读 GAFF1 表；`GAFFTemplateGenerator` 必传 `-p gaff.dat -s 2` | `GAFFTemplateGenerator` 实测：`gaff-2.2.20` 命中 `5/92` 药（西他沙星 `K_θ -14.61%`，`max‖ΔF‖ = 120.0 kJ/mol/nm`）；`gaff-2.11` 命中 `8/172`（法莫替丁 **`K_θ -39.63%`**，**`ΔE = -3.001 kcal/mol`**，**`max‖ΔF‖ = 942.6 kJ/mol/nm`**） | M1 |
| `NC-10` | CATASTROPHIC | `cpptraj V6.24.0` / `HEAD` | (a) `Traj_Gro.cpp:81–86` `.gro` 对角优先九元盒线性填入行主序 `ucell`；(b) `Traj_CharmmDcd.cpp:474–538` 误判 OpenMM/NAMD DCD 为 CHARMM 形状矩阵（上游 PR `#1081` 仍未修全） | (a) 截角八面体体积 **`-85.57%`**，一般三斜盒**负体积 `-3,193 Å³`**；(b) OpenMM 8.4 六方 DCD `γ = 91.15°` vs `120°`，**PBC 距离 `25.62` vs `1.30 Å` (`19.7×`)** | M3 |
| `NC-11` | CRITICAL | `AmberTools respgen` & `tleap` | `respgen.c:270` `(int) minfo.dcharge` 截断 `0.99 → 0`；`tleap mol2File.c:168,173–187` `pdb_rname[4]` 栈溢漏 40 字节 + `sTypeAt[1]='\0'` | **Adagrasib (`+1`)** 两阶段 RESP 以 `exit 0` 变中性 `0.000 e`（**`ΔE = +961.66 kcal/mol`**，**`max‖ΔF‖ = 42,608 kJ/mol/nm`**）；`tleap saveMol2` 漏栈字节清零电荷，且把**舍曲林 `Cl → C`**、**溴西泮 `Br → B`** | M1 / M2 |
| `NC-12` | CRITICAL | `ParmEd 4.3.1` / `OpenBabel 3.1.0` / `Packmol 20.14.3–21.2.3` | `ParmEd` 漏取 CHARMM `epsilon` 绝对值 + 丢 1-4 LJ；`OpenBabel WriteV3000` 写非法 `CFG=6`；`Packmol output.f90` 越界读 `xcart(0)` | `ParmEd` CHARMM36+GAFF 致 `gmx 2026.4` `exit 0` 算出 **`Potential = nan`**；`OpenBabel` 擦除阿托伐他汀 `2/2` 手性且 `>999` 原子自动触发；`Packmol` 打 `"Success!"` 却将 **602/602** 1UBQ 原子塌成一点（**RMSD `42.27 Å`**） | M1 / M2 / M3 |

---

## 三、其余 19 项已活体复现候选与 3 项边界发现速查

全部 31 项逐条详情（含源码行号、版本与定量结果）均已结构化写入 [native_core_candidates.csv](../evidence/native_core_hunt/native_core_candidates.csv)：

- **AmberTools (`NC-13`–`NC-20`)**：`antechamber -fi ccif`（`mmcif.c:75` 抹零显式 `-nc 2`，二甲双胍 `ΔE = -58.48 kcal/mol`）、`antechamber -fi sdf/mdl`（忽略 `M  CHG`，偶电子 `±2` 药在未传 `-nc` 时 `exit 0` 跑成中性：`+37.52` 至 `-58.48 kcal/mol`）、`cpptraj Parm_Gromacs.cpp`（7 列 `[ atoms ]` + `;` 注释把全质量置 `0.0000`、元素 `XP`）、`sqm xmin.F90`（`maxcyc` 未收敛仍打印 `geometry converged !` 并 `exit 0`，`grms` 超限 `2,819×–7,874×`）、`antechamber` Gaussian Link1（`gcrt.c`/`divcrt.c`/`mopcrt.c` 同类漏 `\0` 栈缓冲 + 大小写永不匹配）、`parmcal.c`（`Si/Se→S`、`Cd→C`、`Pb→P`、`Hg→H`，力常数错 `-22.7%` 至 `-59.3%`）、`tleap saveMol2` 拆分为 `NC-11b`/`NC-11c`。
- **对接与化学信息学 (`NC-21`–`NC-26`)**：`Reduce 4.10/4.17` 三联故障（死 `break;` 将 `Hg` 判成氢并错质子化配位 Cys / `-Trim` 删 `Hg`；忽略 77–78 列将 4 字符配体碳 `CA10` 变钙金属；`HETATM` 缺省占有率置 `0.00` 漏掉 180° Asn 翻转）、`GNINA 1.3.3` 共价对接 `AddAtomConstraint(latom_index + 1)` 差一锁错原子（固定原子漂移 `0.4386 Å`）、`GNINA 1.3.3` `string_to_smina_type` 将 `Si` 与大写 `CL`/`BR` 映射为 `GenericMetal` 氢键供体（`ΔAffinity = -1.93` 至 `-2.23 kcal/mol`，`CNNscore 0.361 → 0.693`）、`OpenBabel mmcifformat.cpp` 合并 6 个 NMR 模型成单一碰撞团块并剥离全部 `altloc`、`OpenBabel pdbqtformat.cpp` `substr(64,6)` 截断 4 位小数负号（中性配体变 `+2.7114`）及 `mol2format.cpp` `(int)pcharge` 截断 `Cu`/`Fe`。
- **MD / 解析器与接缝 (`NC-27`–`NC-31`)**：`OpenMM 8.4/8.6.1` `GromacsTopFile`（`comb-rule=1` + NBFIX + `gen-pairs=yes` 漏乘 `C6` `fudgeLJ`，单 1-4 对错 `-22.1%` 翻转总势能符号）、`MDTraj` & `MDAnalysis` 共享 C `xdrfile.c`（死 `errval` + `NaN→INT_MIN` 擦除 `NaN` 为 `all_finite=True` 并破坏正常邻近原子 `±2.15×10⁶ nm`）、`Gemmi 0.7.5` `to_pdb.cpp`（`altloc A/B` 伴 `?`/`.` 静默删除 `SSBOND` 并输出无原子名 `LINK`）、`MDAnalysis calc_distances.h` & `Biotite geometry.py` 未约化三斜盒 MIC（合法单斜 `P21` 晶胞错 `4.85–6.15 Å`，剪切盒错 `8.70–9.67 Å`）及 `Biotite`/`BioPython` PDB 写出 `-999.9996` 溢列。
- **次级/边界发现（`SEC-01`–`SEC-03`，不计入 31 项活体物理命中）**：`GROMACS 2026.4 nnpotforceprovider.cpp:180–192`（静态源码确认：在 `centerAtomPositions()` 包裹坐标前构建 NNP 邻表与 `shiftVectors_`）；`PySCF 2.15.1` `libxc_itrf.c:36`（`MAX_THREADS=256` + `-DNDEBUG` 剥离断言，`OMP=257` 活体栈越界写仍 `exit 0`，`OMP=260` `SIGSEGV`）；`Packmol` `outside cube/box` 中点公式 `(xmax-xmin)/2` 错误及 `f8.3` `********` 溢写。

---

## 四、已核实清白的阴性对照（16 项）

详见 [negative_controls.csv](../evidence/native_core_hunt/negative_controls.csv)：`OpenFF Interchange 0.5.5.post1`（`<0.0015 kJ/mol` 跨三引擎一致）、`ASE 3.30.0` MIC/邻表（`0.0000 Å`）、`Gemmi 0.7.5 NeighborSearch` 与 `Biotite 2.0.0 CellList`（`0` 漏检）、`GROMACS 2026.4` HMR×FEP 显式报错与 HMR×`-vsite hydrogens`、`OpenMM 8.4` 常规 `amber14sb`/`charmm27`/`oplsaa`/`gromos54a7` 转换（`<= 0.004 kJ/mol`）、`PySCF 2.15.1` CPU 11 组解析/数值梯度与 `OMP=1 vs 8` 确定性、`cuEquivariance 0.14.1` CPU 与 `PyTorch 2.16.0` CPU Inductor `scatter_reduce`（`<1e-12`）、`MDAnalysis` 常规无 `[ intermolecular_interactions ]` TPR（`0.0000 Å`）等均通过严苛验证，应作为正面基线写入图谱。
