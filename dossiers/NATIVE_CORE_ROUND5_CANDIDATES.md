# Round-5 Ecosystem Expansion Candidate Pool (`NC-280` – `NC-354`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round 1 (`NC-01`–`NC-31`)](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round 2 (`NC-32`–`NC-132`)](NATIVE_CORE_ROUND2_CANDIDATES.md) · [Round 3 (`NC-133`–`NC-228`)](NATIVE_CORE_ROUND3_CANDIDATES.md) · [Round 4 (`NC-229`–`NC-279`)](W18_round4_ecosystem_expansion_and_probebench.md) · [Round-5 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r5.csv) · [69 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv)

本档案汇集第五轮生态扩展审计中严格去重后的 **75 项全新、活体 CPU 复现（`exit 0`）、截至 `2026-12-31` 在最新上游 `HEAD` 仍未修复且 0 匹配开放 Issue** 的静默科学计算失效（`NC-280`–`NC-354`），覆盖 **21 个全新开源软件包**（以及 `PySCF`、`MACE`、`AmberTools`、`ProDy`、`DeepChem`、`ProteinMPNN`、`BoltzGen`、`Chai-1` 中尚未覆盖的独立代码路径）。本轮同时单列 `28` 项已存在开放上游 Issue/PR 的版本对照项（`ISS-14`–`ISS-41`）、`3` 项已安装版本存在但已在最新 `develop` 修复的对照项（`INST-10`–`INST-12`），以及 **`12` 组全新清白阴性对照**（`NEG-58`–`NEG-69`，含 **`PySCF` CPU 核心 10/10 解析梯度与有限差分一致至 `1.22e-9`–`1.92e-9 Eh/bohr`** 的明星正面标杆）。

**五轮累计候选池与补充总表口径**：
- **活体实测静默失效主集**：**`382` 项** = `28` 项跨工具交接缝/加速开关主干机制 + **`354` 项**最新上游 `HEAD` 未修源码级活体取证（Round 1 `31` + Round 2 `101` + Round 3 `96` + Round 4 `51` + Round 5 `75`），覆盖 **83 个主流开源工具、质检裁判与公开基准**；
- **按四条原则分布**：原则一（跨软件信息无损）`162` 项 · 原则二（生成与打分对齐）`88` 项 · 原则三（并行与初态独立）`64` 项 · 原则四（数值精度够分辨）`63` 项 · 公开基准卫生（`B0`）`5` 项；
- **边界/历史对照与清白标杆**：另单列 `3` 项边界发现、`53` 项上游已修或已登记开放 Issue 对照项（不计入未修总数），以及补充表 S2 共 **`89` 项**正面工程标杆与清白阴性对照（`20` 项跨栈标杆 + `69` 项底层内核阴性对照）。

> **严格去重与跨轮次独立互证说明**：第五轮并行审计过程中独立复现并交叉证实了第四轮已收录的 **8 项**缺陷（`NC-249` `ProDy` 加权 Kabsch 权重平方、`NC-252` `ProDy` `altloc='all'`、`NC-255` `ProteinMPNN` 绑定循环变量串链、`NC-257` `ProteinMPNN` `--path_to_fasta` 链序错配、`NC-258` `ProteinMPNN` 多态采样、`NC-263` `DeepChem` `MolGraphConv`、`NC-264`/`NC-265` `DeepChem` 特征化/评估边界、`NC-274` `tblite` 部分周期边界）以及 `1` 项约定差异项；上述重叠条目均已从第五轮净新增池中**严格剔除**，零重复计入。

---

## 一、Round 5 最具代表性 Top-16 教科书标本（按四条原则优选）

本批标本将图谱从早期对接、共折叠与经典 MD 完整延伸至 **量子化学与 MolSSI 基础设施（`QCEngine` / `QCElemental` / `cclib` / `torch-dftd` / `DFT-D4`）**、**自由能分解与口袋/结构比对（`MMPBSA.py` / `gmx_MMPBSA` / `pdb4amber` / `US-align` / `fpocket`）**、**化学清洗与公开盲测平台（`ChEMBL` / `Datamol` / `Medchem` / `Molfeat` / `ProDy` / `Polaris` / `PyTDC`）**，以及 **抗体工程与构象系综（`ANARCI` / `AbNumber` / `BioEmu` / `ColabFold` / `ESM`）**：

| 编号 | 对应原则 | 权威工具与版本 | 极简根因（均 `HEAD` 未修、0 Open Issues） | 活体 `exit 0` 定量破坏 |
| :--- | :--- | :--- | :--- | :--- |
| `NC-280` | 原则四（单位量纲） | **`QCEngine` `HEAD`** | `RDKitHarness` 将 RDKit 返回的 `kcal/mol` 误用 `kJ/mol → Hartree` 因子转换，且对 `CalcGrad()` 乘反 `bohr/Å` 换算方向 | 能量系统性错 **`4.184×`**；解析梯度与有限差分比值达 **`3.571×`**（方向正确但幅值全错） |
| `NC-281` | 原则一（手性无损） | **`QCElemental` `HEAD`** | `Molecule.orient_molecule()` 独立调整主惯性轴特征向量符号而未强制 `det(R) = +1` | 手性分子 `CHBrClF` 四面体有向体积由 `+13.53` 翻为 **`-13.53 bohr³`**，一对对映体塌缩为完全相同坐标（反射 RMSD **`1.2366 Å`**） |
| `NC-284` / `NC-285` / `NC-286` | 原则一 / 原则四 | **`cclib` `HEAD`** | `makepyscf` 默认 `charge=0, mult=1` 强覆写对象元数据；`makepyscf_mos` 漏做 `eV → Hartree`；`makecclib(mf)` 漏转置 AO×MO 系数矩阵 | 三重态 `O2` 与双阴离子 `O2^2-` 静默改算中性单重态；轨道能放大 **`27.211×`**；MO 系数正交性残差 **`max\|C^T S C - I\| = 1.4205`** |
| `NC-292` / `NC-294` | 原则四（周期物理） | **`torch-dftd` & `DFT-D4` `HEAD`** | `torch-dftd` 周期三体 ATM (`abc=True`) 多镜像边覆写 `C6` 破坏自动微分；`DFT-D4` 对 1D/2D 部分周期沿非周期轴叠加三维晶格镜像 | `torch-dftd` 原子力偏差 `4.67e-5 eV/Å`（同时合力守恒 `3.25e-18` 欺骗单测）；`DFT-D4` 1D/2D 平板色散能与受力被假三维镜像污染 |
| `NC-296` | 原则一（解析错列） | **`MMPBSA.py` & `gmx_MMPBSA` `HEAD`** | 两套解析器均硬编码 `3D-RISM` `solutePotentialEnergy` 固定列索引，遇含空格 `H-Bond` 列整体右移一列 | 结合溶剂化能由真值 `-7.51` 静默错读为 **`-12.71 / -10.25 kcal/mol`** |
| `NC-297` / `NC-298` | 原则三（帧态覆写） | **`gmx_MMPBSA` `HEAD`** | 仅配体开 QM 时纯 MM 受体解析命中最小化续行，将第 `1..4` 帧反复写入第 `0` 帧槽位；末端残基丙氨酸突变致分解帧计数器停摆 | 受体能量由 `-0.0796` 暴跌至 **`-448.84 kcal/mol`**；末端突变单残基分解由 `0.65` 虚增至 **`133.46 kcal/mol`** |
| `NC-299` / `NC-300` | 原则二（自由能公式） | **`MMPBSA.py` `24.8 / 26.0`** | 多轨迹成对分解 (`idecomp=3/4`) 直接输出原始求和与平方和未除以帧数；准谐熵突变 `ΔΔG` 错加而非减去 `T·ΔS` | 成对贡献放大 `N` 倍（`23.21 → 116.07 ± 2694.68 kcal/mol`）；400 帧体系突变 `ΔΔG` 直接**正负号翻转**（`+2.06 → -1.93 kcal/mol`） |
| `NC-305` / `NC-306` / `NC-307` | 原则一（前处理拓扑） | **`pdb4amber` `24.8 / 26.0`** | 二硫键 `CONECT` 缓存未随加氢与 `TER` 重排更新；`--leap-template` 把 0-based 缺口索引送入 1-based `tleap deleteBond`；丢弃头尾环肽 `LINK/CONECT` | 二硫键失效（`1CRN` `3/3 → 0/3`，`1BPI` `0/3`，`1INS` `1/6`）；误删完好肽键 `8.C–9.N`；`1SFI` 环肽闭环丢失 |
| `NC-311` / `NC-313` | 原则三 / 原则一 | **`US-align` `HEAD`** | `-TMscore 2 -ter 1` 按出现顺序而非链 ID 配对；mmCIF 解析器将多字符链名截断为首字母（`AAA`/`AAB → A`） | 相同二聚体互换链顺序丢失整条链（`RMSD 9.28 Å`，`TM 0.8889`）；`AAA`/`AAB` 碰撞致真 `TM = 1.000` 骤降至 **`0.460`**（`RMSD 19.55 Å`） |
| `NC-315` | 原则二（口袋识别） | **`fpocket` `4.2.5`** | mmCIF 带配体链选项 (`-a B -l 1`) 的 `OR` 表达式缺少括号，仅对单个分支施加模型号过滤 | 将 NMR 全部模型的配体坐标混入 Model 1：`1B8Q` 口袋体积膨胀 **`6.90×`**（`2,283 → 15,759 Å³`），成药性分由 **`0.887` 归零至 `0.000`** |
| `NC-328` / `NC-329` | 原则四 / 原则一 | **`ProDy` `2.6.1 / HEAD`** | `DCDFile` 晶胞角换算系数误用 `π²` 而非 `180/π`；`writeDCD(DCDFile)` 对同一晶胞做两次 CHARMM 盘序变换把 `cos(90°)=0` 写入晶轴 `b` | 非正交晶胞角 `109.47° → 93.10°`；正交 `50×50×80 Å` 溶剂盒复制后体积由 **`200,000 Å³` 塌缩至 `0 Å³`** |
| `NC-320` / `NC-322` / `NC-324` | 原则三 / 原则一 / 原则二 | **`ChEMBL` / `Datamol` / `Medchem`** | `ChEMBL` 先标准化将 `DMSO` 变两性离子导致去溶剂匹配失败；`Datamol` `charge_neutral=True` 直接清零形式电荷不补氢；`Medchem` 非金属表从 `Z=2` 起始 | `DMSO` 溶剂泄漏（`+78.136 Da`）；羧酸根变成中性氧自由基 `[O]`；阿司匹林显式氢被算成 **`8` 个重金属**（氘代药算成 `6` 个重金属） |
| `NC-334` / `NC-333` | 原则二 / 基准卫生 (`B0`) | **`Polaris` & `PyTDC` `HEAD`** | `Polaris` 对接覆盖率硬编码 `refId=-1` 仅算首个参考构象且 `assert ValueError(...)` 永真静默截断；`PyTDC` `create_fold_time` 边界 `>=` 泄漏 | 多构象参考对接覆盖率随排序由 **`100%` 跌至 `0%`**；时间划分将训练/验证边界样本直接漏入测试集（`12/4/4 → 11/4/5`） |
| `NC-338` / `NC-339` | 原则二 / 原则一 | **`ProteinMPNN` `HEAD`** | `tied_sample()` 遇绑定组任一链缺失残基 (`mask=0`) 在固定位点守卫前直接广播 `'X'`；`--homooligomer 1` 越界跨链混叠 | 任意键序下 `B6` 缺失均将已解析且明确锁定的 `A6` 覆写为 `'X'`；`B40` 缺失将绑定索引溢出映射到链 `C1` |
| `NC-342` / `NC-343` | 原则四（几何数学） | **`BioEmu` `HEAD`** | `_add_oxt_to_terminus()` 沿 `CA–C` 轴反射羰基氧符号写反；`kabsch_align()` 将 `det(R)=+1` 符号向量乘在 `V` 的行而非列 | 生成非物理末端羧基 `C–OXT = 3.398 Å`（键角 `16.97°`，偏离晶体 `4.458 Å`）；触发反射对齐时 RMSD 劣化 **`+2.762 Å`** |
| `NC-349` / `NC-350` / `NC-351` | 原则一 / 原则二 | **`ESM` `HEAD`** | `from_mmcif` 跨插入码递增残基号致坐标查表失败；`lddt_ca` 用 `mobile_indices` 切片参考掩码；`compute_rmsd(per_residue)` 除以 `9` 标量而非 `3` 原子 | `1IGT B` 链丢弃 **`7/8`** CDR 插入码残基；`+8 Å` 错位子集伪造 **`lDDT = 1.0000`**（真值 `0.8334`）；逐残基 RMSD 精确低估 **`sqrt(3)`（`-42.3%`）** |

---

## 二、Round 5 四大领域板块分项汇总（全量明细见 CSV）

1. **量子化学、色散校正与 MolSSI 基础设施（`NC-280`–`NC-295`，`16` 项活体未修 + `7` 项开放 Issue `ISS-14`–`20` + `3` 项已安装旧版 `INST-10`–`12`）**：
   - 覆盖：`QCEngine`（1）、`QCElemental`（3）、`cclib`（6）、`PySCF`（1，仅 `cubegen.get_volume_element()` 体积元歧义）、`MACE`（1）、`torch-dftd`（2）、`DFT-D4`（2）；另单列 `simple-dftd3`（`ISS-14`–`15`）、`cclib`（`ISS-16`–`19`）、`TorsionDrive`（`ISS-20`）及 `MACE 0.3.17` 已在 `develop` 修复的 `INST-10`–`12`。
2. **MM/PBSA 自由能分解、Amber 预处理、结构比对与口袋检测（`NC-296`–`NC-319`，`24` 项活体未修 + `5` 项开放 Issue `ISS-21`–`25`）**：
   - 覆盖：`MMPBSA.py & gmx_MMPBSA`（1 共享 + `gmx_MMPBSA` 3 + `MMPBSA.py` 6）、`pdb4amber`（5）、`US-align` & `TM-score`（4）、`fpocket`（1）、`pdb-tools`（4）；另单列 `pdb-tools`（`ISS-21`–`23`）与 `fpocket`（`ISS-24`–`25`）。
3. **配体标准化、药化过滤、分子特征化、ProDy 轨迹与 ML 基准（`NC-320`–`NC-337`，`18` 项活体未修 + `10` 项开放 Issue `ISS-26`–`35`）**：
   - 覆盖：`ChEMBL Structure Pipeline`（2）、`Datamol`（1）、`Medchem`（3）、`Molfeat`（2）、`ProDy`（5）、`PyTDC`（1）、`Polaris`（3）、`DeepChem`（1）；另单列 `Datamol`（`ISS-26`）、`PyTDC`（`ISS-27`–`28`）、`DeepChem`（`ISS-29`–`35`）。
4. **抗体编号、构象系综、共折叠与序列逆折叠管线（`NC-338`–`NC-354`，`17` 项活体未修 + `6` 项开放 Issue `ISS-36`–`41`）**：
   - 覆盖：`ProteinMPNN`（2）、`ANARCI`（1）、`AbNumber`（1）、`BioEmu`（2）、`ColabFold`（5）、`ESM`（4）、`Chai-1`（1）、`BoltzGen`（1）；另单列 `ColabFold`（`ISS-36`）、`ProteinMPNN`（`ISS-37`–`38`）、`ESM`（`ISS-39`–`40`）与 `Chai-1`（`ISS-41`）。

---

## 三、Round 5 实测清白阴性对照与工程标杆（`NEG-58` – `NEG-69`，累计 `69` 项）

延续“先肯定原生契约稳健区、再刻画静默边界”的图谱准则，第五轮在相同审计协议下完整记录了 **`12` 组清白通过的工程标杆**（完整定量结果见 [`negative_controls.csv`](../evidence/native_core_hunt/negative_controls.csv) 与补充表 S2）：

- **`NEG-58` · `PySCF` `2.15.1 / HEAD`（本轮明星正面标杆）**：覆盖 `RHF`、`Newton-RHF`、`ddCOSMO`、`C-PCM`、`QM/MM` 点电荷、`PBE`、`PBE+D3(BJ)`、`PBE+D4`、`ROKS/UKS O2` 等 **10 类方法**的解析梯度与中心有限差分全数精确吻合（`max|dG| = 1.22e-9` 至 `1.92e-9 Eh/bohr`）；`QM+MM` 牛顿第三定律合力守恒至 `1.56e-15`；原生 Molden 往返系数偏差 `5.0e-15`；简谐热化学/零点能精确至 `3e-11 Eh`；硅周期性 `k`-点反序不变性达 `1e-15 Eh/cell`。
- **`NEG-59` · `MACE` & `torch-dftd` & Grimme 色散**：`MACE-OMOL` 标量电荷/自旋缓存失效与应力/维里有限差分全通过；`torch-dftd` 两体色散（`abc=False`）力与应力精度达 `5.27e-11 eV/Å` / `3.24e-12 eV/Å³`；`s-dftd3` / `DFT-D4` / `tblite` `ASE set()` 与冷启动逐位一致。
- **`NEG-60` · `cclib` & `QCElemental` & `QCEngine` & `TorsionDrive`**：`cclib` 6 引擎 SCF 总能解析全准；`QCElemental` 二聚体核排斥能与虚原子零权重精确；`QCEngine` `Psi4`/`s-dftd3`/`DFT-D4`/`xTB` 梯度与有限差分一致；`TorsionDrive` 周期角归一与 1→0 约束索引无误。
- **`NEG-61` · `US-align` & `TM-align`**：空白链 ID、负残基号刚体变换、`DNA (1BNA)`/`RNA (1ZIH)` PDB 与 mmCIF 一致性（`RMSD 0.00 Å, TM 1.0000`）及 `-het` `MSE` 处理全部通过。
- **`NEG-62` · `gmx_MMPBSA` & `MMPBSA.py`**：交互熵（`IE`）、`C2` 累积量、`NMODE` 单位换算与 `19/19` 帧非末端丙氨酸/甘氨酸扫描手性、电荷和质量全部精确守恒。
- **`NEG-63` · `fpocket` & `mdpocket` & `pdb-tools`**：5 套 RCSB 复合物共 `69/69` 个口袋 PDB vs mmCIF JSON 逐项一致、蒙特卡洛体积定种复现、`mdpocket` 重复帧网格 SHA-256 逐位一致。
- **`NEG-64`–`NEG-66` · `ChEMBL` / `Datamol` / `Medchem` / `ProDy`**：`ChEMBL` `6/6` 临床药盐/水合物提取与 `16/16` V2000/V3000 增强立体化学往返无损；`Datamol`/`Medchem` 默认清洗与 `10/10` Lipinski/SMARTS 规则全准；`ProDy` `GNM/ANM` 矩阵与前 10 非零特征值精度达 `2.96e-14`、无权 Kabsch 对齐精确。
- **`NEG-67`–`NEG-69` · `ColabFold` / `BioEmu` / `BoltzGen` / `Chai-1`**：`ColabFold` 多聚体冒号断链与 `76/76` `pLDDT` CIF 往返零误差；`BioEmu` 骨架重建与 `PDB/XTC` 往返误差 `0.004986 Å`；`BoltzGen` 环肽/二硫键全局索引映射与 `Chai-1` `5.5 Å` 口袋约束全通过。
