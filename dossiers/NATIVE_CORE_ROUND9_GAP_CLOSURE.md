# Round-9 Final Supply-Chain Gap-Closure Candidate Pool (`NC-502` – `NC-537`)

**状态：预印本前禁发（EMBARGOED UNTIL PREPRINT）** · [Round 1 (`NC-01`–`NC-31`)](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md) · [Round 2 (`NC-32`–`NC-132`)](NATIVE_CORE_ROUND2_CANDIDATES.md) · [Round 3 (`NC-133`–`NC-228`)](NATIVE_CORE_ROUND3_CANDIDATES.md) · [Round 4 (`NC-229`–`NC-279`)](W18_round4_ecosystem_expansion_and_probebench.md) · [Round 5 (`NC-280`–`NC-354`)](NATIVE_CORE_ROUND5_CANDIDATES.md) · [Round 6 (`NC-355`–`NC-414`)](NATIVE_CORE_ROUND6_CANDIDATES.md) · [Round 7 (`NC-415`–`NC-454`)](NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md) · [Round 8 (`NC-455`–`NC-501`)](NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md) · [W20 下游决策影响档案](W20_round8_downstream_decision_impact.md) · [Round-9 结构化 CSV](../evidence/native_core_hunt/native_core_candidates_r9.csv) · [150 项阴性对照 CSV](../evidence/native_core_hunt/negative_controls.csv)

本档案完成活跃开源 AI 药物研发供应链最后 6 款零覆盖核心缺口的纯 CPU 活体端到端验证与补丁核验（`REINVENT4`、`AiZynthFinder`、`Psi4`、`JAX / XLA`、`OpenDDE`、`BioEmu-2`）。所有入表条目均满足 **100% 活体执行 + 本地最小补丁验证通过 + 只读 GitHub 上游开放 Issue 与 PR 双重核查零重叠**，并保守剔除了策略下限（`GR-09`）、已知文档化自动微分语义（`J-WHERE`/`J-SQ`/`J-EIGH`）、网格/步长敏感性（`P-GRID`/`P-PCM`）、显性异常报错（`P-CP-H`/`P-ORDER`/`B08`）及次要元信息项（`O04`/`O09`/`O11`），净新增：
- **`36` 项截至 `2026-12-31` 在上游最新 `HEAD` 未修复、0 匹配开放 Issue/PR 且 `exit 0` 的静默失效（`NC-502`–`NC-537`）**；
- **`1` 项开放上游 Issue 对照项（`ISS-63`：`Psi4` `external_potentials` 解析 Hessian 失真，对应 `psi4/psi4#3589`）**；
- **`24` 组清白阴性对照（`NEG-127`–`NEG-150`）**。

**九轮累计总表规模（与 `manuscript/biorxiv_v1/` 锁定的 110 款 v1 预印本快照保持独立无冲突）**：
- **补充表 S0 被测组件总数**：**`116` 款**（净增 `SW-111`–`SW-116` 与文献 `[S124]–[S129]`；`113/116` 款含至少一条 S1 记录，`111/116` 款含活跃 `HEAD` 未修缺陷，3 款实测全清白对照包）；
- **补充表 S1 全量明细**：**`647` 条**（**`565` 项**最新 `HEAD` 未修 = `28` 项跨栈主干 + **`537` 项**源码取证；`3` 项极端边界；`79` 项 `C6` 版本/锁死/开放 Issue·PR 记录）；
  - 六大类别分布：`C1` `217` 项（`79/116` 款，`68.1%`）· `C2` `104` 项（`50/116` 款，`43.1%`）· `C3` `111` 项（`61/116` 款，`52.6%`）· `C4` `90` 项（`50/116` 款，`43.1%`）· `C5` `46` 项（`26/116` 款，`22.4%`）· `C6` `79` 项（`44/116` 款，`37.9%`）；
- **补充表 S2 正/阴性对照基线**：**`170` 项**（`20` 项跨栈标杆 + `150` 项底层清白阴性对照）。

---

## 一、Round 9 最具代表性 14 项缺口封箱标本

| 编号 | 归类 | 活跃开源组件 | 触发路径与根因（100% 活体复现 + 补丁验证、0 Open Issue/PR） | 活体 `exit 0` 定量破坏 |
| :--- | :--- | :--- | :--- | :--- |
| `NC-502` / `NC-503` | `C1 / M01` | **`REINVENT4`** `4.9.34` | `bond_maker.py` 尾部追加装饰键并删占位原子未翻转奇置换手性标签；删占位键丢失烯烃 `E/Z` 方向 | 布洛芬 `[R, S]` 骨架经 LibInvent 拼接 **100% 翻转为 `[S, R]`**；`E/Z` 烯烃对被合并并判 `[VALID, DUPLICATE]` |
| `NC-506` / `NC-508` / `NC-509` | `C2 / M06` · `C3 / M09` | **`REINVENT4`** `4.9.34` | `DoubleSigmoid` 预分配零数组把 `NaN` 变 `0.0`；LinkInvent 片段缓存仅按全产物 SMILES 建键；零权重有限端点绕过全 `NaN` 缺失判据 | 缺失端点令阿司匹林总分腰斩 `50%`；同产物不同连接体 `*CC*`/`*OCCO*` 互串陈旧 MW；正权重全 `NaN` 时几何平均返回**满分 `1.0`** |
| `NC-510` / `NC-511` | `C1 / M01` · `C3 / M08` | **`AiZynthFinder`** `4.4.1` | `sanitize=False` 后仅调 `SanitizeMol` 漏调 `AssignStereochemistry`；`Molecule.fingerprint` 缓存键遗漏 `chiral` | `E`/`Z` 肉桂酸均成 `UHFFFAOYSA-N`，仅含 `E` 酸库存下 **`Z` 酯被误判 `is_solved=True` 产出错误已解路线**；布洛芬对映体手性指纹汉明距由 `7` 归 `0` |
| `NC-512` / `NC-513` / `NC-514` | `C2 / M06` · `C3 / M08` | **`AiZynthFinder`** `4.4.1` | `CombinedScorer` 几何分支完全忽略权重；`RouteCollection.rescore` 不重排距离矩阵与元数据；MCTS 循环剪枝遍历全部模板结果 | 权重 `[1,3]`/`[3,1]` 均返回 `0.7071`（真值 `0.5946`/`0.8409`）；重排后聚类对错位（距离差 `0.3545`）；有效区域异构已解路线被剪光（`0` vs `1`） |
| `NC-516` / `NC-517` / `NC-518` | `C2 / M06` | **`Psi4`** `1.11` | `driver_util.py` 仅对 `PCM` 切差分却漏掉 `DDX/COSMO`；静电场 `perturb_h` 解析 Hessian 漏场响应；旧 `QMMMbohr/EXTERN` 静默丢外势 | `ddX/COSMO` 梯度偏 **`+2.27 kcal/mol/Å`**（返回真空导数）；静电场 Hessian 偏 `+0.00267 Ha/bohr²`；`QMMMbohr` 能量偏 **`+7.32 kcal/mol`** |
| `NC-519` / `NC-520` / `NC-521` | `C4 / M11` | **`JAX / XLA`** `0.12.2` | 极分解正交因子 $Q = U V^\top$ 按 SVD 反向规则在重奇异值除零；`betainc` 光滑端点 `0 * log(0)`；`linalg.norm` 无最大尺度缩放 | Kabsch/极分解在单位阵/重奇异值处导数 **`NaN`**（解析 `1.0`）；`betainc(1,3,0)` 导数 `NaN`（真值 `3.0`）；`float32` `[3e-30,4e-30]` 范数归 `0` 梯度 `inf` |
| `NC-529` / `NC-530` | `C4 / M11` | **`OpenDDE`** `2.0.1` | 链间碰撞用 `float32` 矩阵乘 `cdist` 致大平移相消；TFG 反式二面角（π rad）因反平行法向量叉积符号为 `0` 归零 | 全体平移 `4096 Å` 使 `1.25 Å` 无碰撞链对由 **`0` 碰撞跳为 `26` 碰撞**；理想反式二面角获 **`2.618 rad` 虚假惩罚**（对比 `BioEmu-2` 均精确通过） |
| `NC-523` / `NC-524` / `NC-526` / `NC-527` / `NC-528` | `C1 / M01` | **`OpenDDE`** `2.0.1` | mmCIF 写出覆写 `auth_seq_id`、擦除 `altloc`、过滤 `metalc`、裁掉未观测序列、将 RDKit 键级全转 `ANY/?` | `1IGT` **`7,454/12,956`** 原子编号漂移；`3NIR` `534` 个 `altloc` 全变 `.`；`4HHB` 丢 `4/4` 血红素铁配位键；`2Y4I` 丢 `136` 残基；配体键级全为 `?` |
| `NC-531` / `NC-532` / `NC-533` / `NC-536` / `NC-537` | `C4 / M11` · `C1 / M01/M04` | **`BioEmu-2`** `0.1.0rc0` | `rigid_align` 返回质心差而非 $\mu_{\text{tgt}} - \mu_{\text{src}} R^\top$；提取 RDKit 丢立体与电荷；加氢后规范命名依赖 SMILES 写法；`MSE` 写 `X` 清空修饰表 | `X R^T + t` 重建误差 **`3.867 Å`**；`4/4` 立体和胺 `+1`/锌 `+2` 归零；`CCCO` 与 `OCCC` 命名不同；`4/4` `MSE` 修饰重导入归零 |

---

## 二、Round 9 三份完整技术报告入口

1. **生成式小分子设计与逆合成（`REINVENT4` 8 项 + `AiZynthFinder` 6 项 + `11` 组对照 `NEG-127`–`137`）** — [`report_r9_gen_retro.md`](../evidence/native_core_hunt/r9_reports/report_r9_gen_retro.md)
2. **量子化学与独立科学编译底座（`Psi4` 3 项 + `ISS-63` `psi4#3589` + `JAX / XLA` 3 项 + `7` 组对照 `NEG-138`–`144`）** — [`report_r9_qm_jax.md`](../evidence/native_core_hunt/r9_reports/report_r9_qm_jax.md)
3. **2026 前沿共折叠与平衡态构象系综（`OpenDDE` 9 项 + `BioEmu-2` 7 项 + `6` 组对照 `NEG-145`–`150`，覆盖 `32` 项跨工具对称对照）** — [`report_r9_opendde_bioemu2.md`](../evidence/native_core_hunt/r9_reports/report_r9_opendde_bioemu2.md)
