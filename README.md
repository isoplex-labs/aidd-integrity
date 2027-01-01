# 现代 AI 药物设计计算工具链的静默失效图谱

**An atlas of silent failures in modern AI drug design toolchains**

**目标期刊与当前版本**：*Nature Computational Science*（`Analysis`） · **`bioRxiv v2` 全套多图正式提交包**（`Main Figures 1–6` + `Extended Data Figures 1–2` + `Main Tables 1–3` + `Extended Data Tables 1–2` + `Supplementary Tables S0–S3`；`116` 款工具 / `647` 条 S1 根因 / `170` 项 S2 对照 / `W20` `141,710` 行反事实 / `896` 个独立分类公开仓库评估；同时完整只读归档已投稿的 `bioRxiv v1` `110` 款单图快照）  
**核心文稿与投稿导航**：[**`bioRxiv v2` 全英文提交包与编译 PDF**](manuscript/biorxiv_v2/BIORXIV_V2_SUBMISSION_CHECKLIST.md) · [英文正文 v2 (`MANUSCRIPT_BIORXIV_V2_EN.md`)](manuscript/MANUSCRIPT_BIORXIV_V2_EN.md) · [中文正文 v2 (`MANUSCRIPT_DRAFT_V2_ZH.md`)](manuscript/MANUSCRIPT_DRAFT_V2_ZH.md) · [v1 → v2 修订摘要](manuscript/biorxiv_v2/V1_TO_V2_REVISION_SUMMARY.md) · [`Figure 1` (`v1 → v2`) 同步对齐指南](manuscript/biorxiv_v2/FIG1_V1_TO_V2_SYNC_GUIDE.md) · [纯英文补充材料总表 v2 (`S0–S3`, `[S1]–[S129]`)](manuscript/SUPPLEMENTARY_INFORMATION_V2_EN.md) · [离线 Top-15 负责任披露与最小补丁包 (`PKT-01`–`PKT-15`)](upstream_disclosures/v2_patch_packets/README.md) · [已投稿 `bioRxiv v1` 锁定存档 (`110` 款单图版)](manuscript/biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md)

![早期 AI 药物设计多软件串联流程与 6 大类别 × 19 种具体错误模式双维度静默失效层级图谱（116 款组件 · 647 条根因 · 170 项对照）](manuscript/figures/atlas_ncs_en/out/fig1_atlas_overview.png)

---

## 一、研究范围、去重准则与双维度二级层级图谱（`v2` 全景）

现代早期计算药物设计普遍将分子预处理、分子对接、生成化学、逆合成规划、全原子共折叠、从头蛋白设计、量子化学、机器学习势函数与分子动力学串联为自动化流程。我们按五个功能层事前设定客观纳入准则（学术引用量、月下载量、多药企联合基准参与度及 2025–2026 活跃开源供应链），系统评测了 **116 款主流与活跃开源计算软件、结构质量评估工具与公开活性基准**（全部 116 款组件的版本、纳入依据与原始发表文献 `[S1]–[S129]` 见 [补充表 S0](manuscript/SUPPLEMENTARY_INFORMATION_V2_EN.md)；已提交的 [bioRxiv v1 预印本投稿包](manuscript/biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md) 原样只读保留在 `110` 款 / `610` 条快照，而 [`bioRxiv v2` 投稿包](manuscript/biorxiv_v2/BIORXIV_V2_SUBMISSION_CHECKLIST.md) 在此基础上全面整合了 [Round-9 六包缺口封箱](dossiers/NATIVE_CORE_ROUND9_GAP_CLOSURE.md)、[W20 Round-8 下游反事实及 `356` 仓库暴露率普查](dossiers/W20_round8_downstream_decision_impact.md)、全英文 `6` 主图 + `2` 扩展数据图、离线 Top-15 披露补丁包与 `aidd-integrity v0.2.0`）。

测试在记录 **`170` 项**稳健参考基线与阴性对照（[补充表 S2](manuscript/SUPPLEMENTARY_INFORMATION_V2_EN.md)）的同时，按**单一独立代码缺陷根因或跨工具接口失配机制**严格去重，并结合按 `6 × 19` 图谱模式驱动的跨工具通用不变量定向回扫（[Round-7](dossiers/NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md)）、活跃开源供应链扩展（[Round-8](dossiers/NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md) · [Round-9](dossiers/NATIVE_CORE_ROUND9_GAP_CLOSURE.md)）及红队源码逐条复核（[红队纠错记录](manuscript/REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md)），共检出 **`647` 处**不触发程序报错却改写分子结构、物理能量或候选排序的静默失效根因（其中 **`565` 项**截至最新开发主分支 `HEAD` 仍未修复，波及 `111/116` 款组件 [`95.7%`]，含任意 S1 记录者为 `113/116` 款，另有 `3` 款本次实测全部通过的阴性对照包；**`3` 项**为极端边界情形；**`79` 项**属于当前 PyPI/Conda 正式发行版滞后、下游依赖锁定或已有公开 Issue/PR 尚未合入主分支）。图谱同时报告**独立缺陷位点数**与**受影响组件比例（款 / `116`）**，并与 **6 项运行前亚毫秒校验（`G1–G6`）**一一对应：

| 一级类别（独立位点数 · 波及被测组件比例） | 涵盖的二级具体错误模式（`1.1–6.2`） | 一一对应运行前校验（`G1–G6`）与参考基线 |
| :--- | :--- | :--- |
| **第一类（`C1`）· 分子结构与力场参数在文件读写、预处理和转换中被改写**<br>（`217` 项位点，严重 `79`；波及 **`79/116` 款，`68.1%`**） | **1.1** 列宽或非标字段读错元素、电荷与成键（`152` 项 · `61` 款）<br>**1.2** 结构清洗与蛋白修补生成非天然异构体（`28` 项 · `11` 款）<br>**1.3** 力场参数与物理单位跨软件转换受损（`31` 项 · `19` 款）<br>**1.4** 等价字符串写法或有向边排序改变手性与排名（`6` 项 · `8` 款） | **基线**：`OpenFF Interchange`（`86/86`）；`OpenFF NAGL`；`Meeko` 同电离态模板还原（`50/50`）；`SELFIES`（`28/28`）。<br>**`G1`**：核对分子图同构、邻接置换手性奇偶、闭环键长、CCD 金属氧化态与磷酰胺电离态；清洗 `.sdf` 异常价态列；保留多表 `CMAP` |
| **第二类（`C2`）· 结构生成与能量打分阶段的分子构象或物理环境不一致**<br>（`104` 项位点，严重 `37`；波及 **`50/116` 款，`43.1%`**） | **2.1** 生成与亲和力打分使用不同配体构象（`3` 项 · `2` 款）<br>**2.2** 接口丢失净电荷、辅因子、溶剂/外场、跨链接触或显式氢上下文（`87` 项 · `47` 款）<br>**2.3** 自由能与多时间步力场覆盖、软核遗漏或积分顺序打乱（`14` 项 · `5` 款） | **基线**：`Boltz-2` 第一阶段物理势引导（`0/120` 翻转）；`OpenFE` 自动电中和；`Psi4` 显式 `external_potentials` 梯度。<br>**`G2`**：固定生成构象送入打分；校验净电荷与电子奇偶、`ddx`/外场路由、跨链枚举、辅因子占位、最小镜像封端及物理积分序 |
| **第三类（`C3`）· 并行运行、历史数据残留与模拟启动顺序导致结果不可复现**<br>（`111` 项位点，严重 `35`；波及 **`61/116` 款，`52.6%`**） | **3.1** 连续处理多样本/多帧混入前序缓存或改写输入（`78` 项 · `51` 款）<br>**3.2** 多线程乱序、共用随机流、线程原地改坐标或拼批串扰（`24` 项 · `23` 款）<br>**3.3** 局部变量未清空、负下标回绕、异步流或启动写反（`9` 项 · `8` 款） | **基线**：`AutoDock Vina` 跨核一致；`GNINA` 重打分复现；官方 `OrbMol-v2` 状态刷新。<br>**`G3`**：分子哈希独立种子、缓存完整键值与输入深拷贝隔离；`Uni-Dock` 单线程配 `4×MPS`（快 `2.66×`）；离线改氢质量后再按 `300 K` 赋速 |
| **第四类（`C4`）· 低精度浮点数、底层编译器与数值边界引发的精度失真**<br>（`90` 项位点，严重 `30`；波及 **`50/116` 款，`43.1%`**） | **4.1** 几何对齐、旋转算子、二面角、热化学与统计数值奇点（`84` 项 · `44` 款）<br>**4.2** 体系总能量基数过大超出单精度有效位数（`3` 项 · `3` 款）<br>**4.3** 图编译器合并步骤算错总能且导数为零（`2` 项 · `4` 款）<br>**4.4** `FP8` 中位数正常但个别样本滑脱且跨显卡异（`1` 项 · `3` 款） | **基线**：`PySCF` CPU 解析梯度（`10/10`）；`JAX` 稀疏归约（`18/18`）；`AIMNet2` 末端 `FP64` 累加；`OpenMM` 默认 `mixed`。<br>**`G4`**：按 $N_{\text{crit}}$ 核查，内层 `>= FP32` + `FP64-E0` 拆分读出，核验刚体对齐重构与 `atan2` 二面角；关键界面禁用无锚定 `FP8` |
| **第五类（`C5`）· 质量评估指标自身算错与公开评测基准存在数据错误**<br>（`46` 项位点，严重 `15`；波及 **`26/116` 款，`22.4%`**） | **5.1** 评估公式错量纲、二次开方、旋转翻结论或检索漏镜像（`14` 项 · `11` 款）<br>**5.2** 无参考几何质检职责盲区，或打分截断/默认零值（`17` 项 · `16` 款）<br>**5.3** 自评置信度判据失灵，基准切分与数据集含泄漏或错标（`15` 项 · `9` 款） | **基线**：`US-align`（`SO(3)` 不变且拒镜像）；`PoseBusters redock`；`TDC` 8 个数据集。<br>**`G5`**：无参考检查串联输入 `SMILES` 手性（含手性磷）回查；执行 `SO(3)` 旋转与镜像不变性核验、修正 `ipSAE` 及母核互斥切分 |
| **第六类（`C6`）· 软件依赖版本锁死、正式发行版滞后与版本升级引入退化**<br>（`79` 项版本记录，严重 `15`；波及 **`44/116` 款，`37.9%`**） | **6.1** 上游已修但下游锁定旧依赖或正式版滞后（`16` 项 · `11` 款）<br>**6.2** 版本升级丢失精度保护或公开 Issue/PR 长期未合入（`63` 项 · `35` 款） | **`G6` 实装环境校验**：容器构建与任务启动前运行 `aidd-integrity benchmark --live`、`audit-lammps` 与 `audit-psi4`，实测已安装依赖行为 |

---

## 二、`bioRxiv v2` / NCS 正文 6 张纯英文主图、扩展数据与补充材料

为严格契合 *Nature Computational Science*（`Analysis`）与 `bioRxiv v2` 出版级体例：
- **正文 6 张纯英文双栏主图（`183 mm`，`600 DPI` PNG + 矢量 PDF，`0` CJK 字符）**：[`fig1_atlas_overview`](manuscript/figures/atlas_ncs_en/out/fig1_atlas_overview.png) · [`fig2_principle1_lossless`](manuscript/figures/atlas_ncs_en/out/fig2_principle1_lossless.png) · [`fig3_principle2_alignment`](manuscript/figures/atlas_ncs_en/out/fig3_principle2_alignment.png) · [`fig4_principle3_determinism`](manuscript/figures/atlas_ncs_en/out/fig4_principle3_determinism.png) · [`fig5_principle4_precision`](manuscript/figures/atlas_ncs_en/out/fig5_principle4_precision.png) · [`fig6_ecosystem_and_remediation`](manuscript/figures/atlas_ncs_en/out/fig6_ecosystem_and_remediation.png)
- **扩展数据（Extended Data）**：`Extended Data Tables 1–2`（内嵌于 [`Manuscript_bioRxiv_v2.pdf`](manuscript/biorxiv_v2/Manuscript_bioRxiv_v2.pdf)）+ [`ed_fig1_cost_and_overhead`](manuscript/figures/atlas_ncs_en/out/ed_fig1_cost_and_overhead.png) + [`ed_fig2_live_environment_audit`](manuscript/figures/atlas_ncs_en/out/ed_fig2_live_environment_audit.png)（含 `W20` 六模块反事实汇总）。
- **编译 PDF 与机器可读补充数据表（`manuscript/biorxiv_v2/`，`0` CJK 字符）**：
  - 主手稿 PDF（`Isoplex Labs v1.6` 模板）：[`manuscript/biorxiv_v2/Manuscript_bioRxiv_v2.pdf`](manuscript/biorxiv_v2/Manuscript_bioRxiv_v2.pdf)
  - 补充材料 PDF（`S0–S3` + `W20` 暴露普查 + `PKT-01`–`PKT-15` + `[S1]–[S129]`）：[`manuscript/biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf`](manuscript/biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf)
  - `Supplementary Data 0–2` CSV：[`Supplementary_Data_0_Software_Inventory_116.csv`](manuscript/biorxiv_v2/Supplementary_Data_0_Software_Inventory_116.csv) · [`Supplementary_Data_1_Silent_Failures_647.csv`](manuscript/biorxiv_v2/Supplementary_Data_1_Silent_Failures_647.csv) · [`Supplementary_Data_2_Verified_Controls_170.csv`](manuscript/biorxiv_v2/Supplementary_Data_2_Verified_Controls_170.csv)
  - `W20` 下游反事实证据包：[`evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md`](evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md) · [`evidence/supplementary_w20/README.md`](evidence/supplementary_w20/README.md)
  - 离线 Top-15 负责任披露与最小补丁包（仅离线归档，不自动提交上游）：[`upstream_disclosures/v2_patch_packets/README.md`](upstream_disclosures/v2_patch_packets/README.md)

---

## 三、一键核验、图形/PDF 重建与 `aidd-integrity v0.2.0` CLI

```bash
# 1. 单命令离线全量核验（全部 4 份 SHA256SUMS + 防火墙 0 违例 + 647/170/116 台账 + 21 项契约单元测试）
PYTHONPATH=src python3 scripts/verify_v2.py

# 2. 重新编译纯英文 v2 补充材料与 CSV（0 CJK 校验）
python3 scripts/build_english_supplementary.py --v2

# 3. 重新生成全套 8 张纯英文 NCS 主图与扩展数据图（600 DPI PNG + 矢量 PDF）
python3 manuscript/figures/atlas_ncs_en/build_ncs_atlas_en.py

# 4. 使用 Tectonic 重新编译 bioRxiv v2 主手稿 PDF 与补充材料 PDF（Isoplex Labs v1.6 模板）
python3 scripts/build_biorxiv_v2_pdfs.py

# 5. 安装 aidd-integrity v0.2.0（21 项离线契约 + G6 实装探针 + LAMMPS/Psi4 静态审计 CLI）
python3 -m pip install -e .
aidd-integrity benchmark --live
aidd-integrity predict-boundary --precision fp32 --e0-per-atom -750 --unit eV --n-atoms 960 --eps-kcal 1
aidd-integrity audit-mdp run.mdp --notunepme
aidd-integrity audit-top processed.top
aidd-integrity audit-sdf input.sdf --fix-out sanitized.sdf
aidd-integrity audit-lammps in.lammps
aidd-integrity audit-psi4 input.dat
```
