# 现代 AI 药物设计计算工具链的静默失效图谱

**An atlas of silent failures in modern AI drug design toolchains**

**目标期刊与体裁**：*Nature Computational Science*（`Analysis`）  
**核心文稿与补充总表**：[中文正文定稿](manuscript/MANUSCRIPT_DRAFT_ZH.md) · [补充材料全量明细总表（表 S1 / S2，可持续扩充）](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md) · [叙事架构与编辑设计档案](manuscript/EDITORIAL_DESIGN_AND_STORYBOARD.md) · [2025–2026 同期文献差异化对照表](manuscript/SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md) · [Nature 183 mm 双栏主图套件（图 1–图 8）](manuscript/figures/atlas_ncs/out/)

![早期 AI 药物设计计算流程与 6 大类别 × 19 种具体错误模式静默失效层级图谱](manuscript/figures/atlas_ncs/out/fig1_atlas_overview.png)

---

## 一、研究范围与二级层级图谱总览

现代早期计算药物设计通常将分子预处理、分子对接、三维全原子共折叠、从头蛋白设计、机器学习势函数与分子动力学等五至八个开源软件串联为自动化计算流程。我们对这一流程中常用的 **83 款主流开源计算软件、结构质量评估工具与公开活性基准**（累计学术引用逾 `25` 万次，领域专用 Python 软件包月下载逾 `1,500` 万次）开展了跨软件、跨版本与跨五款英伟达显卡的系统实测与源码级核查。

测试记录了 **`89` 项**在原生输入前提与参考精度下表现稳健的参考基线与阴性对照（见 [补充表 S2](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)），同时检出 **`438` 条**不触发程序报错、且能通过常规单分子局部几何检查的静默失效记录（其中 **`382` 项**截至最新上游开发主分支 `HEAD` 仍未修复，**`3` 项**为极端并发或输入边界情形，**`53` 项**属于当前包管理器正式发行版滞后于开发主分支或长期未合入的公开缺陷）。这些静默错误源于四类机制：单个工具内部的清理规则或评估公式错误、前后计算阶段的分子构象或物理环境不一致、多线程/历史状态残留与低精度及图编译器归约失真，以及依赖版本锁死、正式发行版滞后与版本升级退化。

综合考虑实测检出频率、严重级（`CRITICAL`）占比、对药物设计结论的破坏程度及公开代码暴露率，全部 `438` 条记录构成一张包含 **6 大类别、19 种具体错误模式**的二级层级图谱：

| 一级类别（检出规模） | 涵盖的二级具体错误模式（`1.1–6.2`） | 参考基线与运行前校验办法（单核 `< 1 ms`/分子） | 对应主图 |
| :--- | :--- | :--- | :---: |
| **第一类 · 分子结构与力场参数在文件读写、预处理和转换中被改写**<br>（共 `156` 项，`CRITICAL` `64` 项） | **1.1** 格式列宽或非标准字段读错元素、电荷与成键（`106` 项）<br>**1.2** 结构标准化与蛋白修补工具自动生成非天然异构体（`22` 项）<br>**1.3** 力场参数与物理单位在跨软件转换时丢失或换算错误（`23` 项）<br>**1.4** 同一手性分子换等价字符串写法改变特征与排名（`5` 项） | **基线**：`OpenFF Interchange`（`86/86` 跨引擎零偏差）；`Meeko` 模板还原（`50/50`）。<br>**校验**：核对分子图同构、立体中心体积符号与闭环键长；清洗 `.sdf` 异常价态列；保留多表 `CMAP` | [图 2](manuscript/figures/atlas_ncs/out/fig2_principle1_lossless.png) |
| **第二类 · 结构生成与能量打分阶段的分子构象或物理环境不一致**<br>（共 `70` 项，`CRITICAL` `33` 项） | **2.1** 结构生成与亲和力打分使用不同的配体构象（`3` 项）<br>**2.2** 接口传递分子时丢失净电荷、自旋、金属辅因子或周期维数（`58` 项）<br>**2.3** 相对自由能计算手性原子配对错误或积分顺序打乱（`9` 项） | **基线**：`Boltz-2` 第一阶段开启物理势引导（`0/120` 对映体翻转）；`OpenFE` 电荷变化自动电中和。<br>**校验**：固定生成阶段验证过的配体构象送入打分；核验净电荷与电子数奇偶关系及金属辅因子占位 | [图 3](manuscript/figures/atlas_ncs/out/fig3_principle2_alignment.png) |
| **第三类 · 并行运行、历史数据残留与模拟启动顺序导致结果不可复现**<br>（共 `66` 项，`CRITICAL` `29` 项） | **3.1** 连续处理多样本或多帧结构时混入前一个样本的数据（`46` 项）<br>**3.2** 多线程读取顺序不固定或同批次共用随机数序列（`13` 项）<br>**3.3** 局部变量未清空、GPU 异步流未同步或动力学启动顺序写反（`7` 项） | **基线**：`AutoDock Vina`（`180/180` 跨核一致）；`GNINA` 重打分（`2,560/2,560` 复现）。<br>**校验**：按分子规范哈希独立派生种子；`Uni-Dock` 设单线程配 `4×MPS`（快 `2.66×`）；先改氢质量再按 `300 K` 赋速并锁 `-notunepme` | [图 4](manuscript/figures/atlas_ncs/out/fig4_principle3_determinism.png) |
| **第四类 · 低精度浮点数、底层编译器与数值边界引发的精度失真**<br>（共 `65` 项，`CRITICAL` `24` 项） | **4.1** 几何叠合、周期边界与自由能统计函数在边界数值下算错（`59` 项）<br>**4.2** 体系总能量基数过大，超出单精度浮点数有效位数（`3` 项）<br>**4.3** 深度学习编译器合并步骤算错总能且因导数为零绕过力检查（`2` 项）<br>**4.4** `FP8` 中位数看似正常但个别复合物严重偏离且跨显卡不一致（`1` 项） | **基线**：`PySCF` CPU 解析梯度（`10/10`）；`AIMNet2` 末端 `FP64` 累加；`OpenMM` 混合精度。<br>**校验**：保持网络内层 `≥ FP32` 并在末端以 `FP64` 拆分累加原子基准能（五款显卡零超标，快 `2.12×–23.62×`）；多链关键表位禁用无锚 `FP8` | [图 5](manuscript/figures/atlas_ncs/out/fig5_principle4_precision.png) |
| **第五类 · 质量评估指标自身算错与公开评测基准存在数据错误**<br>（共 `28` 项，`CRITICAL` `10` 项） | **5.1** 评估指标写错几何或物理公式，甚至旋转分子改变合格结论（`3` 项）<br>**5.2** 无参考检查漏检手性翻转，或打分函数截断/保底分给虚假合格（`15` 项）<br>**5.3** 高自评置信度掩盖错结合，且公开基准含倒序拓扑与矛盾标签（`10` 项） | **基线**：`PoseBusters` 有参考 `redock`（`100%` 拦截错手性）；`TDC` 8 个数据集无系统性母核泄漏。<br>**校验**：无参考质检补齐对输入 `SMILES` 的手性与手性磷核对；抗体界面筛选改用修正行对齐后的 `ipSAE` | [图 3](manuscript/figures/atlas_ncs/out/fig3_principle2_alignment.png) · [图 6](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png) |
| **第六类 · 软件依赖版本锁死、正式发行版滞后与版本升级引入退化**<br>（共 `53` 项版本记录及锁定案例，`CRITICAL` `11` 项） | **6.1** 上游底层框架虽已修但下游锁定旧依赖或正式发行版滞后（`14` 项）<br>**6.2** 版本升级意外丢失精度保护（如 `TorchANI 2.x`）或公开缺陷长期未合入（`39` 项） | **生态防范**：不单纯依赖软件版本号假设缺陷已消除；在容器镜像构建与计算任务启动前运行轻量级诊断探针（`aidd-integrity benchmark --live`）实测当前环境行为 | [图 6](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png) · [图 8](manuscript/figures/atlas_ncs/out/fig8_probebench_and_ablation.png) |

---

## 二、公开代码暴露率、早期损耗粗略估算与亚毫秒自动校验

1. **公开科研代码默认暴露率（`268` 个去重独立 GitHub 仓库）**：剔除上游官方与 Fork 仓库后，当上游默认参数偏向高吞吐或简化接口时，下游公开脚本未附加额外校验的暴露比例为 **`43.9%–100.0%`**；而在上游默认已设为双精度的 `mace_off` 中仅 `2.5%` 主动改为单精度（[图 6a](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png)）。
2. **早期单靶标经费与周期影响的粗略情景估算**：结合公开化合物目录采购与外包合成报价下限（不含人员薪酬与临床开发成本），`50,000` 次蒙特卡洛情景模拟粗略估算表明，常规早期单靶标小分子项目若未对上述静默错误设防，可能造成**数万美元量级**（本研究参数设定下的情景估算中位数约 `\$5` 万美元）的无效实验与算力支出，并可能使早期筛选与验证周期延误约 **`10` 至 `14` 周**（[图 6d](manuscript/figures/atlas_ncs/out/fig6_ecosystem_impact.png)）。
3. **单分子不足 `1` 毫秒的自动化接口校验恢复计算准确度且不牺牲吞吐**：五项接口校验在单核 CPU 上批量 `1,000` 分子平均仅需 **`0.756` 毫秒/分子**（占百步 MLIP 动力学 `0.056%`），在 `10` 项代表性任务上恢复 **`+20.8` 至 `+100.0` 个百分点**准确度（[图 7a,b](manuscript/figures/atlas_ncs/out/fig7_prevention_and_funnel.png)）；在 `25` 种批准药物跨工具分析中将 `ProLIF` 三维相互作用 `F1` 从 `42.6%` 恢复至 **`95.3%`**、在 `24` 种生理电离药物中拦截 `GFN2-xTB` 丢电荷导致的 `37.5%` 构象翻榜（[图 8b,c](manuscript/figures/atlas_ncs/out/fig8_probebench_and_ablation.png)）；在同队列 `120` 个 `PKM2` 湿实验化合物五步串联筛选中消除全部 `231` 次静默错误，较全保守慢速方案**快 `3.10` 倍、降低显卡能耗 `65.87%`**，同时划定了多链 `FP8` 仅靠无参考内部指标至少伴随 `43.6%` 误报的高风险边界（[图 7c,d](manuscript/figures/atlas_ncs/out/fig7_prevention_and_funnel.png)）。
4. **配套轻量级诊断探针集**：针对本文归纳的错误模式配套提供运行前环境与接口自检探针（`aidd-integrity benchmark`），供研究团队在部署前以亚毫秒级开销排查现存隐患（[图 8a](manuscript/figures/atlas_ncs/out/fig8_probebench_and_ablation.png)）。

---

## 三、补充材料全量明细总表与持续扩充机制

所有已核实的静默失效与校准对照均采用单源结构化管理，随深度调查推进可一键扩充并校验同步：

- **可读总表（含 6 大类别 × 19 种模式分层统计 + 表 S1 + 表 S2）**：[`manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)
- **期刊投稿级标准 CSV**：
  - `Supplementary Data 1`（`438` 条静默失效全量明细）：[`evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv)
  - `Supplementary Data 2`（`89` 项参考基线与阴性对照）：[`evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv)
- **如何追加新发现**：向 [`registry/custom_additions.csv`](registry/custom_additions.csv) 追加一行（或放入新一轮 `evidence/native_core_hunt/native_core_candidates_r*.csv`），运行 `python3 scripts/build_supplementary_registry.py` 即可自动分层归类、校验证据路径并刷新全部总表（详见 [`registry/README.md`](registry/README.md)）。

---

## 四、仓库目录结构

```text
├── manuscript/                                # 论文正文、补充总表、编辑设计与出版级主图
│   ├── MANUSCRIPT_DRAFT_ZH.md                 # 中文手稿定稿（按 6 大类别 × 19 种错误模式组织，嵌入图 1–图 8）
│   ├── SUPPLEMENTARY_MASTER_REGISTRY.md       # 补充材料表 S1（438 条分层记录）与表 S2（89 项参考基线/阴性对照）
│   ├── EDITORIAL_DESIGN_AND_STORYBOARD.md     # 标题定稿、6×19 层级分类依据与图 1–图 8 分镜规格
│   ├── SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md # 投稿定位与 2025–2026 同期文献差异化对照表
│   └── figures/atlas_ncs/                     # Nature Computational Science 183 mm 双栏主图生成器与 600 DPI / PDF 成品
├── registry/                                  # 补充总表可扩展单源 Schema（v2.0.0）、增量入口 CSV 与 JSON 总库
├── evidence/                                  # 全部原始实测 JSON/CSV、分专题数据表与 SHA-256 校验清单
│   ├── supplementary_w16_w18/                 # 268 公开仓库调查、多靶标筛选、5–10 ns 动力学与蒙特卡洛粗略估算数据
│   ├── native_core_hunt/                      # 五轮 354 项严格去重源码/原生内核活体取证与 69 项清白阴性对照 CSV
│   └── tables/                                # 汇总数据表（含 SUPPLEMENTARY_DATA_S1 / S2 CSV 与 TABLE_00–18）
├── dossiers/                                  # 按专题与取证轮次存档的技术复现与源码/反汇编分析报告
├── src/aidd_integrity/                        # 跨接口离线校验 Python SDK、配套轻量诊断探针集与 CLI 工具包
├── tests/                                     # 145+ 项全离线单元与集成回归测试
├── repro/                                     # 离线证据一致性核验与复现胶囊脚本
└── upstream_disclosures/                      # 最小复现脚本库（遵守负责任披露流程）
```

---

## 五、快速复现、总表校验与离线校验 CLI

```bash
# 1. 校验或重新编译补充材料全量明细总表（6 大类别 × 19 种模式，表 S1 & 表 S2）
python3 scripts/build_supplementary_registry.py --check

# 2. 重新生成全套 8 张 Nature 183 mm 双栏主图（输出 600 DPI PNG 与可编辑矢量 PDF）
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py

# 3. 安装跨接口离线校验 CLI 并运行配套诊断探针集与边界检查
python3 -m pip install -e .
aidd-integrity benchmark --live
aidd-integrity predict-boundary --precision fp32 --e0-per-atom -750 --unit eV --n-atoms 960 --eps-kcal 1
aidd-integrity audit-mdp run.mdp --notunepme
aidd-integrity audit-top processed.top
aidd-integrity audit-sdf input.sdf --fix-out sanitized.sdf

# 4. 运行全套离线回归测试、证据哈希校验与仓库合规防火墙检查（0 违例）
PYTHONPATH=src python3 -m pytest -q
PYTHONPATH=src python3 repro/check_evidence.py
PYTHONPATH=src python3 scripts/verify_all.py
```
