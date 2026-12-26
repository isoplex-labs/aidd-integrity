# W13　总能分辨率、化学信息保留与多链接口回退

**贡献与归属**　感谢 MACE、AIMNet2、RDKit、Chemprop、Meeko、Open Babel、MDAnalysis、ProLIF、Gemmi、ASE、OpenFF、OpenMM、GROMACS 与 Boltz 开发者。W2、W3、W6 提供排除清单和读出方法，W11 提供两种子的坐标与评估端点。W13 新增独立药物队列、冻结预测、实测误差分解与跨工具检验。各结果限于所列版本、具体调用路径和这些样本。

**主结论**　按元素组成可以准确预报本队列 FP64 参照总能所在区间的浮点间距。用这个间距单独放行低精度计算会漏掉累加与模型内部误差。论文可据此区分标量分辨率检查与整条计算路径的安全验证。

## Fig. 2a　先冻结预测，再运行模型

[原始预测](../evidence/codex_w13/w13_preregistered_ncrit.json)和[默认路径补充预测](../evidence/codex_w13/w13_preregistered_native_control.json)均早于第一次前向。[独立队列](../evidence/codex_w13/w13_cohort_provenance.json)中六个药物、25 个跨工具配体与所列旧面板的名称及 InChIKey 交集均为空。主梯度有 48 个体系，47–2,199 个原子。另列 14 个临界点与 5 个少原子对照。盲测范围限于已给出的先导实验，未核实模型预训练语料。

| 1 kcal/mol 规则 | 观察对象 | 判对 | 超限检出 | 放行后超限 |
|---|---|---:|---:|---:|
| Ncrit | 完整前向 | 385/480 | 187/282 | 95/293 |
| 半 ULP | 完整前向 | 366/480 | 168/282 | 114/312 |
| 半 ULP | 仅舍入同一 FP64 总能 | 462/480 | 150/150 | 0/312 |

[逐点数据](../evidence/codex_w13/w13_ncrit_phase_diagram.csv)中，预测 ULP 在参照幅值处吻合 480/480，在实际返回值处吻合 395/480。绝对误差与预测 ULP 的 Spearman ρ 为 0.869，线性 Pearson 平方为 0.078，双对数为 0.430。六种药物内重复观测不能按 480 个独立药物解释。

- 原始 FP32 的 MACE-MP-0、OFF23、OMOL 分别超限 12、39、39 个点，各 48 个。首个 MP 超限点有 1,544 个原子。[同次前向分解](../evidence/codex_w13/w13_error_decomposition.json)显示，保留原始 E0 并在 FP64 求和后，三者最大误差均小于 0.01 kcal/mol。MP 的这项分解属于事后诊断。
- OMOL 0.3.18 默认宽累加后转回工作精度，FP32 默认路径仍有 2/48 超限。完整 FP64 读出包含嵌入项。AIMNet2 原生 FP32 为 0/48，BF16 autocast 为 48/48。全 BF16 的 OMOL 出现极端有限值，独立复测在交互项中重现。应单独标注这些压力测试。

## Fig. 3a　先说明哪一层需要保留信息

[12 × 6 矩阵](../evidence/codex_w13/w13_cross_seam_matrix.csv)按每个适用配体计一票。[逐项审计](../evidence/codex_w13/w13_cross_seam_audit.json)分列拒读、可读输出和修复对照。Meeko 模板保留 25/25 的键级，裸 PDBQT 几何重建为 0/25。Open Babel 转 SDF 后 9/25 被拒读。Chemprop 的 200 条有序编码可恢复指定立体信息，其中 108 条出现局部手性标签变化。Gemmi 结构重写保留 4/4 实验复合物的跨实体边，25 份内部配体键表均未随结构重写。文档级回写保留了这些键表。

## Fig. 6c　回退成本取决于判定端点

[探针计时](../evidence/codex_w13/w13_probe_overhead_scaling.csv)中，批量 1,000 时五项联测中位数为 0.756 ms/分子，占一次 OFF23 能量与力调用的 6.67%，占 100 步 NVE 的 0.056%。仅后一个口径支持低于 1%。

[W11 回放](../evidence/codex_w13/w13_regime3_oracle_audit.json)复用 12011 和 12012。8K4Q 在 12012 的 medium 样本 0 保留 54 对预测接触，但晶体接触从 30 降至 0。同种子其他两份样本与它的界面 Jaccard 均为 0，首选样本未坍塌。三个低精度模式合计 270 个匹配样本，均值 Jaccard < 0.25 捕获 11/11 次坍塌，误报 113/259。按靶点整体回退，两个种子在各模式均可达到 0/15 残余坍塌，合计须回退 48/90。

若同时要求绝对 DockQ 变化不超过 0.25 并覆盖首选，FP8 的 1WEJ 还出现一次正向大偏移。所有冻结的无参考告警取并集仍未命中。检查 FP32 样本 0 的规则在这组 FP8 数据回退 15/30 后零遗漏。该成本未含取得参照的代价。有限规则集上的结果无法证明新靶点的最低必要代价。

[证据索引与复算方法](../evidence/codex_w13/README.md) · [离线验证与实验脚本](../upstream_disclosures/MRE-W13_prospective_boundaries.py)
