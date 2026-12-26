# W13　前瞻能量边界与跨工具语义审计

感谢各模型和工具的开发者。[W2](../codex_w2/README.md)、[W3](../codex_w3/README.md) 和 [W6](../codex_w6/README.md) 提供先导队列及数值对照方法，[W11](../codex_w11/README.md) 提供多链预测与晶体评估。W13 将按组成预测的标量分辨率、实际前向误差和回退代价分开计量。结论详见 [Atlas dossier](../../dossiers/W13_prospective_safety_boundaries.md)。

| 图 | 直接数据 | 使用范围 |
|---|---|---|
| Fig. 2a | [逐点相图](w13_ncrit_phase_diagram.csv) · [统计](w13_prospective_ncrit.json) | 主图选 `cohort=ladder`，排除 `fp64` 和后缀 `_default`。每个模型、药物和水数按首个完整观测计数，合计 480 点 |
| Fig. 3a | [12 × 6 矩阵](w13_cross_seam_matrix.csv) · [逐配体审计](w13_cross_seam_audit.json) | 分子、分母均为配体数。显示原始 k/n，把 N/A 与 0/n 分色 |
| Fig. 6c | [探针时间](w13_probe_overhead_scaling.csv) · [回退表](w13_regime3_oracle_table.csv) · [逐例](w13_regime3_cases.csv) | 选择 `reference=fp32`。按种子分面。样本命中用 `matched`，靶点整体回退用 `any3`。每个种子 15 靶点 |

## A　冻结范围与数据来源

[队列来源](w13_cohort_provenance.json)保存输入文件散列、排除列表、31 个 [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) 记录、原始成分名称和 [Drugs@FDA](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) 产品键。按名称请求化合物后，以 RDKit 重算分子式、形式电荷与 InChIKey。FDA 表按申请号与产品号关联，允许盐型及复方中的单个成分。A 与 B 互斥，且与核对的 W2、W3、W6 面板在规范化名称、已知 CID、母体和微状态 InChIKey 以及首段连接键上均无交集。直接检查 W2 的 51 条记录和 256 个筛选分子、W3 的 OFF23 与 UMA、W6 的两种势及量化计算样本。这里的未见仅涉及列出的先导证据。未审计模型预训练集。

六个中性母体均取单重态。每种药物的干分子、水合簇与临界插点共用同一冻结构象。每个水壳来自同一前缀序列。[几何数据](w13_geometries.json)给出 Å 坐标、原子序数、原子电荷及种子。ETKDGv3 后最小化并从三维重认指定立体中心。水氧网格间距 3.15 Å，刚性水随机旋转并排除近接触。该构造供数值压力测试，不代表平衡水合分布。

| 母体 | CID | 主梯度的八个原子数 |
|---|---:|---|
| Rivaroxaban | 9875401 | 47, 89, 167, 287, 494, 944, 1544, 2147 |
| Lorlatinib | 71731823 | 49, 91, 169, 289, 496, 946, 1546, 2149 |
| Finasteride | 57363 | 63, 108, 186, 303, 516, 966, 1566, 2163 |
| Lopinavir | 92727 | 94, 139, 214, 334, 541, 991, 1591, 2194 |
| Venetoclax | 49846579 | 111, 156, 231, 351, 558, 1008, 1608, 2199 |
| Paclitaxel | 36314 | 113, 158, 233, 353, 560, 1010, 1610, 2198 |

排除集纳入已报告的体系原子数，以及 W2 母体和筛选 SMILES 加氢后的原子数，共 131 个不同取值，覆盖 11–46。为避免重用 30 附近的旧尺寸，主梯度始于 47。基准水数为 0、15、40、80、150、300、500、700，避开已用总原子数、既往非零水级并限制总数不超过 2,200，按最近可行水数选择。另按两个高偏置表的共有安全侧和超限侧插入 14 个 `bracket` 点。62 个药物体系的原子数互不相同。MP 的 1 kcal/mol BF16 理论临界数在整药组成下仅 0.88–1.13。另用 Ar、He、H、H₂、HF 验证少原子区间，有两例预测超限而实际未超限，不据此断言整药上存在可观测的 BF16 起点。

### 预注册与时间顺序

| 运行端 UTC | 记录 |
|---|---|
| 08:26:34.687876 | [CPU 预注册](w13_preregistered_ncrit.json)冻结 883 个单元，含各自 FP64 参照。SHA-256 为 `4eb7127045d026f06d0432ae12a3142765a411a80edf3a02d3a9f583364c3cee` |
| 08:28:04.979797 | [OMOL 默认路径补充](w13_preregistered_native_control.json)增加 124 个单元。SHA-256 为 `17df81b49fffb0b460825b6587d60caf2c4c5ab8d21e54861dad44202810fa0a` |
| 08:28:06.849416 | [第二份副本与配对时钟记录](w13_preregistration_receipt.json) |
| 08:29:08.885664 | [首个前向调用](w13_forward_observations.json)，其余记录保留逐次开始时间、输出类型、原始能量与模型散列 |

上述事件同在 2026-12-26。运行端时钟比验证端约快 47 秒，顺序统一按运行端读取。记录为本次工作中的自存散列与时间，未经外部时间戳服务认证。未调整已冻结的预测或阈值。B 的队列、行列与 C 的信号阈值也在主清单内。W11 两种子在冻结前已存在，C 属回放分析。

### 公式、端点及反例

令 $T_0$ 为检查点带符号元素常数按组成的总和，脚本用 `math.fsum` 在二进制双精度范围内计算。能量原生单位为 eV，换算系数 $c=23.06054783061903$。浮点间距先按原生单位的指数区间计算，直接将 kcal/mol 数值代入二进制指数会改变间距。

$$
\bar E_0 = c |T_0|/N,\qquad N_{\mathrm{crit}}=2^{b_p}\epsilon/\bar E_0,\qquad
\widehat{\mathrm{ULP}}_p=c\,2^{\lfloor\log_2 |T_0|\rfloor-b_p}.
$$

BF16、FP32、FP64 的 $b_p$ 分别为 7、23、52。预测 `BREACH` 当且仅当 $N>N_{\mathrm{crit}}$。实测端点为 $c|E_p-E_{64}|>\epsilon$，同一检查点、同一几何，直接比较总能。未做溶剂或片段相减。读出保护路径的主预测取其预期累加精度，另列 `compute_ncrit`。相图中的 `ULP_pred` 来自冻结的参考表，`ULP_measured` 取本模型 FP64 总能幅值及实际输出精度，`ULP_returned` 取实际返回幅值，三列均以 kcal/mol 表示。

| 规则 | TP | FN | TN | FP | 准确率 | 灵敏度 | 特异度 | 放行后超限 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ncrit，1.0 | 187 | 95 | 198 | 0 | 80.21% | 66.31% | 100% | 95/293 |
| Ncrit，0.1 | 236 | 68 | 174 | 2 | 85.42% | 77.63% | 98.86% | 68/242 |
| 半 ULP，1.0 | 168 | 114 | 198 | 0 | 76.25% | 59.57% | 100% | 114/312 |
| 半 ULP，1.0，仅舍入 | 150 | 0 | 312 | 18 | 96.25% | 100% | 94.55% | 0/312 |

`false_safe_rate` 用 FN/(TN+FN)，`miss_rate` 用 FN/(TP+FN)。分母为零记 null。把 Ncrit 减半和把 ULP 加倍也已分别冻结，主队列 1.0 下各漏报 78、90 点。半 ULP 的舍入界只适用于直接对同一数值做一次最近舍入。对完整前向的安全保证不成立。

主队列的预测间距跨 15.35 个数量级。线性 Pearson 平方为 0.07810，双对数为 0.43042，Spearman ρ 为 0.86892。按 `误差 = ULP` 直接预报的线性 R² 为 −0.00842。仅合并原始 MACE 路径时，288 点跨 8.43 个数量级，ρ 为 0.9584。对数计算只取两轴正值，秩并列取平均。每点首次完整观测进入主统计，FP32 有三次重复，6 个主点在 1.0 附近跨标签。逐一去掉一种药物后主准确率为 79.75%–80.75%。同一药物的嵌套水壳、重复前向和多模型读数有相关性。

### 模型路径

| 版本及检查点 | 工作精度和读出 | 主梯度绝对误差 > 1 kcal/mol |
|---|---|---|
| [MACE-MP-0 small](https://github.com/ACEsuit/mace-mp/releases/tag/mace_mp_0) 0.3.17 | eager FP32、全 BF16 | 12/48、48/48 |
| [MACE-OFF23 small](https://github.com/ACEsuit/mace-off) 0.3.17 | eager FP32、同次前向完整 FP64 读出、全 BF16 | 39/48、0/48、48/48 |
| [MACE-OMOL-0 extra-large](https://github.com/ACEsuit/mace-foundations/releases/tag/mace_omol_0) [0.3.18 源码](https://github.com/ACEsuit/mace/commit/79e484ac46e3de5d061caa8be4de885456b41787) | 工作精度 FP32、同次前向完整 FP64 读出、工作精度 BF16 | 39/48、0/48、48/48 |
| [AIMNet2 wb97m-d3 0](https://pypi.org/project/aimnet/0.2.6/) 0.2.6 | 原生 FP32、BF16 autocast，二者原子位移与求和均为 FP64 | 0/48、48/48 |

MACE 以 ASE 建图后直接求能量。所有浮点输入和参数在全 BF16 路径均转换为 BF16。该路径用于压力测试。图边数与对应 FP64 输入核对。完整读出使用未缩窄的检查点 E0、逐原子交互项，以及 OMOL 的额外嵌入项。AIMNet2 复用 W6 的计算函数，采用同权重提升至 FP64 的副本，恢复双精度坐标并走可微 Coulomb 和 D3 实现。该参照不代表重新训练。所有模型均比较自身 FP64，总能差不能代替结合自由能差。

OMOL 原始工作精度路径显式设置 `energy_accumulation_dtype=None`。补充方案的默认调用保留内置 FP64 归约，源码最后还会执行 `.to(total_energy.dtype)`。补充预测把宽累加当成宽输出。两种精度第一次在 Rivaroxaban 干体系的类型断言处退出，没有保存能量。修正断言后从首例重跑，原预测原样保留。默认 FP32 的 2/48 超限与仅做一次 FP32 舍入的超限数相同。实际存储精度下的判断另见 `compute_ncrit`。主方案与补充方案的分母分列。

[读出误差分解](w13_error_decomposition.json)将同次前向的宽读出减参照、原返回值减宽读出分开。MP 的 FP32 宽读出为事后诊断。原始 FP32 在 MP、OFF23、OMOL 上的最大绝对误差依次是 4.573、140.321、142.232 kcal/mol，宽读出降至 0.00460、0.00900、0.00534。OMOL 全 BF16 在 Rivaroxaban 加 499 份水时误差达到 2.17 × 10³¹ kcal/mol。挑选最大三个偏差与相应干分子独立复测，三次重复的交互项均已出现极端值。固定图，只把坐标经 BF16 舍入再以 FP32 运算，未出现同量级异常。不能将全部损失归因于末位舍入。

## B　跨工具矩阵的分母

[配体表](w13_unseen_25_ligands.csv)覆盖 10 个中性、6 个阳离子、6 个阴离子和 3 个两性离子。pH 7.4 指固定场景，未拟合 pKa 或测定物种比例。母体上的质子编辑按原始 SMILES 零起始索引记录。Fexofenadine 与 Cetirizine 各选一个碳中心构型，乙酰唑胺的微状态改变了 InChI 的移动氢分组。所有编辑核验重原子边。含磷和硫中心分别见 Fosinopril 和 Dexlansoprazole。E/Z 见 Isotretinoin，14 和 18 元环见 Clarithromycin 和 Fidaxomicin。

- HeavyGraph 按元素标记的重原子图同构。BondOrder 要求键级与源芳香标记一致。源有显式内部图、目标不再带图时记失败。仅评估输出记录本身的可恢复信息。
- ChargeSpin 指形式净电荷和含氢电子数奇偶，分子另核自由基奇偶。力场出口按部分电荷之和在 10⁻⁵ e 内还原整数净电荷。记录保留粒子电荷与形式电荷字段数量，不能由此断言每个原子的形式电荷或实际自旋态都得到保存。
- StereoCIP 只对有指定输入的 21 个配体计分。检查同一图映射下所有已指定 R/S、r/s 与 E/Z 标签。最初核对还要求无新增标签、自由基数完全相同。审阅结果后将这两个更严条件另列于 `strict_inventory_checks`，主列按预定的指定中心保留和电荷奇偶计分。V2000、V3000 和模板 SDF 均为 21/21，要求无新增标签则为 19/21。Open Babel 输出按电荷奇偶为 3/25，要求自由基数完全相同为 0/25。
- AtomResidueIndex 按本次 SMILES 遍历、特征行、三维重原子行与坐标、PDB 序号和残基、mmCIF 实体和序号、或引擎粒子名和索引核对。坐标容差为每分量 0.0006 Å。CrossEntityEdge 仅用于存在跨实体连接记录的四个实验复合物。无适用对象记 N/A。显式拒读保留在尝试分母中，另给成功解析子集。

Chemprop 2.3.1 每个配体评估八条随机等价 SMILES，要求八条都通过。按有向边对的顺序解码 V、E 和 edge_index，重建后计算 CIP。108/200 份局部四面体标签发生变化，不能根据这一变化推断最终模型输出的差异。Meeko 0.9.0 走带索引映射的模板路径，裸路径由 MDAnalysis 2.11.0 提取元素和坐标，删除闭环虚拟点后用 RDKit 推断连接。外部 Open Babel 的 25 次调用中 9 份 SDF 不能通过 RDKit 严格解析。PDB 两行使用相同含氢坐标，第二行只移除 CONECT，均要求 RDKit 与 ProLIF 同时通过。

Gemmi 0.7.5 的四个实验输入为 [4G5J](https://www.rcsb.org/structure/4G5J) 的 0WN、[5P9J](https://www.rcsb.org/structure/5P9J) 的 8E8 共价加合物，以及 [1A42](https://www.rcsb.org/structure/1A42) 的 BZU、[3HS4](https://www.rcsb.org/structure/3HS4) 的 AZM 锌配位体系。其余 21 个使用与配体分开的三甘氨酸结构做格式对照，不据此推断结合。主行把 CIF 解析为 Structure 再生成文档，内部化学字典不再随结构输出。直接回写文档的对照保留了 25/25 的键表。四个沉积结构缺少完整含氢电荷状态，故该列只计 21 个场景。

ASE 默认读取约定为中性单重态，ChargeSpin 13/25，补齐 `info["charge"]` 和 `info["spin"]` 后 25/25。Sage 2.3.0 使用 NAGL 与 Interchange，25/25 通过原生 GROMACS 2026.3 零步预处理。使用 OpenMM 解析 GROMACS 拓扑核对粒子、连接和电荷。两端共同保留重原子连接与净电荷奇偶。OpenMM 键级相对原 RDKit 芳香标记为 15/25，相对 OpenFF 输入为 25/25。GROMACS 拓扑缺显式化学键级。这里不从文件能否恢复化学标注推断动力学是否正确。

## C　探针与无参考筛查

[CPU 原始读数](w13_probe_trials.json)以单线程运行。六个新药物循环填充批次，重复间轮换首个药物。每个探针预热，再将四种规模和六种测量随机交错，重复 11 次。中位数与线性插值四分位数来自 `perf_counter_ns`，单独计五项联测。批量表示检查次数，不代表有 1,000 个独立化合物。计时包含内存中解析与检查，不含读取文件、生成模型特征、准备夹具或触发回退。

| 探针 | 被计时的操作 |
|---|---|
| Φ_chem | 解析 SMILES，核对规范异构图、CIP、净电荷和电子奇偶 |
| Φ_phys | 末帧键长与环键相对初态偏差、101 帧总能线性斜率 |
| Φ_num | 按缓存的组成 E0 求 FP32 临界数、间距和余量 |
| Φ_meta | 解析 mmCIF、核对 label_seq_id 与掩码、校验 24 × 24 的 ff19SB CMAP、重读 Interchange MDP 的键值和开关距离 |
| Φ_det | 从身份键派生随机种子，核对随机抽样和清单顺序 |

各项共 13 个故意破坏输入均被识别。元数据来自独立格式夹具，未将蛋白残基修正项用于药物势计算。[实际工作负载](w13_workload_timings.json)以 OFF23 FP32 eager 在同一干体系同步测量，预热 5 次，取 21 次非缓存能量加力调用的中位数。另从相同构象生成 300 K 初始动量，做 100 步、每步 0.25 fs 的速度 Verlet NVE，观测势能为同次前向的宽读出。这个短轨迹只为计时和斜率探针提供实际输入。

| 批量 | 联测 ms/分子，中位数 | IQR | 总秒数，中位数 | 占单次推理 | 占 100 步 NVE |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.78994 | 0.17637 | 0.000790 | 7.023% | 0.0678% |
| 10 | 0.77142 | 0.02801 | 0.007714 | 6.794% | 0.0557% |
| 100 | 0.75322 | 0.00896 | 0.075322 | 6.644% | 0.0557% |
| 1000 | 0.75589 | 0.00463 | 0.755892 | 6.667% | 0.0558% |

每次重复的分母为逐分子实测成本之和，表中百分比取 11 个比率的中位数。分母未假设向量化吞吐。改用各体系中位稳态单步时间乘 100，批量 1,000 时为 0.0651%。不能将低于 1% 外推到单次推理。

### 8K4Q 与两种子回放

两种子均来自 [W11 归档坐标](../codex_w11/w11_structure_replay.json.gz)与[原始摘要](../codex_w11/w11_structure_trials.json.gz)。`fp8`、`medium`、`bf16`、`fp32` 各 15 靶点 × 3 样本 × 2 种子。360 份坐标逐份解码，30 份 PAE 直接来自回放包，其余 330 份从 W11 原始 NPZ 只读加载，全部与逐数组 SHA-256 一致。[信号底表](w13_regime3_signals.json)保存每个预测的接触集合、双向 PAE 的总和及分母、两侧表面积损失及数组散列。未再分发 330 份完整矩阵。离线可从中间量复核判定，重新从这些矩阵生成信号需原始归档。

按末链对其余链计算跨界面 5 Å 残基接触、1.5 Å 原子冲突和 1.4 Å 探针的双侧损失面积均值。每原子用 96 个球面方向。PAE 分别取全部跨侧条目或接触残基对的双向均值。界面 Jaccard 在同一种子其余两份样本、另一种子的最佳、首选或同下标样本、以及其余五份的均值上分别计算。无参考信号只使用相应模式自己的输出。跨精度信号单列，晶体接触和 DockQ 在计算信号后从 [W11 端点表](../codex_w11/w11_multichain_precision_samples.csv)关联。相同种子和靶点的输入摘要及原子次序已比对。

[规则审计](w13_regime3_oracle_audit.json)将晶体接触从正数变零或 DockQ 下降超过 0.25 定义为 `collapse`。严格 `epsilon_violation` 还包括绝对变化超过 0.25 的正向偏移。`top` 看各模式自己的首选，`any3` 把三个匹配下标按靶点取并集，`any3_or_top` 再合入首选。靶点告警即假设整组改用参照。条件误报率为 FP/(FP+TN)，总回退率为 (TP+FP)/n。没有把回退后的正确性换算成实测加速。

| 无参考信号 | 逐样本捕获 / 11 次坍塌 | 误报 / 259 | 回退 / 270 |
|---|---:|---:|---:|
| 接触对 < 15 | 0 | 0 | 0 |
| 近接冲突 > 0 | 3 | 20 | 23 |
| 埋藏面积 < 400 Å² | 0 | 0 | 0 |
| 跨侧平均 PAE > 20 Å | 3 | 72 | 75 |
| 接触对平均 PAE > 10 Å | 11 | 124 | 135 |
| 种子内平均 Jaccard < 0.25 | 11 | 113 | 124 |
| 跨种子最佳 Jaccard < 0.25 | 9 | 90 | 99 |
| 其余五份平均 Jaccard < 0.25 | 10 | 113 | 123 |

8K4Q 在 12012 的 medium 样本 0 仍有 54 对预测接触、约 884 Å² 埋藏面积，但晶体接触保留从 30 降到 0，DockQ 变化 −0.553。种子内平均 Jaccard 为 0，跨侧 PAE 为 22.93 Å。该模式首选是样本 2，晶体接触保留为 31。只看首选会漏掉样本 0。

在 `any3` 上，种子内 Jaccard 规则在两个种子对三个模式各留下 0/15 次未回退坍塌。FP8 回退 9/15 和 7/15，medium 与 BF16 各为 8/15 和 8/15。共 48/90，含 38 个误报。统一规则在全部冻结无参考二值告警的非空并集中，最低回退为 47/90，取其余五份的均值。这个规则逐样本只捕获 10/11，靶点回退同时覆盖了同组的漏报。

若采用 `any3_or_top` 和严格端点，FP8 的 12011 还出现 1WEJ 样本 0 的正向变化 +0.364。所有冻结无参考告警的并集仍漏掉这组。允许 BF16 比较后最低回退 18/30，允许 FP32 后为 15/30，后者使用样本 0 匹配 Jaccard < 0.50。此处最小值限于给定规则并集，未包含生成第二种子或更高精度参照的成本。事后扫单变量截点的结果单列在 `posthoc_enumerated_bounds` 下，不能替代预先冻结的规则。

## 校验和复算

在仓库根目录运行以下命令。验证入口只依赖 Python 3.10 以上的标准库。它检查输入散列、坐标字节、检查点参考和、冻结判定、每点误差与相关系数，重建矩阵和回退计数，核对计时与四分位数。清单按仓库根目录记录路径，含 dossier 和脚本本身。

```sh
shasum -a 256 -c evidence/codex_w13/SHA256SUMS
python3 -B upstream_disclosures/MRE-W13_prospective_boundaries.py verify
```

[实验脚本](../../upstream_disclosures/MRE-W13_prospective_boundaries.py)的其他子命令用于新的独立工作目录。重跑时先准备 `input` 和 `public`，脚本在该工作目录下生成 `raw` 和 `data`。不要在已冻结的证据上重写预注册。时间、并行归约和重复间波动应作为新实验记录。历史冻结收据只属于此次归档。

1. 将 `w13_cohort_provenance.json → exclusions.files` 所列九个输入、W11 回放包、原始摘要和样本表按原文件名放在 `input`。AIMNet2 还需 [W6 AIMNet2](../../upstream_disclosures/MRE-W6_aimnet2_audit.py) 与 [W6 OMOL](../../upstream_disclosures/MRE-W6_mace_omol_fp64e0_and_charge.py) 驱动可导入。保持其原文件名并把所在目录加入 PYTHONPATH。
2. `public` 中放 [Drugs@FDA 压缩包](https://www.fda.gov/media/89850/download?attachment) 并命名为 `fda.zip`，按队列中 `pubchem_url` 保存各个 `名称.json`，另放四个大写 PDB 编号的 CIF。外部记录会更新，优先按散列匹配。已归档的母体属性、状态与坐标可直接离线审计。
3. 各模型原始文件的 SHA-256、版本和原子常数在主预注册的 `checkpoints`。MP 的本地副本已与官方 small 文件逐字节核对。PyTorch 2.11.0+cu128，CUDA 12.8，ASE 3.30.0，MACE 采用 e3nn 0.4.4 和最高 FP32 矩阵精度。各模型、格式与 CPU 探针的完整版本分见观测包、跨工具审计和探针原始记录。MACE 0.3.17、0.3.18、AIMNet2、Chemprop、OpenFF 和分子格式工具分别在其对应环境使用。
4. 下例的 `W` 指脚本绝对位置，`FMT`、`MACE`、`OMOL`、`AIM`、`CP` 和 `FF` 为相应 Python 解释器。模型参数是本机已验证的权重文件。四个 `e0` 子命令只读取 CPU 常数。冻结后核对并另存两个清单散列，再由仅暴露一个获授权加速器的环境运行推理。CPU 阶段关闭加速器可见性。

```sh
"$FMT" "$W" cohort
"$FMT" "$W" fixtures
"$MACE" "$W" e0 mp "$MP_FILE"
"$MACE" "$W" e0 off "$OFF_FILE"
"$OMOL" "$W" e0 omol "$OMOL_FILE"
"$AIM" "$W" e0 aim "$AIM_FILE"
"$FMT" "$W" freeze
"$FMT" "$W" native-plan
shasum -a 256 data/w13_preregistered_*.json
```

```sh
for mode in fp64 fp32_raw bf16_raw
do
  "$MACE" "$W" infer mp "$MP_FILE" "$mode"
  "$MACE" "$W" infer off "$OFF_FILE" "$mode"
  "$OMOL" "$W" infer omol "$OMOL_FILE" "$mode"
done
for mode in fp32_default bf16_default
do
  "$OMOL" "$W" infer omol "$OMOL_FILE" "$mode"
done
for mode in fp64 fp32_native bf16_autocast
do
  "$AIM" "$W" infer aim "$AIM_FILE" "$mode"
done
"$FMT" "$W" archive
"$FMT" "$W" phase
"$OMOL" "$W" stress "$OMOL_FILE"
"$FMT" "$W" decompose
"$MACE" "$W" workload "$OFF_FILE"
```

```sh
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$FMT" "$W" formats "$OBABEL"
"$CP" "$W" chemprop
"$OMOL" "$W" ase
"$FMT" "$W" gemmi
"$FF" "$W" sage "$GMX"
"$FMT" "$W" cross-summary
"$FMT" "$W" bench
"$FMT" "$W" signals "$W11_RUNS"
"$FMT" "$W" oracle
```

`OBABEL` 与 `GMX` 为两个可执行文件。`W11_RUNS` 是包含 Boltz 原始 NPZ 子目录的只读归档。已有信号底表时，`oracle` 可直接从该表和 W11 摘要重算。CPU 探针的 CMAP 来自 OpenMM 随附的 ff19SB 参数，MDP 来自本次 Sage 导出。全部软件和模型遵循各自许可，证据包不分发模型权重。

