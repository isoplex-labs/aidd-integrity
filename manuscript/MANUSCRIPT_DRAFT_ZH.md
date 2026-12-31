# 现代 AI 药物设计计算工具链的静默失效图谱

**An atlas of silent failures in modern AI drug design toolchains**

## 摘要

现代早期计算药物设计常将分子对接、全原子共折叠、从头蛋白设计、机器学习势函数与分子动力学串联为自动化流程。本研究按五个功能层系统评测了 83 款常用开源软件、结构评估工具与公开基准，在确认 89 项稳健参考基线的同时，检出 438 处不触发报错却改写立体构型、形式电荷、自由能或候选排序的独立静默失效根因。按位点规模与受影响组件比例，这些失效构成涵盖 6 大类别、19 种错误模式的层级图谱，贯穿文件转换与自动清理、跨阶段物理环境传递、并行与状态残留、低精度浮点与图编译归约、评估指标与基准数据，以及依赖版本演进。公开代码调查显示常用默认写法未设防比例较高，粗略估算可能带来数万美元量级的早期无效实验支出。五款显卡复核、多药物消融与湿实验活性库串联测试证实，在衔接处部署单分子耗时不足 1 毫秒的六项校验与环境探针，可在保持数倍至二十余倍加速的同时消除人为静默失真，并划定多链 `FP8` 推理的高风险边界。

---

## 引言

过去二十年间，科学计算软件中的静默数值与逻辑错误多次在不触发任何运行异常的情况下颠覆重要科学结论：从早期蛋白质晶体学数据处理代码因单个符号翻转将电子密度图手性镜像颠倒并引发五篇顶刊撤稿 [1]，到功能磁共振成像三大主流软件包长期高估簇水平统计显著性 [2]，再到高被引核磁化学位移 Python 脚本因文件读取未排序而在不同操作系统上给出相反的立体化学归属 [3]，乃至机器学习科学应用中普遍存在的数据泄漏与不可复现危机 [4,5]。过去三年里，早期计算药物设计经历了一次更剧烈的软件栈融合 [6–14]：一条常规先导化合物发现或蛋白结合剂设计流程往往依次串联 GPU 分子对接、三维卷积重打分、全原子生物分子共折叠、机器学习势函数或半经验量子化学，以及分子动力学与相对结合自由能（RBFE）微扰计算。为在有限周期内筛查海量分子，研究者进一步叠加多线程并发、单精度（`FP32`）或 16/8 位（`BF16`/`FP8`）低精度算术与深度学习图编译器自动算子融合 [15–17]。

尽管近期研究已指出小分子机器学习高度受制于底层数据噪声与化学结构清洗质量 [18,19]，并揭示了全原子共折叠模型对训练集配体姿态的记忆效应 [20]，现有质量控制体系在多工具串联流程中仍存在四处系统性盲区。第一，模型加速研究通常依赖测试集整体中位数误差验证低精度与编译优化的安全性 [15,21]，少数关键复合物的严重结构偏离极易被总体均值掩盖。第二，通用深度学习编译器测试聚焦于捕获程序崩溃、非有限值（`NaN`/`Inf`）或自动微分梯度偏差 [22]，无法识别镜像对映体翻转、奇数电子按闭壳层单重态求解或导数恒为零的常数能量偏移。第三，以 `PoseBusters` 与 `FoldBench` 为代表的结构评估工具在前瞻筛选无共晶参考的新分子时，默认仅检验单张三维构象的局部键长、键角与空间冲突 [23,24]，既不回查跨格式传递后的分子连接图与立体中心是否仍忠实于输入分子，也不核对结构生成阶段与亲和力打分阶段是否作用于同一三维构象。第四，开源生态中上游主分支修复、包管理器（PyPI / Conda）正式发行版与容器镜像锁定的旧版底层框架之间常存在长期版本代差，甚至在大版本重构时意外丢失原有的数值精度保护 [5]。

由于缺乏覆盖完整计算设计链条的失效分类体系与可预测的安全边界，研发团队往往陷入两难：直接沿用社区默认脚本可能将合成与生物测试资源消耗在软件静默错误制造的假阳性分子上 [6,7]；全面退回单线程、全双精度与全步物理势引导的保守模式，则会损失现代 GPU 架构的大部分吞吐效率。为此，本研究对早期计算药物设计五个功能层的 83 款核心开源软件、结构评估工具与公开基准开展了系统的跨工具实验与源码级核查，构建了一张涵盖 **6 大类别、19 种具体错误模式**的**静默失效层级图谱**（**图 1**）。图谱以可重复识别的错误模式为主线，同步报告独立代码根因位点数与受影响组件比例，并以 89 项严格核验的参考基线划定可靠计算边界；结合未见分子预注册盲测、五款英伟达 GPU 架构对比与湿实验活性库测试，进一步给出与六大类别一一对应的亚毫秒级运行前校验方案。

---

## 结果

### 83 款计算软件与公开基准的系统测绘、去重准则及双维度层级图谱

为避免“仅挑出问题软件”的抽样偏差与“同一缺陷按测试分子数重复计数”的统计膨胀，本研究事前设定了客观的组件纳入与根因去重准则（方法，补充表 `S0`）。我们围绕早期计算药物设计的五个技术层级——编译与张量算子层（`3` 款）、量子化学与机器学习势层（`19` 款）、全原子共折叠与蛋白设计层（`21` 款）、分子对接与化学信息学层（`22` 款）以及分子动力学、自由能与公开基准层（`18` 款）——依据文献引用规模、包管理器月下载量及在工业界联合评测基准 [13,14,20,23,24] 中的代表性纳入 **83 款组件**（累计引用逾 `25` 万次，领域专用 Python 包月下载逾 `1,500` 万次；**图 1a**）。所有被测组件无论是否检出缺陷均完整纳入台账；每一条静默失效记录严格对应**单一独立源码缺陷位点或单一跨工具接口失配机制**，同一解析函数或编译内核在成百上千个分子上的重复表现合并计为 `1` 条。

在统一锁定版本的测试环境中，我们首先确认了 **89 项**在原生输入前提与参考精度下表现稳健的参考基线与清白阴性对照（补充表 `S2`）。代表性基线包括：`PySCF` [25] CPU 核心全部 `10/10` 类电子结构解析梯度与有限差分吻合至 `10^-9 Eh/Bohr`；增强采样库 `PLUMED` [26] 全部 `56/56` 个核心集合变量解析力与维里张量精确一致；跨引擎力场转换器 `OpenFF Interchange`（配合 `Sage` 力场 [12]）在 `86/86` 个测试药物上转入 `OpenMM` [17] 与 `GROMACS` [27] 的单点能量偏差小于 `2.5×10^-7 kJ/mol`；神经网络势 `AIMNet2` [28] 在末端以双精度（`FP64`）累加原子基准能，使 `40/40` 个显式水合药物体系的单精度推理误差小于 `0.01 kcal/mol`；对接预处理工具 `Meeko` 依靠原始模板在 `50/50` 个复杂药物上无损保留键级与立体中心，`Dimorphite-DL` [29] 与 `AutoDock Vina` [30] 分别在主流药物电离与 `180/180` 次跨核对接中保持稳健复现，`OpenFE` 规划器在 `10/10` 对净电荷变化的微扰边中自动补齐反离子维持电中性 [14]。

与此同时，全栈核查共定位 **438 处**在进程正常退出（返回码 `0`）条件下改变科学输出的独立静默失效根因：其中 **382 项**截至最新上游开发主分支（`HEAD`）仍未修复（波及 `75/83` 款组件），**3 项**属于极端并发或输入边界情形，另有 **53 项**属于当前 PyPI/Conda 正式发行版滞后于主分支修复或公开 Issue 长期未合入的生态版本风险（波及 `27/83` 款组件；补充表 `S1`）。实证归因表明，这些静默失效来自四类成因：① 单个工具内部的自动清理规则或评估指标公式错误；② 前后计算阶段之间的分子构象或物理环境不一致；③ 多线程并发、历史状态残留以及低精度浮点与图编译器归约失真；④ 生产环境锁定旧版依赖、正式发行版滞后与版本升级退化。

由于文件格式解析通常由各软件独立编写（易在数十款工具中产生大量分散位点缺陷），而底层图编译器或硬件低精度内核由多款上层模型共享（单一机制即可波及整类模型），我们同时采用**独立缺陷位点数**与**受影响被测组件比例**两个维度构建了 **6 大类别 × 19 种具体错误模式**的二级层级图谱（**图 1b**，扩展数据表 `1`）：第一至第五类按现存未修复缺陷规模与行业暴露危害排序（依次为 `156`、`70`、`66`、`65` 与 `28` 项位点，分别波及 `60`、`33`、`41`、`36` 与 `18` 款组件），第六类（`53` 项版本记录，波及 `27` 款组件）刻画软件依赖与发行周期如何使上述隐患在一线科研中长期留存。

![图 1 ｜ 早期 AI 药物设计多软件串联流程与 6 大类别 × 19 种具体错误模式双维度静默失效层级图谱](figures/atlas_ncs/out/fig1_atlas_overview.png)

---

### 第一类：分子结构与力场参数在文件读写、预处理和转换中被改写

化学结构清洗失真对构效关系建模的危害早已被传统化学信息学研究警示 [19]；在多工具串联的 AI 药物设计流程中，该类问题依然位居首位，共检出 **156 处**最新 `HEAD` 未修复位点（严重级 `64` 项），波及全栈 **60 / 83 款（`72.3%`）**被测组件（**图 2**，补充表 `S1` 第 3.1 节）。

![图 2 ｜ 第一类错误模式：利福平大环断链结构现场、12×6 跨工具转换盲测与重打分及动力学传导](figures/atlas_ncs/out/fig2_principle1_lossless.png)

**模式 1.1（`106` 项位点，波及 `46` 款组件）源于历史文件格式的列宽限制、字段缺失或非标准标记导致元素、电荷与成键被读错。** 在柔性大环对接中，临床抗结核抗生素利福平（`Rifampicin`）的核心为闭合 25 元大环（闭合键长 `1.38 Å`，**图 2a** 左）；`.pdbqt` 格式拆环对接后若未对照原始分子模板核验闭环距离，断口两端（`C30···C58`）在受体口袋（`PDB 3HTB`）中被拉开至 **`18.9 Å`** 成为开链分子（**图 2a** 右），却在无告警情况下位列对接榜第 1 名。在大规模虚拟筛选重打分中，社区常将 `.pdbqt` 经 `OpenBabel` [31] 转为 `.sdf` 后输入三维卷积网络 `GNINA` [10] 重打分。我们在涵盖激酶、核受体与 GPCR 的 8 个 `LIT-PCBA` [13] 湿实验靶标（`6,194` 个配体）上实测发现，该转换使 `TP53` 前 100 名中的湿实验真活性分子由 `8` 个降至 `4` 个，并在 5 个扩展靶标上引起 `44.2%` 的打分显著偏移，前 50 名列表与 `Meeko` 模板还原路径的重合度最低跌至 `0.45`（**图 2c**）。根因在于 `OpenBabel` 在 `.sdf` V2000 原子行第 `48–51` 列写出了非标准价态覆盖标记，促使 `GNINA` 改写了氮、氧原子的质子化与氢键状态；仅将该四列标记清零即可消除 `77.5%–100%` 的打分离群点并找回 `ESR1_ant` 全部 `12/12` 个真活性分子。由于多数学科软件包各自独立维护解析器，同类列宽与字段错误广泛存在于其余 `43` 款结构与模拟工具中——例如无 `CONECT` 的 `.pdb` 传入 `ProLIF` [32] 使 `11/11` 个复合物配体氢键供体归零，缺元素列 `.pdb` 使 `LigandMPNN` [33] 删去全部配体原子对空口袋设计序列，而无元素列 `.gro` 或移位 `.pdbqt` 在 `ASE` [34]、`Biotite` [35] 等工具中按首字母将氯（`CL1`）、钠（`NA`）静默改写为碳、氮（全量位点明细见补充表 `S1`）。对 `25` 个未见复杂配体跨 `12` 条常用路径的 `300` 次预注册盲测完整标定了 6 项化学属性的保留率（**图 2b**）。

**模式 1.2（`22` 项位点，波及 `8` 款组件）来自结构标准化与蛋白修补工具在自动清理时生成非天然异构体。** 配体准备工具 `MolScrub` 默认执行两轮互变异构枚举，会将地塞米松、泼尼松龙等 `10/10` 种批准皮质类固醇药物的天然 α-羟基酮侧链全部改写为非天然羟基醛异构体，其叔胺氮翻转步骤还会交换无氢手性季铵盐取代基使半数构象变为镜像体。在蛋白质准备一侧，`PDBFixer` 执行 `VAL → ILE` 点突变时直接沿用同名重原子坐标而忽略前手性中心优先级反转，将 `100%`（`7/7`）的异亮氨酸建造成非天然 `(2S,3R)`-别异亮氨酸并切断环肽闭环酰胺键；其余 `6` 款配体与受体预处理工具中的脱盐溶剂残留、金属离子误删及精氨酸氢键拉长详见补充表 `S1`。

**模式 1.3（`23` 项位点，波及 `14` 款组件）与模式 1.4（`5` 项位点，波及 `6` 款组件）分别表现为跨软件转换时的力场/物理单位受损及特征化对等价字符串顺序敏感。** 如 Miletić 等人近期指出的，使用未修改的 `ParmEd` 将 `AMBER ff19SB` 力场转换至 `GROMACS` 时，原本按氨基酸侧链区分的 `13–14` 张主链二面角耦合修正表（`CMAP`）会被合并为单张表 [36]。我们将泛素（`1UBQ`）置于 `5,899` 个显式水分子中运行 `10.0 ns` 动力学发现，合并 `CMAP` 表不仅引起最高 `+16.14 kcal/mol` 的单点能偏差，还在 `5–10 ns` 平衡段内使 `12/74` 个残基主链平均 ψ 角偏离超过 `10°`，其中折叠核心 β-发夹拐角处的 `Gly10` 肽平面翻转了 **`119.4°`**（**图 2d**）；其余 `13` 款工具中的显式水键约束丢失、三斜晶胞矩阵转置与量子化学 `4.184` 倍卡焦单位错乘详见补充表 `S1`。此外，分子性质预测框架 `Chemprop` [37] 与 `DeepChem` [38] 因直接使用依赖原子书写顺序的局部顺逆时针手性标签或漏取规范排序逆置换，对同一手性药物输入等价 `SMILES` 即导致约半数手性特征翻转、`Chemprop` 前 10 名候选排序一致率跌至 `16%`。

---

### 第二类：结构生成与能量打分阶段的分子构象或物理环境不一致

第二大类静默失效发生在多阶段预测模型内部或上下游物理求解接口之间，共检出 **70 处**最新 `HEAD` 未修复位点（严重级 `33` 项），波及 **33 / 83 款（`39.8%`）**被测组件（**图 3a,b**，补充表 `S1` 第 3.2 节）。

![图 3 ｜ 第二类与第五类代表现场：3NXU 漏血红素落入空腔、双阶段手性翻回、耐药突变药效倒挂与假诱饵校准](figures/atlas_ncs/out/fig3_principle2_alignment.png)

**模式 2.1（`3` 项位点，波及 `2` 款共折叠套件）表现为结构生成与亲和力打分两个阶段使用了不同的配体构象。** 近期 Wang 等人与 Wan 等人分别报告了全原子共折叠模型默认推理易发生手性翻转、以及 `Boltz-2` [8] 亲和力预测与物理自由能相关性受限且存在阶段间姿态漂移的现象 [39,40]。我们进一步追踪了双阶段坐标解耦对湿实验对映体活性排序与共价抑制剂的具体影响：在 `Boltz-2` 第一阶段生成三维结构时，开启物理势几何引导（`--use_potentials`）可在 `12` 对拥有同条件湿实验活性对比的手性对映体药物（`120` 次推理）和 `6` 个 FDA 共价抑制剂（`30` 次推理）上实现 **`0/120` 与 `0/30` 零构型翻转**；然而在紧接其后的第二阶段亲和力计算中，内部代码重新采样配体坐标时硬编码关闭了物理势引导，使第一阶段已正确生成的对映体在打分阶段重新翻回镜像异构体的比例达 **`60.0%`（`72/120`）**，共价药翻转 `13/30`（**图 3b**）。输出结构文件呈现正确对映体而亲和力头实际评估错误镜像体，使默认打分区分湿实验“高活性优映体 > 低活性劣映体”的准确率跌至 `41.7%`；将第一阶段已验证的配体构象固定后送入亲和力模块，排序准确率随即恢复至 **`75.0%`**。

**模式 2.2（`58` 项位点，波及 `31` 款组件）与模式 2.3（`9` 项位点，波及 `3` 款自由能工具）涉及接口传递丢失电荷/辅因子及自由能路径错序。** 在涵盖催化锌、镁、铁与血红素的 `11` 个金属酶复合物上，`Boltz-2` 亲和力模块将非蛋白辅因子与配体直接作用的配对权重全部置零（将辅因子平移 `20 Å` 移出蛋白后 `22/22` 个输出头数值逐位不变）；在诱导型一氧化氮合酶（`PDB 3NXU`）中，若输入遗漏口袋底部的血红素（**图 3a**），抑制剂会下移 **`4.4 Å`** 填入缺失血红素空腔，`5/5` 通过 `PoseBusters` 几何检查并获得虚高 **`2.97` 倍**的预测亲和力。在量子力学与机器学习势接口层，`FairChem UMA` 的默认 `ASE` 接口忽略原子形式电荷属性，将 `66.0%`（`33/50`）生理 pH 7.4 带电药物重置为净电荷 `0`（`48.0%` 变为奇数电子却按闭壳层求解）；在 `24` 种生理电离药物的半经验量子化学 `GFN2-xTB` [41] 计算中，丢弃净电荷造成中位 `188.6 kcal/mol` 总能偏差并使 **`37.5%`（`9/24`）** 的药物高低能构象排序颠倒（其余 `27` 款工具中的二维平板伪三维周期求和及 `parmchk2 -p` 跳过 `gaff_set` 赋值回退详见补充表 `S1`）。在相对结合自由能计算中，除跨手性中心原子映射失真外，后处理库 `alchemlyb` 的热力学积分 `TI.fit()` 按 Python 字典字母序而非物理耦合顺序重排多阶段状态列，在标准“去电荷—范德华—重充电”路径上引入 `28.93 kcal/mol` 的积分错误。

---

### 第三类：并行运行、历史数据残留与模拟启动顺序导致结果不可复现

正如近期计算可复现性研究所强调的，未受控的并发随机性与顺序依赖正在削弱计算实验的基本复现底线 [3,5]。第三大类共检出 **66 处**位点（最新 `HEAD` 未修复 `64` 项，严重级 `29` 项），波及 **41 / 83 款（`49.4%`）**被测组件，且在公开科研代码中的默认未设防暴露率高达 `95.0%–100.0%`（**图 4**，补充表 `S1` 第 3.3 节）。

![图 4 ｜ 第三类错误模式：索磷布韦同批次排队跳偏现场、八靶标多线程重排、栈内存碰撞机理与 618 K 启动热冲击](figures/atlas_ncs/out/fig4_principle3_determinism.png)

**模式 3.1（`46` 项位点，波及 `33` 款组件）表现为连续处理多样本或多帧构象时混入前一个样本的数据。** 循环复用同一个 `AIMNet2ASE` 计算器实例评估化合物库时，首个带电分子的净电荷会驻留在实例状态中污染后续全部 `38/38` 个中性分子；蛋白逆折叠模型 `ProteinMPNN` [42] 在对称多聚体绑定采样（`tied_sample`）中因内层循环变量覆盖外层位置索引，改写了首条链 `42.5%` 本应固定的残基位点并放出 `60%` 禁用氨基酸；其余 `31` 款工具中的跨构象对称图复用（`spyrmsd` [43] `cache=False` 仍套用首分子连接图）、多模型 NMR 构象空间树互遮（`BioPython` 表面积跌 `97.8%`、`fpocket` 口袋体积虚增 `6.9` 倍）及多窗口自由能时间戳去重误删详见补充表 `S1`。

**模式 3.2（`13` 项位点，波及 `15` 款组件）源于多线程并发读取顺序不固定或同批次分子共用伪随机数流。** 与核磁脚本因文件未排序导致立体归属漂移的机制相似 [3]，高速 GPU 对接引擎 `Uni-Dock` [9] 在默认 6 线程（`OMP_NUM_THREADS = 6`）并发解析配体时注释掉了队列排序步骤，线程调度先后直接改变了各分子在 GPU 上领到的随机搜索种子：同一命令重跑一次，姿态完全一致的配体仅占 **`5.0%`**（`361/7,168`），在全部 8 个 `LIT-PCBA` 湿实验靶标上前 25 名候选列表的跨运行重合度跌至 `0.51–0.78`（`MTORC1` 前 25 名湿实验真活性药在两次同命令运行间由 `4` 个变为 `0` 个，**图 4b**）。将单进程线程数设为 `1` 并改用单卡 4 进程共享显卡（`4× NVIDIA MPS`），8 个靶标全部恢复 `100%` 逐位复现，且总筛选速度提升 **`2.66` 倍**。同理，由于 `Boltz-2` 目录批处理与 `RoseTTAFold-3` 让同批次分子顺序消耗同一随机数流，临床抗丙肝药索磷布韦（`Sofosbuvir`）在固定种子下仅从批次首位调至第 3 位，预测结合姿态即在同一口袋内跳偏 **`10.4 Å`**（**图 4a**；`RoseTTAFold-3` 输入倒序更使 `5/6` 个靶标榜首分子更替）。

**模式 3.3（`7` 项位点，波及 `6` 款组件）来自未初始化栈内存、异步 GPU 流未同步及分子动力学启动步骤顺序颠倒。** `AmberTools` [44] 参数补全程序 `parmchk2` 官方文档声明 `-s gaff2` 与 `-s 2` 等价，但对 `74` 个批准药物重复执行 `parmchk2 -s gaff2` 共 `2,368` 次，有 **`24.58%`（`582/2,368`）** 的运行静默回退输出了第一代 `GAFF1` 参数（西罗莫司单点能偏移 `-50.14 kcal/mol`，**图 4c**）。C 源码与硬件断点取证证实，栈数组 `lowerstr[5]` 拷入 `"gaff2"` 时漏写结尾空字符 `'\0'`，在 Linux `x86_64` 栈地址随机化（`ASLR`）64 字节四等分对齐下，精确以 **`1/4`（`25.00%`）** 的概率与动态链接器留在栈上的寄存器残值 `"early_init"` 拼接为 `"gaff2_init"` 而匹配失败（传数字 `-s 2` 且不带 `-p` 则 `100%` 稳定）。此外，`GPU4PySCF` 在非阻塞 CUDA 流下因缓冲区未同步在四代显卡上读出偏离 `10^3–10^8 Eh/Bohr` 的核梯度；`GROMACS 2026.4` 同时开启内置氢质量重分配（`HMR`）与 `gen-vel = yes` 时**先按轻氢质量抽取 `300 K` 速度再将氢质量乘 3**，使 `12/12` 条轨迹起始温度升至 **`615–628 K`**（**图 4d**），在 `15.5` 万原子显式水合 `PKM2` 模拟中将真阳性配体 `p043` 的末端天然接触保留率由正常离线改质量启动的 `74.4%` 拉低至 `64.7%`。

---

### 第四类：低精度浮点数、底层编译器与数值边界引发的精度失真

早在经典分子动力学向 GPU 迁移之初，Salomon-Ferrer 等人便证明大体系显式水模拟中纯 `FP32` 力与能量累加会耗尽有效尾数，必须引入混合精度或定点累加 [45]。在全电子机器学习势、图编译内核与 `FP8` 量化推理普及的今天，这一底层数值约束以更隐蔽的形态重现，共检出 **65 处**位点（最新 `HEAD` 未修复 `64` 项，严重级 `24` 项），波及 **36 / 83 款（`43.4%`）**被测组件（**图 5**，补充表 `S1` 第 3.4 节）。

![图 5 ｜ 第四类错误模式：1AHW 抗体 FP8 滑脱现场、480 点水合盲测相图、1.44 kcal/mol 浮点离散台阶与四代显卡校准](figures/atlas_ncs/out/fig5_principle4_precision.png)

**模式 4.1（`59` 项位点，波及 `30` 款组件）源于几何叠合、三斜晶胞与自由能求解器在边界数值或浮点舍入下的代数错误。** 代表性案例如 `pymbar` [46] 的 `bar()` 二分求解器误将自由能当前值而非方程残差作为零点终止判据，且在输入含单帧空间碰撞 `+inf` 时静默返回 `ΔF = 0.000 ± 0.000`（其多观测量协方差亦漏乘样本数因子偏差 `2.9×10^4` 倍）；`spyrmsd` 四元数叠合在纯刚体旋转的机器精度微小负残差上返回 `25%–42.5%` `NaN`；其余 `28` 款工具中的未约化三斜晶胞最小镜像错算与末端反射符号反转详见补充表 `S1`。

**模式 4.2（`3` 项跨模型机制，波及 `3` 款主流神经势套件）表现为显式水合体系总能量基数超出单精度浮点数有效位数。** 近期多项加速研究展示了单精度与低精度在常规分子基准上的吞吐优势 [15,16,47]；但 `MACE-OFF23`、`MACE-OMOL-0` [11] 与 `TorchANI 2` [48] 的总能量包含每个原子数万 `kcal/mol` 的自由原子基准能（`E0`）。当药物被约 `300` 个水分子包裹（约 `960` 原子）时，总能量基数达 `1.2×10^7 kcal/mol`，24 位尾数的 `FP32` 相邻数字最小间隔（`1 ULP`）已放大至 **`1.44 kcal/mol`**（`TorchANI 2.17.0` 在 `900` 水分子体系中达 **`4.90 kcal/mol`**，有限差分受力直接归零），导致微正则（`NVE`）动力学连续 `480/480` 步全部呈 `1.4413 kcal/mol` 离散台阶跳变（**图 5c**）。借鉴经典混合精度动力学 [17,45]（**图 5d**）与 `AIMNet2` 末端双精度累加 [28]，我们推导出体系最大安全原子数上限 $N_{\text{crit}}$，并在 `6` 个未见药物跨水壳构成的 **`480` 个预注册盲测点**上验证（**图 5b**）：纯末端 `FP32` 舍入严格服从 `0.5 ULP` 理论下界（`0/312` 误放行），而网络内层降至 `BF16` 会使 `36.5%` 处于安全原子数内的体系仍超标；**唯有同时保持“内层网络 `>= FP32`”与“从原始双精度权重读取原子基准能并在末端以 `FP64` 拆分相加”**，方可在四代显卡、`47–2,199` 原子全区间实现 **`0` 超标**，且 `MACE-OMOL-0` 较纯 `FP64` 提速 **`23.62` 倍**。

**模式 4.3（`2` 项共享编译机制，波及 `4` 款组件）与模式 4.4（`1` 项跨模型量化机制，波及 `3` 款多链共折叠套件）是共享底层内核导致单点根因波及整类模型的典型代表。** 在编译器层 [22]，`PyTorch Inductor 2.11` 配合 `Triton 3.6` 编译单输出槽位分子能量分组求和时漏加线程块尾部边界掩码，将槽位外残值并入总能量使无穷远主客体能量无法抵消（`8–13/20` 对出错，且受污染分子随四代显卡自动选择的块宽变化）；因残值对坐标偏导数为零，反向传播计算的**原子受力误差精确为 `0.0`**，完全绕过常规力匹配测试（双槽隔离或升级至 `PyTorch 2.14.1` 可归零；另 `TorchANI` `torch.compile` 路径静默删去氯、溴原子）。在 `FP8` 低精度推理层，Ma 与 Cao 近期在单卡测试中指出中位数指标可能掩盖尾部样本失真 [21]；我们在 `15` 个多链与抗体复合物上跨四代显卡复核 [49] 发现，组织因子–治疗性抗体复合物（`PDB 1AHW`）在 `FP32` 下准确结合天然表位（`64/73` 接触，`DockQ = 0.81`，跨四代显卡 `75` 次推理榜首零翻转，**图 5a** 左），切至 `FP8` 后全测试集中位 `DockQ` 仅差 `0.012` 且 `1AHW` 自评 `pLDDT` 仍高达 **`85.6`**，但抗体已整体滑脱 **`64.3 Å`**（天然接触 **`0/73`**，**图 5a** 右）；且同具原生 `FP8` 硬件的 `Ada L4` 与 `Blackwell` 跨卡翻转 `9–10/15` 个榜首构象，失真样本亦不重合。

---

### 第五类：质量评估指标自身算错与公开评测基准存在数据错误

第五大类检出 **28 处**最新 `HEAD` 未修复位点（严重级 `10` 项），波及 **18 / 83 款（`21.7%`）**结构评估工具与公开基准（**图 3b–d**，**图 6b**，补充表 `S1` 第 3.5 节），揭示用于把关模型质量的度量脚本与基准数据本身同样存在静默缺陷。

**模式 5.1（`3` 项位点，波及 `3` 款评估工具）表现为评估公式写错几何维数或破坏三维旋转不变性。** 生成构象评测工具 `PoseCheck` 计算三维配体均方根偏差（RMSD）时对 `(N, 3)` 坐标差平方矩阵直接取全元素均值（除以 `3N` 而非原子数 `N`），将所有三维 RMSD 精确缩小 $\sqrt{3}$（**`1.732`**）倍，使偏离共晶 `3.41 Å` 的失败构象被记为 `1.97 Å` 计入 `< 2.0 Å` 成功率；`PoseBusters` [23] 平面性检查对法向量投影取带符号最大值而漏取绝对值，将同一畸变他莫昔芬构象随机刚体旋转 `50` 次即出现 `34` 次合格、`16` 次不合格的矛盾结论（`ODDT` 库仑静电项误用曼哈顿距离同样在旋转下跳变 `93.2%`）。

**模式 5.2（`15` 项位点，波及 `15` 款组件）与模式 5.3（`10` 项位点，波及 `6` 款组件与公开基准）涉及无参考质检盲区、高自评置信度假阳性及公开基准数据错误。** `PoseBusters`（含最新 `v0.7.1`）在有共晶参考的 `redock` 模式下 `100%` 拦截手性翻转，但在无参考前瞻筛选 `mol` 模式下因不回查输入 `SMILES` 立体化学而 **`100%`（`21/21`）放行镜像对映体**（**图 3b**；`AlphaFold 3` 官方评估器亦漏检 `5/5` 个手性磷抗病毒前药，`DockQ v2`、`DeepChem bedroc_score` 与 `alchemlyb` 收敛诊断中的保底分及数组截断转置详见补充表 `S1`）。同时，高模型自评置信度并不等价于真实特异性结合 [20]：`20` 对交叉错配的非结合抗体–抗原假诱饵中有 `60.0%` 通过 `ipTM >= 0.70`，改用修正 `160` 行残基索引错位后的局部接触指标 `ipSAE >= 0.60` [50] 可将误放行率压至 **`5.0%`**（**图 3d**）；在 `8` 对临床激酶耐药突变（如 `BTK C481S`，`0/120` 突变侧链硬碰撞，`pLDDT > 98`）上，共折叠亲和力头仍将临床耐药失效的依鲁替尼排在有效二代药匹妥布替尼之前约 `10` 倍，与湿实验药效颠倒 `21` 倍（**图 3c**）。对四大公开评测基准的核查（**图 6b**）进一步显示：`OpenFE IndustryBenchmarks2024` [14] 发表版凝血酶受体将轻链起始残基顺序排反，在 `36,554` 原子显式水 `500 ps` 动力学中总势能被水涨落完全掩盖，但反向肽键已将二硫键锚定的 `CYS L1` 拉离原位 **`4.95 Å`**（按 `2ZFF` 修正后仅 `0.56 Å`）；`LIT-PCBA` 全库 `281` 万行除已知类似物冗余外 [13,18]，还存在 `92` 个同靶标同分子正负矛盾标签（`ESR1_ago` `6/13` 活性药自相矛盾）；环肽构象渗透率库 `CycPeptMPDB-4D` [18]（参见方法引文）有 `100` 条记录将 `2-`萘基丙氨酸错接为 `1-`萘基丙氨酸（`Therapeutics Data Commons` 8 个成药性基准经单母核复测未见系统性泄漏虚高，作为阴性对照）。

---

### 第六类：依赖版本锁死、正式发行版滞后与升级退化，及生态暴露率与六项亚毫秒校验闭环

第六大类共收录 **53 项**版本代差与长期未合入公开缺陷记录（严重级 `11` 项），波及 **27 / 83 款（`32.5%`）**组件（扩展数据图 `2`，补充表 `S1` 第 3.6 节），解释了为何部分在上游单点提交中看似已解决的缺陷仍在生产管线中持续生效。**模式 6.1（`14` 项正式版滞后记录，波及 `10` 款组件及容器锁定链）**表现为上游主分支虽已合入补丁，但下游环境锁定旧版框架或包管理器正式版尚未更新：例如 `PyTorch 2.14.1` 已修复单槽分组求和漏掩码，但主流共折叠与神经势环境为兼容预编译 CUDA 扩展仍锁定 `PyTorch 2.8–2.11`（在我们的 Linux GPU 实装工作站自检中即被实时触发，扩展数据图 `2b`）；同时 `BoltzGen 0.3.2`、`Chai-1 0.6.1`、`ASE 3.30.0`、`pymbar 4.0.3` 等 `14` 项通过 `pip/conda` 安装的最新正式版仍落后于 Git `HEAD` 修复提交。**模式 6.2（`39` 项未合入公开缺陷，波及 `21` 款组件及版本升级退化）**则体现为大版本升级意外丢掉原有保护（如 `TorchANI` 由 `1.x` 升级至 `2.x` 时将 `SelfEnergy` 层由 `FP64` 退化回默认 `FP32`，重新引入 `4.90 kcal/mol` 水合台阶）以及跨工具接口缺陷在多次版本迭代后仍原样留存（扩展数据图 `2a`）。

![图 6 ｜ 公开代码暴露率、基准数据核查、六项亚毫秒校验（G1–G6）在多任务与多药物消融中的恢复效果及五步串联验证](figures/atlas_ncs/out/fig6_ecosystem_and_remediation.png)

对 GitHub 上剔除上游官方与 Fork 后的 **`268` 个独立公开科研代码仓库**的静态核查表明，只要上游默认参数偏向高速度或简化接口，下游脚本未附加额外校验的暴露比例即达 **`43.9%–100.0%`**（如 `Uni-Dock` 未设单线程 `100.0%`、`GROMACS` 未加 `-notunepme` `95.0%`、`GNINA` 有损格式输入 `92.9%`、`Boltz` 未开势引导 `89.7%`、`UMA` 未写电荷键 `64.4%`）；反之在上游默认设为双精度的 `mace_off` 中仅 `2.5%` 主动改为单精度（**图 6a**）。参照药物研发阶段转化基准 [6,7] 并取公开化合物采购与外包合成报价下限进行 `50,000` 次蒙特卡洛**粗略情景估算**（扩展数据图 `1a,b`），在未加校验的常规早期单靶标小分子项目中，错配候选物与受污染轨迹可能造成**数万美元量级**（本模型保守参数下中位数约 \$5 万美元，90% 区间约 \$3.0 万–\$7.8 万美元）的直接实验与算力支出，并可能使早期筛选与合成周期延误约 `10` 至 `14` 周。

为在不回退至慢速保守模式的前提下阻断上述风险，我们设计了与 **6 大类别一一对应的 6 项运行前自动化校验（`G1–G6`）**（开源工具包 `aidd-integrity`，扩展数据表 `1`）：**`G1`**（对应第一类）核对进出分子图同构、立体中心有向体积、闭环键长，清洗 `.sdf` 异常价态列并保留多表 `CMAP`；**`G2`**（对应第二类）固定生成阶段已验证的配体构象送入打分，校验净电荷–电子奇偶关系、金属辅因子占位与自由能物理积分序；**`G3`**（对应第三类）按分子规范哈希独立派生随机种子、禁用可变计算器跨样本复用，将 `Uni-Dock` 设为单线程配 `4× NVIDIA MPS`、将 `GROMACS` 设为离线改氢质量后再按 `300 K` 赋速并锁固定网格；**`G4`**（对应第四类）按 $N_{\text{crit}}$ 公式预判动态范围，保持内层网络 `>= FP32` 并在末端以 `FP64` 拆分累加原子基准能；**`G5`**（对应第五类）为前瞻无参考检查串联输入 `SMILES` 立体（含手性磷与顺反双键）核对，采用旋转不变几何公式与修正行对齐后的 `ipSAE`，并在评测前清洗基准矛盾标签与倒序受体；**`G6`**（对应第六类）在容器构建或任务启动前运行实装环境自检探针（`aidd-integrity benchmark --live`），直接核验当前锁定依赖的真实行为（在 `RTX PRO 6000` Linux 实装环境中实时检出 `19` 项已执行包探针中的 `16` 项现存或旧版锁定缺陷，扩展数据图 `2b`）。

在单核 CPU 上按 `1,000` 分子批量执行时，逐分子数据校验平均总耗时仅 **`0.756` 毫秒/分子**（占百步神经势动力学的 `0.056%`，扩展数据图 `1d`）。接入 `G1–G6` 后，10 项代表性任务的计算保真率与湿实验活性排序准确率提升 `+20.8` 至 `+100.0` 个百分点且保持或提升了 GPU 速度（**图 6c**）；在 `25` 种 FDA 批准药物跨工具消融中将化学身份保留率由 `0%` 升至 `92.0%`、`ProLIF` 相互作用 `F1` 由 `42.6%` 升至 **`95.3%`**、镜像对映体拦截率升至 `100%`，并在 `RTX PRO 6000` 水合簇（`45–2,415` 原子）与 `24` 种生理电离药物 `GFN2-xTB` 测试中将构象翻榜率由 `37.5%` 降至 `0%`（**图 6d**，扩展数据图 `1c`）。在同队列 `120` 个 `PKM2` 湿实验化合物（`40` 阳性、`80` 阴性）串联运行五步流程（`Uni-Dock → GNINA/ProLIF → Boltz-2 → MACE-OMOL-0 300 水簇 → GROMACS MD`）的端到端对比中（**图 6e**，扩展数据表 `2`）：除消除全部 `231` 次静默违例（`p < 10^-15`）、阻止翻转阴性分子 `p087` 混入终选外，分阶段全队列指标在每一步均显著改善——初筛 `EF20` 由 `1.38` 升至 `1.88`（跨运行 `Jaccard` `0.778 → 1.000`），重打分前 24 名真活性药由 `8` 升至 `13`（氢键保留 `70/98 → 98/98`，与 8 靶标 `6,194` 配体跨靶标恢复趋势一致），共折叠前 12 名真活性药由 `4` 升至 `7`，水合簇 `66` 对配对能量序 `Spearman ρ` 由 `0.287` 升至 **`1.000`**（`MAE` `30.32 → 0.00074 kcal/mol`），动力学起始温度由 `617.5 K` 恢复至 `300.2 K`——同时总耗时（`47.9` 分钟）较全保守方案（`148.3` 分钟）**快 `3.10` 倍、节能 `65.87%`**（终选 `n = 6` 小样本中加校验快跑保留 `3/6` 真活性药、全保守保留 `4/6`，`1` 个分子的差异经固定输入排查源于未加口袋约束时共折叠模型自身的采样方差）。最后，双种子 `270` 个多链 `FP8` 样本回放证实，任何不运行 `FP32` 对照的无参考内部指标若要检出全部 `11/11` 次严重界面偏离，在正常样本上至少产生 **`43.6%`（`113/259`）** 误报（**图 6f**），明确划定了关键表位多链预测不宜无锚定签发 `FP8` 结果的高风险边界。

---

## 讨论

从早期晶体学符号翻转引发的系列撤稿 [1] 到脑成像与核磁脚本的跨平台统计偏差 [2,3]，计算科学的历史反复表明：越是高度自动化的多软件串联工作流，越容易把局部接口失配放大为表面自洽的系统性假象。本文横跨 83 款工具与基准的双维度图谱揭示，现代 AI 药物设计软件栈中的静默失效既呈现“高度碎片化的数据入口失真”（如第一类中 `46` 款软件各自解析老旧化学格式产生的百余处位点错误），也呈现“高度集中的底层共享内核失真”（如第四类中单一图编译器归约漏洞或 `FP8` 量化尾部滑脱即可穿透上层多款基础模型），并被第六类包管理器发行滞后与容器依赖锁死长期固化在生产环境中。这与 Durant 等人关于“小分子机器学习瓶颈在于数据质量与表征保真度”的判断 [18] 及 Škrinjar 等人对共折叠泛化局限的剖析 [20] 互为补充：即便未来基础模型架构真正克服了训练集姿态记忆，若上下游工具链仍在无告警地剥离形式电荷、翻转手性对映体、抹平显式水合微小能量差或采用破坏旋转不变性的指标评分，计算预测向湿实验转化的有效命中率依然会受到严重侵蚀 [6,7]。

本图谱同时厘清了物理严谨性与现代硬件加速之间的工程平衡。十余年前经典分子动力学通过引入混合精度（`FP32` 算力 + 定点/`FP64` 累加）解决了显式水盒子有效尾数不足的问题 [45]；我们的 480 点预注册盲测与五款显卡复核证明，全电子机器学习势在显式溶剂药物体系中面临完全同构的动态范围约束，且只需在保持内层网络 `>= FP32` 的同时将巨大的自由原子基准能拆分至 `FP64` 末端相加，即可在不增加单步耗时的条件下获得最高 `23.62` 倍的可靠加速。实际部署时，精度配置还应匹配 GPU 的双精度硬件单元配比：在双精度算力仅为单精度 `1/32–1/64` 的主流推理与工作站显卡（`T4`、`L4`、`Blackwell`）上，基准能拆分读出与混合精度积分收益显著；而在具备 `1:2` 原生高速双精度单元的数据中心显卡（`A100`）上，直接运行双精度量子化学或双精度动力学本身即具备高吞吐效率（`OpenMM` 双精度在 `A100` 上较 `Blackwell` 快 `5.5` 倍），无需冒险压低精度。

本研究仍存在三方面局限。第一，跨硬件复核覆盖了 `Turing`、`Ampere`、`Ada` 与两款 `Blackwell` 共五款英伟达 GPU，但受测试期间公共云 `Hopper H100` 资源限制，尚未完成 `H100` 原生 `FP8` 与 `Ada`/`Blackwell` 的逐样本对比，亦未覆盖非英伟达加速卡。第二，五步全链路串联实验虽在分阶段全队列指标与 8 靶标（`6,194` 配体）前两步跨靶标筛选中得到一致印证，但完整五步漏斗仅在单一靶标 `PKM2`（`120` 分子历史湿实验队列，终选池 `n = 6`）上执行，末端以显式水簇能量与纳秒级动力学检验交接保真度，不能替代多靶标前瞻湿实验合成与多窗口相对结合自由能（$\Delta\Delta G$）临床前定稿；基于公开报价下限的蒙特卡洛经费与周期测算仅作量级情景参考。第三，所有具体软件结论均严格对应实测版本与调用条件。我们已将 `G1–G6` 跨接口校验与实装环境探针工具包 `aidd-integrity` 及全部 83 款组件的补充台账开源，并按负责任披露流程向上游维护团队同步提交最小复现脚本与修复补丁。

---

## 方法

### 被测组件事前纳入准则、独立缺陷根因去重与分层统计

被测对象按早期计算药物设计五个功能层事前确定，纳入满足以下任一客观标准的开源软件包、结构质量评估工具或公开评测基准：① 在对应子领域累计学术引用居前（OpenAlex 检索）或领域 Python 包月下载量居前（PyPI Stats / GitHub API）；② 被多药企联合评测或行业公认结构/活性基准（`OpenFE IndustryBenchmarks2024` [14]、`LIT-PCBA` [13]、`PoseBusters` [23]、`FoldBench` [24]、`Runs N' Poses` [20]、`Therapeutics Data Commons` [51]）采用为核心引擎或标准对照。最终纳入 **83 款独立组件**（完整版本号、功能层归属、检出计数与原始文献 `[S1]–[S96]` 见补充表 `S0`），包含实测未检出静默失效的稳健基线组件。

每条静默失效记录均须满足：① 在标准或公开代码常见调用方式下进程正常退出（退出码 `0`）且输出有限数值/结构；② 相对解析真值、双精度基准或原始输入化学图产生可量化的化学身份、物理能量、几何构象或候选排序偏差；③ 具有可独立复现的最小脚本与源码/二进制根因定位。去重以**独立代码根因位点**为单位：同一函数、同一格式列解析分支或同一编译器归约内核在不同分子、不同靶标或不同显卡上的表现合并记为 `1` 条记录。全部记录由 `scripts/build_supplementary_registry.py` 自动映射至 `C1–C6` 六大类别、`M01–M19`（模式 `1.1–6.2`）具体模式及 `SW-01..SW-83` 组件编号，同步统计独立位点数与受影响组件比例。主实验与扩展消融在 `NVIDIA RTX PRO 5000`（`72 GB`）与 `NVIDIA RTX PRO 6000`（`98 GB`，`sm_120`）工作站上完成，所有原始证据均附 SHA-256 校验和。

### 第一类实验：跨格式盲测、大环对接、八靶标重打分、结构清理与 `10 ns` `CMAP` 动力学

跨格式盲测选取与前期实验无交集的 `25` 个复杂类药配体（含生理电离基团、螺环、大环及 `21` 个含立体中心分子），事前锁定预测 SHA-256 后测试 `12` 条常用流转路径（`300` 次转换），以规范化三维 `RDKit` 分子图为基准核查重原子图同构、单双键级、净电荷与电子奇偶、`CIP` `R/S` 与 `E/Z` 构型、残基/原子编号及 `Gemmi` [52] `mmCIF` `_struct_conn` 共价连接保留率。利福平（`PubChem CID 135398735`）大环测试在 `PDB 3HTB` 口袋（`28 Å` 搜索盒）中对比保留闭环约束对接与 `.pdbqt` 柔性拆环对接。八靶标 `LIT-PCBA` 重打分涵盖 `TP53`（`4AGO`）、`MTORC1`（`1FAP`）、`PKM2`（`5X1V`）、`ESR1_ant`（`1XQC`）、`PPARG`（`1ZGY`）、`MAPK1`（`2OJG`）、`ADRB2`（`3P0G`）与 `VDR`（`3A2J`）共 `6,194` 个清洗后配体，对比 `Meeko` 模板还原、`OpenBabel 3.1.0/3.2.1` 直接转换 `.pdbqt → .sdf` 与仅清除 `SDF V2000` 第 `48–51` 列价态标记三种输入下的 `GNINA 1.3.3 --score_only` [10] 离群率（`|ΔCNNscore| > 0.05`）、前 50 / 100 名 `Jaccard` 重合度与真阳性命中数。配体与受体自动清理测试涵盖 `MolScrub 0.3.2`（`10` 种批准皮质类固醇及手性季铵盐）、`ChEMBL Structure Pipeline` [53]、`PDBFixer 1.12.0` [54]（`7` 处 `VAL → ILE` 突变与环肽）、`PDB2PQR 3.8.0` / `PROPKA 3.5.1` [55,56] 与 `ACPYPE` [57]。泛素（`1UBQ`）动力学在 `5,899` 个显式水分子中从同一最小化坐标与速度种子出发，分别使用 `ParmEd 4.3.1` [58] 合并单表拓扑与恢复 `ff19SB` 残基专属多表 `CMAP` 拓扑在 `GROMACS 2026.4` [27] 中运行 `10.0 ns`（`2 fs` 步长），对 `5–10 ns` 平衡段用圆均值统计逐残基主链 ψ 角偏移。

### 第二类实验：双阶段共折叠追踪、金属/血红素靶标、电荷自旋接口与自由能积分

在 `Boltz-2 2.2.1` [8] 开启 `--use_potentials` 条件下，对 `12` 对同条件湿实验测定对映体药物（`120` 次推理）与 `6` 个 FDA 共价抑制剂（`30` 次推理）同时提取第一阶段输出结构坐标与第二阶段亲和力模块重采样坐标，由有向四面体体积符号与 `CIP` 标签统计翻转率，并对比默认重采样与固定第一阶段坐标后的湿实验优/劣映体活性方向一致率。金属与血红素实验在 `11` 个复合物上核查亲和力配对掩码并平移辅因子 `20 Å` 对比 `22` 个输出头数值，另在 `PDB 3NXU` 上对比保留与遗漏血红素（`HEM`）时的抑制剂结合坐标、`PoseBusters dock` 通过率与预测亲和力。接口物理环境实验在 `50` 种生理 pH 7.4 药物上测试 `FairChem UMA` [59] 默认 `ASE` 接口的形式电荷与奇偶电子合法率，在 `24` 种生理电离药物（各含一对 `ETKDGv3` 构象）上用 `tblite 0.8.0`（`GFN2-xTB` [41]）对比真实净电荷与 `Q = 0` 的总能、构象相对能量排序与核梯度偏差；自由能实验核查 `Kartograf` [60] / `Lomap` 跨手性配对及 `alchemlyb 2.5.0` `TI.fit()` 三阶段耦合状态列排序。

### 第三类实验：状态隔离、批次与多线程确定性、`parmchk2` 二进制取证与 HMR 动力学

连续样本状态隔离测试对比全新实例化与循环复用计算器/解析器（涵盖 `AIMNet2ASE`、`spyrmsd`、`ProteinMPNN`、`BioPython` [61]、`fpocket` [62] 与 `alchemlyb`）在多分子、对称多聚体与多模型 NMR 结构上的输出差异。批次顺序测试在固定随机种子下对比单分子独立运行与 `6` 药物同目录批处理的三维配体 RMSD，并在 `RoseTTAFold-3` [63] 上测试正反输入顺序。`Uni-Dock 1.2.0` [9] 测试在 `3HTB`（`7,168` 对重复姿势）与全部 `8` 个 `LIT-PCBA` 靶标上对比默认 `OMP_NUM_THREADS = 6` 与 `OMP_NUM_THREADS = 1`（配 SHA-256 排序清单与单卡 `4× NVIDIA MPS`）。`AmberTools`（`24.8` 与 `26.0.0` [44]）`parmchk2` 取证结合 `parmchk2.c` 源码核查、ELF 反汇编，以及在 `Linux x86_64`（`glibc 2.35`）下对栈数组 `lowerstr[5]` 设 `gdb` 硬件写断点，跨 `64` 轮 `ASLR` 追踪 `_dl_runtime_resolve_xsavec` 保存 `xmm4`（`"early_init\0strnl"`）的栈地址模 64 分布，并扫描 `.bss` 段 `gaff_set` 在附带 `-p` 参数时的分支引用。`GROMACS 2026.4` 启动温度实验在 `154,599` 原子显式水合 `PKM2` 二聚体（`5X1V`）与真阳性配体 `p027`（`5.02 ns`）及 `p043`（`2.52 ns`）上对比内置 `mass-repartition-factor = 3 + gen-vel = yes` 与离线改拓扑氢质量后 `300 K` 赋初速并锁 `-notunepme` 两条路线，经 `gmx trjconv -pbc nojump` 消除跨盒跳变后统计天然重原子接触保留率。

### 第四类实验：数值边界核查、480 点预注册动态范围盲测与跨五款显卡复核

数值边界核查涵盖 `spyrmsd` `qcp_rmsd` 刚体旋转 `NaN` 触发率、三斜晶胞最小镜像距离 [64,65] 及 `pymbar 4.0.3` [46] 协方差、`bar()` 零点判据与 `+inf` 响应。显式水合动态范围盲测选取与前期无交集的 `6` 个批准药物加不同水壳构建 `47–2,199` 原子的 `48` 个几何体，在 `MACE-MP-0`、`MACE-OFF23`、`MACE-OMOL-0 0.3.18` [11] 与 `AIMNet2 0.2.6` [28] 共 `10` 种精度读出模式（`480` 个主评估点）及 `TorchANI 2.17.0` [48] 水合呋塞米体系上测试。运行 GPU 前由各元素自由原子基准能 $\bar{E}_0$ 与化学容差 $\epsilon_{\text{chem}} = 1.0\text{ kcal/mol}$ 计算最大安全原子数上限：

$$
N_{\text{crit}}(p, \bar{E}_0, \epsilon_{\text{chem}}) \approx \frac{2^{b_p}\,\epsilon_{\text{chem}}}{\bar{E}_0}
$$

锁定预测 SHA-256 后以全模型 `FP64` 总能为真值（`|ΔE| > 1.0 kcal/mol` 记为超标），分别测定纯末端舍入、内层 `FP32` 配原始未窄化 `FP64-E0` 拆分读出与内层 `BF16` 全前向误差。跨硬件复核在 `Tesla T4`（`sm_75`）、`A100-SXM4-40GB`（`sm_80`）、`NVIDIA L4`（`sm_89`）、`Blackwell RTX PRO 5000`（`72 GB`）与 `Blackwell RTX PRO 6000`（`98 GB`，`sm_120`）上执行，涵盖 48 点水合盲测、`PyTorch 2.11 / 2.14.1` [66] 单/双槽分组求和边界掩码测试、`OpenMM 8.4` 三精度 `NVE` 能量漂移与吞吐、`GPU4PySCF 1.9.4` 默认流与非阻塞流核梯度，以及 `Boltz-2` 在 `15` 个多链复合物（含 `PDB 1AHW`）、双种子（`12011`、`12012`）与四种精度下的 `255` 次推理（`765` 个样本）。

### 第五类与第六类实验：评估指标审计、公开基准核查、版本追踪与蒙特卡洛情景估算

评估指标与基准核查包括：`PoseCheck`、`DockQ v2 2.1.3`、`ODDT 0.8`、`Smina`、`DeepChem` `bedroc_score` 与 `alchemlyb` 收敛诊断的公式核对与刚体旋转不变性测试；`PoseBusters 0.7.0 / 0.7.1` [23] 在 `mol`、`dock` 与 `redock` 模式下的对映体拦截率；`20` 对错配抗体–抗原假诱饵在 `ipTM >= 0.70` 与修复 `160` 行索引错位后的 `ipSAE >= 0.60` [50] 下的误放行率；`8` 对临床激酶耐药突变在三套共折叠引擎（`120` 个主姿势）上的预测与实测 $\text{IC}_{50}$ 排序及 `< 2.2 Å` 侧链碰撞核查；`LIT-PCBA` 全库 `2,808,770` 行同靶标矛盾标签扫描（补充前人冗余审计 [67,68]）；`CycPeptMPDB-4D` [69,70] `5,160` 条 `HELM` 化学图与三维连接/手性核对；`OpenFE IndustryBenchmarks2024` 凝血酶轻链倒序与 `2ZFF` 修正拓扑在 `36,554` 原子显式水体系中的 `500 ps` 动力学对比；以及 `TDC` [51] `8` 个数据集的单母核重叠对照。第六类通过比对 PyPI / Conda 最新正式版与上游 Git `HEAD` 定位发行滞后项，经 GitHub Code Search API 检索 8 类常用写法并剔除官方与 Fork 仓库后按 `owner/repo` 去重（`268` 个独立仓库，Wilson 95% 置信区间）。早期研发损耗蒙特卡洛情景模型（种子 `20261230`，每类 `50,000` 次抽样）参照早期药物发现阶段架构 [6,7]，耦合实测错配率 Beta 分布、公开代码暴露率与公开供应商单价下限三角分布，输出中位数、90% 区间与二维敏感性矩阵。

### 六项运行前校验（`G1–G6`）、五步串联 `PKM2` 筛选与多药物修复消融

`aidd-integrity` 工具包实现与 `C1–C6` 一一对应的 `G1–G6` 自动化校验及 `--live` 实装环境自检（单核 CPU 批量 `1–1,000` 分子计时）。五步串联实验在 `120` 个清洗后 `LIT-PCBA PKM2` 湿实验化合物（`40` 阳性、`80` 阴性，pH 7.4，全程盲化标签）上对比默认快跑、全保守慢跑与接入 `G1–G6` 快跑三条路线，完整记录每阶段全队列富集与相关性指标（`EF5/EF20`、`Top-24 Jaccard`、氢键保留数、立体违例数、`66` 对水簇能量 `Spearman ρ / Kendall τ / MAE` 及起始温度），并以 `NVML` 硬件能量计数器与高频功率轮询双轨计量显卡能耗（`169,989` 个采样点）。多药物修复消融在 `RTX PRO 6000` 上对 `25` 种 FDA 批准药物测定 `ProLIF 2.2.3` [32] 相互作用 `F1`、`PoseBusters 0.7.1 --mol` 镜像拦截率与修复耗时，并在 `45–2,415` 原子水合药物簇（`32` 对构象）上测定含 Hartree 自能神经势的 `BF16`、原生 `FP32` 与 `Inner-FP32 + FP64-SAE` 拆分读出误差。三维分子结构插图经 Kabsch 刚体对齐受体骨架后，在统一正交相机矩阵下使用 Mol\* 无光照轮廓与环境光遮蔽着色器渲染。

---

## 数据与代码可用性

所有实验均基于公开蛋白质结构数据库（RCSB PDB）、已批准药物公开结构与公开生物活性基准（`LIT-PCBA`、`CycPeptMPDB-4D`、`Therapeutics Data Commons`、`OpenFE IndustryBenchmarks2024`）开展。开源跨接口校验与环境自检工具包 `aidd-integrity`、包含全部 **83 款被测软件清单与原始文献引用的补充材料总表**（`manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md` 及机器可读 `Supplementary Data 0 / 1 / 2` CSV、`registry/master_silent_failures_registry.json`）、原始实验记录与跨硬件构件 SHA-256 校验清单及一键复现脚本均在代码仓库（https://github.com/isoplex-labs/aidd-integrity）公开；针对上游软件包的最小复现脚本与修复建议按负责任披露流程同步提交。

---

## 主图图注（图 1–图 6，符合 *Nature Computational Science* 正文 ≤ 6 个主展示项规范）

- **图 1 ｜ 早期 AI 药物设计多软件串联流程与 6 大类别 × 19 种具体错误模式双维度静默失效层级图谱。** **a**，按五个功能层事前纳入的 83 款开源软件、结构评估工具与公开基准在四阶段串联工作流及横切支撑层中的分布、静默错误的四类成因与 89 项参考基线/阴性对照。**b**，基于 438 处独立代码/接口静默失效根因绘制的二级层级图谱：左侧为 6 大一级类别（同时标注独立缺陷位点数、严重级项数及波及被测组件比例 `款 / 83`），中部经流向带展开为 19 种具体错误模式（`1.1–6.2`）与代表性实测现象，右侧给出独立位点与严重级堆叠条形图、各子模式波及组件款数，以及一一对应的六项运行前校验（`G1–G6`）与参考基线。
- **图 2 ｜ 第一类错误模式：大环断链结构现场、`12×6` 跨工具转换盲测与重打分及动力学传导。** **a**，抗结核药利福平（`PDB 3HTB`）在保留闭环约束（键长 `1.38 Å`）与有损 `.pdbqt` 拆环交接（断口 `18.9 Å` 成为开链分子却排第 1 名）下的三维结合结构对比。**b**，`25` 个未见复杂配体跨 `12` 条常用流转路径、`6` 项化学属性的 `300` 次预注册盲测保留率。**c**，`8` 个 `LIT-PCBA` 湿实验靶标（`n = 6,194`）上清除 `OpenBabel .sdf` 第 `48–51` 列非标准价态标记或采用 `Meeko` 模板还原恢复 `GNINA` 重打分排序与真活性分子命中数。**d**，泛素（`1UBQ`）`10.0 ns` 显式水动力学中，`ParmEd` 合并 `ff19SB CMAP` 表引发的 `Gly10` 主链二面角 `119.4°` 翻转及折叠核心 β-发夹三维主链叠合。
- **图 3 ｜ 第二类与第五类代表现场：`3NXU` 漏血红素落入空腔、双阶段手性翻回、耐药突变倒挂与假诱饵校准。** **a**，诱导型一氧化氮合酶 `3NXU` 保留血红素正常结合与遗漏血红素（辅因子直接配对权重为零）后抑制剂下移 `4.4 Å` 填入缺失血红素空腔、`5/5` 通过几何检查并获 `2.97` 倍虚高亲和力的三维对比。**b**，`Boltz-2` 第一阶段开启势引导生成正确手性（`120/120`）、第二阶段算亲和力重采样导致 `60.0%` 翻回镜像，以及固定第一阶段构型后湿实验对映体活性排序准确率由 `41.7%` 升至 `75.0%`（右侧附 `PoseBusters 0.7.1` 有参考 `redock` 与无参考 `mol` 模式 `0/21` 拦截率对比）。**c**，`8` 对临床激酶耐药突变在零侧链硬碰撞（`0/120`）下的预测药效排序与湿实验耐药倍数对比。**d**，`20` 对交叉错配抗体–抗原假诱饵在全局 `ipTM` 与修正行错位后的局部接触 `ipSAE` 下的误放行率与剔除率。
- **图 4 ｜ 第三类错误模式：索磷布韦批次排队跳偏现场、八靶标多线程重排、栈内存碰撞机理与 `618 K` 启动热冲击。** **a**，抗病毒药索磷布韦在同命令同种子下仅因同批次排列位置由首位调至第 3 位即在同一口袋内跳偏 `10.4 Å` 的三维叠合与同批 6 药位移谱。**b**，`8` 个湿实验靶标在 `Uni-Dock` 默认 6 线程下的前 25 名跨运行重排与设置单线程配 `4× NVIDIA MPS` 后的 `100%` 复现（提速 `2.66` 倍）。**c**，`parmchk2 -s gaff2` 未清空栈数组与动态链接器残留字符在 `ASLR` 模 64 对齐下精确以 `1/4` 概率拼接为 `"gaff2_init"` 退回 `GAFF1` 的机理、`AIMNet2ASE` 对象电荷残留与 `GPU4PySCF` 非阻塞流梯度失真。**d**，`GROMACS` 内置 `HMR + gen-vel` 起始升至 `618 K` 与离线改氢质量后 `300 K` 启动在 `PKM2` 显式水动力学中的天然接触保留率对比。
- **图 5 ｜ 第四类错误模式：`1AHW` 抗体 `FP8` 滑脱现场、480 点水合盲测相图、`1.44 kcal/mol` 浮点离散台阶与四代显卡校准。** **a**，组织因子–抗体复合物 `1AHW` 在 `FP32` 准确结合天然表位（`64/73` 接触，`DockQ = 0.81`）与 `FP8` 整体滑脱 `64.3 Å`（`0/73` 接触、自评 `pLDDT = 85.6`，全集中位数仅差 `0.012`）的三维对比。**b**，`6` 个未见药物跨水壳构成的 `480` 个预注册盲测点总能误差相图，对比 `0.5 ULP` 理论下界、内层 `BF16` 越界区及“内层 `>= FP32` + 原始 `FP64` 基准能拆分累加”零超标区。**c**，约 `960` 原子显式水合簇 `NVE` 模拟在纯 `FP32` 下的 `1.4413 kcal/mol` 离散台阶与 `FP64` 拆分读出（快 `23.62` 倍）平滑轨迹（附编译器分组求和漏边界致能量偏移而受力误差为零注记）。**d**，四代不同双精度硬件配比显卡上 `OpenMM` 三精度吞吐速度—能量漂移权衡。
- **图 6 ｜ 公开代码暴露率、基准核查、六项亚毫秒校验（`G1–G6`）恢复效果、多药物消融与五步串联验证。** **a**，`268` 个独立公开 GitHub 仓库在 8 类常用调用方式上的未附加校验默认暴露率（95% Wilson 区间）。**b**，四大公开评测基准核查（`OpenFE` 凝血酶轻链倒序在 `500 ps` 显式水动力学中引起 `CYS L1` `4.95 Å` `Cα` 位移、`LIT-PCBA` 同分子矛盾标签、`CycPeptMPDB-4D` 位置异构错接与 `TDC` 阴性对照）。**c**，接入 `G1–G6`（`0.756 ms/分子`）后 10 项核心任务的计算保真率与湿实验活性排序准确率回升及速度倍率。**d**，`25` 种 FDA 批准药物跨工具身份保留、`ProLIF` 相互作用 `F1` 与 `PoseBusters` 镜像拦截消融，以及 `24` 种生理电离药物 `GFN2-xTB` 构象排序保真与 `RTX PRO 6000` 水合簇自能拆分恢复。**e**，同队列 `120` 个 `PKM2` 湿实验分子五步串联筛选的保留真活性药曲线、分阶段全队列富集/能量序相关性（`S1 EF20 1.38→1.88`，`S4 ρ 0.287→1.000`）及总耗时与显卡能耗对比。**f**，多链 `FP8` 双种子回放中无参考内部指标的严重界面偏离检出率与正常样本误报率权衡（检出 `11/11` 严重偏离至少伴随 `43.6%` 误报）。

---

## 参考文献

### 正文主参考文献（Main-text References，共 50 篇，正式同行评议期刊论文占 80%）

1. Miller, G. A scientist's nightmare: software problem leads to five retractions. *Science* **314**, 1856–1857 (2006). https://doi.org/10.1126/science.314.5807.1856
2. Eklund, A., Nichols, T. E. & Knutsson, H. Cluster failure: why fMRI inferences for spatial extent have inflated false-positive rates. *Proc. Natl Acad. Sci. USA* **113**, 7900–7905 (2016). https://doi.org/10.1073/pnas.1602413113
3. Bhandari Neupane, J. et al. Characterization of leptazolines A–D, polar oxazolines from the cyanobacterium *Leptolyngbya* sp., reveals a glitch with the "Willoughby–Hoye" scripts for calculating NMR chemical shifts. *Org. Lett.* **21**, 8449–8453 (2019). https://doi.org/10.1021/acs.orglett.9b03216
4. Kapoor, S. & Narayanan, A. Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* **4**, 100804 (2023). https://doi.org/10.1016/j.patter.2023.100804
5. Editorial. Reproducibility in the era of large language models. *Nat. Comput. Sci.* **6**, 907 (2026). https://doi.org/10.1038/s43588-026-01061-2
6. Paul, S. M. et al. How to improve R&D productivity: the pharmaceutical industry's grand challenge. *Nat. Rev. Drug Discov.* **9**, 203–214 (2010). https://doi.org/10.1038/nrd3078
7. Schneider, P. et al. Rethinking drug design in the artificial intelligence era. *Nat. Rev. Drug Discov.* **19**, 353–364 (2020). https://doi.org/10.1038/s41573-019-0050-3
8. Passaro, S. et al. Boltz-2: towards accurate and efficient binding affinity prediction. Preprint at *bioRxiv* https://doi.org/10.1101/2025.06.14.659707 (2025).
9. Yu, Y. et al. Uni-Dock: GPU-accelerated docking enables ultralarge virtual screening. *J. Chem. Theory Comput.* **19**, 3336–3345 (2023). https://doi.org/10.1021/acs.jctc.2c01145
10. McNutt, A. T. et al. GNINA 1.0: molecular docking with deep learning. *J. Cheminform.* **13**, 43 (2021). https://doi.org/10.1186/s13321-021-00522-2
11. Kovács, D. P. et al. MACE-OFF: short-range transferable machine learning force fields for organic molecules. *J. Am. Chem. Soc.* **147**, 17598–17611 (2025). https://doi.org/10.1021/jacs.5c00479
12. Boothroyd, S. et al. Development and benchmarking of Open Force Field 2.0.0: the Sage small molecule force field. *J. Chem. Theory Comput.* **19**, 3251–3275 (2023). https://doi.org/10.1021/acs.jctc.3c00039
13. Tran-Nguyen, V.-K., Jacquemard, C. & Rognan, D. LIT-PCBA: an unbiased data set for machine learning and virtual screening. *J. Chem. Inf. Model.* **60**, 4263–4273 (2020). https://doi.org/10.1021/acs.jcim.0c00155
14. Baumann, H. M. et al. Large-scale collaborative assessment of binding free energy calculations for drug discovery using OpenFE. *J. Chem. Inf. Model.* **66**, 6429–6452 (2026). https://doi.org/10.1021/acs.jcim.6c00089
15. Shuai, R. et al. Accelerating open-source biomolecular models with Claude. Preprint at *bioRxiv* https://doi.org/10.64898/2026.11.29.770035 (2026).
16. Soulas, O. G., Slocombe, L., Smith, G. E. H. & Scanlon, D. O. TurboMACE: fast and memory-efficient inference for MACE interatomic potentials. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2612.15932 (2026).
17. Eastman, P. et al. OpenMM 8: molecular dynamics simulation with machine learning potentials. *J. Phys. Chem. B* **128**, 109–116 (2024). https://doi.org/10.1021/acs.jpcb.3c06662
18. Durant, G., Boyles, F., Birchall, K. & Deane, C. M. The future of machine learning for small-molecule drug discovery will be driven by data. *Nat. Comput. Sci.* **4**, 735–743 (2024). https://doi.org/10.1038/s43588-024-00699-0
19. Fourches, D., Muratov, E. & Tropsha, A. Trust, but verify: on the importance of chemical structure curation in cheminformatics and QSAR modeling research. *J. Chem. Inf. Model.* **50**, 1189–1204 (2010). https://doi.org/10.1021/ci100176x
20. Škrinjar, P. et al. Evaluating generalization in protein–ligand cofolding methods. *Nat. Struct. Mol. Biol.* **33**, 782–794 (2026). https://doi.org/10.1038/s41594-026-01797-5
21. Ma, G. & Cao, H. Median-safe is not sample-safe: target- and model-specific precision allocation for co-folding. Preprint at *bioRxiv* https://doi.org/10.64898/2026.12.19.775417 (2026).
22. Li, M., Li, D., Liu, J. & Cheung, S.-C. Demystifying the silence of correctness bugs in PyTorch compiler. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2604.08720 (2026).
23. Buttenschoen, M., Morris, G. M. & Deane, C. M. PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences. *Chem. Sci.* **15**, 3130–3139 (2024). https://doi.org/10.1039/D3SC04185A
24. Xu, S. et al. Benchmarking all-atom biomolecular structure prediction with FoldBench. *Nat. Commun.* **17**, 442 (2026).
25. Sun, Q. et al. Recent developments in the PySCF program package. *J. Chem. Phys.* **153**, 024109 (2020). https://doi.org/10.1063/5.0006074
26. Tribello, G. A., Bonomi, M., Branduardi, D., Camilloni, C. & Bussi, G. PLUMED 2: new feathers for an old bird. *Comput. Phys. Commun.* **185**, 604–613 (2014). https://doi.org/10.1016/j.cpc.2013.09.018
27. Abraham, M. J. et al. GROMACS: high performance molecular simulations through multi-level parallelism from laptops to supercomputers. *SoftwareX* **1–2**, 19–25 (2015). https://doi.org/10.1016/j.softx.2015.06.001
28. Anstine, D. M., Zubatyuk, R. & Isayev, O. AIMNet2: a neural network potential to meet your neutral, charged, organic, and elemental-organic needs. *Chem. Sci.* **16**, 10228–10244 (2025). https://doi.org/10.1039/D4SC08572H
29. Ropp, P. J., Kaminsky, J. C., Yablonski, S. & Durrant, J. D. Dimorphite-DL: an open-source program for enumerating the ionization states of drug-like small molecules. *J. Cheminform.* **11**, 14 (2019). https://doi.org/10.1186/s13321-019-0336-9
30. Eberhardt, J., Santos-Martins, D., Tillack, A. F. & Forli, S. AutoDock Vina 1.2.0: new docking methods, expanded force field, and Python bindings. *J. Chem. Inf. Model.* **61**, 3891–3898 (2021). https://doi.org/10.1021/acs.jcim.1c00203
31. O'Boyle, N. M. et al. Open Babel: an open chemical toolbox. *J. Cheminform.* **3**, 33 (2011). https://doi.org/10.1186/1758-2946-3-33
32. Bouysset, C. & Fiorucci, S. ProLIF: a library to encode molecular interactions as fingerprints. *J. Cheminform.* **13**, 72 (2021). https://doi.org/10.1186/s13321-021-00548-6
33. Dauparas, J. et al. Atomic context-conditioned protein sequence design using LigandMPNN. *Nat. Methods* **22**, 717–723 (2025). https://doi.org/10.1038/s41592-025-02626-1
34. Hjorth Larsen, A. et al. The atomic simulation environment—a Python library for working with atoms. *J. Phys. Condens. Matter* **29**, 273002 (2017). https://doi.org/10.1088/1361-648X/aa680e
35. Kunzmann, P. & Hamacher, K. Biotite: a unifying open source computational biology framework in Python. *BMC Bioinformatics* **19**, 346 (2018). https://doi.org/10.1186/s12859-018-2367-z
36. Miletić, V. et al. Force fields and simulation engines: lessons learned from porting Amber ff14SB and ff19SB to GROMACS. *J. Chem. Theory Comput.* **22**, 11142–11152 (2026). https://doi.org/10.1021/acs.jctc.6c01592
37. Heid, E. et al. Chemprop: a machine learning package for chemical property prediction. *J. Chem. Inf. Model.* **64**, 9–17 (2024). https://doi.org/10.1021/acs.jcim.3c01250
38. Wu, Z. et al. MoleculeNet: a benchmark for molecular machine learning. *Chem. Sci.* **9**, 513–530 (2018). https://doi.org/10.1039/C7SC02664A
39. Wang, D. et al. All-atom biomolecular foundation models learn biological handedness, not 3D chirality. Preprint at *bioRxiv* https://doi.org/10.64898/2026.12.14.773885 (2026).
40. Wan, S., Zhang, X., Xue, X. & Coveney, P. V. On the reliability of AI methods in drug discovery: evaluation of Boltz-2 for structure and binding affinity prediction. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2603.05532 (2026).
41. Bannwarth, C., Ehlert, S. & Grimme, S. GFN2-xTB—an accurate and broadly parametrized self-consistent tight-binding quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. *J. Chem. Theory Comput.* **15**, 1652–1671 (2019). https://doi.org/10.1021/acs.jctc.8b01176
42. Dauparas, J. et al. Robust deep learning–based protein sequence design using ProteinMPNN. *Science* **378**, 49–56 (2022). https://doi.org/10.1126/science.add2187
43. Meli, R. & Biggin, P. C. spyrmsd: symmetry-corrected RMSD calculations in Python. *J. Cheminform.* **12**, 49 (2020). https://doi.org/10.1186/s13321-020-00455-2
44. Case, D. A. et al. AmberTools. *J. Chem. Inf. Model.* **63**, 6183–6191 (2023). https://doi.org/10.1021/acs.jcim.3c01153
45. Salomon-Ferrer, R., Götz, A. W., Poole, D., Le Grand, S. & Walker, R. C. Routine microsecond molecular dynamics simulations with AMBER on GPUs. 2. Explicit solvent particle mesh Ewald. *J. Chem. Theory Comput.* **9**, 3878–3888 (2013). https://doi.org/10.1021/ct400314y
46. Shirts, M. R. & Chodera, J. D. Statistically optimal analysis of samples from multiple equilibrium states. *J. Chem. Phys.* **129**, 124105 (2008). https://doi.org/10.1063/1.2978177
47. Benoit, A. Speeding up MACE: low-precision tricks for equivariant force fields. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2510.23621 (2025).
48. Gao, X., Ramezanghorbani, F., Isayev, O., Smith, J. S. & Roitberg, A. E. TorchANI: a free and open source PyTorch-based deep learning implementation of the ANI neural network potentials. *J. Chem. Inf. Model.* **60**, 3408–3415 (2020). https://doi.org/10.1021/acs.jcim.0c00451
49. Pazienza, L. Same seed, different top prediction: cross-platform reproducibility of AlphaFold 3 inference on TPUs, GPUs, and CPUs. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2611.34462 (2026).
50. Dunbrack, R. L. Jr. Rēs ipSAE loquuntur: what's wrong with AlphaFold's ipTM score and how to fix it. Preprint at *bioRxiv* https://doi.org/10.1101/2025.02.10.637595 (2025).

### 方法专属参考文献（Methods-only References，按 Nature Portfolio 规范顺延编号，不计入正文引文配额；全量 83 款工具文献见补充表 S0 `[S1]–[S96]`）

51. Huang, K. et al. Artificial intelligence foundation for therapeutic science. *Nat. Chem. Biol.* **18**, 1033–1036 (2022). https://doi.org/10.1038/s41589-022-01131-2
52. Wojdyr, M. Gemmi: a library for structural biology. *J. Open Source Softw.* **7**, 4200 (2022). https://doi.org/10.21105/joss.04200
53. Bento, A. P. et al. An open source chemical structure curation pipeline using RDKit. *J. Cheminform.* **12**, 51 (2020). https://doi.org/10.1186/s13321-020-00456-1
54. Eastman, P. et al. OpenMM 7: rapid development of high performance algorithms for molecular dynamics. *PLoS Comput. Biol.* **13**, e1005659 (2017). https://doi.org/10.1371/journal.pcbi.1005659
55. Jurrus, E. et al. Improvements to the APBS biomolecular solvation software suite. *Protein Sci.* **27**, 112–128 (2018). https://doi.org/10.1002/pro.3280
56. Olsson, M. H. M., Søndergaard, C. R., Rostkowski, M. & Jensen, J. H. PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. *J. Chem. Theory Comput.* **7**, 525–537 (2011). https://doi.org/10.1021/ct100578z
57. Sousa da Silva, A. W. & Vranken, W. F. ACPYPE—AnteChamber PYthon Parser interfacE. *BMC Res. Notes* **5**, 367 (2012). https://doi.org/10.1186/1756-0500-5-367
58. Shirts, M. R. et al. Lessons learned from comparing molecular dynamics engines on the SAMPL5 dataset. *J. Comput.-Aided Mol. Des.* **31**, 147–161 (2017). https://doi.org/10.1007/s10822-016-9977-1
59. Wood, B. M. et al. UMA: a family of universal models for atoms. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2506.23971 (2025).
60. Ries, B. et al. Kartograf: geometrically accurate atom mapper for hybrid-topology relative free energy calculations. *J. Chem. Theory Comput.* **20**, 1862–1877 (2024). https://doi.org/10.1021/acs.jctc.3c01206
61. Cock, P. J. A. et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* **25**, 1422–1423 (2009). https://doi.org/10.1093/bioinformatics/btp163
62. Le Guilloux, V., Schmidtke, P. & Tuffery, P. Fpocket: an open source platform for ligand pocket detection. *BMC Bioinformatics* **10**, 168 (2009). https://doi.org/10.1186/1471-2105-10-168
63. Abramson, J. et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* **630**, 493–500 (2024). https://doi.org/10.1038/s41586-024-07487-w
64. Michaud-Agrawal, N., Denning, E. J., Woolf, T. B. & Beckstein, O. MDAnalysis: a toolkit for the analysis of molecular dynamics simulations. *J. Comput. Chem.* **32**, 2319–2327 (2011). https://doi.org/10.1002/jcc.21787
65. McGibbon, R. T. et al. MDTraj: a modern open library for the analysis of molecular dynamics trajectories. *Biophys. J.* **109**, 1528–1532 (2015). https://doi.org/10.1016/j.bpj.2015.08.015
66. Ansel, J. et al. PyTorch 2: faster machine learning through dynamic Python bytecode transformation and graph compilation. In *Proc. 29th ACM International Conference on Architectural Support for Programming Languages and Operating Systems (ASPLOS)* Vol. 2, 929–947 (ACM, 2024). https://doi.org/10.1145/3620665.3640366
67. Huang, A., Knight, I. S. & Naprienko, S. Data leakage and redundancy in the LIT-PCBA benchmark. Preprint at *arXiv* https://doi.org/10.48550/arXiv.2507.21404 (2025).
68. Truong, C.-M., Tetko, I. V., Ballester, P. J., Taboureau, O. & Tran-Nguyen, V.-K. Resplitting LIT-PCBA with MolSCISSOR: a memory-efficient, quasi-deterministic framework for reducing structural and physicochemical biases. Preprint at *bioRxiv* https://doi.org/10.64898/2026.11.26.769502 (2026).
69. Li, J. et al. CycPeptMPDB: a comprehensive database of membrane permeability of cyclic peptides. *J. Chem. Inf. Model.* **63**, 2240–2250 (2023). https://doi.org/10.1021/acs.jcim.2c01573
70. Liu, W., Pham, N. H., Verma, C. S., Lee, H. K. & Li, J. Multi-solvent conformational ensembles for predicting cyclic peptide permeability. *Sci. Data* **13**, 1675 (2026). https://doi.org/10.1038/s41597-026-07984-9

---

## 扩展数据（Extended Data，不占用正文 ≤ 6 个主展示项配额）

### 扩展数据表 1 ｜ 静默失效 6 大类别 × 19 种具体错误模式的双维度分布与 `G1–G6` 运行前校验对照表

| 一级类别（独立位点数 · 波及被测组件比例） | 二级具体错误模式（位点数 · 波及组件款数） | 代表性实测现象与定量后果 | 参考基线与一一对应运行前校验（`G1–G6`） |
| :--- | :--- | :--- | :--- |
| **第一类（`C1`）· 分子结构与力场参数在文件读写、预处理和转换中被改写**<br>（`156` 项位点，严重级 `64` 项；波及 **`60 / 83` 款，`72.3%`**） | **1.1** 格式列宽或非标准字段读错元素、电荷与成键（`106` 项 · `46` 款）<br>**1.2** 结构标准化与蛋白修补自动生成非天然异构体（`22` 项 · `8` 款）<br>**1.3** 力场参数与物理单位在跨软件转换时受损（`23` 项 · `14` 款）<br>**1.4** 同一手性分子换等价字符串写法改变特征与排名（`5` 项 · `6` 款） | 利福平大环在 `.pdbqt` 拆环后断成 `18.9 Å` 开链仍排第 1；`OpenBabel .sdf` 第 `48–51` 列非标标记致 8 靶标 `GNINA` 丢真活性药；`ASE`/`Biotite` 读 `.gro` 将 `Cl→C`、`Na→N`；`MolScrub` 改写 `10/10` 种皮质类固醇，`PDBFixer` 突变生成 `100%` 非天然别异亮氨酸；`ParmEd` 合并 `ff19SB CMAP` 致泛素 `Gly10` 翻 `119.4°`；`Chemprop` 等价 `SMILES` 推翻 `84%` 前 10 名单 | **基线**：`OpenFF Interchange`（`86/86` 零差）；`Meeko` 模板还原（`50/50`）。<br>**`G1` 校验**：核对进出重原子图同构、立体中心体积符号与闭环键长；清除 `.sdf` 第 `48–51` 列；输入前统一规范化 `SMILES`；保留多表 `CMAP` |
| **第二类（`C2`）· 结构生成与能量打分阶段的分子构象或物理环境不一致**<br>（`70` 项位点，严重级 `33` 项；波及 **`33 / 83` 款，`39.8%`**） | **2.1** 结构生成与亲和力打分使用不同的配体构象（`3` 项 · `2` 款）<br>**2.2** 接口传递分子时丢失净电荷、自旋、辅因子或周期维数（`58` 项 · `31` 款）<br>**2.3** 相对自由能计算手性配对错误或积分顺序打乱（`9` 项 · `3` 款） | `Boltz-2` 第一阶段开势引导 `0/120` 翻转，第二阶段算亲和力关约束致 `60.0%` 翻回镜像（对映体准确率 `41.7%`）；`11/11` 金属/血红素靶标直接配对权重为零，`3NXU` 漏血红素落入空腔 `4.4 Å` 获 `2.97` 倍虚高分；`UMA` 丢 `66.0%` 带电药净电荷，`GFN2-xTB` 丢电荷致 `37.5%` 构象翻榜；`alchemlyb TI` 字母序打乱三阶段积分错 `28.93 kcal/mol` | **基线**：`Boltz-2` 第一阶段物理势引导（`0/120` 对映体翻转）；`OpenFE` 电荷变化自动电中和（`10/10`）。<br>**`G2` 校验**：固定生成阶段已验证配体构象送入打分；求解前校验净电荷与电子奇偶关系、金属辅因子占位及热力学积分物理顺序 |
| **第三类（`C3`）· 并行运行、历史数据残留与模拟启动顺序导致结果不可复现**<br>（`66` 项位点，严重级 `29` 项；波及 **`41 / 83` 款，`49.4%`**） | **3.1** 连续处理多样本或多帧时混入前一个样本数据（`46` 项 · `33` 款）<br>**3.2** 多线程读取顺序不固定或同批次共用随机数流（`13` 项 · `15` 款）<br>**3.3** 局部变量未清空、异步流未同步或启动顺序写反（`7` 项 · `6` 款） | `AIMNet2ASE` 复用对象残留电荷污染后续 `38/38` 分子；`ProteinMPNN` 覆盖 `42.5%` 固定残基；`Uni-Dock` 6 线程重跑姿态仅 `5.0%` 一致、8 靶标前 25 名重排；索磷布韦换批次位置跳偏 `10.4 Å`；`parmchk2 -s gaff2` 精确以 `24.6%` 概率退回 `GAFF1`；`GROMACS` 内置 `HMR + gen-vel` 起始升至 `618 K` | **基线**：`AutoDock Vina`（`180/180` 跨核一致）；`GNINA` 重打分（`2,560/2,560` 复现）。<br>**`G3` 校验**：按分子规范哈希独立派生种子，禁用跨样本状态复用；`Uni-Dock` 设单线程配 `4×MPS`（快 `2.66` 倍）；离线改氢质量后再按 `300 K` 赋速并锁 `-notunepme` |
| **第四类（`C4`）· 低精度浮点数、底层编译器与数值边界引发的精度失真**<br>（`65` 项位点，严重级 `24` 项；波及 **`36 / 83` 款，`43.4%`**） | **4.1** 几何叠合、周期边界与自由能函数在边界数值下算错（`59` 项 · `30` 款）<br>**4.2** 体系总能量基数过大，超出单精度浮点有效位数（`3` 项 · `3` 款）<br>**4.3** 图编译器合并步骤算错总能且导数为零绕过力检查（`2` 项 · `4` 款）<br>**4.4** `FP8` 中位数正常但个别复合物严重偏离且跨显卡异（`1` 项 · `3` 款） | `pymbar` 含单帧 `+inf` 返回 `0.000 ± 0.000`；`300` 水分子簇总能超千万致 `MACE FP32` 呈 `1.44 kcal/mol` 离散台阶（`TorchANI 2` 达 `4.90 kcal/mol`）；`PyTorch Inductor` 分组求和漏边界掩码致能量偏移而受力误差恰为 `0.0`；`Boltz-2 FP8` 中位 `DockQ` 仅差 `0.012` 但 `1AHW` 抗体滑脱 `64.3 Å`（`pLDDT = 85.6`） | **基线**：`PySCF` CPU 解析梯度（`10/10`）；`AIMNet2` 末端 `FP64` 累加；`OpenMM` 混合精度。<br>**`G4` 校验**：按 $N_{\text{crit}}$ 公式预判动态范围，保持内层网络 `>= FP32` 并在末端以 `FP64` 拆分累加原子基准能（快 `23.62` 倍）；多链关键表位禁用无锚定 `FP8` |
| **第五类（`C5`）· 质量评估指标自身算错与公开评测基准存在数据错误**<br>（`28` 项位点，严重级 `10` 项；波及 **`18 / 83` 款，`21.7%`**） | **5.1** 评估指标写错公式，甚至旋转分子改变合格结论（`3` 项 · `3` 款）<br>**5.2** 无参考检查漏检手性或打分函数截断/保底分给虚假合格（`15` 项 · `15` 款）<br>**5.3** 高自评置信度掩盖错结合，公开基准含倒序受体与矛盾标签（`10` 项 · `6` 款） | `PoseCheck` 三维 RMSD 误除以 `3N` 缩小 $\sqrt{3}$ 倍；`PoseBusters` 平面性漏取绝对值致旋转改变结论；无参考 `mol` 模式 `100%` 放行镜像对映体；`60.0%` 错配抗体假诱饵过 `ipTM >= 0.70`；`OpenFE` 凝血酶轻链倒序致 `CYS L1` 位移 `4.95 Å`；`LIT-PCBA` 含 `92` 个同靶标矛盾标签分子 | **基线**：`PoseBusters` 有参考 `redock`（`100%` 拦错手性）；`TDC` 8 个数据集无系统性母核泄漏。<br>**`G5` 校验**：无参考检查串联输入 `SMILES` 手性（含手性磷与双键）核对；采用旋转不变度量与修正行对齐后的 `ipSAE`；评测前清洗基准矛盾标签与倒序拓扑 |
| **第六类（`C6`）· 软件依赖版本锁死、正式发行版滞后与版本升级引入退化**<br>（`53` 项版本记录，严重级 `11` 项；波及 **`27 / 83` 款，`32.5%`**） | **6.1** 上游已修但下游锁定旧依赖或正式发行版滞后（`14` 项 · `10` 款）<br>**6.2** 版本升级丢失精度保护或公开缺陷长期未合入（`39` 项 · `21` 款） | `PyTorch 2.14.1` 已修分组求和漏掩码，但实装容器仍锁定 `2.8–2.11` 持续触发；`BoltzGen 0.3.2`、`ASE 3.30.0`、`pymbar 4.0.3` 等 `14` 项正式版落后于 Git `HEAD`；`TorchANI 2.x` 自能层退回 `FP32`；`39` 项公开缺陷长期未合入 | **`G6` 实装环境校验**：在容器构建与任务启动前运行实装环境探针（`aidd-integrity benchmark --live`），直接核验当前锁定依赖组合的真实算子与接口行为，避免仅凭版本号假设缺陷已消除 |

---

### 扩展数据表 2 ｜ 同队列 120 个 `PKM2` 湿实验化合物五步串联流程的分阶段全队列指标、违例统计与能耗对比

| 阶段与输入规模 | 默认快跑方案（未附加跨接口校验） | 全保守慢跑方案（单线程、全步引导、全 `FP64`） | 接入 `G1–G6` 校验的快跑方案 | 分阶段速度与节能（`G1–G6` vs 全保守） |
| :--- | :--- | :--- | :--- | :--- |
| **S1 · `Uni-Dock` 初筛**<br>（`3 × 120` 化合物，含 `40` 真活性药） | `91/120`（`75.8%`）跨运行姿态违例；`EF5 = 2.50`，`EF20 = 1.38`，前 24 名跨运行 `Jaccard = 0.778`（`11/24` 真活性药）；耗时 `64.3 s` | `0/120` 违例；`EF5 = 3.00`，`EF20 = 1.88`，前 24 名 `Jaccard = 1.000`（`15/24` 真活性药）；耗时 `63.1 s`（`1.36 Wh`） | **`0/120` 违例**；`EF5 = 3.00`，**`EF20 = 1.88`**，前 24 名 **`Jaccard = 1.000`**（`15/24` 真活性药）；耗时 `21.1 s`（`0.51 Wh`） | 快 **`2.99×`** · 节能 **`62.3%`** |
| **S2 · `GNINA + ProLIF` 重打分**<br>（`120` 分子晋级前 `24` 名） | 无键 `.pdb` 触发 `120/120` 成键改写、丢 `52` 个电荷、丢 `18/98` 氢键；与基准前 24 名 `Jaccard = 0.455`，保留 **`8/24`** 真活性药 | `0/120` 违例，保留全部 `98/98` 氢键，晋级 **`13/24`** 真活性药；耗时 `13.3 s`（`0.30 Wh`） | **`0/120` 违例**，`Meeko` 模板还原保留 **`98/98`** 氢键，晋级 **`13/24`** 真活性药；耗时 `13.1 s`（`0.28 Wh`） | 快 `1.01×` · 节能 `4.0%` |
| **S3 · `Boltz-2` 共折叠与亲和力**<br>（`24` 分子晋级前 `12` 名） | `10/24` 构型/交接违例（`5` 例错手性通过 `PoseBusters dock`，含阴性分子 `p087` `R→S`）；晋级 **`4/12`** 真活性药；耗时 `1,436.5 s` | `0/24` 违例（全程开启势引导并固定阶段一构型），晋级 **`8/12`** 真活性药；耗时 `6,866.1 s`（`501.54 Wh`） | **`0/24` 违例**（仅对检出异常的 `6` 例重算引导并固定构型），晋级 **`7/12`** 真活性药；耗时 `2,048.3 s`（`155.60 Wh`） | 快 **`3.35×`** · 节能 **`69.0%`** |
| **S4 · `MACE-OMOL-0` 水合簇打分**<br>（`12` 分子 `300` 水球，`66` 对配对排序） | 原生 `FP32` + 丢 `4` 例电荷：相互作用能 `MAE = 30.32 kcal/mol`，`66` 对能量序 **`Spearman ρ = 0.287`**（`21` 对倒置）；晋级 **`1/6`** 真活性药 | 全 `FP64` 基准：`0` 违例，`Spearman ρ = 1.000`（`0` 倒置）；晋级 **`4/6`** 真活性药；耗时 `65.8 s`（`2.63 Wh`） | **`0` 违例**（内层 `FP32` + `FP64` 基准能拆分 + 电荷守恒）：**`MAE = 0.00074 kcal/mol`**，**`Spearman ρ = 1.000`**（`0` 倒置）；晋级 **`3/6`** 真活性药；耗时 `29.2 s`（`1.09 Wh`） | 快 **`2.26×`** · 节能 **`58.4%`** |
| **S5 · `GROMACS 2026.4` 显式水 MD**<br>（`6 × 200 ps` 终选稳定性核验） | 内置 `HMR + gen-vel` 起始温度 **`617.5 K`**，`4/6` 副本网格分裂（`6/6` 违例，`p087` 镜像体存活 `100/100` 帧）；终选 `1/6` 真活性药 | `0/6` 违例，起始温度 `300.5 K`，`6/6` 网格固定；终选 `4/6` 真活性药（正构口袋内 `3/6`）；耗时 `1,891.3 s`（`54.48 Wh`） | **`0/6` 违例**，离线改质量后起始 **`300.2 K`**，`6/6` 网格固定；终选 `3/6` 真活性药（正构口袋内 `2/6`）；耗时 `759.6 s`（`33.72 Wh`） | 快 **`2.49×`** · 节能 **`38.1%`** |
| **五步端到端累计汇总** | 累计 **`231` 次**静默违例；总耗时 `38.7 分钟`（`150.2 Wh`） | 累计 **`0` 次**静默违例；总耗时 `148.3 分钟`（`560.3 Wh`） | 累计 **`0` 次**静默违例；总耗时 **`47.9 分钟`**（**`191.2 Wh`**） | 总提速 **`3.10×`** · 总节能 **`65.87%`** |

---

### 扩展数据图 1–2

![扩展数据图 1 ｜ 早期单靶标经费影响粗略情景估算、六大类别归因瀑布、RTX PRO 6000 水合缩放与单核 CPU 校验耗时](figures/atlas_ncs/out/ed_fig1_cost_and_overhead.png)

- **扩展数据图 1 ｜ 早期单靶标经费影响粗略情景估算、六大类别（`C1–C6`）归因与单核 CPU 校验耗时缩放。** **a**，参照早期药物发现阶段转化框架并取公开采购与外包合成单价下限的 `50,000` 次蒙特卡洛早期单靶标经费影响粗略情景分布（上）及定制合成批次规模 × 静默错配率二维敏感性矩阵（下）。**b**，按 `C1–C6` 六大类别拆解的分项情景归因及逐级接入 `G1–G6` 自动化校验后的候选列表交接污染消减瀑布。**c**，`NVIDIA RTX PRO 6000 Blackwell` 上 `45–2,415` 原子显式水合药物簇在 `BF16`、原生 `FP32` 与 `Inner-FP32 + FP64` 自能拆分下的总能误差缩放曲线（内嵌 `24` 种生理电离药物 `GFN2-xTB` 电荷守恒与 `OpenMM 8.4` 混合精度实测摘要）。**d**，单核 CPU 在批量 `1 → 1,000` 分子时的分项与总计校验耗时缩放曲线（批量 `1,000` 时平均每分子 `0.756` 毫秒）。

![扩展数据图 2 ｜ 第六类跨版本留存追踪与 Linux GPU 工作站已安装软件包 19 项实装环境实时探针核验](figures/atlas_ncs/out/ed_fig2_live_environment_audit.png)

- **扩展数据图 2 ｜ 第六类跨版本演进追踪与 `G6` 实装环境自检（`aidd-integrity benchmark --live`）实测记录。** **a**，`5` 条主力工具链跨版本追踪矩阵，对比单软件内部算子修复（及容器锁定旧版残留）与跨工具接口、默认多线程和模块职责边界问题的长期留存。**b**，在 `RTX PRO 6000` Linux GPU 实装软件栈上对已安装软件包执行的 `19` 项运行前实时探针核验明细（实时检出 `16` 项现存未修、正式版滞后或环境锁定旧版 `PyTorch 2.8.0+cu128` 缺陷，并确认 `3` 条当前正常路径）。
