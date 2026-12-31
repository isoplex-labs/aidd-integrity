> **Registry Curation & Traceability Note (Round 9 · `REINVENT4` & `AiZynthFinder`)**: This archival technical report preserves the complete live-executed, patch-verified CPU verification outputs (`GR-01`–`GR-15`, `NEG-GR-01`–`NEG-GR-11`). Following read-only upstream GitHub Issue + PR verification (`0` overlapping open issues or PRs) and conservative curation, `14` verified `HEAD`-unfixed `exit 0` discrepancies are registered in `native_core_candidates_r9.csv` (`NC-502`–`NC-509` for `REINVENT4` `4.9.34` `98816bf`; `NC-510`–`NC-515` for `AiZynthFinder` `4.4.1` `21ff546`), while `GR-09` (non-PUMAS geometric-mean `1e-8` numerical floor) is conservatively excluded from `Table S1` counts because a nonzero smoothing floor may represent an intentional RL reward design choice. All `11` clean negative controls are recorded as `NEG-127`–`NEG-137` in `negative_controls.csv`.

# 生成分子设计与逆合成的 CPU 实证核验

**REINVENT4 与 AiZynthFinder · 2026-12-31 · 固定提交、成对复测**

重点风险集中在结构身份、路线可达性和评分。只含 E 型肉桂酸与甲醇的库存可以让 Z 型酯的逆合成路线显示为已解决。LibInvent 的连接操作能反转指定的四面体构型。对外部缺测值，几何平均还可能在没有有效权重时给出满分。

以下结果来自针对具体边界条件的实验。案例数量不能用于估计实际项目中的发生率。严重度按可能改变的决策划分。高表示可改变结构、可解性、候选得分或路线归属，中表示受特定开关、匹配策略或结果展示方式限制。没有进行临床、实验合成或模型效力评估。

共确认 **15 项差异**，其中 REINVENT4 9 项，AiZynthFinder 6 项。**11 组阴性对照**在修补前后输出一致。正式矩阵的 24 次脚本运行均为 `exit 0`，两组哈希种子下的逐项输出相同。

## 版本与方法

| 项目与源仓库 | 版本 | HEAD 短标识 | 完整提交 |
|---|---|---|---|
| [REINVENT4](https://github.com/MolecularAI/REINVENT4) · `https://github.com/MolecularAI/REINVENT4.git` | 4.9.34 | `98816bf` | `98816bf051eb76689692769ff432c7a07dc2aed7` |
| [AiZynthFinder](https://github.com/MolecularAI/aizynthfinder) · `https://github.com/MolecularAI/aizynthfinder.git` | 4.4.1 | `21ff546` | `21ff546d5f22331b078390a2f12dc04defc3f39c` |

**REINVENT4**　Python 3.12.13，MolVS 0.1.1，networkx 3.7，numpy 2.6.0，pandas 3.1.2，pydantic 2.14.4，rdkit 2026.9.3，scipy 1.18.1，torch 2.13.0+cpu，torchvision 0.28.0+cpu。

**AiZynthFinder**　Python 3.12.13，networkx 2.8.8，numpy 1.26.4，onnxruntime 1.23.2，pandas 2.3.3，pydantic 2.14.4，rdchiral 1.1.0，rdkit 2023.9.6，route-distances 1.2.4，scikit-learn 1.5.2，scipy 1.14.0，torch 2.5.1+cpu。

两个隔离环境均使用 CPU 版 PyTorch，单线程数值库设置相同，依赖检查通过。采用上游 Git 稀疏检出，读取 `git rev-parse --short HEAD` 和完整提交，另用远端 HEAD 核对。原始检出保持干净。每个脚本在原版和打过补丁的独立源码副本上分别启动新解释器，`PYTHONHASHSEED` 取 17、31。正式统计覆盖附录中的复现脚本，探索性调试不计入。补丁已通过 `git apply --check`。同一项目的补丁合并复测，未穷举所有补丁组合。

**判定方法**　结构以 RDKit 正常解析、规范异构 SMILES、CIP、完整 InChIKey 或在原位置替换占位符后的独立拼接为参照。库存按实际提供的键集合判定。路线按反应序列和叶分子核验。矩阵按重排前后的置换恒等式核验，同簇关系不依赖标签编号。零、枚举、身份和集合要求精确相同。经过 float32 的连续值允许绝对误差 1e-6，正值均值对照和线性模型对照使用 1e-12。缺失值在 JSON 中用 `null` 表示。奖励平滑、立体匹配与缺失值策略的判据在对应条目单独说明。

**执行边界**　AiZynthFinder 使用真实搜索器、模板反应、库存与路线提取。可复现的 ExpansionStrategy 按规范结构提供固定模板及等先验，每次搜索上限 12 次迭代。实际运行 MCTS 和 Retro* 的默认零分子成本路径。该提交未提供独立 A* 搜索模块。REINVENT4 直接调用采样器的片段处理、校验、评分和记忆路径，以指定片段代替随机模型输出。没有加载预训练权重或运行训练循环。Qptuna 接口使用当前实验训练的两个小型线性模型，拟合 RDKit 描述符，未评估真实活性预测。未配置专有 ROCS 工具、DockStream 对接程序及受体网格，未报告这些端点的结果。

## 结果索引

| 编号 | 项目 | 严重度 | 实测差异 |
|---|---|---|---|
| GR-01 | AiZynthFinder | 高 | E/Z 库存键碰撞使缺货路线被判为已解决 |
| GR-02 | AiZynthFinder | 高 | 指纹缓存忽略手性开关，调用顺序改变对映体距离 |
| GR-03 | AiZynthFinder | 中 | 路线几何平均忽略显式配置的权重 |
| GR-04 | AiZynthFinder | 高 | 重新排名后距离、聚类和元数据仍指向旧顺序 |
| GR-05 | REINVENT4 | 高 | LibInvent 在连接位点反转布洛芬四面体构型 |
| GR-06 | REINVENT4 | 高 | 两个拼接器都把 E/Z 产物合并为重复结构 |
| GR-07 | REINVENT4 | 中 | LibInvent 随机化未传递保留异构信息的设置 |
| GR-08 | REINVENT4 | 中 | 显式手性 SMARTS 警报同时排除了两个对映体 |
| GR-09 | REINVENT4 | 高 | 几何平均给零分端点和屏蔽行分配正奖励 |
| GR-10 | REINVENT4 | 高 | 双 sigmoid 将缺失观测变成实测零分 |
| GR-11 | REINVENT4 | 中 | 相似骨架在经验回放中绕过已满桶惩罚 |
| GR-12 | REINVENT4 | 高 | 同一产物的不同连接片段继承首批分子量 |
| GR-13 | AiZynthFinder | 高 | 一个循环产物使同模板的无环解也被剪掉 |
| GR-14 | AiZynthFinder | 中 | 候选数量较少时默认路线选择跳过去重 |
| GR-15 | REINVENT4 | 高 | 唯一正权重端点缺失时几何得满分、算术得零分 |

## 分项证据

源码链接指向原始提交。每项所列命令均使用附录 A 的同名脚本，在对应项目环境中运行。一个脚本共用一组分子或路线，按输出行首的编号定位。附录 B 给出实际验证的差异补丁。

### GR-01　E/Z 库存键碰撞使缺货路线被判为已解决

**AiZynthFinder 4.4.1 · 严重度高**　`python identity.py`　`python search.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/chem/mol.py:57-60`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L57-L60)  
[`aizynthfinder/chem/mol.py:112-117`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L112-L117)  
[`aizynthfinder/chem/mol.py:213-234`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L213-L234)  
[`aizynthfinder/chem/mol.py:287-298`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L287-L298)  
[`aizynthfinder/tools/make_stock.py:64-68`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/tools/make_stock.py#L64-L68)  
[`aizynthfinder/context/stock/queries.py:148-149`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/context/stock/queries.py#L148-L149)

**实测与参照**　顺序为 E、Z 肉桂酸。RDKit 给出 `WBYWAXJHAXSJNI-VOTSOKGWSA-N` 和 `WBYWAXJHAXSJNI-SREVYHEPSA-N`，库对两者都给出 `WBYWAXJHAXSJNI-UHFFFAOYSA-N`。只收录 E 酸和甲醇，按内置转换器建库得到 `[true,true]`，按 RDKit 建库得到 `[false,false]`，两者的期望均为 `[true,false]`。Z 酯经默认 RDChiral 产生的酸仍写作 `O=C(O)/C=C\c1ccccc1`，但 MctsState.is_solved 为 true，完整搜索返回该酸与 CO 的已解决路线，期望为空。切换 RDKit 反应后端还会得到无构型的 `O=C(O)C=Cc1ccccc1`。

**原因**　SMILES 先以 sanitize=False 读取。随后普通分子与映射分子只做 SanitizeMol，双键方向未完整转换为立体化学信息。库存查询按完整键比较，信息在生成键时已经丢失。

**决策影响**　采购清单可能把另一几何异构体算作可用前体。外部库存也可能漏掉真实可用的 E 酸。

**验证修复**　对 rd_mol 和 mapped_mol 分别在清理后调用 Chem.AssignStereochemistry(cleanIt=True, force=True)。已有碰撞键不能反推构型，实际迁移需从保留方向的原始结构重新生成库存。两种库存均为 `[true,false]`，两键逐字匹配 RDKit。两种反应后端均保留 Z 酸，状态为 false，已解决路线为 []。复测使用重新生成的库存。

### GR-02　指纹缓存忽略手性开关，调用顺序改变对映体距离

**AiZynthFinder 4.4.1 · 严重度高**　`python identity.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/chem/mol.py:64-64`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L64-L64)  
[`aizynthfinder/chem/mol.py:155-177`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/chem/mol.py#L155-L177)

**实测与参照**　对布洛芬两个对映体计算半径 2、2048 位的 Morgan 指纹。先算非手性再算手性，后一次与直接 RDKit 计算分别有 8、7 位不同。反向顺序同为 `[8,7]`。手性指纹间的汉明距离为 0，参考值为 7。冷缓存误差为 `[0,0]`。

**原因**　Molecule.fingerprint 将结果按半径和长度缓存，遗漏了参与计算的 chiral 标志。

**决策影响**　同一分子实例被不同策略复用时，要求区分对映体的模型可能接收到相同输入。

**验证修复**　把 chiral 加入缓存键，并向 RDKit 显式传递 radius、nbits 和 useChirality。两个方向的逐分子误差均为 `[0,0]`，对映体距离为 7。

### GR-03　路线几何平均忽略显式配置的权重

**AiZynthFinder 4.4.1 · 严重度中**　`python routes.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/context/scoring/scorers.py:54-75`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/context/scoring/scorers.py#L54-L75)  
[`aizynthfinder/context/scoring/scorers.py:92-104`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/context/scoring/scorers.py#L92-L104)

**实测与参照**　阿司匹林单步路线的反应数与在库比例为 `[1,0.5]`。权重 `[1,3]` 与 `[3,1]` 均返回 0.7071067811865476。按 ∏ xᵢ^(wᵢ/Σw) 分别应为 0.5946035575013605 和 0.8408964152537145。算术分支在 `[1,3]` 下实测与期望均为 0.625。

**原因**　CombinedScorer 保存了权重，但几何分支只把全部分数相乘再取等权根。

**决策影响**　调整库存与步数的相对权重不能按配置改变该路线的几何得分。此处只检验聚合公式，未将步数解释为越大越好。

**验证修复**　在 mean-geometric 分支对每个分数使用归一化权重作指数。验证范围为分数非负且总权重大于零。两次几何得分分别为 0.5946035575013605 和 0.8408964152537145，算术值仍为 0.625。

### GR-04　重新排名后距离、聚类和元数据仍指向旧顺序

**AiZynthFinder 4.4.1 · 严重度高**　`python routes.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/analysis/routes.py:170-182`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/analysis/routes.py#L170-L182)  
[`aizynthfinder/analysis/routes.py:219-228`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/analysis/routes.py#L219-L228)  
[`aizynthfinder/analysis/routes.py:239-251`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/analysis/routes.py#L239-L251)  
[`aizynthfinder/analysis/routes.py:279-304`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/analysis/routes.py#L279-L304)

**实测与参照**　先缓存三条阿司匹林路线的距离，再按反应数重排，零基排列为 `[1,2,0]`。应有 `D′=D[p,p]`（两轴取笛卡尔积）。实际最大绝对偏差 0.3545027756320972。按新位置比较，同簇对为 (1,2)，重算为 (0,1)。导出迭代号为 `[1,2,3]`，应为 `[2,3,1]`。索引仍给出旧状态分数字典，当前分数为 `[1,1,2]`。

**原因**　rescore 重排了反应树和部分输出，却保留旧距离矩阵、route_metadata 顺序及索引字典中的旧 score。

**决策影响**　按簇选代表路线时可能选错路线，还可能把一条路线的生成轮次归给另一条。

**验证修复**　按相同排列更新元数据，同步索引分数，并令缓存距离和已有聚类失效。按同簇关系比较，排除簇编号互换。距离最大偏差 0.0，同簇对为 (0,1)，迭代号为 `[2,3,1]`，索引分数为 `[1,1,2]`。

### GR-05　LibInvent 在连接位点反转布洛芬四面体构型

**REINVENT4 4.9.34 · 严重度高**　`python joins.py`　原版及补丁版均为 `exit 0`

[`reinvent/chemistry/library_design/bond_maker.py:68-81`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/chemistry/library_design/bond_maker.py#L68-L81)  
[`reinvent/runmodes/samplers/libinvent.py:96-118`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/samplers/libinvent.py#L96-L118)

**实测与参照**　输入 `C[C@H](*)C(=O)O` 与 `C[C@@H](*)C(=O)O`，装饰基均为 `*c1ccc(CC(C)C)cc1`。直接原位替换与 RDKit molzip 得到完全相同的异构 SMILES，CIP 顺序为 `[R,S]`。LibInvent 经拼接、校验和去映射后为 `[S,R]`。同产物的双连接 LinkInvent 对照为 `[R,S]`。

**原因**　新键被追加到邻接表末端，再删除占位原子。占位邻居移到末端经历奇排列时，原手性标签没有随排列校正。

**决策影响**　指定构型的骨架会生成相反对映体，影响后续立体选择和候选登记。结论来自最终产物 CIP，已排除单纯 SMILES 遍历顺序改变。

**验证修复**　计算每个占位邻居之后的邻居数。若为奇数，在改键前调用 InvertChirality。此处与 GR-06 共用一个拼接补丁。LibInvent 和 LinkInvent 均为 `[R,S]`，逐条规范 SMILES 与 molzip 一致。

### GR-06　两个拼接器都把 E/Z 产物合并为重复结构

**REINVENT4 4.9.34 · 严重度高**　`python joins.py`　原版及补丁版均为 `exit 0`

[`reinvent/chemistry/library_design/bond_maker.py:74-81`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/chemistry/library_design/bond_maker.py#L74-L81)  
[`reinvent/runmodes/samplers/libinvent.py:108-116`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/samplers/libinvent.py#L108-L116)  
[`reinvent/runmodes/samplers/linkinvent.py:127-137`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/samplers/linkinvent.py#L127-L137)

**实测与参照**　在 `isomeric=True` 下，LibInvent 的两条产物均为 `O=C(O)C=Cc1ccccc1`，参考为 `O=C(O)/C=C/c1ccccc1` 和 `O=C(O)/C=C\c1ccccc1`。LinkInvent 均为 `COC=Cc1ccccc1`，参考为 `CO/C=C/c1ccccc1` 和 `CO/C=C\c1ccccc1`。两个批次的状态均为 `[VALID,DUPLICATE]`，应均为 `[VALID,VALID]`。

**原因**　拼接仅选择单键或双键，删除占位键时未将相邻烯烃所需的方向转移到新单键。

**决策影响**　指定几何异构体被写成构型未指定的分子，第二个候选在去重时被排除。

**验证修复**　读取占位单键的 BondDir，根据新键的起止方向保留或翻转方向标记，再写入新键。仅验证了给定的单侧方向约束。两组规范异构 SMILES 均与直接替换一致，两个状态向量均为 `[VALID,VALID]`。

### GR-07　LibInvent 随机化未传递保留异构信息的设置

**REINVENT4 4.9.34 · 严重度中**　`python joins.py`　原版及补丁版均为 `exit 0`

[`reinvent/runmodes/samplers/libinvent.py:34-34`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/samplers/libinvent.py#L34-L34)  
[`reinvent/runmodes/samplers/libinvent.py:88-94`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/samplers/libinvent.py#L88-L94)  
[`reinvent/chemistry/library_design/bond_maker.py:133-138`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/chemistry/library_design/bond_maker.py#L133-L138)  
[`reinvent/chemistry/conversions.py:101-110`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/chemistry/conversions.py#L101-L110)

**实测与参照**　对 GR-05 和 GR-06 的四个带占位骨架，种子 17 和 31 均得到 `[*C(C)C(=O)O, *C(C)C(=O)O, *C=CC(=O)O, *C=CC(=O)O]`。RDKit 规范化原骨架分别为 `*[C@@H](C)C(=O)O`、`*[C@H](C)C(=O)O`、`*/C=C/C(=O)O`、`*/C=C\C(=O)O`。

**原因**　随机化辅助函数未传递 self.isomeric，底层写出 SMILES 时使用默认的非异构模式。

**决策影响**　显式启用异构信息和随机化时，模型输入会丢失用户给定构型。Transformer 的常规 setup_sampler 会关闭随机化，故该结论限于实际启用随机化的路径。

**验证修复**　向 randomize_scaffold 增加可选 isomeric 参数，从调用处传入采样器设置，再转交 mol_to_random_smiles。两个种子的规范化结果均与四个输入逐项一致。

### GR-08　显式手性 SMARTS 警报同时排除了两个对映体

**REINVENT4 4.9.34 · 严重度中**　`python joins.py`　原版及补丁版均为 `exit 0`

[`reinvent_plugins/components/comp_custom_alerts.py:32-36`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent_plugins/components/comp_custom_alerts.py#L32-L36)  
[`reinvent_plugins/components/comp_custom_alerts.py:46-54`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent_plugins/components/comp_custom_alerts.py#L46-L54)

**实测与参照**　以 `C[C@H](c1ccc(CC(C)C)cc1)C(=O)O` 作为排除模式，在 GR-05 的 `[R,S]` 参考产物上返回 `[0.0,0.0]`。按显式立体约束，RDKit `useChirality=True` 得到的通过分为 `[0,1]`。

**原因**　CustomAlerts 编译了含手性的查询，实际匹配时使用 RDKit 默认的非手性模式。

**决策影响**　当筛选意图只排除特定对映体时会额外剔除另一个。若有意忽略手性，原行为符合该策略。

**验证修复**　复用已编译模板并传入 useChirality=True。这里验证的是显式手性匹配策略。通过分为 `[0.0,1.0]`。

### GR-09　几何平均给零分端点和屏蔽行分配正奖励

**REINVENT4 4.9.34 · 严重度高**　`python scores.py`　原版及补丁版均为 `exit 0`

[`reinvent/scoring/aggregators/means.py:59-66`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/aggregators/means.py#L59-L66)  
[`reinvent/scoring/scorer.py:217-226`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/scorer.py#L217-L226)

**实测与参照**　依次输入阿司匹林、对乙酰氨基酚、重复阿司匹林和屏蔽的无效行。QED 与 100–160 分子量窗口权重为 9 和 1。窗口值为 `[0,1,0,0]`。实测总分 `[0.09255778686476035,0.62673288540515,1.0000004117343842e-08,1.0000004117343842e-08]`，按 `(QED⁹ × 窗口值)^0.1` 应为 `[0,0.6267328776477658,0,0]`。

**原因**　非 PUMAS 几何分支在求幂前把零抬到 1e-8。正权重很小时，开方会放大这个下限。

**决策影响**　若使用方要求正权重的零端点令乘积归零，超窗分子仍有可观奖励。这里检验精确几何平均，平滑下限也可能是有意的优化策略。

**验证修复**　将分数下限修改为 0.0，允许正权重零因子真实归零。此改动改变平滑策略，未测试训练收敛。总分 `[0.0,0.62673288540515,0.0,0.0]`，所有应为零的行严格归零。

### GR-10　双 sigmoid 将缺失观测变成实测零分

**REINVENT4 4.9.34 · 严重度高**　`python scores.py`　原版及补丁版均为 `exit 0`

[`reinvent/scoring/transforms/sigmoid_functions.py:35-52`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/transforms/sigmoid_functions.py#L35-L52)  
[`reinvent/scoring/transforms/double_sigmoid.py:32-38`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/transforms/double_sigmoid.py#L32-L38)  
[`reinvent/scoring/aggregators/means.py:31-41`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/aggregators/means.py#L31-L41)

**实测与参照**　ExternalProcess 子进程对阿司匹林返回 JSON null，对对乙酰氨基酚返回 RDKit 分子量。窗口为 140–160，等权合并 QED。直接变换 `[NaN,151.165]` 得 `[0.0,1.0]`，按缺失传播及分段公式应为 `[NaN,0.999999999999944]`。总分实测 `[0.2750608983469424,0.7975130983890424]`，仅按有效权重计算应为 `[0.5501217966938848,0.7975130983890144]`。

**原因**　DoubleSigmoid 转成 float32 后，NaN 不属于中心点左右任一区间，保留了预分配数组的零。后续聚合无法再识别缺失权重。

**决策影响**　外部计算缺测时，仍有有效端点的候选可能被错误降权。缺测是本实验有意构造的输入。

**验证修复**　将输出初始化为 np.full_like(x, np.nan)，只用左右区间结果覆盖匹配元素。变换为 `[NaN,1.0]`，总分为 `[0.5501217966938848,0.7975130983890424]`。

### GR-11　相似骨架在经验回放中绕过已满桶惩罚

**REINVENT4 4.9.34 · 严重度中**　`python memory.py`　原版及补丁版均为 `exit 0`

[`reinvent/runmodes/RL/memories/filters/scaffold_filter.py:50-61`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/RL/memories/filters/scaffold_filter.py#L50-L61)  
[`reinvent/runmodes/RL/memories/filters/scaffold_filter.py:69-81`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/RL/memories/filters/scaffold_filter.py#L69-L81)  
[`reinvent/runmodes/RL/memories/filters/scaffold_filter.py:134-166`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/RL/memories/filters/scaffold_filter.py#L134-L166)  
[`reinvent/runmodes/RL/memories/inception.py:296-320`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/runmodes/RL/memories/inception.py#L296-L320)

**实测与参照**　阿司匹林与烟酰胺的骨架原子对 Dice 为 0.6666666666666666，超过设定的 0.6。容量 2，首批为 `[0.75,0.875]`，再加入布洛芬后苯环桶计数为 3，溢出分为 0.0。只读查询返回 `[0.0,1.0]`，同一超限桶应为 `[0.0,0.0]`。Inception 全权重回放中烟酰胺仍为 0.875。

**原因**　写入时先将相似骨架映射到代表骨架，peek_penalty 却直接查原骨架，因而读写使用不同的桶。

**决策影响**　在启用经验回放多样性惩罚时，同一桶的候选可能仅因是否恰为代表骨架而获得不同待遇。

**验证修复**　在 peek_penalty 中执行相同的相似性查找，用 record=False 禁止只读查询注册新指纹。只读惩罚为 `[0.0,0.0]`，烟酰胺回放分为 0.0，查询前后桶计数均为 3。

### GR-12　同一产物的不同连接片段继承首批分子量

**REINVENT4 4.9.34 · 严重度高**　`python memory.py`　原版及补丁版均为 `exit 0`

[`reinvent/scoring/scorer.py:68-85`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/scorer.py#L68-L85)  
[`reinvent/scoring/compute_scores.py:56-64`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/compute_scores.py#L56-L64)  
[`reinvent/scoring/compute_scores.py:129-130`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/compute_scores.py#L129-L130)  
[`reinvent/scoring/compute_scores.py:141-143`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/compute_scores.py#L141-L143)

**实测与参照**　两次 LinkInvent 拼接均得到 `c1ccc(OCCOc2ccccc2)cc1`。`*CC*` 与 `*OCCO*` 封氢后分别为 CC 和 OCCO，RDKit 与冷缓存均为 `[30.07,62.068000000000005]`。复用同一 Scorer 正序得到 `[30.07,30.07]`，反序得到 `[62.068000000000005,62.068000000000005]`。

**原因**　片段描述符按连接片段计算，缓存命中却仅看完整产物 SMILES。跨批次改变切分方式时，缓存键不变。

**决策影响**　对同一完整结构评估不同连接片段时，分子量窗口可能采用另一次切分的值。测试的是不同批次间的复用。

**验证修复**　有显式片段输入时，在 compute_component_score 中绕过该片段组件的整分子缓存。保留整分子结果索引。此保护牺牲片段缓存命中率。正序 `[30.07,62.068000000000005]`，反序 `[62.068000000000005,30.07]`。未据此推断同一批重复整分子的处理。

### GR-13　一个循环产物使同模板的无环解也被剪掉

**AiZynthFinder 4.4.1 · 严重度高**　`python search.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/search/mcts/node.py:380-406`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/search/mcts/node.py#L380-L406)  
[`aizynthfinder/search/mcts/node.py:527-534`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/search/mcts/node.py#L527-L534)

**实测与参照**　从 `CC(=O)Oc1ccc(O)c(C)c1` 断开乙酰基后，对二酚执行覆盖两个位点的保护基模板。两种输出为原目标和 `CC(=O)Oc1ccc(O)cc1C`。库存含后者及 `CC(=O)O`。默认循环剪枝接受 0 个子节点，已解决路线为空。逐结果排除祖先后应保留 1 个子节点和上述在库叶对。

**原因**　搜索为每组前体分配了 reaction.index，但循环检查仍遍历整个模板的全部结果。任一结果含祖先就会拒绝当前分支。

**决策影响**　有多个反应位点时，真正的循环分支可能遮蔽一个可由库存满足的不同区域异构体。此结论只针对模板图可达性。

**验证修复**　在 _regenerated_blacklisted 中只遍历 reaction.reactants[reaction.index]。接受 1 个子节点，提取的已解决叶对为 `CC(=O)O` 与 `CC(=O)Oc1ccc(O)cc1C`，祖先分支未被放行。

### GR-14　候选数量较少时默认路线选择跳过去重

**AiZynthFinder 4.4.1 · 严重度中**　`python search.py`　原版及补丁版均为 `exit 0`

[`aizynthfinder/analysis/tree_analysis.py:361-387`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/analysis/tree_analysis.py#L361-L387)  
[`aizynthfinder/context/config.py:20-25`](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/context/config.py#L20-L25)

**实测与参照**　水杨酸甲酯用普通与限定氧原子连接度的两条模板展开。两个子节点的完整反应均为 `COC(=O)c1ccccc1O>>O=C(O)c1ccccc1O.CO`。默认 `nmin=5` 输出 2 条相同的已解决路线，唯一反应序列只有 1 条。改为 `nmin=1` 时输出 1 条。

**原因**　当候选数不超过 nmin 时，_collect_top_items 在检查反应哈希前就返回全部候选。

**决策影响**　候选稀少时重复方案会夸大路线选择余地。比较对象为完整单步反应，非仅比较共同叶分子。

**验证修复**　移除 nmin 提前返回，始终进入现有反应去重循环。两个搜索子节点仍然存在，默认设置和 `nmin=1` 均只输出 1 条已解决路线。

### GR-15　唯一正权重端点缺失时几何得满分、算术得零分

**REINVENT4 4.9.34 · 严重度高**　`python scores.py`　原版及补丁版均为 `exit 0`

[`reinvent/scoring/aggregators/means.py:39-42`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/aggregators/means.py#L39-L42)  
[`reinvent/scoring/aggregators/means.py:59-72`](https://github.com/MolecularAI/REINVENT4/blob/98816bf051eb76689692769ff432c7a07dc2aed7/reinvent/scoring/aggregators/means.py#L59-L72)

**实测与参照**　QED 权重 0，外部 sigmoid 端点权重 1。两行有效权重为 `[0,1]`。几何均值为 `[1.0,0.5134092569351196]`，算术为 `[0.0,0.5134092569351196]`，后者还发出除法 RuntimeWarning。首行的加权均值无定义，采用缺失标记的参考为 `[NaN,0.513409341925533]`。

**原因**　缺失判定只检查各端点分数是否全为 NaN。零权重的有限值使该检查失效，几何分支留下空乘积，算术分支对零分母运算后忽略 NaN。

**决策影响**　仅报告用的零权重端点和外部缺测共同出现时，同一无有效证据的分子可在几何排序中获得最高分。

**验证修复**　将缺失列判据改为屏蔽 NaN 权重后不存在严格正的权重。沿用原库部分列缺失时的 NaN 政策。两种均值均为 `[NaN,0.5134092569351196]`。测试为混合批次，补丁复用了原有的缺失列警告，警告文字仍笼统地称所有端点为 NaN。

## 阴性对照

各项在两组哈希种子、两个源码版本中均以 `exit 0` 完成。完整数组见配套 JSON 的 `negative_controls`。

### NEG-GR-01　库存区分构型、同位素和电荷，并遵循标准 InChI 互变异构归一化

**AiZynthFinder 4.4.1**　`python identity.py`

只收录给定构型的布洛芬。原体、对映体、羧酸根和 ¹³C 标记物依序命中 `[true,false,false,false]`，四个完整键均与 RDKit 一致。2-羟基吡啶与 2-吡啶酮在两边均为 `UBQKCCHYAOITMY-UHFFFAOYSA-N`。

### NEG-GR-02　酯断开保留远端四面体手性，原子映射唯一，显式高价氮被拒绝

**AiZynthFinder 4.4.1**　`python identity.py`

布洛芬甲酯经 RDChiral、RDKit 模板及 SmilesBasedRetroReaction 路径都得到 `HEFNNWSXXWATRW-JTQLQIEISA-N` 与 `OKKJLVBELUTLKV-UHFFFAOYSA-N`。每组前体含 17 个非零、互异映射号。中性四配位氮输入的反应结果数为 0。此处只检查映射唯一性。

### NEG-GR-03　单步和两步路线的反应数、模板频次、在库比例、价格、递归成本与状态分数

**AiZynthFinder 4.4.1**　`python routes.py`

阿司匹林三条路线按脚本原顺序得到六元组 `[2,6,1,8,13.8125,0.994039853898894]`、`[1,8,1,5,7.25,0.9976287063411217]`、`[1,8,0.5,22,28.5,0.5226287063411217]`，全部逐值匹配独立计算。

### NEG-GR-04　路线字典、JSON、哈希、解决状态与初始距离矩阵

**AiZynthFinder 4.4.1**　`python routes.py`

三条路线按含元数据 JSON 往返后，字典、哈希与解决状态全部一致。解决状态为 `[true,true,false]`，重排前矩阵对称且对角线为 `[0,0,0]`。

### NEG-GR-05　Mol2Mol 标准化和随机化保留目标构型，正确处理钠盐及指定互变体

**REINVENT4 4.9.34**　`python joins.py`

两种布洛芬钠盐均还原为指定构型的游离酸。Mol2Mol 的四条标准化输出和随机化后规范结构均与参考一致。2-羟基吡啶和 2-吡啶酮仍分别为 `Oc1ccccn1` 和 `O=c1cccc[nH]1`。

### NEG-GR-06　正值加权聚合、NaN 权重重分配、重复和无效行屏蔽及批次反转

**REINVENT4 4.9.34**　`python scores.py`

权重 `[3,1]` 下算术均值为 `[0.5375913475204136,0.5]`，几何均值为 `[0.5371389435130295,0.5]`。算术屏蔽结果为 `[0.5501217966938848,0.5950261967780849,0,0]`，倒序复用顺序正确。负权重触发预期异常。

### NEG-GR-07　QED、分子量、SlogP、TPSA 及外部 JSON 数值解析

**REINVENT4 4.9.34**　`python scores.py`

阿司匹林、对乙酰氨基酚及萘普生结构的四组数值逐项等于 RDKit。外部进程读回分子量 `[180.15899999999996,151.165,230.26299999999998]`，TPSA 为 `[63.60000000000001,49.33,46.53]`。

### NEG-GR-08　正反 sigmoid、闭区间阶跃和类别映射

**REINVENT4 4.9.34**　`python scores.py`

在 `[100,150,200]` 上，正向和反向 sigmoid 均在中点给出 0.5，全部值与十进制公式相符。窗口值为 `[1,1,0]`，类别映射为 `[1,0,NaN]`，未知类别有警告。

### NEG-GR-09　精确及通用骨架分桶、跨批惩罚、清空和立体异构体记忆

**REINVENT4 4.9.34**　`python memory.py`

精确骨架首批 `[1,1]`，通用骨架 `[1,0]`。次批均为 `[0,0]`，清空后均为 `[1]`。精确桶计数为苯环 2、吡啶环 1，通用环为 3。PenalizeSameSmiles 对原串和对映体分别返回 `[0.25,1]`。

### NEG-GR-10　MCTS 和 Retro* 在顺序换靶、同靶续搜及无规则目标上的结果

**AiZynthFinder 4.4.1**　`python search.py`

同一实例按水杨酸甲酯、苯甲酸甲酯、水杨酸甲酯、乙醇搜索，两算法均返回预期的酸与甲醇叶对，乙醇无已解决路线。同靶连续两次搜索均各有 1 条已解决路线且哈希相同。仅针对给定策略与预算。

### NEG-GR-11　Qptuna 组件的数据传递、双端点预测与加权求和

**REINVENT4 4.9.34**　`python scores.py`

以自拟合的两个线性回归器测试真实组件。三行总分为 `[1.1261878937461138,0.9826671897294664,1.6939914367083704]`，与直接点积加权的最大绝对差为 4.440892098500626e-16。只验证接口和聚合。

## 附录 A　复现代码

在两个独立 Python 环境中分别使用表中提交和依赖。配套 JSON 的 `packages[].environment_pins` 提供完整依赖版本，项目本身从对应检出安装。PyTorch 与 torchvision 使用 CPU 轮子。各脚本按标题保存为 UTF-8 文件，工作目录设为脚本所在目录。为便于验证，JSON 的 `execution.runs` 记录脚本 SHA-256、种子、版本分组和退出码。

使用干净检出作为第一轮包搜索路径，第二轮切换到应用附录 B 对应补丁的副本。下列命令中，`SOURCE` 指向当轮源码根目录，`TEST` 为脚本文件名。`scores.py` 会以相同解释器启动自身的外部打分子进程。其回归器只读写本次在临时目录中生成的模型文件。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for seed in 17 31
do
    PYTHONPATH="$SOURCE" PYTHONHASHSEED="$seed" python "$TEST" || exit 1
done
```

### identity.py

AiZynthFinder　GR-01、GR-02、NEG-GR-01、NEG-GR-02

```python
import json, tempfile
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from aizynthfinder.chem import (Molecule, TreeMolecule, TemplatedRetroReaction,
                               SmilesBasedRetroReaction, MoleculeException)
from aizynthfinder.context.config import Configuration
from aizynthfinder.context.stock.queries import InMemoryInchiKeyQuery
from aizynthfinder.tools.make_stock import _convert_smiles
from aizynthfinder.search.mcts.state import MctsState
def key(s):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(s))
def stock(seq):
    c = Configuration()
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)/"keys.txt"
        p.write_text("\n".join(seq)+"\n")
        c.stock.load(InMemoryInchiKeyQuery(str(p)), "local")
    c.stock.select("local")
    return c
def tree(s):
    return TreeMolecule(parent=None,smiles=s,sanitize=True)
def out(i, **v):
    print(json.dumps([i,v]))
ez = ["O=C(O)/C=C/c1ccccc1",r"O=C(O)/C=C\c1ccccc1"]
keys = list(_convert_smiles(iter(ez)))
c = stock([keys[0],key("CO")])
ref = stock([key(ez[0]),key("CO")])
smarts = "[C:1](=[O:2])[O:3][CH3:4]>>[C:1](=[O:2])O.[OH:3][CH3:4]"
target = tree(ez[1].replace("O=C(O)","COC(=O)"))
rx = TemplatedRetroReaction(target,smarts=smarts)
leaves = rx.reactants[0]
alt = TemplatedRetroReaction(target,smarts=smarts,use_rdchiral=False).reactants[0]
out("GR-01",keys=keys,rdkit=list(map(key,ez)),
    stock=[c.stock.smiles_in_stock(s) for s in ez],
    external=[ref.stock.smiles_in_stock(s) for s in ez],
    expected=[key(s)==key(ez[0]) for s in ez],
    precursors=[a.smiles for a in leaves],solved=MctsState(leaves,c).is_solved,
    expected_solved=all(key(a.smiles) in [key(ez[0]),key("CO")] for a in leaves),
    rdkit_backend=alt[0].smiles,expected_acid=Chem.CanonSmiles(ez[1]))
ibu="CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"
pair=[ibu,ibu.replace("@@","@")]
def fp(s,flag):
    return np.array(AllChem.GetMorganFingerprintAsBitVect(
        Chem.MolFromSmiles(s),2,nBits=2048,useChirality=flag))
def diff(a,b):
    return int(np.count_nonzero(a!=b))
def cached(s,flag):
    m=Molecule(smiles=s)
    m.fingerprint(2,2048,not flag)
    return m.fingerprint(2,2048,flag)
out("GR-02",chiral_errors=[diff(cached(s,True),fp(s,True)) for s in pair],
    reverse_errors=[diff(cached(s,False),fp(s,False)) for s in pair],
    cached_distance=diff(*[cached(s,True) for s in pair]),
    rdkit_distance=diff(*[fp(s,True) for s in pair]),
    cold_errors=[diff(Molecule(smiles=s).fingerprint(2,2048,True),fp(s,True)) for s in pair])
values=[*pair,ibu.replace("C(=O)O","C(=O)[O-]"),ibu.replace("CC(","[13CH3]C(")]
q=stock([key(ibu)]).stock
out("NEG-GR-01",matches=[Molecule(smiles=s).inchi_key==key(s) for s in values],
    hits=[q.smiles_in_stock(s) for s in values],expected=[key(s)==key(ibu) for s in values],
    tautomer=[Molecule(smiles=s).inchi_key for s in ("Oc1ccccn1","O=c1cccc[nH]1")],
    tautomer_rdkit=[key(s) for s in ("Oc1ccccn1","O=c1cccc[nH]1")])
s="COC(=O)[C@@H](C)c1ccc(CC(C)C)cc1"
parent=tree(s)
acid=s[1:]
def check(r):
    row=r.reactants[0]
    maps=[a.GetAtomMapNum() for m in row for a in m.mapped_mol.GetAtoms()]
    return [[m.inchi_key for m in row],len(maps),len(set(maps)),min(maps)]
out("NEG-GR-02",template=[check(TemplatedRetroReaction(parent,smarts=smarts,use_rdchiral=b))
                            for b in (True,False)],
    direct=check(SmilesBasedRetroReaction(parent,reactants_str=acid+".CO")),
    expected=list(map(key,[acid,"CO"])),
    invalid=len(SmilesBasedRetroReaction(parent,reactants_str="CN(C)(C)C.CO").reactants))
```

### routes.py

AiZynthFinder　GR-03、GR-04、NEG-GR-03、NEG-GR-04

```python
import json, math, tempfile
from pathlib import Path
import numpy as np
from rdkit import Chem
from aizynthfinder.context.config import Configuration
from aizynthfinder.context.stock.queries import InMemoryInchiKeyQuery
from aizynthfinder.context.scoring.scorers import (CombinedScorer, StateScorer, PriceSumScorer,
    RouteCostScorer, NumberOfReactionsScorer, AverageTemplateOccurrenceScorer, FractionInStockScorer)
from aizynthfinder.reactiontree import ReactionTree
from aizynthfinder.analysis.routes import RouteCollection
def out(i,**v):
    print(json.dumps([i,v]))
def branch(s, *kids, n=8):
    node=dict(smiles=s,in_stock=s in prices)
    if kids:
        node["children"]=[dict(smiles=s+">>"+".".join(k["smiles"] for k in kids),
                              metadata={"library_occurrence":n,"mapped_reaction_smiles":
                              maps[s]+">>"+".".join(maps[k["smiles"]] for k in kids)},children=list(kids))]
    return node
asp="CC(=O)Oc1ccccc1C(=O)O"
sal="O=C(O)c1ccccc1O"
anh="CC(=O)OC(C)=O"
ac="CC(=O)Cl"
me="Oc1ccccc1"
gas="O=C=O"
ring="[O:4][c:5]1[cH:6][cH:7][cH:8][cH:9][c:10]1"
acid="[C:11](=[O:12])[OH:13]"
acetyl="[CH3:1][C:2](=[O:3])"
maps={asp:acetyl+ring+acid,sal:"[OH:4]"+ring[5:]+acid,ac:acetyl+"Cl",
      anh:acetyl+"OC(C)=O",me:"[OH:4]"+ring[5:].replace("[c:10]1","[cH:10]1"),gas:"[O:12]=[C:11]=[O:13]"}
prices={sal:2,anh:3,me:4,gas:1}
c=Configuration()
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/"stock.csv"
    p.write_text("inchi_key,price\n"+"".join(Chem.MolToInchiKey(Chem.MolFromSmiles(k))
                                          +","+str(v)+"\n" for k,v in prices.items()))
    c.stock.load(InMemoryInchiKeyQuery(str(p),price_col="price"),"shop")
c.stock.select("shop")
trees=[ReactionTree.from_dict(t) for t in [
    branch(asp,branch(sal,branch(me),branch(gas),n=4),branch(anh)),
    branch(asp,branch(sal),branch(anh)),
    branch(asp,branch(sal),branch(ac))]]
for i,t in enumerate(trees):
    t.created_at_iteration=i+1
sc=[NumberOfReactionsScorer(c),AverageTemplateOccurrenceScorer(c),FractionInStockScorer(c),
    PriceSumScorer(c),RouteCostScorer(c),StateScorer(c)]
for f in sc:
    c.scorers.load(f)
names=[repr(sc[0]),repr(sc[2])]
w=[1,3]
def combined(weights,method):
    return CombinedScorer(c,names,weights,combine_strategy=method)(trees[2])
a,b=[f(trees[2]) for f in (sc[0],sc[2])]
out("GR-03",inputs=[a,b],geo=[combined(x,"mean-geometric") for x in (w,w[::-1])],
    expected=[(a*b**3)**0.25,(a**3*b)**0.25],arithmetic=combined(w,"mean-arithmetic"),
    expected_arithmetic=(a+3*b)/4)
rc=RouteCollection(trees,scores=[{repr(sc[5]):sc[5](t)} for t in trees])
d=rc.distance_matrix().copy()
rc.rescore(sc[0])
perm=[trees.index(t) for t in rc.reaction_trees]
cached=rc.distance_matrix().copy()
exp=d[np.ix_(perm,perm)]
def groups(labels):
    return (labels[:,None]==labels[None,:]).astype(int).tolist()
def it(rows):
    return [m["created_at_iteration"] for m in rows]
labels=rc.cluster(2)
new=rc.distance_matrix(recreate=True)
out("GR-04",perm=perm,cached=cached.tolist(),expected=exp.tolist(),rebuilt=new.tolist(),
    max_error=float(abs(cached-exp).max()),pairs=groups(labels),fresh_pairs=groups(rc.cluster(2)),
    metadata=it([x["metadata"] for x in rc.dict_with_extra(include_metadata=True)]),
    expected_metadata=it([t.metadata for t in rc.reaction_trees]),
    indexed=[rc[i]["score"] for i in range(3)],scores=rc.scores)
out("NEG-GR-03",actual=[[f(t) for f in sc] for t in trees],
    expected=[[2,6,1,8,1+(1+5/.8+3)/.8,.95+.05/(1+math.exp(-2))],
              [1,8,1,5,1+5/.8,.95+.05/(1+math.exp(-3))],
              [1,8,.5,22,1+22/.8,.475+.05/(1+math.exp(-3))]])
def test(t):
    r=ReactionTree.from_dict(json.loads(t.to_json(include_metadata=True)))
    return [r.to_dict(True)==t.to_dict(True),r.hash_key()==t.hash_key(),r.is_solved==t.is_solved]
out("NEG-GR-04",roundtrips=list(map(test,trees)),solved=[t.is_solved for t in trees],
    symmetric=np.array_equal(d,d.T),diagonal=d.diagonal().tolist())
```

### search.py

AiZynthFinder　GR-01-search、GR-13、GR-14、NEG-GR-10

```python
import json, random, tempfile
import numpy as np
from pathlib import Path
from rdkit import Chem
from aizynthfinder.aizynthfinder import AiZynthFinder
from aizynthfinder.context.policy.expansion_strategies import ExpansionStrategy
from aizynthfinder.context.stock.queries import InMemoryInchiKeyQuery
from aizynthfinder.chem import TreeMolecule,TemplatedRetroReaction
from aizynthfinder.tools.make_stock import _convert_smiles
from aizynthfinder.analysis.utils import RouteSelectionArguments
def out(i,**v):
    print(json.dumps([i,v]))
ester="[C:1](=[O:2])[O:3][CH3:4]>>[C:1](=[O:2])O.[OH:3][CH3:4]"
root="CC(=O)Oc1ccc(O)c(C)c1"
diol="Oc1ccc(O)c(C)c1"
other="Oc1ccc(OC(C)=O)c(C)c1"
deacetyl="[c:1][O:2][C:3](=[O:4])[CH3:5]>>[c:1][OH:2].[C:3](=[O:4])([CH3:5])O"
protect="[c:1][OH:2]>>[c:1][O:2]C(C)=O"
acid="CC(=O)O"
sal="COC(=O)c1ccccc1O"
ben="COC(=O)c1ccccc1"
z=r"COC(=O)/C=C\c1ccccc1"
class Rules(ExpansionStrategy):
    def get_actions(self,molecules,cache_molecules=None):
        actions=[TemplatedRetroReaction(m,smarts=t,metadata={"policy_name":self.key})
                 for m in molecules for t in self.rules.get(Chem.CanonSmiles(m.smiles),[])]
        return actions,[1/len(actions) for _ in actions]
def finder(rules,stock,algo="mcts"):
    f=AiZynthFinder()
    f.config.search.algorithm=algo
    f.config.search.iteration_limit=12
    ruleset=Rules("fixed",f.config)
    ruleset.rules={Chem.CanonSmiles(k):v for k,v in rules.items()}
    f.expansion_policy.load(ruleset)
    f.expansion_policy.select("fixed")
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"stock.txt"
        p.write_text("\n".join(_convert_smiles(iter(stock)))+"\n")
        f.stock.load(InMemoryInchiKeyQuery(str(p)),"local")
    f.stock.select("local")
    return f
def run(f,target,seed=17):
    random.seed(seed)
    np.random.seed(seed)
    f.target_smiles=target
    f.tree_search()
    f.build_routes()
    return sorted([sorted(m.smiles for m in t.leafs()) for t in f.routes.reaction_trees if t.is_solved])
f=finder({z:[ester]},["O=C(O)/C=C/c1ccccc1","CO"])
out("GR-01-search",solved=run(f,z),expected=[])
template=TemplatedRetroReaction(TreeMolecule(parent=None,smiles=diol),smarts=protect)
choices=sorted(row[0].smiles for row in template.reactants)
f=finder({root:[deacetyl],diol:[protect]},[acid,other])
solved=run(f,root)
out("GR-13",parent=Chem.CanonSmiles(root),choices=choices,solved=solved,
    expected=[sorted([Chem.CanonSmiles(other),acid])],accepted=len(f.tree.root.children[0].children))
stock=["CO","O=C(O)c1ccccc1O","O=C(O)c1ccccc1"]
f=finder({sal:[ester,ester.replace("[O:3]","[O;X2:3]")]},stock)
dup=run(f,sal)
steps=[[r.reaction_smiles() for r in t.reactions()] for t in f.routes.reaction_trees if t.is_solved]
f.build_routes(RouteSelectionArguments(nmin=1,nmax=25))
out("GR-14",solved=dup,steps=steps,expected=[sorted(["CO",Chem.CanonSmiles(stock[1])])],
    children=len(f.tree.root.children),nmin1=sum(t.is_solved for t in f.routes.reaction_trees))
repeated=[]
runs=[]
for alg in ("mcts","aizynthfinder.search.retrostar.search_tree.SearchTree"):
    g=finder({sal:[ester],ben:[ester]},stock,alg)
    runs.append([run(g,sal),run(g,ben),run(g,sal,31),run(g,"CCO")])
    g.target_smiles=sal
    g.tree_search()
    g.build_routes()
    first=sorted(t.hash_key() for t in g.routes.reaction_trees if t.is_solved)
    g.tree_search()
    g.build_routes()
    again=sorted(t.hash_key() for t in g.routes.reaction_trees if t.is_solved)
    repeated.append([len(first),len(again),first==again])
out("NEG-GR-10",repeated=repeated,runs=runs,expected=[[[sorted([Chem.CanonSmiles(x),"CO"])] for x in
    (stock[1],stock[2],stock[1])]+[[]] for _ in runs])
```

### joins.py

REINVENT4　GR-05、GR-06、GR-07、GR-08、NEG-GR-05

```python
import json, random, torch
from rdkit import Chem
from reinvent.runmodes.samplers.libinvent import LibinventSampler
from reinvent.runmodes.samplers.linkinvent import LinkinventSampler
from reinvent.runmodes.samplers.mol2mol import Mol2MolSampler
from reinvent.models.model_factory.sample_batch import SampleBatch
from reinvent.runmodes.samplers.sampler import validate_smiles
from reinvent.chemistry.conversions import convert_to_standardized_smiles
from reinvent_plugins.components.comp_custom_alerts import CustomAlerts,Parameters
def out(i,**v):
    print(json.dumps([i,v]))
lib=LibinventSampler(None,1,isomeric=True)
link=LinkinventSampler(None,1,isomeric=True)
def join(sampler,inputs,outputs):
    seq=SampleBatch(inputs,outputs,torch.zeros(len(inputs)))
    mols=sampler._join_fragments(seq)
    smiles,states=validate_smiles(mols,outputs,isomeric=True)
    products=[]
    for s in smiles:
        m=Chem.MolFromSmiles(s)
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
        products.append(Chem.MolToSmiles(m))
    return products,[i.name for i in states]
def cip(smiles):
    return [Chem.FindMolChiralCenters(Chem.MolFromSmiles(s))[0][1] for s in smiles]
ar="c1ccc(CC(C)C)cc1"
sc=["C[C@H](*)C(=O)O","C[C@@H](*)C(=O)O"]
ref=[Chem.CanonSmiles(s.replace("*",ar)) for s in sc]
l,ls=join(lib,sc,["*"+ar]*2)
k,ks=join(link,["*C|*"+ar]*2,["*"+s[1:] for s in sc])
zip_ref=[Chem.MolToSmiles(Chem.molzip(Chem.MolFromSmiles(s.replace("*","[*:1]")),
         Chem.MolFromSmiles("[*:1]"+ar))) for s in sc]
out("GR-05",molzip=zip_ref,lib=l,link=k,ref=ref,lib_cip=cip(l),link_cip=cip(k),ref_cip=cip(ref))
ez=["O=C(O)/C=C/*",r"O=C(O)/C=C\*"]
le,st=join(lib,ez,["*c1ccccc1"]*2)
ke,kt=join(link,["*C|*c1ccccc1"]*2,["*O/C=C/*",r"*O/C=C\*"])
out("GR-06",lib=le,lib_states=st,link=ke,link_states=kt,
    lib_ref=[Chem.CanonSmiles(s.replace("*","c1ccccc1")) for s in ez],
    link_ref=[Chem.CanonSmiles(s) for s in ("CO/C=C/c1ccccc1",r"CO/C=C\c1ccccc1")])
def randomize(seed):
    random.seed(seed)
    return list(map(Chem.CanonSmiles,lib._get_randomized_smiles(sc+ez)))
out("GR-07",seed17=randomize(17),seed31=randomize(31),ref=list(map(Chem.CanonSmiles,sc+ez)))
pattern="C[C@H]("+ar+")C(=O)O"
q=Chem.MolFromSmarts(pattern)
alerts=CustomAlerts(Parameters(smarts=[[pattern]]))
out("GR-08",scores=alerts(ref).scores[0].tolist(),
    expected=[int(not Chem.MolFromSmiles(s).HasSubstructMatch(q,useChirality=True)) for s in ref])
mol2=Mol2MolSampler(None,1,isomeric=True)
random.seed(17)
salts=[s.replace("C(=O)O","C(=O)[O-]")+".[Na+]" for s in ref]
samples=salts+[s.replace("*","c1ccccc1") for s in ez]
std=[convert_to_standardized_smiles(s) for s in samples]
from reinvent.chemistry.standardization.rdkit_standardizer import RDKitStandardizer
std2=RDKitStandardizer(None,isomeric=True)
tauts=["Oc1ccccn1","O=c1cccc[nH]1"]
out("NEG-GR-05",rdkit_salts=list(map(std2.apply_filter,salts)),
    tauts=list(map(convert_to_standardized_smiles,tauts)),taut_ref=list(map(Chem.CanonSmiles,tauts)),
    standard=std,random=[Chem.CanonSmiles(mol2._get_randomized_smiles(s)) for s in std],
    expected=ref+[Chem.CanonSmiles(s) for s in samples[2:]])
```

### memory.py

REINVENT4　GR-11、GR-12、NEG-GR-09

```python
import json, numpy as np, torch
from rdkit import Chem,DataStructs
from rdkit.Chem import Descriptors as D
from rdkit.Chem.AtomPairs import Pairs
from rdkit.Chem.Scaffolds import MurckoScaffold as M
from reinvent.models.model_factory.sample_batch import SampleBatch
from reinvent.runmodes.RL.memories.filters.identical_murcko_scaffold import IdenticalMurckoScaffold
from reinvent.runmodes.RL.memories.filters.identical_topological_scaffold import IdenticalTopologicalScaffold
from reinvent.runmodes.RL.memories.filters.penalize_same_smiles import PenalizeSameSmiles
from reinvent.runmodes.RL.memories.filters.scaffold_similarity import ScaffoldSimilarity
from reinvent.runmodes.RL.memories.penalties.step_penalty import StepPenalty
from reinvent.runmodes.RL.memories.inception import Inception
from reinvent.runmodes.samplers.linkinvent import LinkinventSampler
from reinvent.scoring.scorer import Scorer
def out(i,**v):
    print(json.dumps([i,v]))
def df(cls,n=1):
    return cls(StepPenalty(n),None,n,.5,.6,.25,{"isomericSmiles":True})
def update(f,x,s=None):
    a=np.array(s if s is not None else [1.]*len(x))
    f.update_score(a,SampleBatch(None,x,torch.zeros(len(x)),smilies=x),np.ones(len(x),bool))
    return a.tolist()
asp="CC(=O)Oc1ccccc1C(=O)O"
nic="NC(=O)c1cccnc1"
ibu="CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"
q=[asp,nic]
sc=[M.GetScaffoldForMol(Chem.MolFromSmiles(s)) for s in q]
sim=DataStructs.DiceSimilarity(*[Pairs.GetAtomPairFingerprint(m) for m in sc])
f=df(ScaffoldSimilarity,2)
a=update(f,q,[.75,.875])
buf=Inception(5,1,[],None,None,f,1.)
buf.add(np.array(q),torch.tensor([.75,.875]),torch.zeros(2))
overflow=update(f,[ibu])
before=dict(f.scaffold_memory)
peek=f.peek_penalty(np.ones(2),q)
buf.add(np.array(["CCO"]),torch.tensor([.5]),torch.zeros(1))
out("GR-11",dice=sim,applied=a,overflow=overflow,buckets=before,peek=peek.tolist(),after=dict(f.scaffold_memory),
    expected=[0.,0.] if sim>=.6 else [1.,1.],
    replay={s:float(v) for s,v,*_ in buf.storage})
headers=["*Oc1ccccc1|*Oc1ccccc1","*c1ccccc1|*c1ccccc1"]
linkers=["*CC*","*OCCO*"]
mols=LinkinventSampler(None,1,isomeric=True)._join_fragments(SampleBatch(headers,linkers,torch.zeros(2)))
products=list(map(Chem.MolToSmiles,mols))
def frag(order):
    sc=Scorer({"type":"arithmetic_mean","component":[{"FragmentMolecularWeight":{"endpoint":[{}]}}]})
    ok=np.ones(1,bool)
    return [float(sc([products[i]],ok,ok,fragments=[linkers[i]]).total_scores[0]) for i in order]
out("GR-12",products=products,forward=frag([0,1]),backward=frag([1,0]),cold=[frag([i])[0] for i in range(2)],
    expected=[D.MolWt(Chem.MolFromSmiles(s)) for s in ["CC","OCCO"]])
rows=[]
for cls in [IdenticalMurckoScaffold,IdenticalTopologicalScaffold]:
    f=df(cls)
    first=update(f,q)
    second=update(f,[asp,ibu])
    buckets=dict(f.scaffold_memory)
    f.purge_memories()
    rows.append([first,second,buckets,update(f,[asp])])
f=df(PenalizeSameSmiles)
out("NEG-GR-09",filters=rows,murcko=list(map(Chem.MolToSmiles,sc)),
    generic=[Chem.MolToSmiles(M.MakeScaffoldGeneric(m)) for m in sc],
    same=[update(f,[ibu]),update(f,[ibu,ibu.replace("@@","@")])])
```

### scores.py

REINVENT4　GR-09、GR-10、NEG-GR-06、NEG-GR-07、NEG-GR-08、GR-15、NEG-GR-11

```python
import json, sys, math
from rdkit import Chem
from rdkit.Chem import Descriptors as D, Crippen
if len(sys.argv)>1:
    mols=[Chem.MolFromSmiles(s) for s in sys.stdin.read().splitlines()]
    print(json.dumps({"version":1,"payload":{
        "mass":[D.MolWt(m) for m in mols],
        "partial":[None if m.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O")) else D.MolWt(m)
                   for m in mols]}}))
    sys.exit(0)
import numpy as np
from reinvent.scoring.scorer import Scorer
from reinvent.scoring.aggregators.means import arithmetic_mean,geometric_mean
from reinvent.scoring.transforms.transform import get_transform
from reinvent_plugins.components.RDKit.comp_physchem import Qed,MolecularWeight,SlogP
from reinvent_plugins.components.RDKit.comp_tpsa import TPSA,Parameters
def out(i,**v):
    print(json.dumps([i,v],allow_nan=False))
def component(name,w=1,trans=None,**p):
    return {name:dict(endpoint=[dict(weight=w,transform=trans,params=p)])}
def make(mode,*args):
    return Scorer(dict(type=mode,component=list(args)))
def run(s,x,frag=None):
    ok=np.ones(len(x),bool)
    return s(x,ok,ok,fragments=frag).total_scores.tolist()
asp="CC(=O)Oc1ccccc1C(=O)O"
apap="CC(=O)Nc1ccc(O)cc1"
x=[asp,apap]
mols=list(map(Chem.MolFromSmiles,x))
mass=list(map(D.MolWt,mols))
qed=list(map(D.qed,mols))
step=dict(type="step",low=100,high=160)
geo=make("geometric_mean",component("Qed",9),component("MolecularWeight",1,step))
batch=x+[asp,"bad"]
scores=geo(batch,np.array([1,1,1,0],bool),np.array([1,1,0,1],bool))
out("GR-09",mass=mass,qed=qed,step=scores.completed_components[1].transformed_scores[0].tolist(),
    actual=scores.total_scores.tolist(),
    expected=[(q**9*int(100<=m<=160))**.1 for q,m in zip(qed,mass)]+[0,0])
def external(prop,t=None):
    return component("ExternalProcess",1,t,executable=sys.executable,args="scores.py child",property=prop)
def trans(name,**k):
    f,p=get_transform(name)
    return f(p(type=name,**k))
ds=dict(type="double_sigmoid",low=140,high=160)
def norm(v):
    return [None if np.isnan(z) else float(z) for z in v]
actual=run(make("arithmetic_mean",component("Qed"),external("partial",ds)),x)
def window(m):
    return 1/(1+10**(1.5*((140-m) if m<150 else (m-160))))
out("GR-10",direct=norm(trans("double_sigmoid",low=140,high=160)([np.nan,mass[1]])),
    expected_transform=[None,window(mass[1])],actual=actual,expected=[qed[0],(qed[1]+window(mass[1]))/2])
def values(weights):
    return [(np.array(v),w) for v,w in zip(([qed[0],np.nan],[.5,.5]),weights)]
neg=False
try:
    make("arithmetic_mean",component("Qed",-1))
except RuntimeError as e:
    if "weight" not in str(e): raise
    neg=True
am=make("arithmetic_mean",component("Qed"))
mask=am(batch,np.array([1,1,1,0],bool),np.array([1,1,0,1],bool)).total_scores.tolist()
out("NEG-GR-06",arithmetic=arithmetic_mean(values([3,1])).tolist(),
    geo=geometric_mean(values([3,1])).tolist(),ref_a=[(3*qed[0]+.5)/4,.5],
    ref_g=[(qed[0]**3*.5)**.25,.5],mask=mask,ref_mask=qed+[0,0],
    reverse=run(am,x[::-1]),negative_weight_rejected=neg)
drugs=x+["COc1ccc2cc([C@H](C)C(=O)O)ccc2c1"]
rd=list(map(Chem.MolFromSmiles,drugs))
ext=make("arithmetic_mean",external("mass"))
out("NEG-GR-07",values=[f(drugs).scores[0].tolist() for f in
    (Qed(),MolecularWeight(),SlogP(),TPSA(Parameters()))],
    ref=[list(map(f,rd)) for f in (D.qed,D.MolWt,Crippen.MolLogP,D.TPSA)],
    external=run(ext,drugs))
ax=[100,150,200]
sg=[trans(t,low=100,high=200,k=.2)(ax).tolist() for t in ("sigmoid","reverse_sigmoid")]
out("NEG-GR-08",sg=sg,ref=[[1/(1+10**(sign*.02*(150-v))) for v in ax] for sign in [1,-1]],
    step=trans("step",low=100,high=160)(ax).tolist(),
    mapping=norm(trans("value_mapping",mapping={"yes":1,"no":0})(["yes","no","other"])))
sg1=dict(type="sigmoid",low=100,high=200,k=.2)
def missing(mode):
    return norm(run(make(mode,component("Qed",0),external("partial",sg1)),x))
out("GR-15",geo=missing("geometric_mean"),arithmetic=missing("arithmetic_mean"),
    expected=[None,1/(1+10**(.02*(150-mass[1])))],
    active_weight=[0,1])
import pickle,tempfile
from pathlib import Path
train=["CCO","CC(=O)O","c1ccccc1","CCNC","CC(=O)N","c1ccncc1","CCCO"]
def features(s):
    m=Chem.MolFromSmiles(s)
    return [1.,D.MolWt(m)/100,D.TPSA(m)/100]
class Linear:
    metadata={"method":"OLS","fixture":"computed descriptors"}
    def __init__(self,fn):
        self.b=np.linalg.lstsq([features(s) for s in train],
                              [fn(Chem.MolFromSmiles(s)) for s in train],rcond=None)[0]
    def predict_from_smiles(self,smilies,uncert=False):
        return np.asarray([features(s) for s in smilies])@self.b
with tempfile.TemporaryDirectory() as d:
    models=[Linear(fn) for fn in (D.qed,Crippen.MolLogP)]
    ends=[]
    for i,model in enumerate(models):
        p=Path(d)/f"m{i}.pkl"
        p.write_bytes(pickle.dumps(model))
        ends.append(dict(name=f"fit{i}",params=dict(model_file=str(p)),weight=3-2*i))
    vals=run(make("arithmetic_mean",{"Qptuna":dict(endpoint=ends)}),drugs)
    targets=[sum(w*float(np.dot(features(s),m.b)) for w,m in zip([.75,.25],models)) for s in drugs]
    out("NEG-GR-11",values=vals,expected=targets,maximum_error=max(abs(a-b) for a,b in zip(vals,targets)))
```

## 附录 B　已实测的最小改动

每个代码块是相对于对应仓库根目录的统一差异文件。将其保存为 `verification.patch`，在干净副本中运行 `git apply --check verification.patch` 及 `git apply verification.patch`，再重复附录 A 的同一命令。改动用于检验所列机制，尚未进行完整上游回归或长期训练验证。

### AiZynthFinder · 21ff546

```diff
--- a/aizynthfinder/analysis/routes.py
+++ b/aizynthfinder/analysis/routes.py
@@ -292,6 +292,10 @@
             self.reaction_trees, self.scores, sortidx = scorer.sort(self.reaction_trees)
         self._routes = [self._routes[idx] for idx in sortidx]
         self.all_scores = [self.all_scores[idx] for idx in sortidx]
+        self.route_metadata = [self.route_metadata[idx] for idx in sortidx]
+        self._update_route_dict(self.scores, "score")
+        self._distance_matrix = None
+        self.clusters = None
         if self._dicts:
             self._dicts = [self._dicts[idx] for idx in sortidx]
         if self._images:
--- a/aizynthfinder/analysis/tree_analysis.py
+++ b/aizynthfinder/analysis/tree_analysis.py
@@ -358,9 +358,6 @@
         :param selection: min and max solutions, or indication to return all
         :param min_comp: True if higher rank is better, else False
         """
-        if len(items) <= selection.nmin:
-            return items, scores
-
         max_return, min_return = selection.nmax, selection.nmin
         if selection.return_all:
             nsolved = sum(int(item.is_solved) for item in items)
--- a/aizynthfinder/chem/mol.py
+++ b/aizynthfinder/chem/mol.py
@@ -61,7 +61,7 @@
 
         self._inchi_key: Optional[str] = None
         self._inchi: Optional[str] = None
-        self._fingerprints: Dict[Union[Tuple[int, int], Tuple[int]], np.ndarray] = {}
+        self._fingerprints: Dict[Tuple[int, int, bool], np.ndarray] = {}
         self._is_sanitized: bool = False
 
         # Atom mapping -> atom index dictionary
@@ -163,12 +163,12 @@
         :param chiral: if True, include chirality information
         :return: the fingerprint
         """
-        key = radius, nbits
+        key = radius, nbits, chiral
 
         if key not in self._fingerprints:
             self.sanitize()
             bitvect = AllChem.GetMorganFingerprintAsBitVect(
-                self.rd_mol, *key, useChirality=chiral
+                self.rd_mol, radius, nbits, useChirality=chiral
             )
             array = np.zeros((1,))
             DataStructs.ConvertToNumpyArray(bitvect, array)
@@ -222,6 +222,7 @@
 
         try:
             AllChem.SanitizeMol(self.rd_mol)
+            Chem.AssignStereochemistry(self.rd_mol, cleanIt=True, force=True)
         # pylint: disable=bare-except
         except:  # noqa, there could be many reasons why the molecule cannot be sanitized
             if raise_exception:
@@ -292,6 +293,7 @@
             mapping_update_callback(self)
 
         AllChem.SanitizeMol(self.mapped_mol)
+        Chem.AssignStereochemistry(self.mapped_mol, cleanIt=True, force=True)
         self.mapped_smiles = Chem.MolToSmiles(self.mapped_mol)
 
         if self.parent:
--- a/aizynthfinder/context/scoring/scorers.py
+++ b/aizynthfinder/context/scoring/scorers.py
@@ -95,12 +95,14 @@
                 score * weight for score, weight in zip(scores, self._weights)
             ) / sum(self._weights)
 
+        if self._combine_strategy == "mean-geometric":
+            total = sum(self._weights)
+            return float(np.prod([v ** (w / total) for v, w in zip(scores, self._weights)]))
+
         product_score = 1.0
         for score in scores:
             product_score *= score
 
-        if self._combine_strategy == "mean-geometric":
-            return product_score ** (1 / len(scores))
         return product_score
 
     def _score_node(self, node: MctsNode) -> float:
--- a/aizynthfinder/search/mcts/node.py
+++ b/aizynthfinder/search/mcts/node.py
@@ -527,11 +527,8 @@
     def _regenerated_blacklisted(self, reaction: RetroReaction) -> bool:
         if not self._algo_config["prune_cycles_in_search"]:
             return False
-        for reactants in reaction.reactants:
-            for mol in reactants:
-                if mol.inchi_key in self.blacklist:
-                    return True
-        return False
+        return any(mol.inchi_key in self.blacklist
+                   for mol in reaction.reactants[reaction.index])
 
     def _score_and_select(self) -> Optional["MctsNode"]:
         if not max(self._children_values) > 0:
```

### REINVENT4 · 98816bf

```diff
--- a/reinvent/chemistry/library_design/bond_maker.py
+++ b/reinvent/chemistry/library_design/bond_maker.py
@@ -76,7 +76,21 @@
         if any(bond for bond in bonds if bond.GetBondType() == BondType.DOUBLE):
             bond_type = BondType.DOUBLE
 
+        from rdkit.Chem import BondDir
+        flip = {BondDir.ENDUPRIGHT: BondDir.ENDDOWNRIGHT,
+                BondDir.ENDDOWNRIGHT: BondDir.ENDUPRIGHT}
+        direction = BondDir.NONE
+        for i, (atom, dummy, bond) in enumerate(zip(neighbors, attachments, bonds)):
+            order = [a.GetIdx() for a in atom.GetNeighbors()]
+            if (len(order) - 1 - order.index(dummy.GetIdx())) % 2:
+                atom.InvertChirality()
+            if bond.GetBondDir() in flip:
+                direction = bond.GetBondDir()
+                if (bond.GetBeginAtomIdx() == atom.GetIdx()) != (i == 0):
+                    direction = flip[direction]
         combined_scaffold.AddBond(neighbors[0].GetIdx(), neighbors[1].GetIdx(), bond_type)
+        new_bond = combined_scaffold.GetBondBetweenAtoms(neighbors[0].GetIdx(), neighbors[1].GetIdx())
+        new_bond.SetBondDir(direction)
         combined_scaffold.RemoveAtom(attachments[0].GetIdx())
         combined_scaffold.RemoveAtom(attachments[1].GetIdx())
 
@@ -130,8 +144,8 @@
     #  in the case of attachment points on the same atom (they did not work in R3 either)
 
 
-def randomize_scaffold(scaffold: Mol):
-    smi = conversions.mol_to_random_smiles(scaffold)
+def randomize_scaffold(scaffold: Mol, isomeric=False):
+    smi = conversions.mol_to_random_smiles(scaffold, isomericSmiles=isomeric)
     conv_smi = None
     if smi:
         conv_smi = attachment_points.add_brackets_to_attachment_points(smi)
--- a/reinvent/runmodes/RL/memories/filters/scaffold_filter.py
+++ b/reinvent/runmodes/RL/memories/filters/scaffold_filter.py
@@ -76,6 +76,8 @@
         penalties = np.ones_like(scores)
         for i, smiles in enumerate(smilies):
             scaffold = self._calculate_scaffold(smiles, self.topological)
+            if self.similar:
+                scaffold = self._find_similar_scaffold(scaffold, record=False)
             count = self.scaffold_memory.bucket_count(scaffold)
             penalties[i] = self.penalty_function(count)
         return penalties
@@ -131,7 +133,7 @@
 
         return scaffold_smiles
 
-    def _find_similar_scaffold(self, scaffold):
+    def _find_similar_scaffold(self, scaffold, record=True):
         """Find similar scaffolds
 
         Tries to find a "similar" scaffold (according to the threshold set by
@@ -161,7 +163,8 @@
                     scaffold = list(self.scaffold_fingerprints.keys())[closest]
                     return scaffold
 
-            self.scaffold_fingerprints[scaffold] = fp
+            if record:
+                self.scaffold_fingerprints[scaffold] = fp
 
         return scaffold
 
--- a/reinvent/runmodes/samplers/libinvent.py
+++ b/reinvent/runmodes/samplers/libinvent.py
@@ -89,7 +89,7 @@
         """Randomize the scaffold SMILES"""
 
         scaffold_mols = [conversions.smile_to_mol(scaffold) for scaffold in scaffolds]
-        randomized = [bond_maker.randomize_scaffold(mol) for mol in scaffold_mols]
+        randomized = [bond_maker.randomize_scaffold(mol, isomeric=self.isomeric) for mol in scaffold_mols]
 
         return randomized
 
--- a/reinvent/scoring/aggregators/means.py
+++ b/reinvent/scoring/aggregators/means.py
@@ -38,7 +38,7 @@
     # here because broadcast returns a view by default.
     weights = np.array(np.broadcast_to(weights.reshape(-1, 1), scores.shape), dtype=np.float32)
     weights[nans] = np.nan
-    all_nans = nans.all(axis=0)
+    all_nans = ~np.any(weights > 0, axis=0)
     have_all_nan_molecules = bool(all_nans.any())
 
     if have_all_nan_molecules:
@@ -61,7 +61,7 @@
         safe_sum_weights = np.where(all_nans, 1.0, sum_weights)
         result = np.nansum(scores * (weights / safe_sum_weights), axis=0)
     elif mode == "prod":
-        scores = np.maximum(scores, 1e-8)
+        scores = np.maximum(scores, 0.0)
         sum_weights = np.maximum(np.nansum(weights, axis=0), 1e-8)
         result = np.nanprod(scores ** (weights / sum_weights), axis=0)
     else:
--- a/reinvent/scoring/scorer.py
+++ b/reinvent/scoring/scorer.py
@@ -78,7 +78,7 @@
         component.component_type,
         component.params,
         pass_smilies,
-        component.cache,
+        None if fragments_component and fragments else component.cache,
         valid_mask,
         index_smiles=smilies if fragments_component else None,
         use_pumas=use_pumas,
--- a/reinvent/scoring/transforms/sigmoid_functions.py
+++ b/reinvent/scoring/transforms/sigmoid_functions.py
@@ -46,7 +46,7 @@
         sigmoid_left = stable_sigmoid(xl, k_left)
         sigmoid_right = 1 - stable_sigmoid(xr, k_right)
 
-    d_sigmoid = np.zeros_like(x)
+    d_sigmoid = np.full_like(x, np.nan)
     d_sigmoid[x < x_center] = sigmoid_left
     d_sigmoid[x >= x_center] = sigmoid_right
     return d_sigmoid
--- a/reinvent_plugins/components/comp_custom_alerts.py
+++ b/reinvent_plugins/components/comp_custom_alerts.py
@@ -47,7 +47,7 @@
             if mol:
                 # test for each substructure
                 for subst, template in zip(self.smarts, self.templates):
-                    if mol.HasSubstructMatch(Chem.MolFromSmarts(subst)):
+                    if mol.HasSubstructMatch(template, useChirality=True):
                         matches.append(subst)
             all_matches.append(matches)
 
```
