> **Registry Curation & Traceability Note (Round 9 · `OpenDDE` & `BioEmu-2`)**: This archival property-testing report preserves all live-executed, patch-verified CPU benchmarks on `OpenDDE 2.0.1` (`41f404a`) and `BioEmu-2 0.1.0rc0` (`c87387a`). Following read-only upstream GitHub Issue + PR verification (`0` overlapping open issues or PRs) and strict root-cause deduplication: (1) `16` verified `HEAD`-unfixed `exit 0` discrepancies are registered in `native_core_candidates_r9.csv` (`NC-522`–`NC-530` for `OpenDDE` [`O01-3NIR` and `O01-1A8O` merged into single root cause `NC-522`, plus `O02`, `O03`, `O05`, `O06`, `O07`, `O08`, `O10`, `O12`]; `NC-531`–`NC-537` for `BioEmu-2` [`B01`–`B07`]); (2) `O04` (optional canonical sequence column), `O09` (minor RDKit atom-name property overwrite), `O11` (`disulf` -> `covale` link-type normalization), and `B08` (explicit `ValueError`, not silent `exit 0`) are conservatively excluded from `Table S1` counts. All `32` verified passing controls (`OC1`–`OC15`, `BC1`–`BC17`) are summarized as `NEG-145`–`NEG-150` in `negative_controls.csv`.

# OpenDDE 与 BioEmu-2 的结构格式与几何守恒

**CPU 实测 · 2026-12-31**　[机器可读结果与完整重放脚本](./r9_opendde_bioemu2_results.json)

两套库都能把受掩码约束的刚体坐标拟合到最大分量误差 1.2e-6 Å 以内。需要单独检查的是返回的变换参数、严格共面的反式角，以及从结构对象写入另一种表示时保留了哪些字段。三个可以直接复核的结果如下。

- **BioEmu-2 加权刚体对齐**。单样本拟合最大分量误差为 7.152557373046875e-7 Å。按返回的旋转和平移重新变换同一批源点，误差达到 3.866666078567505 Å。修正平移公式后为 2.384185791015625e-7 Å。
- **OpenDDE 反式约束**。严格共面的反式四点产生了 0 rad 的绝对二面角，应为 π。由此产生的额外惩罚为 2.617992653589793，修正后为 0。
- **写出再读入**。OpenDDE 在 2Y4I 的序列表中少写了 136 个位置。BioEmu-2 把 1A8O 的四个硒代甲硫氨酸保留在原子表中，但再次导入时修饰列表为空。两例都能通过保留序列元数据修复。

| 范围 | 有差异的用例 | 通过的对照 | 单列的表示限制 | 总计 |
|---|---:|---:|---:|---:|
| OpenDDE | 13 | 15 | 1 | 29 |
| BioEmu-2 | 8 | 17 | 5 | 30 |
| 合计 | 21 | 32 | 6 | 59 |

**21 个差异用例经隔离补丁复测全部达到参考值或约定容差，32 个对照仍通过。** 两个 PDB 样本共用一处修正，部分用例涉及同一转换过程。计数表示用例数。所有源码改动均在副本内，两份原仓库运行前后工作区均干净。

## 一、基线和判定

| 软件 | 已安装版本 | 测试提交 |
|---|---|---|
| [OpenDDE](https://github.com/aurekaresearch/OpenDDE) | 2.0.1 | [`41f404a`](https://github.com/aurekaresearch/OpenDDE/commit/41f404af54df1a810c22d256cc9f314dbbf9a149) |
| [BioEmu-2](https://github.com/microsoft/bioemu2) | 0.1.0rc0 | [`c87387a`](https://github.com/microsoft/bioemu2/commit/c87387a640c2a63d4a187f24c55e93552429903e) |

计算使用指定解释器 Python 3.12.13、Torch 2.12.1+cpu、Biotite 1.6.0、Gemmi 0.7.5、RDKit 2026.3.3、MDTraj 1.11.2 和 SciPy 1.18.1。设定 `CUDA_VISIBLE_DEVICES=""`，数学库和 Torch 使用单线程。脚本检查 CPU 构建、包来源和关闭自动加载的状态。没有运行模型推理、训练或分子动力学模拟。

预检时，虚拟环境自动加载了工作区外的共享依赖，且预装 Biotite 2.0.0 与 OpenDDE 的 I/O 接口不兼容。正式测量全部使用 `-S`、显式搜索路径和研究目录内的依赖，未采纳预检输出。两项目声明的 NumPy 范围不相交。共同测试使用 NumPy 2.3.5、pandas 3.0.3，另按 OpenDDE 固定版本 NumPy 2.5.4、pandas 3.1.0 复测该包的 29 项，原版和补丁版输出均逐行一致。这里只验证调用到的函数。

### 参照与误差定义

- 原始结构来自 RCSB 的 [1CRN](https://www.rcsb.org/structure/1CRN)、[1UBQ](https://www.rcsb.org/structure/1UBQ)、[4HHB](https://www.rcsb.org/structure/4HHB)、[3NIR](https://www.rcsb.org/structure/3NIR)、[1IGT](https://www.rcsb.org/structure/1IGT)、[2Y4I](https://www.rcsb.org/structure/2Y4I) 和 [1A8O](https://www.rcsb.org/structure/1A8O)。JSON 列出 7 份 mmCIF、3 份 PDB 和 36 份 [CCD 组分](https://www.wwpdb.org/data/ccd)的下载链接和 SHA-256。每次重放先验哈希。
- Gemmi 独立读取 mmCIF 列。按[wwPDB 坐标字段](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)切分 PDB，用原子名和三位小数坐标组成唯一键。OpenDDE 的 PDB 转换使用首个构象，只比较保留的原子。mmCIF 对照使用 `altloc="all"`，核对行数、坐标与列值。
- [wwPDB 指南](https://mmcif.wwpdb.org/docs/user-guide/guide.html)区分作者编号与标签编号。[label_seq_id](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_seq_id.html)指向聚合物序列表，非聚合物参照归档惯例使用 `.`。[`_entity_poly` 规范序列](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_entity_poly.pdbx_seq_one_letter_code_can.html)对有标准母体的修饰残基使用母体字母。连接按[类型字段](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_struct_conn.conn_type_id.html)和无向端点分别比较。保真度差异包括可选字段和有意的简化。
- 离散量精确比较，数值使用绝对误差。几何误差默认为最大分量绝对差，RMSD 单独标明。float32 对齐容差为 1e-5，OpenDDE 扭转角和势能为 1e-7，BioEmu-2 的 float64 角度与梯度为 1e-12。坐标单位为 Å，角度为 rad。
- [XTC 以 nm 存储](https://mdtraj.org/1.9.4/api/generated/mdtraj.formats.XTCTrajectoryFile.html)。按[常用量化因子 1000](https://manual.gromacs.org/current/reference-manual/file-formats.html#xtc)取半个量化步长 0.005 Å，加 0.00001 Å 的浮点余量。拓扑 CIF 和内存往返分别用 0.001 Å 和 1e-5 Å。
- 级别描述在本次用例中的直接影响。高表示明确的几何量、化学身份或序列完整性受影响，中表示影响限定在具体路径或数值条件，低表示辅助信息或子类型改变。每个编号对应 JSON 中的同名记录。行号以原始提交的仓库根目录为基准。

## 二、实测差异与修正

每项均先运行原版，再用相同输入运行源码副本。除 B01 的浮点余差外，其余 20 项修正后的受测值与参考值逐项相等。涉及补充输入或显式选项的用例在下文注明。

### 几何、数值与损失

对齐使用权重 [1,2,3,4,5]、绕 z 轴正转 90° 和平移 [7,−3,2] Å。批测试的第二行屏蔽最后一个点，将该目标点三个分量都置为 1000。交换行顺序后还原，再比较有效点。碰撞测试使用两条间距 1.25 Å 的平行点列，同一列相邻点间隔 4 Å。

#### B01　返回的平移无法重建拟合坐标　· 高

按行向量约定，t = μ目标 − μ源 Rᵀ。原版返回质心差，拟合坐标本身准确，但按 X Rᵀ + t 重建的最大分量误差为 3.866666078567505 Å。参考 t = [7,−3,2]，原版为 [3.133333206176758,−3.6666665077209473,2]，修正后为 [6.999999046325684,−3.000000476837158,2.000000476837158]。修正后重建误差为 2.384185791015625e-7 Å。只使用拟合坐标的调用无需重建。

**已测修正**　在正常 SVD 分支先旋转源质心再求差。保留平移张量的单点维度。

`src/bioemu2/denoising/rigid_align.py:139-152`、`src/bioemu2/denoising/rigid_align.py:193-208`

#### O12　严格共面反式扭转角　· 高

法向量反平行时绝对二面角应为 π，符号项为 0 却将角度归零。原坐标与刚体变换后，反式约束能量都从应有的 0 变为 2.617992653589793。对照使用默认缓冲 0.52360，能量为 max(0, π − 0.52360 − |φ|)。共面构型的 +π 与 −π 按同一绝对角处理。

**已测修正**　用 where(ipr > 0, -phi, phi) 选符号，在零三重积处保留 atan2 的幅值。

`opendde/tfg/potentials.py:222-236`、`opendde/tfg/potentials.py:259-270`、`opendde/tfg/potentials.py:840-876`

#### O10　远离原点的碰撞分类　· 中

两条各 26 点的链最近距离为 1.25 Å。全体沿三轴平移 4096 Å 后，阈值 1.1 Å 下的碰撞数从 0 跳到 26，分类从假变真。网格坐标可由 float32 精确表示。两次直接双精度距离均为 1.25 Å，补丁返回 [0,0] 对和 [假,假]。这是大平移压力测试。

**已测修正**　torch.cdist 使用直接差分模式，避免大坐标平方项相减。

`opendde/metrics/clash.py:129-145`、`opendde/metrics/clash.py:242-255`

### OpenDDE 的结构转换

#### O01-3NIR　3NIR 的占有率和 B 因子　· 中

按原子名和三维坐标匹配保留的 754 行。首行 (0.87, 4.71) 变为 (1, 0)，占有率变动 267 行，B 变动 754 行。

**已测修正**　读取 PDB 时显式请求 occupancy 与 b_factor。

`opendde/data/utils.py:989-990`、`opendde/data/utils.py:738-746`、`opendde/data/utils.py:1102-1107`

#### O01-1A8O　1A8O 的零占有率　· 中

644 行中，3 个占有率为 0 的原子都变成 1，644 个 B 值都发生变化。首行 B 从 18.03 变为 0。

**已测修正**　同一处读取修改，保留零值并将两列交给写出器。

`opendde/data/utils.py:989-990`、`opendde/data/utils.py:738-746`、`opendde/data/utils.py:1102-1107`

#### O02　1IGT 作者编号　· 中

解析后 auth_seq_id 完整，输出的 12956 行中有 7454 行改变，涉及全部 176 个带插入码的原子。第 2539 行 B 链的 52A 变为 53A，label_seq_id 仍为 53。原始、解析和输出的行号均按原子表从 1 开始计。这里的差异数统计原子行。

**已测修正**　在写出后从保留的 auth_seq_id 和 auth_asym_id 注释恢复作者列。

`opendde/data/core/parser.py:373-394`、`opendde/data/core/parser.py:414-425`、`opendde/data/utils.py:734-750`

#### O03　3NIR 备选构象　· 高

altloc='all' 解析的 1026 行完整。写出后 A、B、C、D 的 258、253、22、1 行标签全部变成点，原有 492 行点。补丁后的分布为 A 258、B 253、C 22、D 1、点 492。本项按标签计数。

**已测修正**　将同一行的 label_alt_id 注释写回原子表。

`opendde/data/core/parser.py:414-425`、`opendde/data/core/parser.py:519-531`、`opendde/data/utils.py:734-750`

#### O04　1CRN 规范序列列缺失　· 低

输入和解析结果均有 46 个字母。输出仍有 46 行 entity_poly_seq，但规范序列列缺失。该列在字典中可选。1CRN 的参考及补丁规范序列为 `TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN`。

**已测修正**　在实体未改变的往返路径显式传入源数据块，复制 entity_poly 和 entity_poly_seq。

`opendde/data/utils.py:586-605`、`opendde/data/utils.py:622-639`、`opendde/data/utils.py:703-709`

#### O05　4HHB 血红素残基标签　· 中

HEM 的 172 行 label_seq_id 在文件和解析注释中均为点，输出全部为 1。

**已测修正**　按保留的 label_seq_id 写回原始值，并同步连接端点。

`opendde/data/core/parser.py:373-394`、`opendde/data/utils.py:734-750`

#### O06　4HHB 金属配位　· 中

原始 4 个 HIS NE2 到 HEM FE 的 metalc 连接均短于默认的 2.4 Å。原版读入的配位键和重写的连接记录均为 0。映射表明确排除了这种类型。按链、标签编号和原子名，参考与修正后的端点依次为 A/87/NE2 ↔ E/./FE、B/92/NE2 ↔ G/./FE、C/87/NE2 ↔ H/./FE、D/92/NE2 ↔ J/./FE。原表距离为 2.143、2.222、2.258、1.982 Å。

**已测修正**　在隔离副本中映射 metalc 到 COORDINATION，并按恢复的标签生成连接端点。仅评估文件保真度。

`opendde/data/tools/rewrite_biotite.py:27-38`、`opendde/data/tools/rewrite_biotite.py:154-161`、`opendde/data/tools/rewrite_biotite.py:200-212`、`opendde/data/core/parser.py:496-509`、`opendde/data/utils.py:729-735`

#### O07　2Y4I 未建模残基　· 高

实体 1、2 的序列行数分别从 319、395 缩为 265、313。按实体、位置和单体名比较，缺 136 项，多 0 项。解析器能读到全长。

**已测修正**　仅在实体不变时传入原始聚合物表，避免用坐标行重建全序列。

`opendde/data/core/parser.py:267-287`、`opendde/data/utils.py:607-639`、`opendde/data/utils.py:703-709`

#### O11　1CRN 二硫键类型　· 低

3 对 SG–SG 端点不变，但 disulf 三条均变为 covale。

**已测修正**　在写出时将两端均为 CYS 的 SG–SG 共价连接标为 disulf。

`opendde/data/tools/rewrite_biotite.py:27-38`、`opendde/data/core/parser.py:496-509`、`opendde/data/utils.py:729-735`

### 键级、电荷与立体构型

#### O08　SMILES 到 CIF 的键级　· 高

按 RDKit 重原子边顺序，单、单、单、双、单被表示为五个 ANY，显式开启 include_bonds 后 value_order 五项均为问号。输入为 `C[NH2+]CC(=O)O`。边依次为 (0,1)、(1,2)、(2,3)、(3,4)、(3,5)。原始枚举为 [0,0,0,0,0]，修正后为 [1,1,1,2,1]，CIF 依次为 SING、SING、SING、DOUB、SING。

**已测修正**　构建 BondList 时增加键类型列。用 RDKit 键型映射 Biotite 枚举。

`opendde/data/inference/json_parser.py:424-430`、`opendde/data/inference/json_parser.py:525-560`、`opendde/data/utils.py:724-735`

#### O09　RDKit 调用方的原子属性　· 低

rdkit_mol_to_atom_array 将输入分子首原子的 name 属性从 custom 改成 C1。

**已测修正**　移除两处为输出命名而写入原分子的 SetProp，保留局部名字与映射。

`opendde/data/inference/json_parser.py:411-422`、`opendde/data/inference/json_parser.py:451-459`

#### B02　提取 RDKit 分子时的立体标签　· 中

四个有指定立体构型的重原子模板可从坐标读出 S、R、E、Z。直接提取的图中两个手性中心均无 CIP 标签，两个双键均为 NONE。四个输入依次为 `F[C@](Cl)(Br)I`、`F[C@@](Cl)(Br)I`、`F/C=C/F`、`F/C=C\F`。直接提图识别 0/4，显式选择模板推断后为 4/4。未指定立体化学的分子不在该修正的验证范围内。

**已测修正**　增加仅针对完整、已有确定构型的单配体模板的显式选项。从模板坐标添加构象并调用 AssignStereochemistryFrom3D。

`src/bioemu2/structure/templates.py:309-352`、`src/bioemu2/structure/inference_inputs.py:588-615`、`src/bioemu2/structure/inference_inputs.py:633-644`

#### B03　RDKit 提取丢失已知电荷　· 高

质子化胺的 N 为 +1，CCD 锌为 +2，结构张量保留两者，提取的 RDKit 分子均为 0。RDKit 重原子电荷向量从 [0,0,0,0,0,0] 和 [0] 恢复为 [0,1,0,0,0,0] 和 [2]。

**已测修正**　按所选原子的顺序将 structure.charge 写入 RDKit 原子的 formal charge。

`src/bioemu2/structure/inference_inputs.py:419-433`、`src/bioemu2/structure/inference_inputs.py:603-615`、`src/bioemu2/structure/inference_inputs.py:633-644`

#### B05　轨迹拓扑的电荷　· 中

直接结构 CIF 保留电荷。经 MDTraj 拓扑再写 CIF 时，配体 6 个原子和锌的 7 个已知值均写成问号。参考和修正后为 [0,1,0,0,0,0] 和 [2]。轨迹写出器对未知值写问号，信息在创建拓扑时已丢失。

**已测修正**　将各原子已知的整数电荷传入 Topology.add_atom 的 formal_charge 参数。

`src/bioemu2/structure/inference_inputs.py:317-323`、`src/bioemu2/trajectory_io.py:40-59`

#### B06　等价 SMILES 的原子命名　· 中

同一丙醇的 CCCO 和 OCCC，按含氢分子的 RDKit 规范秩排列重原子，得到两套不同的碳原子名。按秩读取的原版序列分别为 O1/C3/C2/C1 和 O1/C3/C1/C2。参考与修正后均为 O1/C1/C2/C3。

**已测修正**　按秩排序原子索引，避免直接把每个原子的秩用作索引。使用新模板缓存复测。

`src/bioemu2/structure/templates.py:284-296`、`src/bioemu2/structure/templates.py:309-312`、`src/bioemu2/structure/templates.py:446-456`

### BioEmu-2 的标签、修饰与坐标对应

#### B04　非聚合物的分组和标签　· 中

6 个胺配体重原子和 1 个锌离子全部写作 ATOM，label_seq_id 为 1。按非聚合物文件惯例应为 HETATM 和点。

**已测修正**　按 NONPOLYMER 掩码设置 hetero 和 label_seq_id，按写出的标识更新连接表。

`src/bioemu2/structure/cif.py:103-125`、`src/bioemu2/structure/cif.py:151-163`、`src/bioemu2/structure/inference_inputs.py:309-322`

#### B07　1A8O 的 MSE 身份与规范序列　· 高

1、35、64、65 位的 M 在输出规范序列中为 X。原子表仍有 32 个 MSE 原子，再导入时修饰列表由 4 项变成空表。参考与修正后为 `MDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPDCKTILKALGPGATLEEMMTACQG`。原版为 `XDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWXTETLLVQNANPDCKTILKALGPGATLEEXXTACQG`。修正后再读入恢复 4 个修饰位点。

**已测修正**　写入含括号 CCD 代码的原始序列，并由单一标准蛋白质母体的 CCD 标识确定规范字母。

`src/bioemu2/data_interface/cif.py:273-280`、`src/bioemu2/data_interface/cif.py:345-371`、`src/bioemu2/structure/cif.py:195-198`、`src/bioemu2/structure/cif.py:209-216`

#### B08　从零开始的残基编号发生碰撞　· 中

ACD 的 19 个原子逆序输入。原始编号 0、1、2 在依次替换时发生碰撞，抛出重复编号 3 的 ValueError。原输入保持不变。预期映射误差为 0 Å。原版没有生成轨迹，修正后最大误差和输入变动均为 0。

**已测修正**　用替换前的 res_id 副本计算每个选择掩码。

`src/bioemu2/trajectory_io.py:112-129`、`src/bioemu2/structure/ref_struct.py:109-123`

## 三、通过的对照

以下数值分别在原版和修改副本上满足相同判据。刚体变换的理想误差为 0，合法旋转行列式为 +1。D/L 对照取以 CA 为原点、依次指向 N、C、CB 的三个向量的行列式符号。

### OpenDDE

| 编号 | 检查与结果 | 原始源码 |
|---|---|---|
| OC1 | **1CRN 二硫键端点**　按 SG 原子取无向残基对，原始和写出均为 (3,40)、(4,32)、(16,26)。类型另见 O11。 | `opendde/data/tools/rewrite_biotite.py:27-38`、`opendde/data/core/parser.py:496-509`、`opendde/data/utils.py:729-735` |
| OC2 | **预测置信度与输入保护**　1CRN 的 327 行循环使用 [0,0.125,0.75,1]。写出 [0,12.5,75,100]，最大误差 0。输入 B、坐标张量与原子数组坐标变动均为 0。 | `runner/dumper.py:165-190`、`runner/dumper.py:253-272`、`opendde/data/utils.py:388-403` |
| OC3 | **1UBQ 原子字段**　660 行，元素符号忽略大小写后差异 0，B 最大误差 0。 | `opendde/data/core/parser.py:414-425`、`opendde/data/utils.py:734-750` |
| OC4 | **1IGT 插入码和占有率**　176 行插入码、18 行零占有率。实测与输入一致，插入码、占有率和聚合物标签编号的差异均为 0。 | `opendde/data/core/parser.py:413-425`、`opendde/data/core/parser.py:519-531`、`opendde/data/utils.py:734-750` |
| OC5 | **3NIR 微异质位点**　22 位 PRO/SER、25 位 LEU/ILE。按默认首项规则得到 PRO、LEU，长度为 46，与唯一位置数一致。 | `opendde/data/core/parser.py:243-250`、`opendde/data/core/parser.py:280-315` |
| OC6 | **1A8O 连接端点**　源文件的 6 个 covale 和 1 个 disulf 端点对均在解析键图内，命中 7/7。 | `opendde/data/core/parser.py:494-517`、`opendde/data/tools/rewrite_biotite.py:154-161`、`opendde/data/tools/rewrite_biotite.py:193-212` |
| OC7 | **加权对齐与批次顺序**　有效点最大分量误差 1.1920928955078125e-6 Å，最大行列式偏差 1.3113021850585938e-6，调换批次与输入变动均为 0。 | `opendde/metrics/rmsd.py:53-99`、`opendde/metrics/rmsd.py:100-143` |
| OC8 | **局部坐标架与掩码 RMSD**　坐标架协变与正交误差均为 0。两行 RMSD 为 3.455013199982204e-7 和 4.61695606190915e-7 Å，理想值为 0。 | `opendde/data/utils.py:218-239`、`opendde/metrics/rmsd.py:173-193`、`opendde/metrics/rmsd.py:218-227` |
| OC9 | **随机刚体变换**　NumPy 重置种子 31 后两次输出最大差为 0。只有 NumPy 状态前进。 | `opendde/utils/geometry.py:42-63` |
| OC10 | **SMILES 形式电荷**　胺配体重原子向量与 RDKit 同为 [0,1,0,0,0,0]。 | `opendde/data/inference/json_parser.py:411-422`、`opendde/data/inference/json_parser.py:525-560` |
| OC11 | **三维立体构型**　在去除立体标记的原图上按输出坐标重新指派，得到 S、R、E、Z，与四个输入一致。 | `opendde/data/inference/json_parser.py:408-422`、`opendde/data/inference/json_parser.py:525-560` |
| OC12 | **CCD 电荷和元素**　ZN、MG、MSE 的指定原子分别得到 Zn(+2)、Mg(+2)、Se(0)，与 CCD 一致。 | `opendde/data/core/ccd.py:113-150` |
| OC13 | **D/L 构型**　ALA 和 DAL 的有向体积符号分别为 +1 和 −1，与 CCD 理想坐标一致。 | `opendde/data/core/ccd.py:126-150` |
| OC14 | **非共面扭转角与能量**　变换前后均为 1.5707963167948966 rad 和 1.0471963367948964，参考为 1.5707963267948966 和 1.0471963267948965。 | `opendde/tfg/potentials.py:222-236`、`opendde/tfg/potentials.py:862-876` |
| OC15 | **1CRN 经 CIF 返回 PDB**　用 Biotite 写最终 PDB。327 行的名称、编号、元素均无差异，x、y、z、占有率和 B 相对原始 PDB 的最大差均为 0。 | `opendde/data/core/parser.py:396-425`、`opendde/data/core/parser.py:519-531`、`opendde/data/utils.py:679-750` |

### BioEmu-2

| 编号 | 检查与结果 | 原始源码 |
|---|---|---|
| BC1 | **加权对齐与批次顺序**　有效点最大分量误差 9.5367431640625e-7 Å，最大行列式偏差 5.960464477539062e-7，调换批次与输入变动均为 0。 | `src/bioemu2/denoising/rigid_align.py:139-167`、`src/bioemu2/denoising/rigid_align.py:193-208` |
| BC2 | **样本级屏蔽**　未激活行的坐标差、相对单位旋转的偏差、平移量均为 0。 | `src/bioemu2/denoising/rigid_align.py:114-137` |
| BC3 | **扭转角、重叠势与梯度**　变换前后均为 π/2 = 1.5707963267948966 rad，重叠量均为 0.9999999999989999 Å，与解析值相等。联合梯度协变误差 0。 | `src/bioemu2/denoising/steering/potentials.py:68-84`、`src/bioemu2/denoising/steering/potentials.py:418-446` |
| BC4 | **大平移下的距离筛选**　与 O10 同一坐标，跨链阈值内的原子对数为 [0,0]，与双精度参考一致。 | `src/bioemu2/denoising/steering/potentials.py:87-137` |
| BC5 | **随机增强**　Torch CPU 重置种子 31 后两次输出最大差为 0。只有 Torch CPU 状态前进。 | `src/bioemu2/denoising/augmentation.py:14-22`、`src/bioemu2/denoising/augmentation.py:45-58` |
| BC6 | **CCD 电荷和元素**　Zn(+2)、Mg(+2)、Se(0) 与三个 CCD 指定原子一致。 | `src/bioemu2/structure/templates.py:148-169`、`src/bioemu2/structure/templates.py:219-225`、`src/bioemu2/structure/templates.py:256-266`、`src/bioemu2/structure/inference_inputs.py:452-458` |
| BC7 | **D/L 构型**　ALA 和 DAL 的有向体积符号分别为 +1 和 −1，与 CCD 理想坐标一致。 | `src/bioemu2/structure/templates.py:163-185`、`src/bioemu2/structure/inference_inputs.py:452-458` |
| BC8 | **三维立体构型**　按模板坐标在原图上重新指派，S、R、E、Z 四项均匹配。 | `src/bioemu2/structure/templates.py:299-342`、`src/bioemu2/structure/templates.py:446-456`、`src/bioemu2/structure/inference_inputs.py:405-436` |
| BC9 | **RDKit 键级**　提取胺配体的键级序列为 [1,1,1,2,1]，与 RDKit 一致。 | `src/bioemu2/structure/templates.py:334-346`、`src/bioemu2/structure/inference_inputs.py:608-615`、`src/bioemu2/structure/inference_inputs.py:640-644` |
| BC10 | **直接 CIF 形式电荷**　直接导出的配体和锌电荷分别为 [0,1,0,0,0,0] 和 [2]，与 RDKit、CCD 一致。 | `src/bioemu2/structure/cif.py:151-168` |
| BC11 | **2Y4I 全长序列**　有 136 条未观测记录。两实体仍有 319、395 个字母，与规范序列逐位差均为 0。 | `src/bioemu2/data_interface/system.py:294-337`、`src/bioemu2/data_interface/cif.py:273-280`、`src/bioemu2/data_interface/cif.py:346-373` |
| BC12 | **变长填充与顺序**　AG、ACDEF 有效原子数 [9,39]，有效词元数 [2,5]，窗口 16 对齐到 48。错误填充值和八个字段的换序差异均为 0。 | `src/bioemu2/structure/batch.py:158-205`、`src/bioemu2/structure/batch.py:217-237` |
| BC13 | **正编号与逆序原子**　ACD 编号 11、13、15。19 个原子逆序后映射误差为 0 Å，输入编号和坐标变动为 0。 | `src/bioemu2/trajectory_io.py:112-129` |
| BC14 | **CIF 与 XTC 的索引和单位**　3 帧 × 19 原子。拓扑名、残基号、元素差异均为 0。首帧 CIF 和内存往返最大误差为 0 Å，XTC 为 0.005001068115234375 Å。 | `src/bioemu2/trajectory_io.py:19-59`、`src/bioemu2/trajectory_io.py:84-91`、`src/bioemu2/structure/inference_inputs.py:291-323` |
| BC15 | **共面反式角**　与 O12 使用相同四点，两次绝对角均为 3.141592653589793 rad，符合 π。 | `src/bioemu2/denoising/steering/potentials.py:418-446` |
| BC16 | **随机状态隔离**　种子 85。上下文退出后 Python、NumPy、Torch CPU 首次抽样与未调用基线逐值相等，分别为 0.1995887063541001、0.620373814553256、0.8156954050064087。 | `src/bioemu2/context_parallel/utils/rng.py:19-39`、`src/bioemu2/denoising/augmentation.py:45-58` |
| BC17 | **非空键填充**　CCO 和胺配体有效键数为 [2,5]，与输入图一致，调换批次后键索引与掩码差异均为 0。 | `src/bioemu2/structure/batch.py:182-207` |

BC14 将 [0.375,0.5,0.625] Å 转为 [0.03750000149011612,0.05000000074505806,0.0625] nm。通过独立读取 XTC 原始帧并按行比较拓扑文件检查对应关系。XTC 不记录原子名，原子身份来自拓扑文件。

## 四、导入和表示限制

| 编号 | 检查与结果 | 原始源码 |
|---|---|---|
| BL1CRN | **1CRN 显式连接**　System.bonds 为 0，输入 disulf 为 3。 | `src/bioemu2/data_interface/system.py:294-309`、`src/bioemu2/data_interface/cif.py:222-227` |
| BL4HHB | **4HHB 显式连接**　System.bonds 为 0，输入 metalc 为 4。 | `src/bioemu2/data_interface/system.py:294-309`、`src/bioemu2/data_interface/cif.py:222-227` |
| BL1A8O | **1A8O 显式连接**　System.bonds 为 0，输入 covale 为 6、disulf 为 1。 | `src/bioemu2/data_interface/system.py:294-309`、`src/bioemu2/data_interface/cif.py:222-227` |
| BL3NIR | **3NIR 微异质性**　System.from_cif 在实体 1 的第 22 位发现 PRO 与 SER 后引发 ValueError。原表还有第 25 位的 LEU 与 ILE。 | `src/bioemu2/data_interface/cif.py:37-42`、`src/bioemu2/data_interface/cif.py:229-236`、`src/bioemu2/data_interface/system.py:319-323` |
| OLHEM | **HEM 铁原子的未知电荷**　CCD 的 FE 电荷为问号。get_component_atom_array 得到元素 FE、数值 0。 | `opendde/data/core/ccd.py:125-143` |
| BLHEM | **HEM 铁原子的未知电荷**　CCD 的 FE 电荷为问号。inference_input_structure_from_ccd 得到元素 FE、数值 0。 | `src/bioemu2/structure/templates.py:219-225`、`src/bioemu2/structure/inference_inputs.py:452-458` |

BioEmu-2 的 CIF 导入接口明确警告忽略显式连接。上表只统计 System.bonds，未将缺失数解释成最终拓扑中所有键的缺失数。3NIR 的冲突由导入器明确拒绝。两套库均把 HEM 的未知铁电荷映射为数值 0，不能据此确定铁的氧化态。OpenDDE 这里经由 Biotite 1.6.0 的 `biotite/structure/io/pdbx/convert.py:1384-1387` 读取。六项均未修改。

## 五、如何重放

配套 JSON 的 `reproduction.files` 收录了测试、补丁、比较器、环境变量、样本清单和执行脚本。脚本用相对路径，要求在含有两份指定提交、`fixtures`、`venv` 和隔离依赖的研究根目录执行。已配置的研究目录可以直接运行下方最后一条命令。若从交付物恢复脚本，先把 JSON 放在该目录，然后执行整段。

```bash
export CUDA_VISIBLE_DEVICES=""
venv/bin/python -S - <<'PY'
import json, pathlib
j = json.loads(pathlib.Path("r9_opendde_bioemu2_results.json").read_text())
folder = pathlib.Path("r9")
folder.mkdir(exist_ok=True)
for name in ("env", "fixtures.sha256", "patch.py", "test.py", "verify.py", "replay.sh"):
    (folder / name).write_text(j["reproduction"]["files"][name])
PY
bash r9/replay.sh
```

新环境需要按 JSON 的 `package_versions_by_relative_directory` 匹配依赖，并将 `fixtures` 清单中的文件存到对应相对位置。使用 PyTorch CPU 发行包。重放器校验 46 个文件，将组分合并为 CCD 子集，为两个进程分别新建配体缓存。脚本保留每次测量的观察值、参考值和补丁结果。原版、补丁副本、两次 OpenDDE 固定版本复测以及比较器均为 **exit 0**。B08 与 BL3NIR 捕获的是被测函数的 `ValueError`，并在记录中保存原始错误文本。

### 独立片段

以下片段在研究根目录运行。它直接检验 B01 的行向量变换和 O12 的共面极限，并读取 O03 的原始及输出文件。完整脚本还覆盖势能梯度、批次和化学参照。

```bash
. r9/env
"$PY" -S - <<'PY'
import torch, gemmi
from collections import Counter
from bioemu2.denoising.rigid_align import weighted_rigid_align
from opendde.tfg.potentials import StereoBondPotential

x = torch.tensor([[[1.,1.,1.],[3.,1.,1.],[1.,4.,1.],[1.,1.,5.],[2.,3.,4.]]])
R = torch.tensor([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
t = torch.tensor([7.,-3.,2.])
w = torch.arange(1.,6.)[None]
y = x @ R.T + t
z, r, u = weighted_rigid_align(x, y, w, w.bool())
print("B01", u.flatten().tolist(), t.tolist(), (x @ r.mT + u - z).abs().max().item(), 0.)

q = torch.tensor([[[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,-1.,0.]]], dtype=torch.float64)
f = dict(stereo_bond_index=torch.arange(4)[:,None], stereo_bond_orientation=torch.ones(1))
print("O12", StereoBondPotential().energy(q,f).item(), 0.)
for folder in ("fixtures","r9/out/stock","r9/out/patched"):
    block = gemmi.cif.read_file(folder + "/3NIR.cif").sole_block()
    print("O03", folder, Counter(block.find_values("_atom_site.label_alt_id")))
PY
```

### 适用范围

- 原版由真实源码和安装的依赖运行。修正均通过重新导入隔离副本验证。各改动联合运行，没有逐项证明互不影响。O04 和 O07 只适用于实体、顺序与来源兼容的原样转存。B02 通过新增显式选项恢复已定义的立体构型。B07 用模板坐标检验元数据，未评估实验坐标重建。
- 对于文件写出，Biotite 1.6.0 的 `biotite/structure/io/pdbx/convert.py:926-959` 从原子数组通用字段生成编号和 altloc，`biotite/structure/io/pdbx/convert.py:1192-1242` 生成连接字段。库调用方对这些默认值的处理决定了最终文件。补丁中重建连接使用该版本的内部接口。
- R/S 和 E/Z 的几何复核使用去除立体标签后的原始 RDKit 图，保留原子顺序和键级。嵌入坐标可随 RDKit 随机状态变化。随机数对照只说明列出的 Python、NumPy 和 Torch CPU 状态，未检验模型采样或 RDKit 嵌入坐标逐位相同。
- 本研究没有对归档完整性、所有可用 CCD 组分、全模型输出或硬件间一致性作外推。补丁可作为回归测试起点，尚未进行上游全套测试或发布。
