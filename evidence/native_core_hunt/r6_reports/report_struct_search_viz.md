# 结构生物学常用软件的数值准确性与可复现性评估

2026-12-31 UTC · PyMOL Open-Source · Foldseek · MMseqs2 · DSSP 4.x

## 1. 结果概览和版本

**共验证 14 项退出码为 0 的科学输出偏差，以及 4 组通过的定量对照。** 13 项在最新 HEAD 复现，未检出匹配的开放 issue 或 PR。另 1 项已有开放 issue 和修复 PR。没有满足全部条件的仅安装版偏差。首先应复核多聚体结果中的零值、含插入的 A3M 共识和二维配体的手性标记。

| 软件 | 未检出开放记录 S | 已跟踪 ISS | 安装版独有 INST | 通过 NEG | 对应编号 |
|---|---:|---:|---:|---:|---|
| PyMOL | 4 | 0 | 0 | 1 | S03、S05–S07 |
| Foldseek | 5 | 1 | 0 | 1 | S01、S04、S08–S10、ISS01 |
| MMseqs2 | 2 | 0 | 0 | 1 | S02、S11 |
| DSSP | 2 | 0 | 0 | 1 | S12、S13 |
| **合计** | **13** | **1** | **0** | **4** | **14 个独立报告项** |

### 测试快照

所有计算、编译和数据生成均在独立 Linux x86-64 CPU 工作站上的隔离临时目录（`$WORKDIR`）内完成。禁用 GPU 可见性，使用独立的 HOME、TMPDIR、包缓存和可执行路径。未使用已有的生物信息学环境或模型。先核对 `dedup_struct_search_viz.txt` 中 NC-311 至 NC-314，未收录 US-align 或 TM-score 旧条目。

| 软件 | 实测版本或二进制自报提交 | 上游 HEAD，链接固定至提交 | 验证方式 |
|---|---|---|---|
| [PyMOL Open-Source](https://github.com/schrodinger/pymol-open-source) | PyPI 3.2.0a0 · `7e6dafa700aba746ad963d5057748dbb8f87cbc6` | [`1b55078c5a7aec6e1bcc5f57daab66dea38bf14a`](https://github.com/schrodinger/pymol-open-source/commit/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a) | 发行包、HEAD 源码构建 |
| [Foldseek](https://github.com/steineggerlab/foldseek) | Linux AVX2 · 与右列相同 | [`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3) | 官方二进制、HEAD 源码逐行核对 |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | Linux AVX2 · `7a7ac874432c0cfead8e46ed43b76ce36347c3a5` | [`a8315f435f014ecffb2d3db21c107c8532c6f497`](https://github.com/soedinglab/MMseqs2/commit/a8315f435f014ecffb2d3db21c107c8532c6f497) | 官方二进制、HEAD 源码构建 |
| [DSSP](https://github.com/PDB-REDO/dssp) | conda-forge 4.6.1 · `np2py314h8313f8a_5` · libcifpp 10.0.2 | [`a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62`](https://github.com/PDB-REDO/dssp/commit/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62) | 发行包、HEAD 源码构建 |

通过 `git ls-remote` 取精确的 `HEAD` 记录，用提交哈希下载源码，收尾前再次查询四个仓库，哈希均未改变。Foldseek 官方二进制本身对应 HEAD。其余三包均另从 HEAD 构建并执行下列核心实验。PyMOL 两次的化学和编号输出一致，MMseqs2 两次的共识及列长度一致，DSSP 的两份偏差输出逐字节一致。对照及复现脚本见第 4 节和附录。

### 证据和计数口径

- 每项偏差均已在进程正常退出时复现，并用独立数值或精确不变量核验。各条目列出固定代码位置、上游开放记录和修复建议。多个字段受同一原因影响时合并计数。S10 与 S12 是两个仓库各自的解析实现。
- 以实测值减参考值报告有符号差。分数字段保留工具实际打印精度。对 S08 使用可证明的上界，S09 使用固定复合物变换。化学身份、等价数据重排、列投影和几何自比各有不同的适用条件。
- `CRITICAL` 表示常规输出直接丢失身份、共识或整组筛选指标。其余 `HIGH` 项有具体的数值、键级、映射或阈值后果。分级是本次研究判断。未测量真实项目中的发生率、对接分数、全库召回率或最终预测准确度。
- “未检出”按本次检索时仍开放且机制匹配的 issue 或 PR 定义。它不能证明历史上无人提及。仓库全量开放列表和含评论的检索结果分开核对，检索方法见附录 A。

## 2. HEAD 仍可复现且未检出匹配开放记录的偏差

| 编号 | 分级 | 软件 | 主要实测结果 |
|---|---|---|---|
| [S01](#s01) | CRITICAL | Foldseek | 二聚体自比时，五个多聚体字段默认全为零 |
| [S02](#s02) | CRITICAL | MMseqs2 | A3M 小写插入挤掉了真实的末端匹配列 |
| [S03](#s03) | CRITICAL | PyMOL | 二维 SDF 将布洛芬的两个对映体写成同一种未指定构型 |
| [S04](#s04) | HIGH | Foldseek | 精确 TM-score 选项让 RMSD 再除一次长度并开方 |
| [S05](#s05) | HIGH | PyMOL | 厄洛替尼经 mmCIF 往返后，末端炔键变成单键，加氢多出 4 个氢 |
| [S06](#s06) | HIGH | PyMOL | 无显式氢的 MOL2 中，四配位 N.4 的正电荷被丢弃 |
| [S07](#s07) | HIGH | PyMOL | 写出 mmCIF 时以作者编号替代序列位置，2PTC 的三个位置发生碰撞 |
| [S08](#s08) | HIGH | Foldseek | 默认近似 TM-score 超出同一对齐下标准公式允许的上界 |
| [S09](#s09) | HIGH | Foldseek | 多聚体逐链 TM-score 对查询链使用了目标链的距离尺度 |
| [S10](#s10) | HIGH | Foldseek | 同一份 2VB1 的原子行换序，129 个 3Di 字符有 22 个变化 |
| [S11](#s11) | HIGH | MMseqs2 | 提高最低残基占比，反而保留了更多缺口列 |
| [S12](#s12) | HIGH | mkdssp | 备用构象的行序改变 DSSP 主链角与弯曲标注 |
| [S13](#s13) | HIGH | mkdssp | 无关链的末端羰基改变另一条链的 N 端氢键判定 |

<a id="s01"></a>

### S01　二聚体自比时，五个多聚体字段默认全为零

**Severity**　CRITICAL　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/strucclustutils/scoremultimer.cpp:1294–1321`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/scoremultimer.cpp#L1294-L1321)、[`src/strucclustutils/MultimerUtil.h:288–304`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/MultimerUtil.h#L288-L304)、[`src/strucclustutils/structureconvertalis.cpp:1266–1299`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/structureconvertalis.cpp#L1266-L1299)

**Affected Mainstream Workflow & Blast Radius**　`easy-multimersearch --format-output`。下游若要求界面 lDDT、逐链 TM-score 或复合物覆盖率大于零，完全相同的结构也可能被丢弃。复合物整体 TM-score 在本例正常。

**Root Cause**　只有三个阈值之和大于零时才运行 `ComplexFilter`。未计算这些指标时，短记录解析器给双向覆盖率、两个逐链向量和界面 lDDT 填入数值 0，并将记录标为有效。显式请求这些列不会触发计算。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。用 [4HHB](https://www.rcsb.org/structure/4HHB) 的 A、B 两链 ATOM 行生成 `full.pdb`，执行 `foldseek easy-multimersearch full.pdb full.pdb default.tsv default.tmp --threads 1`，须追加脚本 `multi` 中的 `--format-output` 字段。取 `complexassignid=0` 的 A→A、B→B，分别为 141/141 和 146/146。两链间有 56 对 Cα 距离小于 8 Å，界面两侧各有 21、23 个残基。恒等变换下每一对距离误差均为 0。预期双向覆盖率 1、逐链向量均为 `(1,1)`、界面 lDDT 1。实测 `0, 0, "0", "0", 0`，各标量低 1，两个向量还丢失维度。只加 `--multimer-tm-threshold 0.01` 后同一映射返回 `1, 1, "1.000,1.000", "1.000,1.000", 1.000`。

**Upstream Issue Check**　0 matching。[F1](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22interfacelddt%22%20OR%20%22qcomplexcoverage%22%20OR%20%22qchaintms%22%20OR%20%22tchaintms%22&per_page=100)，另核对 197 条开放记录。[#580](https://github.com/steineggerlab/foldseek/issues/580) 讨论旧版不接受该列名，未涉及成功输出零值。

**Minimal Accurate Fix / Guard**　让输出字段决定需要计算哪些量，把指标计算与筛选分开。未计算的量应标记缺失。0.01 只用于本例诊断，该分支还会选择最佳映射，不能用它来无损保留全部候选。

<a id="s02"></a>

### S02　A3M 小写插入挤掉了真实的末端匹配列

**Severity**　CRITICAL　·　**Tool & Version**　MMseqs2 AVX2 `7a7ac87` + HEAD　·　**Mechanism Family**　`M2_index_bounds`

**Upstream HEAD commit**　[`a8315f435f014ecffb2d3db21c107c8532c6f497`](https://github.com/soedinglab/MMseqs2/commit/a8315f435f014ecffb2d3db21c107c8532c6f497)

**Exact Source File:Line**　[`src/util/msa2profile.cpp:251–263`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L251-L263)、[`src/util/msa2profile.cpp:276–290`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L276-L290)、[`src/util/msa2profile.cpp:314–319`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L314-L319)、[`src/util/msa2profile.cpp:400–417`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L400-L417)

**Affected Mainstream Workflow & Blast Radius**　`tar2db → msa2profile --msa-type 1 → profile2consensus`。带插入的同源序列会丢失 C 端信息。此处实测的是 profile 共识变化，影响范围限于经过这一转换的流程。

**Root Cause**　循环把第一条序列的原始长度同时用作其他行的字符扫描上限。小写字母消耗扫描位置，但不写匹配列。余下的尾部未经读取，缺口填充使错误不易察觉。

**Live CPU Reproduction Command/Result**　[`python mm_run.py`](#script-m)（exit 0）。四行、20 个匹配列，3 个非查询行各在第 7 列后插入 `gnpqstvi`。按 [A3M 规则](https://github.com/soedinglab/hh-suite/wiki) 去掉小写后两份矩阵逐字符相等。默认过滤条件相同。无插入共识为 `ACDEFGHIKLMNSYVFLAWS`，有插入共识为 `ACDEFGHIKLMNPQRSTVWY`。每个非查询行都少读 8 个匹配残基，3 行共 24 个。共识第 13–18、20 位变化，合计 7/20，末端 8 列中有 7 列变化。两次 `profile2repseq` 仍返回同一个查询。

**Upstream Issue Check**　0 matching。[M1](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22msa2profile%22%20%22insertions%22&per_page=100)、[M2](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22msa2profile%22%20%22lowercase%22&per_page=100)，另核对 248 条开放记录。[#964](https://github.com/soedinglab/MMseqs2/issues/964) 询问聚类 MSA 中的小写残基，未涉及 profile 末端截断。

**Minimal Accurate Fix / Guard**　先把每行完整解码成匹配列，验证各行列数相等，再按匹配列索引应用首行 mask。对本例这类首行无插入、无点号的 A3M，可先去掉所有小写插入、保留 `-`，检查等长后用 `--msa-type 2`。原始 A3M 应另存。

<a id="s03"></a>

### S03　二维 SDF 将布洛芬的两个对映体写成同一种未指定构型

**Severity**　CRITICAL　·　**Tool & Version**　PyMOL Open-Source 3.2.0a0 + HEAD　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`1b55078c5a7aec6e1bcc5f57daab66dea38bf14a`](https://github.com/schrodinger/pymol-open-source/commit/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a)

**Exact Source File:Line**　[`layer2/ObjectMolecule.cpp:7832–7842`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/ObjectMolecule.cpp#L7832-L7842)、[`layer3/MoleculeExporter.cpp:894–910`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer3/MoleculeExporter.cpp#L894-L910)

**Affected Mainstream Workflow & Blast Radius**　`cmd.load` 读取二维配体库，`cmd.save` 导出筛选子集。若后续按异构 SMILES 去重或生成三维构象，两种原本可区分的输入会失去构型约束。

**Root Cause**　V2000 读取器读取了键立体字段，却没有存储楔线方向。写入器把该字段固定写为 0。原子立体字段不足以恢复这里使用的二维定向键。

**Live CPU Reproduction Command/Result**　[`python pymol_run.py`](#script-p)（exit 0）。用 RDKit 生成仅手性相反的两份二维 V2000 SDF，独立回读确认原子 8（从 0 计）分别为 S 和 R。每份用 `cmd.load("input.sdf","lig")` 和 `cmd.save("return.sdf","lig")` 往返。RDKit 对两份输出都给出 `(8, "?")`，异构 SMILES 同为 `CC(C)Cc1ccc(C(C)C(=O)O)cc1`。有指定构型的中心由 2 降至 0，独立结构标识由 2 降至 1。没有观测到 R 与 S 互换。

**Upstream Issue Check**　0 matching。[P1](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22V2000%22%20OR%20%22wedge%22%20OR%20%22chirality%22%20OR%20%22stereochemistry%22&per_page=100)，另核对 96 条开放记录。本次搜索未命中候选。

**Minimal Accurate Fix / Guard**　用原始 SDF 的连接表和立体标记导出选中的分子。需要更新坐标时先验证原子映射，再重新生成定向键并独立比对 CIP 标签。不能把已有三维坐标可推断的立体信息外推到二维输入。

<a id="s04"></a>

### S04　精确 TM-score 选项让 RMSD 再除一次长度并开方

**Severity**　HIGH　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M3_formula_lut`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/strucclustutils/structureconvertalis.cpp:1164–1168`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/structureconvertalis.cpp#L1164-L1168)、[`src/commons/TMaligner.cpp:186–201`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/commons/TMaligner.cpp#L186-L201)、[`lib/tmalign/TMalign.cpp:191–202`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L191-L202)、[`lib/tmalign/Kabsch.h:700–704`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/Kabsch.h#L700-L704)、[`lib/tmalign/Kabsch.h:743–744`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/Kabsch.h#L743-L744)

**Affected Mainstream Workflow & Blast Radius**　`easy-search --exact-tmscore 1 --format-output ...,rmsd` 和对应的 `convertalis`。例如以 0.5 Å 为阈值，本例会将超出阈值的构象判为通过。

**Root Cause**　AVX2 路径的 `KabschFast` 返回均方根，`computeExactTMscore` 第 189 行又执行 `sqrt(rmsd0 / n_ali8)`。返回值已不具备 RMSD 的量纲。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。提取 [1L2Y](https://www.rcsb.org/structure/1L2Y) 第 1 和第 10 个 MODEL 的 ATOM 行，两次 CIGAR 都为 `20M`。对 20 对 Cα 去中心化，用双精度 SVD 和正行列式旋转独立求得 0.814408039759 Å。默认列为 0.8144，`--exact-tmscore 1` 列为 0.2018，偏差 −0.612608039759 Å，约低 75.22%。对参考值计算 `sqrt(0.814408039759/20)` 为 0.201792968133，与四位有效数字输出一致。

**Upstream Issue Check**　0 matching。[F2](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22exact-tmscore%22%20%22rmsd%22&per_page=100)，另核对 197 条开放记录。[#340](https://github.com/steineggerlab/foldseek/issues/340) 是缺少回溯，[#416](https://github.com/steineggerlab/foldseek/issues/416) 是对齐长度归一化。[#556](https://github.com/steineggerlab/foldseek/issues/556) 涉及 HTML 渲染，未报告此开关下的二次开方。

**Minimal Accurate Fix / Guard**　统一 `KabschFast` 的快速与回退路径返回单位。快速路径可直接使用已归一化的 RMSD。使用者可从 CIGAR 取出匹配列并用独立 Kabsch 计算，禁止对返回值盲目反推。

<a id="s05"></a>

### S05　厄洛替尼经 mmCIF 往返后，末端炔键变成单键，加氢多出 4 个氢

**Severity**　HIGH　·　**Tool & Version**　PyMOL Open-Source 3.2.0a0 + HEAD　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`1b55078c5a7aec6e1bcc5f57daab66dea38bf14a`](https://github.com/schrodinger/pymol-open-source/commit/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a)

**Exact Source File:Line**　[`layer3/MoleculeExporter.cpp:750–766`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer3/MoleculeExporter.cpp#L750-L766)、[`layer3/MoleculeExporter.cpp:509–518`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer3/MoleculeExporter.cpp#L509-L518)、[`layer1/SettingInfo.h:821`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer1/SettingInfo.h#L821)

**Affected Mainstream Workflow & Blast Radius**　从带键级的三维配体导出坐标，再载回 PyMOL 执行 `cmd.h_add`。本例错误已从文件转移到实际分子组成，可影响后续原子分型和构象处理。

**Root Cause**　普通 mmCIF 导出器排除全部键，结束时清空键表，没有为非标准配体写 `_chem_comp_bond`。重新读入时几何推断未恢复 C≡C。PDB 的独立对比说明默认 `pdb_conect_nodup=1` 也会把重复连接折叠，标准 PDB 本身缺少通用键级字段。两条路径只计一个配体往返风险。

**Live CPU Reproduction Command/Result**　[`python pymol_run.py`](#script-p)（exit 0）。脚本以 [erlotinib](https://pubchem.ncbi.nlm.nih.gov/compound/Erlotinib) 游离碱连接图生成固定种子三维 SDF，去显式氢，设置唯一原子名。RDKit 参考为 29 个重原子、31 条键、末端键级 3、23 H。`cmd.save("via.cif","lig") → cmd.load → cmd.h_add("after")` 后仍为 29/31，但 C1–C2 键级为 1（−2），27 H（+4）。默认 PDB 同样为 1 和 27。SDF 对照为 3 和 23。仅在本组 PyMOL PDB 往返中，关闭 `pdb_conect_nodup` 也恢复到 3 和 23。

**Upstream Issue Check**　0 matching。[P4](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22bond%20order%22%20OR%20%22conect%22%20OR%20%22alkyne%22&per_page=100)，另核对 96 条开放记录。搜索未命中。源码明确留有导出键类别的 TODO，不能据此推断维护者从未注意到。

**Minimal Accurate Fix / Guard**　保留原始 SDF 作为化学拓扑来源，按原子映射更新坐标。入库前核对键级与分子式。若要在 mmCIF 中保留键级，写入按组分和原子名索引的 `_chem_comp_bond.value_order`，并验证接收端会读取该类别。

<a id="s06"></a>

### S06　无显式氢的 MOL2 中，四配位 N.4 的正电荷被丢弃

**Severity**　HIGH　·　**Tool & Version**　PyMOL Open-Source 3.2.0a0 + HEAD　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`1b55078c5a7aec6e1bcc5f57daab66dea38bf14a`](https://github.com/schrodinger/pymol-open-source/commit/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a)

**Exact Source File:Line**　[`layer2/ObjectMolecule.cpp:8088–8124`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/ObjectMolecule.cpp#L8088-L8124)、[`layer2/ObjectMolecule.cpp:8911–8913`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/ObjectMolecule.cpp#L8911-L8913)、[`layer2/Mol2Typing.cpp:149–154`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/Mol2Typing.cpp#L149-L154)

**Affected Mainstream Workflow & Blast Radius**　重原子配体库的 MOL2 读入、按形式电荷选择原子或再导出。只要结构里没有显式氢，该路径会漏掉这里可明确判断的季铵正电中心。

**Root Cause**　函数先扫描整个对象是否有氢。无氢时在第 8102 行直接返回，因而跳过下方已实现的 `N.4 → +1` 分支。MOL2 部分电荷列与 `formal_charge` 含义不同，本测试只看后者。

**Live CPU Reproduction Command/Result**　[`python pymol_run.py`](#script-p)（exit 0）。输入为乙酰胆碱 `C[N+](C)(C)CCOC(=O)C`。氮与 4 个碳成单键，形式电荷为 +1。`cmd.save("via.mol2","lig")` 后实查文件中有一个 `N.4`。无显式氢版本重载后 9 条重原子键仍在，`sum(a.formal_charge)` 为 0（−1 e）。同一分子保留显式氢时，重载后为 +1 e。

**Upstream Issue Check**　0 matching。[P2](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22N.4%22%20OR%20%22quaternary%22%20OR%20%22mol2%22&per_page=100)，另核对 96 条开放记录。[#208](https://github.com/schrodinger/pymol-open-source/issues/208) 是 attach 几何参数，[#178](https://github.com/schrodinger/pymol-open-source/issues/178) 是程序启动失败。

**Minimal Accurate Fix / Guard**　把明确的四个重原子单键且类型为 `N.4` 的季铵判定放在无氢早退之前。对于需要知道氢数才能判定的其他原子，继续保留原保护条件。

<a id="s07"></a>

### S07　写出 mmCIF 时以作者编号替代序列位置，2PTC 的三个位置发生碰撞

**Severity**　HIGH　·　**Tool & Version**　PyMOL Open-Source 3.2.0a0 + HEAD　·　**Mechanism Family**　`M2_index_bounds`

**Upstream HEAD commit**　[`1b55078c5a7aec6e1bcc5f57daab66dea38bf14a`](https://github.com/schrodinger/pymol-open-source/commit/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a)

**Exact Source File:Line**　[`layer2/CifMoleculeReader.cpp:1158–1173`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/CifMoleculeReader.cpp#L1158-L1173)、[`layer2/CifMoleculeReader.cpp:1316–1321`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer2/CifMoleculeReader.cpp#L1316-L1321)、[`layer3/MoleculeExporter.cpp:704–721`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer3/MoleculeExporter.cpp#L704-L721)、[`layer3/MoleculeExporter.cpp:736–747`](https://github.com/schrodinger/pymol-open-source/blob/1b55078c5a7aec6e1bcc5f57daab66dea38bf14a/layer3/MoleculeExporter.cpp#L736-L747)

**Affected Mainstream Workflow & Blast Radius**　用 PyMOL 导出复合物，再按 `(label_asym_id,label_seq_id)` 合并聚合物序列、残基分数和结构注释。含插入码或作者编号与序列位置不同的结构会发生错误关联。

**Root Cause**　默认读取优先使用 `auth_seq_id` 赋值给 `resv`。写出时却将 `resv` 填进 `label_seq_id`，且不单独写 `auth_seq_id`。按 [wwPDB 的 label_seq_id 定义](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_seq_id.html)，该字段关联聚合物序列位置。保留下来的插入码不能修复两字段组成的连接键。

**Live CPU Reproduction Command/Result**　[`python pymol_run.py`](#script-p)（exit 0）。`cmd.load("2PTC.cif","complex1") → cmd.save("out.cif","complex1")`。以 [2PTC 原始 mmCIF](https://files.rcsb.org/download/2PTC.cif) 为准，Gemmi 先限定 `label_atom_id=CA` 且 `type_symbol=C` 排除钙离子，再按标签链、残基名及 Cα 三坐标逐一匹配，281/281 唯一对应。223 个序列键改变，唯一键 281→278。标签链 A 的 164/165、169/170、198/199 分别变为 184/184、188/188、221/221。实际 Cα 仍有 281 个。损失发生在按键合并时。

**Upstream Issue Check**　0 matching。[P3](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22label_seq_id%22%20OR%20%22insertion%20code%22%20OR%20%22inscode%22&per_page=100)，另核对 96 条开放记录。搜索未命中。与去重表中的 US-align 编号匹配问题分属不同软件和处理步骤。

**Minimal Accurate Fix / Guard**　保留并分别写出标签序号及作者序号。对选择子集也沿用原来的标签位置。现阶段用原文件的作者链、编号、插入码和组分恢复映射，并要求一一对应后再合并。

<a id="s08"></a>

### S08　默认近似 TM-score 超出同一对齐下标准公式允许的上界

**Severity**　HIGH　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M3_formula_lut`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/commons/TMaligner.cpp:89–103`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/commons/TMaligner.cpp#L89-L103)、[`lib/tmalign/TMalign.cpp:33–58`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L33-L58)、[`lib/tmalign/TMalign.cpp:115–118`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L115-L118)、[`lib/tmalign/TMalign.cpp:471–472`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L471-L472)、[`lib/tmalign/TMalign.cpp:619–623`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L619-L623)、[`lib/tmalign/TMalign.cpp:1371–1378`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L1371-L1378)

**Affected Mainstream Workflow & Blast Radius**　短肽的 `qtmscore`、`ttmscore` 阈值筛选。Foldseek 标明默认是近似算法。这里量化的是与标准距离尺度的系统差异，尤其是把近似输出当作标准 TM-score 时的误判。

**Root Cause**　近似分支分别获得标准尺度分数和搜索尺度分数，再取较大者。L=20 时搜索尺度为 `1.24 × ∛5 − 1.8 + 0.8 = 1.120370174 Å`，最终尺度应为 0.5 Å。放大尺度会抬高同一非零距离的贡献。这与 ISS01 的分母错误无关。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。1L2Y 第 1、10 个模型，固定 `20M`，两侧长度均为 20。默认 `qtmscore=ttmscore=0.8773`。对原始 Cα 坐标用下方距离约束计算，任意刚体变换下标准分数均 ≤0.817353198，打印值至少高 0.059946802。`--exact-tmscore 1` 给 0.6896，差 0.1877。以 0.85 为阈值，默认结果通过，标准同对齐分数必然不通过。这里没有假设精确选项能找到全局最大值。另将两种模式改为 `--coord-store-mode 1` 的浮点坐标存储，四个 TM-score 和两个 RMSD 打印值全部不变。

**Upstream Issue Check**　0 matching。[F3](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22d0%22%20OR%20%22d_0%22%20OR%20%22distance%20scale%22&per_page=100)，另核对 197 条开放记录。搜索未命中距离尺度相关项。[#598](https://github.com/steineggerlab/foldseek/issues/598) 和 [#547](https://github.com/steineggerlab/foldseek/issues/547) 讨论网页上的不同分数，未指向此数值机制。

**Minimal Accurate Fix / Guard**　允许用较大的尺度搜索变换，但比较候选前须按相同的最终尺度重新计分。需要标准分数时使用精确选项并独立计算 RMSD，参见 S04。

<a id="s09"></a>

### S09　多聚体逐链 TM-score 对查询链使用了目标链的距离尺度

**Severity**　HIGH　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M3_formula_lut`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/strucclustutils/scoremultimer.cpp:837–845`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/scoremultimer.cpp#L837-L845)、[`src/strucclustutils/scoremultimer.cpp:921–941`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/scoremultimer.cpp#L921-L941)、[`src/strucclustutils/scoremultimer.cpp:968–978`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/scoremultimer.cpp#L968-L978)、[`README.md:350–356`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/README.md#L350-L356)

**Affected Mainstream Workflow & Blast Radius**　部分结构与全长复合物的 `easy-multimersearch --cov-mode 2 --chain-tm-threshold`。本项量化实际放行的链匹配，和 S01 默认未计算字段分开验证。

**Root Cause**　代码仅按 `dbChainLengths[qidx]` 计算一个 d₀。同一分子求和只在最后分别除以查询和目标长度。对长度差异大的链，查询分数与按查询长度定义的 TM-score 不一致，且直接用于阈值判断。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。以 4HHB A/B 为目标，查询保留 A 链和 B 链前 35 个残基，B 整体沿 x 平移 3 Å。这是由实验坐标构造的几何对照。`--cov-mode 2 --chain-tm-threshold 0.80` 下两链均被返回。B 对齐为 1–35 对 1–35。按输出 `complexu,complext` 把目标变到查询系，用原始坐标计算，查询尺度 d₀(35)=1.565878 Å，查询得分 0.565764671。实报 0.913（+0.347235329），错误通过 0.80。改用 d₀(146)=4.497654 Å 得 0.912597123，打印为 0.913。目标侧参考 0.218773283，实报 0.219。此比较固定输出变换。

**Upstream Issue Check**　0 matching。[F1](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22interfacelddt%22%20OR%20%22qcomplexcoverage%22%20OR%20%22qchaintms%22%20OR%20%22tchaintms%22&per_page=100)，另核对 197 条开放记录。[#580](https://github.com/steineggerlab/foldseek/issues/580) 是旧版本字段支持问题。[#608](https://github.com/steineggerlab/foldseek/issues/608) 是交换方向后链数变化，未讨论这一尺度误用。

**Minimal Accurate Fix / Guard**　对同一复合物变换的残差，用每侧各自的链长计算 d₀ 和分母，分别求和。修复前宽松保留候选，在外部用导出的复合物变换重算两侧分数再筛选。

<a id="s10"></a>

### S10　同一份 2VB1 的原子行换序，129 个 3Di 字符有 22 个变化

**Severity**　HIGH　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/strucclustutils/GemmiWrapper.cpp:829–875`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/GemmiWrapper.cpp#L829-L875)、[`src/strucclustutils/GemmiWrapper.cpp:877–885`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/GemmiWrapper.cpp#L877-L885)、[`src/strucclustutils/structcreatedb.cpp:327–333`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/structcreatedb.cpp#L327-L333)

**Affected Mainstream Workflow & Blast Radius**　`createdb` 产生的结构字母表进入结构检索与聚类预过滤。仅调整文件顺序就会改变检索输入。本例实测字母表、RMSD 和 lDDT 变化，没有据此推算全库漏检率。

**Root Cause**　`first_conformer()` 控制残基遍历。内部仍按出现顺序遍历每条原子记录，对同名 CA、CB、N、C 反复赋值，最后一条获选。没有按 altloc 做一致的构象解析。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。以 [2VB1.cif](https://files.rcsb.org/download/2VB1.cif) 为原件，只反转连续同一原子各备选位置的行序，程序断言全部原子行的多重集不变。分别执行 `foldseek createdb`，再以 `easy-search` 互比。按固定构象选择规则，两份输入应得到 0 个不同的结构字母。实测氨基酸序列 0/129 差异，`_ss` 的 3Di 字符 22/129 不同（17.05%）。对齐仍为 `129M`，RMSD 0.2070 Å、lDDT 0.9935，距理想值分别为 +0.2070 和 −0.0065。用 2VB1 的 PDB ATOM 行作同样检查也得到 22/129。

**Upstream Issue Check**　0 matching。[F4](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22altloc%22%20OR%20%22label_alt_id%22%20OR%20%22alternate%20conformer%22&per_page=100)，另核对 197 条开放记录。搜索未命中。链顺序问题 [#639](https://github.com/steineggerlab/foldseek/issues/639) 涉及不同的输入变化。

**Minimal Accurate Fix / Guard**　在建库前按残基选择一个有完整主链的构象，保留空 altloc 的共有原子，按占有率及固定的同分规则选择其余原子。对每个残基检查 CA、N、C 各自唯一，查询库和目标库共用这一规则。

<a id="s11"></a>

### S11　提高最低残基占比，反而保留了更多缺口列

**Severity**　HIGH　·　**Tool & Version**　MMseqs2 AVX2 `7a7ac87` + HEAD　·　**Mechanism Family**　`M3_formula_lut`

**Upstream HEAD commit**　[`a8315f435f014ecffb2d3db21c107c8532c6f497`](https://github.com/soedinglab/MMseqs2/commit/a8315f435f014ecffb2d3db21c107c8532c6f497)

**Exact Source File:Line**　[`src/commons/Parameters.cpp:128–129`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/commons/Parameters.cpp#L128-L129)、[`src/util/msa2profile.cpp:335–364`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L335-L364)、[`src/util/msa2profile.cpp:366–376`](https://github.com/soedinglab/MMseqs2/blob/a8315f435f014ecffb2d3db21c107c8532c6f497/src/util/msa2profile.cpp#L366-L376)

**Affected Mainstream Workflow & Blast Radius**　`msa2profile --match-mode 1 --match-ratio` 批量构建 profile。调整非默认阈值会改变序列长度及后续所有列的位置。这里的例子没有小写插入，与 S02 相互独立。

**Root Cause**　帮助说明把参数定义为最低残基比例，代码却以 `gap/(res+gap) > matchRatio` 决定丢弃，实际为最高缺口比例。内部列权重即使不等，最低残基比例提高时可接受的列集合也绝不应扩大。

**Live CPU Reproduction Command/Result**　[`python mm_run.py`](#script-m)（exit 0）。两行均为 20 列，首行 `ACDEFGHIKLMNPQRSTVWY`，次行 `ACDEFG--------RSTVWY`。8 个内部列占有率各为 1/2，另外 12 列全满。按命令定义，阈值 0.2 应保留 20 列，0.8 应保留 12 列。实测 `profile2consensus` 和 `profile2repseq` 在 0.2 时均仅 12 列（−8），在 0.8 时均有 20 列（+8）。0.5 时均有 20 列。由 0.2 提到 0.8 的变化方向和预期相反。

**Upstream Issue Check**　0 matching。[M3](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22match-ratio%22&per_page=100)，另核对 248 条开放记录。[#547](https://github.com/soedinglab/MMseqs2/issues/547) 仅以默认 0.5 讨论伪计数。

**Minimal Accurate Fix / Guard**　对非空加权分母，以 `res/(res+gap) < matchRatio` 决定丢弃。当前实现如需加权残基比例至少 r，传 `1-r`。若要求严格的未加权占有率，应先自行选列，尤其注意终端缺口的处理。

<a id="s12"></a>

### S12　备用构象的行序改变 DSSP 主链角与弯曲标注

**Severity**　HIGH　·　**Tool & Version**　mkdssp 4.6.1　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62`](https://github.com/PDB-REDO/dssp/commit/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62)

**Exact Source File:Line**　[`libdssp/src/dssp.cpp:289–337`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L289-L337)、[`libdssp/src/dssp.cpp:1443–1454`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L1443-L1454)、[`libdssp/src/dssp.cpp:1504–1542`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L1504-L1542)、[`libdssp/src/dssp.cpp:1162–1166`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L1162-L1166)

**Affected Mainstream Workflow & Blast Radius**　用高分辨率晶体结构构建 φ/ψ 统计或二级结构标签。文件保留了全部坐标与占有率，重排后却会给相同物理结构分配不同的几何标签。

**Root Cause**　读取器记录最初的 alt ID，后续每个同名主链原子都覆盖前值，未按该 ID 筛选。二面角和 κ 弯曲角随获选坐标变化，κ 大于 70° 时设置弯曲标志。

**Live CPU Reproduction Command/Result**　[`python dssp_run.py`](#script-d)（exit 0）。`mkdssp` 处理 2VB1 原始 mmCIF 与同一原子组内行序反转的副本。两次都是 129 行，51/129 个残基的 φ 或 ψ 打印值改变。A85 和 A88 的 `S` 变为空白，κ 分别为 70.8°→68.8° 和 71.0°→66.8°。A103 的 ψ 从 142.0° 变为 −2.5°，相差 144.5°。用 Gemmi 对 N–CA–C–N(+1) 独立求角，A 构象为 −2.452045°，B 为 141.996390°，该位点占有率分别为 0.47 与 0.53。两种角各自符合一个真实构象，错误在于行序决定选择，等价重排预期变化为 0。

**Upstream Issue Check**　0 matching。[D1](https://api.github.com/search/issues?q=repo%3APDB-REDO%2Fdssp%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22altloc%22%20OR%20%22energy%22%20OR%20%22chain%20break%22&per_page=100)，另核对 2 条开放记录。全部开放记录仅 [#114](https://github.com/PDB-REDO/dssp/issues/114) 和 [#115](https://github.com/PDB-REDO/dssp/issues/115)，分别是 Python 构建和 README。

**Minimal Accurate Fix / Guard**　先按选定的物理构象生成单构象输入，保留共用原子。需要描述异质性时分别计算并报告，禁止把任意行序当作权重。

<a id="s13"></a>

### S13　无关链的末端羰基改变另一条链的 N 端氢键判定

**Severity**　HIGH　·　**Tool & Version**　mkdssp 4.6.1　·　**Mechanism Family**　`M1_state_order`

**Upstream HEAD commit**　[`a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62`](https://github.com/PDB-REDO/dssp/commit/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62)

**Exact Source File:Line**　[`libdssp/src/dssp.cpp:1463–1498`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L1463-L1498)、[`libdssp/src/dssp.cpp:1524–1532`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L1524-L1532)、[`libdssp/src/dssp.cpp:388–404`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L388-L404)、[`libdssp/src/dssp.cpp:726–746`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L726-L746)、[`libdssp/src/dssp.cpp:825–826`](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/libdssp/src/dssp.cpp#L825-L826)

**Affected Mainstream Workflow & Blast Radius**　多链复合物的 DSSP 氢键图与链端结构分析。链的排列顺序可以制造一个越过 −0.5 kcal/mol 识别阈值的供体。此项仅证明氢键输出改变，本例的最终二级结构字母未改变。

**Root Cause**　程序识别出链断点，仍按向量顺序设置 `mPrev`，并在连续性检查之前调用 `assignHydrogen()`。虚拟 H 沿前一残基的 C−O 单位向量放置。前一个残基可能在完全独立的链上。

**Live CPU Reproduction Command/Result**　[`python dssp_run.py`](#script-d)（exit 0）。仅将 [4HHB.cif](https://files.rcsb.org/download/4HHB.cif) 的 `_pdbx_poly_seq_scheme` 按链倒序分组，链内次序、原子表和链标识均不变。原排列中 B1 的最强供体项为 `78,-0.2`，倒序变为 `77,-2.4`，能量列变化 −2.2 kcal/mol，且受体改变。后者指向 B78。A141、C141 的羰基 C 到 B1 N 分别相距 39.987105 和 35.059754 Å。对固定的 B1→B78，用原子坐标及 DSSP 静电式独立计算，分别借用 A141、C141 的方向得到 +0.879431 与 −2.439572 kcal/mol。采用程序自身无前驱时 H=N 的约定则两次均为 0。后者是算法边界参考，不能解释为真实物理氢键能量。

**Upstream Issue Check**　0 matching。[D1](https://api.github.com/search/issues?q=repo%3APDB-REDO%2Fdssp%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22altloc%22%20OR%20%22energy%22%20OR%20%22chain%20break%22&per_page=100)，另核对 2 条开放记录。开放记录 [#114](https://github.com/PDB-REDO/dssp/issues/114)、[#115](https://github.com/PDB-REDO/dssp/issues/115) 均不匹配。

**Minimal Accurate Fix / Guard**　当 `mChainBreak` 表示新链或断点时，禁止用前一记录构建 H。仅在有连续肽键的残基上调用对应构建逻辑。使用者可屏蔽链端缺失前驱的虚拟供氢项，避免拆链计算导致真实链间接触丢失。

## 3. 已跟踪项和安装版独有项

### 已有上游开放记录（open_upstream_issue）

<a id="iss01"></a>

### ISS01　全长自比的 alntmscore 超过 1

**Severity**　HIGH　·　**Tool & Version**　Foldseek AVX2（HEAD）　·　**Mechanism Family**　`M2_index_bounds`

**Upstream HEAD commit**　[`1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3`](https://github.com/steineggerlab/foldseek/commit/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3)

**Exact Source File:Line**　[`src/strucclustutils/structureconvertalis.cpp:1148–1163`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/src/strucclustutils/structureconvertalis.cpp#L1148-L1163)、[`lib/tmalign/TMalign.cpp:1418–1423`](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/lib/tmalign/TMalign.cpp#L1418-L1423)

**Affected Mainstream Workflow & Blast Radius**　`easy-search`、`convertalis` 生成按对齐长度归一化的 TM-score。短的高相似度命中受相对影响更大，后续以 1 为上限的筛查可能错误剔除完美匹配。

**Root Cause**　以两个闭区间的终点减起点的较小值作归一化长度，少算一个位置。此例两端都是 1–46，传入 45。伴随 d₀ 变化，有偏离或含缺口的对齐不宜统一按比例换算。

**Live CPU Reproduction Command/Result**　[`python fold_run.py`](#script-f)（exit 0）。`foldseek easy-search 1CRN.pdb 1CRN.cif self1.tsv self1.tmp --threads 1`，须追加脚本 `search` 中的 `--format-output` 字段。独立坐标核验最大分量差 0 Å，`46M` 无缺口，理想值为 1。程序输出 `alntmscore=1.022`（+0.022），与 46/45=1.022222… 的打印精度相符。8 线程相同。`qtmscore` 和 `ttmscore` 均为 1。

**Upstream Issue Check**　匹配 1 个 issue、1 个 PR。[F5](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22alntmscore%22%20%22exceeding%22&per_page=100)，另核对 197 条开放记录。`open_upstream_issue`。直接匹配 [#416](https://github.com/steineggerlab/foldseek/issues/416) 和修复 [PR #640](https://github.com/steineggerlab/foldseek/pull/640)，两条记录在核验时均开放，按一个根因计数。

**Minimal Accurate Fix / Guard**　按两个闭区间分别计算 `end - start + 1`，再取较小值。对全长等长无缺口自比，可用按全长归一化的两列交叉核验。不要直接截断大于 1 的数值。

### 仅安装版本存在且 HEAD 已修复（installed_fixed_head）

**0 项。** 本轮未取得同时满足独立参考、安装版复现和 HEAD 修复证据的条目。

## 4. 四组独立参考对照（NEG）

每组均退出 0。对照只覆盖列出的字段和条件。出现其他偏差的同一文件仍可用于验证独立计算路径。

| 编号 | 命令及参考 | 实测值与判据 |
|---|---|---|
| NEG01 · PyMOL | `python pymol_run.py`。把 1CRN 的 46 个 Cα 平移 (3,4,0) Å，解析距离为 5 Å，刚体最优 RMSD 为 0。另设单球半径 1.7 Å、探针 1.4 Å，`dot_solvent=1, dot_density=4`。 | `rms_cur=5.0`，`rms=0.0`，`pair_fit=0.0`，拟合后 `rms_cur=0.0`。单球 SASA 为 120.762748718 Å²，与 4π(1.7+1.4)² = 120.762821604 Å² 相差 0.000072886 Å²，小于 0.001 Å²。 |
| NEG02 · Foldseek | `python fold_run.py`。独立解析 1CRN 的 PDB 和 mmCIF，46 对 Cα 最大坐标分量差为 0 Å。有 688 对距离小于 15 Å 的无序 Cα 对，每对误差为 0。 | 1、8 线程输出行相同。`46M`，`qtmscore=ttmscore=lddt=1.000`，三列误差均为 0。本对照不涵盖 `alntmscore`，见 ISS01。自比 RMSD 打印为 0.007292 Å，未将其列为零误差对照。 |
| NEG03 · MMseqs2 | `python mm_run.py`。76 aa 序列与自身、已知插入和缺失序列比对。独立按首行长度构造预期字符串。 | 自比 76/76，`76M`，100.000%，双侧覆盖率 1.000。`result2msa --msa-format-mode 6` 在第 30 个残基后精确输出 `agq`，缺失行为 `---`，两行投影后均为 76 列。三个命令 `easy-search`、`easy-linclust`、`easy-cluster` 的 1、8 线程输出分别逐字节相同，各 4 行。 |
| NEG04 · mkdssp | `python dssp_run.py --control`。mkdssp 输入 1CRN.cif，Gemmi 直接从 1CRN.pdb 坐标独立求 45 个 φ、45 个 ψ，从 PDB SSBOND 取配对真值。 | 46 个残基。最大绝对角误差 φ 0.049088032°、ψ 0.049131950°，全部落在一位小数的 0.05° 舍入范围内。二硫键 (3,40)、(4,32)、(16,26) 全部匹配，多报与漏报均为 0。正式对照两版的 stderr 均为 0 字节。 |

### 覆盖边界

PyMOL 在上述刚体拟合后，对 1CRN 的 `align` 和 `super` 都输出 46 对、0 Å，`cealign` 输出 40 对、约 7.54×10⁻⁷ Å。另抽查 `select`、`distance`、`symexp` 与 1D3Z 多模型往返。该 PyMOL 安装没有直接的 `cmd.mutate` 属性。未验证 GUI 突变向导。

Foldseek 还抽查了 `easy-cluster` 及 `createdb` 的 PDB/mmCIF 配对。1A8O、1D3Z、2PTC、1FAT 各自两格式生成的氨基酸与 3Di 数据文件逐字节一致。1A8O 的 MSE 起始位置编码为 M，1D3Z 得到 10 条各 76 aa 的记录。两格式一致不能排除共同偏差。MMseqs2 对含 `UOBZX*` 的行使用缩减字母表，未将字母表策略单独计为缺陷。

另运行 mkdssp 的 PDB 直读。1CRN 的 PDB 与 mmCIF 在 46 个残基的经典输出第 14–115 列有 0 处行差异。PDB 直读会先打印一次 mmCIF 试解析失败，再成功回退到 PDB 读取，见 [mkdssp.cpp L141–157](https://github.com/PDB-REDO/dssp/blob/a8bd82c3178a3bc78b2c630e13a3dc9578ae2e62/src/mkdssp.cpp#L141-L157)。这条额外的格式比较不作为静默偏差或第五个对照。未系统覆盖所有修饰残基、环肽、配对 MSA、所有参数组合或可选 HH-suite。

## 附录 A　开放记录核验

检索日期为 2026-12-31 UTC。通过 GitHub REST `GET /repos/{owner}/{repo}/issues?state=open&per_page=100&page=N` 翻页到不足 100 条为止。该接口同时返回 issue 和 PR，用 `pull_request` 字段区分。四库共 543 条唯一仓库内记录，含 46 个 PR。扫描标题和正文，包括字段名、函数名、同义词与输入格式。对相邻问题逐项核对触发条件和输出。另用 `GET /search/issues` 检查标题、正文和评论，限定 `repo:OWNER/REPO is:open in:title,body,comments`，不按 issue 或 PR 类型排除记录。下表链接保留检索条件，未来点击会反映当时的实时结果。

| 索引 | 仓库 | 关键词 | 搜索返回的候选，含误匹配 | 判定 |
|---|---|---|---|---|
| [P1](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22V2000%22%20OR%20%22wedge%22%20OR%20%22chirality%22%20OR%20%22stereochemistry%22&per_page=100) | [PyMOL（96 条，含 9 PR）](https://api.github.com/repos/schrodinger/pymol-open-source/issues?state=open&per_page=100&page=1) | `"V2000" OR "wedge" OR "chirality" OR "stereochemistry"` | 0 | 0 匹配 |
| [P2](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22N.4%22%20OR%20%22quaternary%22%20OR%20%22mol2%22&per_page=100) | [PyMOL（96 条，含 9 PR）](https://api.github.com/repos/schrodinger/pymol-open-source/issues?state=open&per_page=100&page=1) | `"N.4" OR "quaternary" OR "mol2"` | [#208](https://github.com/schrodinger/pymol-open-source/issues/208)、[#178](https://github.com/schrodinger/pymol-open-source/issues/178) | 0 匹配 |
| [P3](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22label_seq_id%22%20OR%20%22insertion%20code%22%20OR%20%22inscode%22&per_page=100) | [PyMOL（96 条，含 9 PR）](https://api.github.com/repos/schrodinger/pymol-open-source/issues?state=open&per_page=100&page=1) | `"label_seq_id" OR "insertion code" OR "inscode"` | 0 | 0 匹配 |
| [P4](https://api.github.com/search/issues?q=repo%3Aschrodinger%2Fpymol-open-source%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22bond%20order%22%20OR%20%22conect%22%20OR%20%22alkyne%22&per_page=100) | [PyMOL（96 条，含 9 PR）](https://api.github.com/repos/schrodinger/pymol-open-source/issues?state=open&per_page=100&page=1) | `"bond order" OR "conect" OR "alkyne"` | 0 | 0 匹配 |
| [F1](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22interfacelddt%22%20OR%20%22qcomplexcoverage%22%20OR%20%22qchaintms%22%20OR%20%22tchaintms%22&per_page=100) | [Foldseek（197 条，含 5 PR）](https://api.github.com/repos/steineggerlab/foldseek/issues?state=open&per_page=100&page=1) | `"interfacelddt" OR "qcomplexcoverage" OR "qchaintms" OR "tchaintms"` | [#580](https://github.com/steineggerlab/foldseek/issues/580) | 0 匹配 |
| [F2](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22exact-tmscore%22%20%22rmsd%22&per_page=100) | [Foldseek（197 条，含 5 PR）](https://api.github.com/repos/steineggerlab/foldseek/issues?state=open&per_page=100&page=1) | `"exact-tmscore" "rmsd"` | [#340](https://github.com/steineggerlab/foldseek/issues/340)、[#416](https://github.com/steineggerlab/foldseek/issues/416) | 0 匹配 |
| [F3](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22d0%22%20OR%20%22d_0%22%20OR%20%22distance%20scale%22&per_page=100) | [Foldseek（197 条，含 5 PR）](https://api.github.com/repos/steineggerlab/foldseek/issues?state=open&per_page=100&page=1) | `"d0" OR "d_0" OR "distance scale"` | 0 | 0 匹配 |
| [F4](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22altloc%22%20OR%20%22label_alt_id%22%20OR%20%22alternate%20conformer%22&per_page=100) | [Foldseek（197 条，含 5 PR）](https://api.github.com/repos/steineggerlab/foldseek/issues?state=open&per_page=100&page=1) | `"altloc" OR "label_alt_id" OR "alternate conformer"` | 0 | 0 匹配 |
| [F5](https://api.github.com/search/issues?q=repo%3Asteineggerlab%2Ffoldseek%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22alntmscore%22%20%22exceeding%22&per_page=100) | [Foldseek（197 条，含 5 PR）](https://api.github.com/repos/steineggerlab/foldseek/issues?state=open&per_page=100&page=1) | `"alntmscore" "exceeding"` | [PR #640](https://github.com/steineggerlab/foldseek/pull/640) | ISS01，PR 引用 #416 |
| [M1](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22msa2profile%22%20%22insertions%22&per_page=100) | [MMseqs2（248 条，含 31 PR）](https://api.github.com/repos/soedinglab/MMseqs2/issues?state=open&per_page=100&page=1) | `"msa2profile" "insertions"` | 0 | 0 匹配 |
| [M2](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22msa2profile%22%20%22lowercase%22&per_page=100) | [MMseqs2（248 条，含 31 PR）](https://api.github.com/repos/soedinglab/MMseqs2/issues?state=open&per_page=100&page=1) | `"msa2profile" "lowercase"` | 0 | 0 匹配 |
| [M3](https://api.github.com/search/issues?q=repo%3Asoedinglab%2FMMseqs2%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22match-ratio%22&per_page=100) | [MMseqs2（248 条，含 31 PR）](https://api.github.com/repos/soedinglab/MMseqs2/issues?state=open&per_page=100&page=1) | `"match-ratio"` | [#547](https://github.com/soedinglab/MMseqs2/issues/547) | 0 匹配 |
| [D1](https://api.github.com/search/issues?q=repo%3APDB-REDO%2Fdssp%20is%3Aopen%20in%3Atitle%2Cbody%2Ccomments%20%22altloc%22%20OR%20%22energy%22%20OR%20%22chain%20break%22&per_page=100) | [DSSP（2 条，含 1 PR）](https://api.github.com/repos/PDB-REDO/dssp/issues?state=open&per_page=100&page=1) | `"altloc" OR "energy" OR "chain break"` | 0 | 0 匹配 |

检索响应均已核对 `incomplete_results=false`。其中一次限流响应在恢复查询后取得有效结果。ISS01 的 PR 正文明确引用同一根因的 #416，完整开放列表中也能查到该 issue。搜索词无命中不等于穷尽所有自然语言改写。未向上游发帖。

## 附录 B　数值参考与复现材料

### 几何和列投影

- **S04**。中心化后的坐标为 X 和 Y，令 XᵀY = UΣVᵀ，取 R = U diag(1,1,det(UVᵀ)) Vᵀ，按所有匹配 Cα 的残差平方均值开方。1L2Y 的 CIGAR 不含缺口，未剪除离群点。
- **S08**。对标准 [TM-score 距离项](https://www.nature.com/articles/s41596-025-01189-x)，在本例按 Foldseek 最终尺度 d₀=0.5 Å 取损失 ℓ(x)=x²/(0.25+x²)。脚本将 20 个残基分成 10 个互不重叠的对。设一对在两模型中的距离绝对差为 Δ。任一刚体变换的两个位置残差 a、b 都满足 a+b≥Δ。因 ℓ 单调，最小两项损失可限制在 a+b=Δ。对每个区间 [u,v]⊂[0,Δ]，ℓ(u)+ℓ(Δ−v) 都是该区间的下界。将区间等分 1,000 份取所有下界的最小值，再将十对相加。1 减去该和的 1/20 就是标准分数上界。用区间端点的单调性保证方向，无需假设某个拟合算法最优。该界约束固定的 20M，不约束任意重新配对。
- **S09**。用 `complexu` 的 3×3 旋转矩阵和 `complext` 平移向量将目标链变到查询坐标系。分别在 L=35 和 L=146 时计算 d₀(L)=1.24∛(L−15)−1.8，并用 Σ[1+(dᵢ/d₀)²]⁻¹/L。矩阵是程序输出的小数精度，参考值的末几位仅用于复算。
- **S12–S13**。改变的只是表中行序，脚本核验排序后的全部行完全相同。S13 的氢键能量式为 −27.888 × (1/rHO − 1/rHC + 1/rNC − 1/rNO)，距离以 Å 计。同一受体的能量重算与打印的最佳受体比较是两项不同的量。
- **S02、S11**。共识是统计输出。S02 的参考是相同匹配列应给出相同共识，无需把多数投票当作软件算法。S11 的参考来自最低占有率的定义及其单调性。

### 环境和输入

正式实验用 Ubuntu 22.04、Python 3.10.12、NumPy 2.2.6、RDKit 2026.09.2、Gemmi 0.7.5。PyMOL 的额外 HEAD 构建使用 Python 3.12.16、RDKit 2026.09.3。下列各块可分别另存为标明的文件名。只在指定主机的空工作目录运行，重新运行使用新的输出目录，以免复用旧数据库。下载地址中的滚动版本若已经变化，须按上表提交重建或使用匹配的留档二进制。以下为环境重建说明，安装完成后切换对应的 PATH 运行脚本。

以下命令在隔离 Linux x86-64 CPU 环境的 Bash 中执行。

```bash
umask 077
mkdir /tmp/r6_struct_repro && cd /tmp/r6_struct_repro || exit 1
export ROOT="$PWD" TMPDIR="$PWD/tmp" HOME="$PWD/home" XDG_CACHE_HOME="$PWD/cache"
export MAMBA_ROOT_PREFIX="$PWD/mamba" PIP_CACHE_DIR="$PWD/cache/pip"
export CUDA_VISIBLE_DEVICES="" NVIDIA_VISIBLE_DEVICES=void CONDA_OVERRIDE_CUDA=""
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH CONDA_PREFIX
export PATH="$ROOT/py/bin:$ROOT/bin:/usr/bin:/bin"
mkdir -p "$HOME" "$TMPDIR" "$XDG_CACHE_HOME" bin wwpdb/dist
python3 -m venv py
py/bin/python -m pip install -U pip
py/bin/python -m pip install pymol-open-source==3.2.0a0 rdkit==2026.9.2 gemmi==0.7.5 numpy==2.2.6
curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest -o micro.tar.bz2
tar xf micro.tar.bz2 bin/micromamba
micromamba create -y --no-rc -p "$ROOT/ds" -c conda-forge -c bioconda dssp=4.6.1=np2py314h8313f8a_5
curl -fsSL https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz -o fold.tar.gz
curl -fsSL https://mmseqs.com/latest/mmseqs-linux-avx2.tar.gz -o mmseqs.tar.gz
tar xf fold.tar.gz
tar xf mmseqs.tar.gz
export PATH="$ROOT/foldseek/bin:$ROOT/mmseqs/bin:$PATH:$ROOT/ds/bin"
foldseek version
mmseqs version
mkdssp --version
for f in 1CRN.pdb 1CRN.cif 1L2Y.pdb 2PTC.cif 2VB1.cif 4HHB.pdb 4HHB.cif
do
    curl -fsSL "https://files.rcsb.org/download/$f" -o "$f"
done
curl -fsSL https://raw.githubusercontent.com/wwPDB-dictionaries/mmcif_pdbx/6f2996610a431fac333c7175c9de33cb862447f7/dist/mmcif_pdbx_v50.dic -o wwpdb/dist/mmcif_pdbx_v50.dic
```

以下为实测 SHA-256。字典使用 wwPDB 公开 v50 文件 5.421，避免旧字典对新版结构的告警。

```text
d948d11faeec30a72b2a4d234aea3efb959473f53a6b00322128cfb4bb98e3ee  foldseek/bin/foldseek
221ea15002c44c8904700e248b4c7bb9365ff74473bf5caa2c326d46eedb28d8  mmseqs/bin/mmseqs
42199a30a0701864a2a5cc76cd7f35cc544cd0e65fbcf63e03c166543249b811  1CRN.pdb
23787562c427d7c1abe5420e86d5f1d0a6c7007dec1e8ce85645a6d69c32e8ba  1CRN.cif
5d1bbb545a312dfff1ae1e64b6d8addecb2f561ddc4011aeb5bee9d1dfcd4438  1L2Y.pdb
4b663a459fbbcb1052892c1ac2a1278ad8695f446e757133cbda0b780497e2df  2PTC.cif
484adb8123401a095531460c53db1a68e34fd6c3e4f229deb21fe8c090ee9ce9  2VB1.cif
abf382e0fd84b53bd4c08b373d37c0d7fe9fbe1a9a9c3851b2f5f2fbbe627101  4HHB.pdb
2d3ca1bf21ddff35af2e2bc5d331720f7bfc46a16c4829ea3ec1b41062d5f5a6  4HHB.cif
5f19e5167bbc8a95320c3bb6cb08c97859b29df55bbb04f2be55d32f8be1df0d  wwpdb/dist/mmcif_pdbx_v50.dic
```

**HEAD 构建记录**。源文件从 `https://codeload.github.com/OWNER/REPO/tar.gz/SHA` 获取。PyMOL 以独立 conda-forge 前缀提供 Python、setuptools、wheel、NumPy、GLEW、GLM、libgl-devel、libpng 和 freetype，设置 `PREFIX_PATH` 后用 `python setup.py --jobs 24 --libxml=no --vmd-plugins=no --use-msgpackc=no --json=no build_ext --inplace` 构建，运行时从源码的 `modules` 导入。MMseqs2 使用 Rust、GNU C++、CMake Release、`-DHAVE_AVX2=1` 和 `--target mmseqs -j24`。DSSP HEAD 用 GCC 14.4、CMake 3.31、libcifpp v10.0.4、mcfp 1.4.2、Eigen 3.4、PCRE2、zlib 与 SQLite，指定本地 CPM 源目录、`-DBUILD_TESTING=OFF -DUSE_RSRC=OFF -DBUILD_SQLITE_INTERFACE=ON -DCIFPP_DOWNLOAD_CCD=OFF`，目标为 `mkdssp`，`LIBCIFPP_DATA_DIR` 指向隔离安装的 `ds/share/libcifpp`。本次只跑下述专项测试。

### 实际测试脚本

命令分别为 `python pymol_run.py`、`python fold_run.py`、`python mm_run.py` 和 `python dssp_run.py --control`。DSSP 两项偏差也单独以无参数命令核验。脚本报告观测值，故发现偏差时仍能以成功状态结束。外部计算命令使用 `check=True`。比较和预期结果在各编号正文中。

<a id="script-p"></a>

#### `pymol_run.py`

```python
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor, rdMolDescriptors as desc
from pymol import cmd
from pathlib import Path as P
def sdf(s,dim=3,h=False):
    m=Chem.MolFromSmiles(s)
    if dim==2:
        rdDepictor.Compute2DCoords(m)
    else:
        m=Chem.AddHs(m)
        assert AllChem.EmbedMolecule(m,randomSeed=17)==0
        assert AllChem.MMFFOptimizeMolecule(m,maxIters=1500)==0
        if not h:m=Chem.RemoveHs(m)
    with Chem.SDWriter('input.sdf') as w:w.write(m)
    cmd.reinitialize()
    cmd.load('input.sdf','lig')
    return Chem.SDMolSupplier('input.sdf')[0]
def convert(ext):
    f='via.'+ext
    cmd.save(f,'lig')
    cmd.load(f,'after')
    return cmd.get_model('after')
def readback():
    cmd.save('return.sdf','lig')
    return Chem.SDMolSupplier('return.sdf')[0]
for sign in ['@','@@']:
    a=sdf('CC(C)Cc1ccc([C'+sign+'H](C)C(=O)O)cc1',2)
    b=readback()
    for m in [a,b]:print(Chem.MolToSmiles(m),Chem.FindMolChiralCenters(m,includeUnassigned=True))
for h in [False,True]:
    a=sdf('C[N+](C)(C)CCOC(=O)C',h=h)
    b=convert('mol2')
    print('acetylcholine',h,Chem.GetFormalCharge(a),sum(x.formal_charge for x in b.atom),[l.split()[5] for l in open('via.mol2') if 'N.4' in l],len(b.bond))
a=sdf('C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1')
cmd.alter('lig','name=elem+str(index)')
for ext,nodup in [('cif',1),('pdb',1),('pdb',0),('sdf',1)]:
    cmd.set('pdb_conect_nodup',nodup)
    b=convert(ext)
    print(ext,nodup,[(b.atom[x.index[0]].name,b.atom[x.index[1]].name,x.order)
          for x in b.bond if min(x.index)==0],len(b.atom),len(b.bond))
    cmd.h_add('after')
    print('H',Chem.AddHs(a).GetNumAtoms()-a.GetNumAtoms(),cmd.count_atoms('after and hydro'))
    cmd.delete('after')
import gemmi
from collections import Counter
def labels(f):
    block=gemmi.cif.read_file(f).sole_block()
    table=block.find('_atom_site.',['label_asym_id','label_seq_id','pdbx_PDB_ins_code',
                                   'label_atom_id','label_comp_id','Cartn_x','Cartn_y','Cartn_z','type_symbol'])
    return {(r[0],r[4],*(float(r[i]) for i in (5,6,7))):(r[0],r[1],r[2])
            for r in table if r[3]=='CA' and r[8]=='C'}
cmd.reinitialize()
cmd.load('2PTC.cif','complex1')
cmd.save('out.cif','complex1')
a,b=map(labels,['2PTC.cif','out.cif'])
assert a.keys()==b.keys()
for v in [a,b]:
    c=Counter(x[:2] for x in v.values())
    print('CAs',len(v),'distinct keys',len(c),'collisions',[x for x in c if c[x]>1])
print('changed labels',sum(a[k][:2]!=b[k][:2] for k in a))
print('insertions',[(a[k],b[k]) for k in a if a[k][2] not in ('.','?')])
import numpy as np,gemmi as g
from pathlib import Path as P
from pymol import cmd
cmd.reinitialize()
cmd.load('1CRN.pdb','ref')
cmd.create('mov','ref')
cmd.translate([3,4,0],'mov',camera=0)
m='mov and name CA'
t='ref and name CA'
for f in [cmd.rms_cur,cmd.rms,cmd.pair_fit]:
 print(f.__name__,f(m,t))
print('post',cmd.rms_cur(m,t))
for f in [cmd.align,cmd.super,cmd.cealign]:
 print(f.__name__,f(m,t))
import math
cmd.reinitialize()
cmd.pseudoatom('ball',pos=[0,0,0],vdw=1.7,elem='C')
cmd.set('dot_solvent',1)
cmd.set('dot_density',4)
cmd.set('solvent_radius',1.4)
print('SASA',cmd.get_area('ball'),4*math.pi*(1.7+1.4)**2)
```

<a id="script-f"></a>

#### `fold_run.py`

```python
from pathlib import Path as P
import itertools, subprocess as sp, numpy as np
def fs(*args,n=1):
    sp.run(['foldseek',*args,'--threads',str(n),'-v','1'],check=True)
def search(x,y,tag,n=1,opt=()):
    fmt='query,target,qlen,tlen,qstart,qend,tstart,tend,alnlen,cigar,qtmscore,ttmscore,alntmscore,rmsd,lddt'
    fs('easy-search',x,y,tag+'.tsv',tag+'.tmp','--format-output',fmt,*opt,n=n)
    row=P(tag+'.tsv').read_text().strip()
    print(row)
    return row
def ca(f):
    return np.array([[float(a[i:i+8]) for i in (30,38,46)]
        for a in P(f).read_text().splitlines() if a.startswith('ATOM') and a[12:16]==' CA '])
def write(f,rows):
    P(f).write_text('\n'.join(rows)+'\nEND\n')
def distance_matrix(x):return np.linalg.norm(x[:,None]-x[None,:],axis=2)
s=[search('1CRN.pdb','1CRN.cif',f'self{n}',n) for n in (1,8)]
assert s[0]==s[1] and s[0].split()[9]=='46M'
import gemmi as g
cr=ca('1CRN.pdb')
ref=np.array([r['CA'][0].pos.tolist() for r in g.read_structure('1CRN.cif')[0][0] if 'CA' in r])
print('control',cr.shape,abs(cr-ref).max(),(np.sum(distance_matrix(cr)<15)-46)//2)
mods=P('1L2Y.pdb').read_text().split('ENDMDL')
for i in [0,9]:write(f'm{i}.pdb',[r for r in mods[i].splitlines() if r.startswith('ATOM')])
x,y=ca('m0.pdb'),ca('m9.pdb')
a,b=x-x.mean(0),y-y.mean(0)
u,_,v=np.linalg.svd(a.T@b)
u[:,-1]*=np.linalg.det(u@v)
r=np.sqrt(np.mean(np.sum((a@u@v-b)**2,axis=1)))
print('RMSD',r,'second sqrt',np.sqrt(r/20))
delta=abs(distance_matrix(x)-distance_matrix(y))
pairs=[(0,7),(1,18),(2,19),(3,13),(4,17),(5,14),(6,8),(9,12),(10,15),(11,16)]
assert sorted(sum(([i,j] for i,j in pairs),[]))==list(range(20))
def loss(z):return z**2/(.25+z**2)
def lower(d):
    t=np.linspace(0,d,1001)
    return min(loss(t[:-1])+loss(d-t[1:]))
print('TM upper bound',1-sum(lower(delta[i,j]) for i,j in pairs)/20)
for ex in ['0','1']:
    row=search('m0.pdb','m9.pdb','model'+ex,opt=('--exact-tmscore',ex))
    assert row.split()[9]=='20M'
doc=g.cif.read_file('2VB1.cif')
key='_atom_site.label_alt_id'
lp=doc.sole_block().find_loop(key).get_loop()
vals=[lp.values[i:i+lp.width()] for i in range(0,len(lp.values),lp.width())]
n=lp.tags.index(key)
groupkey=lambda a:(a[n-1],a[n+1],a[n+2],a[n+4],a[n+5])
rev=[a for k,r in itertools.groupby(vals,key=groupkey) for a in reversed(list(r))]
assert sorted(vals)==sorted(rev)
lp.set_all_values(list(map(list,zip(*rev))))
doc.write_file('alt.cif')
for i,f in enumerate(['2VB1.cif','alt.cif']):
    fs('createdb',f,f'db{i}')
for suffix in ['','_ss']:
    a,b=[P(f'db{i}'+suffix).read_bytes().rstrip(b'\n\0') for i in (0,1)]
    print('DB',suffix,len(a),len(b),sum(x!=y for x,y in zip(a,b)))
search('2VB1.cif','alt.cif','alternates')
ab=[s for s in P('4HHB.pdb').read_text().splitlines() if s.startswith('ATOM') and s[21] in 'AB']
write('full.pdb',ab)
seg=[s if s[21]=='A' else s[:30]+f'{float(s[30:38])+3:8.3f}'+s[38:]
     for s in ab if s[21]=='A' or int(s[22:26])<=35]
write('seg.pdb',seg)
d=distance_matrix(ca('full.pdb'))[:141,141:]
print('contacts',np.sum(d<8),np.sum(d.min(axis=0)<8),np.sum(d.min(axis=1)<8))
def multi(q,tag,opt=()):
    fmt='query,target,qlen,tlen,qstart,tstart,qend,tend,alnlen,complexqtmscore,complexttmscore,qcomplexcoverage,tcomplexcoverage,qchaintms,tchaintms,interfacelddt,complexassignid,complexu,complext'
    fs('easy-multimersearch',q,'full.pdb',tag+'.tsv',tag+'.tmp','--format-output',fmt,*opt)
    rows=[r.split('\t') for r in P(tag+'.tsv').read_text().splitlines()]
    for row in rows:print(tag,row[:17])
    return rows
multi('full.pdb','default')
multi('full.pdb','filtered',('--multimer-tm-threshold','0.01'))
rows=multi('seg.pdb','gate',('--cov-mode','2','--chain-tm-threshold','0.80'))
line=next(x for x in rows if x[0]=='seg_B' and x[1]=='full_B')
u=np.fromstring(line[-2],sep=',').reshape(3,3)
t=np.fromstring(line[-1],sep=',')
d=np.linalg.norm(ca('full.pdb')[141:176]@u.T+t-ca('seg.pdb')[141:],axis=1)
def tm(L):return np.sum(1/(1+(d/(1.24*np.cbrt(L-15)-1.8))**2))
print('B query,target,using target scale for query',tm(35)/35,tm(146)/146,tm(146)/35)
```

<a id="script-m"></a>

#### `mm_run.py`

```python
from pathlib import Path as P
from subprocess import run
import tarfile,os,tempfile
def profile(rows,opts,show=False):
 with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as td:
  old=os.getcwd()
  os.chdir(td)
  P('one.a3m').write_text(''.join(f'>s{i}\n{x}\n' for i,x in enumerate(rows)))
  with tarfile.open('one.tar','w') as f:f.add('one.a3m')
  for s in ['tar2db one.tar db --output-dbtype 11','msa2profile db pr '+opts,'profile2consensus pr co','profile2repseq pr q']:
   run(['mmseqs',*s.split(),'--threads','1','-v','2'],check=True)
  res=[P(s).read_bytes().rstrip(b'\x00\n') for s in ['q','co','pr']]
  os.chdir(old)
  if show: print(opts,res[:2])
  return res
q='ACDEFGHIKLMNPQRSTVWY'
rows=[q,'HCDAFGHIKLMNSYVFLAWS','ATDECGHIKLMNSYVFLAWS','ACGEFIHIKLMNSYVFLAWS']
inserted=[q]+[r[:7]+'gnpqstvi'+r[7:] for r in rows[1:]]
assert [''.join(c for c in r if not c.islower()) for r in inserted]==rows
a,b=[profile(r,'--msa-type 1',True)[1] for r in (rows,inserted)]
print('changed consensus positions',[i+1 for i,(x,y) in enumerate(zip(a,b)) if x!=y])
for ratio in ['0.2','0.5','0.8']:
    profile([q,q[:6]+'--------'+q[14:]],'--match-mode 1 --match-ratio '+ratio,True)
from pathlib import Path as P
from subprocess import run
import os
q='MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
P('qa.fa').write_text('>query\n'+q+'\n')
P('ta.fa').write_text('>wt\n'+q+'\n>ins\n'+q[:30]+'AGQ'+q[30:]+'\n>del\n'+q[:30]+q[33:]+'\n>var\n'+q[:30]+'UOBZX*'+q[36:]+'\n')
for n in [1,8]:
 for s in [f'easy-search qa.fa ta.fa a{n}.m8 am{n} --format-output query,target,qlen,tlen,pident,nident,alnlen,cigar,qcov,tcov,evalue,bits,qaln,taln',f'easy-linclust ta.fa l{n} lm{n}',f'easy-cluster ta.fa c{n} cm{n}']:
  run(['mmseqs',*s.split(),'--threads',str(n),'-v','1'],check=True)
for s in ['createdb qa.fa qa','createdb ta.fa ta','search qa ta res resTmp -a','result2msa qa ta res amsa --msa-format-mode 6']:
 run(['mmseqs',*s.split(),'-v','1']+([] if s.startswith('createdb') else ['--threads','1']),check=True)
print(P('amsa').read_bytes())
msa=P('amsa').read_text().strip('\x00\n').splitlines()
assert msa[1]==msa[3]==q and msa[5]==q[:30]+'agq'+q[30:]
assert msa[7]==q[:30]+'---'+q[33:]
for pattern in ['a{}.m8','l{}_cluster.tsv','c{}_cluster.tsv']:
    a,b=[P(pattern.format(i)).read_bytes() for i in (1,8)]
    print(pattern,'equal',a==b,'rows',a.count(b'\n'))
print(P('a1.m8').read_text().splitlines()[0])
```

<a id="script-d"></a>

#### `dssp_run.py`

```python
from pathlib import Path as P
import gemmi as g,subprocess,numpy as np,math
from itertools import groupby
def dssp(f):
    subprocess.run(['mkdssp','--mmcif-dictionary',str(P('wwpdb/dist/mmcif_pdbx_v50.dic').resolve()),f,f+'.dssp'],check=True)
    return [x for x in P(f+'.dssp').read_text().split('Z-CA\n')[-1].splitlines()
            if len(x)>100 and x[13]!='!']
def alter(f,key,fn):
    doc=g.cif.read_file(f)
    lp=doc.sole_block().find_loop(key).get_loop()
    vals=[lp.values[i:i+lp.width()] for i in range(0,len(lp.values),lp.width())]
    new=fn(vals,lp.tags.index(key))
    assert sorted(vals)==sorted(new)
    lp.set_all_values(list(map(list,zip(*new))))
    doc.write_file('variant.cif')
    return dssp('variant.cif')
def swap(v,n):
    key=lambda a:(a[n-1],a[n+1],a[n+2],a[n+4],a[n+5])
    return [a for k,r in groupby(v,key=key) for a in reversed(list(r))]
def atom(f,chain,rid,name,alt='*'):
    return g.read_structure(f)[0][chain][str(rid)][0].find_atom(name,alt).pos
a=dssp('2VB1.cif')
b=alter('2VB1.cif','_atom_site.label_alt_id',swap)
print('angles',sum(x[103:115]!=y[103:115] for x,y in zip(a,b)),
      'SS',[(x[5:12],x[16],y[16]) for x,y in zip(a,b) if x[16]!=y[16]])
for conf in 'AB':
    coords=[atom('2VB1.cif','A',i,k,conf) for i,k in
            [(103,'N'),(103,'CA'),(103,'C'),(104,'N')]]
    print(conf,math.degrees(g.calculate_dihedral(*coords)))
print('A103 output',a[102][103:115],b[102][103:115])
a=dssp('4HHB.cif')
b=alter('4HHB.cif','_pdbx_poly_seq_scheme.asym_id',
        lambda v,n:sorted(v,key=lambda x:x[n],reverse=True))
for rows,prev in [(a,'A'),(b,'C')]:
    print('B1',next(x[39:50] for x in rows if x[11]=='B' and int(x[5:10])==1))
    n,c,o,pc,po=[np.array(atom('4HHB.cif',ch,i,k).tolist()) for ch,i,k in
                  [('B',1,'N'),('B',78,'C'),('B',78,'O'),(prev,141,'C'),(prev,141,'O')]]
    norm=np.linalg.norm
    def energy(h):
        return -27.888*(1/norm(h-o)-1/norm(h-c)+1/norm(n-c)-1/norm(n-o))
    print(prev,'break',norm(n-pc),'E with predecessor',energy(n+(pc-po)/norm(pc-po)),
          'E isolated start',energy(n))
import sys
if '--control' not in sys.argv: sys.exit(0)
a=dssp('1CRN.cif')
res=g.read_structure('1CRN.pdb')[0][0]
phi,psi=[],[]
for i in range(46):
    if i>0:phi.append(abs(math.degrees(g.calculate_phi_psi(res[i-1],res[i],None)[0])-float(a[i][103:109])))
    if i<45:psi.append(abs(math.degrees(g.calculate_phi_psi(None,res[i],res[i+1])[1])-float(a[i][109:115])))
ss=[tuple(i+1 for i,x in enumerate(a) if x[13]==c) for c in 'abc']
print('NEG',len(a),max(phi),max(psi),ss)
print('SSBOND',[(int(x[17:21]),int(x[31:35])) for x in P('1CRN.pdb').read_text().splitlines() if x.startswith('SSBOND')])

if '--parity' in sys.argv:
    b=dssp('1CRN.pdb')
    print('PDB parity',len(b),sum(x[13:115]!=y[13:115] for x,y in zip(a,b)))
```

复现结束后，退出工作目录再清理。本次交付只保留这份报告及其中的代码，不依赖远端临时文件。

```bash
cd /tmp && rm -rf -- /tmp/r6_struct_repro
test ! -e /tmp/r6_struct_repro && test ! -L /tmp/r6_struct_repro
```
