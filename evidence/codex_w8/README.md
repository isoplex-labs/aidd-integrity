# W8｜实验标签、异构体与结构交接

[实验报告](../../dossiers/W8_real_activity_and_rfd3_rf3.md) · [本地禁发索引](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)

| 文件 | 复核入口 |
|---|---|
| [LIT-PCBA 原始评分](w8_litpcba_vs_enrichment.json) · [逐轮表](w8_litpcba_enrichment_table.csv) | `targets` 中的 `manifest.rows`、`runs`、`conditions`、`sensitivity` 和 `vina` 分别记录标签、分值、重复对、敏感性和独立重打分 |
| [共折叠及亲和力](w8_cognate_eutomer_distomer.json) · [逐对表](w8_cognate_chiral_pairs.csv) | `panel` 存实验值及来源，`runs` 存两个阶段、探针、双头和坐标，`summary` 存方向与转移表 |
| [Foundry 审计](w8_foundry_rfd3_rf3_audit.json) | `assets` 存输入与权重，`parser`、`interop`、`modified`、`numbering` 存交接测试，`rf3`、`rfd3` 存带权重对照 |

## 1　筛选库

取自斯特拉斯堡大学 [LIT-PCBA](https://drugdesign.unistra.fr/LIT-PCBA/) 的 [完整归档](https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz)。解压后的第二列为 PubChem **SID**，参见[数据说明](https://drugdesign.unistra.fr/LIT-PCBA/page2.htm)。每个分子保留来源行号和全部同标签 SID。以规范异构 SMILES 去重，保留各靶点全部活性结构。负类按分子量排序后分成十等份，每份抽 100 个。种子 12011 参与 SHA-256 排序，分别用于抽样和清单混排。提交 RDKit ETKDGv3 单构象及 Meeko 0.9.0 默认 PDBQT。每个名单的 `id` 只在本靶点内有效。

| 靶点 | AID | 晶体与受体链 | 中心配体 | 重原子质心 x, y, z（Å） |
|---|---:|---|---|---|
| TP53 | 651631 | [4AGO](https://www.rcsb.org/structure/4AGO) A | P74 | 90.961645, 95.998903, -46.209484 |
| MTORC1 | 493208 | [1FAP](https://www.rcsb.org/structure/1FAP) AB | RAP | -8.688723, 26.856938, 36.817877 |
| PKM2 | 1631 | [5X1V](https://www.rcsb.org/structure/5X1V) AB | 7XX | 6.527421, 1.533684, 10.682579 |

- 对接使用 26 Å 立方盒和晶体中指定配体的 A 链坐标。受体保留所选链的 ATOM 重原子和空白或 A 备用位置，Meeko 严格匹配。未引入结晶水、金属或辅助配体。4AGO 是含 Y220C 的构建体，1FAP 取 FKBP12 与 FRB 界面，5X1V 取 A/B 双链口袋。活性来自基准测定，不能据此确认这些分子的结合位点或机制。
- Uni-Dock 1.2.0 的每批单独调用，固定 `--cpu 1 --search_mode fast --seed 12011 --num_modes 3`。线程数由 `OMP_NUM_THREADS` 控制。主表保留全部任务，空文件记为 `null` 并并列末位。两项敏感性检查分别统一移除有过空输出的分子，以及再移除所有 Meeko 切环输入。只重排既有分数。
- 按首姿势分数升序、清单索引升序截取。Top-1% 和 Top-5% 主分析向上取整，另存向下取整结果。EF = (命中数/k)/(活性数/N)。AUROC 对同分给半分。BEDROC 的 α 为 80.5，使用 RDKit 交叉核验。分数单位为 kcal/mol，长度单位为 Å。
- 每档 5 次运行产生 10 个 i < j 的比较。丢失为第 i 轮入选、第 j 轮退出的活性分子。新增方向相反。事件数可重复计入一个 SID 组，`ever_changed` 为去重后的结构索引。所有清单索引从 0 起算。Vina 1.2.7 对各靶点 15 个 Top-100 名单的并集重打分，未将该子集用作全库 EF 的分母。

## 2　强效体与弱效体

| PDB / CCD | UniProt / 靶点 | 同一 ChEMBL 测定 | 强效体 / 弱效体 | 测定文献 DOI |
|---|---|---|---|---|
| [1ZGY](https://www.rcsb.org/structure/1ZGY) / BRL | P37231 / CHEMBL235 | [CHEMBL762531](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL762531.json) | CHEMBL121106 / CHEMBL333304 | [10.1016/s0960-894x(98)00664-7](<https://doi.org/10.1016/s0960-894x(98)00664-7>) |
| [2Q59](https://www.rcsb.org/structure/2Q59) / 240 | P37231 / CHEMBL235 | [CHEMBL827222](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL827222.json) | CHEMBL181937 / CHEMBL182100 | [10.1016/j.bmcl.2004.10.068](<https://doi.org/10.1016/j.bmcl.2004.10.068>) |
| [2Q8S](https://www.rcsb.org/structure/2Q8S) / L92 | P37231 / CHEMBL235 | [CHEMBL980390](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL980390.json) | CHEMBL477095 / CHEMBL478334 | [10.1016/j.bmc.2008.03.043](<https://doi.org/10.1016/j.bmc.2008.03.043>) |
| [3G9E](https://www.rcsb.org/structure/3G9E) / RO7 | P37231 / CHEMBL235 | [CHEMBL983195](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL983195.json) | CHEMBL519504 / CHEMBL482993 | [10.1016/j.bmcl.2009.03.036](<https://doi.org/10.1016/j.bmcl.2009.03.036>) |
| [6INK](https://www.rcsb.org/structure/6INK) / AKU | Q08499 / CHEMBL288 | [CHEMBL4397899](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4397899.json) | CHEMBL4520636 / CHEMBL4445498 | [10.1021/acs.jmedchem.9b00518](<https://doi.org/10.1021/acs.jmedchem.9b00518>) |
| [6IMO](https://www.rcsb.org/structure/6IMO) / AJL | Q08499 / CHEMBL288 | [CHEMBL4819550](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4819550.json) | CHEMBL4466435 / CHEMBL4871062 | [10.1016/j.ejmech.2020.113004](<https://doi.org/10.1016/j.ejmech.2020.113004>) |
| [2VA7](https://www.rcsb.org/structure/2VA7) / C27 | P56817 / CHEMBL4822 | [CHEMBL901135](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL901135.json) | CHEMBL239857 / CHEMBL239641 | [10.1021/jm070829p](<https://doi.org/10.1021/jm070829p>) |
| [3LHG](https://www.rcsb.org/structure/3LHG) / Z81 | P56817 / CHEMBL4822 | [CHEMBL1115167](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL1115167.json) | CHEMBL1092788 / CHEMBL1093066 | [10.1016/j.bmcl.2010.01.136](<https://doi.org/10.1016/j.bmcl.2010.01.136>) |
| [2IIV](https://www.rcsb.org/structure/2IIV) / 565 | P27487 / CHEMBL284 | [CHEMBL907105](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL907105.json) | CHEMBL385711 / CHEMBL216234 | [10.1016/j.bmcl.2006.09.099](<https://doi.org/10.1016/j.bmcl.2006.09.099>) |
| [7W4Y](https://www.rcsb.org/structure/7W4Y) / 8GO | Q08499 / CHEMBL288 | [CHEMBL5159510](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL5159510.json) | CHEMBL5171560 / CHEMBL5171119 | [10.1021/acs.jmedchem.1c02058](<https://doi.org/10.1021/acs.jmedchem.1c02058>) |
| [8WDN](https://www.rcsb.org/structure/8WDN) / W8E | Q08499 / CHEMBL288 | [CHEMBL5522136](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL5522136.json) | CHEMBL5562344 / CHEMBL5549963 | [10.1021/acs.jmedchem.3c02424](<https://doi.org/10.1021/acs.jmedchem.3c02424>) |
| [6VGL](https://www.rcsb.org/structure/6VGL) / RXT | O60674 / CHEMBL2971 | [CHEMBL4714135](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4714135.json) | CHEMBL1789941 / CHEMBL1287854 | [10.1021/acs.jmedchem.0c01952](<https://doi.org/10.1021/acs.jmedchem.0c01952>) |

同一对使用同一文献、同一结合测定中的精确 IC50。去除标记为重复、质量存疑、变体和上下界记录，要求浓度比 ≥10，所有四面体中心同时翻转。用 ChEMBL 分子记录、RCSB CCD 完整 InChIKey 和晶体 A 链配体坐标复核强效体。用 Crossref 校验 DOI，另存晶体文献 DOI。ChEMBL 置信分数及物种字段保留原值。选入的是有晶体记录的活性陡变样本，不外推至随机药物对。

Boltz 2.2.1 使用 mmCIF 中 A 链实体的完整规范序列，保留构建体标签。只提交单链序列和 SMILES，空 MSA，无晶体模板。单个输入独立启动。两阶段各 5 次采样。普通结构组和全引导组由原生 CLI 生成，第三组只对快速路径中指定立体标签、InChIKey 或重原子键长越界超过 0.25 Å 的位置各追加 1 个引导样本。替换后重新按置信度排序，残余错误保留在分母中。

实验 pIC50 = 9 − log10(IC50/nM)。[Boltz 亲和力输出](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)按 6 − `affinity_pred_value` 转换，二分类概率另算。Δ 均为强效体减弱效体。锁姿势重放仅把两个亲和力头的 `x_pred` 替换为第一阶段置信度首选在同一裁剪区的未舍入坐标，保留各自隐状态和掩码。第二阶段通过原生 AffinityCropper 的 token→重原子索引复原，只保留实际输入的受体片段。RMSD 拟合使用两阶段共有的 Cα。另在引导组第二阶段模型入口对齐默认组的 PyTorch CPU 与 CUDA 随机状态。若随机状态本已一致，则直接核对原生输出。该对照只检查随机流对阶段间差异的贡献。另在 `controlled_crop` 固定默认组的裁剪区域，成对重建两份第一阶段实测导出文件的特征，使用共同的新参考构象增强随机流。本批的参考构象增强与原生 CLI 不同，24 个默认姿势分支均未逐值复现原生 CLI。只作各输入内部的成对比较。计时含诊断前向，不用于比较速度。

PoseBusters 0.7.0 的 `dock` 不提供参考配体，分母为实际翻转的输出。用原始重原子图和导出坐标重指派标签，不能由此证明坐标文件独立保存了键阶。

## 3　Foundry

[公开代码版本](https://github.com/RosettaCommons/foundry/tree/9bb95da2defaf4c690d18b5e710d59fb17ae1f1b)与安装包的 Python 文件摘要分别记录。发行包 `rc-foundry 1.0.0`，模块 `rf3`、`rfd3` 均自报 `0.1.0`，AtomWorks 3.0.4、Biotite 1.6.0、PyTorch 2.11.0+cu128。两份检查点各自小于 5 GB，使用公开注册表的 HTTPS 地址，验证服务端长度与本地 SHA-256。无外部 MSA 和专用嵌入缓存。

- RF3 的 3HTB 交叉配对检测化学身份，不能作结合或活性评价。六个 PubChem CID 及其原始 SMILES 见 `assets.ligands`。P、碳中心和双键均以重原子图上的坐标重建结果判定。显式手性行与参考坐标分开检查。
- RFD3 模型前向限于固定已观测坐标与残基身份。1UBQ 的 B3L、OMH 改标局限于解析测试。MPNN 只调用 Foundry 结构读取入口。编号对照按同一作者链首个两套编号均有坐标的连续 16 位窗口测试，无交集则选首个完整作者窗口。另查显式编号映射、组装体及副本。
- 原始抽样编号从 0 开始。跨运行比较同一输入同一抽样号，先以 Cα 做刚体对齐再计算配体重原子 RMSD。数值检查另用一次实际前向截取的 Transition 层输入与权重，检验填充、低精度、编译和输入梯度，范围限该层。
- RF3 的 `base` 组记录激活并用原生接口写出，`plain_a`、`plain_b` 是未插入激活钩子的重复对照。`strict_a`、`strict_b`、`strict_reverse` 同时启用确定性算法和 cuBLAS 工作区设置。`strict_reset_*` 逐输入重置随机状态。`reference_bf16` 与 `fp32` 均禁用 cuEquivariance 和模型中的强制 BF16 标志。`compile_eager` 与 `compiled` 都将 Transition 中的 LayerNorm 直接绑定为相同的 PyTorch 后备实现，后者编译该层的前向。
- RFD3 的网格对照还原 `gt_atom_name`，按真实输出顺序匹配中心化输入及其 BF16 舍入副本。比较写出前的 FP32 字节，另核对 CIF 舍入及 MPNN 重读。选择 `32-true` 表示训练器配置，不表示每一个内部算子均以该精度计算。

## 4　本地复核

在仓库根目录用 Python 3.12 或更高版本执行。以下命令只读取随附表格。

```sh
for script in upstream_disclosures/MRE-W8_*.py
do
  python3 "$script" verify evidence/codex_w8
done
python3 scripts/audit_firewall.py
```

<details>
<summary>独立重放顺序与环境</summary>

设置 `WORK` 为新的实验目录，`EVIDENCE` 为该目录下的输出目录。以 `CHEM` 指向含 RDKit 2026.9.3、Meeko、Vina、PoseBusters、Gemmi 和 SciPy 的解释器，`CURATE` 指向含 RDKit 2026.3.1、Gemmi、NetworkX 的解释器。分别为 `BOLTZ`、`FOUNDRY` 选择独立解释器。预先隔离单一计算设备，保留原始运行日志。仅在允许访问公开数据时执行下载。

```sh
A=upstream_disclosures/MRE-W8_litpcba_unidock_enrichment.py
B=upstream_disclosures/MRE-W8_cognate_eutomer_distomer.py
C=upstream_disclosures/MRE-W8_foundry_rfd3_rf3_audit.py
mkdir -p "$WORK/chiral" "$WORK/foundry" "$EVIDENCE"
"$CHEM" "$A" fetch "$WORK/litpcba"
"$CHEM" "$A" prepare "$WORK/litpcba" --jobs 8
"$CHEM" "$A" dock "$WORK/litpcba" --binary "$UNIDOCK"
"$CHEM" "$A" vina "$WORK/litpcba" --jobs 6
"$CHEM" "$A" report "$WORK/litpcba" --out "$EVIDENCE"

"$CURATE" "$B" curate "$WORK/chiral" --download
for input in "$WORK/chiral"/inputs/*.yaml
do
  name=$(basename "$input" .yaml)
  for mode in default potentials selective
  do
    "$BOLTZ" "$B" predict "$WORK/chiral" --case "$name" --policy "$mode" --cache "$BOLTZ_CACHE"
  done
done
"$BOLTZ" "$B" fixed-crop "$WORK/chiral" --cache "$BOLTZ_CACHE"
"$CHEM" "$B" score "$WORK/chiral"
"$CHEM" "$B" report "$WORK/chiral" --cache "$BOLTZ_CACHE" --out "$EVIDENCE"

"$FOUNDRY" "$C" assets "$WORK/foundry" --cache "$CHECKPOINTS" --download
for step in parse interop modified numbering isolated
do
  "$FOUNDRY" "$C" "$step" "$WORK/foundry" --cache "$CHECKPOINTS"
done
for model in rf3 rfd3
do
  for mode in base repeat reverse fp32 compiled
  do
    "$FOUNDRY" "$C" "$model" "$WORK/foundry" --mode "$mode" --cache "$CHECKPOINTS"
  done
  "$FOUNDRY" "$C" numeric "$WORK/foundry" --model "$model"
done
for mode in plain_a plain_b strict_a strict_b strict_reverse strict_reset_forward strict_reset_reverse reference_bf16 compile_eager compiled_repeat
do
  "$FOUNDRY" "$C" rf3 "$WORK/foundry" --mode "$mode" --cache "$CHECKPOINTS"
done
"$FOUNDRY" "$C" grid "$WORK/foundry" --cache "$CHECKPOINTS"
"$FOUNDRY" "$C" report "$WORK/foundry" --out "$EVIDENCE"
```

`A report --recheck` 可传入独立运行 `prepare` 的同布局目录。本次复核分别用 8 与 6 个进程。Boltz 缓存应包含两个检查点、分子归档及已解压的 `mols`。Foundry 检查点目录使用下表 URL 的原始文件名。仅检查编号时，提供 PDB 和 mmCIF 后可运行 `reader`，只需解析依赖。`isolated` 在 24 个不捕获解析异常的独立子进程中核对状态码和所选序列。默认组需先于相同配体的全引导组运行，以便留存第二阶段随机状态。RF3 的可见错误可在独立进程用 `--mode stock_fp32` 和 `--mode stock_compile` 检查。前者使用训练器 32-true 和加速后端，后者对未替换 LayerNorm 的 Transition 做完整图捕获。两者不计作成功预测。复核目录应与原始结果隔离。

</details>

<details>
<summary>冻结库、原始标签和受体校验值</summary>

| 靶点 | 文件 | SHA-256 |
|---|---|---|
| TP53 | actives.smi | `25e29deb7cf201ed233fb0821c3e2048c05dbbbfd08d8afa9e2cce5d9d87159f` |
| TP53 | inactives.smi | `3312c9c4b8b6e78eb242e825e359209b14161d1153855e1663e8ec4659a86213` |
| TP53 | receptor.pdbqt | `9888097e69e6bb66bd7e0ea3c2900edb3a27d3261aba26145590812f21f1f146` |
| TP53 | manifest.json | `e63cd53a20216bf2fc4d14dc5901dab814c8507e87cf8a9ef29c15166ea85273` |
| MTORC1 | actives.smi | `3f55ecc2c9c34e78ecfe4f5d64c65f75ad2b35cf74e184a1723cefc52269c0aa` |
| MTORC1 | inactives.smi | `b3ab1b5486a19016cf0ecdec32de5f72f1fca1d8531ef25e0f88ada91e177d7a` |
| MTORC1 | receptor.pdbqt | `c0aaa24c92f01378202f59c506dee84c61345c8f6dd8dfeca9304f85aba6d08e` |
| MTORC1 | manifest.json | `efef60cce16229dd1f430a80a5f8e7dd9260bca943e76c39108f4d7b1bc2f913` |
| PKM2 | actives.smi | `fe2ce4df949e2d5e5bb8897cbe7da10e9b11a824892939dded592e7ecf283187` |
| PKM2 | inactives.smi | `151c28a97351db8c7ecff0516b39b946ab7e7fc67e18edaae47ed58fa8287f71` |
| PKM2 | receptor.pdbqt | `63a8feacf719527f4d3af8896a4709cd89aad8343de0002e00f12870244d5ebc` |
| PKM2 | manifest.json | `dbb1e632a6f5cb89d1ce4f5ec914d6d2012b1ded18e1a934996908dfcb79bdeb` |

清单文件校验包含末尾换行。逐轮表中的 `manifest_sha256` 对排序键、无空格、无尾换行的 JSON 计算。每个配体的 PDBQT 摘要保存在相应的清单行。TP53 六线程批 64 第 4 轮首批保留了触发空文件检查的初次输出，计时为 `null`。后续从下一批继续，未替换原结果。

</details>

<details>
<summary>公开下载入口与完整 SHA-256</summary>

链接指向本次实际使用的数据端点。重复使用的同一字节流只列一次。ChEMBL、Crossref、RCSB 等服务可能更新，复核时先比对响应摘要。Boltz 三个文件使用已有缓存，链接为官方同名分发地址。PubChem 的数字文件名为 CID。数据集与模型权重未嵌入本目录。

| 原始文件或接口 | SHA-256 |
|---|---|
| [LIT-PCBA 全量归档](<https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz>) | `93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d` |
| [4AGO.pdb](<https://files.rcsb.org/download/4AGO.pdb>) | `07388d55c56bf81d1f3842525cc9eb8bf13be1152de5866cc0f87e4de87d495b` |
| [1FAP.pdb](<https://files.rcsb.org/download/1FAP.pdb>) | `77e30d6e7ce518b22c2e8978d2d9315590da454fc5b3d9aeabeebf39bdff6fb4` |
| [5X1V.pdb](<https://files.rcsb.org/download/5X1V.pdb>) | `058a799e175330725f747c522c3b805166a97511ab1e32b9eda7ef862e08140c` |
| [1ZGY.cif](<https://files.rcsb.org/download/1ZGY.cif>) | `754e1b73a9da5fa6b37017a56a0eb2cca172acdab6446b5c0275328c1c02a15a` |
| [2IIV.cif](<https://files.rcsb.org/download/2IIV.cif>) | `a0dfadee5219844b7df28e1237a3478a30ccfd162c404fc0bf5dce332ef8a74f` |
| [2Q59.cif](<https://files.rcsb.org/download/2Q59.cif>) | `81270b3ab305bec996892b80dc873625139ba2d4e589bf3a569aa9a97158a771` |
| [2Q8S.cif](<https://files.rcsb.org/download/2Q8S.cif>) | `2394690834df66514700d26d7fda5f92ca1ec835871bc5e25601cd649c23a994` |
| [2VA7.cif](<https://files.rcsb.org/download/2VA7.cif>) | `13d8805505f8bae099a580a9088ca4fc67ffbc92a02c2830c409915412cea1ab` |
| [3G9E.cif](<https://files.rcsb.org/download/3G9E.cif>) | `d8056b2ab400838d7d8c20349aba320b43b86be344b881b5ef02d3c9f71a7158` |
| [3LHG.cif](<https://files.rcsb.org/download/3LHG.cif>) | `0881b65e05f81b35e0b1da545d5577c2be1bfce1536dc876469f8701c55edebf` |
| [6IMO.cif](<https://files.rcsb.org/download/6IMO.cif>) | `92c4adbfc1d50d16d90d3fc909b6241c3b266d59f691ca41eaf9475344ce37de` |
| [6INK.cif](<https://files.rcsb.org/download/6INK.cif>) | `090266c937a53f7ea6072e911de0cf931aa8f98d448f592e4fc89e15ab0553c2` |
| [6VGL.cif](<https://files.rcsb.org/download/6VGL.cif>) | `ba70401d4a19a2e358227d1aa9b09608ab015f9e16abd9aaae7ec2c2745f3c4f` |
| [7W4Y.cif](<https://files.rcsb.org/download/7W4Y.cif>) | `28e2cfe4124ef678b6a734425c67701bbc65b5343b8ae5395918315ca85e6c02` |
| [8WDN.cif](<https://files.rcsb.org/download/8WDN.cif>) | `86eb3870fa982473beebc5554970fa2a5d52f59cfe9b55b74b5c8be25c7412b6` |
| [CHEMBL1130725_doi.json](<https://api.crossref.org/works/10.1016/s0960-894x(98)00664-7>) | `9cea98d5f6f7c4d5af8cc2c40ee4a93613efa243538ff77d1d78fad6a76028ef` |
| [CHEMBL1137590_doi.json](<https://api.crossref.org/works/10.1016/j.bmcl.2006.09.099>) | `19e0db9b2c60b8c57c8936dff50e6b6d95b120ecb4347c14a5384349f8484da3` |
| [CHEMBL1138315_doi.json](<https://api.crossref.org/works/10.1021/jm070829p>) | `10d15ed1b5ad79c9ae2a0b7e8d177cd54d0e6c36e53801016ed8438e9e3be443` |
| [CHEMBL1138459_doi.json](<https://api.crossref.org/works/10.1016/j.bmcl.2009.03.036>) | `232395181646d3349966efa460c9e7297d72956f5fbd76364a7cff977e146328` |
| [CHEMBL1142834_doi.json](<https://api.crossref.org/works/10.1016/j.bmcl.2004.10.068>) | `562d3c3a02b8f5af6532a0592d560cd49051086b44db8df524fd67459fba1a5e` |
| [CHEMBL1156304_doi.json](<https://api.crossref.org/works/10.1016/j.bmcl.2010.01.136>) | `1e4079a0ba5348eb49ea317aea5e216c3a3d763641e2368d7bf71fcb2df8645f` |
| [CHEMBL1157199_doi.json](<https://api.crossref.org/works/10.1016/j.bmc.2008.03.043>) | `9930b844b46367940025679265c9bbc75173f14b4b54d0dd79132bb8f4e09626` |
| [CHEMBL4396884_doi.json](<https://api.crossref.org/works/10.1021/acs.jmedchem.9b00518>) | `ef3e1c6d60b44b8a4a1f99bb654c824a6553345091072992dd0515b04f4ea622` |
| [CHEMBL4706688_doi.json](<https://api.crossref.org/works/10.1021/acs.jmedchem.0c01952>) | `9b5ad792b74788768cf1718ae299ce66774c4a769bbb8ea0a251ac09ef10f5c4` |
| [CHEMBL4818992_doi.json](<https://api.crossref.org/works/10.1016/j.ejmech.2020.113004>) | `c42290b0b3351f23dabc5dcc3fecd0be3adac86806fbbf5dc1abbc1334a500d3` |
| [CHEMBL5154753_doi.json](<https://api.crossref.org/works/10.1021/acs.jmedchem.1c02058>) | `94aa3f67b056d0f6f2eb6f7b6c37ea9537e897e65a979bbbbc0b1e6bbb8fbada` |
| [CHEMBL5518231_doi.json](<https://api.crossref.org/works/10.1021/acs.jmedchem.3c02424>) | `7ad6b38f908817645025720039532bf9d9d9c90e69d36b329b3a654f42c3a897` |
| [O60674.fasta](<https://rest.uniprot.org/uniprotkb/O60674.fasta>) | `831aa8f7e0f2fae67653de02c1c3dfdba172afdc41d3512581be508774171bb4` |
| [P27487.fasta](<https://rest.uniprot.org/uniprotkb/P27487.fasta>) | `60149465ca4297f1817ac1a5a8c1c8517fa66360e02f865956c9b601f76c0e6d` |
| [P37231.fasta](<https://rest.uniprot.org/uniprotkb/P37231.fasta>) | `cf70899f963c41ebb82aa0ee5f8230d9d6271635c8ec664d8c0b0ab8f36f8455` |
| [P56817.fasta](<https://rest.uniprot.org/uniprotkb/P56817.fasta>) | `d2fce8f97ebb537a4af289bbcf7f528db94df214934fe55248cb28356aff2724` |
| [Q08499.fasta](<https://rest.uniprot.org/uniprotkb/Q08499.fasta>) | `26bb3b3b9020f4fad3d80ad1c44064157345fa5cd24de604f700ba4460b4d182` |
| [ccd/240.cif](<https://files.rcsb.org/ligands/download/240.cif>) | `e0e17242e3aefd7e2679205cf180c46445ff8ead36237e75dcb7a38344c5d63a` |
| [ccd/565.cif](<https://files.rcsb.org/ligands/download/565.cif>) | `0d31070f7246415cb12b63631eeadf5ff77f4182e580be636edc7007bdc75c15` |
| [ccd/8GO.cif](<https://files.rcsb.org/ligands/download/8GO.cif>) | `bc71c85fa6debd8eb68a1a4a1bf3606b166e1a5dd10abe8a7fecf38108b203d7` |
| [ccd/AJL.cif](<https://files.rcsb.org/ligands/download/AJL.cif>) | `464429684f2f62dba42d93a5c2eabb9e67366bf055f4805a35c4e3c8437c5c03` |
| [ccd/AKU.cif](<https://files.rcsb.org/ligands/download/AKU.cif>) | `f86974dd0cb44fb9559ab5b5367df5b65854276c345c4d7b6b0aa92a8fe577eb` |
| [ccd/BRL.cif](<https://files.rcsb.org/ligands/download/BRL.cif>) | `502b0b72dc559404a8dbfa354cd6da549e272c6c5e50156068a889aa0933da0d` |
| [ccd/C27.cif](<https://files.rcsb.org/ligands/download/C27.cif>) | `3699a3d62e4395bb44c54b87c775d6acfa70ed14a79b2fa704b8ad8e73ca2662` |
| [ccd/L92.cif](<https://files.rcsb.org/ligands/download/L92.cif>) | `d10403fbe5702a6e77f0671dd72572b2c0078092b7443736b1171bd63786ad00` |
| [ccd/RO7.cif](<https://files.rcsb.org/ligands/download/RO7.cif>) | `46cd0bcd3bf7fdddf772300317d2db47afac5fe16bfd1210e252ab8abc01c8f8` |
| [ccd/RXT.cif](<https://files.rcsb.org/ligands/download/RXT.cif>) | `eb6239f83887d56a88ce713ebaac5cc27e6edfea9814e59a3b23a7eeb58c28dc` |
| [ccd/W8E.cif](<https://files.rcsb.org/ligands/download/W8E.cif>) | `5c86987e45656f8a1a7c8a6144878bf7bf2da71a4021385dd1e73760b4e57e3e` |
| [ccd/Z81.cif](<https://files.rcsb.org/ligands/download/Z81.cif>) | `3978336114c306d08533da8736863087fa6ce254068e6b6c3eed8a00bcddfe69` |
| [verified_acts.json](<https://www.ebi.ac.uk/chembl/api/data/activity/set/588811;588813;1419468;1419465;2191770;2191769;2509111;2509124;19233828;19233834;23194897;23194899;2005834;2005835;3258321;3258320;1792476;1792478;24896968;24896969;25899679;25899680;22812634;22812635.json>) | `3df9ffcb7eb4b25b652a8d94e92089284f8742492a18c89cc2b240ea598128db` |
| [verified_assay.json](<https://www.ebi.ac.uk/chembl/api/data/assay/set/CHEMBL1115167;CHEMBL4397899;CHEMBL4714135;CHEMBL4819550;CHEMBL5159510;CHEMBL5522136;CHEMBL762531;CHEMBL827222;CHEMBL901135;CHEMBL907105;CHEMBL980390;CHEMBL983195.json>) | `020487f296e50ac732d7b3b2aab28954c6fcf212c637261e68efd65714a1e7c7` |
| [verified_document.json](<https://www.ebi.ac.uk/chembl/api/data/document/set/CHEMBL1130725;CHEMBL1137590;CHEMBL1138315;CHEMBL1138459;CHEMBL1142834;CHEMBL1156304;CHEMBL1157199;CHEMBL4396884;CHEMBL4706688;CHEMBL4818992;CHEMBL5154753;CHEMBL5518231.json>) | `222dd3968e4a76e59d899db3b9b7ba471cab4c8e92b6a59e3700ca38ce274b7c` |
| [verified_molecule.json](<https://www.ebi.ac.uk/chembl/api/data/molecule/set/CHEMBL1092788;CHEMBL1093066;CHEMBL121106;CHEMBL1287854;CHEMBL1789941;CHEMBL181937;CHEMBL182100;CHEMBL216234;CHEMBL239641;CHEMBL239857;CHEMBL333304;CHEMBL385711;CHEMBL4445498;CHEMBL4466435;CHEMBL4520636;CHEMBL477095;CHEMBL478334;CHEMBL482993;CHEMBL4871062;CHEMBL5171119;CHEMBL5171560;CHEMBL519504;CHEMBL5549963;CHEMBL5562344.json>) | `057be5bc53a937d588f577ef627e9bb76005d2232ad5b09f15e007512f533b27` |
| [verified_target.json](<https://www.ebi.ac.uk/chembl/api/data/target/set/CHEMBL235;CHEMBL284;CHEMBL288;CHEMBL2971;CHEMBL4822.json>) | `03191141082a62af3235b7ead0013def626a9fac5a93aee79aeedec3effc8f7b` |
| [121304016.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/121304016/property/SMILES,InChIKey/JSON>) | `d99cf35929d6e53c032a91bcb5e671e13da39efaa734a5dd5d6c429233520f0a` |
| [135398735.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/135398735/property/SMILES,InChIKey/JSON>) | `b0aade72cf18095c5b9375d65fa35413dd5cdeee7e3f7547e4f82980e38ae921` |
| [1UBQ.cif](<https://files.rcsb.org/download/1UBQ.cif>) | `056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6` |
| [1UBQ.pdb](<https://files.rcsb.org/download/1UBQ.pdb>) | `d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161` |
| [1ZGY.pdb](<https://files.rcsb.org/download/1ZGY.pdb>) | `a6d4f8731f72af52785e1690bd46e9b4e36bd408ce7e9016abaa8d0122494a08` |
| [2733526.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2733526/property/SMILES,InChIKey/JSON>) | `28681999e2141039e1a48474aea1a48f9d6dfd1aa5a7ca1626cf3fc57a0d47bf` |
| [2IIV.pdb](<https://files.rcsb.org/download/2IIV.pdb>) | `c981a9ea80d5a225af72d91b7a33c45961428b38c514ae9e39307b21cb140706` |
| [2Q59.pdb](<https://files.rcsb.org/download/2Q59.pdb>) | `b93c75360a29c72f7b154593368582dd1251b944461a13526be7b4836bb2d059` |
| [2Q8S.pdb](<https://files.rcsb.org/download/2Q8S.pdb>) | `c79e7a9ddbf3d77ccb58d5bda69c9586ebd383903a14f3b7c7221338d33c1c52` |
| [2VA7.pdb](<https://files.rcsb.org/download/2VA7.pdb>) | `c2aac80d1f48677ac2a36f4cf4b791795db2559d0e76d333e751384dfe90fa50` |
| [39912.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/39912/property/SMILES,InChIKey/JSON>) | `70486013b7574434e84162806954ee3773354070d8b2d7814ed4ecfd020cb869` |
| [3G9E.pdb](<https://files.rcsb.org/download/3G9E.pdb>) | `bb991ccdf2a9212c16b217bed7efce60dfa4cb8f1dc854ad02d58ddcd8b64134` |
| [3HTB.cif](<https://files.rcsb.org/download/3HTB.cif>) | `0da3347c73f275d48197bda64a43abac3a9e8f40ff142d2f0196ca7d3657e98b` |
| [3HTB.pdb](<https://files.rcsb.org/download/3HTB.pdb>) | `69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7` |
| [3LHG.pdb](<https://files.rcsb.org/download/3LHG.pdb>) | `494bd42725d60053c5eaa36eeabfe8fe51b4e13670e0c327b44a680ceb9f6762` |
| [45375808.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/45375808/property/SMILES,InChIKey/JSON>) | `57080bf5da9ede3974bb0b4ecf87e59ee797ff94afd880af6c31bf53a3f34731` |
| [6IMO.pdb](<https://files.rcsb.org/download/6IMO.pdb>) | `2a56c627467959705edab6fcdff9ec7a8a5d57e74e86bb414fc70c9a42307135` |
| [6INK.pdb](<https://files.rcsb.org/download/6INK.pdb>) | `76b0674d47d9d24fa934a364d5f8157d5f4d9fe6896a638d89e654dbff43f5e2` |
| [6VGL.pdb](<https://files.rcsb.org/download/6VGL.pdb>) | `5ca47888ec1e571f039ecc150c873320c24f7f11b4b4ddbb38ae0b1b6b8e3ca8` |
| [75792.json](<https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/75792/property/SMILES,InChIKey/JSON>) | `11a8fd84c7d37c914db14eab7c64808400b0e7489f97e90cce9c4ac6fd873ac4` |
| [7W4Y.pdb](<https://files.rcsb.org/download/7W4Y.pdb>) | `1dd8bec2c96372152540658d51086af43ffa14d6a9121554200cd60ec60e7c7d` |
| [8WDN.pdb](<https://files.rcsb.org/download/8WDN.pdb>) | `29528e0c23a3274c43d3d29f89ca6dc30011dc6f161e10c657834c01710f0ca4` |
| [B3L.cif](<https://files.rcsb.org/ligands/download/B3L.cif>) | `bc3e20c90b6a25c07cbd26d6ecca23a4e1fe00f34fac6516e7b411b9898ef943` |
| [JZ4.cif](<https://files.rcsb.org/ligands/download/JZ4.cif>) | `adea84e7352ad38e5210cb555e62b100d692323739f709cfb4901fc7d6620e82` |
| [OMH.cif](<https://files.rcsb.org/ligands/download/OMH.cif>) | `abd888242f3a28ecf7a2ec75d07e2a7925d543079b319803b558a8e822a33a09` |
| [rf3 检查点](<https://files.ipd.uw.edu/pub/rf3/rf3_foundry_01_24_latest_remapped.ckpt>) | `364ef592fd8042a9cf4176d045015190f8322f961ccca38d891b20ca578d3bb0` |
| [rfd3 检查点](<https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt>) | `9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1` |
| [boltz2_aff.ckpt](<https://huggingface.co/boltz-community/boltz-2/resolve/main/boltz2_aff.ckpt>) | `dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e` |
| [boltz2_conf.ckpt](<https://huggingface.co/boltz-community/boltz-2/resolve/main/boltz2_conf.ckpt>) | `090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1` |
| [mols.tar](<https://huggingface.co/boltz-community/boltz-2/resolve/main/mols.tar>) | `39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7` |

</details>
