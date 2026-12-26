# W7 · 分子表示、部分电荷与相互作用指纹

**预印本前禁发**　[实验档案](../../dossiers/W7_chemprop_openff_mdanalysis_prolif.md) · [本地复现实例索引](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)

| 原始记录 | 摘要表 | 主键与计量单位 |
|---|---|---|
| [Chemprop](w7_chemprop_v2_audit.json) | [50 个母体](w7_chemprop_v2_summary.csv) | PubChem CID。预测列依次为 MolLogP 和 TPSA（Å²）。`drugs[].graph` 保存完整的原子向量、有向边向量、边索引和反向边索引 |
| [OpenFF 与 NAGL](w7_openff_nagl_charges.json) | [50 个母体](w7_openff_nagl_50drugs.csv) | CID、状态、构象号、从零开始的原子序号。电荷用 e，偶极矩用 D，距离用 Å，能量用 kcal/mol |
| [MDAnalysis 与 ProLIF](w7_mdanalysis_prolif_seams.json) | [逐姿势与读入路径](w7_prolif_fingerprint_loss.csv) | 样本组、分子和路径。每个指纹位由蛋白残基和配体侧相互作用类别确定。轨迹按 ps 索引 |

空表格单元和 JSON `null` 表示未适用、不可计算或分母为零。失败路径保留异常类别或退出码。验证集合按输入及路径区分，重复写法、运行模式、模拟帧和同一分子的构象均不计作独立药物。

**复核范围**　独立重算了 250 次随机写法的主模型排名与 4 个追加种子的排名、两套设备上的 Chemprop 运行指标、80 组十构象平均电荷和偶极误差、15 组五构象极差及逐类指纹计数。从结构 JSON 单独重放 123 个样本 × 7 条路径和 51 帧 × 5 种周期处理，指纹、路径退出码和 RMSD 均通过核对。RMSD 允许误差为 10⁻⁴ Å。

## 输入与校验值

取 [W2 面板](../codex_w2/w2_panel.csv) 中全部 50 条 `cohort=FDA` 记录。两类重点子集为 3 个有机硼母体和 6 个大环，均已计入 50。FDA 记录包含不同上市状态。结构由 [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) 按 CID 获取，产品关联沿用 [Drugs@FDA](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) 的归档。原始 URL 模板及母体选择见 [W2 来源](../codex_w2/w2_chem_seams_50drugs.json) 的 `sources`。

| 输入对象 | SHA-256 |
|---|---|
| W2 面板 CSV 全文件，读入后筛选 FDA | `9f6e40ad5ec0588e02a3b6d5ae10dc872c3901e6efeaadae3e336463cea6fe47` |
| W2 状态、轴标签及对照姿势清单 | `059ee067da804e9bc50b31fe8c1fa8bed8333f7bf74ad08d089eb073b3222841` |
| W2 归档的 FDA 数据压缩包 | `f96ca64661edb19972a4f521977d36abd20a652e1169dbcc45ee37b4019c1b53` |
| 50 个 CID 的 RDKit 双任务标签，Chemprop JSON 的 `model.target_csv` 按 UTF-8 原样编码 | `a8a1d4126f786bd852dfa99c46ea63941e602888ec0f922ab99dc1d128e04112` |
| Sage 2.3.0 所指向的 `openff-gnn-am1bcc-1.0.0.pt` | `7981e7f5b0b1e424c9e10a40d9e7606d96dcd3dd2b095cb4eeff6829f92238ee` |
| [3HTB 晶体结构](https://files.rcsb.org/download/3HTB.pdb) | `69c7b4776c588526160c587e14a36289f5f74b265cb0736fcbed47c4335adfa7` |
| [W2 受体](../codex_w2/w2_3htb_inputs.json) 中的 `receptor.pdbqt` | `35be78b0fc187694203c8640edc745676a8d3d9e7cdf2b7bfc5cdca46de0da7d` |
| [W4 公开坐标](../codex_w4/w4_3htb_frames.json) | `9126697be6d0d15c04bbe102f5f33f29e3b5b1fb54092687f687197239f985ed` |
| W4 原始 `3HTB_frames.npz`，含溶质全部氢原子 | `8a324f52e1ce1e8363fb6f3302e8c8225a6e4e99e3b691fa8c57b9c0e90508cd` |

每个姿势的 PDBQT 及散列见 `complexes[].pose_pdbqt` 和 `source.pose_sha256`。拓扑、系统、原始帧数组及夹具摘要见 `inputs.md_sha256`、`coordinates` 和 `topology.grompp`。3HTB 实验只使用指定的受体、配体和 FDA 子集。

## 版本与运行口径

Linux x86-64，AMD EPYC 9K65，Python 3.12.13，NumPy 2.5.5，SciPy 1.18.1，NetworkX 3.7。三个独立 Python 环境。CPU 推断使用单一张量线程。构象嵌入每个分子用 2 个 RDKit 线程。AutoDock Vina 每个分子用 1 个 CPU 线程。

| 环境 | 实测版本 |
|---|---|
| 预测 | [Chemprop 2.3.1](https://pypi.org/project/chemprop/2.3.1/)，RDKit 与 cuik-molmaker-pin 2026.9.2，Lightning 与 PyTorch Lightning 2.6.6 |
| 电荷 | OpenFF Toolkit 0.19.1，NAGL 0.6.1.post3，NAGL Models 2025.9.0，OpenFF Force Fields 2026.11.0.post1，OpenFF Units 0.4.0.post1，Pint 0.25.3，RDKit 2025.9.6，omsf-ambertools 26.0.0，OpenMM 8.4.0.post2，PyTorch Lightning 2.6.6 |
| 两个神经网络环境 | PyTorch 2.16.0+cu132，Triton 3.9.0。单张 NVIDIA RTX PRO 5000 72GB Blackwell，CUDA 13.2。Inductor 的图计数和失败状态随实验归档 |
| 结构与轨迹 | MDAnalysis 2.11.0，ProLIF 2.2.3，RDKit 2026.9.3，Meeko 0.9.0，Gemmi 0.7.5，Vina 1.2.7，OpenMM 8.6.1，GROMACS 2026.3（conda-forge，混合精度） |
| 继承的规则模型 | Open Babel wheel 3.1.1.23，Dimorphite-DL 2.1.0，W2 的 RDKit 2026.9.3 |

### 表示与排名

- `model.target_csv` 由每个母体的 `Crippen.MolLogP` 与 `CalcTPSA` 生成。50 行全部参与训练。两列分别按总体标准差缩放。64 维有向键消息传递，深度 3，均值聚合，64 维单隐层回归头。全批 Adam 320 轮，初始学习率 0.004，在从零计数的 220、290 轮各乘 0.25。主种子 12011。两次训练的参数名及张量字节散列一致，见 `model.state_sha256`。另 4 个种子仅评估初始化敏感性。
- 各分子按 `12011 + CID` 生成 5 个不同的非规范等价写法。保存写出顺序到原母体的双射，逐原子核对 CIP，按有向端点核对边。固定序号的立体对照独立于序列化测试。相同序号下的 `abs_delta` 与重新写出后读回的 `written_smiles_abs_delta` 分列。对映体定义限于输入中已标出的四面体中心。轴标签为 W2 的成对合成 CXSMILES 标注。
- 每列按预测值降序，同分沿用面板顺序。Top‑10 替换数是移出名单的分子数，位置变动数逐名次比较。Spearman ρ 和 Kendall τ-b 计入并列。每台设备的运行基准均为同一训练参数、FP32 eager、批量 1、加载进程 0。
- pH 7.4 的 66 条带电规则记录为 29 条 Open Babel 与 37 条 Dimorphite-DL（precision 0）。主分析取前者全部，再取后者独有的 Warfarin、Remdesivir、Sofosbuvir、Tenofovir alafenamide，覆盖酸和三种有明确磷构型的母体。其余记录保留为敏感性对照。该选择不估计体内丰度。13 个盐组合包含诊断性的 Propranolol 甲磺酸盐，10 个互变异构体由 RDKit 枚举，保留原四面体标签。对照组合不推定上市制剂组成。

### 电荷与构象

- [Sage 2.3.0](https://openforcefield.org/force-fields/force-fields/) 的 `NAGLCharges` 参数及权重散列均实测核对。[模型说明](https://docs.openforcefield.org/projects/nagl-models/en/latest/models/openff-gnn-am1bcc-1.0.0/) 列出特征和元素域。常规路径直接调用 Toolkit 的 `assign_partial_charges`，同时保留关闭归一化的读数。跨写法按重原子映射和同一母原子上氢的次序还原，核对元素、键型和边。
- 15 个柔性母体各取同一池的前 5 个 ETKDGv3 构象。未指明的构型在每个池中固定为规范异构 SMILES 字典序首项。保存选择结果、坐标和逐构象电荷。共用几何时取第 1 个构象。变动几何时分别用各自的输入构象。偶极向量使用全原子几何中心，带电分子的偶极依赖原点。
- 开放对照按 [OpenFF RDKit ELF 选择器](https://docs.openforcefield.org/projects/toolkit/en/latest/api/generated/openff.toolkit.utils.toolkits.RDKitToolkitWrapper.html) 取低相互作用能的 2%，RMS 容差 0.05 Å，上限 10。初始 600 个构象，选出 1–9 个时按同一种子扩至 1,800 个。逐一用 AmberTools 做 AM1-BCC，再等权平均。保留不足 10 个时的初选记录。AmberTools 接口不提供专有 `am1bccelf10` 的实现，两种实现的等价性未验证。
- `sage_charges` 独立调用 `ForceField.get_partial_charges`。事后对照 `comparator_order` 对 Tenofovir alafenamide、Omeprazole、Esomeprazole、Famotidine 和 Naproxen 各固定第一个入选构象。使用前述 5 种原子排列重复单构象 AM1-BCC，核对映射后的最大差。
- `runtime` 的 `names`、`kind` 与每组 `modes` 行号对应。原始张量使用 NAGL 随附的图表示与同一模型权重。先以 Naproxen 运行单例，整模型编译成功后才扩到 80 条。成功返回不保证无分图，记录中保留分图计数。另测 14 个线性层单独编译。若切换精度触及 Dynamo 重新编译次数上限，保留该失败并另记重置缓存后的读数。
- `device_context` 记录单例的模型、原子特征和线性层设备类型。常规迁移及显式张量上下文分别记录。CUDA 图路径的设备不一致为显式失败，结果不以零补齐。这里仅测试 NAGL 内置图实现。
- `pair_sum_kcal_mol` 是真空下 332.0637133 × Σᵢ<ⱼ qᵢqⱼ/rᵢⱼ，`nonlocal_sum_kcal_mol` 只计相隔三条或更多共价键的原子对。二者均为输入几何上的电荷诊断量。每个分子的偶极 RMSE 在相同 10 个构象上比较 NAGL 和平均电荷，跨分子再等权汇总。原子差为 NAGL 减开放对照，离群阈值严格大于 0.10 e。SMARTS 标签允许重叠。

### 坐标与指纹

- W2 受体 PDB 中 1,300 个已观察重原子均与 W4 初始坐标匹配。指纹共用 W4 补全并加氢的蛋白，含末端 LEU164。两批对接分别保留原母体与 W2 立体挑战对照。Vina 首姿势仅作格式夹具，分数和原始 PDBQT 随表归档。另按母体首姿势分数小于零分层。
- `charge_control` 为事后诊断。将 33 个主分析状态分别中和并与母体按手性匹配，把原姿势的重原子坐标映射回带电图，再补氢和导出。每组共用的重原子坐标散列与对应母体相等。这些带电图未重新对接或评分。每个状态都以自身的显式氢 SDF 为参照。
- 先用 Meeko 模板还原，再将所有路径共用的坐标固定至 0.001 Å。逐条核对元素与重原子坐标多重集以及保留氢坐标。直接的 MDA 转换与朴素转换分开。后者只取 PDBQT 的元素名和坐标，剔除闭环虚拟点，保留极性氢，由 RDKit 按距离建键。无 `CONECT` PDB 分去氢默认读入和保留全氢两种。重原子 SDF 分默认与 [ProLIF 的隐式氢选项](https://prolif.readthedocs.io/en/stable/notebooks/pdb.html)。
- 每个复合物、每条路径均用独立进程。退出 0 表示取得指纹，1 表示捕获异常，2 表示 RDKit 返回空对象。后两者为复现程序的编码。诊断信息和停用提示分列。两端空集的逐复合物 Jaccard 记 1。汇总精确率、召回率和合并 Jaccard 使用成功配对的 TP、FP、FN 之和。关键位指 HBDonor、HBAcceptor 或 PiStacking。
- 原 W4 模拟为显式 TIP3P、25 ps、2 fs 步长、0.5 ps 间隔，含初始帧共 51 帧。JSON 保留 2,655 个溶质原子的完整序列和整分子周期平移。原点移动沿用 W4 事后选定的盒边界。另以未平移原点的整片段回卷作对照。RMSD 以原始第 0 帧为参考，Cα 拟合在独立副本上完成。GROMACS 的零步 TPR 仅验证读入。保留实际电荷、质量、LJ 和键连，无动力学积分。固定 `gen-seed`、`ld-seed` 为 12011 后，两次制备的 TPR 散列相同。

## 复现入口

从仓库根目录执行。令 `CP`、`OFF`、`MDA` 分别指向三个环境的 Python，`WORK` 指向空的可写目录。下列小例子只需本仓库及已安装的环境，结构重放无需重新对接。使用 Linux 的进程派生方式。

```sh
set -eu
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=12011
A=upstream_disclosures/MRE-W7_chemprop_v2_stereo_and_order.py
B=upstream_disclosures/MRE-W7_openff_nagl_charges.py
C=upstream_disclosures/MRE-W7_mdanalysis_prolif_seams.py
W2=evidence/codex_w2
W7=evidence/codex_w7
mkdir -p "$WORK/out"
"$CP" "$A" example "$W2"
"$OFF" "$B" example "$W2/w2_panel.csv"
"$MDA" "$C" example "$W7/w7_mdanalysis_prolif_seams.json" "$WORK/crystal"
"$MDA" "$C" replay "$W7/w7_mdanalysis_prolif_seams.json" "$WORK/replay"
```

全量 CPU 重算使用同一组变量。`PATH` 需要包含 AmberTools 命令行入口和 GROMACS 的 `gmx`。同一工作目录只用于相同版本和输入。构象与半经验计算会缓存每个成功或失败的尝试。最后的结构生成步骤还需将 `INPUT_W2` 指向含 `compounds`、`replay/data`、原始晶体和两张输入表的 [W2 工作区](../codex_w2/README.md)，`INPUT_MD` 指向含系统 XML、原子表、NPZ 和 `pbc_run.json` 的 [W4 工作区](../codex_w4/README.md)，其同级目录 `results` 中需有 `w4_3htb_frames.json`。

```sh
"$CP" "$A" cpu "$W2" "$WORK/cp" "$WORK/out"
export PATH="$(dirname "$OFF"):$PATH"
charge_run() {
  stage=$1
  shift
  "$OFF" "$B" "$stage" "$W2/w2_panel.csv" "$WORK/elf" "$WORK/out" --jobs 8 "$@"
}
charge_run conformers
charge_run charges
charge_run sage
charge_run runtime
charge_run cpu_context
charge_run conformers --expand
charge_run conformers --state
charge_run conformers --state --expand
charge_run comparator
charge_run audit
"$MDA" "$C" dock "$INPUT_W2" "$INPUT_MD" "$WORK/md" "$WORK/out" --jobs 4
"$MDA" "$C" audit "$INPUT_W2" "$INPUT_MD" "$WORK/md" "$WORK/out"
```

可选 CUDA 复核使用调度器分配的单设备环境，复用 CPU 阶段的工作目录和已保存模型。仅在设备已分配、可见性已由调度器配置后运行。Chemprop 使用 `CUBLAS_WORKSPACE_CONFIG=:4096:8`，FP32 矩阵乘精度为 `highest`。

```sh
export CUBLAS_WORKSPACE_CONFIG=:4096:8
"$CP" "$A" cuda "$W2" "$WORK/cp" "$WORK/out"
charge_run cuda
charge_run cuda_context
```

释放设备后运行 `charge_run audit` 合并电荷记录。两次实测结束时的设备使用率均为 0%，显存占用均为 14 MiB。
