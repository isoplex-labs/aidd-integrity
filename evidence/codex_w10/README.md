# W10 · 公开体系的力场、映射和数据复核

**预印本前禁发**　[实验档案](../../dossiers/W10_ff_conversion_openfe_datasets.md) · [本地复现实例索引](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md) · [输入清单](w10_public_inputs.csv) · [交付校验和](SHA256SUMS)

| 模块 | 逐项记录 | 复核入口 |
|---|---|---|
| A　拓扑、能量和电荷 | [JSON](w10_ff_conversion_audit.json) · [786 行比较](w10_ff_conversion_table.csv) · [198,401 个力向量](w10_force_vectors.csv) | [脚本 A](../../upstream_disclosures/MRE-W10_ff_parmed_interchange_audit.py) 生成的 JSON 字段 `summary.per_amino_acid`、`proteins[].per_residue`、`order_replay`、`chemistry[CID_状态]` |
| B　映射、受体和动力学 | [JSON](w10_openfe_and_lincs_audit.json) · [11,386 行映射](w10_openfe_mapping_table.csv) · [180 次 MD](w10_lincs_table.csv) | [脚本 B](../../upstream_disclosures/MRE-W10_openfe_mapping_and_lincs.py) 生成的 JSON 字段 `series`、`peptide_control`、`hybrids`、`isolated_controls`、`md.systems`、`md.runs` |
| C　分子身份、标签和预测 | [JSON](w10_litpcba_and_tdc_hygiene.json) · [15 靶点](w10_litpcba_15targets_hygiene.csv) · [8 端点](w10_tdc_admet_hygiene.csv) | [脚本 C](../../upstream_disclosures/MRE-W10_litpcba_tdc_hygiene.py) 生成的 JSON 字段 `lit`、`fixed_score_docking`、`tdc[端点].duplicate_rows`、`tdc[端点].splits[].rf` |

## 离线检查

在仓库根目录执行。仅使用 Python 标准库，保留断言。校验内容包括逐原子力二进制摘要及范数、CMAP 分项、映射与实验标签、速度和质量一致性、逐帧峰值、45 次重放及每轮预测分数。CSV 空白单元格表示不适用或没有输出。Python 库调用记录返回结果、异常类或警告，外部进程记录退出码。`−11` 表示进程被信号 11 终止。

```bash
A=upstream_disclosures/MRE-W10_ff_parmed_interchange_audit.py
B=upstream_disclosures/MRE-W10_openfe_mapping_and_lincs.py
C=upstream_disclosures/MRE-W10_litpcba_tdc_hygiene.py
for f in "$A" "$B" "$C"; do python3 -B "$f" --verify evidence/codex_w10 || exit 1; done
shasum -a 256 -c evidence/codex_w10/SHA256SUMS
python3 scripts/audit_firewall.py
```

## 输入与版本

[76 个公开输入及完整 SHA-256](w10_public_inputs.csv)给出实际下载 URL 或仓库内公开缓存路径。每个压缩包内的 SDF、网络、受体、标签文件及模板摘要分别在对应 JSON 中。软件二进制、模型、力场资源见 A 的 `environment.resources_sha256`、B 的 `md` 和 `peptide_control`。原始文件摘要保留生成器写入的时间等信息。参数正文、坐标、向量和预测另存与文件头无关的摘要。浮点数组按行连续，以小端 float64 序列化。

- A 使用 [RCSB 1UBQ](https://www.rcsb.org/structure/1UBQ)、[1CRN](https://www.rcsb.org/structure/1CRN)、[3HTB](https://www.rcsb.org/structure/3HTB)、[JZ4](https://www.rcsb.org/ligand/JZ4)、[公开 FDA 面板](../codex_w2/w2_panel.csv)和 [W7 主微观状态](../codex_w7/w7_chemprop_v2_audit.json)。只取 FDA 行。33 个 pH 7.4 状态中 29 个来自 Open Babel、4 个来自 Dimorphite，其中 24 个净带电、9 个为净电荷零的两性离子。6 个大环复测使用种子 7311，未增加药物数。
- B 固定 [OpenFF PLB 922df8e](https://github.com/openforcefield/protein-ligand-benchmark/tree/922df8e1c868f9597e8b562b92f463e83e3a45b7) 和 [OpenFE IndustryBenchmarks2024 28bc504](https://github.com/OpenFreeEnergy/IndustryBenchmarks2024/tree/28bc504031c6096d9da99bb2668a5969ed1308d4)。前者全部 15 个系列，后者取指定靶点及 Janssen BACE 子集的 25 组。841 条配体记录有 754 条带数值测量，缺失项留空。PLB 的 Ki、IC50、pIC50 统一到 log₁₀ M。仅原有 `r_exp_dg` 的边填写 kcal/mol。
- C 使用 [LIT-PCBA](https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz)，SHA-256 为 `93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d`。[W8 对接记录](../codex_w8/w8_litpcba_vs_enrichment.json)只提供固定样本与 Uni-Dock 1.2.0 分数，已逐一核对 SID、源文件行号和分数摘要。本次没有重新对接。
- [TDC ADMET Group](https://tdcommons.ai/benchmark/admet_group/overview/) 的 [Harvard Dataverse 文件 4426004](https://dataverse.harvard.edu/api/access/datafile/4426004) 在本次访问中返回 HTTP 403。使用 [Zenodo 公开快照](https://zenodo.org/records/20180944)（2026-03-24，存档者记录使用 PyTDC 0.3.8）中的 `train_val.csv`、`test.csv`，包 SHA-256 为 `8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b`，未验证其与原 ZIP 字节相同。8 个端点的唯一输入字符串数均与 [TDC 源码](https://github.com/mims-harvard/TDC/tree/c310c35f27e3f506411018ac43d97b8ba23ca652/tdc)一致。按规范结构和标签的多重集核对，[DeepChem Lipophilicity](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv) 覆盖 4,200/4,200 条，[BBBP](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv) 覆盖 2,030/2,030 条。后者另有 9 条可读记录和 11 条解析失败。
- MD 环境使用 Python 3.12.16、AmberTools 24.8 `cuda_None_nompi_py312h4265c8b_104`、GAFF2 2.2.20、ParmEd 4.3.1、OpenMM 8.4.0 Reference、RDKit 2026.03.1、OpenFF Toolkit 0.19.1、Interchange 0.5.5、openff-forcefields 2026.11.0、openff-amber-ff-ports 2025.09.0、NAGL 0.6.1、模型集 2026.09.0、PyTorch 2.15.0。Open Babel 分别使用 wheel 3.1.1.23 自报的 3.1.0 和 conda 3.2.1。
- 映射环境使用 Python 3.12.16、OpenFE/GUFE 1.13.2、lomap2 3.3.0、Kartograf 包 2.0.0（`__version__` 自报 0.0.0）、RDKit 2025.09.6、OpenMM 8.4.0、PyYAML 6.0.5。C 使用 Python 3.12.13、RDKit 2026.09.2、scikit-learn 1.10.0、pandas 3.1.2、Open Babel 3.1.0。三者均用 NumPy 2.5.5、SciPy 1.18.1、NetworkX 3.7。

## CPU 实测复现

从仓库根目录开始，沿用上面的 A、B、C 变量。`MD`、`MAP`、`ML` 分别指向上述三个环境，`OBABEL_OLD` 与 `OBABEL_NEW` 是两个 obabel 可执行文件的绝对路径。`WORK` 为新的可写绝对路径。GROMACS 2026.4 使用 GNU 11.2.0、CMake 3.31.10、Ninja 1.13.0 和 FFTW 3.3.11 构建。若已有相同的双精度 CPU 构建，可直接指定 `GMXBIN`。

```bash
set -eu
mkdir -p "$WORK"/{home,tmp,cache}
export HOME="$WORK/home" TMPDIR="$WORK/tmp" XDG_CACHE_HOME="$WORK/cache"
export PKG_CONFIG_PATH="$MD/lib/pkgconfig"
export AMBERHOME="$MD" OPENFE_PYTHON="$MAP/bin/python" OBABEL_OLD OBABEL_NEW
export PATH="$MD/bin:$(dirname "$OBABEL_OLD"):$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
export CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" GMX_DISABLE_GPU_DETECTION=1 GMX_MAXBACKUP=-1
ulimit -c 0
curl -fL https://ftp.gromacs.org/gromacs/gromacs-2026.4.tar.gz -o "$WORK/gmx.tar.gz"
echo "58eda60979b124fcf9dff8b1b63cedfbc72fdb36d99e921dc1bdc310571098b6  $WORK/gmx.tar.gz" | sha256sum -c -
tar -xzf "$WORK/gmx.tar.gz" -C "$WORK"
cmake -S "$WORK/gromacs-2026.4" -B "$WORK/build" -G Ninja -DCMAKE_INSTALL_PREFIX="$WORK/gmx" \
  -DGMX_DOUBLE=ON -DGMX_NNPOT=OFF -DGMX_GPU=OFF -DGMX_FFT_LIBRARY=fftw3 \
  -DFFTW_LIBRARY="$MD/lib/libfftw3.so" -DFFTW_INCLUDE_DIR="$MD/include" -DCMAKE_PREFIX_PATH="$MD" \
  -DGMX_SIMD=AVX2_256 -DGMX_BUILD_OWN_FFTW=OFF -DGMX_BUILD_UNITTESTS=OFF \
  -DGMX_INSTALL_NBLIB_API=OFF -DBUILD_TESTING=OFF -DGMX_EXTERNAL_BLAS=OFF -DGMX_EXTERNAL_LAPACK=OFF \
  -DGMX_BUILD_HELP=OFF -DGMX_USE_PLUMED=OFF -DGMX_USE_COLVARS=NONE \
  -DCMAKE_INSTALL_RPATH="$MD/lib;$WORK/gmx/lib" -DGMX_HWLOC=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build "$WORK/build" --parallel 40
cmake --install "$WORK/build"
export GMXBIN="$WORK/gmx/bin/gmx_d"
```

**最小现场复现**　三个命令分别重做 1UBQ 的 CMAP 对照和泼尼松重复选参、1UBQ 单种子温度对照、hERG 的第一个拆分。三项在独立工作目录均返回 0。重复选参的两种输出频次会浮动。

```bash
"$MD/bin/python" "$A" --stage witness --work "$WORK/mini-a"
"$MD/bin/python" "$B" --stage witness --work "$WORK/mini-b"
"$ML/bin/python" "$C" --stage witness --work "$WORK/mini-c"
```

**全量复现**　脚本会下载缺失的公开文件，并核对输入摘要。在 `$WORK/raw` 预放同名、同摘要的文件可复用缓存。计算结果写入独立目录。B 的转角压力测试会保留失败进程的返回码。重放结果中的时间戳、随机选参频数、迭代轨迹和极端应力下的退出状态可能变化。

```bash
"$MD/bin/python" "$A" --run --jobs 20 --work "$WORK" --evidence "$WORK/out"
"$MD/bin/python" "$B" --run --jobs 20 --work "$WORK" --evidence "$WORK/out"
"$ML/bin/python" "$C" --run --jobs 24 --work "$WORK" --evidence "$WORK/out"
```

## 读数与对照口径

**A**　`method − reference` 为差值方向，能量 kJ/mol，力 kJ·mol⁻¹·nm⁻¹。`rms_norm` 是原子力差向量范数的均方根，`component_rmse` 另按三个分量平均。原子从 0 编号，残基从 1 编号。真空采用覆盖所有原子对的无移位截断与双精度 TRR，OpenMM 用 NoCutoff。显式水用 TIP3P、1 nm、96³、五阶 PME，以电荷置零分离 LJ，并独立计算 1–4 项。取空白或 A 构象，HIS 按 HIE，1CRN 使用 SSBOND 配对。CMAP 类型统计合并 CYX/CYS 和 HIE/HIS。

OpenFF 用 `openff-2.3.0.offxml` 和 `openff-gnn-am1bcc-1.0.0.pt`。为对应完整键项，显式设 `add_constrained_forces=True`，默认输出另列。两端库仑常数均为 138.93545764438 kJ·nm·mol⁻¹·e⁻²。只将 `fudgeQQ` 从 0.833333 改回 0.8333333333。复合物用 3HTB 实测残基、晶体 JZ4 和 `ff14sb_off_impropers_0.0.4.offxml`。86 个 Sage 配体算例和复合物均有零个虚拟位点，含虚拟位点的模型未在此检验。ETKDGv3 对 15 条输入的未指定中心补入了会改变 InChIKey 的构型，未观察到指定中心翻转。

GAFF2 以 SDF 直读和 Open Babel 3.2.1 转 MOL2 对照，均显式传入净电荷，AM1-BCC 后运行 `parmchk2` 和 `tleap`。数值选项 1、2 与各自显式 `-p` 参照逐字节相同。`direct_g1_frcmod` 在 GAFF2 基底上载入 GAFF 补参，`direct_numeric` 载入 GAFF2 补参。直接用 RDKit 读中间 MOL2 有 39/83 次失败，不能据此推断最终 Amber 键表损坏。Open Babel 以原子映射旁路确认顺序，再按邻居排列和双键参考取代基纠正表观翻转。

**B**　`map0` 为零基 `A>B` 对。发布网络分开保留。每个系列内对有向配体对去重后重算，另查 4 对同连接不同立体的配体。三种 LoMap 都设 `shift=False`，`(threed,max3d)` 依次为 `(False,0)`、`(False,1)`、`(True,1)`。反转判据要求两端已指定、至少三个共同重原子邻居、置换奇偶及有符号体积均反转。映射校验调用 `RelativeHybridTopologyProtocol._validate_mapping`。`network_coverage.screened` 额外剔除偏移大于 3 Å 或旧重原子键长变化大于 25% 的映射，仅用于敏感性分析。

先单独调用 OpenFE 坐标赋值方法。按旧端手性体积变号或最大键长相对变化大于 6 选择 8 对，再调用 `get_system_mappings(fix_constraints=True)` 和完整 `HybridTopologyFactory`。使用 Sage、真空、全部 λ 为零、最小化上限 2,000 次，随后以 300 K、1 ps⁻¹、2 fs 积分 1,000 步，每 50 步重判原配体构型。同一 A 端另做独立对照。此筛选富集了高风险样本。

GROMACS 使用 ff14SB、TIP3P、PME、LINCS 阶数 4、一次迭代、警告角 30° 和 300 K V-rescale。3HTB–JZ4 采用观测的 163 个残基，JZ4 无手性，监测蛋白 Cα、Ile/Thr Cβ。9 个原始 AC3 位点残基均在 4.5 Å 内。两种体系从原始水盒各自最小化至最大力低于 500 kJ·mol⁻¹·nm⁻¹，1,500 步上限的预试验单列。72 次基础与质量对照各 2 ps，108 次转角扫描和复测各 1 ps。以拓扑平衡键长为参照，每步检查最小镜像下的键长与手性体积。短时显式水轨迹仅用于诊断起始阶段。

**C**　按靶点分别统计规范异构 SMILES、去立体连接、最大有机片段中和后的母体及其去立体版本。原始 SMILES 无多组分记录。129 个模板中 22 个 RDKit MOL2 读取失败，改用对应 RCSB CCD。其中 5 个重原子图不同，另列 `rdkit_only` 与 `graph_matched`。Morgan 半径 2、2,048 位、忽略立体，按最高模板相似度排序。≥0.85 和 ≥0.90 均只命中 PKM2 的两个活性结构，均为规范结构全同。EF1% 取 ⌊N/100⌋，边界并列按比例分配，BEDROC α=80.5。冲突组整体删除，同标签重复仅留首次。

TDC 固定原测试文件，调用锁定源码中的 scaffold 拆分函数，训练验证比 0.875/0.125，种子 1–5。256 棵树，`max_features=sqrt`。`raw` 为原拆分，`purge` 只移除与测试重叠的训练行，`size_control` 在非重叠训练集中等数随机删除，分类还匹配类别。`clean` 用六种键的并集作传递闭包，按测试、验证、训练的优先顺序保留首条。`all` 使用相同的可评分测试行，`unique` 使用去重后的共同子集。`single_organic_parent` 只接受单个有机组分及不超过 6 个重原子的无机附属片段，保留母体立体和互变异构形式。311 行触及互变异构枚举上限，`enumerable` 另从清洁拆分剔除这些行。

分类冲突为同组标签不等。回归阈值为跨度大于 1 log 单位，清除率用 log₁₀ 判阈、用原单位评估。PPBR 使用大于 10 个百分点。AqSolDB 测试行 1159、1160 的氮价态无效，主分析评分 1,995/1,997 条，另列训练均值回填敏感性。回归统一报告 RMSE 方便比较，各端点的[官方榜单指标](https://tdcommons.ai/benchmark/admet_group/overview/)另有 MAE 或 Spearman 相关系数。`raw_minus_purge_all_mean` 以原始值减去仅清除测试重叠后的值，AUROC 正值与 RMSE 负值指向原始表观优势。

