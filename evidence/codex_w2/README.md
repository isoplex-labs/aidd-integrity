# W2　化学、筛选决策与结构管线证据包

**状态**　预印本前禁发。全部分子及结构为公开数据或注明来源的诊断对照。参见[审计档案](../../dossiers/W2_chem_docking_decision_impact.md)。

## 如何读数据

| 文件 | 主键和内容 |
|---|---|
| [w2_panel.csv](w2_panel.csv) | 50 个有 FDA 产品记录的母体和 1 个额外 E/Z 对照。按 PubChem CID 关联 |
| [w2_chem_seams_50drugs.json](w2_chem_seams_50drugs.json) | `summary` 给出各项分母，`drugs` 保留 50 条实测，`extra_non_panel` 单列 Combretastatin A4 |
| [w2_vs_decision_impact_full.json](w2_vs_decision_impact_full.json) | `within` 含 14 组重复，`contrasts` 含 19 组跨条件比较。`case_studies` 列入选变动，`vina` 含 180 次 CPU 结果 |
| [w2_vs_intervals.csv](w2_vs_intervals.csv) | 611 行均值及 95% 百分位区间，含 13 项指标，比例以 0–1 表示 |
| [w2_pipeline_seams.json](w2_pipeline_seams.json) | LigandMPNN、BindCraft、Protenix 和 ipSAE 的触发输入、实测、测量边界及提交版本 |
| [w2_3htb_inputs.json](w2_3htb_inputs.json) | 冻结的受体 PDB/PDBQT、配体清单、256 个公开配体 PDBQT、6 个大环的柔性及刚性环 PDBQT |
| [w2_unidock_macrocycle_and_grid.json](w2_unidock_macrocycle_and_grid.json) | `macrocycle_table`、两档网格的重复比较、逐配体各模式分数、首姿势坐标散列及闭环原子坐标 |

### 不用对接软件的复核

从仓库根目录运行，环境只需 Python、NumPy 与 SciPy。此检查不会初始化加速设备，也不重新执行对接。

```bash
python -B upstream_disclosures/MRE-W2_verify.py
```

[复核程序](../../upstream_disclosures/MRE-W2_verify.py)从逐轮原始报告分数与逐对位移平方和重算 235 组比较。它按两两符号积重算 Kendall τ-b，以多项式频数枚举轮次重采样，逐项核对 3,055 个指标和 611 个区间。另核对 50 个母体、输入散列、结构索引、闭环距离与 Top‑10 名单。它能检查证据包内部一致性，不能从散列还原坐标。

### 计数与口径

- `b64_w1` 表示每批 64 个配体、1 个工作进程。每个解析条件、每个配置有 5 轮，按 `r0` 到 `r4` 编号。`omp6` 和 `omp1` 沿用原归档的解析设置。两组命令都请求 6 个 CPU 线程，后者另传串行解析开关。
- `all_pairs` 是同配置下 10 个不同轮次对的平均。`fixed_r0` 按原报告把第 0 轮固定，与其他四轮比较。`matched` 按相同轮号跨配置比较。不同配置共享轮号不能保证共享随机轨迹。
- `scores_by_id`、`xyz_sse_milliangstrom2_by_id` 和 `manifest.ligands` 共用从 0 开始的 ID。位移平方和除以该配体重原子数，开方后再除以 1,000 得到 Å。使用相同受体坐标系，不做对称置换。
- 依原始三位小数，按整数比较严格分差阈值。`float_threshold_disagreements` 保留浮点比较会误判的样本。相关系数对并列作校正，名单按分数升序、再按数字 ID 升序。无实测活性真值。
- `pH7_4` 比较未带电母体与两种规则模型，区分净电荷和局部电荷。pKa 例证可由 [PUG View](https://pubchem.ncbi.nlm.nih.gov/docs/pug-view) 的 Dissociation Constants 栏目查询。对接实验使用冻结的输入形式。
- 未指定立体中心的挑战对仅用于解析对照。坐标、真实分子图与模板恢复结果分别核对。受体内首姿势用 `vina.dock`，未放置构象的结果以 `unplaced` 单列。

## 来源与版本

依据 [Drugs@FDA](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) 的 Products、Applications、MarketingStatus 三表关联产品，保留 6 位申请号和产品号的前导零。状态 1、2、3 分别表示处方、非处方、已停止销售的产品记录。表中母体结构来自 [PubChem](https://pubchem.ncbi.nlm.nih.gov/)，`fda_ingredient` 保留原盐型或成分名称。Rifampicin 对应 Rifampin，Cyclosporine A 对应 Cyclosporine。Ixazomib 使用活性硼酸部分，产品记录为枸橼酸形式。额外诊断分子不计入药物比例。

[3HTB](https://www.rcsb.org/structure/3HTB) 固定库按原清单排序，包括 JZ4 和 255 个公开 NCI 分子。大环实验取前 50 个，其中无 `G0`。原始固定库的 RDKit 版本随清单记录。重新准备的 FDA 母体和大环使用 RDKit 2026.9.3。两者的输入文件均保留，避免重新嵌入引入新的差异。

实测使用 Python 3.12.13、RDKit 2026.9.3、Meeko 0.9.0、PoseBusters 0.7.0、AutoDock Vina 1.2.7、Uni-Dock 1.2.0、NumPy 2.5.5、SciPy 1.18.1。独立 CPU 环境另用 Open Babel wheel 3.1.1.23、Dimorphite-DL 2.1.0、ProDy 2.6.1、CPU 版 PyTorch 2.9.1、Biotite 1.4.0、Gemmi 0.7.5。ipSAE 采用 v4，具体提交见结构证据。

## 复现实验

以下命令以仓库根目录为当前目录，`WORK` 为新建的独立工作目录，`PY` 和 `AUX` 分别为化学与扩展 CPU 环境的解释器。两个环境使用同一版化学库。源码脚本位于 [upstream_disclosures](../../upstream_disclosures/)。

```bash
set -eu
: "${WORK:?}" "${PY:?}" "${AUX:?}"
mkdir -p "$WORK"
M=upstream_disclosures/MRE-W2
E=evidence/codex_w2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" unpack "$WORK/replay" --bundle "$E/w2_3htb_inputs.json"
"$PY" -B "${M}_chemical_identity.py" "$E/w2_panel.csv" "$WORK/compounds" --jobs 6
"$PY" -B "${M}_pose_controls.py" "$WORK/compounds" "$WORK/replay/data" --jobs 8
"$AUX" -B "${M}_panel_report.py" "$E/w2_panel.csv" "$WORK/compounds" "$WORK/chem.json"
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" vina "$WORK/replay" --jobs 6
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" check-rifampicin "$WORK/replay"
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" vina "$WORK/replay" --jobs 5 --vina-size 28
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" check-rifampicin "$WORK/replay" --vina-size 28
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" vina "$WORK/replay" --jobs 5 --vina-size 28 --rigid-only
```

**加速设备阶段**　只在已取得独占授权并已通过 `CUDA_VISIBLE_DEVICES` 限定单卡的环境中执行。此处的 `UNIDOCK` 是已安装二进制的路径。实测由仓库租约助手取得设备，外层 `finally` 在进程结束后立即释放。复核报告全部在 CPU 上生成。

```bash
"$PY" -B "${M}_unidock_macrocycle_and_seams.py" unidock "$WORK/replay" --binary "$UNIDOCK"
```

释放设备后运行报告脚本。原始证据还在 `release_check` 中记录当次助手回读。重放时可用 `--release-sample` 依次传入实际的利用率百分数、已用显存 MiB 和该工作者剩余租约数。省略时报告不产生该字段。

```bash
"$PY" -B "${M}_docking_report.py" "$WORK/replay" "$WORK/docking.json"
```

每种引擎及盒长的第一轮柔性大环首姿势保存在 `first_model_pdbqt`，共 24 个模型。Vina 的 `flex`、`rigid` 对应 30 Å 主实验，带 `_28` 后缀的两项为后加对照。每个盒长另对利福平做 1 次同种子复核。Uni-Dock 的 `r0`、`r1`、`r2` 代表独立调用。总计 6 次柔性环与 2 次刚性环调用。闭环筛查按恢复键长大于 2 Å 统计，独立于低分判据。

**原始筛选分片**　如有原归档，`PARALLEL` 与 `SERIAL` 指向各自包含 `b*_w*_r*/` 的目录，目录中保留 `run.json`、每进程的 `result.json` 和 `poses.npz`。下列命令重跑 Vina 对照。仅核对表中统计时，使用前述离线复核即可。

```bash
"$PY" -B "${M}_screening_statistics.py" "$WORK/replay/data" "$PARALLEL" "$SERIAL" \
  "$WORK/control" "$WORK/screen.json" --replay-vina --csv "$WORK/intervals.csv"
```

**结构管线**　`REPOS` 下提供 [LigandMPNN](https://github.com/dauparas/LigandMPNN/tree/26ec57ac976ade5379920dbd43c7f97a91cf82de)、[BindCraft](https://github.com/martinpacesa/BindCraft/tree/7713aa0d0d351e4117a8befeb8541f3a8ebd3368) 和 [Protenix](https://github.com/bytedance/Protenix/tree/85767b811c40ed46e73a9b39519cf6bfca8701ba) 对应版本的只读 Git 目录。以下是依赖的公开结构、源码及执行方式。脚本仅运行解析、重编号、写出、接口选择和评分，不加载训练权重。

```bash
D="$WORK/public"
mkdir -p "$D/examples"
for id in 3HTB.pdb 3HTB.cif 1A22.pdb 1SVX.pdb; do
  curl -fsSL "https://files.rcsb.org/download/$id" -o "$D/$id"
done
for id in ASN JZ4 NAG BMA HOH; do
  curl -fsSL "https://files.rcsb.org/ligands/download/$id.cif" -o "$D/$id.cif"
done
IP=https://raw.githubusercontent.com/DunbrackLab/IPSAE/6174cf9e71cb1bd660cc805856a18c4871a6dec3
curl -fsSL "$IP/ipsae.py" -o "$D/ipsae.py"
for tail in full_data_0.json model_0.cif; do
  file="fold_aurka_0_tpx2_0_$tail"
  curl -fsSL "$IP/Example/$file" -o "$D/examples/$file"
done
CD=https://raw.githubusercontent.com/sokrypton/ColabDesign/8fd167defd1b0f98e29f00584ff4f3987e6935dc/colabdesign
curl -fsSL "$CD/af/prep.py" -o "$D/colab_af_prep.py"
curl -fsSL "$CD/af/utils.py" -o "$D/colab_af_utils.py"
curl -fsSL "$CD/shared/protein.py" -o "$D/colab_shared_protein.py"
"$AUX" -B "${M}_structural_orchestration.py" "$REPOS" "$D" "$WORK/pipeline" "$WORK/structural.json"
```

结构脚本校验 ipSAE 与重编号函数的源码散列。PDB 和 CCD 可能更新，重放前应核对记录中的数据散列。ipSAE 的压缩布局来自同一份公开 AF3 样本的索引子集。BindCraft 记录传入下游的参数，未计算 Rosetta 能量。
