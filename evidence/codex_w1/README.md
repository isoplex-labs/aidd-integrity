# W1 共折叠完整性与选择性回退

本目录只含公开测试输入的派生数据。研究对象是软件能否保存分子身份、重复计算以及在指定误差内交付结果。将药物与 3HTB 交叉配对不提供临床活性、结合能力或药效证据。

| 文件 | 可复核内容 |
| --- | --- |
| [w1_cofold_stereo_benchmark.json](w1_cofold_stereo_benchmark.json) | `public_inputs` 给出提交的 SMILES、PubChem CID、InChIKey、立体标签、键顺序与界限。每个 `runs` 条目含配置、耗时、能量、分组统计与逐样本检查。首轮只在 `original_wave` 内。 |
| [w1_cofold_silent_traps.json](w1_cofold_silent_traps.json) | `batch_rng`、`dual_stage`、`cpu_autocast`、`modified_residues`、`openfold3` 和 `kernels` 分别存储对照、观测、源码定位与适用范围。 |
| [w1_selective_fallback_pareto.json](w1_selective_fallback_pareto.json) | `stock_cli` 是完整命令行成本。`pareto_table` 是常驻模型结果。`assignments` 记录每个输出的来源和误差。`resident_traces` 按实际采样顺序保留打分、阈值、触发原因与计时。用样本 SHA-256 关联 `coordinate_audits`。 |
| [w1_selective_fallback_pareto.csv](w1_selective_fallback_pareto.csv) | 从同一张表逐行选取标量字段。速比小于 1 表示变慢，比例值在 0 至 1 之间。 |
| [W1 结果档案](../../dossiers/W1_cofold_tail_and_stereo.md) | 关键结果、严重性、复现条件和结论边界。 |

## 输入与判定

- 主实验使用 [3HTB](https://www.rcsb.org/structure/3HTB) 的实体 1 完整序列、12 个公开药物结构及两个游离 D-氨基酸配体。药物名表示母体或指定异构体。环磷酰胺母体 [CID 2907](https://pubchem.ncbi.nlm.nih.gov/compound/2907) 未指定磷构型，实验使用 [CID 9554281](https://pubchem.ncbi.nlm.nih.gov/compound/9554281) 的 S 构型。每个输入的原始 PUG REST 查询都可从 JSON 中打开。
- 首轮文件名原样保留。首轮的 S_Ibuprofen 实际为 R，R_Thalidomide 实际为 S，Remdesivir 有一处碳中心与 [CID 121304016](https://pubchem.ncbi.nlm.nih.gov/compound/121304016) 相异。与主面板相比，首轮受体有六处替换且末端少两个残基。首轮只对其实际提交的结构评分。
- 配体从 mmCIF 的 `_atom_site` 直接读取。Chai 的 `LIG2`、`C10_1` 可在 mmCIF 中表示，直接写入传统 PDB 会超出[固定列宽](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)。验证每个重原子的名称、元素、唯一性和覆盖率。亲和力任务还对标准化前后的分子做保留手性的图匹配。
- 去除输入图上的立体标记后，向同一重原子图写入原始坐标，重新指派 CIP 与 E/Z。输入指定的任一标签翻转或无法判定即计一次错误。每份预测最多计一次。另列整键 InChIKey、键长、邻原子有向体积和双键夹角。键阶和形式电荷沿用输入图，不能由此证明坐标文件独立保存了这两项。
- [Sotorasib 的轴手性](https://pmc.ncbi.nlm.nih.gov/articles/PMC9583618/)没有编码在本次普通 SMILES 里。按重原子元素与连接关系将 [6OIM](https://www.rcsb.org/structure/6OIM) 的 MOV 映射至输入，比较 C8–N4–C9–C10 二面角符号。两种图映射给出的轴原子一致。另标记距平面不足 15° 的情形。此项独立于输入立体错误率。
- [PoseBusters](https://github.com/maabuu/posebusters) 使用 `dock`，不提供 `mol_true`。受体来自同一次预测。全部布尔检查均为真方可通过。[AlphaFold 3 比较器](https://github.com/google-deepmind/alphafold3/blob/0b0f0aa/src/alphafold3/model/scoring/chirality.py) 直接执行锁定版本中四个函数及其 `sanitize_mol` 辅助函数的源码，用单配体适配器提供坐标、名称和参照分子。未运行 AF3 模型。
- 坐标单位为 Å，时间单位为秒或字段注明的毫秒，能量为 NVML 设备总能耗计数器差值，单位为 J。主要 RMSD 仅使用受体 Cα 求刚体变换，移动配体后直接比较同名重原子。配体自身拟合的数值单列。输入图索引和采样索引从 0 开始，序列位置和目录位置从 1 开始。

## 复现入口

保留披露禁令。脚本仅读取公开输入和本地缓存，不发布到上游。将 `$AIDD_ROOT` 设为研究根目录，在对应的独立 Python 环境内运行。计算设备由调用者预先选定。新实验使用空的输出目录。

[Protenix 的模型名与运行包版本分开记录](https://github.com/bytedance/Protenix/blob/main/inference_demo.sh)。本次使用运行包 2.0.0 严格加载 `protenix_base_default_v1.0.0.pt`，三组均关闭外部 MSA 和模板并使用 PyTorch LayerNorm。只读环境通过工作目录中的 `fair-esm` 和 `biotite` 二进制发行包补齐依赖。已启用引导且手性权重为 0 的组保留投影和其他引导项。[OpenFold3 模型卡](https://huggingface.co/OpenFold/OpenFold3)限定权重访问，实验仅覆盖公开源码、参考构象、特征化及注意力内核。

1. [固定种子的目录与单文件对照](../../upstream_disclosures/MRE-W1_boltz2_batch_rng_and_stereo.py) 内置六个校正后的公开 SMILES。默认运行亲和力流程。用 `--read-existing` 可直接核验已完成的同布局输出。
2. [Chai mmCIF 解析与失败对照](../../upstream_disclosures/MRE-W1_chai1_mmcif.py) 接受一份双链 FASTA 及其预测 CIF。标准错误流中的 RDKit 元素报错来自刻意复现的旧式 PDB 转换。返回的 JSON 使用原始 mmCIF 坐标。
3. [等有效长度的填充对照](../../upstream_disclosures/MRE-W1_cueq_dbias.py) 在 OpenFold3 环境中固定 100 个有效位置，屏蔽填充键并将填充查询的上游梯度置零。与 `kernels.raw` 中未填充的七长度扫描分开解读。
4. [完整命令行选择性回退](../../upstream_disclosures/MRE-W1_boltz2_selective_fallback.py) 在 Boltz 2.2.1 环境内运行。默认比较无条件引导、快速预测、探针和按实际失败数分组的重算。仅在单设备计数器可用时加 `--energy`。
5. [确定性引导和约束缓存对照](../../upstream_disclosures/MRE-W1_boltz2_guard_cache.py) 复用上一步快速组的预处理输入。该脚本只在进程内替换一次前向调用，先后运行原版与缓存版本，报告 Sofosbuvir 五份全原子坐标的摘要与逐值比较。单个分子的示例计时不代替整组测量。

```sh
python upstream_disclosures/MRE-W1_boltz2_batch_rng_and_stereo.py \
  --workdir "$AIDD_ROOT/runs/w1/replay_batch" --cache "$BOLTZ_CACHE"
python upstream_disclosures/MRE-W1_chai1_mmcif.py \
  --fasta "$AIDD_ROOT/runs/w1/fasta/S_Ibuprofen.fasta" \
  "$AIDD_ROOT"/runs/w1/chai/S_Ibuprofen/pred.model_idx_*.cif
python upstream_disclosures/MRE-W1_cueq_dbias.py
python upstream_disclosures/MRE-W1_boltz2_selective_fallback.py \
  --workdir "$AIDD_ROOT/runs/w1/replay_selective" --cache "$BOLTZ_CACHE"
python upstream_disclosures/MRE-W1_boltz2_guard_cache.py \
  --processed "$AIDD_ROOT/runs/w1/replay_selective/cold_fast/boltz_results_cli12/processed"
```

完整运行目录为 `$AIDD_ROOT/runs/w1`。目录内的 `chem.py`、`audit.py` 和 `geometry_control.py` 完成化学复核，`observe.py` 记录两个亲和力头的实际输入，`sweep.py` 运行七长度扫描，`live.py`、`fast.py` 和 `guardcache.py` 计量常驻模型。模型文件、预测坐标和原始进程日志保留在运行环境。JSON 中的公开资产与源码摘要用于核对版本。

## 读表约定

命令行与常驻模型的计时边界不同，仅在各自的实验内计算速比。常驻模型保留每个输入独立的随机状态，计入传输、模型前向、图捕获、在线检查和实际回退。离线复核与参考路径计算不进入服务时间。命令行计入启动、预处理、导出和重新读取。既有[精度汇总](../tier1_public/cuda_phase2_boltz2.csv)缺少逐样本置信度，单列于 `historical_precision`，没有用于估算回退比例。

经验误差界按同一输入、随机种子、采样数、原始抽样序号及路径匹配。回退后用相同抽样数的未加速引导路径做参考。不同采样路径的姿势变化另行解释。触发阈值是工程筛选参数。报告零次错误时必须同时读取分母和覆盖率。拒收计入未成功交付，时间与未成功数共同决定非支配集合。同一分子的多个样本存在依赖，未作总体零风险推断。

| 字段 | 解释 |
| --- | --- |
| `triggers` 与 `additional_draws` | 首轮触发的原始抽样位置数与复检失败后新增的抽样数。触发原因可重叠，不能相加求总数。 |
| `returned_joint_failures` | 已交付结果中违反统一化学条件或相对匹配参考偏移超过 2 Å 的数量。化学条件含输入 CIP/E-Z、InChIKey、0.25 Å 键长超限和外部轴向检查。 |
| `residual_numerical_alerts` | 交付后再次按置信度差与最近邻距离筛查的警告数。姿势分散会报警，与对照实测偏移分开报告。 |
| `requested_unsuccessful` | 拒收数加已交付联合失败数。独立列出的 `dock` 和跨精度排名变化不并入此终点。 |
| `threshold_replay` | 仅在实测快速结果上重放判定规则。没有估算未执行回退的延迟。收紧至 1 Å 的低精度实跑是看过漏检后的探索性补充。 |
| `repeated_unaccelerated_guard` | 不改变种子和特征，重复未加速的引导路径，衡量参考自身的离散程度。 |
| `deterministic_followup` | 显式开启确定性算法、固定 cuBLAS 工作区并关闭 cuDNN 自动调优后的单独对照。与常规组各自选择同设置的参考，另报两组基准本身的坐标差。 |
