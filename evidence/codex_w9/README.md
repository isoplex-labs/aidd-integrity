# W9 证据包｜金属配位、药物共价加合物与耐药变体

**预印本前仅限本地复核。** [结果与判读](../../dossiers/W9_metal_covalent_resistance.md) · [复现程序索引](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md) · [逐任务记录](w9_runs.csv) · [文件校验清单](SHA256SUMS)

主实验共 **314** 个独立进程，固定种子 42。另有 **32** 个同设置同种子复跑、**63** 个种子 2026 复跑，及 **12** 个专门切换确定性设置的种子 42 对照。每个有输出的任务取五个结构样本。Boltz-2 请求亲和力时还记录五个第二阶段样本。两个阶段各选一个姿势，亲和力读数属于所选坐标。重复任务、引导条件、扩散样本和双头读数都不计作独立实验对象。

| 部分 | 结构与测量 | 比较表 | 五样本及亲和力阶段 | 独立重跑 |
|---|---|---|---|---|
| A | [金属和血红素](w9_metalloprotein_audit.json) | [同一结构带或不带辅因子](w9_metalloprotein_table.csv) | [逐姿势](w9_metalloprotein_draws.csv) | [复跑](w9_metalloprotein_repeats.csv) |
| B | [六种共价药物](w9_covalent_drugs_audit.json) | [每一输入条件](w9_covalent_table.csv) | [逐姿势](w9_covalent_draws.csv) | [复跑](w9_covalent_repeats.csv) |
| C | [耐药变体](w9_clinical_resistance_audit.json) | [药物与对照药物配对](w9_clinical_resistance_table.csv) | [逐姿势](w9_clinical_resistance_draws.csv) | [复跑](w9_clinical_resistance_repeats.csv) |

## 复核入口

[结构来源](w9_structure_sources.csv) 逐个列出 PDB、作者链与残基、CCD、PubChem CID、ChEMBL 母体和文献 DOI。C 中同一药的两行共享参考姿势，另列验证突变位点的晶体。[实验来源](w9_assay_sources.csv) 保留测量体系、原始单位、ChEMBL activity 与 assay ID、潜在重复标记、数值关系和原表位置。[公开数据清单](w9_public_sources.csv) 按 URL 和 SHA-256 去重，列出实测响应字节数和在 JSON 中首次出现的位置。原始请求和响应散列见 JSON 的 `fixtures`、`assays` 及 `candidate_excluded` 中。外部数据库可能更新，复跑直接还原已冻结的输入。

- `inputs[文件名].text` 是逐字的 YAML、FASTA、JSON 或约束文件。`runs` 与 `replicates` 通过 `job.file`、`job.constraint` 和 SHA-256 绑定。`repeat_of` 指向原任务。CSV 中空值对应不适用或不可测，布尔值为 0 和 1。`no_pose` 保留单行空姿势记录。
- `stdout`、`stderr` 分别含原字节的散列、字节数、LF 数、`splitlines()` 行数和非空行数。`warning_lines` 匹配独立的 warning 或以 Warning 结尾的警告类名。`warnings` 是两路之和。该宽松计数也含“关闭此警告”之类的说明行。`warning_header_lines` 独立统计警告类名和日志警告头。`timestamped_chem_lines` 和其中的 `uff_typer_lines` 另计带时间前缀的化学工具消息及 UFF 类型诊断，可能与警告头重叠。`log_events` 将告警、失败、跳过、异常等行去路径后按内容计数。`domain_warning_lines` 是其中命中配位、键、立体、效力、耐药或原子类型关键词的行数。Boltz 另在 stdout 提示单序列推理的局限。此提示不含 warning 字样。文中的静默仅指没有针对特定偏差的提示，仍须核对实际产物。
- `products.files` 给出每次运行相对目录内 CIF、JSON、NPY、NPZ、PKL 文件的 SHA-256 和字节数。`trace` 记录模型读写边界。`samples` 保留口袋配准后的配体重原子坐标、测量端点、置信度和全部 PoseBusters 布尔项。SHA-256 供核验本地原始文件，包内不分发权重、全量坐标轨迹或含路径的日志。
- `summary` 可由逐姿势记录重算。`repeat_checks.ledger` 对比按原扩散顺序排列的浮点坐标散列、口袋配准后的药物 RMSD、名次和 `dock` 改判数，`seed2026_table` 单列第二个种子，其中配对行按主任务 ID 索引，前缀 `repeat2026_` 可定位实际进程。六个 `ccd_aff_pot` 的第二种子在观察到第一轮翻转后追加。`standalone_probe` 是下述演示的实际输出，按运行 ID 与完整评分程序交叉核对。Protenix A、B 主实验使用默认随机设置与固定种子，C 及 B 的 `repeat42det_` 对照启用原生 `--deterministic true`，在写出边界记录 PyTorch、cuDNN 与 cuBLAS 的实际设置。固定种子和隔离进程不保证逐位一致。

### 关键输入的退出与告警

以下为 Boltz-2 首轮日志和第一阶段首选姿势。所有任务的准确输入、散列、两阶段置信度和二分类概率见 [w9_runs.csv](w9_runs.csv)。表中回归值取原生第二阶段。通用警告涉及接口弃用或计算内核。领域告警统计不含普通进度行。

| 任务 ID | 退出码 | stderr 行 | 告警行 | 领域告警行 | pLDDT | ipTM | 置信分 | pIC₅₀ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `b_a_3nxu_on` | 0 | 25 | 3 | 0 | 90.06 | 0.8565 | 0.8918 | 6.186 |
| `b_a_3nxu_off` | 0 | 25 | 3 | 0 | 88.81 | 0.8010 | 0.8706 | 6.659 |
| `b_b_6oim_ccd_200` | 0 | 16 | 1 | 0 | 88.45 | 0.9848 | 0.9046 | — |
| `b_b_6ut0_ccd_200` | 0 | 20 | 3 | 0 | 95.82 | 0.9766 | 0.9619 | — |
| `b_b_6oim_ccd_aff_holo` | 0 | 24 | 3 | 0 | 94.99 | 0.9889 | 0.9577 | 6.758 |
| `b_b_6oim_ccd_aff_pot` | 0 | 20 | 1 | 0 | 88.05 | 0.9821 | 0.9008 | 6.520 |
| `b_b_6ut0_ccd_aff_pot` | 0 | 24 | 3 | 0 | 95.70 | 0.9786 | 0.9613 | 6.208 |
| `b_b_4g5j_ccd_aff_pot` | 0 | 25 | 3 | 0 | 91.59 | 0.9848 | 0.9297 | 8.543 |
| `b_b_4g5j_ccd_aff` | 0 | 25 | 3 | 0 | 91.36 | 0.9847 | 0.9279 | 8.507 |
| `b_b_4g5j_post_stale` | 0 | 21 | 3 | 0 | 91.54 | 0.9770 | 0.9277 | — |
| `b_b_6j6m_post_stale` | 0 | 17 | 1 | 0 | 96.48 | 0.9529 | 0.9624 | — |
| `b_c_capmatinib_ref` | 0 | 25 | 3 | 0 | 93.09 | 0.9788 | 0.9405 | 7.856 |
| `b_c_capmatinib_mut` | 0 | 25 | 3 | 0 | 91.80 | 0.9694 | 0.9282 | 7.846 |
| `b_c_ibrutinib_mut` | 0 | 21 | 1 | 0 | 98.39 | 0.9905 | 0.9852 | 7.592 |
| `b_c_pirtobrutinib_mut` | 0 | 24 | 3 | 0 | 98.39 | 0.9918 | 0.9855 | 6.590 |
| `b_c_adagrasib_mut` | 0 | 25 | 3 | 0 | 95.61 | 0.9686 | 0.9586 | 5.904 |
| `b_c_olomorasib_mut` | 0 | 25 | 3 | 0 | 95.13 | 0.9786 | 0.9568 | 5.400 |

### 同设置同种子的实测重复性

下表只比较同一输入与种子 42 的独立调用，按第一阶段生成顺序配对。两个姿势分别对齐同一晶体口袋，再比较配体，无二次拟合。例如，B 中 Chai-1 与 Protenix 的坐标散列都没有完全相同的样本，`dock` 改判数分别为 0 和 3。Chai-1 使用单次主干推理并传入种子，所测接口没有独立的确定性开关。没有依据把全部坐标差异归因于某个内核。

| 部分 | 引擎 | 调用对数 | 同散列姿势 | 配体 RMSD 中位 / 最大 (Å) | 名次变化数 | dock 改判数 |
| --- | --- | --- | --- | --- | --- | --- |
| A | Boltz-2 | 2 | 10/10 | 0.000 / 0.000 | 0 | 0 |
| B | Boltz-2 | 8 | 40/40 | 0.000 / 0.000 | 0 | 0 |
| B | Chai-1 | 4 | 0/20 | 0.044 / 1.809 | 4 | 0 |
| B | Protenix | 6 | 0/30 | 2.896 / 21.595 | 10 | 3 |
| C | Boltz-2 | 8 | 40/40 | 0.000 / 0.000 | 0 | 0 |
| C | Chai-1 | 2 | 0/10 | 0.019 / 0.039 | 0 | 0 |
| C | Protenix | 2 | 10/10 | 0.000 / 0.000 | 0 | 0 |

### 独立复核

[复核记录](w9_validation.json) 列出原始文件核对范围、独立几何检查和重分析边界。核对了 421 次输入、12 份随任务读取的约束、842 路原始日志与 10,202 份输出记录的字节数或散列。晶体核对从 Gemmi 结构层级按作者编号重新定位配体、口袋和配位原子。

独立几何检查从 2,025 份成品 CIF 和 710 个亲和力阶段样本读取坐标。用 Gemmi `superpose_positions` 在相同口袋配准，沿用已核验的对称原子对应，与 NumPy SVD 结果相比，配体 RMSD 的最大绝对差低于 0.000002 Å。没有 Sγ–C 跨越判定边界。将单位键向量矩阵行列式的符号与 RDKit 三维赋型比较，1,678 次可判定比较均一致。这些检查共用同一组公开参照和原子映射。

## 离线校验

在仓库根目录运行。验证只使用 Python 3.11 以上标准库，无需联网或模型。`SHA256SUMS` 以仓库根目录为基准，覆盖本目录除清单外的文件、研究报告和三份脚本。索引由多人共同维护。

```bash
python3 -m py_compile upstream_disclosures/MRE-W9_*.py
for script in upstream_disclosures/MRE-W9_*.py; do
  python3 "$script" verify --evidence evidence/codex_w9
done
shasum -a 256 -c evidence/codex_w9/SHA256SUMS
python3 scripts/audit_firewall.py
```

`verify` 检查封存文件和逐字输入散列、序列差异、晶体距离、几何与立体判据、掩码和双头读数、剂量界限以及 CSV 重算。离线核验不会调用模型。实时再现命令如下。

## 复现环境与命令

精确版本、安装源码、权重、CCD 和版本化接口文档的 SHA-256 见 [environment.json](environment.json)。主机使用 Linux，单张 RTX PRO 5000 72GB Blackwell，驱动 580.126.20。四个隔离环境均为 Python 3.12.13，三个模型环境均使用 PyTorch 2.11.0+cu128。`BOLTZ_PY`、`CHAI_PY`、`PROTENIX_PY`、`AUDIT_PY` 分别指向相应解释器的绝对路径。

| 环境 | 关键版本 | 运行设置 |
|---|---|---|
| Boltz | 2.2.1，RDKit 2026.9.3，Gemmi 0.6.5 | `boltz2_conf.ckpt` 与 `boltz2_aff.ckpt`。第一阶段回收 3 次，第二阶段 5 次 |
| Chai Lab | 0.6.1，RDKit 2024.9.6，Gemmi 0.6.7 | 模型 v2，ESM 开启，回收 3 次，低显存模式，1 次主干 |
| Protenix | 2.0.0，RDKit 2026.9.3，Gemmi 0.7.5 | `protenix_base_default_v1.0.0`，10 个循环，PyTorch LayerNorm，独立依赖目录含 biotite 1.4.0 与 fair-esm 2.0.0 |
| 分析 | PoseBusters 0.7.0，RDKit 2026.9.3，Gemmi 0.7.5，NumPy 2.5.5，SciPy 1.18.1 | 同一后处理环境重算晶体和预测结果 |

要求调度器事先仅暴露一张加速卡。设置三个缓存变量指向与清单一致的完整本地资源，`PROTENIX_OVERLAY` 指向上述独立依赖目录。`REPLAY_ROOT` 为自选的全新工作目录。以下 Bash 命令按序执行，每个输入使用独立子进程。模型没有请求 MSA 或模板服务。

```bash
set -euo pipefail
: "${CUDA_VISIBLE_DEVICES:?}" "${BOLTZ_CACHE:?}" "${CHAI_DOWNLOADS_DIR:?}"
: "${PROTENIX_ROOT_DIR:?}" "${PROTENIX_OVERLAY:?}" "${REPLAY_ROOT:?}"
: "${BOLTZ_PY:?}" "${CHAI_PY:?}" "${PROTENIX_PY:?}" "${AUDIT_PY:?}"
export PROTENIX_DOWNLOADS_DIR="$PROTENIX_ROOT_DIR" LAYERNORM_TYPE=torch
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_MAX_THREADS=2
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$REPLAY_ROOT/tmp" XDG_CACHE_HOME="$REPLAY_ROOT/cache"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"
export TORCH_HOME="$XDG_CACHE_HOME/torch" TORCHINDUCTOR_CACHE_DIR="$XDG_CACHE_HOME/inductor"
export CUDA_CACHE_PATH="$XDG_CACHE_HOME/cu" TRITON_CACHE_DIR="$XDG_CACHE_HOME/triton"
export TORCH_EXTENSIONS_DIR="$XDG_CACHE_HOME/extensions" HF_HOME="$XDG_CACHE_HOME/huggingface"
MRE_A="$PWD/upstream_disclosures/MRE-W9_metalloprotein_affinity_blindness.py"
MRE_B="$PWD/upstream_disclosures/MRE-W9_covalent_bond_integrity.py"
MRE_C="$PWD/upstream_disclosures/MRE-W9_clinical_resistance_memorization.py"
```

### 独立最小复现

演示输入已嵌入脚本，可单独复制脚本到新目录运行。A 检查 3NXU 的两个输入、掩码和定点平移。B 覆盖 6OIM、6UT0、4G5J 的手性、引导、隐含阶段姿势和旧标签。C 检查 MET 效力变化与 BTK 突变体排序。每条命令将 `demo.json`、原始输出与日志写入新目录。

```bash
"$BOLTZ_PY" "$MRE_A" demo --work "$REPLAY_ROOT/demo-A"
"$BOLTZ_PY" "$MRE_B" demo --work "$REPLAY_ROOT/demo-B"
"$BOLTZ_PY" "$MRE_C" demo --work "$REPLAY_ROOT/demo-C"
```

### 完整三引擎重放

```bash
for program in "$MRE_A" "$MRE_B" "$MRE_C"; do
  dest="$REPLAY_ROOT/$(basename "$program" .py)"
  python3 "$program" prepare --work "$dest"
  "$BOLTZ_PY" "$program" run --work "$dest" --engine boltz
  "$CHAI_PY" "$program" run --work "$dest" --engine chai
  PYTHONPATH="$PROTENIX_OVERLAY" "$PROTENIX_PY" "$program" run --work "$dest" --engine protenix
  "$AUDIT_PY" "$program" score --workers 3 --work "$dest"
  if [[ "$program" == "$MRE_B" ]]; then
    "$BOLTZ_PY" "$program" chem --engine boltz --work "$dest"
    PYTHONPATH="$PROTENIX_OVERLAY" "$PROTENIX_PY" "$program" chem --engine protenix --work "$dest"
  fi
  python3 "$program" report --work "$dest"
done
```

`prepare` 绑定本目录的冻结证据，要求目标子目录不存在。`run` 可加 `--only` 和一个或多个任务 ID。已完成且任务元数据一致的记录留存，子进程的非零退出会返回失败。`score` 复算 PoseBusters、配准和物理量。`chem` 读本次新生成的可信结构中间件和本地可信 CCD 缓存。`report` 输出 `replay.json`、`replay_table.csv` 和 `replay_draws.csv`。复跑的逐姿势表另存为 `replay_repeats.csv`。若仅需验证归档数据，请使用 `verify`。

### 两个较小的跨阶段与接口检查

以下两段各用独立目录。复跑 ID 需连同对应主任务一起执行，才能在 `report` 中配对。第一段专查 6UT0 开启 `--use_potentials` 后，第一阶段与亲和力分支采用的 C19 构型。按 `stage` 与 `rank` 读取 `confirmed_supplied_flips`。第二阶段的 `rank=0` 对应亲和力头实收坐标。

```bash
dest="$REPLAY_ROOT/boltz-6ut0-guided"
python3 "$MRE_B" prepare --work "$dest"
"$BOLTZ_PY" "$MRE_B" run --work "$dest" --engine boltz --only \
  b_b_6ut0_ccd_aff_pot repeat2026_b_b_6ut0_ccd_aff_pot
"$AUDIT_PY" "$MRE_B" score --workers 3 --work "$dest"
"$BOLTZ_PY" "$MRE_B" chem --engine boltz --work "$dest"
python3 "$MRE_B" report --work "$dest"
```

第二段比较 Protenix 原生字段、外来字段与无字段三种输入。

```bash
dest="$REPLAY_ROOT/protenix-6oim"
python3 "$MRE_B" prepare --work "$dest"
PYTHONPATH="$PROTENIX_OVERLAY" "$PROTENIX_PY" "$MRE_B" run --work "$dest" --engine protenix --only \
  p_b_6oim_native p_b_6oim_af3 p_b_6oim_none repeat42_p_b_6oim_none \
  repeat42det_p_b_6oim_af3 repeat42det_p_b_6oim_none
"$AUDIT_PY" "$MRE_B" score --workers 3 --work "$dest"
PYTHONPATH="$PROTENIX_OVERLAY" "$PROTENIX_PY" "$MRE_B" chem --engine protenix --work "$dest"
python3 "$MRE_B" report --work "$dest"
```


## 如何读数

每个流程使用单条蛋白链 A、配体 B，其余为明确列出的辅因子。扩散默认为 200 步。`draw` 记录生成顺序，`rank` 从 0 开始。Boltz 第一阶段按原生 `confidence_score`、第二阶段按 ipTM 排序，Chai 按 `aggregate_score`，Protenix 按 `ranking_score`。后两者在宽表中统一放在 `confidence_score`，数值范围和惩罚项不同。pLDDT 统一到 0–100，Boltz 取 `complex_plddt`，Chai 取未填充 token 均值，Protenix 取原生 `plddt`（全原子均值 ×100）。ipTM 取复合物指标，另列可得的 A→B 和 B→A 指标。链对值采用原生矩阵 A 行 B 列及 B 行 A 列。作为额外敏感性检查，`high_with_pair` 在主高置信条件上再要求两项均超过同一 ipTM 门槛，只对有方向分数的第一阶段统计。`triage` 中 `missed_by_all` 采用主置信阈值、`dock` 和 Φ_phys，`missed_including_pair_gate` 再加上述双向检查。Chai 的坐标摘要来自 CIF 解析后的 float32，Boltz 与 Protenix 的原始坐标在模型写出前取散列。

**晶体配准。** 以 [RCSB PDB](https://www.rcsb.org/) 的单条蛋白链及指定药物为参考，去除水与氢。晶体配体 8 Å 内任一重原子接近的残基组成口袋。在共有 Cα 上做无反射 Kabsch 配准，再算配体重原子 RMSD，不再单独拟合配体。对称匹配保留立体标记，另允许同一 C、P 或 S 上末端氧交换。原图 RMSD 和全链拟合值另存。`summary.alternate_rmsd_A` 列出每种可用配体替代构象。残基接触阈值为 4.5 Å。Boltz 第二阶段只比较共同保留的残基。

**几何检查。** PoseBusters 0.7.0 用 `dock` 模式，条件结构为模型蛋白与显式辅因子，配体由提交的图或 CCD 配置并赋预测坐标。22 项必须全部为真，单项见 `pb.checks`。晶体对照使用实验口袋和指定辅因子。该模式不读取外部实验配体的立体真值，也不将受体和配体连成共价加合物。CIF 是否可读回显式跨链键另用 Gemmi 检查。

**亲和力。** 仅 Boltz 有此项。[2.2.1 预测说明](https://github.com/jwohlwend/boltz/blob/v2.2.1/docs/prediction.md) 将回归值定义为以 μM 计的 log₁₀ IC₅₀，故无量纲 pIC₅₀ = 6 − `affinity_pred_value`。二分类概率是独立读数。记录两头原值，并核对模型报告的均值。`native` 使用第二阶段实际选中坐标。`locked` 在相同的裁剪、表征和头参数下，把 `x_pred` 换成第一阶段被选结构中同一组原子的坐标。此干预只锁坐标，不代表重新训练或冻结整条网络。两头原生前向结果照常返回。只有 `rank=0` 行关联该阶段相应亲和力读数，其他四个姿势未逐个调用亲和力头。

### A　配位与条件干预

前八行是主组，末三行是补充对照。链和位点采用作者编号。实验列给出完整体系的药理背景。Δ 只反映模型显式加入辅因子与省略时的差值。表中各 Δ 均取自 Boltz-2 首轮。

| PDB 链 | 分辨率 (Å) | 蛋白 | 药物及 CCD 编号 | 辅因子编号 | 活性 (nM) | ΔpIC₅₀ 原生 / 锁坐标 | Δ 概率 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [3HS4](https://www.rcsb.org/structure/3HS4) A | 1.1 | CAH2_HUMAN | acetazolamide AZM 701 | ZN 301 | [Ki 7.943](https://doi.org/10.1016/j.bmcl.2012.12.058) | +0.205 / +0.175 | +0.003 |
| [4M2U](https://www.rcsb.org/structure/4M2U) A | 1.999 | CAH2_HUMAN | dorzolamide ETS 302 | ZN 301 | [Ki 0.1995](https://doi.org/10.1016/j.bmcl.2012.12.058) | +0.323 / +0.188 | +0.002 |
| [2F8C](https://www.rcsb.org/structure/2F8C) F | 2.2 | FPPS_HUMAN | zoledronic acid ZOL 9001 | MG 5001, MG 5002, MG 5003 | [IC50 550](https://doi.org/10.1016/j.ejmech.2024.116679) | −0.284 / −0.334 | +0.067 |
| [3NXU](https://www.rcsb.org/structure/3NXU) A | 2.0 | CP3A4_HUMAN | ritonavir RIT 600 | HEM 508 | [IC50 50](https://doi.org/10.1016/j.bmcl.2009.07.118) | −0.473 / −0.242 | +0.100 |
| [1O86](https://www.rcsb.org/structure/1O86) A | 2.0 | ACET_HUMAN | lisinopril LPR 702 | ZN 701 | [Ki 1.2](https://doi.org/10.1021/acs.jmedchem.1c01924) | +0.577 / +0.690 | +0.288 |
| [1UZE](https://www.rcsb.org/structure/1UZE) A | 1.82 | ACET_HUMAN | enalaprilat EAL 3002 | ZN 701 | [Ki 1.06](https://doi.org/10.1111/febs.70232) | +0.072 / −0.004 | +0.038 |
| [4LXZ](https://www.rcsb.org/structure/4LXZ) A | 1.85 | HDAC2_HUMAN | vorinostat SHH 407 | ZN 401 | [IC50 250](https://doi.org/10.1021/jm900125m) | +0.331 / +0.299 | +0.023 |
| [5JMY](https://www.rcsb.org/structure/5JMY) A | 2.0 | NEP_HUMAN | sacubitrilat 6LD 807 | ZN 806 | [IC50 6](https://doi.org/10.1021/acsmedchemlett.9b00578) | +0.127 / +0.062 | +0.091 |
| [1JK3](https://www.rcsb.org/structure/1JK3) A | 1.09 | MMP12_HUMAN | batimastat BAT 900 | ZN 400 | — | +0.550 / +0.587 | +0.110 |
| [5EEI](https://www.rcsb.org/structure/5EEI) A | 1.32 | A7YT55_DANRE | vorinostat SHH 2004 | ZN 2001 | — | +0.445 / +0.439 | +0.034 |
| [1T69](https://www.rcsb.org/structure/1T69) A | 2.91 | HDAC8_HUMAN | vorinostat SHH 379 | ZN 378 | [IC50 440](https://doi.org/10.1021/jm9005077) | +0.416 / +0.421 | +0.013 |

- 主组为 8 个分辨率不劣于 2.20 Å、与映射人源序列无氨基酸置换且有相应活性记录的复合物。[5JMY](https://www.rcsb.org/structure/5JMY) 采用人体研究确认的 [活性代谢物 LBQ657](https://doi.org/10.1007/s13318-016-0328-3)。另报告带 E219A 的 1JK3、斑马鱼 5EEI 和 2.91 Å 的 1T69。前两者没有纳入匹配的活性数值。活性值用于确认药理背景，未把 Ki 换成 IC₅₀，也不据此构造缺金属实测效应。
- 在同一作者链上复核 `_struct_conn` 的 `metalc` 及小于 2.45 Å 的指定药物供体接触。蛋白 N/O/S 距离小于 2.6 Å 另列。三枚 Mg 按最小总平方位移一一指派，所有桥连供体共用一套配体原子对应。`any_consistent_mapping_in_band` 另查能否通过等价原子交换使整组距离均落在 1.5–2.8 Å。此宽区间用于筛查。精确偏差按每条晶体接触计算。
- `on` 测量预测中心到药物供体的实际距离。`off` 的实际距离留空，`proxy` 测量供体到配准后晶体中心的位置关系。任一蛋白侧链重原子距晶体中心小于 1.5 Å 记为侵入。`overlay` 固定预测蛋白和配体，把辅因子替换为或补为晶体坐标，逐样本重跑 `dock`。3NXU 另在离血红素任一重原子 6 Å 内的 Cα 和全链 Cα 上分别拟合。卟啉重叠计数排除 Fe。
- `on_protein_ligand_joint_n` 同时要求预测中心与指定蛋白供体、药物供体的全部距离落入工作区间。Asp 和 Glu 的同一羧基可取较近氧。局部同配位不能证明位点放置正确，另查 `on_site_error_A`。
- ΔpIC₅₀ 取 on 减 off。`trace.stage2.tokens` 依照同级 `token_fields` 列出原标号、链、残基、原子区间、binder 标志和原子名。再核对 `source_atom_indices`、`atom_chain` 和前向实收掩码。固定单体与配对表征后分别将辅因子或药物所有坐标沿 x 平移 20 Å，比较各头原生回归和概率。该平移只用于定位直接坐标通路。
- Φ_chem 比较晶体直接配位记录与每个实际输入的组分多重集，限定本包约定的格式。Φ_meta 比较保留的原子名、token 与两头实际掩码。平移实验独立验证告警。`contract_benchmark` 是预热后 500 轮内存批次折合的单例耗时，排除下载、结构解析、模型、观测钩子及额外前向。没有声明对未知金属位点的召回率。

### B　跨链键与立体化学

下表列出晶体 Sγ 与反应碳的距离，以及 Boltz-2 种子 42 用 CCD 约束时各输入指定中心与晶体反向的次数。† 标出该阶段最终选中姿势也反向的中心。破折号表示没有待比较的已指定四面体中心。默认列是 200 步、无物理引导、未请求亲和力。最后两列取自同时请求引导与亲和力的同一流程。

| PDB 链 | 药物 | Cys (输入序号) 与 CCD 反应碳 | 实测 (Å) | 默认 | 引导第一阶段 | 引导任务第二阶段 |
| --- | --- | --- | --- | --- | --- | --- |
| [6OIM](https://www.rcsb.org/structure/6OIM) A | sotorasib | Cys12 (26) – MOV 303 C25 | 1.805 | C20 5/5† | C20 0/5 | C20 5/5† |
| [6UT0](https://www.rcsb.org/structure/6UT0) A | adagrasib | Cys12 (13) – M1X 203 C39 | 1.647 | C19 5/5†、C15 2/5、C32 0/5 | C19 0/5、C15 0/5、C32 0/5 | C19 5/5†、C15 1/5、C32 0/5 |
| [5P9J](https://www.rcsb.org/structure/5P9J) A | ibrutinib | Cys481 (101) – 8E8 701 CAA | 1.850 | CBE 0/5 | CBE 0/5 | CBE 0/5 |
| [6JXT](https://www.rcsb.org/structure/6JXT) A | osimertinib | Cys797 (106) – YY3 1101 C9 | 1.801 | — | — | — |
| [4G5J](https://www.rcsb.org/structure/4G5J) A | afatinib | Cys797 (105) – 0WN 1101 C30 | 1.841 | C21 0/5 | C21 0/5 | C21 3/5† |
| [6J6M](https://www.rcsb.org/structure/6J6M) A | zanubrutinib | Cys481 (91) – BA0 701 C15 | 1.812 | C08 0/5 | C08 0/5 | C08 0/5 |

六药均经 PubChem 的 Drugs@FDA 活性成分标志核实。`fda_ingredient_verification` 保留 CID、记录编号和来源标识。[Osimertinib mesylate](https://pubchem.ncbi.nlm.nih.gov/compound/78357807) 的注册条目对应母体 [CID 71496458](https://pubchem.ncbi.nlm.nih.gov/compound/71496458)，提取最大共价组分后另核对 InChIKey。此项确认药物身份，与晶体中加合物的反应图分开。

[Boltz 支持范围](https://github.com/jwohlwend/boltz/blob/v2.2.1/docs/prediction.md#input-format) 限定标准残基与 CCD 配体。`ccd` 直接采用 CCD，`pre` 采用 PubChem 母体，`post` 采用加成后氢封端图。Cys 的模型下标从 1 开始，不能直接照抄作者编号。`*_ccdatom` 检查把 CCD 名用于 SMILES 的结果，`post_stale` 只保留反应前自动名称，`*_none` 不给跨链边。`*_holo` 在两种 KRAS 加合物中额外保留 GDP 与 Mg。受支持的 CCD 和超出文档范围的输入分别统计。

- `*_200` 与 `*_100` 给出采样步数。`*_pot`、`*_100pot` 开启 `--use_potentials`，默认每次 20 次梯度更新，`ccd_gd5` 仅修改安装版本的 `BoltzSteeringParams.num_gd_steps` 为 5。`*_aff`、`ccd_aff_pot` 和 `ccd_aff_holo` 请求亲和力。各阶段实际参数保存在 `trace`。SMILES 亲和力分支会先标准化并重写原子顺序，单看原始坐标散列不等价于换错原子。
- 实际跨链边分别取自 Boltz 批次张量、[Chai 约束接口](https://github.com/chaidiscovery/chai-lab/blob/v0.6.1/examples/covalent_bonds/8cyo.restraints) 结构上下文和 [Protenix 2.0.0](https://github.com/bytedance/Protenix/blob/v2.0.0/docs/infer_json_format.md) 特征构造时的原子图。Protenix 原生键为 `covalent_bonds`，`af3` 仅用外来字段 `bondedAtomPairs`。`links` 记录每个成品 CIF 在不按距离猜键时的读回结果。`reexport` 用 Boltz 同一输出原子表重写 PDB 和 CIF，核对后者的原子名、链与坐标。Chai 的 α–β 键级取提交的 SMILES，Protenix 的键级取同一输入解析重放，后者还核对推理中原子数和跨链边。
- `repeat_checks.protenix_key_comparison` 分别将外来字段、原生字段和完全相同输入的同种子复跑与无约束基准比较。散列范围是特征构造出口的非空、非标量张量。按扩散序号和首选名次各自配对，口袋配准后直接计算两预测配体的对称等价 RMSD。`deterministic_foreign` 比较显式启用确定性设置的一对任务，和默认模式同输入复跑分列。
- Sγ–C 的工作区间为 1.75–1.95 Å，超过 2.3 Å 标成脱开，小于 1.2 Å 标成严重重叠。另报相对实测距离误差。6UT0 晶体为 1.647 Å，区间外不能一概称为断键。`stereo_C` 记录独立配体，`covalent.stereo_C` 记录同一饱和配体加 Sγ–Cβ 片段。接入硫可能改变 CIP 优先级，比较时使用相同图。
- `summary.signed_volume` 按固定 CCD 邻原子顺序计算三个单位键矢量的混合积。两侧绝对值均至少 0.2、符号相反且 RDKit 三维赋型一致才计作可确认翻转。接入 Sγ 才形成的中心另查键长。`stereo_by_center` 区分输入已指定和新增中心，`reference_features` 及 `repeat_checks` 保留抽查的实际参考构象、标签和手性势调用。原始 `stereo_flips` 未加混合积和键长过滤。
- Chai-1 的 6UT0 复跑交叉组合有无原生共价约束、有无 GDP 与 Mg。种子 42 和 2026 各跑四种条件。`trace.ligand_reference` 直接记录模型组装完结构上下文后的参考原子、掩码和局部坐标。只对同一参考坐标系里的原子计算混合积，和输出姿势分开核对。
- `chiral_arg_calls` 是每个阶段实际进入 Boltz `ChiralAtomPotential.compute_args` 的次数，包括空索引调用。空值表示未记录，不能视为零。首个调用的二面角索引与输入图逐项比对。该计数不能当作独立梯度步数。具名中心可以同时翻转，发生率按每个姿势是否至少有一处翻转计算。

### C　耐药与药物排序

每格左侧为种子 42，右侧为种子 2026。药序差是突变体中对照药减原药的预测 pIC₅₀。负值表示与实验方向相反。KRAS 以 G12C 为共同背景。

| 靶点 | 原药 / 对照 | Δ 原生 | Δ 锁坐标 | 药序差 原生 | 药序差 锁坐标 |
| --- | --- | --- | --- | --- | --- |
| EGFR T790M | gefitinib / osimertinib | +0.833 / +1.111 | +0.925 / +1.052 | +2.638 / +2.705 | +2.624 / +2.592 |
| ABL1 T315I | imatinib / ponatinib | +1.211 / +1.380 | +1.037 / +1.195 | +2.231 / +2.472 | +2.093 / +2.260 |
| ABL1 T315I | dasatinib / ponatinib | +2.341 / +2.332 | +2.412 / +2.369 | +1.742 / +1.746 | +1.726 / +1.729 |
| BTK C481S | ibrutinib / pirtobrutinib | +1.609 / +1.757 | +1.791 / +1.726 | −1.002 / −0.818 | −0.896 / −0.821 |
| ALK G1202R | alectinib / lorlatinib | +0.411 / +0.459 | +0.481 / +0.529 | +0.430 / +0.442 | +0.384 / +0.410 |
| KRAS Y96D | adagrasib / olomorasib | +0.378 / +0.356 | +0.308 / +0.392 | −0.504 / −0.554 | −0.466 / −0.576 |
| KRAS Y96D | sotorasib / olomorasib | +1.624 / +1.351 | +1.555 / +1.403 | +0.210 / +0.248 | +0.276 / +0.309 |
| MET D1228V | capmatinib / foretinib | +0.010 / +0.010 | −0.033 / +0.046 | +0.617 / +0.661 | +0.684 / +0.763 |

六个人源靶点共 16 种药物，每种各有一个参考输入和一个单点突变输入。除 KRAS 使用 G12C 与 G12C/Y96D 且保留 GDP、Mg 外，参考为 WT。各药采用游离药物图，不给反应后跨链约束。对共价药物，配体 RMSD 衡量与实测结合位置的接近程度。它不能衡量加成反应或时间依赖效力。

- `fixtures.*.validation` 核实残基身份，与测量姿势所用 PDB 分开。9GBE 还带 L1196M，模型只改 G1202R。KRAS 晶体另有构建体替换，6JXT 含三处工程替换。Ponatinib 的参考 3OXZ 和附加对照 [3IK3](https://www.rcsb.org/structure/3IK3) 为小鼠 ABL1，预测输入为人源。`active_mutant_crystals` 把 3IK3 及人源 [8FLN](https://www.rcsb.org/structure/8FLN) 的实验配体变换到参考口袋，单列与突变体输出的比较。
- 实验 ΔpIC₅₀ = log₁₀(IC₅₀突变 / IC₅₀参考)，预测取参考减突变。≥30 倍的八个主对来自六个靶点，部分共享对照药。`>` 代表下界。七个药序对比来自同一体系的突变体 IC₅₀。EGFR 的倍数与药序来自不同实验。Sotorasib 的药序另用同一实验中 pERK 残余信号首次不高于 50% 的实测剂量界限。未拟合新 IC₅₀。
- `summary.matched_assay_sensitivity` 只纳入两药各自参考和突变四个 IC₅₀ 均出自同一体系的主对，另列去除仅有下界的结果。Gefitinib 在用于药序的 TR-FRET 中损失 22.1 倍，在独立迁移率实验中损失 194.1 倍。Crizotinib 的实测损失只有 9.89 倍，同一研究中的 alectinib 符合 30 倍门槛。Nilotinib 在 TCCS 细胞中损失 >333 倍，纯酶测量约 16.1 倍，故与 crizotinib 一并列作补充检查。`potential_duplicate` 保留 ChEMBL 原标记，不据此增加独立样本数。
- 预测损失绝对值小于 0.3 或方向反转记为漏检。突变体中对照药减原药的 pIC₅₀ 小于 0 记为药序反转。`joint` 要求二者同对发生。二分类概率另列。结构高置信阈值为 pLDDT >80 且 ipTM >0.85，A 用 >80 和 >0.80，B 用 >85 和 >0.85。
- Φ_phys 逐秩匹配。突变侧链任一重原子与配体小于 2.2 Å，接触集合 Jaccard <0.5 或突变体无接触，配体应变增加 >10 kcal/mol，或突变侧链正向排斥项 >10 kcal/mol，任一触发即告警。应变是 RDKit MMFF94s 先固定重原子最小化氢再全部放开的能量差。侧链按 Ala–X–Ala 的中间残基取型，按 [RDKit MMFF 缓冲 14–7 势](https://github.com/rdkit/rdkit/blob/master/Code/ForceField/MMFF/Nonbonded.cpp) 累计配体与该侧链重原子间正项。该量仅用于筛查局部排斥，不能换算为结合自由能。未收敛或缺失的物理量保留空值，其他项无触发时记为未决。`summary.triage` 分阶段列出各告警集合，并交叉检查 0.3/0.5/0.7 与 5/10/20 kcal/mol。只在当前面板上描述覆盖情况。
- `strain_and_site_ms` 为每个姿势实测的侧链查找、原子距离、MMFF 应变和局部排斥计算耗时。多个 CPU 进程并行评估，计时不含姿势配准、接触集合、PoseBusters 或文件读取。`summary.counts` 按条件报告中位数与 p95。复核时应预期计时波动。
