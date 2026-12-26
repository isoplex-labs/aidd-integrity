# W11　GNINA 格式交接、抗体配对和多链精度复核

[实验报告](../../dossiers/W11_gnina_abag_fp8_tail.md) · [GNINA 复现实验](../../upstream_disclosures/MRE-W11_gnina_pdbqt_litpcba_seam.py) · [多链复现实验](../../upstream_disclosures/MRE-W11_abag_decoy_and_precision_pareto.py) · [本地禁发登记](../../upstream_disclosures/EMBARGOED_UNTIL_PREPRINT.md)

| 问题 | 指标与复核入口 |
|---|---|
| 文件格式能否改变实验活性的入选名单 | [汇总](w11_gnina_litpcba_audit.json) 的 `assay`、`PKM2_boundary`、`atom_type_control`、`valence_control` 配合 [15,592 行输入表](w11_gnina_seam_table.csv)。按 `target,key,route` 关联 |
| 逐次复现与化学身份 | [姿势归档](w11_gnina_frozen_poses.json.gz) 保存首姿势、受体和新增对接。[运行记录](w11_gnina_trials.json.gz) 保存输入注册表、退出码、子批次、输出摘要、复读打分、配对和电荷测试 |
| 原配与交换配对 | [校准表](w11_abag_decoy_audit.json) 的 `panel`、`calibration`、`selection` 和 `protenix_reproducibility` 配合 [逐样本表](w11_abag_decoy_table.csv)。1,260 行中，主分析选 `primary=True,selected=True`，共 90 行 |
| 精度与实际回退 | [实测结果](w11_multichain_precision_pareto.json) 的 `comparison`、`live`、`replication`、`timing` 配合 [策略表](w11_multichain_precision_pareto.csv) 和 [逐样本差异](w11_multichain_precision_samples.csv)。在 2,220 行中用 `reference=fp32` 或 `reference=bf16` 区分参照。分别筛选 `choice=top` 与 `choice=0,1,2`，两类不能相加 |
| 坐标、置信度、能耗与退出码 | [多链记录](w11_structure_trials.json.gz) 保留所有样本摘要、接触集合、方向性 ipSAE 胜出行、随机状态和计数器。[坐标复算包](w11_structure_replay.json.gz) 保存 15 个晶体、主配对全部样本、全部精度对照和实时回退前后的无损坐标，以及部分完整 PAE |

## 离线核验

从仓库根目录执行。前两项只需 Python 3.10 以上标准库，第三项依赖 NumPy 与 SciPy。两份 `verify` 都要求开启断言。GNINA 核验还读取下文列出的 W2、W7、W8 文件。压缩包使用 gzip + UTF-8 JSON。结构数组采用逐样本 C 序小端 float32 字节的 SHA-256，复算包按摘要索引并用 Base64 编码。

```bash
A=upstream_disclosures/MRE-W11_gnina_pdbqt_litpcba_seam.py
B=upstream_disclosures/MRE-W11_abag_decoy_and_precision_pareto.py
python3 -B "$A" verify
python3 -B "$B" verify
"$CHEM" -B "$B" geometry
python3 scripts/audit_firewall.py
```

`verify` 检查原始记录和表格摘要，还原逐行排序和汇总指标。`geometry` 还从归档坐标重算晶体接触、配准、DockQ 及有完整 PAE 的样本的 ipSAE。`geometry_plan` 收录主配对、全部精度对照和实时策略的每个样本，包括回退前输出。Protenix 稳定性附加组保留相同种子首选 ipTM 最大变化和前十名更替项的成对坐标。完全相同的数组只存一份。复算覆盖 2,066 份姿势记录、2,480 次预测间的配对拟合与 110 份完整 PAE。姿势记录包含不同策略对同一输入的重复运行。完整 PAE 覆盖三个引擎全部 90 个原配或交换首选、两个种子的 1AHW FP32/BF16/FP8 全部下标，以及第二种子 8K4Q 的 FP32/BF16/medium 样本 0。其余 PAE 可按输入重推，逐数组核对。

## A　输入与分母

- [LIT-PCBA 数据说明](https://drugdesign.unistra.fr/LIT-PCBA/page2.htm) 和 [W8 冻结清单](../codex_w8/w8_litpcba_vs_enrichment.json) 中的 `t1_b64_r1`。Uni-Dock 1.2.0，OMP 单线程，每批 64，种子 12011。读取每个输出第一条 MODEL，只去掉模型分隔行。多模型文件另作原样接收测试。保留全部 PubChem SID，每行沿用 W8 的规范异构 SMILES 分组和二元标签，保留全部活性结构并按分子量分层抽取 1,000 个非活性结构。EF 仅适用于该抽样面板。[原始标签复核](w11_litpcba_label_check.json) 重新读取了[发布包](https://drugdesign.unistra.fr/LIT-PCBA/Files/full_data.tgz) 中这三个靶点的六个 SMILES 文件。压缩包和六个文件的 SHA-256 均与冻结记录相符。按原文件中的行号重新解析，3,999 条入选记录的文件类别、SID、规范异构 SMILES 全部一致，合并为 3,707 个结构，其中 707 个活性。下表中“共同”要求四种格式均返回分数，且输入和输出重原子元素与三维坐标多重集和模板一致。
- [FDA 母体清单](../codex_w2/w2_panel.csv) 只取 `cohort=FDA`，按 CID 对齐 [W2 化学图与立体对照](../codex_w2/w2_chem_seams_50drugs.json)、[3HTB 受体](../codex_w2/w2_3htb_inputs.json) 和 [W7 姿势](../codex_w7/w7_mdanalysis_prolif_seams.json)。47 个母体、33 个 pH 7.4 规则状态及 42 个立体挑战直接复用 W7。另 3 个含硼母体用 GNINA 的 Vina 项补对接，关闭 CNN，中心 (22.7142, −25.2627, −3.2830) Å，边长 20 Å，搜索强度 4，至多 5 个姿势。42 个立体匹配参照中，39 个取新增 Vina 姿势，3 个补对接未通过身份核验，改用与参照图一致的 W7 母体。3HTB 用于格式控制，未假定药物与之有已知亲和力。
- [12 对实验强弱异构体](../codex_w8/w8_cognate_chiral_pairs.csv) 的测定编号、分子编号与 IC50 取自 [W8 实验来源](../codex_w8/README.md)。独立对接到同一对的 RCSB 受体，Vina 1.2.7，`exhaustiveness=4`、`n_poses=5`、种子 12011，取首姿势。额外输入的原始结构摘要、中心、盒长、准备记录和姿势见 `frozen_poses → extra`。立体异构体间允许姿势变化，各自的四条格式路线共享重原子坐标。

| 靶点 | AID | 受体 | 全部 / 活性 | 共同 / 活性 | 原始 PDBQT 拒读 / 活性 |
|---|---:|---|---:|---:|---:|
| TP53 | 651631 | [4AGO](https://www.rcsb.org/structure/4AGO) A | 1,064 / 64 | 1,038 / 62 | 26 / 2 |
| MTORC1 | 493208 | [1FAP](https://www.rcsb.org/structure/1FAP) AB | 1,097 / 97 | 1,060 / 95 | 37 / 2 |
| PKM2 | 1631 | [5X1V](https://www.rcsb.org/structure/5X1V) AB | 1,546 / 546 | 1,510 / 539 | 36 / 7 |

`template` 由 Meeko 恢复图、形式电荷、立体标记和显式氢。`pdbqt` 走 GNINA 的[专用输入分支](https://github.com/gnina/gnina/blob/v1.3.3/gninasrc/lib/molgetter.cpp#L191-L205)和[单分子读取器](https://github.com/gnina/gnina/blob/v1.3.3/gninasrc/lib/molgetter.cpp#L434-L470)。`pdb` 只有重原子且无 CONECT。`obabel` 调用 `obabel raw.pdbqt -O ob.sdf`，固定前两行标题与时间戳，`unmodified` 用原始头再测。`from_template`、`from_pdbqt` 将 GNINA 写出的对应 SDF 直接重读。外部 [Open Babel](https://openbabel.org/docs/FileFormats/SMILES_format.html) 的行为与 GNINA 可执行文件的行为分开记账。

`CNNscore` 和 `CNNaffinity` 降序，[默认 Vina](https://github.com/gnina/gnina/blob/v1.3.3/gninasrc/main/main.cpp#L1312-L1328) `Affinity` 升序。同分按原索引升序。主分析沿用 W8，EF 的截断向上取整。`EF1_floor`、`EF5_floor` 按向下取整重算，`budgets_1_to_100.net_active` 按 1 到 100 个名额逐一记录活性净变化。BEDROC 的 α = 80.5，生成时逐项与 RDKit 对照。`assay.*.*.common` 是等分母主分析，`full_failure_last` 仅检查把失败项排到末尾的影响。信号退出和数量不符触发分半重跑，逐次保留原码。无输出保留空值。`--cpu 1/8` 同步设置 BLAS 与 OMP 线程数，[GNINA 评分主循环](https://github.com/gnina/gnina/blob/v1.3.3/gninasrc/main/main.cpp#L1414-L1433) 将非 local-only 配体工作线程数设为 1。五次不变命令的结果取 `identical_command`，写结构的批处理另列。

`valence` 是事后 CPU 对照。对共同集的 Open Babel V2000 记录，仅把原子行第 49–51 列 `vvv` 非零值设为默认值 0。由 `obabel -H sdf` 和 [Open Babel 对 MDL 价态选项的说明](https://openbabel.org/docs/FileFormats/MDL_MOL_format.html) 复核字段语义。通过 RDKit `SanitizeMol` 后按 3D 坐标指派立体化学，只有规范异构 SMILES 与原始模板姿势一致且确实改动了字段，才送入 GNINA。`cpu_valence_*` 和 `valence_control_sha256` 在 `obabel` 行给出。原 SDF 全文及逐原子改动保存在 `trials → valence.entries`，`jobs` 记录独立批次。`valence_control.by_target.*.screen` 用复测分替换可核对者，其他保留该路线的原始 CPU 分。该诊断借用已知化学图，不能用于无模板修复。

## B　公开晶体与判定条件

`panel.crystals` 保存 [RCSB](https://www.rcsb.org/) 发布的原始 mmCIF 链接和 SHA-256、首次修订日期、完整和实验截取序列、残基范围、序列摘要及全部界面接触。下表为作者链号，次序为 H/L/Ag、VHH/Ag 或二聚体的两条链。括号内是输入长度。按 `label_seq_id` 定位，选第一组装的恒等操作、第一模型、正占有率、空或 A 构象。晶体保留观察到的非氢原子。Fv 截至 J/恒定区交界，1WEJ 跳过 ACE，8RP8 和 6XGU 的修饰残基采用 mmCIF 规范序列。未观察到的原子不参与配准。

| 晶体 | 发布日 | 链与残基数 | 抗原或二聚体 | 接触对 |
|---|---|---|---|---:|
| [1VFB](https://www.rcsb.org/structure/1VFB) | 1994-05-31 | B(116) A(107) C(129) | 鸡卵清溶菌酶 | 47 |
| [9HO4](https://www.rcsb.org/structure/9HO4) | 2025-12-24 | C(128) A(114) | Frataxin | 60 |
| [1WEJ](https://www.rcsb.org/structure/1WEJ) | 1998-12-09 | H(117) L(107) F(104) | 细胞色素 c | 43 |
| [7D4B](https://www.rcsb.org/structure/7D4B) | 2021-07-14 | B(127) A(140) | 4-1BB | 60 |
| [9GOX](https://www.rcsb.org/structure/9GOX) | 2025-02-12 | H(121) L(107) A(264) | CD38 | 44 |
| [2P49](https://www.rcsb.org/structure/2P49) | 2007-08-28 | B(123) A(124) | 胰核糖核酸酶 | 48 |
| [8RP8](https://www.rcsb.org/structure/8RP8) | 2024-06-19 | A(116) B(108) C(129) | CD47 | 46 |
| [7EOW](https://www.rcsb.org/structure/7EOW) | 2021-07-07 | B(137) A(232) | von Willebrand 因子 | 48 |
| [1AHW](https://www.rcsb.org/structure/1AHW) | 1998-02-25 | B(117) A(107) C(219) | 组织因子 | 73 |
| [8K4Q](https://www.rcsb.org/structure/8K4Q) | 2024-06-26 | B(121) A(214) | IL-4Rα | 51 |
| [2PTC](https://www.rcsb.org/structure/2PTC) | 1983-01-18 | E(223) I(58) | 胰蛋白酶 / 抑制剂 | 68 |
| [1IRA](https://www.rcsb.org/structure/1IRA) | 1998-06-17 | Y(319) X(152) | IL-1 受体 / 拮抗剂 | 112 |
| [6XGU](https://www.rcsb.org/structure/6XGU) | 2021-01-13 | A(170) B(137) | KRAS / RAF | 75 |
| [1A22](https://www.rcsb.org/structure/1A22) | 1998-04-29 | B(238) A(191) | 生长激素受体 / 生长激素 | 86 |
| [8CR8](https://www.rcsb.org/structure/8CR8) | 2024-02-07 | A(325) B(196) | IL-23 两亚基 | 55 |

- 前 10 行依次对抗原偏移 0、1、4 位并循环取模。每个抗体及抗原各用三次。45 对抗原全局序列比对的最高相同列占比 16.67%，匹配 +2、错配 −1、开隙 −10、延伸 −0.5。交换项无实验阴性标签。FPR 指 20 个交换项中的通过比例。`selection` 另列同一抗体内的排序、每次去掉某晶体在两个角色中出现的所有配对、三次采样取任一通过的敏感性。不能将样本视为独立新抗体。
- 只输入蛋白质序列，无在线 MSA、模板或配体，Chai 使用 ESM。每个输入 3 个扩散样本、200 步。Protenix 10 轮，其余按脚本设置 3 轮。以引擎原生排序分选首位，同分取较小样本下标。跨复合物 AUROC 并列给半分，AUPRC 用非插值平均精确率，Precision@10 同分用名称升序，记录边界并列。`combined` = ipSAE × min(接触数/25, 1) / (1 + 重原子间距低于 1.5 Å 的跨界原子对数)，为未训练的探索性指标。
- 全局 ipTM 包括 H–L。`pair_ag` 取涉及抗原的最大链对 ipTM。按 [ipSAE v4 固定版本](https://github.com/DunbrackLab/IPSAE/tree/6174cf9e71cb1bd660cc805856a18c4871a6dec3) 计算双向蛋白质 `ipSAE_d0res`，只保留 PAE <10 Å 的列，每行用该行有效列数计算 d0，对涉及抗原的链对取最大值。官方脚本另传 15 Å 距离选项。选中的模型用原脚本交叉验证。对应样本和最大误差见 `experiments.*.crosschecks`。
- 晶体接触为跨界重原子距离严格小于 5 Å 的残基对，Fv 两链合成一侧，H–L 接触不计。主链选择 N、CA、C、O。界面取 10 Å，iRMSD 对界面自身配准，LRMSD 先配准较大侧再量另一侧，单位 Å。首选结构依据原序列映射和相同可观察原子与 [DockQ 2.1.3](https://github.com/wallnerlab/DockQ) 对照。`fnat` 以晶体为参照，`versus_ref_*` 以配对预测为参照，无原始接触时保留率留空。
- 主种子 12011。12012 为换种子复测。`rng_start/end` 对应 PyTorch 主机和设备 RNG 状态摘要。特征摘要覆盖输入张量。B2 同时比较原始样本下标与各自首选，`delta_DockQ` 为低精度减参照。`collapse` 要求晶体接触保留数从正降到零，或 DockQ 下降超过 0.25。另报参照 DockQ ≥0.23 子集。仪器读数为单设备 NVML 累计 mJ 差除以 3,600,000 得 Wh，计时用同步后的单调时钟。共用一次推理的三条样本不能累加能耗。
- 实时策略各自独立完成全部 15 个输入。首种子 16 个策略与第二种子 7 个策略按 `seed,policy` 区分。`margin` 的原生首二分差 <0.01，`variance` 的三对接触 Jaccard 均值 <0.10。`union` 再并入首位接触 <10 或跨界碰撞，`cautious` 将前两项改为 <0.03、<0.25。`screen` 要求首位 ipTM ≥0.70 且三对接触 Jaccard 均值 <0.10。该规则在查看首种子后选定，第二种子使用同一批靶点和冻结规则。`witness` 使用已存 FP32 质量与已知晶体，只适用于回归。实测从批次传入设备开始，包含前向、张量回传、判定、触发后的 FP32 重算和复核。剔除模型加载、预热、建库、离线参照生成与写盘。`warmup_forward_types` 是实时路径和第二种子 Boltz 运行在预热阶段的线性层输出计数。OpenFold3 对首个输入计数，耗时包含该探针，Triton 提示当前后端采用未调优的配置。`finite_panel_eps_phi_pass` 要求每个下标和独立首位都满足 |ΔDockQ| ≤0.25，且参照保留晶体接触时至少保留一对。该判定仅适用于这批实测。`blind_pareto` 在每个种子内排除借用参照的策略，按时间、能耗和违规靶点数三项取非支配集。

## 运行环境与指纹

Linux x86-64，NVIDIA RTX PRO 5000 72GB Blackwell，计算能力 12.0，驱动 580.126.20，CUDA 12.8，Python 3.12.13，PyTorch 2.11.0+cu128，NVML Python 接口 13.620.70。推理环境分开安装。下文环境变量指向各自 Python 可执行文件。表内二进制和权重摘要均为 SHA-256。

| 环境 | 版本与设置 |
|---|---|
| `CHEM` | NumPy 2.5.5、SciPy 1.18.1、RDKit 2026.9.3、Meeko 0.9.0、Vina 1.2.7、gemmi 0.7.5、Biopython 1.89、openbabel-wheel 3.1.1.23。外部程序自报 Open Babel 3.1.0 |
| `BOL` | [Boltz 2.2.1](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)，NumPy 1.26.4、PyTorch Lightning 2.5.0、RDKit 2026.9.3。模型为 Boltz-2 结构置信度权重，`use_kernels=False`。`BOLTZ_CACHE` 下需要 `boltz2_conf.ckpt` 和已解开的 `mols/` |
| `PRO` | [Protenix 2.0.0](https://github.com/bytedance/Protenix/blob/main/docs/infer_json_format.md)，配置默认模型 `protenix_base_default_v1.0.0`，NumPy 2.5.5、cuEquivariance 0.14.1。隔离层前置 fair-esm 2.0.0 与 biotite 1.4.0。主配对运行沿用 BF16、TF32、cuEquivariance、MC dropout 0.4。精度对照固定确定性算法、PyTorch 三角运算、PyTorch LayerNorm，关闭 TF32 |
| `CHAI` | [Chai Lab 0.6.1](https://github.com/chaidiscovery/chai-lab)，NumPy 1.26.4、RDKit 2024.9.6、gemmi 0.6.7。`CHAI_DOWNLOADS_DIR` 指向含 `models_v2/`、`esm/` 与构象库的目录 |
| `OF` | [OpenFold3](https://github.com/aqlaboratory/openfold-3) 0.5.2.dev1+g914f5877c，PyTorch Lightning 2.6.6、biotite 2.0.0、NumPy 2.5.5。`OPENFOLD_CACHE` 下放置下表训练检查点 |
| `CHECK` | DockQ 2.1.3、NumPy 1.26.4、SciPy 1.16.3、Biopython 1.89。`DockQ.py` 为 `7b9d112c9abd18711de43f1f56145301944460dc59b8bc52853b464cf6d7a887`，`ipsae.py` 为 `10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27` |

| 发布物 | SHA-256 |
|---|---|
| [GNINA v1.3.3](https://github.com/gnina/gnina/releases/tag/v1.3.3) `gnina.cuda12.8.static`，`master:6fe1ce2`，内置默认 CNN | `3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172` |
| Open Babel wheel / `obabel` 程序本体 | `39340af4da11cafabb95542fd110e7ff120e3af085e4e48aa2b8e69cc49b807b` / `2b7d42119630bc6c4671ebde8dea5a0370148c3bc03ab54b172a9d54f2deacf1` |
| [Boltz-2](https://huggingface.co/boltz-community/boltz-2) `boltz2_conf.ckpt` | `090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1` |
| Boltz `mols.tar` | `39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7` |
| [Protenix 默认检查点](https://protenix.tos-cn-beijing.volces.com/checkpoint/protenix_base_default_v1.0.0.pt) | `2b7d5a8b30494514fc47fd2271a16260528cdba170ba09cc112fdecd8f85ec04` |
| Protenix 本地构建 `fast_layer_norm_cuda_v2.so` | `d521f5d782bdf884ce6b8c9a00864f6598191b900a5ac7af82bc83f37ff74f96` |
| Chai `feature_embedding.pt` | `58600fb282827ee105b4bf33845c2eb2dce2a7d2ba7582951f76c9290c66c019` |
| Chai `bond_loss_input_proj.pt` | `98f3b2e415d11e460a684cdbfc213ca80447308022b1953cc5326ad468948851` |
| Chai `token_embedder.pt` | `60cada19fd9c77d8298131a00368d162b6bc7d3c836dd36c715db04d21f7bbde` |
| Chai `trunk.pt` | `b7a08e104455f76491088a5eeaea9bb95a08168c48969b0b892971346e51ccbc` |
| Chai `diffusion_module.pt` | `bd77cf4095ad6b8a4eae7e390d01d24be1ebd819922ca3f28e8744f9945c9cad` |
| Chai `confidence_head.pt` | `82a4ac9f934fdd0e73870150f508cecbe010c1383234bdadcaa70d57323deb6b` |
| Chai `conformers_v1.apkl` | `f2161256b565bbd84198da8b3e3d3978ae2f179f778d0995cd135c4c0c57c41f` |
| Chai `traced_sdpa_esm2_t36_3B_UR50D_fp16.pt` | `074673b97e1c1ff9c3cf949294749dd446ad1c83cee50a466b4841bb4d89c27a` |
| [OpenFold3 检查点](https://openfold3-data.s3.amazonaws.com/openfold3-parameters/of3-ob-2025-06-30-174k.pt) | `bd43301c011d5f87580d3e8b548658869433e4488399feb03035ba248f8e29e4` |

Protenix 公共资源位于 `https://protenix.tos-cn-beijing.volces.com/` 下的 `checkpoint/` 和 `common/`，后者含 `components.cif`、`components.cif.rdkit_mol.pkl`、`obsolete_release_date.csv`、`clusters-by-entity-40.txt`。Chai 的文件来自 `https://chaiassets.com/chai1-inference-depencencies/`，其中 ESM 文件的源目录为 `esm2/`，本地目录为 `esm/`。`experiments.*.env.assets` 给出实际文件大小和摘要。GNINA 官方构建最初未解析 `libcudart.so.12`，返回 127。加入 CUDA Runtime 12.8.90、cuBLAS 12.8.4.1、cuDNN 9.19.0.56 等库的搜索目录后可在 sm_120 上直接执行。`environment.nvml_while_gnina` 记录活动进程采样。

## 重放命令

从仓库根目录启动 Bash。将前述六个解释器、已授权的单个设备索引 `SLOT`、新的绝对路径 `RUN` 及各检查点目录设为环境变量。`GNINA` 指向 [官方 CUDA 12.8 可执行文件](https://github.com/gnina/gnina/releases/download/v1.3.3/gnina.cuda12.8.static)，`GN_LIBS` 是其动态库目录，以冒号分隔。`PATH` 中的 `obabel` 要和 `CHEM` 的 Open Babel 属于同一发行包。各解释器须能导入 `pynvml`。用新目录隔离每轮实验，脚本会跳过已有完整记录。

```bash
set -eo pipefail
A="$PWD/upstream_disclosures/MRE-W11_gnina_pdbqt_litpcba_seam.py"
B="$PWD/upstream_disclosures/MRE-W11_abag_decoy_and_precision_pareto.py"
E="$PWD/evidence/codex_w11"
export CUDA_VISIBLE_DEVICES="$SLOT" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=12011
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HOME="$RUN/home" TMPDIR="$RUN/tmp" XDG_CACHE_HOME="$RUN/cache"
export HF_HOME="$RUN/cache/hf" CUDA_CACHE_PATH="$RUN/cache/cuda" TORCH_HOME="$RUN/cache/torch"
export TRITON_CACHE_DIR="$RUN/cache/triton" TORCHINDUCTOR_CACHE_DIR="$RUN/cache/inductor"
export AWS_EC2_METADATA_DISABLED=true WANDB_MODE=disabled WANDB_DISABLED=true
mkdir -p "$HOME" "$TMPDIR" "$XDG_CACHE_HOME" "$RUN/out" "$RUN/src"
cp "$E/w11_gnina_frozen_poses.json.gz" "$RUN/out/"
w11_chem() {
  LD_LIBRARY_PATH="$GN_LIBS" "$CHEM" -u "$A" "$@" --work "$RUN" --out "$RUN/out"
}
w11_chem boundary --cpu
w11_chem boundary
w11_chem valence_case --cpu
w11_chem case --group PKM2/l0432 --cpu --jobs 1
```

如需独立复核发布者的标签，将上述原始压缩包保存至 `"$RUN/public/full_data.tgz"`，再运行 `w11_chem labels`。压缩包 SHA-256 为 `93467a5b2a51d303ae7a5e84aa66aae7f371e0502adb006d24aa68905b2b9a7d`。脚本只解析六个对应文件中的冻结行，校验通过才写出结果。`ordered_map_sha256` 覆盖依行号排序的 `[行号, SID, 规范异构 SMILES, 结构编号]` 列表。离线 `verify` 可从 W8 清单重建已归档的映射摘要。

`boundary` 只用五个冻结的 PKM2 姿势，在同一命令中分别测模板、原始 PDBQT，并增加 l0432 的四个环碳类型诊断。`case` 单独输出四条路线及两次 SDF 重读。`valence_case` 以单文件、无输出写盘的 GNINA 进程复测 TP53 恢复入选的四个活性。该命令不依赖全库重跑。下列命令重放全部姿势，`report` 只写入新目录。

```bash
w11_chem prepare --jobs 4
w11_chem score --cpu --group lit --jobs 5
w11_chem score --cpu --group other --jobs 4
w11_chem repeat --cpu --jobs 1
w11_chem fixed --cpu --jobs 2
w11_chem isolated --cpu
w11_chem neutral --jobs 3
w11_chem typetest
w11_chem valence --cpu --jobs 3 --chunk 128
w11_chem case --cpu --jobs 3
w11_chem score --group lit
w11_chem repeat
w11_chem score --group other
w11_chem isolated
w11_chem roundtrip --jobs 4
w11_chem probe &
monitor_pid=$!
w11_chem fixed
wait "$monitor_pid"
w11_chem report
```

B 可从冻结包无网络恢复全部模型输入，或将上述 15 个原始文件按 `PDBID.cif` 放到 `$RUN/rcsb` 后执行 `"$CHEM" "$B" curate --work "$RUN"`。第二种方法须核对 `panel.crystals.*.sha256`，避免 RCSB 修订混入复测。独立运行单个样本时传 `--group 1AHW` 并用 `--stage example` 隔离。以下为全组命令。所有设备推理串行。

```bash
"$CHEM" "$B" restore_panel --work "$RUN" --out "$E"
w11_struct() {
  local interpreter=$1
  shift
  "$interpreter" -u "$B" "$@" --work "$RUN" --out "$RUN/out"
}
w11_struct "$BOL" boltz --mode bf16 --group all
for mode in fp32 fp8 int4 medium
do
  w11_struct "$BOL" boltz --mode "$mode" --group precision
done
for mode in fp32 bf16 fp8 medium
do
  w11_struct "$BOL" boltz --mode "$mode" --group precision --seed 12012
done
```

Protenix 的 `PROTENIX_ROOT_DIR` 需包含 `common` 和 `checkpoint`。原环境缺少 fair-esm，biotite 2.0.0 与该数据路径不兼容。将两项依赖装在运行目录，保留原环境。融合 LayerNorm 的编译列表未含 sm_120。`build_layernorm` 复制安装包到新目录，仅将 `_wanted` 设为 `[("120", "120")]`，保留所有内核源文件。使用 [CUDA 12.8.1](https://developer.download.nvidia.com/compute/cuda/redist/redistrib_12.8.1.json) 的 nvcc 12.8.93、cudart 和 CCCL 12.8.90、Ninja 1.13.2。`CUDA_HOME` 指向该工具链。编译产物摘要可能随工具链或路径变化，核对 `env.assets` 中内核文件及构建脚本的摘要。

OpenFold3 补充包放在 `of_lib`，只在本引擎导入时前置。为方便独立重放，以下列出当次复用的依赖版本以及另外安装的五个包。其他环境保持只读。各环境使用相同的 CPython ABI。

```bash
"$CHECK" -m pip install --target "$RUN/of_lib" --no-deps \
  pydantic==2.14.4 pydantic-core==2.50.5 annotated-types==0.8.0 typing-inspection==0.4.5 \
  wandb==0.18.7 gitdb==4.0.12 GitPython==3.2.1 smmap==5.0.3 protobuf==5.29.6 \
  sentry-sdk==3.1.0 docker-pycreds==0.4.0 click==8.1.7 six==1.17.0 \
  psutil==7.2.2 setproctitle==1.3.8 botocore==1.43.117 jmespath==1.1.0 \
  boto3==1.43.117 s3transfer==0.16.0 awscrt==0.38.3 memory-profiler==0.61.0 kalign-python==4.0.1
"$CHECK" -m pip install --target "$RUN/pro_lib" --no-deps fair-esm==2.0.0 biotite==1.4.0
"$CHECK" -m pip install --target "$RUN/compile_lib" --no-deps ninja==1.13.2
(
  export PATH="$RUN/compile_lib/bin:$CUDA_HOME/bin:$PATH"
  export PYTHONPATH="$RUN/compile_lib:$RUN/pro_lib:$PYTHONPATH"
  w11_struct "$PRO" build_layernorm
  for prefix in "" fused_
  do
    if test "$prefix" = fused_
    then
      export PYTHONPATH="$RUN/fused:$PYTHONPATH"
    fi
    for spec in default:12011 det:12011 default_repeat:12011 det_repeat:12011 default:12012 det:12012
    do
      mode=$(echo "$spec" | cut -d: -f1)
      seed=$(echo "$spec" | cut -d: -f2)
      w11_struct "$PRO" protenix --mode "$prefix$mode" --seed "$seed" --group pairs
    done
  done
)
for mode in bf16 fp32
do
  PYTHONPATH="$RUN/pro_lib:$PYTHONPATH" w11_struct "$PRO" protenix --mode "$mode" --group precision
done
PYTHONPATH="$RUN/pro_lib:$PYTHONPATH" w11_struct "$PRO" protenix --stage dtype --mode bf16 --group 1VFB
PYTHONPATH="$RUN/pro_lib:$PYTHONPATH" w11_struct "$PRO" native_cli
w11_struct "$CHAI" chai --mode native --group pairs
for mode in fp32 bf16
do
  PYTHONPATH="$RUN/of_lib:$PYTHONPATH" w11_struct "$OF" openfold --mode "$mode" --group precision
done
policies="reference fp8_direct fp8_margin fp8_variance fp8_screen fp8_union fp8_cautious fp8_witness bf16_direct bf16_screen bf16_union bf16_witness medium_direct medium_variance medium_screen medium_witness"
repeat_policies="reference fp8_direct fp8_screen bf16_direct bf16_screen medium_direct medium_screen"
for policy in $policies
do
  w11_struct "$BOL" live --mode "$policy" --group precision
done
for policy in $repeat_policies
do
  w11_struct "$BOL" live --mode "$policy" --group precision --seed 12012
done
```

`fused_default` 与 `fused_det` 是原生 LayerNorm 的默认与确定性开关对照。无前缀的 `default`、`det` 为 PyTorch LayerNorm 控制。两套主配对均配置 cuEquivariance。实测时库提示 SM120f 路径会转换偏置类型，部分长度不能使用该路径。这些是显式警告，未据此归因排序波动。`_repeat` 是新进程的同种子重复。FP8 用 `torch._scaled_mm` 在 Pairformer 的 384 个无偏置 transition 线性层同时量化权重与激活，逐张量按绝对最大值缩放至 E4M3 范围，BF16 输出。INT4 对同组权重每 32 个值在 [−7, 7] 取整再反量化，无打包加速。其余模块沿用 BF16 混合精度。Protenix 的 FP32 预热首次因审计器把 autocast 开启误判为降精度而退出 1，未生成正式记录。改查目标类型与真实输出后，预热中 32,510 次线性层输出均为 FP32。同一探针复测 1VFB 的 BF16 路径，28,247 次输出为 BF16，4,263 次为 FP32，三个样本的坐标摘要和 ipTM 与主路径相同。见 `protenix_forward_control`。`native_cli` 另起两个无探针的官方 `python -m runner.inference` 进程，复测 2PTC 与 1VFB。实际参数、每个排名的置信度与坐标误差见 `protenix_native_cli`。官方文件按排序后名次编号，逐名次与仪器记录配对，`sample` 指后者的原始样本下标。核对完整原子顺序后比较，`max_atom_shift_A` 是未配准坐标对应点的最大欧氏距离。两个命令都返回 0，两例的首选晶体 DockQ 分别为 0.015144、0.040675。原生 FP32 设为 `highest` 且禁用 TF32。`medium` 开启 BF16 混合精度并允许低精度的 FP32 矩阵乘，所有回退均重新设为 `highest`。

将固定版本的 `ipsae.py` 放在 `$RUN/src/` 后做独立交叉核验。脚本核验文件指纹。最后由 `report` 校验全部进程退出码，重读原始数组，写表并触发 `verify`。

```bash
w11_check() {
  w11_struct "$CHECK" crosscheck --engine "$1" --mode "$2" --group "$3" --seed "$4"
}
w11_check boltz bf16 all 12011
for mode in fp32 fp8 int4 medium
do
  w11_check boltz "$mode" precision 12011
done
for mode in fp32 bf16 fp8 medium
do
  w11_check boltz "$mode" precision 12012
done
for mode in default det fused_default fused_det
do
  w11_check protenix "$mode" pairs 12011
  w11_check protenix "$mode" pairs 12012
  w11_check protenix "$mode"_repeat pairs 12011
done
w11_check chai native pairs 12011
for engine in protenix openfold
do
  for mode in fp32 bf16
  do
    w11_check "$engine" "$mode" precision 12011
  done
done
for policy in $policies
do
  w11_check live "$policy" precision 12011
done
for policy in $repeat_policies
do
  w11_check live "$policy" precision 12012
done
w11_struct "$CHEM" report
w11_struct "$CHEM" geometry
```

### 单例检查

复用已恢复的输入和 `w11_struct`，下列三次推理只在 `example` 子目录写入。`inspect` 输出每个输入一行 JSON，含全部样本、原生首选、ipSAE、接触和晶体配准。若同一输入已有 FP32 参照，还会核对特征与随机状态并输出配对差值。查看全组已完成的结果时去掉 `--stage example`。

```bash
w11_struct "$BOL" boltz --stage example --group 1VFB,1VFB_9GOX --mode bf16
w11_struct "$CHEM" inspect --stage example --group 1VFB,1VFB_9GOX --mode bf16
w11_struct "$BOL" boltz --stage example --group 1AHW --mode fp32
w11_struct "$BOL" boltz --stage example --group 1AHW --mode fp8
w11_struct "$CHEM" inspect --stage example --group 1AHW --mode fp8
```
