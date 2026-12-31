# 专项取证技术档案导航（Forensic Dossiers Index）

本目录保存支撑《现代 AI 药物设计计算工具链的静默失效图谱》各章节与补充材料的底层专项实验、C/C++/Fortran/Rust/Python 源码剖析与反汇编取证报告。

> **总表入口提示**：所有档案中的实测问题均已统一按 **6 大类别 × 19 种具体错误模式**汇编至 [`../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)（配套 CSV 见 `evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`）。早期第一阶段分类档案（`AUDIT-00` 与 `BUG-01..07`）仅作历史溯源保留，请以最新补充总表为准。

---

## 一、按六大错误类别映射的专题实证档案

1. **第一类 · 分子结构与力场参数在文件读写、预处理和转换中被改写（`模式 1.1–1.4`）**
   - [`W2_chem_docking_decision_impact.md`](W2_chem_docking_decision_impact.md)：50 药跨格式转换、利福平 `.pdbqt` 大环断链假榜首与 `Meeko` 模板还原对照
   - [`W7_chemprop_openff_mdanalysis_prolif.md`](W7_chemprop_openff_mdanalysis_prolif.md)：`Chemprop 2.3.1` 书写顺序手性敏感、`OpenFF Interchange` `86/86` 跨引擎零偏差基线与无键 `.pdb → ProLIF` 氢键供体丢失
   - [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`RFdiffusion3` `PDB` 与 `mmCIF` 双套残基编号 `17.6 Å` 截取偏移及湿实验筛选影响
   - [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`ParmEd` `ff19SB CMAP` 多表合并与力场拓扑转换核查
   - [`W11_gnina_abag_fp8_tail.md`](W11_gnina_abag_fp8_tail.md)：`OpenBabel SDF V2000` 第 `48–51` 列异常价态标记引发 `GNINA` 重打分偏移与清洗恢复
2. **第二类 · 结构生成与能量打分阶段的分子构象或物理环境不一致（`模式 2.1–2.3`）**
   - [`W1_cofold_tail_and_stereo.md`](W1_cofold_tail_and_stereo.md)：共折叠模型立体构型翻转与物理势引导恢复
   - [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`Boltz-2` 双阶段手性翻回与 12 对同体系湿实验对映体活性排序验证
   - [`W9_metal_covalent_resistance.md`](W9_metal_covalent_resistance.md)：`11/11` 金属/血红素靶标亲和力零直接配对权重（`3NXU` 遗漏血红素虚高 `2.97×`）与共价复合物导出
3. **第三类 · 并行运行、历史数据残留与模拟启动顺序导致结果不可复现（`模式 3.1–3.3`）**
   - [`W2_chem_docking_decision_impact.md`](W2_chem_docking_decision_impact.md) & [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`Uni-Dock` `OMP=6` 多线程读取顺序不固定 vs `OMP=1 + 4×MPS` 逐位复现提速，`Boltz-2 / RF3` 同批次排列顺序偏移
   - [`W6_omol_aimnet2_gpu4pyscf.md`](W6_omol_aimnet2_gpu4pyscf.md)：`AIMNet2ASE` 循环复用对象电荷残留与 `GPU4PySCF` 非阻塞 CUDA 流梯度失真
   - [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`GROMACS 2026.4` 内置 `HMR + gen-vel` 起始 `618 K` 高温与并发 `-tunepme` 4 网格分裂
   - [`W10_parmchk2_c_forensics.md`](W10_parmchk2_c_forensics.md)：`AmberTools 24.8 / 26.0.0` `parmchk2.c` 未清空栈数组与 `glibc xmm4` 残留字符串精确 `1/4`（`25.00%`）退回 `GAFF1` 的源码、反汇编与硬件断点取证，以及 `-p` 参数触发 `gaff_set == 0` 的回退机制
4. **第四类 · 低精度浮点数、底层编译器与数值边界引发的精度失真（`模式 4.1–4.4`）**
   - [`W3_mlip_qm_compiler_precision.md`](W3_mlip_qm_compiler_precision.md) & [`W6_omol_aimnet2_gpu4pyscf.md`](W6_omol_aimnet2_gpu4pyscf.md)：`MACE-OFF23` / `MACE-OMOL-0` 显式水合体系 `1.4413 kcal/mol` 单精度台阶、`FP64` 基准能拆分读出及 `PyTorch 2.11` 分组求和漏边界掩码（零受力误差）
   - [`W13_prospective_safety_boundaries.md`](W13_prospective_safety_boundaries.md)：预注册 `480` 点未见药物水合盲测、`12×6` 跨格式转换盲测、亚毫秒校验开销与多链 `FP8` 无参考内部指标 `≥ 43.6%` 误报边界
   - [`W15_cross_hardware_verification.md`](W15_cross_hardware_verification.md)：跨四代英伟达显卡（`T4`、`A100`、`Ada L4`、`Blackwell`）与版本对齐环境复核
5. **第五类与第六类 · 质量评估指标与公开基准审计、版本演进、全链串联及修复消融（`模式 5.1–6.2`）**
   - [`W9_metal_covalent_resistance.md`](W9_metal_covalent_resistance.md) & [`W11_gnina_abag_fp8_tail.md`](W11_gnina_abag_fp8_tail.md)：无参考质检漏检、8 对临床激酶耐药突变药效倒挂及 20 对错配抗体–抗原假诱饵 `ipTM` vs 修正后 `ipSAE`
   - [`W4_md_fep_dataset_hygiene.md`](W4_md_fep_dataset_hygiene.md) & [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`OpenFE` 凝血酶轻链倒序拓扑、`LIT-PCBA` 92 个同靶标矛盾标签分子、`CycPeptMPDB-4D` 100 条位置异构错接与 `TDC` 阴性对照
   - [`IMPACT-01_community_adoption_and_debug_value.md`](IMPACT-01_community_adoption_and_debug_value.md)：核心工具学术引用与下载规模统计
   - [`W12_linked_end_to_end_campaign.md`](W12_linked_end_to_end_campaign.md)：同队列 `120` 个 `PKM2` 湿实验化合物五步串联筛选与能耗实测
   - [`W14_atlas_sdk_and_cli.md`](W14_atlas_sdk_and_cli.md)：`aidd-integrity` 跨接口离线校验工具包说明
   - [`W18_round4_ecosystem_expansion_and_probebench.md`](W18_round4_ecosystem_expansion_and_probebench.md)：第四轮工具链扩充、`RTX PRO 6000 Blackwell` 多药物修复消融与配套轻量诊断探针集
   - [`W19_round6_downstream_decision_impact.md`](W19_round6_downstream_decision_impact.md)：第六轮核心工具静默失效（`NC-355`–`NC-414`）的端到端下游反事实决策影响实测（`525` 去重真实药物、`90+` RCSB 结构、`20` Pfam 家族、显式水 MD/BAR 模拟）及 `555` 个公开 GitHub 仓库代码暴露率普查（原始表见 [`evidence/tables/TABLE_19_R6_DOWNSTREAM_DECISION_IMPACT.md`](../evidence/tables/TABLE_19_R6_DOWNSTREAM_DECISION_IMPACT.md) 与 [`evidence/supplementary_w19/`](../evidence/supplementary_w19/README.md)）
   - [`W20_round8_downstream_decision_impact.md`](W20_round8_downstream_decision_impact.md)：第八轮活跃供应链静默失效（`24` 项 `NC` 编号、`141,710` 条活体记录）的六主线端到端下游反事实决策影响实测（`PyG`、`OpenADMET-Models`/`scikit-fingerprints`、`LAMMPS`、`gufe`/`cinnabar`、`PLINDER`/`openmm-ml`、`deeptime`/`MatterSim`/`Orb-models`/`NequIP`）及 `18` 条单关键词 / `356` 个独立公开 GitHub 仓库暴露率普查（原始表见 [`evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md`](../evidence/tables/TABLE_20_R8_DOWNSTREAM_DECISION_IMPACT.md) 与 [`evidence/supplementary_w20/`](../evidence/supplementary_w20/README.md)）

---

## 二、持续扩充的底层源码与原生内核级取证池（`NC-01` – `NC-537`）

- [`NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md)：第一轮 31 项 C / C++ / Fortran / Cython 原生内核活体复现静默失效（`NC-01`–`NC-31` + `SEC-01`–`03`）与 16 项清白阴性对照。
- [`NATIVE_CORE_ROUND2_CANDIDATES.md`](NATIVE_CORE_ROUND2_CANDIDATES.md)：第二轮 101 项最新 `HEAD` 未修复源码级活体复现静默失效（`NC-32`–`NC-132`）与新增 19 项阴性对照（累计 `35` 项）。
- [`NATIVE_CORE_ROUND3_CANDIDATES.md`](NATIVE_CORE_ROUND3_CANDIDATES.md)：第三轮 96 项评估工具、结构预处理、增强采样与半经验量子化学最新 `HEAD` 未修复活体复现静默失效（`NC-133`–`NC-228`，另单列第六类版本记录 `ISS-04`–`13` 与 `INST-06`–`09`）与新增 10 项阴性对照（累计 `45` 项）。
- [`W18_round4_ecosystem_expansion_and_probebench.md`](W18_round4_ecosystem_expansion_and_probebench.md)：第四轮严格去重后的 51 项对接、构象评测、蛋白逆折叠、配体标准化、分子机器学习与神经势活体静默失效（`NC-229`–`NC-279`）与新增 12 项清白阴性对照（累计 `57` 项源码级对照）。
- [`NATIVE_CORE_ROUND5_CANDIDATES.md`](NATIVE_CORE_ROUND5_CANDIDATES.md)：第五轮严格去重后的 75 项量子化学/MolSSI、MM/PBSA、口袋/结构比对、化学标准化与抗体/系综建模活体静默失效（`NC-280`–`NC-354`，另单列第六类版本记录 `ISS-14`–`41` 与 `INST-10`–`12`）与新增 12 项清白阴性对照（累计 `69` 项源码级对照）。
- [`NATIVE_CORE_ROUND6_CANDIDATES.md`](NATIVE_CORE_ROUND6_CANDIDATES.md)：第六轮聚焦高引用默认主路径严格去重后的 60 项活体静默失效（`NC-355`–`NC-414`，新增 `PyMOL`、`Foldseek`、`MMseqs2`、`DSSP/mkdssp` 四大基础工具及 `GROMACS`/`OpenMM`/`RDKit`/`ASE`/`OpenFold3`/`Protenix`/`Boltz-2`/`RF3`/`Chemprop` 核心主线，另单列 `ISS-42`–`55` 与 `INST-13`–`15`）与新增 16 项清白阴性对照（累计 `85` 项源码级对照 + `20` 项跨栈参考基线 = `105` 项）。
- [`NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md`](NATIVE_CORE_ROUND7_DIRECTED_COMPLETENESS.md)：第七轮面向既有 87 款组件图谱未探单元的定向补全筛选（`NC-415`–`NC-454`，40 项活体静默失效 + `NEG-86`–`105` 共 20 项清白阴性对照）。
- [`NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md`](NATIVE_CORE_ROUND8_SUPPLY_CHAIN.md)：第八轮聚焦 **2025–2026 活跃开源供应链 23 款零覆盖新工具**（`PyTorch Geometric`、`LAMMPS`、`DeePMD-kit v3`、`NVIDIA BioNeMo`、`MatterSim`、`PLINDER`、`OpenADMET-Models`、`cinnabar`、`gufe`、`deeptime`、`openmm-ml`、`e3nn`、`NequIP`、`TorchMD-Net`、`SevenNet`、`Orb-models`、`scikit-fingerprints`、`SELFIES`、`RFantibody`、`ImmuneBuilder`、`BioPhi`、`PXDesign`、`SimpleFold2`、`IntelliFold`），严格筛选出 **47 项 `HEAD` 未修活体静默失效（`NC-455`–`NC-501`）**、7 项开放 Issue/PR 对照（`ISS-56`–`62`）、1 项依赖锁死对照（`INST-16`）与 **21 项清白阴性对照（`NEG-106`–`126`）**。
- [`NATIVE_CORE_ROUND9_GAP_CLOSURE.md`](NATIVE_CORE_ROUND9_GAP_CLOSURE.md)：第九轮补齐最后 **6 款活跃供应链零覆盖核心缺口**（`REINVENT4`、`AiZynthFinder`、`Psi4`、`JAX / XLA`、`OpenDDE`、`BioEmu-2`），100% 活体端到端复现并补丁验证 **36 项 `HEAD` 未修静默失效（`NC-502`–`NC-537`）**、1 项开放 Issue 对照（`ISS-63`：`psi4#3589`）与 **24 项清白阴性对照（`NEG-127`–`150`）**（九轮累计 `116` 款软件、`647` 条 S1 记录、`170` 项 S2 对照）。
