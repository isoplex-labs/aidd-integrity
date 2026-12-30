# 专项取证技术档案导航（Forensic Dossiers Index）

本目录保存支撑《现代 AI 药物设计计算工具链的静默失效图谱》各章节与补充材料的底层专项实验、C/C++/Fortran/Python 源码剖析与反汇编取证报告。

> **总表入口提示**：所有档案中的实测问题均已统一按**四条核心原则**（跨软件信息无损、生成与打分对齐、并行与初态独立、数值精度够分辨）汇编至 [`../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)（配套 CSV 见 `evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`）。早期第一阶段 12 类汇总档案（`AUDIT-00` 与 `BUG-01..07`）仅作历史溯源保留，请以最新补充总表为准。

---

## 一、按四条核心原则映射的专题实证档案

1. **原则一 · 跨软件信息无损**
   - [`W2_chem_docking_decision_impact.md`](W2_chem_docking_decision_impact.md)：50 药跨格式转换、利福平 `.pdbqt` 大环断链假榜首与 `Meeko` 模板还原对照
   - [`W7_chemprop_openff_mdanalysis_prolif.md`](W7_chemprop_openff_mdanalysis_prolif.md)：`Chemprop 2.3.1` 书写顺序手性敏感、`OpenFF Interchange` `86/86` 跨引擎零偏差标杆与无键 `.pdb → ProLIF` 氢键供体丢失
   - [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`RFdiffusion3` `PDB` 与 `mmCIF` 双编号 `17.6 Å` 抓偏及湿实验筛选影响
   - [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`ParmEd` `ff19SB CMAP` 压扁与力场拓扑移植审计
   - [`W11_gnina_abag_fp8_tail.md`](W11_gnina_abag_fp8_tail.md)：`OpenBabel SDF V2000` 异常价态列引发 `GNINA` 重打分离群与清洗恢复
2. **原则二 · 生成与打分对齐**
   - [`W1_cofold_tail_and_stereo.md`](W1_cofold_tail_and_stereo.md)：共折叠模型立体化学翻转、引导势恢复与前瞻质检盲区
   - [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`Boltz-2` 双阶段手性翻回与 12 对同体系湿实验对映体药效序校准
   - [`W9_metal_covalent_resistance.md`](W9_metal_covalent_resistance.md)：`11/11` 金属/血红素靶标亲和力零直接配对权重（`3NXU` 钻空洞虚高 `2.97×`）、共价药导出与 8 对临床激酶耐药突变倒挂
   - [`W11_gnina_abag_fp8_tail.md`](W11_gnina_abag_fp8_tail.md)：20 对交叉错配抗体–抗原假诱饵 `ipTM` vs 修正后 `ipSAE` 特异性校准
3. **原则三 · 并行与初态独立**
   - [`W2_chem_docking_decision_impact.md`](W2_chem_docking_decision_impact.md) & [`W8_real_activity_and_rfd3_rf3.md`](W8_real_activity_and_rfd3_rf3.md)：`Uni-Dock` `OMP=6` 多线程队列竞态洗牌 vs `OMP=1 + 4×MPS` 逐位复现提速，`Boltz-2 / RF3` 同批次排队顺序跳偏
   - [`W6_omol_aimnet2_gpu4pyscf.md`](W6_omol_aimnet2_gpu4pyscf.md)：`AIMNet2ASE` 实例电荷残留与 `GPU4PySCF` 非阻塞流巨幅错误梯度
   - [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`GROMACS 2026.4` 内置 `HMR + gen-vel` 开局 `618 K` 热冲击与并发 `-tunepme` 4 网格分裂
   - [`W10_parmchk2_c_forensics.md`](W10_parmchk2_c_forensics.md)：`AmberTools 24.8 / 26.0.0` `parmchk2.c` 未封口栈缓冲区碰撞 `glibc xmm4` 残渣精确 `1/4`（`25.00%`）退回 `GAFF1` 的 C 源码、反汇编与硬件断点实证，及 `-p` 参数 `gaff_set == 0` 次生回退（`openmmforcefields` 172 药实测）
4. **原则四 · 数值精度够分辨**
   - [`W3_mlip_qm_compiler_precision.md`](W3_mlip_qm_compiler_precision.md) & [`W6_omol_aimnet2_gpu4pyscf.md`](W6_omol_aimnet2_gpu4pyscf.md)：`MACE-OFF23` / `MACE-OMOL-0` 水合大底数 `1.4413 kcal/mol` 浮点台阶量化、`FP64` 基准能拆分读出及 `PyTorch 2.11` 单槽分块漏掩码零梯度误差非抵消
   - [`W13_prospective_safety_boundaries.md`](W13_prospective_safety_boundaries.md)：事前 SHA-256 冻结的 `480` 点未见药水合盲测、`12×6` 跨格式守恒盲测、亚毫秒探针开销与多链 `FP8` 无参考指标 `≥ 43.6%` 误报回放
   - [`W15_cross_hardware_verification.md`](W15_cross_hardware_verification.md)：跨四代英伟达显卡（`T4`、`A100`、`Ada L4`、`Blackwell`）与版本对齐环境复核
5. **全链串联、生态体量与公开基准卫生**
   - [`IMPACT-01_community_adoption_and_debug_value.md`](IMPACT-01_community_adoption_and_debug_value.md)：34 个工具学术引用与下载规模统计
   - [`W4_md_fep_dataset_hygiene.md`](W4_md_fep_dataset_hygiene.md) & [`W10_ff_conversion_openfe_datasets.md`](W10_ff_conversion_openfe_datasets.md)：`OpenFE` 凝血酶倒序肽键、`LIT-PCBA` 92 处同分子矛盾标签、`CycPeptMPDB-4D` 100 处位置异构错接与 `TDC` 阴性对照
   - [`W12_linked_end_to_end_campaign.md`](W12_linked_end_to_end_campaign.md)：同队列 `120` 个 `PKM2` 湿实验分子五步串联筛选与能耗实测
   - [`W14_atlas_sdk_and_cli.md`](W14_atlas_sdk_and_cli.md)：`aidd-integrity` 跨接口预检工具包说明
   - [`W18_round4_ecosystem_expansion_and_probebench.md`](W18_round4_ecosystem_expansion_and_probebench.md)：第四轮工具链生态扩充、`AtlasProbeBench` 24 族通用诊断基准与 `RTX PRO 6000 Blackwell` 多药物修复消融实证

---

## 二、持续扩充的底层源码与原生内核级取证池（`NC-01` – `NC-354`）

- [`NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md`](NATIVE_CORE_SILENT_FAILURE_CANDIDATES.md)：第一轮 31 项 C / C++ / Fortran / Cython 原生内核活体复现静默失效（`NC-01`–`NC-31` + `SEC-01`–`03`）与 16 项清白阴性对照。
- [`NATIVE_CORE_ROUND2_CANDIDATES.md`](NATIVE_CORE_ROUND2_CANDIDATES.md)：第二轮 101 项全栈最新 `HEAD` 未修复源码级活体复现静默失效（`NC-32`–`NC-132`）与新增 19 项阴性对照（累计 `35` 项）。
- [`NATIVE_CORE_ROUND3_CANDIDATES.md`](NATIVE_CORE_ROUND3_CANDIDATES.md)：第三轮 96 项权威质检裁判、结构预处理、增强采样/半经验量化与前沿管线最新 `HEAD` 未修复活体复现静默失效（`NC-133`–`NC-228`，另单列 `ISS-04`–`13` 与 `INST-06`–`09`）与新增 10 项阴性对照（含 `Dimorphite-DL 2.1.0` 全库零静默失效，累计 `45` 项）。
- [`W18_round4_ecosystem_expansion_and_probebench.md`](W18_round4_ecosystem_expansion_and_probebench.md)：第四轮严格去重后的 51 项新增对接、构象评测、蛋白逆折叠、配体标准化、分子机器学习与神经势活体静默失效（`NC-229`–`NC-279`）与新增 12 项清白阴性对照（累计 `57` 项源码级对照）。
- [`NATIVE_CORE_ROUND5_CANDIDATES.md`](NATIVE_CORE_ROUND5_CANDIDATES.md)：第五轮严格去重后的 75 项量子化学/MolSSI、MM/PBSA 与口袋/结构比对、化学清洗/公开盲测平台及抗体编号/构象系综/逆折叠活体静默失效（`NC-280`–`NC-354`，另单列 `ISS-14`–`41` 与 `INST-10`–`12`）与新增 12 项清白阴性对照（含 `PySCF` CPU 核心 10/10 解析梯度标杆，累计 `69` 项源码级对照 + `20` 项跨栈正面标杆 = `89` 项）。
