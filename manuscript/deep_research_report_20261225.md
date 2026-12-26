# 2026年现代AI药物研发工具链全景、静默计算完整性缺陷与Nature Computational Science定位研究

> **来源**：外部 Deep Research 调研报告（2026-12-25 存档，供本项目文献定位、差异化校准与基线选型使用；所有一手实验与源码结论仍以 `aidd-integrity/evidence/` 独立实测为准。）

---

截至2026年底，AI药物研发（AIDD）基础设施已完成从“单点精度突破”向“全栈生产化与开源商业分化”的结构性转折：开源全原子共折叠模型（OpenDDE、OpenFold3、Protenix-v1、Boltz-2）已在多项独立基准上追平乃至超越AlphaFold 3，而前沿商业体系则加速向闭源权重或受控API收缩（IsoDDE、Chai-2/3、Protenix-v2、Boltz-2.1）；与此同时，机器学习原子间势（FairChem UMA/OMol25、MACE-OMOL/TurboMACE）正通过原生接口深度融入GROMACS 2026与OpenMM 8.x物理引擎，推动“生成—筛选—自由能微扰”流水线向高通量自动化演进。然而，全栈复杂度激增使行业的核心瓶颈从“模型准不准”转移至“计算结果是否可信”——横跨编译器、低精度算子、化学拓扑转换、管线编排与基准数据集的静默计算完整性缺陷（Silent Integrity Failures，即进程以 `exit code 0` 正常退出且不抛出异常，却在底层悄悄污染数值或颠倒研发决策）已反复造成虚拟筛选排序崩塌与实验预算错配。

针对面向 *Nature Computational Science* 的研究定位，核心科学突破点在于证伪社区长期默认的虚假二元对立——即“追求可靠性必须忍受慢速Eager/FP32/单线程”与“追求高吞吐必须接受静默数值损坏”。2026年底的最新实证表明，底层系统加速工作（如Anthropic/Biohub团队对36个生物分子模型的系统优化、TurboMACE、NVIDIA cuEquivariance）虽已释放数倍至数量级算力，但普遍依赖中位数或汇总指标验收，难以拦截尾部靶标的链间构象塌缩、手性洗白与跨阶段元数据错配；而计算机系统领域的编译器验证器（如AlignGuard、nnTrace、PEQC-MLIR）缺乏分子物理与化学语义不变量意识。将跨栈领域不变量契约（Domain-Semantic Invariant Contracts）与分层等价性认证的系统加速（Equivalence-Certified Acceleration）统一起来，在真实药物筛选、立体化学排序与自由能微扰基准上定量证明“零静默决策损坏与高吞吐加速可兼得”，是高度契合 *Nature Computational Science* 审稿标准的差异化路线。

在展开详述前，需明确三项证据边界：
1. IsoDDE、Chai-2/3、Boltz-2.1等完全闭源模型的突出指标主要来自开发方技术报告或企业新闻稿，缺乏独立第三方大规模盲测复核（Protenix-v2除外，已进入多项2026年第三方基准）；
2. 截至2026年底，关于FP8与NVFP4低精度在AIDD中的系统实证审计主要集中于共折叠主干与扩散模块，而MLIP的公开数值稳定性研究仍以FP64/FP32/TF32/BF16/FP16为主，FP8 MLIP在长时NVE/NPT分子动力学中的公开实证仍属空白；
3. 在环肽数据集审计中，已有公开文献精准披露CycPeptMPDB的结构错误与删失标签问题，但尚未检出针对CycPept4D的独立勘误研究。

---

## 一、截至2026年底学术界与制药产业界主流AIDD生产工具链版图

### 1.1 全栈一线主力工具格局与许可分化

2025至2026年间，AIDD核心软件栈呈现出显著的“开源基座普及化”与“下一代旗舰权重闭源化”并行的格局。在结构预测领域，Google DeepMind虽于2026年6月将AlphaFold 3源代码许可由CC BY-NC-SA 4.0变更为Apache 2.0，但其模型权重与预测输出仍严格限定非商用且禁止用于衍生模型训练。这一政策直接促使制药产业全面转向商业友好的开源共折叠基座（Boltz-2、OpenFold3、Chai-1、Protenix-v1、RF3、OpenDDE、IntelliFold-2）。然而随着企业商业化提速，多家头部团队在2026年转向“前代开源、最新代闭源或托管API”策略：MIT团队于2026年1月成立公益公司Boltz PBC并先后与Pfizer、Takeda、GSK达成合作，推出闭源托管版Boltz-2.1及BoltzMol-1/BoltzProt-1，而开源仓库 `jwohlwend/boltz` 的Boltz-2新版训练与评估代码截至2026年9月仍标注待发布，且部分社区Bug修复被关闭为 `not planned`，促使社区形成活跃维护分支 `boltz-community`（截至2026年底已迭代至v2.12.0+）；字节跳动Seed团队开源了Apache 2.0的Protenix-v1，却将抗体-抗原精度大幅提升的Protenix-v2（2026年4月，约464M参数）权重设为专有保密；Chai Discovery维持了Chai-1的Apache 2.0开源（较2024年首发时的非商用本地权重条款已完成商业化放开），但将其从头抗体设计主力Chai-2及2026年中披露的Chai-3完全闭源，通过企业授权面向Eli Lilly、Pfizer、Novartis、BMS、GSK、Roche商业化。

| 工具链环节 | 2026年底一线主力工具及关键版本 | 核心许可与商用边界（仅列已核实条款） | 生产定位与关键技术特征 |
|---|---|---|---|
| 全原子共折叠与亲和力预测 | Boltz-2 (v2.2.x / boltz-community v2.12+)、OpenFold3 (v0.5.0 / OpenBind-0)、Protenix-v1 (2026-02)、Chai-1、RF3 (Foundry)、OpenDDE (2026-07)、IntelliFold-2；闭源前沿：AF3、IsoDDE、Protenix-v2、Boltz-2.1 | Boltz-2 (MIT)；OpenFold3/Chai-1/Protenix-v1/IntelliFold-2 (Apache 2.0)；RF3 (BSD-3)；OpenDDE开源无访问限制；AF3代码Apache 2.0但权重/输出非商用；IsoDDE/Protenix-v2/Boltz-2.1闭源 | 主流商业友好开源模型中，Boltz-2是唯一自带双亲和力头的一体化共折叠工具；OpenFold3数据最透明且获NVIDIA NIM支持，成为药企微调与OpenBind-0基座；Chai-1单序列与约束接口突出；OpenDDE与Protenix-v2在2026年独立Ab-Ag基准上超越AF3 |
| 从头蛋白/多肽/结合体设计 | BoltzGen (2025-10)、RFdiffusion3 / RFD3NA (Science 2026-10，Foundry)、BindCraft (Nature 2025-08 / v2 / FreeBindCraft)、LigandMPNN / ProteinMPNN、PXDesign (2025-09)、RFantibody、Germinal；闭源：Chai-2/3 | BoltzGen/独立版LigandMPNN (MIT)；Foundry含RFD3/RF3/MPNN (BSD-3)；BindCraft代码MIT但依赖需商业授权的PyRosetta | 工业界常规采用多生成器并行以提升多样性；RFD3全原子扩散比RFD2快约10倍（后续RFD4-Proteina已出现）；BoltzGen对低同源新靶点零样本纳摩尔命中6/9；BindCraft实验命中率10%–100%（总计65/212），商业部署常借FreeBindCraft绕过PyRosetta |
| 分子对接与化学预处理 | AutoDock Vina (1.2.7)、Uni-Dock (v1.1/1.2.0)、GNINA 1.3 (1.3.2/1.3.3)、Shoal (2026-12)、Boltzina、Matcha、SurfDock；预处理：RDKit (2025.09–2026.09)、Meeko (v0.7/0.8)、OpenBabel (3.2.0)、Dimorphite-DL 2.0.2 | Vina/Uni-Dock (Apache 2.0，Uni-Dock于2025-03自LGPL3变更)；GNINA (GPL/Apache双许可，剔除OpenBabel方可纯Apache)；RDKit (BSD-3)；Meeko (LGPL-2.1)；OpenBabel (GPL-2.0) | Uni-Dock与AutoDock-GPU支撑亿级超大规模虚拟筛选；GNINA 1.3是LIT-PCBA上最稳健的单模型3D-CNN重打分器；Meeko已移除OpenBabel依赖并全面取代MGLTools成为AutoDock生态标准准备工具 |
| 机器学习原子间势与量子化学 | MACE (MP-0/MPA-0 / OFF24 / OMOL-0 / POLAR-1 / TurboMACE)、FairChem UMA (1.1/1.2/Nitro，基于OMol25)、AIMNet2 (2025 / rxn / NSE，aimnetcentral)、Egret-1 (Rowan)、DPA-3/4.1、Orb-v3；QM：GPU4PySCF (v1.8/1.9)、Linus (2026-12)、xTB GPU | Egret-1与FairChem代码 (MIT)；UMA权重为门控FAIR Chemistry License v1（允许商用但含地区与合规限制）；OMol25数据CC BY 4.0；MACE/AIMNet2/GPU4PySCF均为活跃开源项目 | OMol25（超1亿个ωB97M-V/def2-TZVPD结构，含带电与金属配合物）推动UMA与MACE-OMOL成为小分子构象应变与ML/MM主力；TurboMACE单卡将MACE推至1,972万原子；GPU4PySCF与Rust DFT引擎Linus大幅压缩量子化学耗时 |
| 分子动力学与自由能计算 | GROMACS (2026.0–2026.4)、OpenMM (8.3/8.4 + openmm-ml)、OpenFE (v1.7–v1.11 + Kartograf v2.0 + alchemiscale)、OpenFF (Sage 2.3.0 / Rosemary 3.0.0-rc1 / BespokeFit / Presto)、AmberTools (24.8/25)；商用/国内：FEP+、Uni-FEP | OpenFE/Kartograf/gufe/alchemiscale (MIT)；GROMACS/OpenMM/OpenFF/AmberTools均为开源学术与产业主力；FEP+/Uni-FEP为商业许可 | GROMACS 2026原生内置AMBER14SB/19SB与OPC/OPC3，提供含连接原子与静电嵌入的NNPot接口；OpenFF Sage 2.3启用AshGC神经网络电荷，Rosemary 3.0统一蛋白与小分子力场；OpenFE经15家药企联合评测进入生产期 |
| 构象系综、ADMET与编排平台 | 构象系综：BioEmu (Science 2025-07) / BioEmu-2 (2026-10)；ADMET：Chemprop v2 (2.2.1)、OpenADMET、Rowan；编排与云底座：NVIDIA BioNeMo (NIM/Recipes)、Nextflow、Flyte、Modal、Tamarind Bio、Bohrium/Hermite | BioEmu-2 (MIT，开放权重)；BioNeMo Framework开源而NIM需企业许可；Rowan/Tamarind/Bohrium/Hermite为商业云平台或SaaS | BioEmu将蛋白平衡态系综采样提速约10万倍，BioEmu-2迈向全原子；Chemprop v2仍是药企多任务ADMET基石；BioNeMo NIM、Modal与国内Bohrium/Hermite支撑异构GPU调度与科研Agent集成 |
| 底层编译与算子加速层 | PyTorch 2.x (至2.13–2.16，torch.compile/Inductor/Triton)、NVIDIA cuEquivariance (v0.8–v0.14+，CUDA 12/13)、OpenEquivariance、FlashPairformer (2026-12)、JAX/XLA (至0.11.0，StableHLO，Tokamax) | PyTorch/JAX/cuEquivariance均属开放加速基础设施，深度绑定CUDA 12/13与ROCm生态 | cuEquivariance成为MACE与AF3类Triangle算子的事实硬件加速层，已适配Hopper、Blackwell（SM100f/SM120f）及Vera Rubin；PyTorch已废弃TorchScript并全面转向 `torch.compile` |

### 1.2 绕不开的新兴开源主力与2025–2026年退居边缘的工具

在经典主线之外，2025–2026年欧美及国内一线药企、Biotech与头部课题组在生产流程中高频依赖五类新兴工具：
1. **平衡态构象系综生成器**：微软研究院的 BioEmu（Science 2025年7月，31M参数，训练融合16.1万AFDB结构、216毫秒MD轨迹与1.9万条实验折叠自由能，折叠自由能MAE 0.76 kcal/mol）以及2026年10月MIT开源的全原子版本 BioEmu-2（辅以ICLR 2026的 BioMD）正被用于快速暴露隐匿口袋（cryptic pockets）与变构状态，以弥补静态共折叠模型的构象塌缩缺陷。
2. **超快无MSA与轻量化共折叠模型**：Biohub的 ESMFold2 / ESMFold2-fast 与苹果2026年12月推出的 SimpleFold2（3B参数，显存仅为AF3类架构的0.3倍，1,700残基复合物提速10倍，单张H100可在42秒内完成4,960 token复合物推理）正承担大规模初筛分流任务。
3. **新一代神经网络电荷与定制力场栈**：OpenFF Sage 2.3.0引入的 AshGC / NAGL 神经网络电荷模型可在秒级给出构象无关的AM1-BCC级局部电荷（强生、Astex等药企公开反馈其显著打通了大规模混合溶剂MD与FEP瓶颈），配合2026年基于MLIP参考数据全价键定制的 Presto 流程与 Egret-1 / OMol25-UMA，大幅缩短了力场定制周期。
4. **多任务ADMET与物理化学工作流**：Chemprop v2（JCIM 2025年12月；默沙东团队在OpenADMET-ExpansionRx盲测中凭借40终点多任务Chemprop v2.2.1获总榜第二）、OpenADMET / Polaris 盲测生态与 Rowan（提供macropKa、pH感知 $\log D_{7.4}$、互变异构体自由能排序及保守水合位点识别）已成为成药性评估标配。
5. **容器化算力编排与国内全栈生态**：欧美一线团队高度依赖 NVIDIA BioNeMo NIM（已打包Boltz-2 1.10与OpenFold3 1.7生产容器）、Nextflow / Flyte / Modal 与 Tamarind Bio；中国一线药企与Biotech除本地化部署Protenix、Boltz-2外，广泛采用深势科技 Bohrium + Hermite®（集成Uni-Dock/Uni-FEP/Uni-QSAR）+ DeepModeling（DeePMD-kit/DPA-3）、百度 HelixFold3 / HelixDesign-Antibody 以及晶泰科技、英矽智能等产业级平台。

与此同时，一批曾经备受追捧的工具在2025–2026年已明显边缘化：
- **DiffDock 及早期深度学习对接模型（EquiBind、TANKBind、DeepDock）**：在PoseBusters、PoseX（ICLR 2026）以及覆盖15个LIT-PCBA靶点57.8万配对的系统虚拟筛选评测中，DiffDock单构象早期富集极低（中位EF1%仅0.84–1.17，显著逊于AutoDock-GNINA的2.03，预印本版为2.14），且物理有效率偏低，已被全原子共折叠模型与新一代流匹配/口袋感知对接工具（Matcha、SurfDock、Shoal）替代。
- **AutoDockTools（MGLTools）** 已被Meeko取代；**OpenBabel** 因长期存在键级与立体化学静默错误及2025–2026年集中爆发的24项以上安全CVE漏洞（直至2026年5月v3.2.0才集中修复），已被Meeko v0.6+彻底剔除依赖，仅在GNINA默认编译链和遗留脚本中被动保留；**GROMACS的OpenCL后端与TNG轨迹格式** 已正式弃用（全面转向CUDA/SYCL/HIP与H5MD）；**MDAnalysis中的MMTF格式** 已被禁用；旧仓库 `isayevlab/AIMNet2` 亦于2026年4月归档只读并迁移至 `aimnetcentral`。

### 1.3 产业界真实串联工作流与跨环节接缝

一线药企与Biotech在真实管线中已普遍摒弃“单一模型端到端拍板”，转而构建“高通量分级筛选 + 多工具正交物理验证 + 湿实验主动学习闭环”的双轨工作流。由于两条生产主线均横跨五至八个异构引擎，分子实体需在SMILES、SDF、PDBQT、mmCIF、ASE Atoms、OpenMM/GROMACS拓扑与JSON置信度汇总之间反复转换，这些跨环节接缝（Cross-Stage Seams）正是静默完整性缺陷最易潜伏和级联放大的薄弱节点。

- **小分子发现主线（Workflow 1）**：无共晶结构靶点先用OpenFold3/Boltz-2预测复合物，辅以BioEmu/BioEmu-2采样构象系综识别隐匿口袋；超大规模初筛经RDKit + Dimorphite-DL或Rowan确定生理pH质子化与互变异构体，再经Meeko生成PDBQT输入Uni-Dock或AutoDock-GPU，对Top候选以GNINA 1.3或混合流水线Boltzina（Vina快速采样接Boltz-2亲和力头，相比完整Boltz-2提速7.3–11.8倍）重打分；Hit-to-Lead阶段对候选物（通常限≤50–56重原子）采用Boltz-2开启 `--use_potentials` 与多种子聚类预测共折叠姿态与相对排序，经PoseBusters剔除几何畸变构象，并进入≥100 ns显式溶剂MD（GROMACS 2026或OpenMM 8.x，剔除20–40 ns内漂离口袋的幻觉姿态）；最终对同系物系列以OpenFF Sage 2.3/Rosemary结合OpenFE（RBFE/SepTop）或商业FEP+、Uni-FEP计算相对结合自由能，对关键配体应变与扭转势以UMA/MACE-OMOL/Egret-1或GPU4PySCF复核，并同步运行Chemprop v2与Rowan ADME过滤器。
- **生物大分子与从头结合体设计主线（Workflow 2）**：并行运行BoltzGen、RFdiffusion3、BindCraft与PXDesign构建结构多样的候选池，通过LigandMPNN/ProteinMPNN（或生成器内置反折叠模块）完成序列设计，随后送入与生成器独立的正交共折叠引擎（Protenix-v1/v2、OpenDDE、Chai-1或ColabFold）重折叠，结合接口指标ipSAE、核心堆积与可开发性过滤，筛选15–100条序列进入酵母展示或SPR湿实验验证，并将测定数据回流微调。

---

## 二、现代AIDD全栈中的静默计算完整性缺陷全景实证

### 2.1 底层编译器、算子与硬件迁移层

- **torch.compile / Inductor / Triton**：2026年AlignGuard（arXiv:2604.08720）基于116例真实案例对PyTorch官方Issue进行系统审计，指出过去一年PyTorch高优先级缺陷中 **19.2%** 为不抛异常、不发警告的 `torch.compile` 静默正确性Bug，几乎与程序崩溃（19.57%）并驾齐驱。对于分子图神经网络（MACE、UMA、Chemprop）不可或缺的变长归约算子（`scatter_add_`、`scatter_reduce`、`index_add_`）：
  - `pytorch/pytorch#178871`（标注 `module: correctness (silent)` 及 `high priority`）证实，当Inductor将标量广播（如 `x + bias`）与 `scatter_reduce("sum")` 融合且元素数 $N$ 非2的幂时，编译内核会静默叠加精确等于 `(next_power_of_2(N) - N) * scalar` 的幽灵偏差；
  - `pytorch/pytorch#111133` 揭示对转置视图执行原位 `index_add_` 时，Inductor强行按连续步长写回导致张量元素静默错位；
  - `#183986`、`#171493`（`index_add` 错误融合与重排）及 `#172184`（静默绕过CUDA/CPU设备不匹配校验）。
- **定制生物分子核函数、FlashAttention、CUDA Graph与序列补齐切换**：
  - DeepSpeed EvoformerAttention（`deepspeedai/DeepSpeed#5052`、`aqlaboratory/openfold#532`）：A100/H100上BF16+bias存在 **30%–50%** 非确定性失败率（`db eps: 0.109375`）；按默认 `K <= 64` 编译却输入128维头时前向静默算错后半通道；`--precision half --use_deepspeed_evoformer_attention` 超过约256残基发生静默结构崩塌；`#9253` 硬编码 `MASK=False` 导致上三角未掩码。
  - FlashAttention与几何注意力反向传播：`Megatron-DeepSpeed#274` 提示FlashAttention相比标准注意力产生更大数值误差；AMD ROCm 2026年对AF3类共折叠（OpenFold3/Boltz/Protenix）几何注意力内核剖析点明，反向传播中 `dQ` 因浮点原子归约存在非确定性。
  - NVIDIA cuEquivariance：原生高速路径仅在特定配对宽度（128/256/384/512）、键长（8的倍数且>64）及特定硬件（Hopper/Blackwell/Vera Rubin）下激活，补齐至32/64倍数或CUDA 12/13轮子差异会触发不同实现路径；旧版行步长 $\ge 2^{21}$ 时出现32位地址溢出，CUDA库加载失败曾静默回退至naive实现，与 `torch.compile` 结合曾出现meta核步长不匹配（`NVIDIA/cuEquivariance#223`）。
- **量子化学GPU引擎 GPU4PySCF**：`pyscf/gpu4pyscf#893`（v1.8.1非阻塞CuPy流运行DF-RKS无异常返回 **+59,816 Ha** 错误）；`#1065`（`GDFTgrid_weight_derivative_kernel` 大批量格点32位索引溢出）；`#1007`（浮点原子累加非确定性）；`#1077`（cuEST分数占据RKS初猜双倍密度计算XC）；`#1074`（红外频率错用ECP折减核电荷查表原子质量）；CUDA 13编译器对ECP核函数错误优化。
- **JAX/XLA与跨架构硬件迁移**：Pazienza（arXiv:2611.34462，2026年11月，与 `google-deepmind/alphafold3#772` 互证）将AF3在TPU v5e/v6e、H100/A100/L4及CPU间迁移，无任意一对平台位一致；尽管配体中位RMSD仅偏 `0.0165 Å`、置信度中位差仅 `0.000321–0.000648`，但因Top-1与Top-2得分margin中位仅 `0.0012`，在 **12.0%–30.0%** 预测中引发 **Top-1候选翻转**，五种子整套基准成功率波动最高达 **6.7个百分点**（95% CI: 1.7–13.3 pp）；仅在主干升至FP32且同时禁用TF32/低精度近似时才在几乎全部预测上达成一致。此外，`jax-ml/jax#39486`（消费级Blackwell `sm_120` 静默异常）、XLA Triton GEMM大token故障（需 `--xla_gpu_enable_triton_gemm=false`）、JAX变长不释放显存（`alphafold3#165`）与持久化缓存静默失效（`alphafold3#468`）。

### 2.2 数值精度与动力学稳定性层

- **共折叠低精度与量化**：
  - `jwohlwend/boltz#662` / `#653`：Boltz-2.2.1在 `boltz2.py` 硬编码三处 `torch.autocast("cuda", enabled=False)`，CPU运行时沦为空操作，扩散与亲和力静默落入BF16，产出严重碰撞结构（PDB 6TE1）；显式恢复CPU FP32同时将单次耗时从 **12小时缩短至45分钟（提速16×）**。
  - Ma & Cao（bioRxiv 2026.12.19.775417，“Median-safe is not sample-safe”）：在Boltz-2与Protenix的FP8/NVFP4量化审计中，7个二聚体中6个保持在BF16的 `<=1.3 Å` 使总体中位数看似无损，但尾部靶标发生灾难性链间塌缩——如 `9P6J` 在NVFP4下偏移 `+13.1/+17.7/+16.6 Å`，界面接触保留率由BF16的 **90%暴跌至0%**；`25YD` 仅量化trunk为 `3.11 Å`（0/20失败），而BF16 trunk + NVFP4 diffusion却达 `10.25 Å`（14/20失败），全NVFP4达 `10.47 Å`（18/20失败）；pLDDT假通过率 `3.4%–9.4%`（留出集 `10.3%`）。
- **MLIP能量守恒与低精度动力学边界**：
  - Bigi/Langer/Ceriotti（“The dark side of the forces”）与eSEN证明非守恒直接力破坏能量守恒并劣化声子/热导率/MD热稳定（UMA因此两阶段训练：先BF16直接力、后FP32微调自动微分保守力）；
  - JCTC 2026揭示通用MLIP（如MACE-MP-0b）存在系统性软化偏置；
  - Benoit（arXiv:2510.23621）对MACE-OFF24逐模块剖析：默认FP32+cuEq，仅线性层降至BF16/FP16且FP32累加可提速约4倍，训练须FP32；
  - 部分MLIP即便在FP32下于NVE仍观测到能量漂移（arXiv:2503.01431；JCTC 2026）；TurboMACE（arXiv:2612.15932）将单精度力误差相对FP64界定在 `4.5e-6`–`8.3e-6 eV/Å`。
- **经典MD与量子化学混合精度**：
  - OpenMM官方验证：单精度NVE长期漂移率高达 **3.98 kJ/mol/ns**，混合精度骤降至 **0.217 kJ/mol/ns（相差18.3倍）**；
  - GROMACS LINCS被设计为“永不崩溃”，无法满足约束时仅打旋转角警告继续输出非物理构象；
  - xTB GPU自适应FP32/FP64精度阶梯（ChemRxiv 15012813）：取消终态FP64验收（`gpuAcceptDensity()`）使C240能量偏差从 `1.9e-10 Eh` 暴增2,500倍至 `4.7e-7 Eh`；
  - Linus（2026-12，Rust GPU DFT）：在工作站GPU上用整数模拟55位尾数双精度，21个def2-TZVP测试误差 `<=4e-12 Eh`，较GPU4PySCF 1.9提速 `1.8–4.7×`。

### 2.3 分子表征、拓扑与立体化学层

- **SMILES / SDF / PDBQT 跨库互转**：
  - `rdkit/rdkit#8992`（2025-12）：`<2025.09.3` 的 `ComputeCanonicalTransform` 可返回行列式 `-1.0` 反射矩阵，静默翻转整个3D分子手性；
  - Heidenreich（2026）七工具链SMILES差分模糊测试：即使 `RDKit 2026.9.3` 仍静默翻转带环闭合的三配位孤对电子手性中心（`[S@@+]`, `[N@@]`），且静默忽略CXSMILES `Sg:` 块；`openbabel-wheel 3.1.1.23` 将 `[C+0]`、`[N+0]` 静默解析为 `+1`、`[C-0]` 为 `-1`；
  - 过渡金属配合物（tmQMg）：将RDKit配位键 `->/<-` 简单换单键导致 **36.5%分子式分歧** 与 **67.7% InChI分歧**；
  - PDBQT无键级与完整形式电荷，不借原始准备模板还原会导致芳香环退化为单键污染ProLIF；GAFF2自动原子类型偶发 `nz/n3 -> n4` 静默错配（arXiv:2606.12916）。
- **全原子共折叠的手性、轴手性与修饰残基**：
  - Wang等（bioRxiv 2026.12.14.773885，“All-atom biomolecular foundation models learn biological handedness, not 3D chirality”）：Boltz-2默认字典构象将 **8/9阻转异构体** 存为相反对映体；OpenFold3将 **88% Temporal-140对映体对** 塌缩至 `0.09 Å` 以内（2026年子集准确率跌至33%）；RF3在Temporal-64立体化学保持率骤降至25%、联合有效率16%（2026年12例中0例有效，ipTM在39%偏好distomer）；Boltz-2开启 `--use_potentials` 虽阻断D-to-L翻转，但将 **36%内部D-残基**（MDM2达90%–100%，D-VEGF PDB 7LL8达71%）锁入拉氏图禁区钳，全D-单域蛋白镜像RMSD中位崩塌至 `11.3 Å`（Protenix-v1开启TFG将翻转降至0/353且禁区钳仅3.8%）；即使Stage-1矫正，Boltz-2 Stage-2无引导重扩散仍会洗白手性；
  - `jwohlwend/boltz#518` / `#704`：修饰聚合物残基（SGB/OMH/OGL/D-Val）残基级token化导致CCD主链 **2.94 Å物理断链**、单键扭成1.32 Å，却给出 **confidence 0.86 / pTM 0.94 / ipTM 0.92**；`constraints: bond` 软梯度在20步常未成键（1.91–1.93 Å），50步过冲至 `0.70–0.82 Å` 重叠；`boltz#689` SMILES共价键原子名连错。
- **MLIP净电荷0陷阱、质子化漂移、大环胶水与金属配位**：
  - `facebookresearch/fairchem#1388`：`atoms.info` 缺省 `charge` 静默回退 `0`，`ase.io.read` 读取 `.aselmdb` 不恢复 `charge/spin`；MACE-OFF23/24仅训练电中性；MACE-OMOL存在 `charge`/`total_charge` 键名不统一及LAMMPS多图维度崩溃（`ACEsuit/mace#1870`, `openmm-ml#106`）；
  - Rowan（2026-06）：12种可电离药物直接用RDKit中性logP充当 $\log D_{7.4}$ 导致负 $R^2$；
  - Meeko大环胶水伪原子 `CGn/Gn` 未排除出Vina 1.2.3 / Uni-Dock 1.1.0未结合态打分，产生 **-108 至 -400 kcal/mol** 荒谬分数（`Meeko#70`, `Uni-Dock#102`），导致25万库虚拟筛选Top-100交集归零；Vina胶水默认20 Å截断导致大环永久断开（`Meeko#67`, `AutoDock-Vina#455`），桥环残留 `CG0/G0`（`Meeko#397`）；
  - Boltz-2亲和力头忽略金属配位、桥接水与多聚辅因子；OpenFE仅支持非键合离子且不支持含铁蛋白与共价转化。

### 2.4 管线编排、索引、并发竞态与打分陷阱层

- **残基编号与Token掩码错位**：`bytedance/Protenix#376`（CIFWriter给非聚合物写整数 `label_seq_id`、糖链硬编码non-polymer）；`alphafold3#74/#373`（缺失残基/非1起始偏移）；BoltzGen必须用 `label_seq_id` 而非 `auth_seq_id`；`DunbrackLab/IPSAE#28`（AF3/Boltz-1将修饰残基展平为多原子token而Boltz-2为单token，致链掩码与PAE错位）；BioPython `MMCIFIO` 回写Boltz-2 CIF缺 `entity.id`；`chiral-data/collab-workflows#172`。
- **B-factor量纲、静默OOM跳过、批处理RNG漂移与双阶段构象脱节**：pLDDT `0–100` vs `0–1` 混用（`boltz#170/#240`）；`boltz#167/#620` 单条OOM打印WARNING返回exit 0；`softnanolab/boileroom#133` 静默复用陈旧MSA；`jwohlwend/boltz#740` 多YAML批量 `--seed 0` 共享递进RNG状态致除首条外全与单文件运行不一致；Rowan（2026-11，600复合物）揭露 **Boltz-2双阶段构象脱节**——**13%–14%** 复合物在Stage-1与Stage-2间配体位移 `>5 Å`（无MSA中位漂移 `4.1–4.6 Å`、接触保留率20%–21%，PDB 9X56配体偏 `11.78 Å` 致IC50跳变 `3.83×`、结合概率波动 `17.7 pp`）。
- **并发与缓冲区溢出**：Vina `--cpu` 决定随机分配方式；`Uni-Dock#102` `30×30×30 Å` 盒（`81³=531,441` 格点）静默溢出 `MAX_NUM_OF_GRID_POINT=512,000`；Ramon等（mAbs 2026）发现Protenix-v2同种子存在ipTM运行间波动，开PyTorch确定性模式消除（代价+20%时间）。
- **打分与置信度陷阱**：ipTM仅测几何自洽非结合特异性（mAbs 2026；BIB 2026九模型200 Ab-Ag基准；11,000+纳米抗体交叉测试）；Boltz-2亲和力“向中心回归”（350靶点中75个压在 `-5` 至 `-8 kcal/mol`，Rowan 2026-03 / arXiv:2603.05532）；Rowan（2026-11）口袋堵死/掏空反事实测试中 **64%–75%** 高置信（pLDDT > 80）突变体预测仍将配体强留在野生型记忆构象。

### 2.5 物理模拟、自由能评估与公共基准数据卫生层

- **MD与跨引擎不等价**：GROMACS `-tunepme` 随并发负载改变 `rcoulomb` 与PME网格；GROMACS 2025.4核选择启发式退化（865 → 600 ns/day）；Miletić等（JCTC 2026）发现未修改ParmEd静默塌缩AMBER ff19SB残基特异性CMAP、LEaP非正常二面角原子重排与 `fudgeQQ` 差异；PLUMED 2.9/2.10多起静默物理错算（`ENERGY+hrex`, `EEFSOLV`, `PIV`, `UPPER_WALLS`）。
- **轨迹后处理**：未做PBC `make_whole/unwrap` 直接算RMSD/占据率产生虚假解离；MDAnalysis `NoJump` NPT第2帧漏检（PR #4258）、读取GROMACS TPR单位未转换（PR #5374, 2026）、未知质量静默赋值 `0.0`。
- **自由能微扰**：Baumann等（JCIM 2026，15家药企、>1,700配体、58公开+37私有盲测）：公开集wRMSE `1.73 kcal/mol`，私有项目wRMSE `2.44 kcal/mol`；定位出Kartograf静默生成键断裂映射Bug（催生Kartograf v2.0）；Lomap未设 `threed=True, max3d=1.0` 强行重叠立体异构体（`openfe#1202`）；Felis ABFE（arXiv:2603.22274）移除特定结晶水使Kendall's $\tau$ 由 `-0.05` 跃升至 `0.714`。
- **公共基准数据卫生**：
  - **PDBbind v2020/2024**：893个共价结合物、16.3%（3,175/19,443）SDF无法RDKit解析、1,000倍 $K_D$ 单位错录、~49% CASF核心集泄漏（HiQBind 2025; LP-PDBBind 2026）；
  - **LIT-PCBA**：2,491跨划分重复非活性体、单划分内2,945+789重复、ALDH1含323对跨划分高相似活性体（SieveStack arXiv:2507.21404; MolSCISSOR bioRxiv 2026-11）；
  - **FEP+4 / OpenFE / BindingDB / Polaris**：“靶标镜像”泄漏（ChEMBL 36在20%低序列一致性下仍有>6,000对结合谱高度相关靶标，纯配体基线在FEP+4达 $r=0.66$、OpenFE达 $r=0.36$）；BindingDB论文级泄漏（arXiv:2609.34001）；
  - **CycPeptMPDB**（注：CycPept4D未见公开勘误）：低检出限统一硬编码 `-10.0`、混杂多测定法、119条记录存在同分子式结构错误（bioRxiv 2026-12）；
  - **TorsionDrive / QCArchive**：QM优化静默质子转移/断键仍沿用原SMILES标签；
  - **PoseBusters / Runs N' Poses / FoldBench**：PoseBusters用于RNA晶体产生18.0%碰撞误判（Omic Inc. bioRxiv 2026-11）；Runs N' Poses (2021-09-30) 与FoldBench (2023-01-13) 截断日期早于Boltz-2 (2023-06-01) 及OpenBind-0/Protenix (2025-06-30)；FoldBench含17.2% DockQ失败但高lDDT样本。

---

## 三、现有质检工具与评测基准的能力边界和结构性盲区

### 3.1 主流质检与评测体系脉络
PoseBusters (v0.6.5)、PoseBench (v1.1)、Runs N' Poses (NSMB 2026)、FoldBench (Nat. Commun. 2025/26)、PoseX (ICLR 2026)、OpenBind-0 (2026-08)、Polaris/OpenADMET、CAMEO、CASP16/17 (2026-12)、OpenFE工业联合基准 (JCIM 2026)。

### 3.2 “通过PoseBusters检查却仍存在严重失真”的六类穿透机制
1. 无参考配体模式（`dock`/`mol`）完全跳过 `check_identity` 相对输入SMILES手性身份比对；
2. 轴手性（阻转异构）与D-型多肽拉氏图禁区系统漏检（Wang等 2026-12）；
3. Boltz-2双阶段解耦导致“Stage-1过PoseBusters、Stage-2亲和力洗白”（Wang等 2026-12 + Rowan 2026-11）；
4. 无键级PDB输入的“21/22高分穿透”与 `check_identity` 标准InChI主动电荷中和、忽略pH质子化/互变异构；
5. 非蛋白靶标（RNA 18.0%误判）与多链组装体全局塌缩盲区（17.2%高lDDT但DockQ失败）；
6. 对元数据错位、并发/跨硬件不可复现与筛选排序崩塌天然失明。

---

## 四、“计算完整性 × 系统效能”统一视角下的文献脉络与NCS定位建议

### 4.1 三大割裂阵营
1. **AIDD底层算子与系统加速**：Shuai等（Anthropic/Biohub, bioRxiv 2026-12 v2, 36模型 Exact 1.6× / Big 3.4× / Fast 4.1× + FlashPairformer）、NVIDIA cuEquivariance、TurboMACE（arXiv:2612.15932, 可选Lean校验, 1,972万原子）、Linus（2026-12）、xTB自适应FP32/FP64阶梯、TensorMD (SC'25)、MIRAP (2026-12)。盲区：多局限于单模型前向，Fast/Big验收基于中位数/汇总均值，无法防范尾部塌缩与跨阶段洗白。
2. **AIDD数值稳定性、构象有效性与可复现性审计**：Pazienza (arXiv:2611.34462)、Ma & Cao (bioRxiv 2026-12)、Wang等 (bioRxiv 2026-12)、Blitz (arXiv:2610.23703)、Benoit (arXiv:2510.23621)、OMat24 (Nat. Comput. Sci. 2026)、Miletić等 (JCTC 2026)、Baumann等 (JCIM 2026)。盲区：事后诊断或单点补丁，未抽象为跨异构工具链的统一运行时契约与认证加速基础设施。
3. **CS编译器静默Bug检测与形式化等价验证**：AlignGuard (arXiv:2604.08720)、nnTrace、Ma等 (2025 XLA SDC)、Hong等 (SANER'24)、PEQC-MLIR (PACT 2026)、Trivet (arXiv:2609.19583)、ProofWright、cuFuzz (OOPSLA 2026)、Triton-Sanitizer (ASPLOS 2026)。盲区：缺乏分子物理与化学语义不变量意识。

### 4.2 理论与方法论抽象：$(\epsilon, \Phi)$-认证优化等价
定义五类正交领域不变量契约 $\Phi = (\Phi_{\text{chem}}, \Phi_{\text{phys}}, \Phi_{\text{num}}, \Phi_{\text{meta}}, \Phi_{\text{det}})$ 与 $(\epsilon, \Phi)$-认证优化等价：
$$\mathcal{T}_{\text{opt}} \equiv_{\epsilon, \Phi} \mathcal{T}_{\text{ref}} \iff \forall x \in \mathcal{D}(\Phi_{\text{in}}):\; \Phi_{\text{out}}(\mathcal{T}_{\text{opt}}(x)) = \mathrm{True} \;\land\; d_{\text{task}}(\mathcal{T}_{\text{opt}}(x), \mathcal{T}_{\text{ref}}(x)) \le \epsilon(x)$$
配合三级认证执行引擎（Tier-0 位一致融合核与CUDA Graph、Tier-1 有界漂移混合精度/精度阶梯、Tier-2 契约守卫激进低精度 + 轻量运行时探针驱动尾部单样本回退）。

### 4.3 NCS审稿标准与四条垂直切片
- **文体**：Article（方法论范式 + 轻量级开源运行时库 + 容器化一键复现清单 / Code Ocean胶囊）。
- **四条垂直切片**：(1) 全原子共折叠与亲和力（Boltz-2 + OpenFold3 + Protenix + Chai-1）；(2) 化学准备与高通量对接（RDKit + Meeko + Uni-Dock / Vina / GNINA）；(3) MLIP与量子化学（MACE + FairChem UMA + GPU4PySCF）；(4) 显式溶剂MD与自由能微扰（GROMACS 2026 + OpenMM 8.x + OpenFE / OpenFF）。

---

## 五、2026年底主流与新兴AIDD工具链及质检评测体系社区口碑评分摘要

| 工具 / 评测体系 | 所属类别 | 综合评分 (/10) | 核心特征与主要扣分项 |
|---|---|---:|---|
| RDKit (2026.03–09) | 化学预处理 | 9.4 | BSD-3全行业基石；旧版反射变换与孤对电子手性边界Bug |
| GROMACS (2026.x) | 物理MD | 9.3 | 异构GPU极致效能；`-tunepme` 并发漂移与LINCS静默畸变 |
| OpenMM 8.x | 物理MD与ML/MM | 9.2 | Python最灵活底座；单精度18.3× NVE高漂移 |
| Runs N' Poses (NSMB 2026) | 质检评测基准 | 9.2 | 2,600后截断体系+PLINDER分层；截断期早于2025/26新权重 |
| LigandMPNN / ProteinMPNN | 反折叠设计 | 9.1 | 蛋白设计标配；固定骨架与外侧链精度下滑 |
| CASP16 / CASP17 (+ CAMEO) | 盲测评测 | 9.1 | 最严苛前瞻盲测；未纳入系统确定性与执行完整性 |
| FoldBench | 质检评测基准 | 9.0 | 1,522低同源组装体；截断期滞后且未覆盖系统确定性/尾部量化 |
| Polaris / OpenADMET | 盲测平台 | 9.0 | 直击assay漂移；未触及底层硬件与编译器完整性 |
| OpenFE工业联合基准 | 自由能评测 | 8.9 | 15家药企超1,700配体；私有集不可外部重跑 |
| OpenFold3 (+ OpenBind-0) | 全原子共折叠 | 8.8 | Apache 2.0透明基座；专利手性对映体88%塌缩风险 |
| PyTorch 2.x (torch.compile) | 底层编译 | 8.7 | 第一框架底座；19.2%高优缺陷为静默错算 |
| PoseBusters (v0.6.5/0.7.0) | 构象质检 | 8.7 | 轻量BSD-3；无`-l`跳过手性身份、漏轴手性/D-残基、电荷中和、RNA误判 |
| Boltz-2 (boltz-community) | 共折叠与亲和力 | 8.6 | 唯一开源双亲和力头；修饰残基断链高分、CPU BF16、双阶段脱节 |
| MACE (+ TurboMACE) | 机器学习原子间势 | 8.6 | 高精度多体等变标杆；OFF仅中性、接口键名不统一 |
| OpenFE (v1.11) | 自由能微扰 | 8.5 | MIT旗舰；私有集wRMSE 2.44 kcal/mol、依赖映射与准备 |
| OpenFF (Sage 2.3/Rosemary) | 分子力场 | 8.5 | AshGC神经网络电荷；Rosemary早期酰胺密度待完善 |
| AutoDock Vina (1.2.7) | 分子对接 | 8.5 | 最稳健经典基线；大环20 Å截断与 `--cpu` 随机耦合 |
| Meeko (v0.7–0.9) | 对接预处理 | 8.5 | 移除OpenBabel；大环/桥环 `CGn/Gn` 伪原子交互风险 |
| Chemprop v2 (2.2.1) | ADMET预测 | 8.5 | 工业多任务ADMET首选；受assay漂移与构象缺失制约 |
| NVIDIA cuEquivariance | 底层算子加速 | 8.5 | MACE/Triangle硬件加速标杆；与PyTorch/compile耦合紧密 |
| GNINA 1.3 | 深度对接重打分 | 8.4 | LIT-PCBA稳健3D-CNN；OpenBabel GPL合规与Blackwell编译成本 |
| RFdiffusion3 / Foundry | 从头设计 | 8.4 | BSD-3全原子提速10×；14原子残基表征与复杂位点命中率温和 |
| AmberTools (24.8/25) | 力场与准备 | 8.4 | 庞大存量生态；AM1-BCC构象波动与ParmEd CMAP陷阱 |
| BoltzGen | 从头结合体设计 | 8.3 | MIT零样本纳摩尔命中；需正交重折叠与可开发性过滤 |
| FairChem UMA (+ OMol25) | 通用原子间势 | 8.3 | OMol25数据标杆；门控许可含地区限制、环境冲突 |
| JAX / XLA | 底层编译 | 8.3 | AF3核心引擎；变长显存回收与Blackwell/缓存维护门槛高 |
| Protenix (v1/v2) | 全原子共折叠 | 8.2 | v1完整Apache 2.0、v2精度顶尖但闭源；CIFWriter与非确定性 |
| BindCraft (v1/v2) | 结合体设计 | 8.2 | 高湿实验命中率；商用依赖PyRosetta壁垒 |
| NVIDIA BioNeMo | 企业编排底座 | 8.2 | 生产级容器加速；强绑定企业许可与大显存 |
| Uni-Dock (v1.1/1.2) | GPU超大规模对接 | 8.1 | Apache 2.0高吞吐；512k格点溢出、大环胶水与OpenMP竞态 |
| GPU4PySCF (v1.9) | GPU量子化学 | 8.1 | 高通量DFT加速；非阻塞流错算、32位溢出、非确定性 |
| Chai-1 | 全原子共折叠 | 8.0 | Apache 2.0单序列/约束突出；官方转向闭源Chai-2/3 |
| OpenDDE | 全原子共折叠 | 8.0 | 2026开源黑马Ab-Ag超AF3；长尾模态生产验证积累中 |
| AIMNet2 | 神经原子间势 | 7.9 | 带电有机/主族扎实；仓库迁移与早期封装摩擦 |
| BioEmu / BioEmu-2 | 构象系综 | 7.9 | 10万倍系综采样、v2全原子MIT；隐匿口袋覆盖与长序列耗时 |
| AlphaFold 3 | 全原子共折叠 | 7.6 | 科学标杆；权重非商用、跨平台12%–30% Top-1翻转 |
| Chai-2 / Chai-3 | 闭源抗体生成 | 7.5 | 药企重金采购；完全黑盒不可审计 |
| OpenBabel (3.2.0) | 遗留格式转换 | 6.4 | 历史键级/电荷/手性静默错与24+ CVE、GPL许可 |
| DiffDock | 遗留基线 | 4.8 | 物理有效率与富集大幅落后，已退出一线生产 |
