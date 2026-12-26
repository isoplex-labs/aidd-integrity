我想围绕“在现代 AI 药物研发（AIDD）工具链中统一计算完整性与系统效能”开展一项面向 *Nature Computational Science* 级别的研究工作。请你帮我做一次覆盖截至 2026 年底学术界与产业界真实前沿的深度调研，不需要拘泥于固定模板，重点把下面几个方面的一手信息、代表性论文、GitHub 实证案例、产业界痛点与文献脉络挖深、查实（尽量给出具体出处、版本号、论文或 Issue 线索，不确定处请直接说明）：

### 1. 截至 2026 年底，学术界与制药产业界真正在生产管线中使用的主流 AIDD 工具链版图
我们希望覆盖当下真正处于一线主力地位、而非已经过时的工具链。目前我们已纳入视野的几条主线包括：
- 全原子生物分子共折叠与亲和力预测：Boltz-2、Chai-1（及闭源 Chai-2 现状）、Protenix、OpenFold3、AlphaFold 3（开源代码与非商用权重边界）；
- De novo 蛋白/多肽/结合体生成设计：BoltzGen、RFdiffusion3（RosettaCommons Foundry）、BindCraft、LigandMPNN / ProteinMPNN；
- 分子对接与配体化学预处理：Uni-Dock、AutoDock Vina、GNINA、RDKit、Meeko、OpenBabel；
- 机器学习原子间势（MLIP）与量子化学（QM）：MACE-MP / MACE-OFF、FairChem UMA、AIMNet2、GPU4PySCF / PySCF；
- 分子动力学（MD）与自由能计算：GROMACS（2025/2026）、OpenMM 8.x、OpenFE（RBFE）、AmberTools / OpenFF；
- 底层编译与加速基础设施：PyTorch 2.x（`torch.compile` / Inductor / Triton）、NVIDIA cuEquivariance / BioNeMo、JAX/XLA。

我想了解：截至 2026 年底，欧美及国内一线药企、Biotech 与头部计算生物学课题组在实际药物发现流程里，还有哪些绕不开的新兴主流开源模型、力场、构象系综模型（如 BioEmu 等）、ADMET/自由能或编排工具被高频使用？哪些曾经很火的工具在 2025–2026 年已经退居边缘？不同环节之间的真实串联方式（产业界工作流）是怎样的？

### 2. 现代 AIDD 全栈中的“静默计算完整性缺陷（Silent Integrity Failures）”全景线索
我们最关注的是那些**进程正常退出（exit code 0）、不抛出异常、甚至能骗过肉眼检查或常规打分，却在底层悄悄污染计算结果或颠倒研发决策**的隐性错误。希望能系统搜集社区（论文、GitHub Issues/PRs、开放基准复盘、产业界工程师博客如 OpenFF / Polaris / Pat Walters / Rowan 等）中已知、高频或易被忽视的真实案例与根因，重点关注五个层面：
1. **底层编译器、算子与硬件迁移层**：例如 `torch.compile`/Inductor/Triton 在图神经网络或变长分子归约（`scatter_add_`、`index_add_` 等）中的静默错算；cuEquivariance、FlashAttention、DeepSpeed Evoformer、CUDA Graph 或序列长度补齐（padding）触发内核切换导致的数值漂移与反向原子操作非确定性；JAX/XLA 显存管理或跨 CUDA/GPU 架构（Hopper / Blackwell / Ada）迁移时的隐性行为差异。
2. **数值精度与动力学稳定性层**：BF16、TF32、FP8 等低精度模式在 MLIP（能量/力守恒崩坏、MD 温度或能量漂移）、共折叠扩散采样（构象偏移、序列或手性变异）、量子化学或经典 MD 混合精度中的已知崩溃边界与反直觉现象。
3. **分子表征、拓扑与立体化学层**：SMILES / SDF / mmCIF / PDBQT / CCD 互转与配体准备流程（RDKit、Meeko、OpenBabel、OpenFF、AmberTools）中的手性中心（R/S、D/L、非天然氨基酸）翻转、E/Z 双键与阻转异构丢失、互变异构/质子化状态静默漂移、带电药物分子在 MLIP 中默认按净电荷 0 处理、共价抑制剂与金属配位中心（Zn/Mg/Fe/heme）处理漏洞、以及大环/环肽拓扑断裂与酰胺平面性问题。
4. **管线编排、索引、并发竞态与打分陷阱层**：残基编号体系错位（PDB `auth_seq_id`、`label_seq_id`、UniProt 与模型内部 1-based 数组索引混淆）；多候选采样结构文件（CIF/PDB）与置信度/B-factor/汇总表错配；多线程（如 OpenMP）或批处理大小（batch size）耦合随机种子导致的虚拟筛选不可复现与排序漂移；共折叠模型亲和力头或置信度指标对诱饵/错口袋的高分假阳性、无模板/无 MSA 导致的域间构象漂移等。
5. **物理模拟、自由能评估与公共基准数据卫生层**：MD 并发执行时的参数不一致（如 GROMACS 自动 PME 网格漂移）、轨迹后处理（MDTraj/MDAnalysis）中的 PBC 周期性边界条件未成像陷阱与口袋占据率统计失真、自由能计算（OpenFE 等）原子映射手性/电荷陷阱，以及主流公开基准数据集（如 PDBbind、PoseBusters、Runs N' Poses、FoldBench、CycPeptMPDB/4D、LIT-PCBA、TorsionDrive 等）本身已被披露或仍存争议的结构/标签错误。

### 3. 现有质检工具与评测基准的能力边界和盲区
请梳理近年来极具影响力的质检与评测工作（例如 PoseBusters 及其后续版本、Runs N' Poses、FoldBench、Polaris、CASP16/CAMEO 相关复盘、OpenFE 工业界大规模基准等）：它们分别解决了什么问题，又在哪些层面留下了明确盲区？特别是：有没有已有文献讨论过“通过 PoseBusters 化学合理性检查、却仍然存在手性翻转（相对输入 SMILES）、元数据错位、并发不可复现或下游筛选决策失真”的问题？

### 4. “计算完整性 × 系统效能”统一视角下的相关文献与 *Nature Computational Science* 定位建议
我们想检验一个核心假设：现代 AIDD 中“为了追求可靠性就必须忍受慢速 Eager/FP32/单线程”与“为了追求高吞吐就必须接受静默数值损坏”其实是一种虚假二元对立——如果把运行时完整性不变量守卫与等价性认证的底层系统优化（原生算子、CUDA Graph、并发隔离、精确/有界精度边界）统一起来，可以同时实现零静默损坏与数量级加速。

请你调研：
- 截至 2026 年底，在 *Nature Computational Science*、*Nature Machine Intelligence*、*Nature Methods*、*Nature Communications*、*JCIM*、*JCTC* 及顶会（ICML/NeurIPS/MLSys/SC）中，有哪些最接近的相关工作（无论是 AIDD 系统加速、计算可复现性审计、MLIP/MD 数值稳定性研究，还是跨栈验证框架）？它们的贡献边界在哪里，我们的差异化创新点和不可替代性应该落在哪里？
- 结合 *Nature Computational Science* 近年收录的重磅计算方法/系统/资源类文章风格，要让这项工作达到该刊审稿标准而非被看作“工程 Bug 列表”或“单硬件调优报告”，最关键的实验设计（例如证明静默缺陷如何定量破坏真实药物筛选/构象排序/自由能决策的公开基准对照）、理论/方法论抽象（如形式化不变量契约或等价性认证框架）以及跨工具链覆盖维度应该如何取舍？
