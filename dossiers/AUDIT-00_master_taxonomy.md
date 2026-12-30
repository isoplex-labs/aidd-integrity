# 现代 AIDD 全栈静默计算完整性故障总谱（第一阶段历史存档）

> **归档提示**：本文件为项目早期（第一阶段 12 类初始台账）的只读历史快照，保留以兼容自动化证据回归校验（`repro/check_evidence.py`）。围绕正式定稿标题 **《现代 AI 药物设计计算工具链的静默失效图谱》** 与**四条底层原则**整理的全量最新明细（含 `160` 项活体实测静默失效与 `55` 项正/阴性对照），请直接查阅 [`../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)。

**文档编号**：`AIDD-AUDIT-00`  
**目标期刊**：*Nature Computational Science*  
**已核验核心缺陷类目**：`12` 项（跨 5 大执行层、14+ 套 2025–2026 主流工具、100% 公开基准与一手源码/实机核验）  
**披露策略**：随预印本同步公开（上游 MRE 与补丁暂存于 `upstream_disclosures/`）

---

## 1. 五层静默完整性故障总览表

| 编号 | 层级 | 涉及主流工具（精确版本） | 默认触发 | 零报错 / 过质检 | 核心定量失真 | 统一修复与效能收益 |
| :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| `AIDD-BUG-01` | `L1_COMPILER_KERNEL` | PyTorch Inductor / Triton (impacting MACE-MP-0 & MACE-OFF) | 开启加速 | 是 | 10/12 non-pow2 lengths corrupted (501->512); MACE-MP-0 +1.805 eV (3.604 meV/atom, 360x redline) with 0.007 meV/A force error | 2-slot destination buffer guard (scatter_guard.py) reduces dE to <=0.00049 meV/atom while retaining 6.3x-10.2x speedup. |
| `AIDD-BUG-02` | `L1_COMPILER_KERNEL` | NVIDIA cuEquivariance & OpenFold3 / Boltz-2 / Protenix Attention Dispatch | 开启加速 | 是 | Boltz-2 Z cosine 0.8985-0.9130 (use_kernels=True); pad-8 rel Z diff 0.00361; OpenFold3 BF16 softmax_no_cast max_abs 0.00939 | Ordered FP32 dBias reduction (0.0 diff across 30/30 retrains) + bit-exact native CUDA forward/backward kernels (1.52x-2.02x, 10/10 SHA-256 exact). |
| `AIDD-BUG-03` | `L2_PRECISION_DYNAMICS` | MACE-MP-0 & MACE-OFF23 (Equivariant MLIPs) | 开启加速 | 是 | MACE-MP-0: dE=1,246.7-1,256.5 meV/atom, dF=62.6-71.0 meV/A (even with FP32 e0) | L2 precision circuit breaker permanently forbidding BF16 on MLIPs; FP32 + cuEq + guarded compile achieves 6.29x-10.22x with dE<=0.0058 meV/atom. |
| `AIDD-BUG-04` | `L2_PRECISION_DYNAMICS` | Boltz-2 & BoltzGen (Diffusion Precision Cliffs) | 开启加速 | 是 | Boltz-2 worst all-atom fit 0.961-1.735 A (L=117); BoltzGen 2-5/36 residue substitutions while all bond lengths & chiralities pass! | Retain FP32 DiT + native exact Pairformer + CUDA Graph for 1.516x-1.730x bit-exact speedup (10/10 SHA-256 identical). |
| `AIDD-BUG-05` | `L3_STEREO_TOPOLOGY` | Post-AF3 Co-Folding Ecosystem (Boltz-2, Chai-1, Protenix, OpenFold3, AlphaFold 3) | 是 | 是 | Boltz-2 default: 24/24 (100%) cyclic chiral flips; Chai-1: 21/60 open rings, 38/39 flips; AF3 evaluator: 7/20 FDA drugs (5/5 chiral-P + 2/2 E/Z) falsely passed on inverted stereoisomers | Enable inference potentials + enforce L3 input-SMILES-to-3D signed-volume CIP/E-Z/amide/ring contract (stereo_verifier.py). |
| `AIDD-BUG-06` | `L3_STEREO_TOPOLOGY` | PoseBusters 0.7.0 & Meeko 0.9.0 / PDBQT Preprocessing | 是 | 是 | 20/20 (100%) wrong FDA stereoisomers pass PoseBusters(mol); in-pocket 3HTB wrong Ibuprofen/Thalidomide enantiomers pass PoseBusters(dock) 100%; 20/20 naive PDBQT->RDKit corrupted; 1/20 Meeko KeyError:'B' | Pair PoseBusters with mandatory input-SMILES <-> output-3D CIP/E-Z/charge contract and lossless SDF/JSON-embedded PDBQT provenance. |
| `AIDD-BUG-07` | `L3_STEREO_TOPOLOGY` | Meta FairChem UMA (Organic/Biomolecular MLIP) | 是 | 是 | 6/6 (100%) ionized physiological pH 7.4 FDA drugs silently mapped to odd-electron singlets (N_e=71,111,141,171,201,295, spin=1); spin=0 accepted=True | Enforce L3 audit_charge_spin_parity contract rejecting ignored initial_charges, spin<1, and odd/even parity violations. |
| `AIDD-BUG-08` | `L4_PIPELINE_CONCURRENCY` | Uni-Dock (GPU Ultra-Large Virtual Screening) | 是 | 是 | Default OMP=6: 5.0% exact pose match (361/7,168), 49.3% binding-mode flips (>2 A, 50.98% at b256/4xMPS), Top-10 Hit Jaccard 0.7425 (b64_w1), Top-50 Jaccard 0.7941 (4xMPS), Spearman rho 0.9245, worst RMSD 25.43 A, worst dE 139.90 kcal/mol + empty files; batch 64->128/256 under OMP=1 flips 48.4% (>2 A) & drops Top-10 Jaccard to 0.8182 | Enforce OMP_NUM_THREADS=1 + SHA-256 ordered manifest + fixed batch 64 + 4x private CUDA MPS -> 100.0% (11,008/11,008) exact match, Top-10/20/50 Jaccard 1.0000, Spearman rho 1.0000 at 2.659x speedup (93.69 lig/s). |
| `AIDD-BUG-09` | `L4_PIPELINE_CONCURRENCY` | BoltzGen (De Novo Generative Design Pipeline) | 是 | 是 | 105/800 (13.1%) CIF/CSV sample mismatch; 638/800 (79.8%) B-factor desync; 1-24 residue silent epitope offset if auth_seq_id/UniProt passed | Shared sample-index & B-factor alignment (0/64 mismatch), cyclic-aware scanner, exception isolation + exact acceleration profile (1.568x single / 1.857x 2xMPS, 192/192 byte-exact CIFs, -36.1% Wh). |
| `AIDD-BUG-10` | `L5_MD_FREE_ENERGY_DATA` | GROMACS 2026.4 & OpenMM 8.4 / MD Analysis + Public Datasets | 是 | 是 | GROMACS auto-PME: 4 grids & 4 cutoffs across 50 replicas (IQR 233.45 ns/day); CycPeptMPDB-4D: 100/5,160 regioisomer mismatches | Fixed-grid PME + 4x MPS (110/110 identical 72^3/1.0nm, 1,490.77 ns/day, 1.661x, IQR 4.25 ns/day) + L5 t=0/periodic=True per-residue occupancy contract + strict graph isomorphism audit. |
| `AIDD-BUG-11` | `L2_PRECISION_DYNAMICS` | MACE-OFF23 (All-Electron Organic Drug MLIP) & e3nn 0.6.0 | 开启加速 | 是 | Remdesivir+300 H2O (N=977): FP32 1 ULP=1.4413 kcal/mol, abs_err=48.50 kcal/mol, dE err=0.3816 kcal/mol (33.8% at N=527); isolated drugs BF16 e0 err=934-2,734 kcal/mol | Keep E0 and interaction energy accumulation strictly in FP64 (<0.1% overhead) + enforce L2 PrecisionBreaker ULP guard (1 ULP <= 1e-4 eV). |
| `AIDD-BUG-12` | `L4_PIPELINE_CONCURRENCY` | LigandMPNN, BindCraft, and OpenFE (Inverse Folding, Binder Design & Alchemical FEP) | 是 | 是 | LigandMPNN: 100% silent ligand erasure under blank col 77-78 or protein-only chain selection; BindCraft: 100% chain misassignment on multi-chain targets; OpenFE: default charge-correction off | Enforce L3/L4 MetadataGuard non-zero ligand-atom assertion, explicit chain manifest, and mandatory FEP stereo/charge contract. |

---

## 2. 专题异常档案索引

- [BUG-01_inductor_scatter_xmask.md](BUG-01_inductor_scatter_xmask.md) — PyTorch 2.11 Inductor 单图 `scatter_add_` 丢弃 `xmask` 与 CPU `index_add_` 崩溃
- [BUG-02_unidock_omp_race.md](BUG-02_unidock_omp_race.md) — Uni-Dock OpenMP 临界区竞态与 49.3% 结合模式翻转
- [BUG-03_posebusters_prospective_stereo.md](BUG-03_posebusters_prospective_stereo.md) — PoseBusters 0.7.0 前瞻模式 20/20 立体化学盲区与 Meeko 0.9.0 边界
- [BUG-04_post_af3_chiral_defaults_and_af3_eval.md](BUG-04_post_af3_chiral_defaults_and_af3_eval.md) — Post-AF3 四大开源共折叠模型默认手性失守与 AF3 评估器漏检手性磷/E-Z 药物
- [BUG-05_fairchem_uma_charge_spin_parity.md](BUG-05_fairchem_uma_charge_spin_parity.md) — FairChem UMA 忽略 ASE 电荷并静默求解奇数电子单重态
- [BUG-06_mace_off23_fp32_mantissa_and_e3nn.md](BUG-06_mace_off23_fp32_mantissa_and_e3nn.md) — MACE-OFF23 溶剂化药物 FP32 尾数耗尽（1 ULP = 1.44 kcal/mol）、BF16 爆炸与 e3nn 0.6.0 断链
- [BUG-07_ligandmpnn_bindcraft_openfe_pipeline_gaps.md](BUG-07_ligandmpnn_bindcraft_openfe_pipeline_gaps.md) — LigandMPNN 静默抹除配体、BindCraft 硬编码链 B 与 OpenFE 默认立体化学/电荷盲区
