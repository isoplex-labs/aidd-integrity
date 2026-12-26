# 异常档案：PoseBusters 前瞻性模式立体化学盲区与配体预处理链路损坏

**文档编号**：`AIDD-BUG-03`  
**所属层级**：`L3_STEREO_TOPOLOGY` & `L5_MD_FREE_ENERGY_DATA`  
**受影响上游**：`maabuu/posebusters`（`0.7.0`，commit `5fa994f`，`2026-10-03`）；`forlilab/Meeko`（`0.9.0`，commit `41d7734`，`2026-12-20`）；`rdkit/rdkit`（`2026.9.3`）  
**精确源码位置**：`posebusters/config/dock.yml`（缺失 `identity` 模块且 `useMacrocycle14config: False`）；`posebusters/modules/identity.py#L354-L357`（标准 InChI 忽略 `/f` 互变异构与 `/r` 金属配位层）  
**硬件范围**：架构无关（纯 CPU 化学信息学与质检层）  
**披露状态**：预印本同步公开

---

## 1. 现象与实测复现表

针对 9 个代表性公开药物分子（涵盖单一手性中心、多手性非对映异构体、`E/Z` 双键、两性离子、共价弹头、大环肽与硼酸药物），将**刻意翻转手性/双键的错误异构体**输入 `PoseBusters 0.7.0` 评测：

| 测试分子（真实 → 刻意翻转错误异构体） | `PoseBusters(mol)` 错构象全绿通过？ | `PDB` 回环后 `PoseBusters(mol)` 全绿？ | `Meeko 0.9.0` 往返一致？ | 朴素 `PDBQT→RDKit` 往返一致？ |
| :--- | :---: | :---: | :---: | :---: |
| `(S)-Ibuprofen` → `(R)` | **True（漏检）** | **True（漏检）** | True | **False（芳香环/手性全毁）** |
| `(R)-Thalidomide` → `(S)`（致畸） | **True（漏检）** | **True（漏检）** | True | **False** |
| `Oseltamivir` 非对映异构翻转 | **True（漏检）** | **True（漏检）** | True | **False** |
| `(Z)-Tamoxifen` → `(E)` | **True（漏检）** | **True（漏检）** | True | **False** |
| `L-Proline` 两性离子 → `D` | **True（漏检）** | **True（漏检）** | True | **False** |
| `Sotorasib` 共价手性翻转 | **True（漏检）** | **True（漏检）** | True | **False** |
| `Cyclic_tetra_LD` 环肽手性翻转 | **True（漏检）** | **True（漏检）** | True（依赖 `REMARK SMILES`） | **False（`Element 'G' not found` C++ 崩溃→`None`）** |
| `Bortezomib` 硼酸药物翻转 | **True（漏检）** | **True（漏检）** | **崩溃（`KeyError: 'B'`）** | — |
| `Atorvastatin` 阴离子非对映翻转 | **True（漏检）** | **True（漏检）** | True | **False（电荷/吡咯环全毁）** |

- **关键盲区**：在 `config="redock"`（回顾性晶体基准，提供真实 3D 晶体 `mol_true`）下，`PoseBusters` 会调用 `identity` 模块拦截 `tetrahedral_chirality` / `double_bond_stereochemistry`；但在真实药物发现（虚拟筛选、前瞻性共折叠、*de novo* 设计，即 `config="dock"` 或 `config="mol"` 且无晶体真值 `mol_true`）下，**`PoseBusters` 不接受也不比对输入 SMILES 的手性/双键身份**，导致 **9/9（100%）错手性或错 `E/Z` 异构体被评为全项通过**。
- **Meeko 0.9.0 边界**：默认对含硼酸 FDA 药物（如 Bortezomib）抛出未捕获 `KeyError: 'B'`；对大环自动断环插入 `G0` 伪原子，导致非 Meeko 专属解析器直接触发 RDKit C++ 底层 `Post-condition Violation: Element 'G' not found`。

---

## 2. 隔离处置规程

- 前瞻性管线必须在 `PoseBusters` 之外强制叠加 [`src/aidd_integrity/contracts/stereo_verifier.py`](../src/aidd_integrity/contracts/stereo_verifier.py) 的**输入 SMILES ↔ 预测 3D 坐标**有向四面体体积 / CIP + `E/Z` + 共价闭环 + 净电荷回环契约，禁止仅凭 `PB-valid == True` 放行候选分子。
