# 异常档案：FairChem UMA 对带电药物分子静默置零净电荷且缺失电子数-自旋宇称校验

**文档编号**：`AIDD-BUG-05`  
**所属层级**：`L3_STEREO_TOPOLOGY` & `L2_PRECISION_DYNAMICS`  
**受影响上游**：`facebookresearch/fairchem`（`fairchem-core`，`HEAD` `881a9a2`，`2026-12-21`）  
**精确源码位置**：`packages/fairchem-core/src/fairchem/core/units/mlip_unit/api/inference.py#L59-L124`（`validate_uma_atoms_data`）；`ase_calculator.py#L55-L56,L216`（文档内部自相矛盾：L56 称默认 `spin=1`，L216 称默认 `0`）  
**硬件范围**：架构无关（Python ASE 接口与物理合法性校验层）  
**披露状态**：预印本同步公开

---

## 1. 缺陷机理与物理违法性证明

在生物大分子与小分子药物研发中，生理 pH 7.4 下超过半数 FDA 获批药物呈电离态（质子化胺 `+1`、去质子化羧酸 `-1` 如布洛芬阴离子 `C13H17O2-`、阿托伐他汀阴离子、磷酸酯 `-2` 等）。当研究者通过标准 ASE `Atoms` 对象（即使已设置 `atoms.set_initial_charges(...)`）调用 `FAIRChemCalculator(..., task_name="omol")` 时：

1. **忽略 ASE 原子电荷数组**：`validate_uma_atoms_data`（`inference.py:78-85`）仅检查 `"charge" not in atoms.info`，从未读取 `atoms.get_initial_charges()`，直接写入 `atoms.info["charge"] = 0`（并原地修改调用方的 `atoms.info` 字典）；
2. **缺失量子力学电子数–自旋宇称守恒检验**：`inference.py:99-123` 仅校验 `-100 <= charge <= 100` 与 `0 <= spin <= 100`（甚至允许非物理的 `spin = 0` 进入 `omol`！），**完全不检查泡利自旋统计宇称条件**：
   $$N_e = \sum_i Z_i - Q,\qquad (N_e \bmod 2) = \bigl((2S+1) - 1\bigr) \bmod 2$$
3. **静默计算非物理电子态**：对任意单价带电闭壳层药物（如去质子化布洛芬 `C13H17O2-`，$\sum Z_i = 111$），被静默置为 `charge = 0, spin = 1` 后对应 **$N_e = 111$（奇数电子）却强行要求单重态（$2S+1 = 1$）**——该电子态在量子力学中严格不存在。模型不抛任何异常（`exit code 0`），静默返回错误能量与梯度，直接污染构象排序、pKa/互变异构能量差与蛋白–配体结合能。

---

## 2. 隔离处置规程

在所有有机/生物分子 MLIP（`FairChem UMA`、`AIMNet2`、`MACE-OFF`）调用入口强制接入电子数–自旋宇称与 `initial_charges` 一致性契约（[`src/aidd_integrity/contracts/stereo_verifier.py`](../src/aidd_integrity/contracts/stereo_verifier.py)）：
1. 禁止在存在非零 `initial_charges` 或奇数电子时静默回退 `charge=0, spin=1`；
2. 强制要求 `spin >= 1` 且 `(sum(Z_i) - charge) % 2 == (spin - 1) % 2`，违背即中止并抛出 `ELECTRON_SPIN_PARITY_VIOLATION`。
