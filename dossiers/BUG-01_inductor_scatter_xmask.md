# 异常档案：PyTorch 2.11 Inductor 单图 `scatter_add_` 丢弃 `xmask` 边界掩码

**文档编号**：`AIDD-BUG-01`  
**所属层级**：`L1_COMPILER_KERNEL`（编译器与内核降级层）  
**受影响上游**：`pytorch/pytorch` (`2.11.0+cu128`) + `triton-lang/triton` (`3.6.0`)；直接波及 `ACEsuit/mace`（`0.3.17` 与 `2026-12-21` `HEAD` `79e484a` 中 `mace/modules/models.py:383,400,463,578`）  
**硬件范围**：编译器/代码生成迁移缺陷（Inductor → Triton 降级逻辑）  
**披露状态**：预印本同步公开（暂不外发上游 Issue）

---

## 1. 现象与最小复现表

构造长度 $N$ 的单图（`B=1`）节点张量 $x = \mathbf{0}_N$，令 $z = x + 1$ 并以全零索引 `index = zeros(N)` 通过 `out.scatter_add_(0, index, z)` 归约至单槽输出张量 `out = zeros(1)`（数学真值：总和 $= N$，逐分量梯度 $\partial E / \partial x_i = 1$）。实测汇总自 [inductor_scatter.json](../evidence/tier1_public/inductor_scatter.json)：

| 节点/原子数 $N$ | Eager 真值 | 原始 `torch.compile` | 绝对偏差 $\Delta$ | 梯度误差 $\max|\nabla|$ | `--guard` 双槽保护 |
|---:|---:|---:|---:|---:|---:|
| 33 | 33 | 64 | +31 | 0.0 | 33 |
| 99 | 99 | 128 | +29 | 0.0 | 99 |
| 501 | 501 | **512** | **+11** | **0.0** | 501 |
| 511 | 511 | **512** | **+1** | **0.0** | 511 |
| 512 | 512 | 512 | 0 | 0.0 | 512 |
| 513 | 513 | **768** | **+255** | **0.0** | 513 |
| 1,024 | 1,024 | 1,024 | 0 | 0.0 | 1,024 |

在 12 个测试长度中，原始 `torch.compile` 静默出错 **10/12**；仅当 $N$ 恰为 Triton 块大小整数倍（2 的幂）时结果碰巧正确，且**所有长度下的反向梯度（力）均完全正确**。仅校验力误差或仅测试块对齐尺寸的测试套件将 100% 漏检该缺陷。

### 1.1 跨模型家族普适性复现（MACE `scatter_add_`、FairChem UMA `index_add_`、`scatter_reduce_sum`）

在 `PyTorch 2.11.0+cu128` + `Triton 3.6.0` 上对三大单图归约原语统一施加含融合偏置的单槽归约（`y = x + 1.0`，对应 MLIP 读出层偏置/参考能平移），跨 13 个典型生物分子原子数（`33, 65, 77, 100, 227, 450, 500, 501, 512, 527, 534, 977, 1024`）实测：

| 归约原语（受影响模型） | 原始 `torch.compile` 静默失真率 | `N=501` 幽灵槽偏差 | `N=527` 幽灵槽偏差 | 梯度最大误差 | 双槽保护 (`guarded2`) |
| :--- |---:|---:|---:|---:|---:|
| `scatter_add_` (`MACE`) | **`11 / 13`**（所有非 2 的幂） | **`+11.0`** | **`+113.0`** | `0.0` | **`0 / 13`（精确）** |
| `index_add_` (`Meta FairChem UMA` `escn_md.py:202`) | **`11 / 13`**（所有非 2 的幂） | **`+11.0`** | **`+113.0`** | `0.0` | **`0 / 13`（精确）** |
| `scatter_reduce_("sum")` | **`11 / 13`**（所有非 2 的幂） | **`+11.0`** | **`+113.0`** | `0.0` | **`0 / 13`（精确）** |

**结合能非抵消的模进位定律**：设 Triton 为长度 $N$ 选取块大小 $B$（如 `128` 或 `256`），幽灵填充槽数为 $\text{pad}_B(N) = (-N) \bmod B$。对任意宿主-客体结合能三元组 $\Delta E_{\text{bind}} = E(N_h + N_g) - E(N_h) - E(N_g)$，净残留幽灵槽满足：
$$\Delta_{\text{phantom}}(N_h, N_g) = \text{pad}_B(N_h + N_g) - \text{pad}_B(N_h) - \text{pad}_B(N_g) \in \{0, -B\}$$
当且仅当 $(N_h \bmod B) + (N_g \bmod B) \in (0, B]$（随机复合物约占 **50%** 概率）时，结合能残余一个完整块宽度 $-B \cdot c_{\text{shift}}$ 的非抵消能量跳变（例如 $B=128$ 时残余 `-128` 个幽灵原子参考能平移）。

### 1.2 同层关联：`cuEquivariance 0.14.1` 反向 `dBias` 确定性违背

在真实 Pairformer 几何形状 `(B=1, N=128, H=4, L=128, D=32)`、显式启用 `torch.use_deterministic_algorithms(True)` 下，对 `cuEquivariance 0.14.1` `triangle_attention` 重复 5 次完全相同输入的前反向传播，`dBias` 梯度相对首轮出现 **`13–17 / 65,536`** 个不同元素（`max_abs_diff = 0.000977`），证明即使开启 PyTorch 全局确定性开关，基于未排序原子加法的 `dBias` 反向归约仍破坏逐位可复现微调。

---

## 2. 根因审计

根据 [inductor_lowering.json](../evidence/tier1_public/inductor_lowering.json) 存档的生成 Triton 内核：

1. 当目标张量 `out` 仅含 1 个槽位（单图推理/MD 场景）时，Inductor 对 `scatter_add_` 目标指针执行常量折叠；
2. 逐节点写出保留边界掩码 `xmask`，但生成给总和累加的 `tl.atomic_add` 将 `mask` 参数降级为 `None`；
3. 末块中越界填充槽（如 $512 - 501 = 11$ 个空槽）携带着网络输出偏置/参考能平移常数一并累加进总能量。

在 `MACE-MP-0 small` 上，单原子参考能平移常数为 `0.1640969664 eV`：理论能量污染 $11 \times 0.1640969664 = 1.80506663\text{ eV}$，与 `e3nn` / `cuEquivariance` 双后端 6 次实测偏差（`1.805059–1.805077 eV`，即 **`3.604 meV/原子`**，超出 `0.01 meV/原子` 验收红线 **360 倍**）完全吻合；因平移常数对原子坐标求导为零，力误差仍低至 `0.00745 meV/Å`。

---

## 3. 隔离处置与等效性验证

- **运行时契约**：[`src/aidd_integrity/contracts/scatter_guard.py`](../src/aidd_integrity/contracts/scatter_guard.py) 中的 `guarded_single_graph_scatter_sum` 在 `num_graphs == 1` 时分配 2 槽目标缓冲区并切片读取 `buf[:1]`，阻止单槽地址常量折叠，迫使 Inductor 恢复 `tl.atomic_add(..., mask=xmask)`。
- **实测效果**（[mace_parity.csv](../evidence/tier1_public/mace_parity.csv) 与 [cuda_phase2_mace.csv](../evidence/tier1_public/cuda_phase2_mace.csv)）：能量误差由 `3.604 meV/原子` 压降至 **`≤ 0.00049 meV/原子`**，同时相对 `MACE-Torch 0.3.17` 默认 `e3nn` 基线保留 **`6.29×–10.22×`** 吞吐提速。

---

## 4. 复查命令

```bash
PYTHONPATH=src python3 -m aidd_integrity.cli doctor
```
