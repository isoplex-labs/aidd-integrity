# TABLE 18 — 工具链生态扩充、跨架构多药物修复消融与配套诊断探针实测

## 1. 数据构件清单
- `table_18a_r3_interaction_and_qc_ablation_25drugs.csv`：25 种 FDA 批准药物跨无键 `.pdb`、`OpenBabel .pdbqt -> .sdf`、`PoseBusters 0.7.1 --mol` 镜像对映体盲测与 `aidd-integrity` 守恒修复后的 `ProLIF 2.2.3` 相互作用 F1 及化学身份保留率对照。
- `table_18b_r3_gfn2xtb_charge_parity_24drugs.csv`：24 种生理 `pH 7.4` 带电 FDA 药物在 `GFN2-xTB (tblite 0.8.0)` 下丢电荷 (`Q=0`) 与 `aidd-integrity` 电子奇偶守恒后的总能、构象相对能及核梯度误差对照。
- `table_18c_r3_rtx6000_openmm_nve.csv`：第五款 GPU 硬件架构 `NVIDIA RTX PRO 6000 Blackwell Workstation Edition (98 GB, sm_120)` 上 `OpenMM 8.4.0` `single` / `mixed` / `double` 三精度显式水合体系 NVE 能量漂移与吞吐率。
- `table_18d_r3_rtx6000_mlip_split_readout_scaling.csv`：`RTX PRO 6000 Blackwell` 上含 Hartree 原子自能 (`SAE`) 的神经网络势在 `45`–`2,415` 原子水合药物簇上的 `BF16`、原生 `FP32` 与 `Inner-FP32 + FP64-SAE` 拆分读出对照。
- `table_18e_r3_principle_loss_and_recovery_waterfall.csv`：50,000 次蒙特卡洛粗略情景归因与逐级加装接口校验的候选污染及损耗消减数据。
- `table_18f_r3_atlas_probebench_24families.csv`：针对 24 类静默失效模式构造的配对诊断探针回归用例（192 例）覆盖统计与单用例耗时。
- `table_18g_r3_live_toolchain_canaries_rtx6000.csv`：在真实 Linux GPU 工具链环境中运行 20 项本地接口探针的实时检测记录。
