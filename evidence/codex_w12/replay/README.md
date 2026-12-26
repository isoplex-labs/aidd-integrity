# W12　工作脚本

[离线回放程序](../../../upstream_disclosures/MRE-W12_linked_campaign_replay.py)使用上一级的冻结产物。下面的生产入口供独立计算，耗时远高于离线回放。工作代码按阶段保存，已统一排版并移除机器相关的启动环境。未分发模型、预装环境、完整筛选库和二进制程序。

## 先核对依赖

使用 [w12_versions.json](../w12_versions.json) 的包、可执行程序和资产 SHA-256。工作站指定一块独占设备，按 PCI 总线顺序在进程外设置 `CUDA_VISIBLE_DEVICES`，确保其唯一十进制序号同时指向预留的 NVML 设备。主机需有 NVML 能量计数器、MPS 和足够的 CPU 线程。每个计量任务开始前要求设备没有计算进程。不要在别的进程持有的设备上重放。

| 外部环境变量 | 内容 |
|---|---|
| `CHEM`、`DOCK`、`MDA` | 三个 Python 解释器的绝对路径，分别执行队列和结构检查、Meeko 对接、ProLIF 与 MDAnalysis |
| `BOL`、`OMOL`、`MD` | Boltz-2、MACE 与计量、OpenFF 与 AmberTools 环境中的 Python 解释器 |
| `UD`、`GNINA`、`OBABEL`、`GMX` | Uni-Dock、GNINA、Open Babel、带 CUDA 的 GROMACS 可执行程序 |
| `AMBERHOME`、`GN_LIBS` | AmberTools 环境前缀，以及 GNINA 需加载的 CUDA 库目录列表 |
| `BOLTZ_CACHE`、`MACE_MODEL` | 包含两个 Boltz-2 检查点、`mols.tar`、已解压 `mols/` 的目录，以及 MACE-OMOL-0 模型文件 |

同时准备 `tleap`、`nvidia-cuda-mps-control` 和对应力场资产。独立轨迹检查在 `MD` 环境另用 MDTraj 1.11.2。用 [bootstrap.py](bootstrap.py) 读取冻结清单、受体和水库。它只复制输入及协议，不导入排名、预测和计时。工作区应为空且与证据目录分离。对新环境使用了不同的包版本时，应单独记录实际版本，不沿用存档的版本声明。

```bash
D=evidence/codex_w12
P="$D/replay/production.sh"
R=upstream_disclosures/MRE-W12_linked_campaign_replay.py
# WORK 为独立空目录。运行前导出上表中的路径和独占设备选择。
for phase in init screen fold solvent md collect; do
  bash "$P" "$phase" "$WORK" || exit 1
done
python3 -B "$R" emit --data "$WORK/release"
```

生产入口把五个阶段的标准输出与错误保存在独立工作区的 `logs/`。每个区间仅启动一次。为防旧输出被误读，已有区间或工作目录会使相应作业停止。重跑的壁钟、能耗、非确定性姿势和晋级名单可以发生变化。脚本对冻结实验的分支和样本数设有断言，例如 B 与 C 在第二阶段选中的 24 个 ID 必须完全一致。新实验出现不同分支时，不能沿用这份匹配分析。原始证据以 [清单](../SHA256SUMS) 为准。

## 代码导航

- [pool.py](pool.py)、[freeze.py](freeze.py)、[audit_source.py](audit_source.py)记录重新构造 120 个分子的规则。需另备发布库中的 `raw/actives.smi`、`raw/inactives.smi`、[W10 JSON](../../codex_w10/w10_litpcba_and_tdc_hygiene.json) 作为 `raw/w10.json`、PubChem 描述 `raw/aid1631.json` 和 `raw/5X1V.pdb`。SID 查询缓存放在 [筛选包](../w12_screen.zip) 的 `assay/` 下。没有缓存时 `freeze.py` 会访问 PubChem。完整计算入口默认使用冻结清单。
- [receptor.py](receptor.py)、[template.py](template.py)记录建模和模板验证。重新生成的受体受数值实现影响。精确复查使用存档受体。
- [meter.py](meter.py)包围各主作业及计量对照。动力学计量覆盖力场生成、溶剂化、最小化、轨迹和分析。独立的 CPU 诊断在主成本之外。
- [s1.py](s1.py)、[s2.py](s2.py)执行初筛与重评分。[check_screen.py](check_screen.py)核对写出图，[ablate_ifp.py](ablate_ifp.py)和 [check_receptor.py](check_receptor.py)分别固定姿势改变配体图或蛋白质图。
- [s3.py](s3.py)调度共折叠。[fold.py](fold.py)在当前进程记录两个亲和力头的真实输入、裁剪索引和随机状态。该环境中补接了 RDKit 的 Descriptors 导出，没有改动安装文件。[inspect_fold.py](inspect_fold.py)运行 PoseBusters 并生成交接结构。[repeat.py](repeat.py)与 [site_audit.py](site_audit.py)执行单样本重放与晶体口袋偏移检查。
- [s4.py](s4.py)建立水簇，在实际模型调用处记录电荷、自旋、位置和节点分量。[s5.py](s5.py)调用 [ff.py](ff.py)、[mdprep.py](mdprep.py) 和 [mdread.py](mdread.py) 准备并分析动力学。共用 B 坐标的对照直接重用最小化产物。
- [trajectory_audit.py](trajectory_audit.py) 读取原始溶质 XTC 和 TPR，以另一套库复查 5 Å 口袋、逐帧提取和距离，再按分子类型汇总初始速度平方。[diagnostics.py](diagnostics.py) 记录程序明确给出的运行提示。这两项在主计量区间结束后执行。
- [package.py](package.py)归档数据。[recheck.py](recheck.py)重新解析公开结构和指纹，[stereo.py](stereo.py)从原子坐标独立计算构型证据。两者使用 `--save` 只应指向新的工作副本。
