# 出版级主图套件说明（*Nature Computational Science* Double-Column Suite）

## 1. 当前正式投稿主图套件（`atlas_ncs/`，图 1–图 8）

围绕定稿标题 **《现代 AI 药物设计计算工具链的静默失效图谱》**（*An atlas of silent failures in modern AI drug design toolchains*）与 **6 大类别 × 19 种具体错误模式**层级结构，全套 8 张主图位于 [`atlas_ncs/out/`](atlas_ncs/out/)，遵循 *Nature Portfolio* 技术规范：

- **物理尺寸**：双栏宽度 **`183 mm`**（高度 `176–198 mm`）
- **输出格式**：**Type-42 字体内嵌可编辑矢量 PDF** + **`600 DPI` 高分辨率位图 PNG**（`4322 px` 宽）
- **视觉与无障碍规范**：纯白画布、**`8.8 pt` Arial Bold 小写 `a, b, c, d`** 子图标签、`5–7 pt` 坐标与标注层级、去上/右框线（despine）、低饱和色盲安全色板，结合高倍活性口袋 Mol\* 三维分子结构渲染与二维原子投影矢量标注。

### 一键重绘命令

```bash
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py
```

| 主图文件 | 对应章节与核心视觉内容 |
| :--- | :--- |
| [`fig1_atlas_overview.pdf`](atlas_ncs/out/fig1_atlas_overview.pdf) / `.png` | **图 1（二级层级全景图谱）**：83 款开源工具与公开基准的四阶段串联流程及四类错误来源（**a**）；6 大一级类别经流向带展开为 19 种具体错误模式（共 `438` 条记录）的定量层级图谱，配 `89` 项参考基线与运行前校验办法（**b**） |
| [`fig2_principle1_lossless.pdf`](atlas_ncs/out/fig2_principle1_lossless.pdf) / `.png` | **图 2（第一类：读写、预处理与转换改写）**：`3HTB` 利福平 `18.9 Å` 断环三维现场（**a**）、`12×6` 盲测保留率表（**b**）、8 靶标 `GNINA` 价态列清洗恢复（**c**）、泛素 `10 ns` `Gly10` `119.4°` 翻转谱与三维发夹叠合（**d**） |
| [`fig3_principle2_alignment.pdf`](atlas_ncs/out/fig3_principle2_alignment.pdf) / `.png` | **图 3（第二类与第五类代表现场）**：`3NXU` 遗漏血红素后抑制剂落入空腔 `4.4 Å` 获 `2.97×` 虚高分（**a**）、双阶段 `60%` 手性翻回与 `PoseBusters 0.7.1` 无参考 `mol` 漏检（**b**）、临床耐药突变药效倒挂（**c**）、错配抗体 `ipSAE` 校准（**d**） |
| [`fig4_principle3_determinism.pdf`](atlas_ncs/out/fig4_principle3_determinism.pdf) / `.png` | **图 4（第三类：并行、数据残留与启动顺序）**：索磷布韦同种子换批次排列位置跳偏 `10.4 Å` 与 6 药位移谱（**a**）、8 靶标 `Uni-Dock` 多线程重排 vs `4×MPS` 锁定（**b**）、`parmchk2` 未清空栈数组 `1/4` 退回机理（**c**）、`GROMACS` `618 K` 起始温度与天然接触保留曲线（**d**） |
| [`fig5_principle4_precision.pdf`](atlas_ncs/out/fig5_principle4_precision.pdf) / `.png` | **图 5（第四类：低精度浮点、编译器与数值边界）**：`1AHW` 抗体 `FP32` 表位结合 vs `FP8` `64.3 Å` 滑脱（**a**）、480 点水合盲测相图（**b**）、`300` 水分子 `NVE` `1.4413 kcal/mol` 浮点台阶 vs 拆分读出（**c**）、四代显卡 `OpenMM` 速度—能量漂移权衡（**d**） |
| [`fig6_ecosystem_impact.pdf`](atlas_ncs/out/fig6_ecosystem_impact.pdf) / `.png` | **图 6（第六类版本演进、生态暴露与损耗粗略估算）**：268 个公开仓库暴露率（**a**）、5 条工具链跨版本追踪矩阵（**b**）、四大公开评测基准核查（**c**）、蒙特卡洛早期损耗粗略情景估算与二维敏感性矩阵（**d**） |
| [`fig7_prevention_and_funnel.pdf`](atlas_ncs/out/fig7_prevention_and_funnel.pdf) / `.png` | **图 7（亚毫秒接口校验与五步串联验证）**：10 项任务准确度回升与速度倍率（**a**）、单核 CPU `0.756 ms/分子` 批量耗时（**b**）、120 个 `PKM2` 分子五步串联漏斗与节能实测（**c**）、多链 `FP8` 无参考内部指标 `≥ 43.6%` 误报高风险边界（**d**） |
| [`fig8_probebench_and_ablation.pdf`](atlas_ncs/out/fig8_probebench_and_ablation.pdf) / `.png` | **图 8（配套诊断探针集与多药物修复消融）**：按 `C1–C5` 组织的 24 类诊断探针回归覆盖矩阵（**a**）、25 种 FDA 药物跨工具 `ProLIF` 相互作用与镜像对映体消融（**b**）、`RTX PRO 6000` 水合势能拆分缩放与 24 种电离药 `GFN2-xTB` 电荷守恒（**c**）、早期损耗粗略情景归因与逐级加装校验消减趋势（**d**） |

---

## 2. 早期离线胶囊回归基线脚本（`build_all_figures.py`）

同目录下的 `build_all_figures.py`、`plotting.py` 与 `fig1_taxonomy.py`–`fig6_campaign_unified.py`（输出至 `out/`）仅作为第一阶段离线复现胶囊与自动化集成测试 [`tests/integration/test_public_figures.py`](../../tests/integration/test_public_figures.py) 的向后兼容回归夹具保留；正式论文配图统一使用上方的 `atlas_ncs/` 套件。
