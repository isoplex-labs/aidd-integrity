# 出版级主图与扩展数据图套件说明（*Nature Computational Science* Suite）

## 1. 正式投稿图表套件（`atlas_ncs/`：正文 6 张主图 + 2 张扩展数据图）

严格遵循 *Nature Computational Science*（`Analysis`）**正文主展示项 `≤ 6` 个**的硬性体例，全套图表收敛为 **6 张高信息密度双栏主图（`fig1`–`fig6`）** 与 **2 张扩展数据图（`ed_fig1`–`ed_fig2`）**，位于 [`atlas_ncs/out/`](atlas_ncs/out/)：

- **物理尺寸**：双栏宽度 **`183 mm`**
- **输出格式**：**Type-42 字体内嵌可编辑矢量 PDF** + **`600 DPI` 高分辨率位图 PNG**（`4322 px` 宽）
- **视觉规范**：纯白画布、`8.8 pt` Bold 小写子图标签、去上/右框线、低饱和色盲安全色板、高倍活性口袋 Mol\* 三维结构渲染，零口语标签、零感叹号、零构造性同义反复矩阵。

### 一键重绘命令

```bash
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py
```

| 图表文件 | 角色与核心视觉内容 |
| :--- | :--- |
| [`fig1_atlas_overview.pdf`](atlas_ncs/out/fig1_atlas_overview.pdf) / `.png` | **主图 1**：83 款开源工具与公开基准的四阶段串联流程及四类错误来源（**a**）；`6 大类别 × 19 种具体错误模式`双维度（独立缺陷位点数 + 波及组件比例 `款/83`）二级流向图谱及 `G1–G6` 校验对照（**b**） |
| [`fig2_principle1_lossless.pdf`](atlas_ncs/out/fig2_principle1_lossless.pdf) / `.png` | **主图 2（第一类 `C1`）**：`3HTB` 利福平 `18.9 Å` 断环三维现场（**a**）、`12×6` 盲测保留率表（**b**）、8 靶标 `GNINA` 价态列清洗恢复（**c**）、泛素 `10 ns` `Gly10` `119.4°` 翻转谱与三维发夹叠合（**d**） |
| [`fig3_principle2_alignment.pdf`](atlas_ncs/out/fig3_principle2_alignment.pdf) / `.png` | **主图 3（第二类 `C2` 与第五类 `C5`）**：`3NXU` 遗漏血红素后抑制剂落入空腔 `4.4 Å` 获 `2.97×` 虚高分（**a**）、双阶段 `60.0%` 手性翻回与 `PoseBusters 0.7.1` 无参考 `mol` 漏检（**b**）、临床耐药突变药效倒挂（**c**）、错配抗体 `ipSAE` 校准（**d**） |
| [`fig4_principle3_determinism.pdf`](atlas_ncs/out/fig4_principle3_determinism.pdf) / `.png` | **主图 4（第三类 `C3`）**：索磷布韦同种子换批次位置跳偏 `10.4 Å` 与 6 药位移谱（**a**）、8 靶标 `Uni-Dock` 多线程重排 vs `4×MPS` 锁定（**b**）、`parmchk2` 模 64 栈碰撞 `1/4` 退回机理（**c**）、`GROMACS` `618 K` 起始温度与天然接触保留曲线（**d**） |
| [`fig5_principle4_precision.pdf`](atlas_ncs/out/fig5_principle4_precision.pdf) / `.png` | **主图 5（第四类 `C4`）**：`1AHW` 抗体 `FP32` 表位结合 vs `FP8` `64.3 Å` 滑脱（**a**）、480 点水合盲测相图（**b**）、`300` 水分子 `NVE` `1.4413 kcal/mol` 浮点离散台阶 vs 拆分读出（**c**）、四代显卡 `OpenMM` 速度—能量漂移权衡（**d**） |
| [`fig6_ecosystem_and_remediation.pdf`](atlas_ncs/out/fig6_ecosystem_and_remediation.pdf) / `.png` | **主图 6（生态暴露、基准核查与 `G1–G6` 修复闭环）**：268 个公开仓库暴露率（**a**）、四大公开评测基准核查（**b**）、10 项任务准确度回升与速度倍率（**c**）、25 种 FDA 药 `ProLIF/PoseBusters` 与 24 种电离药 `GFN2-xTB` 消融（**d**）、120 个 `PKM2` 化合物五步串联与分阶段全队列相关性（**e**）、多链 `FP8` 无参考筛查 `≥ 43.6%` 误报边界（**f**） |
| [`ed_fig1_cost_and_overhead.pdf`](atlas_ncs/out/ed_fig1_cost_and_overhead.pdf) / `.png` | **扩展数据图 1**：早期单靶标经费影响蒙特卡洛粗略情景分布与二维敏感性矩阵（**a**）、`C1–C6` 六类归因与 `G1–G6` 逐级消减瀑布（**b**）、`RTX PRO 6000` `45–2,415` 原子水合簇动态范围缩放（**c**）、单核 CPU `0.756 ms/分子` 批量校验耗时缩放（**d**） |
| [`ed_fig2_live_environment_audit.pdf`](atlas_ncs/out/ed_fig2_live_environment_audit.pdf) / `.png` | **扩展数据图 2**：5 条主力工具链跨版本留存追踪矩阵（**a**）、`RTX PRO 6000` Linux 实装软件栈 `19` 项实时运行前探针核验记录（检出 `16` 项现存/锁定旧版缺陷与 `3` 项正常基线）（**b**） |

---

## 2. 早期离线胶囊回归基线脚本（`build_all_figures.py`）

同目录下的 `build_all_figures.py`、`plotting.py` 与 `fig1_taxonomy.py`–`fig6_campaign_unified.py`（输出至 `out/`）仅作为第一阶段离线复现胶囊与自动化集成测试 [`tests/integration/test_public_figures.py`](../../tests/integration/test_public_figures.py) 的回归夹具保留；正式论文投稿请统一使用上方的 `atlas_ncs/` 套件。
