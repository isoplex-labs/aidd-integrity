# 出版级主图套件说明（*Nature Computational Science* Double-Column Suite）

## 1. 当前正式投稿主图套件（`atlas_ncs/`，图 1–图 8）

围绕定稿标题 **《现代 AI 药物设计计算工具链的静默失效图谱》**（*An atlas of silent failures in modern AI drug design toolchains*）与**四条核心原则**，全套 8 张主图位于 [`atlas_ncs/out/`](atlas_ncs/out/)，严格遵循 *Nature Portfolio* 技术规范：

- **物理尺寸**：精确双栏宽度 **`183 mm`**（高度 `176–188 mm`）
- **输出格式**：**Type-42 字体内嵌可编辑矢量 PDF** + **`600 DPI` 高分辨率位图 PNG**（`4322 px` 宽）
- **视觉与无障碍规范**：纯白论文画布、**`8.8 pt` Arial Bold 小写 `a, b, c, d`** 子图标签、`5–7 pt` 坐标与标注层级、去上/右框线（despine）、Okabe–Ito 色盲安全色板，结合无雾化高倍活性口袋 Mol\* 三维分子结构渲染与精确二维原子投影矢量标注。

### 一键重绘命令

```bash
python3 manuscript/figures/atlas_ncs/build_ncs_atlas.py
```

| 主图文件 | 对应章节与核心视觉内容 |
| :--- | :--- |
| [`fig1_atlas_overview.pdf`](atlas_ncs/out/fig1_atlas_overview.pdf) / `.png` | **图 1**：五层 62 组件工具链交接缝（**a**）与四条静默失效原则（307 项定量带宽）风险图谱及 77 项正面/清白对照（**b**） |
| [`fig2_principle1_lossless.pdf`](atlas_ncs/out/fig2_principle1_lossless.pdf) / `.png` | **图 2（原则一 · 跨软件信息无损）**：`3HTB` 利福平 `18.9 Å` 断环三维现场（**a**）、`12×6` 盲测守恒表（**b**）、8 靶标 `GNINA` 价态清洗恢复（**c**）、泛素 `10 ns` `Gly10` `119.4°` 畸变谱与三维发夹叠合（**d**） |
| [`fig3_principle2_alignment.pdf`](atlas_ncs/out/fig3_principle2_alignment.pdf) / `.png` | **图 3（原则二 · 生成与打分对齐）**：`3NXU` 缺失血红素幽灵轮廓与抑制剂塌陷 `4.4 Å` 虚高 `2.97×`（**a**）、双阶段 `60%` 手性翻回与 `PoseBusters 0.7.1` 无参考盲区（**b**）、临床耐药突变倒挂（**c**）、错配抗体 `ipSAE` 校准（**d**） |
| [`fig4_principle3_determinism.pdf`](atlas_ncs/out/fig4_principle3_determinism.pdf) / `.png` | **图 4（原则三 · 并行与初态独立）**：索磷布韦同种子双姿态口袋叠合跳偏 `10.4 Å` 与 6 药漂移谱（**a**）、8 靶标 `Uni-Dock` 多线程洗牌 vs `4×MPS` 锁定（**b**）、`parmchk2` 栈内存 `1/4` 碰撞机理（**c**）、`GROMACS` `618 K` 初态热冲击与 `nojump` 接触曲线（**d**） |
| [`fig5_principle4_precision.pdf`](atlas_ncs/out/fig5_principle4_precision.pdf) / `.png` | **图 5（原则四 · 数值精度够分辨）**：`1AHW` 抗体 `FP32` 表位扣合 vs `FP8` `64.3 Å` 滑脱（**a**）、480 点双对数水合盲测相图（**b**）、`300` 水分子 `NVE` `1.4413 kcal/mol` 势能台阶波 vs 拆分读出（**c**）、四代显卡 `OpenMM` 速度—漂移权衡（**d**） |
| [`fig6_ecosystem_impact.pdf`](atlas_ncs/out/fig6_ecosystem_impact.pdf) / `.png` | **图 6（行业生态警钟）**：268 个公开仓库暴露率（**a**）、5 条工具链跨版本留存矩阵（**b**）、`OpenFE` 凝血酶倒序撕裂与基准矛盾标签（**c**）、蒙特卡洛早期损耗分布与二维敏感性速查表（**d**） |
| [`fig7_prevention_and_funnel.pdf`](atlas_ncs/out/fig7_prevention_and_funnel.pdf) / `.png` | **图 7（亚毫秒防范与串联验证）**：10 项任务准确度回升与速度倍率（**a**）、单核 CPU `0.756 ms/分子` 批量耗时（**b**）、120 个 `PKM2` 分子五步串联漏斗与节电实测（**c**）、多链 `FP8` 无参考指标 `≥ 43.6%` 误报边界（**d**） |
| [`fig8_probebench_and_ablation.pdf`](atlas_ncs/out/fig8_probebench_and_ablation.pdf) / `.png` | **图 8（`AtlasProbeBench` 基准与多药物消融）**：跨四原则 24 族（`n=192`）检出率矩阵与活体捕获 `16/19` 项（**a**）、25 种 FDA 药物跨工具 `ProLIF` 相互作用与镜像对映体消融（**b**）、`RTX PRO 6000` 水合势能拆分缩放与 24 种电离药 `GFN2-xTB` 电荷守恒（**c**）、单原则损失归因与四步逐级恢复瀑布（**d**） |

---

## 2. 早期离线胶囊回归基线脚本（`build_all_figures.py`）

同目录下的 `build_all_figures.py`、`plotting.py` 与 `fig1_taxonomy.py`–`fig6_campaign_unified.py`（输出至 `out/`）仅作为第一阶段离线复现胶囊与自动化集成测试 [`tests/integration/test_public_figures.py`](../../tests/integration/test_public_figures.py) 的向后兼容回归夹具保留；正式论文配图请统一使用上方的 `atlas_ncs/` 套件。
