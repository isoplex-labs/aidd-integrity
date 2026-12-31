# 论文手稿、补充材料总表与出版级主图导航

本目录服务于 *Nature Computational Science*（`Analysis` 栏目）及抢先预印本 `v1` 单图定稿（正文仅包含 **1 张全景主图 `图 1` + 3 张核心定量汇总表 `表 1–3`**，零悬空图号），补充材料采用“正文 50 篇主引文 + 26 篇方法专属引文 + 补充表 S0 全量 110 款被测软件原始文献 `[S1]–[S123]`”的三层引文体系。

## 核心文档清单

1. **[`MANUSCRIPT_BIORXIV_V1_EN.md`](MANUSCRIPT_BIORXIV_V1_EN.md)** & **[`biorxiv_v1/`](biorxiv_v1/)**  
   **`bioRxiv v1` 全英文正式提交包（采用 `Isoplex Labs Technical Report Template v1.6` 编译）**：
   - [`biorxiv_v1/Manuscript_bioRxiv_v1.pdf`](biorxiv_v1/Manuscript_bioRxiv_v1.pdf)（主手稿 PDF，含嵌入的全英文 `Figure 1`、`Table 1–3` 与 76 篇文献；署名：`Jianyu Lin, Zhengwang Luo, Binbin Su*`，`Isoplex Labs`）
   - [`biorxiv_v1/Supplementary_Information_bioRxiv_v1.pdf`](biorxiv_v1/Supplementary_Information_bioRxiv_v1.pdf) & [`SUPPLEMENTARY_INFORMATION_EN.md`](SUPPLEMENTARY_INFORMATION_EN.md)（全英文补充材料 PDF 与 Markdown：双维度层级分布总表、`110` 款被测组件清单 `Table S0`、`610` 条静默失效全量明细 `Table S1`、`146` 项正阴性对照 `Table S2` 与 `[S1]–[S123]` 文献）
   - [`biorxiv_v1/Supplementary_Data_0_Software_Inventory_110.csv`](biorxiv_v1/Supplementary_Data_0_Software_Inventory_110.csv) · [`biorxiv_v1/Supplementary_Data_1_Silent_Failures_610.csv`](biorxiv_v1/Supplementary_Data_1_Silent_Failures_610.csv) · [`biorxiv_v1/Supplementary_Data_2_Verified_Controls_146.csv`](biorxiv_v1/Supplementary_Data_2_Verified_Controls_146.csv)（纯英文机器可读补充数据表，已通过零中文字符校验）
   - [`biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md`](biorxiv_v1/BIORXIV_SUBMISSION_CHECKLIST.md)（投稿门户一键复制元数据、摘要与上传清单）
2. **[`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)**  
   与英文定稿严格一一对应的单图中文定稿：涵盖精炼摘要、历史纵深引言、110 款组件事前纳入与单根因去重准则、图谱通用不变量定向筛查、`6 大类别 × 19 种具体错误模式`双维度独立展开结果、核心 `图 1` 与正文 `表 1–3`、一一对齐的 `G1–G6` 亚毫秒校验与分阶段全队列串联验证、讨论、方法及 50 篇核准主引文 + 26 篇方法引文。
2. **[`REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md`](REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md)**  
   **红队源码纠错来龙去脉与 `Figure 1 (a–d)` 逐面板新旧数字对齐指南**：详列相比 `commit c71787a` 的 3 项台账修正与 8 项正文纠偏，以及 `Figure 1` 四个子面板（`a / b / c / d`）所有发生微调的格子、柱高、气泡与桑基数值新旧对照表。
3. **[`SUPPLEMENTARY_MASTER_REGISTRY.md`](SUPPLEMENTARY_MASTER_REGISTRY.md)**  
   补充材料全量总表（由 [`scripts/build_supplementary_registry.py`](../scripts/build_supplementary_registry.py) 自动校验编译）：
   - **双维度层级统计表**：同时列出独立缺陷位点数与受影响被测组件比例（款 / `110`）。
   - **补充表 S0（Supplementary Data 0）**：全部 `110` 款被测开源软件、结构评估工具与公开基准的版本、纳入依据、检出计数与原始文献引用。
   - **补充表 S1（Supplementary Data 1）**：`610` 条静默失效全量明细（`529` 项 `HEAD` 未修 + `3` 项边界 + `78` 项第六类依赖锁死/版本滞后/公开 Issue 或未合入 PR）。
   - **补充表 S2（Supplementary Data 2）**：`146` 项正面工程参考基线与底层清白阴性对照。
   - **Supplementary References（`[S1]–[S123]`）**：全部 `110` 款被测工具的原始发表文献。
4. **[`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)**  
   NCS `Analysis` 体例规范、三层引文规则、双维度反计数偏差设计与 `C1–C6 ↔ G1–G6` 对齐架构。
5. **[`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)**  
   同行审稿评估与 2025–2026 年同期相关文献的礼貌引用与增量边界说明。
6. **[`figures/fig1_atlas_overview.jpg`](figures/fig1_atlas_overview.jpg)**  
   抢先预印本 `v1` 单图版正式出版级全英文主图 `Figure 1 (a–d)`（与红队校准后的 `110` 款组件、`610` 处独立根因、`19` 种错误模式、`146` 项对照、桑基流向与分层统计逐位对齐；矢量 PDF 与 PNG 同步归档于 `figures/atlas_ncs/out/fig1_atlas_overview.{pdf,png}`）。
