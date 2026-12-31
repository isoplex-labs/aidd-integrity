# 论文手稿、补充材料总表与出版级主图导航

本目录严格对标 *Nature Computational Science*（`Analysis` 栏目）正式发稿体例组织，正文控制在精炼摘要与 **6 张双栏主图（零正文主表）**，扩展数据包含 2 张扩展数据表与 2 张扩展数据图，补充材料采用“正文 50 篇主引文 + 23 篇方法专属引文 + 补充表 S0 全量 87 款被测软件原始文献 `[S1]–[S100]`”的三层引文体系。

## 核心文档清单

1. **[`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)**  
   对标 NCS 正刊体例的中文手稿定稿：涵盖精炼摘要、历史纵深引言、87 款组件事前纳入与单根因去重准则、图谱通用不变量定向内部补全筛查、`6 大类别 × 19 种具体错误模式`双维度结果、一一对齐的 `G1–G6` 亚毫秒校验与分阶段全队列串联验证、讨论、方法、50 篇核准主引文 + 23 篇方法引文，以及末尾附带的 `扩展数据表 1–2` 与 `扩展数据图 1–2`。
2. **[`SUPPLEMENTARY_MASTER_REGISTRY.md`](SUPPLEMENTARY_MASTER_REGISTRY.md)**  
   补充材料全量总表（由 [`scripts/build_supplementary_registry.py`](../scripts/build_supplementary_registry.py) 自动校验编译）：
   - **双维度层级统计表**：同时列出独立缺陷位点数与受影响被测组件比例（款 / `87`）。
   - **补充表 S0（Supplementary Data 0）**：全部 `87` 款被测开源软件、结构评估工具与公开基准的版本、纳入依据、检出计数与原始文献引用。
   - **补充表 S1（Supplementary Data 1）**：`555` 条静默失效全量明细（`482` 项 `HEAD` 未修 + `3` 项边界 + `70` 项第六类版本滞后/公开缺陷）。
   - **补充表 S2（Supplementary Data 2）**：`125` 项正面工程参考基线与底层清白阴性对照。
   - **Supplementary References（`[S1]–[S100]`）**：全部 `87` 款被测工具的原始发表文献。
3. **[`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)**  
   NCS `Analysis` 体例规范、三层引文规则、双维度反计数偏差设计、`C1–C6 ↔ G1–G6` 对齐架构与 6 主图 + 2 扩展数据图分镜表。
4. **[`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)**  
   同行审稿评估与 2025–2026 年同期相关文献的礼貌引用与增量边界说明。
5. **[`figures/atlas_ncs/`](figures/atlas_ncs/)**  
   `183 mm` 双栏 6 张主图（`fig1`–`fig6`）与 2 张扩展数据图（`ed_fig1`–`ed_fig2`）生成器与 `600 DPI` PNG / Type-42 矢量 PDF 成品（位于 `figures/atlas_ncs/out/`）。
