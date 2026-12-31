# 论文手稿、补充材料总表与出版级主图导航

本目录围绕正式定稿标题 **《现代 AI 药物设计计算工具链的静默失效图谱》**（*An atlas of silent failures in modern AI drug design toolchains*，面向 *Nature Computational Science* `Analysis` 栏目）组织。

## 核心文档清单

1. **[`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)**  
   中文正文定稿：涵盖摘要、引言、按 **6 大类别 × 19 种具体错误模式**展开的结果章节、公开代码暴露率与早期损耗粗略情景估算、亚毫秒级自动接口校验与 120 分子五步串联湿实验验证、多药物修复消融与配套轻量级诊断探针集、讨论、方法、图注及参考文献，完整嵌入全套 8 张双栏主图。
2. **[`SUPPLEMENTARY_MASTER_REGISTRY.md`](SUPPLEMENTARY_MASTER_REGISTRY.md)**  
   补充材料全量明细总表（由 [`scripts/build_supplementary_registry.py`](../scripts/build_supplementary_registry.py) 自动校验编译，支持随深度排查持续一键扩充）：
   - **补充表 S1（Supplementary Data 1）**：按 **6 大类别 × 19 种具体错误模式**归类的 `438` 条静默失效记录（含 `382` 项截至最新上游 `HEAD` 仍未修复的活体实测记录、`3` 项极端边界记录，以及单独归入第六类的 `53` 项正式发行版滞后/长期未合入公开缺陷记录）。
   - **补充表 S2（Supplementary Data 2）**：`89` 项正面工程参考基线与底层实测清白阴性对照。
3. **[`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)**  
   标题选型依据、客观学术写作规范、`6 大类别 × 19 种具体错误模式`层级结构与排序逻辑，以及图 1–图 8 的定稿分镜规格。
4. **[`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)**  
   *Nature Computational Science* `Analysis` 栏目定位、审稿评估要点，以及 2025–2026 年同期相关文献的礼貌引用与增量边界说明。
5. **[`figures/atlas_ncs/`](figures/atlas_ncs/)**  
   按 *Nature Portfolio* `183 mm` 双栏物理尺寸、Okabe–Ito 色盲安全色板、Mol\* 活性口袋三维结构渲染与 Type-42 可编辑矢量 PDF + `600 DPI` PNG 规范构建的全套 8 张主图源码与成品（位于 `figures/atlas_ncs/out/`）。
