# 论文手稿、补充材料总表与出版级主图导航

本目录围绕正式定稿标题 **《现代 AI 药物设计计算工具链的静默失效图谱》**（*An atlas of silent failures in modern AI drug design toolchains*，面向 *Nature Computational Science* `Analysis` 栏目）组织，已清除早期过渡提纲与调研草稿。

## 核心文档清单

1. **[`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)**  
   精磨中文正文定稿（摘要、引言、按四条原则展开的结果主线、真实生态暴露与研发损耗估算、亚毫秒跨接口防范与五步串联湿实验验证、`AtlasProbeBench` 跨四原则 24 族通用诊断探针基准与多药物修复消融、讨论、方法及参考文献），完整嵌入全套 8 张双栏主图。
2. **[`SUPPLEMENTARY_MASTER_REGISTRY.md`](SUPPLEMENTARY_MASTER_REGISTRY.md)**  
   补充材料全量明细总表（由 [`scripts/build_supplementary_registry.py`](../scripts/build_supplementary_registry.py) 自动校验生成，支持随深度排查持续一键扩充）：
   - **补充表 S1（Supplementary Data 1）**：按四条核心原则与公开基准底座归类的 `307` 项活体实测静默失效明细（含 `28` 项跨工具交接缝/加速开关主干机制 + `279` 项严格去重的最新上游 `HEAD` 未修复源码级缺陷），另分列 `3` 项边界发现与 `22` 项已修/已登记版本对照。
   - **补充表 S2（Supplementary Data 2）**：`77` 项正面工程设计标杆与底层实测清白阴性对照。
3. **[`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)**  
   单主角标题选型理由、五项反成果通胀与去 AI 味写作标尺、四条底层原则的完备性与排序依据，以及图 1–图 8 的定稿分镜规格。
4. **[`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)**  
   *Nature Computational Science* `Analysis` 栏目定位、同行审稿防御策略，以及 2025–2026 年 8 组同期局部文献的礼貌引用与增量切割红线。
5. **[`figures/atlas_ncs/`](figures/atlas_ncs/)**  
   按 *Nature Portfolio* `183 mm` 双栏物理尺寸、Okabe–Ito 色盲安全色板、Mol\* 无雾化高倍活性口袋渲染与 Type-42 可编辑矢量 PDF + `600 DPI` PNG 规范构建的全套 8 张主图源码与成品（位于 `figures/atlas_ncs/out/`）。
