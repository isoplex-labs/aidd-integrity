# 论文手稿、补充材料总表与出版级主图导航

本目录同时维护 **`bioRxiv v2` / *Nature Computational Science*（`Analysis`）全套多图提交包**（`116` 款组件、`647` 条 S1 根因、`170` 项 S2 对照、`Main Figures 1–6`、`Extended Data Figures 1–2`、`Main Tables 1–3`、`Extended Data Tables 1–2`、`[1]–[82]` 主/方法引文 + `[S1]–[S129]` 补充引文）以及只读锁定的已投稿 **`bioRxiv v1` 单图存档**（`110` 款组件、`610` 条根因、`146` 项对照）。

## 一、`bioRxiv v2` / *Nature Computational Science* 全套提交包（当前主力）

1. **[`MANUSCRIPT_BIORXIV_V2_EN.md`](MANUSCRIPT_BIORXIV_V2_EN.md)** & **[`biorxiv_v2/`](biorxiv_v2/)**  
   **`bioRxiv v2` 全英文正式提交包（采用未修改的 `Isoplex Labs Technical Report Template v1.6` 经 `Tectonic` 编译，零 CJK 字符、零未定义引文）**：
   - [`biorxiv_v2/Manuscript_bioRxiv_v2.pdf`](biorxiv_v2/Manuscript_bioRxiv_v2.pdf)（完整主手稿 PDF：内嵌 `6` 张矢量主图 `Fig. 1–6`、`2` 张矢量扩展数据图 `Extended Data Fig. 1–2`、`Tables 1–3`、`Extended Data Tables 1–2` 与 `82` 篇 BibTeX 引文；署名：`Jianyu Lin, Zhengwang Luo, Binbin Su*`，`Isoplex Labs`）
   - [`biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf`](biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf) & [`SUPPLEMENTARY_INFORMATION_V2_EN.md`](SUPPLEMENTARY_INFORMATION_V2_EN.md)（全英文补充材料 PDF 与 Markdown：双维度汇总表、`Table S0` [`116` 组件]、`Table S1` [`647` 条明细]、`Table S2` [`170` 项对照]、`Table S3` [`W20` `141,710` 行反事实 + `18` 查询 `356` 仓库 GitHub 暴露普查]、`PKT-01`–`PKT-15` 离线披露索引与 `[S1]–[S129]` 补充引文）
   - [`biorxiv_v2/Supplementary_Data_0_Software_Inventory_116.csv`](biorxiv_v2/Supplementary_Data_0_Software_Inventory_116.csv) · [`biorxiv_v2/Supplementary_Data_1_Silent_Failures_647.csv`](biorxiv_v2/Supplementary_Data_1_Silent_Failures_647.csv) · [`biorxiv_v2/Supplementary_Data_2_Verified_Controls_170.csv`](biorxiv_v2/Supplementary_Data_2_Verified_Controls_170.csv)（纯英文机器可读 CSV，`0` CJK 字符）
   - [`biorxiv_v2/BIORXIV_V2_SUBMISSION_CHECKLIST.md`](biorxiv_v2/BIORXIV_V2_SUBMISSION_CHECKLIST.md)（门户投稿一键复制元数据、`240`-词摘要与上传清单）
   - [`biorxiv_v2/V1_TO_V2_REVISION_SUMMARY.md`](biorxiv_v2/V1_TO_V2_REVISION_SUMMARY.md) & [`biorxiv_v2/FIG1_V1_TO_V2_SYNC_GUIDE.md`](biorxiv_v2/FIG1_V1_TO_V2_SYNC_GUIDE.md)（`v1 → v2` 增量修订摘要与 `Figure 1` 逐面板数字同步对照）
2. **[`MANUSCRIPT_DRAFT_V2_ZH.md`](MANUSCRIPT_DRAFT_V2_ZH.md)**  
   与 `MANUSCRIPT_BIORXIV_V2_EN.md` 逐章逐表逐图对齐的中文 v2 全套正文稿（覆盖 `116` 款组件、`647` 条 S1、`170` 项 S2、Round-9 六包补齐、`W20` 反事实、`896` 个独立分类公开仓库评估、`aidd-integrity v0.2.0` 及 `[1]–[82]` 文献）。
3. **[`figures/atlas_ncs_en/out/`](figures/atlas_ncs_en/out/)**  
   纯英文 NCS 出版级多图套件（`183 mm`，`600 DPI` PNG + 矢量 PDF，均通过零 CJK 与零缺字核验，由 `python3 manuscript/figures/atlas_ncs_en/build_ncs_atlas_en.py` 一键重建）：
   - `fig1_atlas_overview.{png,pdf}` · `fig2_principle1_lossless.{png,pdf}` · `fig3_principle2_alignment.{png,pdf}` · `fig4_principle3_determinism.{png,pdf}` · `fig5_principle4_precision.{png,pdf}` · `fig6_ecosystem_and_remediation.{png,pdf}`
   - `ed_fig1_cost_and_overhead.{png,pdf}` · `ed_fig2_live_environment_audit.{png,pdf}`

## 二、已投稿 `bioRxiv v1` 锁定存档与辅助档案

4. **[`MANUSCRIPT_BIORXIV_V1_EN.md`](MANUSCRIPT_BIORXIV_V1_EN.md)** · **[`MANUSCRIPT_DRAFT_ZH.md`](MANUSCRIPT_DRAFT_ZH.md)** · **[`biorxiv_v1/`](biorxiv_v1/)**  
   已提交的 **`bioRxiv v1` 锁定只读存档**（`110` 款组件、`610` 条根因、`146` 项对照、`Figure 1` 单图版、`76` 篇文献、`[S1]–[S123]`；`biorxiv_v1/` 目录保持原样未修改）。
5. **[`SUPPLEMENTARY_MASTER_REGISTRY.md`](SUPPLEMENTARY_MASTER_REGISTRY.md)**  
   由 [`scripts/build_supplementary_registry.py`](../scripts/build_supplementary_registry.py) 自动维护的完整主台账 Markdown 视图（`116` 款软件 / `647` 条 S1 / `170` 项 S2 / `[S1]–[S129]`）。
6. **[`REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md`](REDTEAM_AUDIT_AND_FIG1_SYNC_GUIDE.md)** · **[`EDITORIAL_DESIGN_AND_STORYBOARD.md`](EDITORIAL_DESIGN_AND_STORYBOARD.md)** · **[`SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md`](SUBMISSION_RISKS_AND_2026_COLLISION_MAP.md)**  
   红队源码纠错记录、NCS `Analysis` 叙事与编辑设计规范及 2025–2026 年同期文献边界对照表。
