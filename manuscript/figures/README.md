# 论文主图与扩展数据图套件（`atlas_ncs_en/`）

## 1. 正式投稿图表套件（`atlas_ncs_en/`：正文 6 张纯英文主图 + 2 张扩展数据图）

严格遵循 *Nature Computational Science*（`Analysis`）双栏 `183 mm` 出版规范与零随机数绘图的科研诚信标准：除 **Fig. 1a** 复用已归档 `v1` 四场景示意图（`manuscript/figures/fig1_atlas_overview.jpg`，与锁定 `v1` 存档逐字节一致）并在 `v2` 中动态读取 `evidence/codex_w11/w11_multichain_precision_samples.csv` 配对 `sample 1` 将场景二副标题修正为 `sample-1 pLDDT = 85.4`（与 `64.3 Å` 抗原对齐 `Fab` Cα 质心偏移同属一样本，锁定 `v1` 目录不动）外，其余全部定量数据面板（**Fig. 1b–d** 至 **Extended Data Fig. 2d**）均由 [`atlas_ncs_en/`](atlas_ncs_en/) 直接从 `evidence/` 原始 CSV/JSON 与 `registry/master_silent_failures_registry.json` 读取并输出至 [`atlas_ncs_en/out/`](atlas_ncs_en/out/)（`600 DPI` PNG + 内嵌 `DejaVu Sans` 矢量 PDF，零 CJK 字符），构建器在运行期通过双向 `open` 钩子核验实际打开文件与逐面板原始文件溯源清单 [`atlas_ncs_en/out/panel_provenance_manifest.json`](atlas_ncs_en/out/panel_provenance_manifest.json) 精确相等（`68 == 68`）：

```bash
# 安装可选绘图依赖（声明于 pyproject.toml [project.optional-dependencies].figures）
pip install -e ".[figures]"
python3 manuscript/figures/atlas_ncs_en/build_ncs_atlas_en.py

# 或通过 uv 一键构建
uv run --extra figures python manuscript/figures/atlas_ncs_en/build_ncs_atlas_en.py
```

| 交付文件 | 对应手稿内容 |
| :--- | :--- |
| [`fig1_atlas_overview.{pdf,png}`](atlas_ncs_en/out/fig1_atlas_overview.png) | **Fig. 1**：代表性失效场景（**a**）、`19 × 116` 检测矩阵与独立软件级 `S2` 对照计数轨（**b**）、`647` 根因三列 Sankey 流向（**c**）、分层波及比例与 `HEAD` 修复现状（**d**） |
| [`fig2_principle1_lossless.{pdf,png}`](atlas_ncs_en/out/fig2_principle1_lossless.png) | **Fig. 2**：`PyG` FDA 手性药与 `3PBL` `sar234` 对接损失（**a**）、`Boltz-2`/`PoseBusters`/`REINVENT4`/`AiZynthFinder` 同端点立体保真（**b**）、`gufe` `7/7` 库仑偏移与 `PLINDER` 金属中和（**c**）、`OpenDDE`/`BioEmu-2` mmCIF 接缝与清洁对照（**d**） |
| [`fig3_principle2_alignment.{pdf,png}`](atlas_ncs_en/out/fig3_principle2_alignment.png) | **Fig. 3**：`W20`（`141,710` 行）下游决策反转 vs 非反转对照——`OpenADMET`（**a**）、`LAMMPS`（**b**）、`openmm-ml`（**c**）、`cinnabar`（**d**） |
| [`fig4_principle3_determinism.{pdf,png}`](atlas_ncs_en/out/fig4_principle3_determinism.png) | **Fig. 4**：MLIP/化学信息学状态残留与清洁对照（**a**）、`Boltz-2` 队列漂移与 `W8`/`W18` `Uni-Dock` 竞态（**b**）、`W10` `1UBQ`/`3HTB` `n=12/arm` 真实 `0–2 ps` 升温轨迹与 `PKM2 p043` `61` 帧真实接触采样轨迹（**c**）、第 9 轮有限偏差与非有限/零对照汇总（**d**） |
| [`fig5_principle4_precision.{pdf,png}`](atlas_ncs_en/out/fig5_principle4_precision.png) | **Fig. 5**：`480` 点盲测动态范围相图与逐点 `0.5 ULP` 理论界（**a**）、`300` 水 `NVE` 真实轨迹与 `Inductor 2.11` 4-GPU 零力误差统计（**b**）、四代 GPU `OpenMM 8.4` 漂移–吞吐帕累托前沿（**c**）、`270` 次 `FP8` 多链回放独立规则边界（**d**） |
| [`fig6_ecosystem_and_remediation.{pdf,png}`](atlas_ncs_en/out/fig6_ecosystem_and_remediation.png) | **Fig. 6**：`896` 个独立分类公开 GitHub 仓库暴露普查（**a**）、`10` 项核心任务配对提升（**b**）、`120` 分子 `PKM2` 五步漏斗与能耗（**c**）、单核 CPU 六组原始探针延迟与多药恢复消融（**d**） |
| [`ed_fig1_cost_and_overhead.{pdf,png}`](atlas_ncs_en/out/ed_fig1_cost_and_overhead.png) | **Extended Data Fig. 1**：`25` 药 × `12` 路径跨格式盲测（**a**）、`W11`/`W18` `GNINA` 清理恢复与 `1UBQ` 全长 `74` 残基 `ψ` 偏移（**b**）、`50,000` 次蒙特卡洛成本情景与 `P1–P4` 瀑布（**c**）、`parmchk2` 栈 ASLR 与 `RTX PRO 6000` 实测水合标度（**d**） |
| [`ed_fig2_live_environment_audit.{pdf,png}`](atlas_ncs_en/out/ed_fig2_live_environment_audit.png) | **Extended Data Fig. 2**：`8` 对临床激酶耐药突变含下界箭头（**a**）、`20` 对抗体诱饵 `ipTM`/`ipSAE` 校准与 `CYP3A4 (PDB 3NXU)` 血红素遗漏（**b**）、`PLINDER` 严格 `directed/test` 泄漏散点与基准卫生（**c**）、`RTX PRO 6000` `P1–P4` 实装探针与跨版本留存（**d**） |

## 2. 历史归档与自动化回归测试夹具

- `atlas_ncs/out/fig1_atlas_overview.{pdf,png}` 与 `atlas_ncs/assets_3d/` 仅作为已提交 `bioRxiv v1` 单图存档资产保留；旧版弃用中文脚本已移除，避免过时逻辑留在公共仓库。
- 同目录下的 `build_all_figures.py`、`plotting.py` 与 `fig1_taxonomy.py`–`fig6_campaign_unified.py` 仅作为离线复现胶囊与自动化集成测试 [`tests/integration/test_public_figures.py`](../../tests/integration/test_public_figures.py) 的回归夹具保留。
