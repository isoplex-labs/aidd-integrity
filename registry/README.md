# 静默失效明细总表持续扩充指南（Extensible Registry Guide）

本目录是《现代 AI 药物设计计算工具链的静默失效图谱》（*An atlas of silent failures in modern AI drug design toolchains*）补充材料全量明细总表（**补充表 S1 / S2**）的**唯一可扩展数据入口与规范定义**。

由于底层工具链与源码级深度排查仍在持续推进，为避免手工维护多份 Markdown / CSV 导致数字前后不一致，仓库采用**“结构化单源输入 → 脚本自动校验并编译全套补充表”**机制。

---

## 一、四条核心分类原则编码（`principle` 字段取值）

新增任何一条静默失效记录时，按其所在流转环节与物理/计算根因填入以下 5 个编码之一：

| 编码 | 对应原则名称 | 归类判据 |
| :---: | :--- | :--- |
| `P1` | **原则一 · 跨软件信息无损** | 文件格式解析/写出（`.pdbqt`、`.sdf`、`.pdb`、`.cif`、`.mol2`、`.gro`、`.top`、`.tpr`、`.dcd`）、力场参数表移植、原子类型/元素/形式电荷/成键/立体构型在跨工具交接时静默丢失或错位 |
| `P2` | **原则二 · 生成与打分对齐** | 结构生成、引导势、约束条件、几何冲突质检（如 `PoseBusters`）、自由能原子映射（`Kartograf`/`Lomap`）与亲和力/特异性打分模块之间各自采用不同假设，或高置信度掩盖错误结合 |
| `P3` | **原则三 · 并行与初态独立** | 多线程竞争、批次共享随机数流、`PYTHONHASHSEED` 抖动、实例缓存残留、未清零栈/堆内存与越界读取、状态初始化先后顺序颠倒（如 `GROMACS HMR`、`grompp -t`）、异步 CUDA 流失步 |
| `P4` | **原则四 · 数值精度够分辨** | 低精度浮点（`FP32`/`BF16`/`FP8`）大底数吃掉小能量、浮点转整数截断、编译分块归约漏边界掩码、弧度/角度或晶胞约化算术失真、中位数平稳掩盖尾部崩塌 |
| `B0` | **公开基准与数据底座卫生** | 社区公认评测基准数据集（如 `LIT-PCBA`、`OpenFE IndustryBenchmarks`、`CycPeptMPDB-4D` 等）自身携带的受体拓扑倒序、同分子活性矛盾标签或三维连接错配 |

---

## 二、三种零摩擦扩充方式

### 方式 1：直接向 `registry/custom_additions.csv` 追加一行（推荐单条或小批新增）
打开 [`registry/custom_additions.csv`](custom_additions.csv)，按表头追加一行（或使用下方命令行一键写入）：

```bash
python3 scripts/build_supplementary_registry.py --add \
  --id "EXT-001" \
  --principle "P1" \
  --severity "CRITICAL" \
  --tool "ToolName" \
  --version "1.2.3" \
  --stage "分子对接与化学表征" \
  --trigger "默认触发" \
  --location "src/parser.cpp:120-135" \
  --mechanism "解析器未读取电荷符号列，将负电荷基团静默转为中性" \
  --impact "50 个测试药物中 18 个净电荷错位，单点能偏移 +24.5 kcal/mol" \
  --upstream "最新 HEAD 未修复" \
  --guard "交接处运行电荷–电子奇偶校验并改用 SDF V3000 模板传递" \
  --evidence "evidence/supplementary_w16_w18/README.md"
```

### 方式 2：放入新一轮批量源码取证表 `evidence/native_core_hunt/native_core_candidates_r*.csv`
若团队完成了新一轮批量排查（如第三轮 `native_core_candidates_r3.csv`），只需沿用 `r1/r2` 相同列名放入 `evidence/native_core_hunt/` 目录（可选增加 `principle` 列指定 `P1..P4`，未指定时编译器会自动按源码位置与机理归类），运行重编译命令即可自动合入总表。

### 方式 3：一键重新编译与一致性校验

```bash
# 重新编译生成补充材料总表 Markdown、Supplementary Data S1/S2 CSV 与 JSON 数据库
python3 scripts/build_supplementary_registry.py

# 仅做严格离线校验（检查无重复 ID、无空字段、证据路径全部存在、生成的表与源数据严格同步）
python3 scripts/build_supplementary_registry.py --check
```

---

## 三、自动生成的产物清单

每次运行 `python3 scripts/build_supplementary_registry.py` 会同步刷新以下 4 份文件：

1. [`manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)：供阅读与审稿使用的完整中文补充总表（含分类统计看板、补充表 S1 全量静默失效明细、补充表 S2 正面设计标杆与阴性对照）。
2. [`evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv)：供期刊投稿系统上传的 `Supplementary Data 1` 标准 UTF-8 CSV。
3. [`evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv)：供期刊上传的 `Supplementary Data 2` 正面基线与阴性对照 CSV。
4. [`registry/master_silent_failures_registry.json`](master_silent_failures_registry.json)：带 JSON Schema 校验与汇总统计的机器可读总库。
