# 静默失效明细总表持续扩充指南（Extensible Hierarchical Registry Guide · Schema v2.0.0）

本目录是《现代 AI 药物设计计算工具链的静默失效图谱》（*An atlas of silent failures in modern AI drug design toolchains*）补充材料全量明细总表（**补充表 S1 / S2**）的**唯一可扩展数据入口与规范定义**。

为保证正文、主图（如实时读取 JSON 总库绘制双层流向条形图的 `Fig. 1`）与多份补充数据表完全一致，仓库采用**“结构化单源输入 → `scripts/build_supplementary_registry.py` 自动去重、分层映射并编译全套产物”**机制。

---

## 一、二级层级分类体系（6 大一级类别 `C1–C6` × 19 种具体错误模式 `M01–M19`）

编译器将每条记录自动归入以下 **6 大类别 × 19 种具体错误模式**，并分配形如 `ATL-C1-001` 的统一层级编号（同时向后兼容保留早期 `P1..P4 / B0` 原始字段）：

| 一级编码 | 一级类别名称 | 二级模式编码与名称（`pattern_id` / `pattern_code`） |
| :---: | :--- | :--- |
| **`C1`** | **第一类 · 分子结构与力场参数在文件读写、预处理和转换中被改写** | `M01` (`1.1`) 文件格式列宽限制或非标准字段导致元素、电荷与成键被读错<br>`M02` (`1.2`) 结构标准化与蛋白修补工具在自动清理时生成非天然异构体<br>`M03` (`1.3`) 力场参数与物理单位在跨软件转换时丢失或换算错误<br>`M04` (`1.4`) 同一个手性分子换一种等价的字符串写法就得到不同特征与排名 |
| **`C2`** | **第二类 · 结构生成与能量打分阶段的分子构象或物理环境不一致** | `M05` (`2.1`) 结构生成与亲和力打分两个阶段使用了不同的配体构象<br>`M06` (`2.2`) 计算接口在传递分子时丢失净电荷、自旋状态、金属辅因子或周期边界设置<br>`M07` (`2.3`) 相对结合自由能计算中的手性原子配对错误与多阶段积分顺序打乱 |
| **`C3`** | **第三类 · 并行运行、历史数据残留与模拟启动顺序导致结果不可复现** | `M08` (`3.1`) 连续处理多个分子或多帧结构时混入了前一个样本的数据<br>`M09` (`3.2`) 多线程读取顺序不固定或同批次分子共用随机数序列<br>`M10` (`3.3`) 底层局部变量未清空、显卡后台计算未等待完成或动力学启动步骤顺序写反 |
| **`C4`** | **第四类 · 低精度浮点数、底层编译器与数值边界引发的精度失真** | `M11` (`4.1`) 几何叠合、周期边界与自由能统计函数在极端数值或舍入误差下给出错误结果<br>`M12` (`4.2`) 体系总能量基数过大，超出了单精度浮点数的有效位数<br>`M13` (`4.3`) 深度学习编译器合并计算步骤时算错总能量，且因导数为零绕过受力检查<br>`M14` (`4.4`) 8 位低精度（`FP8`）推理整体中位数看似正常，但个别复合物严重偏离且不同显卡结果不一致 |
| **`C5`** | **第五类 · 质量评估指标自身算错与公开评测基准存在数据错误** | `M15` (`5.1`) 评估指标写错几何或物理公式，甚至旋转分子角度就会改变合格结论<br>`M16` (`5.2`) 无参考结构检查漏检手性翻转，或打分函数因数组截断、保底分给出虚假合格结果<br>`M17` (`5.3`) 模型自评高置信度掩盖错误结合，且公开基准数据集自身包含错误结构与矛盾标签 |
| **`C6`** | **第六类 · 软件依赖版本锁死、正式发行版滞后与版本升级引入退化** | `M18` (`6.1`) 上游底层框架虽已修复，但下游软件锁定旧版依赖或正式发行版滞后<br>`M19` (`6.2`) 包管理器正式发行版长期落后于开发主分支，或版本升级丢掉精度保护及公开缺陷长期未合入 |

---

## 二、三种扩充方式

### 方式 1：向 `registry/custom_additions.csv` 追加单条或小批记录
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
  --mechanism "解析器未读取电荷符号列，将负电荷基团转为中性" \
  --impact "50 个测试药物中 18 个净电荷改变，单点能偏移 +24.5 kcal/mol" \
  --upstream "最新 HEAD 未修复" \
  --guard "交接处运行电荷–电子奇偶校验并改用 SDF V3000 模板传递" \
  --evidence "evidence/supplementary_w16_w18/README.md"
```

### 方式 2：放入新一轮批量源码取证表 `evidence/native_core_hunt/native_core_candidates_r*.csv`
若完成了新一轮批量排查（如 `native_core_candidates_r6.csv`），沿用既有列名放入 `evidence/native_core_hunt/` 目录并运行重编译脚本，编译器将自动完成去重检查与 `C1–C6` / `M01–M19` 二级归类。

### 方式 3：一键重新编译与严格离线校验

```bash
# 重新编译生成补充总表 Markdown、Supplementary Data S1/S2 CSV 与 JSON 总库
python3 scripts/build_supplementary_registry.py

# 严格离线一致性校验（检查无重复 ID、无空字段、证据路径存在、所有生成表与源数据一致）
python3 scripts/build_supplementary_registry.py --check
```

---

## 三、自动生成的产物清单

每次运行 `python3 scripts/build_supplementary_registry.py` 会同步刷新以下 4 份文件：

1. [`manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md`](../manuscript/SUPPLEMENTARY_MASTER_REGISTRY.md)：中文补充材料总表（含 `6 × 19` 二级层级统计表、分六大类的补充表 S1 全量明细 `438` 项、补充表 S2 参考基线与阴性对照 `89` 项）。
2. [`evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S1_SILENT_FAILURES.csv)：期刊投稿标准 UTF-8 CSV（`Supplementary Data 1`，首列含 `atlas_id`、`category_id`、`pattern_id`、`pattern_code`）。
3. [`evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv`](../evidence/tables/SUPPLEMENTARY_DATA_S2_POSITIVE_NEGATIVE_CONTROLS.csv)：期刊投稿标准 UTF-8 CSV（`Supplementary Data 2`，`89` 项参考基线与阴性对照）。
4. [`registry/master_silent_failures_registry.json`](master_silent_failures_registry.json)：`schema_version: "2.0.0"` 机器可读总库（供 `Fig. 1` 等可视化脚本实时读取）。
