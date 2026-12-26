# W14 · Atlas v0.2 SDK 与离线审计 CLI

[Atlas 目录](../evidence/atlas_catalog.json) 收录 W1–W11 的 20 项正向对照、76 个实例和 3 类加速边界。P1–P4 描述故障机制，S0 单列输入来源。原始证据、12 项旧账本和 7 份证书保持独立。所有结论只适用于所列版本、输入和测量终点。

## 安装与使用

在仓库根目录运行 `python -m pip install .`，需要 SMILES 比较时安装 `python -m pip install '.[chem]'`。静态审计只需要基础依赖。沿用现有的 `aidd-integrity` 入口和发行包版本 `0.1.0`。SDK 的 `ATLAS_VERSION` 和目录的 `schema_version` 均为 `0.2.0`。

```sh
aidd-integrity predict-boundary --precision fp32 --e0-per-atom -750 --unit eV --n-atoms 960 --eps-kcal 1 --json
aidd-integrity audit-mdp run.mdp --notunepme
aidd-integrity audit-top processed.top
aidd-integrity audit-sdf input.sdf --fix-out checked.sdf
aidd-integrity atlas-summary --root .
```

五个命令都支持 `--json`。审计退出码为 `0` 通过、`1` 检出风险或必要证据不全、`2` 参数或文件错误。`audit-sdf` 按原始输入返回状态，修复副本需另行复检。输出路径必须尚不存在。`doctor` 与 `campaign --check` 的行为不变。

- 能量默认按 kcal/mol 存储。`--unit eV` 先在 eV 数值上取间距，再换算成 kcal/mol。上例得到 `N_crit=242`、`ULP_kcal_mol≈1.44128424` 和 `BREACH`。
- PME 调优属于 `mdrun`。按实际启动参数传入 `--tunepme` 或 `--notunepme`。只声明 PME 而缺少启动信息时报告 `PME_TUNING_UNVERIFIED`。
- `atlas-summary` 优先读取显式根目录。未指定时查找当前目录和源码仓库，独立 wheel 自带与目录同步校验的精简摘要。读取完整目录使用 `load_atlas_catalog(Path("."))`，传入含 `evidence/` 的仓库根目录。

## Python 接口

```python
from pathlib import Path
from aidd_integrity import audit_cofactor_and_affinity_mask, load_atlas_catalog

catalog = load_atlas_catalog(Path("."))
check = audit_cofactor_and_affinity_mask(["HEM"], ["HEM", "LIG"], 0)
assert check["phi_chem"] and not check["phi_meta"]
```

下表的函数同时从 `aidd_integrity` 和 `aidd_integrity.contracts` 导出。审计字典含 `passed`、`status`、`violations`、`prescription` 及相应测量值。调用方应先判断 `passed`，再读取具体原因。静态检查通过只覆盖传入的条件。

| 范围 | 接口 | 判据和用法 |
| --- | --- | --- |
| P1 | `predict_ncrit_boundary` | 对 kcal/mol 总量使用 `floor(2^b × ε × safety_factor / abs(mean_E0))`，默认安全系数 0.5。检查舍入后间距，溢出时 ULP 为 `null`。守卫只约束标量读出，仍需核验求和和力。 |
| P4 | `audit_mlip_calculator_state`、`audit_qm_stream_policy` | 首次使用的前电荷为 `None`。电荷切换时重置或新建计算器。SCF 和梯度保持默认流，启动阻塞仅用于诊断，生产判据见 `production_safe`。 |
| P2 | `audit_smiles_order_chirality` | 用 RDKit 规范原子排名对齐至少两个 SMILES，分别报告真实身份差异与局部 CW/CCW 翻转。缺少 RDKit 时返回 `ERROR`。 |
| P2 | `audit_sdf_v2000_valence_hygiene`、`sanitize_v2000_valence` | 报告从 1 开始的记录、原子和行号。仅将 V2000 原子块第 49–51 列的非零覆盖改为零，保留换行和其他字节。显式价态可能有意指定，使用副本前应与模板核验身份。 |
| P2 | `audit_cif_vs_pdb_residue_indexing` | CIF 作者和标签列表须按同一物理残基逐行配对。按链和闭区间比较 PDB、CIF 作者编号及标签编号实际选中的残基。 |
| P2 | `audit_gromacs_topology_cmap` | 在展开的拓扑中按五原子类型键核对中央残基。未展开的包含文件或未解析项单列。碰撞是复核信号，错误项数需要原始网格。 |
| P2 | `audit_covalent_cif_export` | 期望键为 `(链, 残基号, 原子, 配体链, 配体原子)`。按两个方向匹配 `_struct_conn` 共价记录，距离或金属配位不能替代显式键。 |
| P3 | `audit_cofactor_and_affinity_mask` | 按计量数检查实体，直接配对数为零时单独告警。未提供配对数时 `phi_meta` 为 `None`。 |
| P3 | `audit_stage1_stage2_consistency` | 逐个比较稳定键对应的 CIP 标签或 SMILES，检查缺失及新增键。输入须为受体对齐后的配体 RMSD，默认超过 2 Å 报警。 |
| P4 | `audit_gromacs_mdp_hmr`、`audit_parmchk2_cli_flags` | 质量重分配因子大于 1 且同时生成初速时告警。应先固定质量，再生成初速并核验初温。GAFF2 只认证明确的单个 `-s 2`。 |

## 证据边界与验证

- 每条记录通过 `source`、JSON Pointer 和目录中的 SHA-256 定位。Regime I 的 14 条记录保留各自基线、精确或有界判据，覆盖 1.13×–23.62×。只有 7 条 `CERT-` 记录来自冻结证书。
- Regime II 的 `det_select` 在 60 个样本上无联合失败，保留 4 个独立几何告警。3.81 和 6.83 μs 是 W9 归档探针的每例中位数。W5 的 1.60× 只覆盖筛选与 MD。
- Regime III 的第二种子下，BF16 和 medium 漏掉了 8K4Q 样本 0 的接触归零，FP8 漏掉 1IRA 和 9GOX。W9 的 120 个突变姿势均无严重侧链碰撞，仍有两例排序反转和一例效应漏判。
- 基础环境运行 `PYTHONPATH=src python -m pytest -q` 共 130 项，含原有 49 项。加入 RDKit 2026.09.3 后共 135 项，覆盖 W7 的 250 对 SMILES。两组均无失败或跳过。另对照 66,755 个浮点间距。
- 验收包括 `python repro/check_evidence.py`、`python repro/scripts/run_public_campaign_eval.py --check`、`python scripts/verify_all.py` 和隔离安装后的五个 CLI 命令。脚本均以 `PYTHONPATH=src` 运行。新测试见 [契约](../tests/unit/test_atlas_contracts.py) 与 [CLI 及证据回放](../tests/integration/test_atlas_cli_and_catalog.py)。
