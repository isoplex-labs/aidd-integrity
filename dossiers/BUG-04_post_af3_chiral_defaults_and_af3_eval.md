# 异常档案：后 AlphaFold 3 全原子共折叠模型默认推理手性失守与评估器盲区

**文档编号**：`AIDD-BUG-04`  
**所属层级**：`L3_STEREO_TOPOLOGY`（分子表征与立体化学层）  
**受影响上游**：
- `jwohlwend/boltz`（`v2.2.1`，MIT）
- `chaidiscovery/chai-lab`（`0.6.1`，Apache-2.0）
- `bytedance/Protenix`（`HEAD` `85767b8`，`2026-09-21`，Apache-2.0）
- `aqlaboratory/openfold-3`（`HEAD` `914f587`，`2026-12-23`，Apache-2.0）
- `google-deepmind/alphafold3`（`HEAD` `0b0f0aa`，`2026-12-21`，开源代码静态审计）

**硬件范围**：架构无关（模型架构、默认配置与化学信息学代码逻辑）  
**披露状态**：预印本同步公开

---

## 1. 跨五大 Post-AF3 共折叠生态默认手性机制横向审计表

| 模型 / 仓库 | 精确版本 / Commit | 默认推理是否启用手性势/投影？ | 精确源码位置与机制漏洞 | 实测 / 静态判定 |
| :--- | :--- | :---: | :--- | :--- |
| **Boltz-2** | `v2.2.1` | **否**（`--use_potentials` 默认关闭） | 默认 SMILES 推理不施加手性体积势；即使开启，`PlanarBondPotential` 仅过滤非单键，漏检单键 `C–N` 酰胺非平面畸变 | 实测大环肽默认模式 `24/24`（100%）翻转 2–5 个手性中心；小分子手性药测试见后续实机档案 |
| **Chai-1** | `0.6.1` | **否**（无推理期手性势） | 链内共价键未闭合；SMILES 扩散采样无硬手性势约束 | 实测非天然大环断环 `21/60`、手性翻转 `38/39` |
| **Protenix** | `85767b8` (`2026-09-21`) | **否**（`guidance.enable: False`） | `configs/configs_base.py#L185-L229`：训练无关引导（TFG）默认全局关闭；即使手动开启，`ChiralAtomPotential.weight` 默认 `0.0`（仅依赖投影） | 静态确认默认关闭（待实机小分子+大环验证开启前后翻转率） |
| **OpenFold3** | `914f587` (`2026-12-23`) | **否**（推理期零手性势模块） | `openfold3/core/model/` 无推理期手性/键长势约束；仅在输入特征化阶段生成 RDKit 参考构象（且其单测 `test_query.py#L143-L144` 记录历史上聚合物残基曾随机手性再生） | 静态确认（待实机小分子+大环验证） |
| **AlphaFold 3**（评估器静态审计） | `0b0f0aa` (`2026-12-21`) | —（仅审计开源评分模块） | `src/alphafold3/model/scoring/chirality.py#L30,L44-L55`：(1) `_CHIRAL_ELEMENTS = frozenset({'C', 'S'})` 遗漏手性磷 `P`（如瑞德西韦 Remdesivir、索磷布韦 Sofosbuvir 等重磅前药）、手性桥头氮 `N` 等；(2) 以原子名前缀匹配 `k[:len(el)]`，误匹配 `Cl`/`Ca`/`Cu`/`Si`/`Se`；(3) 调用已弃用 RDKit `useLegacyImplementation=True` | 源码实证（100% 确定性逻辑缺陷） |

---

## 2. 系统性危害与与 PoseBusters 盲区的叠加放大效应

当上述四大主流开源共折叠模型在默认配置下静默翻转配体手性中心、再交给 `PoseBusters 0.7.0`（`config="dock"` 或 `config="mol"` 前瞻模式）做质检时，**两个独立环节的默认盲区串联为 100% 漏检通道**：共折叠生成错误对映/非对映异构体（`exit code 0`），`PoseBusters` 评定全部化学与几何项为 `True`，最终直接送入昂贵的 MD/FEP 甚至湿实验合成。

---

## 3. 隔离处置规程

1. 对支持推理势的模型（`Boltz-2 --use_potentials`、`Protenix guidance.enable=True`）强制开启手性/平面势；
2. 无论模型是否开启势函数，输出 3D 坐标均必须通过 [`src/aidd_integrity/contracts/stereo_verifier.py`](../src/aidd_integrity/contracts/stereo_verifier.py) 的**输入 SMILES ↔ 输出 3D 坐标**逐中心有向体积 + 现代 IUPAC-2013 CIP（`useLegacyImplementation=False`）+ 全元素（含 `C/S/P/N/Si`）+ 单键酰胺平面性 + 共价闭环强制验收。
